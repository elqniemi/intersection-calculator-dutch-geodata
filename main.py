"""
Compute (merged) 3-way-or-more intersections per polygon (e.g., CBS buurt
or postcode), counted per polygon after clipping the road network.

Outputs all input polygon columns (or a subset via --keep-cols) plus:
- intersections_3plus: merged 3+ intersections (merge radius default 10 m)
- intersections_3plus_frc0..intersections_3plus_frc7: intersections that include each FRC category
- road_length_m, road_length_m_frc0..road_length_m_frc7
- node/edge counts and basic degree distribution
- intersections_4plus: merged 4+ intersections (cheap extra)
- area_km2, intersections_3plus_per_km2, road_km_per_km2 (cheap extra)

Notes on correctness vs performance:
- This is the "clip first per buurt, then count" method you asked for.
- Uses shapely.STRtree for spatial indexing (no rtree dependency).
- Recommended output is GeoPackage because Shapefile truncates column names.

Example (buurten):
uv run python main.py \
  --roads Wegvakken.shp \
  --buurten Postcode4_vlakken_2014.shp \
  --out buurt_with_intersections.gpkg

Example (postcode polygons, keep only postcode + geometry):
uv run python main.py \
  --roads Wegvakken.shp \
  --buurten cbs_pc4_2015_vol.gpkg \
  --buurt-id postcode \
  --keep-cols postcode \
  --out pc4_with_intersections.gpkg
"""

import argparse
import math
import os
import sys
import time
import multiprocessing
from collections import Counter, defaultdict

import geopandas as gpd
import pandas as pd
from shapely.geometry import Point, box
from shapely.ops import unary_union
from shapely.prepared import prep
from shapely.strtree import STRtree


FRC_VALUES = list(range(0, 8))

_ROAD_GEOMS = None
_ROAD_FRCS = None
_ROADS_TREE = None
_ROAD_ID_TO_IDX = None
_FRC_FILTER = None
_MERGE_DIST = None
_MIN_DEGREE = None
_EXPORT_INTERSECTIONS = None
_EXPORT_NETWORK = None


def iter_lines(geom):
    """Yield LineString geometries from any shapely geometry."""
    if geom is None or geom.is_empty:
        return
    gtype = geom.geom_type
    if gtype == "LineString":
        yield geom
    elif gtype == "MultiLineString":
        for g in geom.geoms:
            for ln in iter_lines(g):
                yield ln
    elif gtype == "GeometryCollection":
        for g in geom.geoms:
            for ln in iter_lines(g):
                yield ln
    else:
        return


def build_id_index_map(geoms):
    """Map id(geom) -> index for objects stored in an STRtree."""
    return {id(g): i for i, g in enumerate(geoms)}


def query_tree_indices(
    tree,
    geom,
    id_to_idx=None,
    predicate=None,
    distance=None,
    return_predicate_used=False,
):
    """
    Query STRtree and return indices, handling Shapely 1.x/2.x differences.
    """
    used_predicate = False
    if predicate is None and distance is None:
        res = tree.query(geom)
    else:
        try:
            res = tree.query(geom, predicate=predicate, distance=distance)
            used_predicate = True
        except TypeError:
            res = tree.query(geom)
    if len(res) == 0:
        if return_predicate_used:
            return [], used_predicate
        return []
    try:
        out = [int(i) for i in res]
    except Exception:
        if id_to_idx is None:
            if hasattr(tree, "geometries"):
                id_to_idx = build_id_index_map(tree.geometries)
            else:
                raise
        out = [id_to_idx[id(g)] for g in res]
    if return_predicate_used:
        return out, used_predicate
    return out


def compute_group_bbox(geoms):
    minx = miny = maxx = maxy = None
    for g in geoms:
        if g is None or g.is_empty:
            continue
        bx, by, bx2, by2 = g.bounds
        if minx is None:
            minx, miny, maxx, maxy = bx, by, bx2, by2
        else:
            if bx < minx:
                minx = bx
            if by < miny:
                miny = by
            if bx2 > maxx:
                maxx = bx2
            if by2 > maxy:
                maxy = by2
    if minx is None:
        return None
    return box(minx, miny, maxx, maxy)


def bounds_intersect(bounds_a, bounds_b):
    if bounds_a is None or bounds_b is None:
        return True
    ax1, ay1, ax2, ay2 = bounds_a
    bx1, by1, bx2, by2 = bounds_b
    return not (ax2 < bx1 or bx2 < ax1 or ay2 < by1 or by2 < ay1)


def process_group(items):
    geoms = [g for _, g, _, _ in items]
    bbox = compute_group_bbox(geoms)
    if bbox is None or _ROADS_TREE is None:
        cand_geoms = []
        cand_frcs = []
        cand_tree = None
        cand_id_to_idx = None
    else:
        cand_idx = query_tree_indices(_ROADS_TREE, bbox, _ROAD_ID_TO_IDX)
        cand_geoms = [_ROAD_GEOMS[i] for i in cand_idx]
        cand_frcs = [_ROAD_FRCS[i] for i in cand_idx]
        if cand_geoms:
            cand_tree = STRtree(cand_geoms)
            cand_id_to_idx = build_id_index_map(cand_geoms)
        else:
            cand_tree = None
            cand_id_to_idx = None

    results = []
    for idx, poly, buurt_id, gm_code in items:
        if cand_tree is not None and poly is not None and not poly.is_empty:
            try:
                poly_query = box(*poly.bounds)
            except Exception:
                poly_query = poly
            poly_cand_idx = query_tree_indices(cand_tree, poly_query, cand_id_to_idx)
            if poly_cand_idx:
                poly_cand_geoms = [cand_geoms[i] for i in poly_cand_idx]
                poly_cand_frcs = [cand_frcs[i] for i in poly_cand_idx]
            else:
                poly_cand_geoms = []
                poly_cand_frcs = []
        else:
            poly_cand_geoms = []
            poly_cand_frcs = []
        stats, intersections, network = compute_stats_for_polygon(
            poly=poly,
            candidate_road_geoms=poly_cand_geoms,
            candidate_road_frcs=poly_cand_frcs,
            merge_dist=_MERGE_DIST,
            min_degree=_MIN_DEGREE,
            frc_filter=_FRC_FILTER,
            collect_intersections=_EXPORT_INTERSECTIONS,
            collect_network=_EXPORT_NETWORK,
            buurt_id=buurt_id,
            gm_code=gm_code,
        )
        if stats is None:
            stats = {}
        results.append((idx, stats, intersections, network))
    return results


def union_find_clusters(points, dist):
    """
    Cluster points where any pair within Euclidean distance <= dist are merged
    (single-linkage connectivity). Returns dict root_index -> list of point indices.
    """
    n = len(points)
    parent = list(range(n))
    rank = [0] * n

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if rank[ra] < rank[rb]:
            parent[ra] = rb
        elif rank[ra] > rank[rb]:
            parent[rb] = ra
        else:
            parent[rb] = ra
            rank[ra] += 1

    tree = STRtree(points)
    id_to_i = {id(p): i for i, p in enumerate(points)}

    # For each point, union with neighbors in buffer(dist)
    for i, p in enumerate(points):
        try:
            cand_idx, used_predicate = query_tree_indices(
                tree,
                p,
                id_to_i,
                predicate="dwithin",
                distance=dist,
                return_predicate_used=True,
            )
        except Exception:
            used_predicate = False
            buf = p.buffer(dist)
            cand_idx = query_tree_indices(tree, buf, id_to_i)
        for j in cand_idx:
            if j <= i:
                continue
            if used_predicate:
                union(i, j)
            else:
                q = points[j]
                if p.distance(q) <= dist:
                    union(i, j)

    clusters = defaultdict(list)
    for i in range(n):
        clusters[find(i)].append(i)
    return clusters


def safe_int_or_none(x):
    if x is None:
        return None
    if pd.isna(x):
        return None
    try:
        return int(x)
    except Exception:
        return None


def safe_str_or_none(x):
    if x is None:
        return None
    if pd.isna(x):
        return None
    try:
        return str(x)
    except Exception:
        return None


def format_duration(seconds):
    if seconds is None or seconds < 0 or math.isinf(seconds):
        return "?:??"
    secs = int(seconds + 0.5)
    mins, sec = divmod(secs, 60)
    hours, mins = divmod(mins, 60)
    if hours > 0:
        return f"{hours:d}:{mins:02d}:{sec:02d}"
    return f"{mins:d}:{sec:02d}"


class ProgressTracker:
    def __init__(self, total, enabled=True, interval=2.0, stream=sys.stderr):
        self.total = total
        self.enabled = enabled and total > 0
        self.interval = max(0.1, float(interval))
        self.stream = stream
        self.start = time.monotonic()
        self.last_print = 0.0
        self.count = 0

    def update(self, delta):
        if not self.enabled:
            return
        self.count += delta
        now = time.monotonic()
        if self.count >= self.total or (now - self.last_print) >= self.interval:
            elapsed = now - self.start
            rate = (self.count / elapsed) if elapsed > 0 else 0.0
            remaining = max(self.total - self.count, 0)
            eta = (remaining / rate) if rate > 0 else math.inf
            print(
                f"Processed {self.count} / {self.total} | {rate:.1f}/s | ETA {format_duration(eta)}",
                file=self.stream,
                flush=True,
            )
            self.last_print = now


class StepTimer:
    def __init__(self, enabled=True, stream=sys.stderr):
        self.enabled = enabled
        self.stream = stream
        self.start = time.monotonic()
        self.last = self.start
        self.steps = []

    def note(self, label):
        if not self.enabled:
            return
        total = time.monotonic() - self.start
        print(f"Step {label} | total {total:.2f}s", file=self.stream, flush=True)

    def mark(self, label):
        if not self.enabled:
            return
        now = time.monotonic()
        delta = now - self.last
        total = now - self.start
        self.steps.append((label, delta, total))
        print(
            f"Step {label} | +{delta:.2f}s | total {total:.2f}s",
            file=self.stream,
            flush=True,
        )
        self.last = now

    def summary(self, top=6):
        if not self.enabled or not self.steps:
            return
        print("Timing summary (largest steps):", file=self.stream, flush=True)
        for label, delta, _ in sorted(self.steps, key=lambda x: x[1], reverse=True)[
            :top
        ]:
            print(f"  {label}: {delta:.2f}s", file=self.stream, flush=True)


def transform_bounds(bounds, src_crs, dst_crs):
    if bounds is None or src_crs is None or dst_crs is None:
        return None
    if str(src_crs) == str(dst_crs):
        return tuple(bounds)
    try:
        geom = box(*bounds)
        series = gpd.GeoSeries([geom], crs=src_crs).to_crs(dst_crs)
        return tuple(series.total_bounds)
    except Exception:
        return None


def read_file_fast(path, columns=None, bbox=None):
    try:
        import pyogrio

        return pyogrio.read_dataframe(path, columns=columns, bbox=bbox, use_arrow=True)
    except Exception:
        gdf = gpd.read_file(path, bbox=bbox)
        if columns is None:
            return gdf
        keep = [c for c in columns if c in gdf.columns]
        if "geometry" not in keep:
            keep.append("geometry")
        return gdf[keep]


def compute_stats_for_polygon(
    poly,
    candidate_road_geoms,
    candidate_road_frcs,
    merge_dist=10.0,
    min_degree=3,
    frc_filter=None,
    collect_intersections=False,
    collect_network=False,
    buurt_id=None,
    gm_code=None,
):
    """
    Compute intersection counts and cheap network stats for one polygon.
    Roads are clipped to polygon first (intersection with polygon).
    """
    # Fix invalid polygons defensively
    if poly is None or poly.is_empty:
        return (
            None,
            ([] if collect_intersections else None),
            ([] if collect_network else None),
        )
    if not poly.is_valid:
        try:
            poly = poly.buffer(0)
        except Exception:
            pass

    prepared = prep(poly)
    try:
        poly_bounds = poly.bounds
    except Exception:
        poly_bounds = None

    clipped = []
    clipped_frcs = []

    # Clip candidate roads to polygon
    for g, frc in zip(candidate_road_geoms, candidate_road_frcs):
        if frc_filter is not None:
            if frc not in frc_filter:
                continue
        if g is None or g.is_empty:
            continue
        if poly_bounds is not None:
            try:
                if not bounds_intersect(poly_bounds, g.bounds):
                    continue
            except Exception:
                pass
        try:
            contains = prepared.contains(g)
        except Exception:
            contains = False
        if contains:
            inter = g
        else:
            try:
                intersects = prepared.intersects(g)
            except Exception:
                continue
            if not intersects:
                continue
            try:
                inter = g.intersection(poly)
            except Exception:
                continue
        for ln in iter_lines(inter):
            if ln.length > 0:
                clipped.append(ln)
                clipped_frcs.append(frc)

    network_records = None
    if collect_network:
        network_records = []
        for i, (ln, frc) in enumerate(zip(clipped, clipped_frcs)):
            network_records.append(
                {
                    "geometry": ln,
                    "buurt_id": buurt_id,
                    "gm_code": gm_code,
                    "segment_id": i,
                    "frc": frc,
                    "length_m": float(ln.length),
                }
            )

    # Road length stats (cheap)
    road_len_total = float(sum(ln.length for ln in clipped))
    road_len_by_frc = Counter()
    for ln, frc in zip(clipped, clipped_frcs):
        if frc is None:
            continue
        if 0 <= frc <= 7:
            road_len_by_frc[frc] += ln.length

    # If too few segments, no intersections possible
    if len(clipped) < 2:
        out = {
            "intersections_3plus": 0,
            "intersections_4plus": 0,
            "edge_count": 0,
            "node_count": 0,
            "node_degree_1": 0,
            "node_degree_2": 0,
            "node_degree_3plus_raw": 0,
            "road_length_m": road_len_total,
        }
        for k in FRC_VALUES:
            out[f"road_length_m_frc{k}"] = float(road_len_by_frc.get(k, 0.0))
            out[f"intersections_3plus_frc{k}"] = 0
        return out, ([] if collect_intersections else None), network_records

    # Node the network (creates split segments at intersections)
    try:
        noded = unary_union(clipped)
    except Exception:
        # If noding fails (rare topology issues), fall back to "no intersections"
        out = {
            "intersections_3plus": 0,
            "intersections_4plus": 0,
            "edge_count": 0,
            "node_count": 0,
            "node_degree_1": 0,
            "node_degree_2": 0,
            "node_degree_3plus_raw": 0,
            "road_length_m": road_len_total,
        }
        for k in FRC_VALUES:
            out[f"road_length_m_frc{k}"] = float(road_len_by_frc.get(k, 0.0))
            out[f"intersections_3plus_frc{k}"] = 0
        return out, ([] if collect_intersections else None), network_records

    segments = list(iter_lines(noded))
    edge_ct = len(segments)

    # Degree per node from segment endpoints
    node_degree = Counter()
    for seg in segments:
        coords = list(seg.coords)
        a = coords[0]
        b = coords[-1]
        node_degree[a] += 1
        node_degree[b] += 1

    node_ct = len(node_degree)
    node_deg1 = sum(1 for d in node_degree.values() if d == 1)
    node_deg2 = sum(1 for d in node_degree.values() if d == 2)
    node_deg3p_raw = sum(1 for d in node_degree.values() if d >= 3)

    # Candidate intersection nodes (degree >= min_degree)
    nodes = []
    node_deg = []
    for xy, d in node_degree.items():
        if d >= min_degree:
            nodes.append(Point(xy))
            node_deg.append(d)

    if not nodes:
        out = {
            "intersections_3plus": 0,
            "intersections_4plus": 0,
            "edge_count": edge_ct,
            "node_count": node_ct,
            "node_degree_1": node_deg1,
            "node_degree_2": node_deg2,
            "node_degree_3plus_raw": node_deg3p_raw,
            "road_length_m": road_len_total,
        }
        for k in FRC_VALUES:
            out[f"road_length_m_frc{k}"] = float(road_len_by_frc.get(k, 0.0))
            out[f"intersections_3plus_frc{k}"] = 0
        return out, ([] if collect_intersections else None), network_records

    # For each node, find which FRC categories touch it (point on line)
    # Build spatial index on clipped lines (per polygon, typically small)
    line_tree = STRtree(clipped)
    id_to_idx = build_id_index_map(clipped)

    node_frc_sets = []
    for p in nodes:
        s = set()
        idxs, used_predicate = query_tree_indices(
            line_tree, p, id_to_idx, predicate="intersects", return_predicate_used=True
        )
        for idx in idxs:
            ln = clipped[idx]
            try:
                if used_predicate or ln.intersects(p):
                    frc = clipped_frcs[idx]
                    if frc is not None:
                        s.add(frc)
            except Exception:
                continue
        node_frc_sets.append(s)

    # Merge intersection nodes within merge_dist
    clusters = union_find_clusters(nodes, merge_dist)

    int_total = len(clusters)
    int_4p = 0
    int_by_frc = Counter()

    intersection_records = None
    if collect_intersections:
        intersection_records = []

    for cluster_id, root in enumerate(sorted(clusters.keys())):
        idxs = clusters[root]
        cats = set()
        maxdeg = 0
        for i in idxs:
            cats |= node_frc_sets[i]
            if node_deg[i] > maxdeg:
                maxdeg = node_deg[i]
        if maxdeg >= 4:
            int_4p += 1
        for c in cats:
            if 0 <= c <= 7:
                int_by_frc[c] += 1
        if intersection_records is not None:
            xs = [nodes[i].x for i in idxs]
            ys = [nodes[i].y for i in idxs]
            centroid = Point(sum(xs) / len(xs), sum(ys) / len(ys))
            intersection_records.append(
                {
                    "geometry": centroid,
                    "buurt_id": buurt_id,
                    "gm_code": gm_code,
                    "cluster_id": cluster_id,
                    "node_count": len(idxs),
                    "max_degree": maxdeg,
                    "is_4plus": 1 if maxdeg >= 4 else 0,
                    "frc_set": ",".join(str(c) for c in sorted(cats)),
                }
            )

    out = {
        "intersections_3plus": int_total,
        "intersections_4plus": int_4p,
        "edge_count": edge_ct,
        "node_count": node_ct,
        "node_degree_1": node_deg1,
        "node_degree_2": node_deg2,
        "node_degree_3plus_raw": node_deg3p_raw,
        "road_length_m": road_len_total,
    }
    for k in FRC_VALUES:
        out[f"road_length_m_frc{k}"] = float(road_len_by_frc.get(k, 0.0))
        out[f"intersections_3plus_frc{k}"] = int(int_by_frc.get(k, 0))
    return out, intersection_records, network_records


def parse_args(argv):
    p = argparse.ArgumentParser()
    p.add_argument(
        "--roads", required=True, help="Path to Wegvakken.shp (must have FRC column)"
    )
    p.add_argument(
        "--buurten",
        required=True,
        help="Path to polygon layer (buurten, postcode, etc.)",
    )
    p.add_argument("--out", required=True, help="Output file path (.gpkg recommended)")
    p.add_argument(
        "--out-layer", default="buurten", help="Layer name if output is a GeoPackage"
    )
    p.add_argument(
        "--out-intersections",
        default="",
        help="Optional path to write merged intersection points",
    )
    p.add_argument(
        "--out-intersections-layer",
        default="intersections",
        help="Layer name for intersections output if GeoPackage",
    )
    p.add_argument(
        "--out-network",
        default="",
        help="Optional path to write clipped network segments used for calculations",
    )
    p.add_argument(
        "--out-network-layer",
        default="network",
        help="Layer name for network output if GeoPackage",
    )
    p.add_argument(
        "--buurt-id",
        default="BU_CODE",
        help="Polygon identifier column in input file (default BU_CODE)",
    )
    p.add_argument(
        "--gm-col",
        default="GM_CODE",
        help="Group-by column in polygon file (default GM_CODE). If missing, all polygons are processed together.",
    )
    p.add_argument(
        "--frc-col", default="FRC", help="FRC column name in roads file (default FRC)"
    )
    p.add_argument(
        "--merge-dist",
        type=float,
        default=10.0,
        help="Merge intersections within this distance (meters)",
    )
    p.add_argument(
        "--min-degree",
        type=int,
        default=3,
        help="Only count nodes with degree >= this value",
    )
    p.add_argument(
        "--target-epsg",
        type=int,
        default=28992,
        help="Reproject both layers to this EPSG before calculations (default 28992 RD New)",
    )
    p.add_argument(
        "--exclude-frc",
        default="7",
        help="Comma-separated FRC values to exclude entirely (default: 7 for car-only connectivity)",
    )
    p.add_argument(
        "--keep-cols",
        default="",
        help="Comma-separated list of polygon columns to keep in output (geometry is always kept). Default keeps all input columns.",
    )
    p.add_argument(
        "--workers",
        type=int,
        default=0,
        help="Parallel workers for GM_CODE chunks (0=auto, 1=serial)",
    )
    p.add_argument(
        "--limit",
        type=int,
        default=0,
        help="Debug: only process first N buurten (0 means all)",
    )
    p.add_argument(
        "--progress-interval",
        type=float,
        default=2.0,
        help="Progress update interval in seconds (default 2.0)",
    )
    p.add_argument(
        "--no-progress",
        action="store_true",
        help="Disable progress output",
    )
    p.add_argument(
        "--no-log-steps",
        action="store_true",
        help="Disable step timing logs",
    )
    return p.parse_args(argv)


def write_geodataframe(gdf, path, layer=None):
    if not path:
        return
    out_path = path.lower()
    if out_path.endswith(".shp"):
        gdf.to_file(path, driver="ESRI Shapefile")
    elif out_path.endswith(".gpkg"):
        gdf.to_file(path, layer=layer, driver="GPKG")
    else:
        gdf.to_file(path)


def main(argv):
    args = parse_args(argv)
    step_timer = StepTimer(enabled=not args.no_log_steps)
    step_timer.mark("start")

    out_intersections = args.out_intersections.strip() if args.out_intersections else ""
    out_network = args.out_network.strip() if args.out_network else ""
    export_intersections = bool(out_intersections)
    export_network = bool(out_network)

    step_timer.note("reading buurten")
    buurten = read_file_fast(args.buurten)
    step_timer.mark("read buurten")
    if "WATER" in buurten.columns:
        buurten = buurten[buurten["WATER"] == "NEE"].copy()
    step_timer.mark("filter buurten")
    if args.buurt_id not in buurten.columns:
        raise ValueError(f"Buurt file is missing required column: {args.buurt_id}")
    gm_col = args.gm_col if args.gm_col in buurten.columns else None
    if gm_col is None:
        print(
            f"Group column {args.gm_col} not found; processing all polygons together.",
            file=sys.stderr,
        )

    keep_cols = []
    if args.keep_cols.strip():
        for tok in args.keep_cols.split(","):
            col = tok.strip()
            if col == "" or col == "geometry":
                continue
            if col not in buurten.columns:
                raise ValueError(
                    f"Polygon file is missing requested keep column: {col}"
                )
            keep_cols.append(col)

    if buurten.crs is None:
        raise ValueError(
            "CRS missing on buurt input file. Define CRS in the source file or set it before running."
        )

    buurten_bounds = tuple(buurten.total_bounds)
    roads_bbox = None
    try:
        import pyogrio

        info = pyogrio.read_info(args.roads)
        roads_bbox = transform_bounds(buurten_bounds, buurten.crs, info.get("crs"))
    except Exception:
        roads_bbox = None
    if roads_bbox is not None:
        step_timer.note("roads bbox filter enabled")

    step_timer.note("reading roads")
    roads = read_file_fast(args.roads, columns=[args.frc_col], bbox=roads_bbox)
    step_timer.mark("read roads")
    if args.frc_col not in roads.columns:
        raise ValueError(f"Roads file is missing required column: {args.frc_col}")

    # Keep roads lean in memory
    roads = roads[[args.frc_col, "geometry"]].copy()
    roads.rename(columns={args.frc_col: "FRC"}, inplace=True)
    roads["FRC"] = pd.to_numeric(roads["FRC"], errors="coerce")

    # Optional FRC filtering (pre-filter to shrink spatial index)
    frc_filter = None
    if args.exclude_frc.strip():
        excluded = set()
        for tok in args.exclude_frc.split(","):
            tok = tok.strip()
            if tok == "":
                continue
            excluded.add(int(tok))
        frc_filter = set(FRC_VALUES) - excluded
        roads = roads[roads["FRC"].isin(frc_filter)].copy()
        frc_filter = None
    step_timer.mark("filter roads")

    # Reproject to a metric CRS for "10 m" to mean 10 meters
    if roads.crs is None:
        raise ValueError(
            "CRS missing on input file(s). Define CRS in the source files or set it before running."
        )

    roads = roads.to_crs(epsg=args.target_epsg)
    buurten = buurten.to_crs(epsg=args.target_epsg)
    step_timer.mark("reproject")

    # Prepare roads lists and global spatial index
    road_geoms = list(roads.geometry)
    road_frcs = [safe_int_or_none(x) for x in roads["FRC"].tolist()]

    if road_geoms:
        roads_tree = STRtree(road_geoms)
        road_id_to_idx = build_id_index_map(road_geoms)
    else:
        roads_tree = None
        road_id_to_idx = {}
    step_timer.mark("build road index")

    # Compute per buurt, chunked by GM_CODE
    n_total = len(buurten) if args.limit <= 0 else min(args.limit, len(buurten))
    group_map = defaultdict(list)
    for row_i in range(n_total):
        row = buurten.iloc[row_i]
        if gm_col is None:
            gm_val = "ALL"
            gm_val_str = None
        else:
            gm_val = row[gm_col]
            if pd.isna(gm_val):
                gm_val = "UNKNOWN"
            gm_val_str = safe_str_or_none(gm_val)
        buurt_id = safe_str_or_none(row[args.buurt_id])
        group_map[gm_val].append((row_i, row.geometry, buurt_id, gm_val_str))
    step_timer.mark("group buurten")

    global _ROAD_GEOMS, _ROAD_FRCS, _ROADS_TREE, _ROAD_ID_TO_IDX
    global _FRC_FILTER, _MERGE_DIST, _MIN_DEGREE
    global _EXPORT_INTERSECTIONS, _EXPORT_NETWORK
    _ROAD_GEOMS = road_geoms
    _ROAD_FRCS = road_frcs
    _ROADS_TREE = roads_tree
    _ROAD_ID_TO_IDX = road_id_to_idx
    _FRC_FILTER = frc_filter
    _MERGE_DIST = args.merge_dist
    _MIN_DEGREE = args.min_degree
    _EXPORT_INTERSECTIONS = export_intersections
    _EXPORT_NETWORK = export_network

    records = [{} for _ in range(n_total)]
    groups = list(group_map.values())
    workers = args.workers
    if workers <= 0:
        workers = os.cpu_count() or 1

    use_parallel = workers > 1 and len(groups) > 1
    if use_parallel:
        try:
            ctx = multiprocessing.get_context("fork")
        except ValueError:
            ctx = multiprocessing.get_context("spawn")
        if ctx.get_start_method() != "fork":
            print(
                "Parallel processing disabled: start method is not fork.",
                file=sys.stderr,
            )
            use_parallel = False

    step_timer.note("processing buurten")
    progress = ProgressTracker(
        n_total, enabled=not args.no_progress, interval=args.progress_interval
    )
    intersections_records = []
    network_records = []
    process_start = time.monotonic()
    if use_parallel:
        with ctx.Pool(processes=workers) as pool:
            for group_results in pool.imap_unordered(process_group, groups):
                for idx, stats, intersections, network in group_results:
                    records[idx] = stats
                    if export_intersections and intersections:
                        intersections_records.extend(intersections)
                    if export_network and network:
                        network_records.extend(network)
                progress.update(len(group_results))
    else:
        for items in groups:
            group_results = process_group(items)
            for idx, stats, intersections, network in group_results:
                records[idx] = stats
                if export_intersections and intersections:
                    intersections_records.extend(intersections)
                if export_network and network:
                    network_records.extend(network)
            progress.update(len(group_results))
    process_end = time.monotonic()
    process_time = process_end - process_start
    if n_total > 0:
        per_poly = process_time / n_total
        if step_timer.enabled:
            print(
                f"Processing time {process_time:.2f}s | {per_poly:.4f}s per buurt",
                file=sys.stderr,
            )
    step_timer.mark("process buurten")

    stats_df = pd.DataFrame(records)
    # If limit was used, pad remaining buurten with NA rows
    if n_total < len(buurten):
        pad = pd.DataFrame([{}] * (len(buurten) - n_total))
        stats_df = pd.concat([stats_df, pad], ignore_index=True)

    if keep_cols:
        out = buurten[keep_cols + ["geometry"]].copy()
    else:
        out = buurten.copy()
    for col in stats_df.columns:
        out[col] = stats_df[col].values
    step_timer.mark("merge stats")

    # Extra cheap density columns (avoid divide-by-zero)
    area_km2 = out.geometry.area / 1_000_000.0
    out["area_km2"] = area_km2

    out["intersections_3plus_per_km2"] = out["intersections_3plus"] / area_km2.replace(
        {0: math.nan}
    )
    out["road_km_per_km2"] = (out["road_length_m"] / 1000.0) / area_km2.replace(
        {0: math.nan}
    )
    step_timer.mark("add densities")

    # Write
    out_path = args.out.lower()
    if out_path.endswith(".shp"):
        # Warning: Shapefile truncates field names; GeoPackage is strongly preferred.
        out.to_file(args.out, driver="ESRI Shapefile")
    else:
        out.to_file(args.out, layer=args.out_layer, driver="GPKG")
    step_timer.mark("write buurten")

    if export_intersections:
        intersection_columns = [
            "buurt_id",
            "gm_code",
            "cluster_id",
            "node_count",
            "max_degree",
            "is_4plus",
            "frc_set",
        ]
        if intersections_records:
            intersections_gdf = gpd.GeoDataFrame(
                intersections_records, geometry="geometry", crs=buurten.crs
            )
        else:
            intersections_gdf = gpd.GeoDataFrame(
                columns=intersection_columns + ["geometry"],
                geometry="geometry",
                crs=buurten.crs,
            )
        write_geodataframe(
            intersections_gdf,
            out_intersections,
            layer=args.out_intersections_layer,
        )
        step_timer.mark("write intersections")

    if export_network:
        network_columns = ["buurt_id", "gm_code", "segment_id", "frc", "length_m"]
        if network_records:
            network_gdf = gpd.GeoDataFrame(
                network_records, geometry="geometry", crs=buurten.crs
            )
        else:
            network_gdf = gpd.GeoDataFrame(
                columns=network_columns + ["geometry"],
                geometry="geometry",
                crs=buurten.crs,
            )
        write_geodataframe(
            network_gdf,
            out_network,
            layer=args.out_network_layer,
        )
        step_timer.mark("write network")

    step_timer.summary()
    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
