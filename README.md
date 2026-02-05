# Network Statistics: Intersections per CBS Buurt

Compute merged 3+ and 4+ intersection counts per CBS buurt after clipping the
road network to each polygon. The script nodes the clipped network, merges
nearby intersections within the merge distance, aggregates road length by FRC,
and can optionally export intersection points and clipped network segments.
Processing is chunked by `GM_CODE` and can parallelize across CPU cores.

## Requirements

- Python 3.13+
- uv

Install dependencies:

```bash
uv sync
```

## Inputs

- Roads file (`--roads`) must have an `FRC` column (Functional Road Classification).
- CBS buurt file (`--buurten`) must have `BU_CODE` and `GM_CODE` columns.
- CBS buurt file must also have `WATER`, and rows are filtered to `WATER == "NEE"`.
- Both layers must have a valid CRS.

## Run (full dataset)

```bash
uv run python main.py \
  --roads Wegvakken.shp \
  --buurten CBS_Buurtkaart_2015.shp \
  --out buurt_with_intersections.gpkg
```

Notes:

- `FRC=7` is excluded by default for car-only connectivity.
- Uses `GM_CODE` chunking and parallel processing by default.
- Output is a GeoPackage by default; Shapefile truncates column names.

## Run a small test (couple of buurten)

Use `--limit` to process only the first N buurt polygons. Example with 2:

```bash
uv run python main.py \
  --roads Wegvakken.shp \
  --buurten CBS_Buurtkaart_2015.shp \
  --out test_buurten.gpkg \
  --limit 2
```

## Useful options

- `--merge-dist 10.0` Merge intersections within this distance (meters).
- `--min-degree 3` Only count nodes with degree >= this value.
- `--exclude-frc "7"` Comma-separated FRC values to exclude (default `7`).
- `--gm-col GM_CODE` Column for chunking (default `GM_CODE`).
- `--workers 0` Parallel workers (0=auto, 1=serial).
- `--target-epsg 28992` Reproject both layers before calculations.
- `--out-intersections intersections.gpkg` Write merged intersection points.
- `--out-network network.gpkg` Write clipped network segments used in calculations.
- `--progress-interval 2.0` Progress update interval in seconds.
- `--no-progress` Disable progress output.
- `--no-log-steps` Disable step timing logs.

## Output columns

- `intersections_3plus`, `intersections_4plus` merged intersection counts
- `intersections_3plus_frc0..intersections_3plus_frc7` intersections touching each FRC category
- `road_length_m`, `road_length_m_frc0..road_length_m_frc7` road lengths by FRC
- `node_count`, `edge_count`, `node_degree_1`, `node_degree_2`, `node_degree_3plus_raw`
- `area_km2`, `intersections_3plus_per_km2`, `road_km_per_km2`

## FRC values (Functional Road Classification)

| Value | Omvat |
| --- | --- |
| 0 | Alle hoofdrijbanen van A-wegen (zowel Rijks- als Provinciale wegen) |
| 1 | Parallelbanen en verbindingswegen van A-wegen (zowel Rijks- als Provinciale wegen) + hoofdrijbanen N-rijkswegen |
| 2 | Alle overige banen op rijkswegen + hoofdrijbanen van provinciale wegen met wegnummer < 400 |
| 3 | Alle overige banen op provinciale wegen |
| 4 | Banen op wegen van overige wegbeheerders waar de maximum snelheid groter is dan 50km/h |
| 5 | Banen op wegen van overige wegbeheerders waar de maximum snelheid gelijk is aan 50km/h |
| 6 | Alle overige banen die opengesteld zijn voor autoverkeer |
| 7 | Alle banen die niet zijn opengesteld voor autoverkeer |
