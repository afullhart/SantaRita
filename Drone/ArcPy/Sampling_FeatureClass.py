import atexit
import concurrent.futures
import logging
import os
import time
import arcpy
import numpy as np
from scipy.ndimage import distance_transform_edt, label

# ====================================================================
# USER INPUTS
# ====================================================================
PROJECT_DIR = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject1'
GDB_NAME = 'MyProject1.gdb'

OUT_GDB = os.path.join(PROJECT_DIR, GDB_NAME)
DATA_DIR = os.path.join(PROJECT_DIR, 'Data')
CSV_FOLDER = PROJECT_DIR  # Matches original export location for SRER_NRI_Plots_110m.csv
LOG_FILE = os.path.join(PROJECT_DIR, 'Sampling_NRI_110m_Processing.log')

# --- INPUT & OUTPUT FEATURE CLASSES ---
IN_NRI_PLOTS = os.path.join(OUT_GDB, 'SRER_NRI_Plots_110m')
OUT_NRI_PLOTS = os.path.join(OUT_GDB, 'SRER_NRI_Plots_110m_Sampling')
OUT_CSV_NAME = 'SRER_NRI_Plots_110m.csv'

# --- TWO 5cm CLASSIFIED MOSAICS ---
MAY_TIFF = os.path.join(DATA_DIR, 'SRER_Classified_May_2019_UTM12N_Mosaic.tif')
SEP_TIFF = os.path.join(DATA_DIR, 'SRER_Classified_Sep_2019_UTM12N_Mosaic.tif')

# --- PROCESSING, GEOMETRY, & CLASS SETTINGS ---
MAX_WORKERS = min(6, os.cpu_count() or 1)
CIRCLE_RADIUS_M = 55.0
SPOKE_START_BUFFER_M = 5.0
SPOKE_LENGTH_M = 50.0
SPOKE_AZIMUTHS_DEG = (0, 120, 240)
SPOKE_INTERVALS = (
    ('0cm', 1),    # 5cm continuous pixel steps (1,000/spoke)
    ('25cm', 5),   # 25cm pin interval (200/spoke)
    ('50cm', 10),  # 50cm pin interval (100/spoke)
    ('100cm', 20), # 100cm pin interval (50/spoke)
    ('200cm', 40), # 200cm pin interval (25/spoke)
)

NODATA_SENTINEL = 0
HERB_VALUE = 1
WOODY_VALUE = 2
BARE_VALUE = 3
SHADOW_VALUE = 4
VALID_CLASSES = (HERB_VALUE, WOODY_VALUE, BARE_VALUE, SHADOW_VALUE)

# 8-connectivity kernel matching Model, RandomLines, and RandomPoints scripts
STRUCTURE_8 = np.ones((3, 3), dtype=np.int8)

# Exact original 43 metric column names preserved for downstream compatibility
METRIC_FIELDS = [
    'Exact_BGR_Pct', 'Exact_LPI_Pct', 'Exact_Fetch_m', 'Exact_Herb_Woody_Ratio',
    'Exact_Herb_Pct', 'Exact_Woody_Pct',
    'Exact_Gap_0_24', 'Exact_Gap_25_50', 'Exact_Gap_51_100', 'Exact_Gap_101_200',
    'Exact_Gap_gt_200', 'ExactTotal_Gap',
    'NRI_BGR_0cm_Pct', 'NRI_BGR_25cm_Pct', 'NRI_BGR_50cm_Pct', 'NRI_BGR_100cm_Pct', 'NRI_BGR_200cm_Pct',
    'NRI_Herb_0cm_Pct', 'NRI_Herb_25cm_Pct', 'NRI_Herb_50cm_Pct', 'NRI_Herb_100cm_Pct', 'NRI_Herb_200cm_Pct',
    'NRI_Woody_0cm_Pct', 'NRI_Woody_25cm_Pct', 'NRI_Woody_50cm_Pct', 'NRI_Woody_100cm_Pct', 'NRI_Woody_200cm_Pct',
    'NRI_HW_Ratio_0cm', 'NRI_HW_Ratio_25cm', 'NRI_HW_Ratio_50cm', 'NRI_HW_Ratio_100cm', 'NRI_HW_Ratio_200cm',
    'NRI_Fetch_0cm', 'NRI_Fetch_25cm', 'NRI_Fetch_50cm', 'NRI_Fetch_100cm', 'NRI_Fetch_200cm',
    'NRI_Gap_0_24', 'NRI_Gap_25_50', 'NRI_Gap_51_100', 'NRI_Gap_101_200', 'NRI_Gap_gt_200', 'NRI_Total_Gap',
]

# Per-worker cached arcpy.Raster handles and extents
_RASTERS = {}


# ====================================================================
# WORKER HELPERS (Pure ArcPy + NumPy + SciPy)
# ====================================================================
def _clear_worker_rasters():
    _RASTERS.clear()


def init_worker(tiff_map):
    """Instantiate each seasonal arcpy.Raster handle once per worker process."""
    for season_key, path in tiff_map.items():
        ras = arcpy.Raster(path)
        ext = ras.extent
        _RASTERS[season_key] = (ras, (ext.XMin, ext.YMin, ext.XMax, ext.YMax))
    atexit.register(_clear_worker_rasters)


def extract_gap_lengths_2d(mask_2d, cell_size):
    """Vectorized run-length extraction along rows of a 2D boolean mask."""
    padded = np.pad(mask_2d, ((0, 0), (1, 1)), mode='constant', constant_values=False)
    diffs = np.diff(padded.astype(np.int8), axis=1)
    starts = np.nonzero(diffs == 1)[1]
    ends = np.nonzero(diffs == -1)[1]
    if starts.size == 0:
        return np.empty(0, dtype=np.float64)
    return (ends - starts).astype(np.float64) * cell_size


def extract_gap_lengths_1d(bare_1d, cell_size):
    """Run-length extraction along a single 1D boolean spoke array."""
    if bare_1d.size == 0:
        return np.empty(0, dtype=np.float64)
    padded = np.empty(bare_1d.size + 2, dtype=np.int8)
    padded[0] = 0
    padded[1:-1] = bare_1d
    padded[-1] = 0
    diffs = np.diff(padded)
    starts = np.nonzero(diffs == 1)[0]
    ends = np.nonzero(diffs == -1)[0]
    if starts.size == 0:
        return np.empty(0, dtype=np.float64)
    return (ends - starts).astype(np.float64) * cell_size


def bin_gap_fractions(gaps_m, total_length_m):
    """Bin rounded gap lengths into contiguous intervals with zero floating-point dead zones."""
    if total_length_m <= 0.0 or gaps_m.size == 0:
        return [0.0, 0.0, 0.0, 0.0, 0.0]

    gaps = np.round(gaps_m, 4)
    return [
        float(np.sum(gaps[gaps < 0.25]) / total_length_m * 100.0),
        float(np.sum(gaps[(gaps >= 0.25) & (gaps <= 0.50)]) / total_length_m * 100.0),
        float(np.sum(gaps[(gaps > 0.50) & (gaps <= 1.00)]) / total_length_m * 100.0),
        float(np.sum(gaps[(gaps > 1.00) & (gaps <= 2.00)]) / total_length_m * 100.0),
        float(np.sum(gaps[gaps > 2.00]) / total_length_m * 100.0),
    ]


def process_nri_plot(task):
    """Compute exact 2D metrics, exhaustive CGF, and 3-spoke NRI metrics for one 110m plot-season."""
    plot_id, month_label, cx, cy, xmin, ymin, xmax, ymax, season_key, c_size = task

    try:
        ras, (r_xmin, r_ymin, r_xmax, r_ymax) = _RASTERS[season_key]

        # Clamp read bounds to mosaic extent so RasterToNumPyArray never reads out of bounds
        ixmin = max(xmin, r_xmin)
        iymin = max(ymin, r_ymin)
        ixmax = min(xmax, r_xmax)
        iymax = min(ymax, r_ymax)

        if ixmax <= ixmin or iymax <= iymin:
            return plot_id, month_label, None, 'Plot extent falls outside mosaic bounds'

        ncols = int(round((ixmax - ixmin) / c_size))
        nrows = int(round((iymax - iymin) / c_size))

        if ncols <= 0 or nrows <= 0:
            return plot_id, month_label, None, f'Degenerate raster window ({ncols}x{nrows})'

        lower_left = arcpy.Point(ixmin, iymin)

        # nodata_to_value=0 prevents U8 overflow; valid classes filtered explicitly below
        data = arcpy.RasterToNumPyArray(
            ras,
            lower_left_corner=lower_left,
            ncols=ncols,
            nrows=nrows,
            nodata_to_value=NODATA_SENTINEL,
        ).copy()

        if data.ndim == 3:
            data = data[0]

        actual_rows, actual_cols = data.shape
        if actual_rows == 0 or actual_cols == 0:
            return plot_id, month_label, None, 'Empty array returned by RasterToNumPyArray'

        # --- CIRCULAR PLOT MASK (Pixel-Center Coordinates Aligned to True Centroid) ---
        top_y = iymin + actual_rows * c_size
        Y, X = np.ogrid[:actual_rows, :actual_cols]
        center_c = (cx - ixmin) / c_size - 0.5
        center_r = (top_y - cy) / c_size - 0.5
        plot_mask = (np.hypot(X - center_c, Y - center_r) * c_size) <= CIRCLE_RADIUS_M

        # Restrict valid pixels to recognized classes (1=herb, 2=woody, 3=bare, 4=shadow) inside circle
        valid_mask = plot_mask & np.isin(data, VALID_CLASSES)
        valid_pixels = int(np.count_nonzero(valid_mask))

        if valid_pixels == 0:
            return plot_id, month_label, None, 'No valid classified pixels inside 55m circle'

        # Convert shadow (4) to herbaceous (1) strictly in memory for all calculations
        data[data == SHADOW_VALUE] = HERB_VALUE

        is_bare = (data == BARE_VALUE) & valid_mask
        is_herb = (data == HERB_VALUE) & valid_mask
        is_woody = (data == WOODY_VALUE) & valid_mask
        is_obstacle = is_herb | is_woody

        bare_pixels = int(np.count_nonzero(is_bare))
        herb_pixels = int(np.count_nonzero(is_herb))
        woody_pixels = int(np.count_nonzero(is_woody))

        # ==============================================================
        # SUITE 1: EXACT 2D METRICS
        # ==============================================================
        exact_bgr = float((bare_pixels / valid_pixels) * 100.0)
        exact_herb_pct = float((herb_pixels / valid_pixels) * 100.0)
        exact_woody_pct = float((woody_pixels / valid_pixels) * 100.0)
        exact_herb_woody = float(herb_pixels / woody_pixels) if woody_pixels > 0 else None

        # Largest Patch Index (8-connected)
        if bare_pixels > 0:
            labeled_array, num_features = label(is_bare, structure=STRUCTURE_8)
            if num_features > 0:
                counts = np.bincount(labeled_array.ravel())
                max_patch_pixels = int(counts[1:].max()) if counts.size > 1 else 0
                exact_lpi = float((max_patch_pixels / valid_pixels) * 100.0)
            else:
                exact_lpi = 0.0
        else:
            exact_lpi = 0.0

        # Mean Fetch with 55m circle perimeter treated as a vegetation barrier via a 1-pixel False pad.
        # Internal NoData pixels remain True so they never act as false obstacles.
        edt_input = (~is_obstacle) & plot_mask
        padded_edt = np.pad(edt_input, pad_width=1, mode='constant', constant_values=False)
        dist_array = distance_transform_edt(padded_edt)[1:-1, 1:-1] * c_size
        exact_fetch = float(np.mean(dist_array[valid_mask]))

        # ==============================================================
        # SUITE 2: EXHAUSTIVE VIRTUAL TRANSECTS (Vectorized)
        # ==============================================================
        total_exhaust_length_m = 2.0 * valid_pixels * c_size
        h_gaps = extract_gap_lengths_2d(is_bare, c_size)
        v_gaps = extract_gap_lengths_2d(is_bare.T, c_size)
        ex_0_24, ex_25_50, ex_51_100, ex_101_200, ex_gt_200 = bin_gap_fractions(
            np.concatenate((h_gaps, v_gaps)), total_exhaust_length_m
        )
        ex_total = ex_0_24 + ex_25_50 + ex_51_100 + ex_101_200 + ex_gt_200

        # ==============================================================
        # SUITE 3: SYNTHETIC NRI 1D METRICS (3 SPOKES @ 0, 120, 240 DEG)
        # ==============================================================
        # Sample exact 5cm segment midpoints (5.025m to 54.975m) so every pin stays strictly
        # inside the 55m circle and step spacing is exactly 0.050000m.
        n_steps = int(round(SPOKE_LENGTH_M / c_size))
        distances = SPOKE_START_BUFFER_M + (np.arange(n_steps, dtype=np.float64) + 0.5) * c_size

        acc = {
            key: {'bare': 0, 'herb': 0, 'woody': 0, 'valid': 0, 'fetch': []}
            for key, _ in SPOKE_INTERVALS
        }
        nri_gap_parts = []
        valid_nri_pixels_total = 0

        for az in SPOKE_AZIMUTHS_DEG:
            az_rad = np.radians(az)
            dx = distances * np.sin(az_rad)
            dy = distances * np.cos(az_rad)

            cols = np.floor(((cx + dx) - ixmin) / c_size).astype(np.int32)
            rows = np.floor((top_y - (cy + dy)) / c_size).astype(np.int32)

            in_bounds = (rows >= 0) & (rows < actual_rows) & (cols >= 0) & (cols < actual_cols)

            spoke_valid = np.zeros(n_steps, dtype=bool)
            spoke_bare = np.zeros(n_steps, dtype=bool)
            spoke_herb = np.zeros(n_steps, dtype=bool)
            spoke_woody = np.zeros(n_steps, dtype=bool)
            spoke_fetch = np.full(n_steps, np.nan, dtype=np.float64)

            if np.any(in_bounds):
                r_ib = rows[in_bounds]
                c_ib = cols[in_bounds]
                spoke_valid[in_bounds] = valid_mask[r_ib, c_ib]
                spoke_bare[in_bounds] = is_bare[r_ib, c_ib]
                spoke_herb[in_bounds] = is_herb[r_ib, c_ib]
                spoke_woody[in_bounds] = is_woody[r_ib, c_ib]
                spoke_fetch[in_bounds] = dist_array[r_ib, c_ib]

            valid_nri_pixels_total += int(np.count_nonzero(spoke_valid))
            nri_gap_parts.append(extract_gap_lengths_1d(spoke_bare, c_size))

            for key, stride in SPOKE_INTERVALS:
                sv = spoke_valid[::stride]
                n_v = int(np.count_nonzero(sv))
                if n_v > 0:
                    acc[key]['valid'] += n_v
                    acc[key]['bare'] += int(np.count_nonzero(spoke_bare[::stride] & sv))
                    acc[key]['herb'] += int(np.count_nonzero(spoke_herb[::stride] & sv))
                    acc[key]['woody'] += int(np.count_nonzero(spoke_woody[::stride] & sv))
                    acc[key]['fetch'].append(spoke_fetch[::stride][sv])

        def summarize_interval(key):
            d = acc[key]
            nv = d['valid']
            if nv == 0:
                return None, None, None, None, None
            bgr = float((d['bare'] / nv) * 100.0)
            herb = float((d['herb'] / nv) * 100.0)
            woody = float((d['woody'] / nv) * 100.0)
            hw = float(d['herb'] / d['woody']) if d['woody'] > 0 else None
            fetch_vals = np.concatenate(d['fetch'])
            fetch = float(np.mean(fetch_vals)) if fetch_vals.size > 0 else None
            return bgr, herb, woody, hw, fetch

        s = {key: summarize_interval(key) for key, _ in SPOKE_INTERVALS}

        total_nri_length_m = valid_nri_pixels_total * c_size
        all_nri_gaps = np.concatenate(nri_gap_parts) if nri_gap_parts else np.empty(0, dtype=np.float64)
        nri_0_24, nri_25_50, nri_51_100, nri_101_200, nri_gt_200 = bin_gap_fractions(
            all_nri_gaps, total_nri_length_m
        )
        nri_total = nri_0_24 + nri_25_50 + nri_51_100 + nri_101_200 + nri_gt_200

        results = [
            exact_bgr, exact_lpi, exact_fetch, exact_herb_woody,
            exact_herb_pct, exact_woody_pct,
            ex_0_24, ex_25_50, ex_51_100, ex_101_200, ex_gt_200, ex_total,
            s['0cm'][0], s['25cm'][0], s['50cm'][0], s['100cm'][0], s['200cm'][0],
            s['0cm'][1], s['25cm'][1], s['50cm'][1], s['100cm'][1], s['200cm'][1],
            s['0cm'][2], s['25cm'][2], s['50cm'][2], s['100cm'][2], s['200cm'][2],
            s['0cm'][3], s['25cm'][3], s['50cm'][3], s['100cm'][3], s['200cm'][3],
            s['0cm'][4], s['25cm'][4], s['50cm'][4], s['100cm'][4], s['200cm'][4],
            nri_0_24, nri_25_50, nri_51_100, nri_101_200, nri_gt_200, nri_total,
        ]
        return plot_id, month_label, results, None

    except Exception as exc:
        return plot_id, month_label, None, f'{type(exc).__name__}: {exc}'


# ====================================================================
# MAIN HELPERS
# ====================================================================
def setup_logging(log_path):
    logger = logging.getLogger('srer_sampling_nri_110m')
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    fmt = logging.Formatter('%(asctime)s [%(levelname)s] %(message)s', datefmt='%Y-%m-%d %H:%M:%S')

    ch = logging.StreamHandler()
    ch.setFormatter(fmt)
    logger.addHandler(ch)

    fh = logging.FileHandler(log_path, mode='w', encoding='utf-8')
    fh.setFormatter(fmt)
    logger.addHandler(fh)
    return logger


def validate_mosaics(tiff_map, logger):
    """Verify CRS, square pixels, NoData conflict, and matching resolution."""
    ref_epsg = None
    ref_cell_size = None

    for key, path in tiff_map.items():
        if not os.path.exists(path):
            raise FileNotFoundError(f'Missing mosaic for "{key}": {path}')

        ras = arcpy.Raster(path)
        sr = ras.spatialReference
        if sr is None or sr.name == 'Unknown':
            raise ValueError(f'Mosaic "{key}" has no defined CRS: {path}')

        if ras.noDataValue in VALID_CLASSES:
            raise ValueError(
                f'Mosaic "{key}" has nodata={ras.noDataValue}, conflicting with classes {VALID_CLASSES}.'
            )

        epsg = sr.factoryCode
        if epsg != 32612:
            logger.warning('Mosaic "%s" reports EPSG=%s (%s), expected 32612.', key, epsg, sr.name)

        res_x = float(ras.meanCellWidth)
        res_y = float(ras.meanCellHeight)
        if abs(res_x - res_y) > 1e-6:
            raise ValueError(f'Mosaic "{key}" has non-square pixels: {res_x} x {res_y}')

        logger.info(
            'Validated %s mosaic | CRS=%s (EPSG:%s) | res=%.6fm | pixelType=%s | nodata=%s | size=%dx%d',
            key.upper(),
            sr.name,
            epsg,
            res_x,
            ras.pixelType,
            ras.noDataValue,
            ras.width,
            ras.height,
        )

        if ref_cell_size is None:
            ref_epsg = epsg
            ref_cell_size = res_x
        else:
            if epsg != ref_epsg:
                raise ValueError(f'CRS mismatch between mosaics: EPSG:{ref_epsg} vs EPSG:{epsg}')
            if abs(res_x - ref_cell_size) > 1e-6:
                raise ValueError(f'Cell size mismatch between mosaics: {ref_cell_size} vs {res_x}')

    return ref_cell_size


# ====================================================================
# MAIN EXECUTION BLOCK
# ====================================================================
if __name__ == '__main__':
    start_time = time.perf_counter()
    logger = setup_logging(LOG_FILE)

    arcpy.ResetEnvironments()
    arcpy.env.overwriteOutput = True

    tiff_map = {'may': MAY_TIFF, 'sep': SEP_TIFF}
    cell_size = validate_mosaics(tiff_map, logger)

    if not arcpy.Exists(IN_NRI_PLOTS):
        logger.error('Input feature class does not exist: %s', IN_NRI_PLOTS)
        raise SystemExit(1)

    sr_utm12n = arcpy.SpatialReference(32612)
    in_sr = arcpy.Describe(IN_NRI_PLOTS).spatialReference
    needs_project = (in_sr is None) or (in_sr.factoryCode != 32612)
    if needs_project:
        logger.info(
            'Input CRS is %s; projecting geometries on the fly to EPSG:32612.',
            in_sr.name if in_sr else 'Unknown',
        )

    # Deduplicate physical plot geometries so each unique 110m plot produces strictly
    # 2 rows (May_2019 and Sep_2019) without mutating IN_NRI_PLOTS in place.
    shapes_dict = {}
    seen_geom_keys = set()
    tasks = []
    raw_row_count = 0
    duplicate_count = 0

    with arcpy.da.SearchCursor(IN_NRI_PLOTS, ['OID@', 'SHAPE@']) as cursor:
        for oid, geom in cursor:
            raw_row_count += 1
            if geom is None:
                continue

            geom_utm = geom.projectAs(sr_utm12n) if needs_project else geom
            ext = geom_utm.extent
            cx, cy = geom_utm.centroid.X, geom_utm.centroid.Y

            geom_key = (
                round(ext.XMin, 2),
                round(ext.YMin, 2),
                round(ext.XMax, 2),
                round(ext.YMax, 2),
                round(cx, 2),
                round(cy, 2),
                round(geom_utm.area, 1),
            )
            if geom_key in seen_geom_keys:
                duplicate_count += 1
                continue

            seen_geom_keys.add(geom_key)
            plot_id = len(shapes_dict) + 1
            shapes_dict[plot_id] = geom_utm

            tasks.append((plot_id, 'May_2019', cx, cy, ext.XMin, ext.YMin, ext.XMax, ext.YMax, 'may', cell_size))
            tasks.append((plot_id, 'Sep_2019', cx, cy, ext.XMin, ext.YMin, ext.XMax, ext.YMax, 'sep', cell_size))

    unique_plots = len(shapes_dict)
    total_tasks = len(tasks)
    logger.info(
        'Read %d raw rows -> %d unique 110m plots (%d duplicate rows skipped) -> %d seasonal tasks.',
        raw_row_count,
        unique_plots,
        duplicate_count,
        total_tasks,
    )

    if total_tasks == 0:
        logger.error('No valid geometries found in %s.', IN_NRI_PLOTS)
        raise SystemExit(1)

    logger.info('Spinning up %d worker processes...', MAX_WORKERS)
    results_list = []
    failed_tasks = []
    chunksize = max(1, min(25, total_tasks // (MAX_WORKERS * 4)))

    with concurrent.futures.ProcessPoolExecutor(
        max_workers=MAX_WORKERS,
        initializer=init_worker,
        initargs=(tiff_map,),
    ) as executor:
        for count, (plot_id, month_label, metrics, err) in enumerate(
            executor.map(process_nri_plot, tasks, chunksize=chunksize), 1
        ):
            if err is not None:
                failed_tasks.append((plot_id, month_label, err))
            elif metrics is not None:
                results_list.append((plot_id, month_label, metrics))

            if count % 50 == 0 or count == total_tasks:
                logger.info(
                    '  Progress: %d / %d tasks (%d succeeded, %d failed)',
                    count,
                    total_tasks,
                    len(results_list),
                    len(failed_tasks),
                )

    if failed_tasks:
        logger.warning('Failed tasks: %d', len(failed_tasks))
        for plot_id, month_label, err in failed_tasks[:15]:
            logger.warning('  Plot_ID %s (%s) failed -> %s', plot_id, month_label, err)
        if len(failed_tasks) > 15:
            logger.warning('  ...and %d more failures.', len(failed_tasks) - 15)

    results_list.sort(key=lambda item: (item[0], 0 if item[1] == 'May_2019' else 1))

    logger.info('Constructing output feature class: %s', OUT_NRI_PLOTS)
    temp_out = r'memory\temp_nri_sampling_fc'
    if arcpy.Exists(temp_out):
        arcpy.management.Delete(temp_out)

    arcpy.management.CreateFeatureclass('memory', 'temp_nri_sampling_fc', 'POLYGON', spatial_reference=sr_utm12n)

    field_defs = [
        ['Plot_ID', 'LONG'],
        ['Month', 'TEXT', '', 15],
    ] + [[f, 'DOUBLE'] for f in METRIC_FIELDS]
    arcpy.management.AddFields(temp_out, field_defs)

    insert_fields = ['SHAPE@', 'Plot_ID', 'Month'] + METRIC_FIELDS
    with arcpy.da.InsertCursor(temp_out, insert_fields) as icursor:
        for plot_id, month_label, metrics in results_list:
            icursor.insertRow([shapes_dict[plot_id], plot_id, month_label] + metrics)

    arcpy.management.CopyFeatures(temp_out, OUT_NRI_PLOTS)
    arcpy.management.Delete(temp_out)

    out_csv_path = os.path.join(CSV_FOLDER, OUT_CSV_NAME)
    if arcpy.Exists(out_csv_path):
        arcpy.management.Delete(out_csv_path)

    logger.info('Exporting table to %s', out_csv_path)
    arcpy.conversion.ExportTable(in_table=OUT_NRI_PLOTS, out_table=out_csv_path)

    elapsed = time.perf_counter() - start_time
    logger.info(
        'Done in %.1f seconds. Saved %d rows (%d unique plots x 2 seasons) to %s and %s. Log: %s',
        elapsed,
        len(results_list),
        unique_plots,
        OUT_NRI_PLOTS,
        out_csv_path,
        LOG_FILE,
    )
