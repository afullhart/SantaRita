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
# Update PROJECT_DIR / GDB_NAME to 'MyProject' if you moved these feature classes there
PROJECT_DIR = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject1'
GDB_NAME = 'MyProject1.gdb'

OUT_GDB = os.path.join(PROJECT_DIR, GDB_NAME)
DATA_DIR = os.path.join(PROJECT_DIR, 'Data')
LOG_FILE = os.path.join(PROJECT_DIR, 'RandomLines_Processing.log')

# --- INPUT FOOTPRINTS ---
IN_NRI_PLOTS = os.path.join(OUT_GDB, 'SRER_NRI_Plots_110m')
IN_GRID_10M = os.path.join(OUT_GDB, 'SRER_Grid_10m')
IN_GRID_30M = os.path.join(OUT_GDB, 'SRER_Grid_30m')

# --- OUTPUT FEATURE CLASSES (Random Lines Base) ---
OUT_NRI_PLOTS = os.path.join(OUT_GDB, 'SRER_NRI_Plots_110m_RandomLines')
OUT_GRID_10M = os.path.join(OUT_GDB, 'SRER_Grid_10m_RandomLines')
OUT_GRID_30M = os.path.join(OUT_GDB, 'SRER_Grid_30m_RandomLines')

# --- TWO 5cm CLASSIFIED MOSAICS ---
MAY_TIFF = os.path.join(DATA_DIR, 'SRER_Classified_May_2019_UTM12N_Mosaic.tif')
SEP_TIFF = os.path.join(DATA_DIR, 'SRER_Classified_Sep_2019_UTM12N_Mosaic.tif')

# --- SAMPLING DESIGN INCREMENTS ---
PT_INCS = [3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 200, 300, 500, 700, 1000, 5000, 10000]
LN_INCS = [3, 5, 7, 10, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 1500, 3000]

# --- PROCESSING & CLASS SETTINGS ---
MAX_WORKERS = min(6, os.cpu_count() or 1)
BASE_SEED = 20260101  # Ensures reproducible, independent RNG streams across CPU cores
CIRCLE_RADIUS_M = 55.0

NODATA_SENTINEL = 0
HERB_VALUE = 1
WOODY_VALUE = 2
BARE_VALUE = 3
SHADOW_VALUE = 4
VALID_CLASSES = (HERB_VALUE, WOODY_VALUE, BARE_VALUE, SHADOW_VALUE)

# 8-connectivity kernel matching Model_FeatureClass.py and GEE's eightConnected: true
STRUCTURE_8 = np.ones((3, 3), dtype=np.int8)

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


def extract_gap_lengths_m(mask_2d, cell_size):
    """Vectorized run-length extraction along rows of a 2D boolean mask."""
    padded = np.pad(mask_2d, ((0, 0), (1, 1)), mode='constant', constant_values=False)
    diffs = np.diff(padded.astype(np.int8), axis=1)
    starts = np.nonzero(diffs == 1)[1]
    ends = np.nonzero(diffs == -1)[1]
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


def process_grid_cell(data_packet):
    """Compute exact 2D metrics, 1m radial point samples, and continuous radial CGF for one plot-season."""
    plot_id, season, cx, cy, xmin, ymin, xmax, ymax, season_key, c_size, is_circle = data_packet

    try:
        ras, (r_xmin, r_ymin, r_xmax, r_ymax) = _RASTERS[season_key]

        # Clamp read bounds to the mosaic extent so RasterToNumPyArray stays in bounds
        ixmin = max(xmin, r_xmin)
        iymin = max(ymin, r_ymin)
        ixmax = min(xmax, r_xmax)
        iymax = min(ymax, r_ymax)

        if ixmax <= ixmin or iymax <= iymin:
            return plot_id, season, None, 'Plot extent falls outside mosaic bounds'

        ncols = int(round((ixmax - ixmin) / c_size))
        nrows = int(round((iymax - iymin) / c_size))

        if ncols <= 0 or nrows <= 0:
            return plot_id, season, None, f'Degenerate raster window ({ncols}x{nrows})'

        lower_left = arcpy.Point(ixmin, iymin)

        # nodata_to_value=0 avoids overflow on U8 mosaics; valid pixels filtered explicitly below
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
            return plot_id, season, None, 'Empty array returned by RasterToNumPyArray'

        # --- PLOT GEOMETRY MASK ---
        if is_circle:
            # Center circle on the true polygon centroid (pixel-center coordinates)
            Y, X = np.ogrid[:actual_rows, :actual_cols]
            top_y = iymin + actual_rows * c_size
            center_c = (cx - ixmin) / c_size - 0.5
            center_r = (top_y - cy) / c_size - 0.5
            dist_from_center = np.hypot(X - center_c, Y - center_r) * c_size
            plot_mask = dist_from_center <= CIRCLE_RADIUS_M
        else:
            plot_mask = np.ones((actual_rows, actual_cols), dtype=bool)

        # Restrict valid pixels to recognized classes (1=herb, 2=woody, 3=bare, 4=shadow) inside plot
        valid_mask = plot_mask & np.isin(data, VALID_CLASSES)
        valid_pixels = int(np.count_nonzero(valid_mask))

        if valid_pixels == 0:
            return plot_id, season, None, 'No valid classified pixels inside plot'

        # Reclassify shadow (4) to herbaceous (1) strictly in memory for all calculations
        data[data == SHADOW_VALUE] = HERB_VALUE

        is_bare = (data == BARE_VALUE) & valid_mask
        is_herb = (data == HERB_VALUE) & valid_mask
        is_woody = (data == WOODY_VALUE) & valid_mask
        is_obstacle = is_herb | is_woody

        bare_pixels = int(np.count_nonzero(is_bare))
        herb_pixels = int(np.count_nonzero(is_herb))
        woody_pixels = int(np.count_nonzero(is_woody))

        # ==========================================
        # 1. EXACT 2D METRICS
        # ==========================================
        bgr_percent = float((bare_pixels / valid_pixels) * 100.0)
        herb_pct_exact = float((herb_pixels / valid_pixels) * 100.0)
        woody_pct_exact = float((woody_pixels / valid_pixels) * 100.0)
        hw_ratio_exact = float(herb_pixels / woody_pixels) if woody_pixels > 0 else None

        # Largest Patch Index (8-connected)
        if bare_pixels > 0:
            labeled_array, num_features = label(is_bare, structure=STRUCTURE_8)
            if num_features > 0:
                counts = np.bincount(labeled_array.ravel())
                max_patch_pixels = int(counts[1:].max()) if counts.size > 1 else 0
                lpi_percent = float((max_patch_pixels / valid_pixels) * 100.0)
            else:
                lpi_percent = 0.0
        else:
            lpi_percent = 0.0

        # Mean Fetch with ALL plot edges (10m square, 30m square, and 55m circle)
        # treated uniformly as vegetation barriers via a 1-pixel False exterior pad.
        # Internal NoData pixels remain True so they never act as false obstacles.
        edt_input = (~is_obstacle) & plot_mask
        padded_edt = np.pad(edt_input, pad_width=1, mode='constant', constant_values=False)
        dist_array = distance_transform_edt(padded_edt)[1:-1, 1:-1] * c_size
        mean_fetch_exact = float(np.mean(dist_array[valid_mask]))

        # Exact Exhaustive Canopy Gap Fractions (vectorized, exact valid transect length)
        total_transect_length_m = 2.0 * valid_pixels * c_size
        h_gaps = extract_gap_lengths_m(is_bare, c_size)
        v_gaps = extract_gap_lengths_m(is_bare.T, c_size)
        exact_gap_fracs = bin_gap_fractions(np.concatenate((h_gaps, v_gaps)), total_transect_length_m)

        output_metrics = [
            bgr_percent,
            lpi_percent,
            mean_fetch_exact,
            hw_ratio_exact,
            herb_pct_exact,
            woody_pct_exact,
            *exact_gap_fracs,
        ]

        # Deterministic, independent RNG per (plot_id, season)
        season_salt = 1 if season_key == 'may' else 2
        rng = np.random.default_rng([BASE_SEED, int(plot_id), season_salt])

        valid_y, valid_x = np.nonzero(valid_mask)
        num_valid_starts = valid_y.size
        max_diag_px = int(np.ceil(np.hypot(actual_rows, actual_cols))) + 2

        # ==========================================
        # 2. 1M INTERVAL RANDOM LINE SAMPLING (0-360 Radials)
        # ==========================================
        step_px_1m = 1.0 / c_size
        max_pt_steps = int(np.ceil(max_diag_px / step_px_1m)) + 2
        pt_step_offsets = np.arange(max_pt_steps, dtype=np.float64) * step_px_1m

        def get_radial_point_samples(target_pts):
            out_bare = np.empty(target_pts, dtype=bool)
            out_fetch = np.empty(target_pts, dtype=np.float64)
            out_herb = np.empty(target_pts, dtype=bool)
            out_woody = np.empty(target_pts, dtype=bool)
            collected = 0

            while collected < target_pts:
                r_idx = rng.integers(0, num_valid_starts)
                cy_px, cx_px = valid_y[r_idx], valid_x[r_idx]
                angle = rng.uniform(0.0, 2.0 * np.pi)

                rem = target_pts - collected
                s = pt_step_offsets[:rem]
                py = np.rint(cy_px + s * np.sin(angle)).astype(np.int32)
                px = np.rint(cx_px + s * np.cos(angle)).astype(np.int32)

                in_bounds = (py >= 0) & (py < actual_rows) & (px >= 0) & (px < actual_cols)
                if not np.all(in_bounds):
                    cut = int(np.argmax(~in_bounds))
                    py, px = py[:cut], px[:cut]

                if py.size == 0:
                    continue

                valid_ray = valid_mask[py, px]
                if not np.all(valid_ray):
                    cut = int(np.argmax(~valid_ray))
                    py, px = py[:cut], px[:cut]

                n = py.size
                if n > 0:
                    out_bare[collected:collected + n] = is_bare[py, px]
                    out_fetch[collected:collected + n] = dist_array[py, px]
                    out_herb[collected:collected + n] = is_herb[py, px]
                    out_woody[collected:collected + n] = is_woody[py, px]
                    collected += n

            return out_bare, out_fetch, out_herb, out_woody

        for n_pts in PT_INCS:
            pts_bare, pts_fetch, pts_herb, pts_woody = get_radial_point_samples(int(n_pts))
            n_total = float(pts_bare.size)

            smpl_bgr = float(np.count_nonzero(pts_bare) / n_total * 100.0)
            smpl_fetch = float(np.mean(pts_fetch))
            smpl_herb_count = int(np.count_nonzero(pts_herb))
            smpl_woody_count = int(np.count_nonzero(pts_woody))

            smpl_hw_ratio = float(smpl_herb_count / smpl_woody_count) if smpl_woody_count > 0 else None
            smpl_herb_pct = float(smpl_herb_count / n_total * 100.0)
            smpl_woody_pct = float(smpl_woody_count / n_total * 100.0)

            output_metrics.extend([smpl_bgr, smpl_fetch, smpl_hw_ratio, smpl_herb_pct, smpl_woody_pct])

        # ==========================================
        # 3. CONTINUOUS RADIAL GAP SAMPLING (0-360 Radials)
        # ==========================================
        px_step_offsets = np.arange(max_diag_px, dtype=np.float64)

        def get_radial_continuous_gaps(target_px):
            collected = 0
            gap_parts = []

            while collected < target_px:
                r_idx = rng.integers(0, num_valid_starts)
                cy_px, cx_px = valid_y[r_idx], valid_x[r_idx]
                angle = rng.uniform(0.0, 2.0 * np.pi)

                rem = target_px - collected
                s = px_step_offsets[:rem]
                py = np.rint(cy_px + s * np.sin(angle)).astype(np.int32)
                px = np.rint(cx_px + s * np.cos(angle)).astype(np.int32)

                in_bounds = (py >= 0) & (py < actual_rows) & (px >= 0) & (px < actual_cols)
                if not np.all(in_bounds):
                    cut = int(np.argmax(~in_bounds))
                    py, px = py[:cut], px[:cut]

                if py.size == 0:
                    continue

                valid_ray = valid_mask[py, px]
                if not np.all(valid_ray):
                    cut = int(np.argmax(~valid_ray))
                    py, px = py[:cut], px[:cut]

                n = py.size
                if n > 0:
                    ray_bare = is_bare[py, px]
                    padded_ray = np.empty(n + 2, dtype=np.int8)
                    padded_ray[0] = 0
                    padded_ray[1:-1] = ray_bare
                    padded_ray[-1] = 0
                    diffs = np.diff(padded_ray)
                    starts = np.nonzero(diffs == 1)[0]
                    ends = np.nonzero(diffs == -1)[0]
                    if starts.size > 0:
                        gap_parts.append((ends - starts).astype(np.float64) * c_size)
                    collected += n

            all_gaps = np.concatenate(gap_parts) if gap_parts else np.empty(0, dtype=np.float64)
            actual_length_m = collected * c_size
            return all_gaps, actual_length_m

        for L_meters in LN_INCS:
            req_px = int(round(L_meters / c_size))
            all_gaps, actual_L = get_radial_continuous_gaps(req_px)
            output_metrics.extend(bin_gap_fractions(all_gaps, actual_L))

        return plot_id, season, output_metrics, None

    except Exception as exc:
        return plot_id, season, None, f'{type(exc).__name__}: {exc}'


# ====================================================================
# MAIN HELPERS
# ====================================================================
def setup_logging(log_path):
    logger = logging.getLogger('srer_random_lines')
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


def build_metric_field_names():
    fields = [
        'BGR_Exact', 'LPI_Exact', 'Fetch_Exact', 'HW_Ratio_Exact', 'Herb_Pct_Exact', 'Woody_Pct_Exact',
        'Gap_0_24_Exact', 'Gap_25_50_Exact', 'Gap_51_100_Exact', 'Gap_101_200_Exact', 'Gap_gt_200_Exact',
    ]
    for pt in PT_INCS:
        fields.extend([
            f'BGR_pt_{pt}', f'Fetch_pt_{pt}', f'HW_Ratio_pt_{pt}',
            f'Herb_Pct_pt_{pt}', f'Woody_Pct_pt_{pt}',
        ])
    for ln in LN_INCS:
        fields.extend([
            f'Gap_0_24_L_{ln}', f'Gap_25_50_L_{ln}', f'Gap_51_100_L_{ln}',
            f'Gap_101_200_L_{ln}', f'Gap_gt_200_L_{ln}',
        ])
    return fields


# ====================================================================
# EXECUTION LOGIC
# ====================================================================
def calculate_metrics_for_fc(in_fc, out_fc, cell_size, tiff_map, logger, is_circle=False):
    fc_name = os.path.basename(out_fc)
    logger.info('=' * 60)
    logger.info('Processing %s (circle=%s)', fc_name, is_circle)

    if not arcpy.Exists(in_fc):
        logger.error('Input feature class does not exist: %s. Skipping.', in_fc)
        return False

    sr_utm12n = arcpy.SpatialReference(32612)
    in_sr = arcpy.Describe(in_fc).spatialReference
    needs_project = (in_sr is None) or (in_sr.factoryCode != 32612)
    if needs_project:
        logger.info('Input CRS is %s; projecting geometries on the fly to EPSG:32612.', in_sr.name if in_sr else 'Unknown')

    # Deduplicate physical plot geometries so each unique plot gets EXACTLY 2 rows (1 May, 1 Sep),
    # even if in_fc already had temporal May/Sep pairs added by Sampling_FeatureClass.py.
    shapes_dict = {}
    seen_geom_keys = set()
    tasks = []
    raw_row_count = 0
    duplicate_count = 0

    with arcpy.da.SearchCursor(in_fc, ['OID@', 'SHAPE@']) as cursor:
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

            # Preserve true footprint extent (no destructive 10m snap on 30m grids or 110m circles)
            tasks.append((plot_id, 'May', cx, cy, ext.XMin, ext.YMin, ext.XMax, ext.YMax, 'may', cell_size, is_circle))
            tasks.append((plot_id, 'Sep', cx, cy, ext.XMin, ext.YMin, ext.XMax, ext.YMax, 'sep', cell_size, is_circle))

    unique_plots = len(shapes_dict)
    total_tasks = len(tasks)
    logger.info(
        'Read %d raw rows -> %d unique plots (%d duplicate rows skipped) -> %d seasonal tasks (%d May, %d Sep).',
        raw_row_count,
        unique_plots,
        duplicate_count,
        total_tasks,
        unique_plots,
        unique_plots,
    )

    if total_tasks == 0:
        logger.warning('No valid geometries found in %s. Skipping.', in_fc)
        return False

    logger.info('Spinning up %d worker processes...', MAX_WORKERS)
    results_list = []
    failed_tasks = []
    chunksize = max(1, min(25, total_tasks // (MAX_WORKERS * 4)))

    with concurrent.futures.ProcessPoolExecutor(
        max_workers=MAX_WORKERS,
        initializer=init_worker,
        initargs=(tiff_map,),
    ) as executor:
        for count, (plot_id, season, metrics, err) in enumerate(
            executor.map(process_grid_cell, tasks, chunksize=chunksize), 1
        ):
            if err is not None:
                failed_tasks.append((plot_id, season, err))
            elif metrics is not None:
                results_list.append((plot_id, season, metrics))

            if count % 250 == 0 or count == total_tasks:
                logger.info(
                    '  Progress: %d / %d tasks (%d succeeded, %d failed)',
                    count,
                    total_tasks,
                    len(results_list),
                    len(failed_tasks),
                )

    if failed_tasks:
        logger.warning('Failed tasks for %s: %d', fc_name, len(failed_tasks))
        for plot_id, season, err in failed_tasks[:15]:
            logger.warning('  Plot_ID %s (%s) failed -> %s', plot_id, season, err)
        if len(failed_tasks) > 15:
            logger.warning('  ...and %d more failures.', len(failed_tasks) - 15)

    # Sort so May and Sep rows for each Plot_ID appear cleanly together
    results_list.sort(key=lambda item: (item[0], 0 if item[1] == 'May' else 1))

    logger.info('Constructing output feature class: %s', out_fc)
    temp_out = r'memory\temp_metrics_fc'
    if arcpy.Exists(temp_out):
        arcpy.management.Delete(temp_out)

    arcpy.management.CreateFeatureclass('memory', 'temp_metrics_fc', 'POLYGON', spatial_reference=sr_utm12n)

    metric_fields = build_metric_field_names()
    field_defs = [
        ['Plot_ID', 'LONG'],
        ['Season', 'TEXT', '', 10],
    ] + [[f, 'DOUBLE'] for f in metric_fields]

    # Single schema call instead of 183 sequential AddField calls
    arcpy.management.AddFields(temp_out, field_defs)

    insert_fields = ['SHAPE@', 'Plot_ID', 'Season'] + metric_fields
    with arcpy.da.InsertCursor(temp_out, insert_fields) as icursor:
        for plot_id, season, metrics in results_list:
            icursor.insertRow([shapes_dict[plot_id], plot_id, season] + metrics)

    arcpy.management.CopyFeatures(temp_out, out_fc)
    arcpy.management.Delete(temp_out)

    logger.info('Saved %d rows (%d unique plots x 2 seasons) to %s.', len(results_list), unique_plots, out_fc)
    return True


if __name__ == '__main__':
    start_time = time.perf_counter()
    logger = setup_logging(LOG_FILE)

    arcpy.ResetEnvironments()
    arcpy.env.overwriteOutput = True

    tiff_map = {'may': MAY_TIFF, 'sep': SEP_TIFF}
    pixel_size = validate_mosaics(tiff_map, logger)

    run_plan = [
        (IN_GRID_10M, OUT_GRID_10M, 'SRER_Grid_10m_RandomLines.csv', False),
        (IN_GRID_30M, OUT_GRID_30M, 'SRER_Grid_30m_RandomLines.csv', False),
        (IN_NRI_PLOTS, OUT_NRI_PLOTS, 'SRER_NRI_Plots_110m_RandomLines.csv', True),
    ]

    completed_exports = []
    for in_fc, out_fc, csv_name, is_circle in run_plan:
        ok = calculate_metrics_for_fc(in_fc, out_fc, pixel_size, tiff_map, logger, is_circle=is_circle)
        if ok:
            completed_exports.append((out_fc, csv_name))

    logger.info('--- Exporting Tables to CSV ---')
    for fc_path, csv_name in completed_exports:
        out_csv_path = os.path.join(DATA_DIR, csv_name)
        if arcpy.Exists(out_csv_path):
            arcpy.management.Delete(out_csv_path)

        logger.info('Exporting %s -> %s', os.path.basename(fc_path), out_csv_path)
        arcpy.conversion.ExportTable(in_table=fc_path, out_table=out_csv_path)

    elapsed = time.perf_counter() - start_time
    logger.info('All Random Line processing and CSV exports completed in %.1f seconds. Log: %s', elapsed, LOG_FILE)
