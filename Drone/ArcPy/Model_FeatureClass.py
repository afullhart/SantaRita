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
PROJECT_DIR = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject'
OUT_GDB = os.path.join(PROJECT_DIR, 'MyProject.gdb')
DATA_DIR = os.path.join(PROJECT_DIR, 'Data')
LOG_FILE = os.path.join(PROJECT_DIR, 'Model_FeatureClass_Processing.log')

# Two 5cm classified mosaics
MAY_TIFF = os.path.join(DATA_DIR, 'SRER_Classified_May_2019_UTM12N_Mosaic.tif')
SEP_TIFF = os.path.join(DATA_DIR, 'SRER_Classified_Sep_2019_UTM12N_Mosaic.tif')

# Configure one or both sensor shapefiles. Missing files are skipped with a warning,
# and each sensor writes to its own Feature Class and CSV to prevent overwrites.
SENSOR_JOBS = [
    {
        'label': 'Landsat_30m',
        'input_shp': os.path.join(DATA_DIR, 'SRER_Grid_LandSat', 'SRER_Grid_LandSat.shp'),
        'output_fc': os.path.join(OUT_GDB, 'SRER_Grid_LS_30m_FC'),
        'output_csv': os.path.join(DATA_DIR, 'SRER_Grid_LS_30m_Model.csv'),
        'grid_mode': 'auto',  # 'auto', 'landsat', or 'sentinel2'
    },
    {
        'label': 'Sentinel2_10m',
        'input_shp': os.path.join(DATA_DIR, 'SRER_Grid_Sent2', 'SRER_Grid_Sent2.shp'),
        'output_fc': os.path.join(OUT_GDB, 'SRER_Grid_S2_10m_FC'),
        'output_csv': os.path.join(DATA_DIR, 'SRER_Grid_S2_10m_Model.csv'),
        'grid_mode': 'auto',
    },
]

MONTH_FIELD_NAME = 'month'  # Matched case-insensitively (e.g., 'month' or 'Month')
EXPORT_CSV = True

# Set True to remove legacy GEE structural fields so only consistent ArcPy metrics remain
DROP_LEGACY_GEE_FIELDS = True
LEGACY_GEE_FIELDS = ('BGR', 'LPI', 'MFT', 'Herb_Woody')

# Keep worker count modest when using arcpy inside workers to avoid RAM/license contention
MAX_WORKERS = min(6, os.cpu_count() or 1)

# Class codes (0 is reserved as the safe NoData sentinel across all raster pixel types)
NODATA_SENTINEL = 0
HERB_VALUE = 1
WOODY_VALUE = 2
BARE_VALUE = 3
SHADOW_VALUE = 4
VALID_CLASSES = (HERB_VALUE, WOODY_VALUE, BARE_VALUE, SHADOW_VALUE)

# 8-connectivity kernel matching RandomLines, RandomPoints, Sampling, and GEE's eightConnected: true
STRUCTURE_8 = np.ones((3, 3), dtype=np.int8)

METRIC_FIELDS = [
    'BGR_pct', 'LPI_pct', 'Fetch_m', 'Herb_Woody_Ratio',
    'Gap_0_24', 'Gap_25_50', 'Gap_51_100', 'Gap_101_200', 'Gap_gt_200',
    'Herb_pct', 'Woody_pct',
]

# Per-worker cached arcpy.Raster handles and extents (populated by init_worker)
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
    """Compute cover, LPI, fetch, herb/woody ratio, and gap fractions for one cell."""
    oid, xmin, ymin, xmax, ymax, season_key, c_size = data_packet

    try:
        ras, (r_xmin, r_ymin, r_xmax, r_ymax) = _RASTERS[season_key]

        # Clamp requested window to mosaic extent so RasterToNumPyArray never reads out of bounds
        ixmin = max(xmin, r_xmin)
        iymin = max(ymin, r_ymin)
        ixmax = min(xmax, r_xmax)
        iymax = min(ymax, r_ymax)

        if ixmax <= ixmin or iymax <= iymin:
            return oid, None, 'Cell extent falls outside mosaic bounds'

        ncols = int(round((ixmax - ixmin) / c_size))
        nrows = int(round((iymax - iymin) / c_size))

        if ncols <= 0 or nrows <= 0:
            return oid, None, f'Degenerate raster window ({ncols}x{nrows})'

        lower_left = arcpy.Point(ixmin, iymin)

        # nodata_to_value=0 is safe for U4, U8, S8, U16, S16, and float rasters without overflow
        data = arcpy.RasterToNumPyArray(
            ras,
            lower_left_corner=lower_left,
            ncols=ncols,
            nrows=nrows,
            nodata_to_value=NODATA_SENTINEL,
        ).copy()

        if data.ndim == 3:
            data = data[0]

        if data.size == 0:
            return oid, None, 'Empty array returned by RasterToNumPyArray'

        # Restrict valid pixels strictly to recognized classes (1=herb, 2=woody, 3=bare, 4=shadow)
        valid_mask = np.isin(data, VALID_CLASSES)
        valid_pixels = int(np.count_nonzero(valid_mask))

        if valid_pixels == 0:
            return oid, None, 'No valid classified pixels inside cell extent'

        # Convert shadow (4) to herbaceous (1) strictly in memory for all calculations
        data[data == SHADOW_VALUE] = HERB_VALUE

        is_bare = (data == BARE_VALUE) & valid_mask
        is_herb = (data == HERB_VALUE) & valid_mask
        is_woody = (data == WOODY_VALUE) & valid_mask
        is_obstacle = is_herb | is_woody

        bare_pixels = int(np.count_nonzero(is_bare))
        herb_pixels = int(np.count_nonzero(is_herb))
        woody_pixels = int(np.count_nonzero(is_woody))

        # --- 1. Cover Percentages (over valid pixels only) ---
        bgr_percent = float((bare_pixels / valid_pixels) * 100.0)
        herb_percent = float((herb_pixels / valid_pixels) * 100.0)
        woody_percent = float((woody_pixels / valid_pixels) * 100.0)

        # --- 2. Largest Patch Index (8-connected) ---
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

        # --- 3. Mean Fetch (1-pixel padded exterior barrier; NoData excluded as false obstacles) ---
        # Matches RandomLines_FeatureClass.py, RandomPoints_FeatureClass.py, and Sampling_FeatureClass.py
        padded_edt = np.pad(~is_obstacle, pad_width=1, mode='constant', constant_values=False)
        dist_array = distance_transform_edt(padded_edt)[1:-1, 1:-1] * c_size
        mean_fetch_exact = float(np.mean(dist_array[valid_mask]))

        # --- 4. Herb-to-Woody Ratio ---
        herb_woody_ratio = float(herb_pixels / woody_pixels) if woody_pixels > 0 else None

        # --- 5. Canopy Gap Fractions (contiguous bins + exact valid transect length) ---
        total_transect_length_m = 2.0 * valid_pixels * c_size
        h_gaps = extract_gap_lengths_m(is_bare, c_size)
        v_gaps = extract_gap_lengths_m(is_bare.T, c_size)
        gap_fracs = bin_gap_fractions(np.concatenate((h_gaps, v_gaps)), total_transect_length_m)

        metrics = [
            bgr_percent,
            lpi_percent,
            mean_fetch_exact,
            herb_woody_ratio,
            *gap_fracs,
            herb_percent,
            woody_percent,
        ]
        return oid, metrics, None

    except Exception as exc:
        return oid, None, f'{type(exc).__name__}: {exc}'


# ====================================================================
# MAIN HELPERS
# ====================================================================
def setup_logging(log_path):
    logger = logging.getLogger('srer_model_grid')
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


def parse_season_key(month_val):
    """Map numeric, float-encoded, or text month attributes to 'may' or 'sep'."""
    if month_val is None:
        return None
    try:
        month_norm = str(int(float(month_val)))
    except (ValueError, TypeError):
        month_norm = str(month_val).strip().lower()

    if month_norm in {'5', '05', 'may', 'may_2019'}:
        return 'may'
    if month_norm in {'9', '09', 'sep', 'sept', 'september', 'sep_2019', 'sept_2019'}:
        return 'sep'
    return None


def snap_coord(val, step, offset):
    """Snap a single UTM coordinate to the nearest grid edge: k * step + offset."""
    return round((val - offset) / step) * step + offset


def resolve_field_name(fc_path, target_name):
    """Resolve an attribute field name case-insensitively."""
    target_lower = target_name.lower()
    for fld in arcpy.ListFields(fc_path):
        if fld.name.lower() == target_lower:
            return fld.name
    return None


def detect_grid_spec(fc_path, logger, grid_mode='auto', sample_limit=500):
    """
    Detect Sentinel-2 (10m) vs Landsat (30m) cell spacing and UTM edge phase offset
    (e.g., 0m for Sentinel-2 or 15m/0m for Landsat Collection 2).
    """
    widths, heights = [], []
    xs, ys = [], []

    with arcpy.da.SearchCursor(fc_path, ['SHAPE@']) as cursor:
        for idx, (geom,) in enumerate(cursor):
            if geom is None:
                continue
            ext = geom.extent
            widths.append(ext.width)
            heights.append(ext.height)
            xs.extend((ext.XMin, ext.XMax))
            ys.extend((ext.YMin, ext.YMax))
            if idx + 1 >= sample_limit:
                break

    if not widths:
        raise ValueError(f'No valid polygon geometries found in {fc_path}')

    med_w = float(np.median(widths))
    med_h = float(np.median(heights))
    mode = grid_mode.strip().lower()

    if mode == 'sentinel2':
        sensor_name, grid_size, candidate_offsets = 'Sentinel-2', 10.0, (0.0,)
    elif mode == 'landsat':
        sensor_name, grid_size, candidate_offsets = 'Landsat', 30.0, (0.0, 15.0)
    elif mode == 'auto':
        if abs(med_w - 10.0) <= 2.0 and abs(med_h - 10.0) <= 2.0:
            sensor_name, grid_size, candidate_offsets = 'Sentinel-2', 10.0, (0.0,)
        elif abs(med_w - 30.0) <= 4.0 and abs(med_h - 30.0) <= 4.0:
            sensor_name, grid_size, candidate_offsets = 'Landsat', 30.0, (0.0, 15.0)
        else:
            raise ValueError(
                f'Could not auto-detect 10m Sentinel-2 or 30m Landsat grid '
                f'(median polygon size: {med_w:.2f}m x {med_h:.2f}m). '
                f'Check input shapefile or set grid_mode explicitly.'
            )
    else:
        raise ValueError(f'Invalid grid_mode "{grid_mode}". Use "auto", "sentinel2", or "landsat".')

    xs_arr = np.asarray(xs, dtype=np.float64)
    ys_arr = np.asarray(ys, dtype=np.float64)

    def best_offset(coords):
        best_off, best_med_err = None, float('inf')
        for off in candidate_offsets:
            snapped = np.round((coords - off) / grid_size) * grid_size + off
            med_err = float(np.median(np.abs(coords - snapped)))
            if med_err < best_med_err:
                best_med_err = med_err
                best_off = off
        return best_off, best_med_err

    x_offset, med_x_err = best_offset(xs_arr)
    y_offset, med_y_err = best_offset(ys_arr)

    logger.info(
        'Grid profile: %s (%.0fm) | median raw size=%.2fm x %.2fm | '
        'snap offsets: X=%.1fm (med drift %.3fm), Y=%.1fm (med drift %.3fm)',
        sensor_name,
        grid_size,
        med_w,
        med_h,
        x_offset,
        med_x_err,
        y_offset,
        med_y_err,
    )

    if med_x_err > 1.0 or med_y_err > 1.0:
        logger.warning(
            'High median snap drift detected (X=%.3fm, Y=%.3fm). '
            'Verify polygon alignment and CRS before trusting snapped bounds.',
            med_x_err,
            med_y_err,
        )

    return sensor_name, grid_size, x_offset, y_offset


def validate_mosaics(tiff_map, logger):
    """Verify CRS, square pixels, NoData conflict, and matching resolution using ArcPy."""
    ref_epsg = None
    ref_cell_size = None

    for key, path in tiff_map.items():
        if not os.path.exists(path):
            raise FileNotFoundError(f'Missing mosaic for "{key}": {path}')

        ras = arcpy.Raster(path)
        sr = ras.spatialReference
        if sr is None or sr.name == 'Unknown':
            raise ValueError(f'Mosaic "{key}" has no defined CRS: {path}')

        nodata = ras.noDataValue
        if nodata in VALID_CLASSES:
            raise ValueError(
                f'Mosaic "{key}" has nodata={nodata}, which conflicts with valid class codes {VALID_CLASSES}.'
            )

        epsg = sr.factoryCode
        if epsg != 32612:
            logger.warning(
                'Mosaic "%s" reports EPSG=%s (%s), expected 32612 (WGS 84 UTM 12N).',
                key,
                epsg,
                sr.name,
            )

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
            nodata,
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


def run_sensor_job(job, cell_size, tiff_map, logger):
    """Project one sensor grid shapefile, compute metrics in parallel, update FC, and optionally export CSV."""
    job_start = time.perf_counter()
    label_name = job['label']
    input_shp = job['input_shp']
    output_fc = job['output_fc']
    output_csv = job.get('output_csv')
    grid_mode = job.get('grid_mode', 'auto')

    logger.info('=' * 64)
    logger.info('Starting job: %s', label_name)

    if not arcpy.Exists(input_shp):
        logger.warning('Input shapefile not found for %s: %s. Skipping.', label_name, input_shp)
        return False

    # --- 1. Project directly to the sensor-specific output Feature Class ---
    logger.info('Projecting %s -> %s (EPSG:32612)', input_shp, output_fc)
    spatial_ref_wgs84 = arcpy.SpatialReference(32612)
    arcpy.management.Project(
        in_dataset=input_shp,
        out_dataset=output_fc,
        out_coor_system=spatial_ref_wgs84,
    )

    # --- 2. Resolve month field name case-insensitively ---
    month_field = resolve_field_name(output_fc, MONTH_FIELD_NAME)
    if month_field is None:
        raise ValueError(f'Field "{MONTH_FIELD_NAME}" not found in {output_fc}')

    # --- 3. Auto-detect Sentinel-2 (10m) vs Landsat (30m) grid and phase offset ---
    sensor_name, grid_size, x_offset, y_offset = detect_grid_spec(
        output_fc, logger, grid_mode=grid_mode
    )

    # --- 4. Optionally drop legacy GEE ground-cover columns to avoid confusion ---
    if DROP_LEGACY_GEE_FIELDS:
        existing_fields = {f.name.lower(): f.name for f in arcpy.ListFields(output_fc)}
        to_delete = [
            existing_fields[name.lower()]
            for name in LEGACY_GEE_FIELDS
            if name.lower() in existing_fields
        ]
        if to_delete:
            logger.info('Dropping legacy GEE structural fields: %s', to_delete)
            arcpy.management.DeleteField(output_fc, to_delete)

    # --- 5. Add only missing ArcPy metric fields (avoids duplicate-field warnings) ---
    existing_by_lower = {f.name.lower(): f for f in arcpy.ListFields(output_fc)}
    fields_to_add = []
    resolved_metric_fields = []

    for field_name in METRIC_FIELDS:
        match = existing_by_lower.get(field_name.lower())
        if match is None:
            fields_to_add.append([field_name, 'DOUBLE'])
            resolved_metric_fields.append(field_name)
        else:
            if match.type not in ('Double', 'Single'):
                logger.warning(
                    'Existing field "%s" has type "%s" (expected Double). Values may be truncated.',
                    match.name,
                    match.type,
                )
            resolved_metric_fields.append(match.name)

    if fields_to_add:
        arcpy.management.AddFields(output_fc, fields_to_add)

    # --- 6. Gather snapped grid extents and seasonal routing ---
    logger.info('Reading grid boundaries and seasonal routing using field "%s"...', month_field)
    tasks = []
    skipped_month_oids = []
    skipped_geom_oids = []
    max_snap_shift = 0.0

    with arcpy.da.SearchCursor(output_fc, ['OID@', 'SHAPE@', month_field]) as cursor:
        for oid, geom, month_val in cursor:
            season_key = parse_season_key(month_val)
            if season_key is None:
                skipped_month_oids.append((oid, month_val))
                continue

            if geom is None:
                skipped_geom_oids.append(oid)
                continue

            ext = geom.extent
            min_x = snap_coord(ext.XMin, grid_size, x_offset)
            min_y = snap_coord(ext.YMin, grid_size, y_offset)
            max_x = snap_coord(ext.XMax, grid_size, x_offset)
            max_y = snap_coord(ext.YMax, grid_size, y_offset)

            if max_x <= min_x or max_y <= min_y:
                skipped_geom_oids.append(oid)
                continue

            shift = max(
                abs(ext.XMin - min_x),
                abs(ext.YMin - min_y),
                abs(ext.XMax - max_x),
                abs(ext.YMax - max_y),
            )
            if shift > max_snap_shift:
                max_snap_shift = shift

            tasks.append((oid, min_x, min_y, max_x, max_y, season_key, cell_size))

    if skipped_month_oids:
        logger.warning(
            'Skipped %d features due to unrecognized "%s" values. Samples: %s',
            len(skipped_month_oids),
            month_field,
            skipped_month_oids[:10],
        )
    if skipped_geom_oids:
        logger.warning(
            'Skipped %d features due to empty/collapsed geometry after snapping. Samples: %s',
            len(skipped_geom_oids),
            skipped_geom_oids[:10],
        )

    total_cells = len(tasks)
    logger.info(
        'Queued %d %s (%.0fm) cells across %d workers | max snap shift: %.3fm',
        total_cells,
        sensor_name,
        grid_size,
        MAX_WORKERS,
        max_snap_shift,
    )

    if total_cells == 0:
        logger.error('No valid cells queued for %s. Check "%s" field values.', label_name, month_field)
        return False

    # --- 7. Multiprocessing with persistent arcpy.Raster handles ---
    results_dict = {}
    failed_cells = []
    chunksize = max(1, min(100, total_cells // (MAX_WORKERS * 8)))

    with concurrent.futures.ProcessPoolExecutor(
        max_workers=MAX_WORKERS,
        initializer=init_worker,
        initargs=(tiff_map,),
    ) as executor:
        for count, (oid, metrics, err) in enumerate(
            executor.map(process_grid_cell, tasks, chunksize=chunksize), 1
        ):
            if err is not None:
                failed_cells.append((oid, err))
            elif metrics is not None:
                results_dict[oid] = metrics

            if count % 1000 == 0 or count == total_cells:
                logger.info(
                    '  Progress (%s): %d / %d cells (%d succeeded, %d failed)',
                    label_name,
                    count,
                    total_cells,
                    len(results_dict),
                    len(failed_cells),
                )

    if failed_cells:
        logger.warning('Total failed cells for %s: %d', label_name, len(failed_cells))
        for oid, err in failed_cells[:15]:
            logger.warning('  OID %s failed -> %s', oid, err)
        if len(failed_cells) > 15:
            logger.warning('  ...and %d more failures.', len(failed_cells) - 15)

    # --- 8. Write metrics back to the Feature Class ---
    logger.info('Writing %d completed records back to %s...', len(results_dict), output_fc)
    update_fields = ['OID@'] + resolved_metric_fields
    updated_count = 0

    with arcpy.da.UpdateCursor(output_fc, update_fields) as cursor:
        for row in cursor:
            oid = row[0]
            metrics = results_dict.get(oid)
            if metrics is not None:
                row[1:] = metrics
                cursor.updateRow(row)
                updated_count += 1

    # --- 9. Optional CSV export ---
    if EXPORT_CSV and output_csv:
        if arcpy.Exists(output_csv):
            arcpy.management.Delete(output_csv)
        logger.info('Exporting attribute table to %s', output_csv)
        arcpy.conversion.ExportTable(in_table=output_fc, out_table=output_csv)

    job_elapsed = time.perf_counter() - job_start
    logger.info(
        'Finished %s (%s %.0fm) in %.1f seconds. Updated %d / %d queued cells.',
        label_name,
        sensor_name,
        grid_size,
        job_elapsed,
        updated_count,
        total_cells,
    )
    return True


# ====================================================================
# MAIN EXECUTION BLOCK
# ====================================================================
if __name__ == '__main__':
    start_time = time.perf_counter()
    logger = setup_logging(LOG_FILE)

    arcpy.ResetEnvironments()
    arcpy.env.overwriteOutput = True

    tiff_map = {'may': MAY_TIFF, 'sep': SEP_TIFF}

    # Validate both GeoTIFFs once up front
    cell_size = validate_mosaics(tiff_map, logger)

    completed = 0
    for job in SENSOR_JOBS:
        if run_sensor_job(job, cell_size, tiff_map, logger):
            completed += 1

    total_elapsed = time.perf_counter() - start_time
    logger.info(
        'All jobs finished (%d / %d completed) in %.1f seconds. Full log: %s',
        completed,
        len(SENSOR_JOBS),
        total_elapsed,
        LOG_FILE,
    )
