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
# Swap this path depending on whether you are running Sentinel-2 (10m) or Landsat (30m)
INPUT_GEE_SHAPEFILE = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject\Data\SRER_Model_Grid_Input_Shp\SRER_Grid.shp'

# Two 5cm classified mosaics
MAY_TIFF = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject\Data\SRER_Classified_May_2019_UTM12N_Mosaic.tif'
SEP_TIFF = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject\Data\SRER_Classified_Sep_2019_UTM12N_Mosaic.tif'

# Update output name per sensor if you want to keep Sentinel-2 and Landsat outputs separate
OUTPUT_FC = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject\MyProject.gdb\SRER_Grid_FeatureClass'
LOG_FILE = r'C:\Users\andre\Documents\ArcGIS\Projects\MyProject\SRER_Grid_Processing.log'

MONTH_FIELD_NAME = 'month'

# 'auto' detects 10m Sentinel-2 vs 30m Landsat and edge offset (0m or 15m) from polygon geometry.
# You can also force 'sentinel2' or 'landsat' if desired.
GRID_MODE = 'auto'

# Keep worker count modest when using arcpy inside workers to avoid RAM/license contention
MAX_WORKERS = min(6, os.cpu_count() or 1)

# Class codes (0 is reserved as the safe NoData sentinel across all raster pixel types)
NODATA_SENTINEL = 0
HERB_VALUE = 1
WOODY_VALUE = 2
BARE_VALUE = 3
SHADOW_VALUE = 4
VALID_CLASSES = (HERB_VALUE, WOODY_VALUE, BARE_VALUE, SHADOW_VALUE)

# 8-connectivity kernel matching Google Earth Engine's "eightConnected: true"
STRUCTURE_8 = np.ones((3, 3), dtype=np.int8)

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

        # Convert shadow (4) to herbaceous (1) strictly in memory for calculations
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

        # --- 3. Mean Fetch (Obstacles = 0, NoData excluded as false obstacles) ---
        if not np.any(is_obstacle):
            # 100% bare cell: no vegetation obstacle exists inside this grid cell
            mean_fetch_exact = None
        else:
            # EDT computes distance from True (non-obstacle) to nearest False (herb/woody obstacle)
            dist_array = distance_transform_edt(~is_obstacle) * c_size
            mean_fetch_exact = float(np.mean(dist_array[valid_mask]))

        # --- 4. Herb-to-Woody Ratio ---
        herb_woody_ratio = float(herb_pixels / woody_pixels) if woody_pixels > 0 else None

        # --- 5. Canopy Gap Fractions (contiguous bins + exact valid transect length) ---
        # Every valid pixel is traversed once horizontally and once vertically
        total_transect_length_m = 2.0 * valid_pixels * c_size

        h_gaps = extract_gap_lengths_m(is_bare, c_size)
        v_gaps = extract_gap_lengths_m(is_bare.T, c_size)
        all_gaps = np.round(np.concatenate((h_gaps, v_gaps)), 4)

        if all_gaps.size > 0:
            f_0_24 = float(np.sum(all_gaps[all_gaps < 0.25]) / total_transect_length_m * 100.0)
            f_25_50 = float(np.sum(all_gaps[(all_gaps >= 0.25) & (all_gaps <= 0.50)]) / total_transect_length_m * 100.0)
            f_51_100 = float(np.sum(all_gaps[(all_gaps > 0.50) & (all_gaps <= 1.00)]) / total_transect_length_m * 100.0)
            f_101_200 = float(np.sum(all_gaps[(all_gaps > 1.00) & (all_gaps <= 2.00)]) / total_transect_length_m * 100.0)
            f_gt_200 = float(np.sum(all_gaps[all_gaps > 2.00]) / total_transect_length_m * 100.0)
        else:
            f_0_24 = f_25_50 = f_51_100 = f_101_200 = f_gt_200 = 0.0

        metrics = [
            bgr_percent,
            lpi_percent,
            mean_fetch_exact,
            herb_woody_ratio,
            f_0_24,
            f_25_50,
            f_51_100,
            f_101_200,
            f_gt_200,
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
    logger = logging.getLogger('srer_grid')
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

    if month_norm in {'5', '05', 'may'}:
        return 'may'
    if month_norm in {'9', '09', 'sep', 'sept', 'september'}:
        return 'sep'
    return None


def snap_coord(val, step, offset):
    """Snap a single UTM coordinate to the nearest grid edge: k * step + offset."""
    return round((val - offset) / step) * step + offset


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
                f'Check input shapefile or set GRID_MODE explicitly.'
            )
    else:
        raise ValueError(f'Invalid GRID_MODE "{grid_mode}". Use "auto", "sentinel2", or "landsat".')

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


# ====================================================================
# MAIN EXECUTION BLOCK
# ====================================================================
if __name__ == '__main__':
    start_time = time.perf_counter()
    logger = setup_logging(LOG_FILE)

    arcpy.ResetEnvironments()
    arcpy.env.overwriteOutput = True

    tiff_map = {'may': MAY_TIFF, 'sep': SEP_TIFF}

    # --- 1. Validate both GeoTIFFs before touching the geodatabase ---
    cell_size = validate_mosaics(tiff_map, logger)

    # --- 2. Project directly to the output Feature Class ---
    logger.info('Projecting %s to WGS 84 UTM Zone 12N -> %s', INPUT_GEE_SHAPEFILE, OUTPUT_FC)
    spatial_ref_wgs84 = arcpy.SpatialReference(32612)
    arcpy.management.Project(
        in_dataset=INPUT_GEE_SHAPEFILE,
        out_dataset=OUTPUT_FC,
        out_coor_system=spatial_ref_wgs84,
    )

    # --- 3. Auto-detect Sentinel-2 (10m) vs Landsat (30m) grid and phase offset ---
    sensor_name, grid_size, x_offset, y_offset = detect_grid_spec(
        OUTPUT_FC, logger, grid_mode=GRID_MODE
    )

    new_fields = [
        'BGR_pct', 'LPI_pct', 'Fetch_m', 'Herb_Woody_Ratio',
        'Gap_0_24', 'Gap_25_50', 'Gap_51_100', 'Gap_101_200', 'Gap_gt_200',
        'Herb_pct', 'Woody_pct',
    ]
    arcpy.management.AddFields(OUTPUT_FC, [[field, 'DOUBLE'] for field in new_fields])

    # --- 4. Gather grid extents and seasonal routing ---
    logger.info('Reading grid boundaries and seasonal routing...')
    tasks = []
    skipped_month_oids = []
    skipped_geom_oids = []
    max_snap_shift = 0.0

    with arcpy.da.SearchCursor(OUTPUT_FC, ['OID@', 'SHAPE@', MONTH_FIELD_NAME]) as cursor:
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
            MONTH_FIELD_NAME,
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
        'Queued %d %s (%.0fm) cells across %d workers | max snap shift across grid: %.3fm',
        total_cells,
        sensor_name,
        grid_size,
        MAX_WORKERS,
        max_snap_shift,
    )

    if total_cells == 0:
        logger.error('No valid cells queued. Check "%s" field values and input shapefile.', MONTH_FIELD_NAME)
        raise SystemExit(1)

    # --- 5. Multiprocessing with persistent arcpy.Raster handles ---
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
                    'Progress: %d / %d cells processed (%d succeeded, %d failed)',
                    count,
                    total_cells,
                    len(results_dict),
                    len(failed_cells),
                )

    if failed_cells:
        logger.warning('Total failed cells: %d (details written to log file)', len(failed_cells))
        for oid, err in failed_cells[:15]:
            logger.warning('  OID %s failed -> %s', oid, err)
        if len(failed_cells) > 15:
            logger.warning('  ...and %d more failures.', len(failed_cells) - 15)

    # --- 6. Write metrics back to the Feature Class ---
    logger.info('Writing %d completed records back to %s...', len(results_dict), OUTPUT_FC)
    update_fields = ['OID@'] + new_fields
    updated_count = 0

    with arcpy.da.UpdateCursor(OUTPUT_FC, update_fields) as cursor:
        for row in cursor:
            oid = row[0]
            metrics = results_dict.get(oid)
            if metrics is not None:
                row[1:] = metrics
                cursor.updateRow(row)
                updated_count += 1

    elapsed = time.perf_counter() - start_time
    logger.info(
        'Done in %.1f seconds (%s %.0fm). Updated %d / %d queued cells. Full log: %s',
        elapsed,
        sensor_name,
        grid_size,
        updated_count,
        total_cells,
        LOG_FILE,
    )
