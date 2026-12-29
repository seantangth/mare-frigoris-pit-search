"""Helpers for the ESSA inference wrapper: tile reading, geo-referencing,
ground sizes, cut-outs and table writing. No torch in this file.

Part of skylight/infer (RimSight). The model this wrapper runs is ESSA
(Le Corre et al. 2025, Icarus; https://github.com/dlecorre387/Entrances-to-Sub-Surface-Areas,
Apache-2.0). See NOTICE.md in this folder.
"""
from __future__ import annotations

import csv
import hashlib
import math
import os
import re

import numpy as np

MOON_RADIUS_M = 1737400.0
# Same output frame as ESSA.py: longitude/latitude on a 1737.4 km sphere.
MOON_LONLAT_PROJ4 = "+proj=longlat +a=1737400 +b=1737400 +no_defs"

CLASS_NAMES = {1: "skylight", 2: "pit"}

DETECTION_COLUMNS = [
    "det_id", "image_id", "tile_id", "lon", "lat", "confidence", "class", "class_name",
    "size_m", "bbox_w_m", "bbox_h_m", "mask_area_m2", "mask_diam_m", "m_per_px",
    "px_x", "px_y", "bbox_x0", "bbox_y0", "bbox_x1", "bbox_y1",
    "touches_edge", "surround_invalid_frac",
    "cutout", "cutout_marked", "cutout_side_px", "cutout_m_per_px",
]

TILE_COLUMNS = [
    "tile_id", "image_id", "status", "n_detections", "n_empty_mask", "valid_frac",
    "width", "height", "m_per_px", "center_lon", "center_lat", "wkt", "seconds",
    "tile_path", "error",
]

_NAC_RE = re.compile(r"M\d{9,10}[LR][EC]?", re.IGNORECASE)


# ---------------------------------------------------------------- ids, files
def nac_image_id(text):
    """First LROC NAC product id found in `text` ('m181545193re_r02_c01' -> 'M181545193RE'), or None."""
    m = _NAC_RE.search(str(text))
    return m.group(0).upper() if m else None


def image_id_for_tile(path, override=None):
    """Source image id of a tile: the override, else a NAC id in the file name,
    else one in a parent folder name, else None."""
    if override:
        return override
    stem = os.path.splitext(os.path.basename(path))[0]
    found = nac_image_id(stem)
    if found:
        return found
    parent = os.path.dirname(os.path.abspath(path))
    for _ in range(3):
        found = nac_image_id(os.path.basename(parent))
        if found:
            return found
        parent = os.path.dirname(parent)
    return None


def list_tiles(tiles_dir=None, tile_list=None):
    """Sorted tile paths from a folder (searched recursively for .tif/.tiff) and/or a list
    file (one path per line, or a CSV with a tile_path / path / file column; relative paths
    are relative to the list file)."""
    paths = []
    if tiles_dir:
        if not os.path.isdir(tiles_dir):
            raise FileNotFoundError("tiles folder not found: %s" % tiles_dir)
        for root, _dirs, files in os.walk(tiles_dir):
            for name in files:
                if name.lower().endswith((".tif", ".tiff")) and not name.startswith("."):
                    paths.append(os.path.join(root, name))
    if tile_list:
        base = os.path.dirname(os.path.abspath(tile_list))
        with open(tile_list, newline="", encoding="utf-8-sig") as f:
            lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
        if lines and "," in lines[0] and not lines[0].lower().endswith((".tif", ".tiff")):
            with open(tile_list, newline="", encoding="utf-8-sig") as f:
                rows = list(csv.DictReader(f))
            col = next((c for c in (rows[0].keys() if rows else [])
                        if c.strip().lower() in ("tile_path", "path", "file", "filename", "tile")), None)
            if col is None:
                raise ValueError("tile list CSV needs a tile_path / path / file column")
            lines = [r[col].strip() for r in rows if r.get(col, "").strip()]
        for ln in lines:
            paths.append(ln if os.path.isabs(ln) else os.path.join(base, ln))
    paths = sorted(dict.fromkeys(os.path.normpath(p) for p in paths))
    return paths


def assign_tile_ids(paths):
    """Tile id = file name without extension; when two tiles share a name the parent folder
    is prefixed so ids (and cut-out file names) stay unique."""
    stems = [os.path.splitext(os.path.basename(p))[0] for p in paths]
    dup = {s for s in stems if stems.count(s) > 1}
    ids = []
    for p, s in zip(paths, stems):
        if s in dup:
            s = "%s__%s" % (os.path.basename(os.path.dirname(os.path.abspath(p))), s)
        ids.append(re.sub(r"[^A-Za-z0-9._-]+", "_", s))
    if len(set(ids)) != len(ids):
        raise ValueError("tile ids are not unique even with the parent folder name; rename the tiles")
    return ids


def file_digests(path):
    """(md5, sha256) of a file."""
    m, s = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            m.update(chunk)
            s.update(chunk)
    return m.hexdigest(), s.hexdigest()


# ---------------------------------------------------------------- tiles
class Tile:
    """One GeoTIFF tile: pixels, validity mask and pixel <-> lon/lat conversion."""

    def __init__(self, path, band=1, nodata_value=None):
        import rasterio

        self.path = path
        with rasterio.open(path) as ds:
            if ds.count < 1:
                raise ValueError("no raster band")
            if ds.count != 1 and band == 1:
                self.note = "tile has %d bands; band 1 used" % ds.count
            else:
                self.note = ""
            if ds.dtypes[band - 1] != "uint8":
                raise ValueError(
                    "tile is %s, ESSA needs 8-bit (uint8) tiles; convert in preprocessing "
                    "(ESSA used gdal_translate -ot Byte -scale)" % ds.dtypes[band - 1])
            self.array = ds.read(band)
            self.height, self.width = self.array.shape
            self.transform = ds.transform
            self.crs = ds.crs
            tag = ds.nodatavals[band - 1]
            has_mask_info = tag is not None or any(
                "alpha" in str(ci).lower() for ci in ds.colorinterp) or bool(
                    getattr(ds, "mask_flag_enums", None) and any(
                        "per_dataset" in str(fl).lower() for fl in ds.mask_flag_enums[band - 1]))
            if nodata_value is not None:
                self.valid = self.array != nodata_value
                self.valid_source = "pixels != %s" % nodata_value
            elif has_mask_info:
                self.valid = ds.dataset_mask() > 0
                self.valid_source = "GeoTIFF nodata tag / mask"
            else:
                # ESSA's own tiles carry no nodata tag and empty areas are 0.
                self.valid = self.array != 0
                self.valid_source = "pixels != 0 (no nodata tag)"
        if self.crs is None or self.transform.is_identity:
            raise ValueError("tile has no geo-referencing (CRS / transform); ESSA output needs GeoTIFF tiles")
        self._to_lonlat = None

    # pixel coordinates: x to the right, y down, pixel (0, 0) covers [0, 1) x [0, 1)
    def pixel_to_lonlat(self, xs, ys):
        """Lists of pixel x, y -> lists of lon (-180..180, east positive), lat in degrees."""
        xs = [float(v) for v in np.atleast_1d(xs)]
        ys = [float(v) for v in np.atleast_1d(ys)]
        px, py = [], []
        for x, y in zip(xs, ys):
            mx, my = self.transform * (x, y)
            px.append(mx)
            py.append(my)
        if self.crs.is_geographic:
            lon, lat = px, py
        else:
            from rasterio.crs import CRS
            from rasterio.warp import transform as warp_transform
            if self._to_lonlat is None:
                self._to_lonlat = CRS.from_proj4(MOON_LONLAT_PROJ4)
            lon, lat = warp_transform(self.crs, self._to_lonlat, px, py)
        lon = [((v + 180.0) % 360.0) - 180.0 for v in lon]
        if not all(math.isfinite(v) for v in lon + list(lat)):
            raise ValueError("could not convert tile coordinates to lon/lat (CRS: %s)" % self.crs)
        return lon, list(lat)

    def footprint_wkt(self):
        lon, lat = self.pixel_to_lonlat([0, self.width, self.width, 0], [0, 0, self.height, self.height])
        lon = unwrap_lons(lon)
        pts = list(zip(lon, lat)) + [(lon[0], lat[0])]
        return "POLYGON ((%s))" % ", ".join("%.7f %.7f" % p for p in pts)

    def m_per_px(self, x, y):
        """Ground size of one pixel at pixel position (x, y): (east-west, north-south) in metres."""
        lon, lat = self.pixel_to_lonlat([x - 0.5, x + 0.5, x, x], [y, y, y - 0.5, y + 0.5])
        return (haversine_m(lon[0], lat[0], lon[1], lat[1]),
                haversine_m(lon[2], lat[2], lon[3], lat[3]))


def unwrap_lons(lons):
    """Shift longitudes so a ring crossing the 180 degree meridian stays contiguous."""
    out = [lons[0]]
    for v in lons[1:]:
        while v - out[0] > 180.0:
            v -= 360.0
        while v - out[0] < -180.0:
            v += 360.0
        out.append(v)
    return out


def haversine_m(lon1, lat1, lon2, lat2, radius=MOON_RADIUS_M):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dl = math.radians(lon2 - lon1)
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * radius * math.asin(min(1.0, math.sqrt(a)))


# ---------------------------------------------------------------- detections
def describe_detection(tile, box, mask_bin, edge_px=2):
    """Geo-reference one detection.
    box = (x0, y0, x1, y1) in tile pixels; mask_bin = boolean array of the tile's shape
    (or None: the box centre is used). Returns a dict of the geometry columns."""
    x0, y0, x1, y1 = [float(v) for v in box]
    n_mask = int(mask_bin.sum()) if mask_bin is not None else 0
    if n_mask > 0:
        rows, cols = np.nonzero(mask_bin)
        cx, cy = float(cols.mean()) + 0.5, float(rows.mean()) + 0.5
    else:
        cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    xm, ym = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    lon, lat = tile.pixel_to_lonlat([cx, x0, x1, xm, xm], [cy, ym, ym, y0, y1])
    w_m = haversine_m(lon[1], lat[1], lon[2], lat[2])
    h_m = haversine_m(lon[3], lat[3], lon[4], lat[4])
    mx, my = tile.m_per_px(cx, cy)
    area = n_mask * mx * my
    return {
        "lon": "%.7f" % lon[0], "lat": "%.7f" % lat[0],
        "size_m": "%.1f" % max(w_m, h_m), "bbox_w_m": "%.1f" % w_m, "bbox_h_m": "%.1f" % h_m,
        "mask_area_m2": "%.1f" % area, "mask_diam_m": "%.1f" % (2.0 * math.sqrt(area / math.pi)),
        "m_per_px": "%.4f" % ((mx + my) / 2.0),
        "px_x": "%.1f" % cx, "px_y": "%.1f" % cy,
        "bbox_x0": "%.1f" % x0, "bbox_y0": "%.1f" % y0, "bbox_x1": "%.1f" % x1, "bbox_y1": "%.1f" % y1,
        "touches_edge": int(x0 <= edge_px or y0 <= edge_px
                            or x1 >= tile.width - edge_px or y1 >= tile.height - edge_px),
        "surround_invalid_frac": "%.3f" % surround_invalid_frac(tile.valid, (x0, y0, x1, y1)),
    }


def surround_invalid_frac(valid, box, factor=3.0):
    """Share of invalid (no-data) pixels in a window `factor` times the box, the box itself
    excluded. The inside is left out on purpose: a pit's own shadow can be as dark as no-data."""
    h, w = valid.shape
    x0, y0, x1, y1 = box
    cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    half = max(x1 - x0, y1 - y0) * factor / 2.0
    wx0, wy0 = max(0, int(math.floor(cx - half))), max(0, int(math.floor(cy - half)))
    wx1, wy1 = min(w, int(math.ceil(cx + half))), min(h, int(math.ceil(cy + half)))
    if wx1 <= wx0 or wy1 <= wy0:
        return 0.0
    win = valid[wy0:wy1, wx0:wx1]
    inside = np.zeros_like(win, dtype=bool)
    bx0, by0 = max(wx0, int(math.floor(x0))) - wx0, max(wy0, int(math.floor(y0))) - wy0
    bx1, by1 = min(wx1, int(math.ceil(x1))) - wx0, min(wy1, int(math.ceil(y1))) - wy0
    inside[by0:by1, bx0:bx1] = True
    ring = ~inside
    n = int(ring.sum())
    return float((~win[ring]).sum()) / n if n else 0.0


# ---------------------------------------------------------------- cut-outs
def cutout_window(tile_w, tile_h, box, min_px=256, pad_factor=4.0):
    """Square window (x0, y0, side) around a box: side = max(min_px, pad_factor x longest box
    side), kept inside the tile."""
    x0, y0, x1, y1 = box
    side = int(math.ceil(max(min_px, pad_factor * max(x1 - x0, y1 - y0))))
    side = max(1, min(side, tile_w, tile_h))
    cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    wx = int(round(cx - side / 2.0))
    wy = int(round(cy - side / 2.0))
    wx = max(0, min(wx, tile_w - side))
    wy = max(0, min(wy, tile_h - side))
    return wx, wy, side


def save_cutouts(array, box, clean_path, marked_path=None, min_px=256, pad_factor=4.0, out_px=512):
    """Write a small greyscale PNG around a detection (and a copy with the box drawn).
    Returns (side_px, scale) where scale = output pixels per tile pixel."""
    from PIL import Image, ImageDraw

    h, w = array.shape
    wx, wy, side = cutout_window(w, h, box, min_px, pad_factor)
    crop = Image.fromarray(np.ascontiguousarray(array[wy:wy + side, wx:wx + side]))
    scale = 1.0
    if out_px and side != out_px:
        scale = out_px / float(side)
        crop = crop.resize((out_px, out_px), Image.BICUBIC if scale > 1 else Image.LANCZOS)
    os.makedirs(os.path.dirname(clean_path), exist_ok=True)
    crop.save(clean_path, optimize=True)
    if marked_path:
        os.makedirs(os.path.dirname(marked_path), exist_ok=True)
        marked = crop.copy()
        draw = ImageDraw.Draw(marked)
        bx0, by0 = (box[0] - wx) * scale, (box[1] - wy) * scale
        bx1, by1 = (box[2] - wx) * scale, (box[3] - wy) * scale
        draw.rectangle([bx0 - 3, by0 - 3, bx1 + 3, by1 + 3], outline=0)
        draw.rectangle([bx0 - 2, by0 - 2, bx1 + 2, by1 + 2], outline=255)
        marked.save(marked_path, optimize=True)
    return side, scale


# ---------------------------------------------------------------- tables
def read_rows(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_rows(path, columns, rows):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    os.replace(tmp, path)


class Appender:
    """Append rows to a CSV, writing the header when the file is new, flushing every row."""

    def __init__(self, path, columns):
        new = not os.path.exists(path) or os.path.getsize(path) == 0
        self._f = open(path, "a", newline="", encoding="utf-8")
        self._w = csv.DictWriter(self._f, fieldnames=columns, extrasaction="ignore")
        if new:
            self._w.writeheader()
            self._f.flush()

    def write(self, row):
        self._w.writerow(row)
        self._f.flush()

    def close(self):
        self._f.close()
