#!/usr/bin/env python3
"""Cut an 8-bit map-projected raster into fixed-size GeoTIFF tiles.

Input: a single-band, 8-bit, north-up, map-projected raster (a GeoTIFF written
by gdal_translate, or an 8-bit ISIS cube). 0 is treated as "no data": after the
8-bit conversion 0 stands both for pixels outside the image and for the darkest
pixels, so "valid fraction" below really means "share of pixels that are not 0".
Output: <prefix>_rRRR_cCCC.tif tiles (8-bit, single band, exactly TILE x TILE
pixels, georeferenced, 0 = no data), a tiles.csv manifest and a JSON summary.

--resampling none (what the driver uses by default): the input already has the
wanted pixel size and is only cut into windows, nothing is resampled. Any other
choice resamples the input to --res first.

Edge tiles are padded with 0 so that every tile has the full size: the ESSA
inference script refuses any tile that is not exactly 2048 x 2048. The padding
and the --min-valid cut are choices made here; the ESSA authors' rule for edge
tiles is not published.

Needs rasterio and numpy. Exit codes: 0 ok, 2 bad input, 1 anything else.
"""
import argparse
import csv
import json
import math
import os
import subprocess
import sys

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_BAD_INPUT = 2

MOON_RADIUS_M = 1737400.0
RESAMPLING_CHOICES = ("none", "auto", "average", "cubic", "cubic_spline", "bilinear", "lanczos", "nearest")
SAME_SIZE_TOLERANCE = 1e-4        # relative difference in pixel size that still counts as "the same"
MANIFEST_FIELDS = [
    "tile", "row", "col", "x_off", "y_off", "valid_fraction", "mean_dn",
    "ulx", "uly", "lrx", "lry", "center_lon", "center_lat",
]


class BadInput(Exception):
    pass


def plan_grid(left, top, pixel_w, pixel_h, src_width, src_height, res, tile, overlap):
    """Work out the output grid.

    The grid starts at the top-left corner of the source, has square pixels of
    `res` metres, and is padded on the right and bottom so that it holds a whole
    number of tiles. Returns a dict of sizes.
    """
    if res <= 0 or tile <= 0:
        raise BadInput("resolution and tile size must be positive")
    if overlap < 0 or overlap >= tile:
        raise BadInput("overlap must be at least 0 and smaller than the tile size")
    out_w = max(1, int(math.ceil(src_width * pixel_w / res - 1e-6)))
    out_h = max(1, int(math.ceil(src_height * pixel_h / res - 1e-6)))
    step = tile - overlap
    n_cols = max(1, int(math.ceil((out_w - overlap) / float(step))))
    n_rows = max(1, int(math.ceil((out_h - overlap) / float(step))))
    return {
        "left": left, "top": top, "res": res, "tile": tile, "overlap": overlap, "step": step,
        "out_width": out_w, "out_height": out_h,
        "n_cols": n_cols, "n_rows": n_rows,
        "padded_width": (n_cols - 1) * step + tile,
        "padded_height": (n_rows - 1) * step + tile,
    }


def choose_resampling(name, native_res, res):
    """auto: copy when the sizes match, average when shrinking, cubic when enlarging."""
    if name != "auto":
        return name
    ratio = res / native_res
    if abs(ratio - 1.0) < 1e-6:
        return "nearest"
    return "average" if ratio > 1.0 else "cubic"


def dn_statistics(hist):
    """Summary of the non-zero grey levels from a 256-bin count."""
    total = int(hist[1:].sum())
    out = {"nonzero_pixels": total, "distinct_nonzero_values": int((hist[1:] > 0).sum()),
           "share_at_255": (float(hist[255]) / total) if total else 0.0,
           "top_level": None, "top_level_share": 0.0}
    if total:
        out["top_level"] = int(hist[1:].argmax()) + 1
        out["top_level_share"] = float(hist[1:].max()) / total
        running = 0
        want = {"p01": 0.01 * total, "p50": 0.50 * total, "p99": 0.99 * total}
        for dn in range(1, 256):
            running += int(hist[dn])
            for key in list(want):
                if running >= want[key]:
                    out[key] = dn
                    del want[key]
    return out


def geographic_crs(crs):
    """A longitude/latitude CRS on the same body as `crs` (falls back to the Moon sphere)."""
    from rasterio.crs import CRS
    radius = None
    try:
        d = crs.to_dict()
        if "R" in d:
            radius = float(d["R"])
        elif "a" in d:
            radius = float(d["a"])
    except Exception:
        radius = None
    if not radius or radius <= 0:
        radius = MOON_RADIUS_M
    return CRS.from_proj4("+proj=longlat +R=%.3f +no_defs" % radius), radius


def open_source(path, scratch_dir=None):
    """Open the raster with rasterio; if that fails, convert it with gdal_translate and retry."""
    import rasterio
    try:
        return rasterio.open(path), path, None
    except Exception as first_error:  # noqa: BLE001 - report and try the fallback
        if not scratch_dir:
            raise
        alt = os.path.join(scratch_dir, os.path.basename(path) + ".converted.tif")
        try:
            subprocess.run(["gdal_translate", "-q", "-of", "GTiff", path, alt], check=True)
        except Exception as second_error:  # noqa: BLE001
            raise BadInput("cannot open %s with rasterio (%s) and gdal_translate also failed (%s)"
                           % (path, first_error, second_error))
        return rasterio.open(alt), alt, str(first_error)


def run(args):
    try:
        import numpy as np
        import rasterio
        from rasterio.enums import Resampling
        from rasterio.transform import Affine
        from rasterio.vrt import WarpedVRT
        from rasterio.warp import transform as warp_transform
        from rasterio.windows import Window
    except ImportError as e:
        raise BadInput("rasterio and numpy are required for the tile step: %s" % e)

    os.makedirs(args.out_dir, exist_ok=True)
    src, opened_path, open_note = open_source(args.input, args.scratch_dir)
    with src:
        if src.count != 1:
            raise BadInput("expected one band, found %d" % src.count)
        if src.dtypes[0] != "uint8":
            raise BadInput("expected 8-bit data, found %s" % src.dtypes[0])
        if src.crs is None:
            raise BadInput("the input has no map projection")
        t = src.transform
        if abs(t.b) > 1e-9 or abs(t.d) > 1e-9 or t.a <= 0 or t.e >= 0:
            raise BadInput("the input is not north-up (transform %r)" % (tuple(t)[:6],))
        native_w, native_h = t.a, -t.e
        native_res = math.sqrt(native_w * native_h)
        cut_only = args.resampling == "none"
        if cut_only:
            for side in (native_w, native_h):
                if abs(side / args.res - 1.0) > SAME_SIZE_TOLERANCE:
                    raise BadInput("--resampling none needs an input that already has %s m pixels; "
                                   "this one has %.6f x %.6f m" % (args.res, native_w, native_h))
            # keep the input's own grid exactly: no pixel is moved or recomputed
            grid = plan_grid(t.c, t.f, 1.0, 1.0, src.width, src.height, 1.0, args.tile, args.overlap)
            grid["res"] = args.res
            dst_transform = Affine(native_w, 0.0, t.c, 0.0, -native_h, t.f)
            resampling_name = "none"
        else:
            grid = plan_grid(t.c, t.f, native_w, native_h, src.width, src.height,
                             args.res, args.tile, args.overlap)
            resampling_name = choose_resampling(args.resampling, native_res, args.res)
            dst_transform = Affine(args.res, 0.0, grid["left"], 0.0, -args.res, grid["top"])
        geo_crs, radius = geographic_crs(src.crs)

        summary = {
            "input": args.input, "opened": opened_path, "open_note": open_note,
            "native_pixel_m": [native_w, native_h], "target_pixel_m": args.res,
            "resampling": resampling_name, "grid": grid,
            "source_size": [src.width, src.height],
            "crs_wkt": src.crs.to_wkt(), "crs_proj4": src.crs.to_proj4(), "body_radius_m": radius,
            "tiles_written": 0, "tiles_skipped_empty": 0, "tiles": [],
        }

        vrt = None
        if not cut_only:
            vrt = WarpedVRT(src, crs=src.crs, transform=dst_transform,
                            width=grid["padded_width"], height=grid["padded_height"],
                            resampling=getattr(Resampling, resampling_name),
                            # No no-data value is declared for the resampling itself, so 0 is averaged
                            # as plain black. After the 8-bit conversion 0 also stands for the darkest
                            # pixels, and those must be averaged like any other pixel. (Declaring 0 as
                            # no-data here would make GDAL skip shadow pixels, or turn computed zeros
                            # into 1.) Padding outside the source is still 0, and the tiles are tagged
                            # with no-data = 0.
                            src_nodata=None, nodata=None, dtype="uint8")

        def read_block(x_off, y_off, width, height):
            """Pixels of the output grid; anything outside the source is 0."""
            if vrt is not None:
                return vrt.read(1, window=Window(x_off, y_off, width, height))
            block = np.zeros((height, width), dtype=np.uint8)
            x1, y1 = min(x_off + width, src.width), min(y_off + height, src.height)
            if x1 > x_off and y1 > y_off:
                block[:y1 - y_off, :x1 - x_off] = src.read(1, window=Window(x_off, y_off, x1 - x_off, y1 - y_off))
            return block

        try:
            rows = []
            valid_sum = 0.0
            hist = np.zeros(256, dtype=np.int64)
            for r in range(grid["n_rows"]):
                for c in range(grid["n_cols"]):
                    x_off, y_off = c * grid["step"], r * grid["step"]
                    arr = read_block(x_off, y_off, args.tile, args.tile)
                    if arr.shape != (args.tile, args.tile):
                        raise RuntimeError("tile r%d c%d came back as %r" % (r, c, arr.shape))
                    hist += np.bincount(arr.ravel(), minlength=256)
                    valid = arr != 0
                    frac = float(valid.mean())
                    if frac < args.min_valid:
                        summary["tiles_skipped_empty"] += 1
                        continue
                    name = "%s_r%03d_c%03d.tif" % (args.prefix, r, c)
                    tile_transform = dst_transform * Affine.translation(x_off, y_off)
                    profile = {
                        "driver": "GTiff", "width": args.tile, "height": args.tile, "count": 1,
                        "dtype": "uint8", "crs": src.crs, "transform": tile_transform, "nodata": 0,
                    }
                    if args.compress != "none":
                        profile["compress"] = args.compress
                    with rasterio.open(os.path.join(args.out_dir, name), "w", **profile) as dst:
                        dst.write(arr, 1)
                    ulx, uly = tile_transform * (0, 0)
                    lrx, lry = tile_transform * (args.tile, args.tile)
                    cx, cy = tile_transform * (args.tile / 2.0, args.tile / 2.0)
                    try:
                        lon, lat = warp_transform(src.crs, geo_crs, [cx], [cy])
                        lon, lat = float(lon[0]), float(lat[0])
                    except Exception:  # noqa: BLE001 - coordinates are a convenience only
                        lon, lat = float("nan"), float("nan")
                    rows.append({
                        "tile": name, "row": r, "col": c, "x_off": x_off, "y_off": y_off,
                        "valid_fraction": "%.4f" % frac,
                        "mean_dn": "%.2f" % (float(arr[valid].mean()) if frac > 0 else 0.0),
                        "ulx": "%.3f" % ulx, "uly": "%.3f" % uly, "lrx": "%.3f" % lrx, "lry": "%.3f" % lry,
                        "center_lon": "%.6f" % lon, "center_lat": "%.6f" % lat,
                    })
                    valid_sum += frac
                    summary["tiles_written"] += 1

            if args.check_point:
                summary["check_point"] = check_point(args, read_block, src.crs, geo_crs, dst_transform, grid,
                                                     warp_transform, rasterio)
        finally:
            if vrt is not None:
                vrt.close()

        with open(os.path.join(args.out_dir, "tiles.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS)
            w.writeheader()
            w.writerows(rows)
        summary["tiles"] = [row["tile"] for row in rows]
        summary["mean_valid_fraction"] = (valid_sum / len(rows)) if rows else 0.0
        summary["dn"] = dn_statistics(hist)

    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=1, sort_keys=True)
    dn = summary["dn"]
    print("tiles written: %d, skipped as empty: %d, grid %d x %d, resampling %s"
          % (summary["tiles_written"], summary["tiles_skipped_empty"],
             grid["n_cols"], grid["n_rows"], resampling_name))
    print("grey levels of the non-zero pixels: %d distinct, 1%% / 50%% / 99%% at %s / %s / %s, %.2f%% at 255"
          % (dn["distinct_nonzero_values"], dn.get("p01"), dn.get("p50"), dn.get("p99"), 100.0 * dn["share_at_255"]))
    if dn["nonzero_pixels"] and dn["top_level_share"] > args.max_level_share:
        raise BadInput("the 8-bit image is flat: %.1f%% of its non-zero pixels have the single grey level %d. "
                       "The stretch to 8 bits went wrong (for example a special pixel value was taken as the "
                       "minimum). Use --max-level-share 1 to accept such an image."
                       % (100.0 * dn["top_level_share"], dn["top_level"]))
    return summary


def check_point(args, read_block, src_crs, geo_crs, dst_transform, grid, warp_transform, rasterio):
    """Say which tile holds a given longitude/latitude and save a small picture around it."""
    lon, lat = args.check_point
    info = {"lon": lon, "lat": lat, "inside": False}
    xs, ys = warp_transform(geo_crs, src_crs, [lon], [lat])
    col_f, row_f = ~dst_transform * (xs[0], ys[0])
    info["grid_col"], info["grid_row"] = float(col_f), float(row_f)
    if not (0 <= col_f < grid["out_width"] and 0 <= row_f < grid["out_height"]):
        return info
    info["inside"] = True
    step, tile = grid["step"], grid["tile"]
    tc = min(int(col_f // step), grid["n_cols"] - 1)
    tr = min(int(row_f // step), grid["n_rows"] - 1)
    info["tile"] = "%s_r%03d_c%03d.tif" % (args.prefix, tr, tc)
    info["tile_exists"] = os.path.exists(os.path.join(args.out_dir, info["tile"]))
    info["pixel_in_tile"] = [float(col_f - tc * step), float(row_f - tr * step)]
    half = args.check_size // 2
    x0 = int(min(max(0, round(col_f) - half), max(0, grid["padded_width"] - args.check_size)))
    y0 = int(min(max(0, round(row_f) - half), max(0, grid["padded_height"] - args.check_size)))
    w = min(args.check_size, grid["padded_width"])
    h = min(args.check_size, grid["padded_height"])
    crop = read_block(x0, y0, w, h)
    png = os.path.join(args.out_dir, "%s_check_point.png" % args.prefix)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # a PNG has no georeferencing; rasterio warns about that
        with rasterio.open(png, "w", driver="PNG", width=w, height=h, count=1, dtype="uint8") as dst:
            dst.write(crop, 1)
    aux = png + ".aux.xml"
    if os.path.exists(aux):
        os.remove(aux)
    info["crop_png"] = os.path.basename(png)
    info["crop_origin"] = [x0, y0]
    info["crop_valid_fraction"] = float((crop != 0).mean())
    return info


def parse_point(text):
    try:
        lon, lat = [float(v) for v in text.split(",")]
    except Exception:
        raise argparse.ArgumentTypeError("expected LON,LAT in degrees, e.g. -56.9323,13.0184")
    if not (-360.0 <= lon <= 360.0 and -90.0 <= lat <= 90.0):
        raise argparse.ArgumentTypeError("longitude or latitude out of range")
    return lon, lat


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="8-bit map-projected raster (GeoTIFF or ISIS cube)")
    p.add_argument("--out-dir", required=True, help="folder for the tiles and tiles.csv")
    p.add_argument("--prefix", required=True, help="tile file name prefix, normally the product id")
    p.add_argument("--res", type=float, default=1.5, help="output pixel size in metres (default 1.5)")
    p.add_argument("--tile", type=int, default=2048, help="tile size in pixels (default 2048)")
    p.add_argument("--overlap", type=int, default=0, help="overlap between neighbouring tiles in pixels (default 0)")
    p.add_argument("--min-valid", type=float, default=0.05,
                   help="skip tiles whose share of data pixels is below this (default 0.05)")
    p.add_argument("--resampling", choices=RESAMPLING_CHOICES, default="auto",
                   help="none = the input already has --res pixels, only cut it; "
                        "auto = average when shrinking, cubic when enlarging")
    p.add_argument("--compress", choices=("deflate", "lzw", "none"), default="deflate")
    p.add_argument("--max-level-share", type=float, default=0.98,
                   help="fail when more than this share of the non-zero pixels has one single grey level "
                        "(default 0.98; 1 switches the check off)")
    p.add_argument("--check-point", type=parse_point, default=None,
                   help="LON,LAT of a feature to locate; a small PNG around it is saved")
    p.add_argument("--check-size", type=int, default=256, help="side of the check picture in pixels")
    p.add_argument("--summary", default=None, help="write a JSON summary here")
    p.add_argument("--scratch-dir", default=None,
                   help="where a converted copy may be written if rasterio cannot open the input")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        run(args)
    except BadInput as e:
        print("tile_geotiff: bad input: %s" % e, file=sys.stderr)
        return EXIT_BAD_INPUT
    except Exception as e:  # noqa: BLE001 - one clear line, then a non-zero exit
        print("tile_geotiff: failed: %s: %s" % (type(e).__name__, e), file=sys.stderr)
        return EXIT_ERROR
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
