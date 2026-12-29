#!/usr/bin/env python3
"""Write SYNTHETIC GeoTIFF tiles (not lunar data) with dark ellipses at known lon/lat, to try
run_essa.py's geo-referencing, tables and cut-outs without the ESSA weights.

    python make_synthetic_tiles.py --out /tmp/synth_tiles
    python run_essa.py --tiles /tmp/synth_tiles --out /tmp/synth_out --stub-detector

The tiles are 8-bit, one band, equirectangular on a 1737.4 km sphere, like the tiles the
preprocessing step is meant to deliver. The fake image id M999999999LE is not a real product.
Part of skylight/infer (RimSight); see NOTICE.md.
"""
from __future__ import annotations

import argparse
import csv
import math
import os

import numpy as np

R = 1737400.0


def eqc_forward(lon, lat, lon0, lat_ts):
    return (R * math.radians(lon - lon0) * math.cos(math.radians(lat_ts)), R * math.radians(lat))


def eqc_inverse(x, y, lon0, lat_ts):
    return (lon0 + math.degrees(x / (R * math.cos(math.radians(lat_ts)))), math.degrees(y / R))


def make_tiles(out_dir, lon=-56.9323, lat=13.0184, n_rows=2, n_cols=2, tile_size=2048,
               m_per_px=1.5, image_id="M999999999LE", seed=7, pits_per_tile=2):
    """Returns the list of truth rows (dicts). Tile r00_c00 of the grid holds a pit exactly at
    (lon, lat); the last tile is half no-data; one extra all-zero tile is added."""
    import rasterio
    from rasterio.crs import CRS
    from rasterio.transform import from_origin

    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)
    lat_ts, lon0 = round(lat), round(lon)
    crs = CRS.from_proj4("+proj=eqc +lat_ts=%s +lat_0=0 +lon_0=%s +x_0=0 +y_0=0 +a=%s +b=%s +units=m +no_defs"
                         % (lat_ts, lon0, R, R))
    cx, cy = eqc_forward(lon, lat, lon0, lat_ts)
    span = tile_size * m_per_px
    # grid origin (upper-left) chosen so the target sits at pixel (700.5, 900.5) of tile r00_c00
    gx0 = cx - 700.5 * m_per_px
    gy0 = cy + 900.5 * m_per_px
    truth = []
    yy, xx = np.mgrid[0:tile_size, 0:tile_size]
    for r in range(n_rows):
        for c in range(n_cols):
            tile_id = "%s_r%02d_c%02d" % (image_id, r, c)
            x_ul, y_ul = gx0 + c * span, gy0 - r * span
            base = 120 + 25 * np.sin(xx / 310.0 + r) * np.cos(yy / 270.0 + c)
            img = np.clip(base + rng.normal(0, 12, base.shape), 40, 255)
            spots = []
            if r == 0 and c == 0:
                spots.append((700.5, 900.5, 53.0, 40.0))  # semi-axes in px: 80 m x 60 m at 1.5 m/px
            for _ in range(pits_per_tile):
                a, b = rng.uniform(8, 40), rng.uniform(8, 40)
                for _try in range(50):
                    px, py = rng.uniform(150, tile_size - 150), rng.uniform(150, tile_size - 150)
                    if all(math.hypot(px - s[0], py - s[1]) > 4 * (max(a, b) + max(s[2], s[3])) for s in spots):
                        spots.append((px, py, a, b))
                        break
            last = (r == n_rows - 1 and c == n_cols - 1)
            for px, py, a, b in spots:
                if last and px > tile_size / 2:
                    px = tile_size - px  # keep pits in the valid half
                inside = ((xx + 0.5 - px) / a) ** 2 + ((yy + 0.5 - py) / b) ** 2 <= 1.0
                img[inside] = rng.uniform(4, 14)
                rows_, cols_ = np.nonzero(inside)
                mx, my = x_ul + (cols_.mean() + 0.5) * m_per_px, y_ul - (rows_.mean() + 0.5) * m_per_px
                plon, plat = eqc_inverse(mx, my, lon0, lat_ts)
                truth.append({"name": "SYN_%s_%d" % (tile_id[-7:], len(truth)), "tile_id": tile_id,
                              "image_id": image_id, "lon": "%.8f" % plon, "lat": "%.8f" % plat,
                              "width_m": "%.2f" % ((cols_.max() - cols_.min() + 1) * m_per_px
                                                   * math.cos(math.radians(plat)) / math.cos(math.radians(lat_ts))),
                              "height_m": "%.2f" % ((rows_.max() - rows_.min() + 1) * m_per_px),
                              "n_px": int(inside.sum())})
            img = img.astype(np.uint8)
            if last:
                img[:, tile_size // 2:] = 0  # no-data half, as at the edge of an image strip
            with rasterio.open(os.path.join(out_dir, tile_id + ".tif"), "w", driver="GTiff", width=tile_size,
                               height=tile_size, count=1, dtype="uint8", crs=crs,
                               transform=from_origin(x_ul, y_ul, m_per_px, m_per_px), compress="deflate") as ds:
                ds.write(img, 1)
    empty_id = "%s_r%02d_c%02d" % (image_id, n_rows, 0)
    with rasterio.open(os.path.join(out_dir, empty_id + ".tif"), "w", driver="GTiff", width=tile_size,
                       height=tile_size, count=1, dtype="uint8", crs=crs,
                       transform=from_origin(gx0, gy0 - n_rows * span, m_per_px, m_per_px), compress="deflate") as ds:
        ds.write(np.zeros((tile_size, tile_size), dtype=np.uint8), 1)
    with open(os.path.join(out_dir, "synthetic_truth.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(truth[0].keys()))
        w.writeheader()
        w.writerows(truth)
    return truth


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--lon", type=float, default=-56.9323)
    ap.add_argument("--lat", type=float, default=13.0184)
    ap.add_argument("--rows", type=int, default=2)
    ap.add_argument("--cols", type=int, default=2)
    ap.add_argument("--tile-size", type=int, default=2048)
    ap.add_argument("--m-per-px", type=float, default=1.5)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    t = make_tiles(a.out, a.lon, a.lat, a.rows, a.cols, a.tile_size, a.m_per_px, seed=a.seed)
    print("wrote %d synthetic tiles (+1 empty) and %d fake pits to %s" % (a.rows * a.cols, len(t), a.out))
