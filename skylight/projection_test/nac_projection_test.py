#!/usr/bin/env python3
"""nac_preprocess.py plus the same image WITHOUT map projection, for the projection test.

The survey's steps run exactly as before (this file only adds to nac_preprocess.py, it changes no
command). Next to the projected tiles (arm "p") it cuts tiles from the last cube before cam2map
(<ID>.echo.cub: calibrated, still in the camera's own lines and samples):

  arm   pixels                                                         what differs from "p"
  u15   resized to 1.5 m a pixel in both directions, mirrored so that  only the map warp: a turn of some degrees,
        north is up and east is right (no turning, no warping)         terrain shifts, its interpolation, tile limits
  unat  the camera's own pixels, neither resized nor mirrored          the same, plus pixel size, pixel shape and
                                                                       orientation: "just skip the projection"

The 8-bit stretch is the same in all arms: the limits that GDAL chose for the projected image are read
back (the same command written as a VRT gives the scale it uses) and given to the other arms as numbers.
What GDAL would have chosen for the unprojected image itself is recorded for information.

ESSA sees only pixels. So that run_essa.py can be used unchanged and still reports longitude and
latitude, each tile gets a georeference: an affine map fitted to points computed by ISIS campt from the same
camera model and terrain model that cam2map uses. No pixel is moved by it. Its largest error per tile is in
tiles.csv (geo_err_m). As a check, patches of u15 are compared with the projected image at the same coordinates.

Output: <ID>_<arm>_rRRR_cCCC.tif next to each other in tiles/<ID>/, tiles.csv with a column `arm`, and
"projection_test" in products/<ID>.json. The projected tiles are listed in tiles.csv with a checksum but only
kept with PTEST_KEEP_P=1, because the survey already has them.

Settings: PTEST_ARMS (default u15,unat), PTEST_KEEP_P (default 0). Options: those of nac_preprocess.py.
It is called like nac_preprocess.py. For several images at once a job script, not part of the release, put this file in
the place of nac_preprocess.py, which it then finds as nac_base.py.
"""
import csv
import hashlib
import json
import math
import os
import re
import sys

try:
    import nac_base as npp
except ImportError:                                    # in the repository
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "preprocess"))
    import nac_preprocess as npp

R = 1737400.0
RES = 1.5
TILE = 2048
MIN_VALID = 0.05
GRID_SAMPLES = 17
GRID_LINE_STEP = 512
ALL_ARMS = ("u15", "unat")
FIELDS = ["tile", "arm", "in_tar", "row", "col", "x_off", "y_off", "valid_fraction", "mean_dn", "m_per_px_x", "m_per_px_y",
          "geo_err_m", "center_lon", "center_lat", "sha256"]


# ---------------------------------------------------------------- stretch

def vrt_scale(text, byte_input=False):
    """(low, high): the input values that a gdal_translate command mapped to 0 and 255, from its VRT.
    GDAL writes no scale at all when it is exactly 0..255 -> 0..255, which only an 8-bit input can have."""
    def num(tag):
        m = re.search(r"<%s>\s*([-+0-9.eE]+)\s*</%s>" % (tag, tag), text)
        return float(m.group(1)) if m else None
    offset, ratio = num("ScaleOffset"), num("ScaleRatio")
    if ratio is not None:
        if not ratio > 0:
            raise ValueError("scale ratio %r" % ratio)
        offset = offset or 0.0
        return -offset / ratio, (255.0 - offset) / ratio
    lo, hi = num("SrcMin"), num("SrcMax")
    if lo is not None and hi is not None and hi > lo and (num("DstMin") or 0.0) == 0.0 and num("DstMax") == 255.0:
        return lo, hi
    if byte_input and "<ComplexSource" in text and not re.search(r"<(Scale|SrcM|DstM|Expo)", text):
        return 0.0, 255.0
    raise ValueError("the VRT holds no linear scale")


def as_vrt(cmd, out):
    """The same gdal_translate command, writing a VRT to `out` instead of an image."""
    c = list(cmd)
    if "-of" in c:
        c[c.index("-of") + 1] = "VRT"
    else:
        c[1:1] = ["-of", "VRT"]
    c[-1] = out
    return c


# ---------------------------------------------------------------- pixel -> ground

def read_campt(path):
    """Rows (x, y, lon, lat) from campt's flat output; x, y in GDAL pixel coordinates (0 = left / top edge)."""
    with open(path, newline="", errors="replace") as fh:
        rows = [r for r in csv.reader(fh) if r]
    head = [h.strip().strip('"') for h in rows[0]]
    col = {}
    for want, names in (("s", ("Sample",)), ("l", ("Line",)), ("lat", ("PlanetocentricLatitude",)),
                        ("lon", ("PositiveEast360Longitude", "PositiveEastLongitude", "PositiveEast180Longitude"))):
        col[want] = next((head.index(n) for n in names if n in head), None)
        if col[want] is None:
            raise ValueError("campt output has no column %s; it has %s" % (names[0], ", ".join(head)[:300]))
    out = []
    for r in rows[1:]:
        try:
            s, l, lat, lon = (float(r[col[k]]) for k in ("s", "l", "lat", "lon"))
        except (ValueError, IndexError):
            continue                                   # a point without a value: "NULL"
        if abs(lat) <= 90 and abs(lon) <= 360:
            out.append((s - 0.5, l - 0.5, lon, lat))
    return out


class Ground:
    """Camera pixels to metres on an equirectangular map centred on the image."""

    def __init__(self, points):
        import numpy as np
        self.np = np
        p = np.array(points, float)
        lon = p[:, 2] % 360.0
        if lon.max() - lon.min() > 180:
            lon = (lon + 180) % 360 - 180
        self.lat0, self.lon0 = float(p[:, 3].mean()), float(lon.mean())
        self.px = p[:, :2]
        k = math.radians(1) * R
        self.xy = np.stack([(lon - self.lon0) * k * math.cos(math.radians(self.lat0)), p[:, 3] * k], 1)
        self.proj4 = "+proj=eqc +lat_ts=%.8f +lat_0=0 +lon_0=%.8f +x_0=0 +y_0=0 +R=%.1f +units=m +no_defs" % (
            self.lat0, self.lon0, R)
        self.whole, _ = self.fit(np.ones(len(p), bool))
        a, b, _c, d, e, _f = self.whole
        self.mx, self.my = math.hypot(a, d), math.hypot(b, e)        # metres per sample and per line
        self.flip_x, self.flip_y = a < 0, e > 0                       # east to the left, north at the bottom

    def fit(self, use):
        """Least-squares affine (a, b, c, d, e, f) with X = a x + b y + c, Y = d x + e y + f, and its largest error."""
        np = self.np
        q, g = self.px[use], self.xy[use]
        m = q.mean(0)
        A = np.column_stack([q - m, np.ones(len(q))])
        sol, _r, rank, _s = np.linalg.lstsq(A, g, rcond=None)
        if rank < 3:
            raise ValueError("ground points do not fix an affine map")
        err = float(np.hypot(*(A @ sol - g).T).max())
        (a, d), (b, e), (c, f) = sol
        return (a, b, c - a * m[0] - b * m[1], d, e, f - d * m[0] - e * m[1]), err

    def around(self, x0, y0, x1, y1):
        """Affine for the window x0..x1, y0..y1 of camera pixels, from the points in and just around it."""
        np = self.np
        for grow in (1.0, 2.0, 4.0):
            mx, my = 320.0 * grow, 520.0 * grow
            use = ((self.px[:, 0] >= x0 - mx) & (self.px[:, 0] <= x1 + mx) & (self.px[:, 1] >= y0 - my) & (self.px[:, 1] <= y1 + my))
            if use.sum() >= 9 and len(np.unique(self.px[use, 0])) >= 3 and len(np.unique(self.px[use, 1])) >= 3:
                return self.fit(use)
        raise ValueError("too few ground points around a tile")


# ---------------------------------------------------------------- tiles of one unprojected arm

def cut(raster, out_dir, prefix, arm, ground, native_size, flip_x, flip_y):
    """Cut an 8-bit camera-geometry raster into tiles like tile_geotiff.py does; returns tiles.csv rows."""
    import numpy as np
    import rasterio
    from rasterio.crs import CRS
    from rasterio.transform import Affine
    from rasterio.warp import transform as warp
    from rasterio.windows import Window
    import warnings
    warnings.filterwarnings("ignore", category=rasterio.errors.NotGeoreferencedWarning)
    crs, geo = CRS.from_proj4(ground.proj4), CRS.from_proj4("+proj=longlat +R=%.1f +no_defs" % R)
    rows, skipped = [], 0
    with rasterio.open(raster) as src:
        W, H = src.width, src.height
        if src.dtypes[0] != "uint8":
            raise ValueError("%s is %s" % (raster, src.dtypes[0]))
        sx, sy = native_size[0] / W, native_size[1] / H                  # camera pixels per raster pixel
        # tile grid coordinates (after mirroring) -> camera pixels
        to_cam = Affine(-sx if flip_x else sx, 0, native_size[0] if flip_x else 0, 0, -sy if flip_y else sy, native_size[1] if flip_y else 0)
        for r in range(math.ceil(H / TILE)):
            for c in range(math.ceil(W / TILE)):
                x0, y0 = c * TILE, r * TILE
                w, h = min(TILE, W - x0), min(TILE, H - y0)
                win = Window(W - x0 - w if flip_x else x0, H - y0 - h if flip_y else y0, w, h)
                a = src.read(1, window=win)
                a = a[::-1 if flip_y else 1, ::-1 if flip_x else 1]
                arr = np.zeros((TILE, TILE), np.uint8)
                arr[:h, :w] = a
                frac = float((arr != 0).mean())
                if frac < MIN_VALID:
                    skipped += 1
                    continue
                cam = [to_cam * (x0, y0), to_cam * (x0 + w, y0 + h)]
                aff, err = ground.around(min(cam[0][0], cam[1][0]), min(cam[0][1], cam[1][1]),
                                         max(cam[0][0], cam[1][0]), max(cam[0][1], cam[1][1]))
                t = Affine(*aff) * to_cam * Affine.translation(x0, y0)
                name = "%s_%s_r%03d_c%03d.tif" % (prefix, arm, r, c)
                path = os.path.join(out_dir, name)
                with rasterio.open(path, "w", driver="GTiff", width=TILE, height=TILE, count=1, dtype="uint8", crs=crs,
                                   transform=t, nodata=0, compress="deflate") as dst:
                    dst.write(arr, 1)
                lon, lat = warp(crs, geo, *[[v] for v in t * (w / 2.0, h / 2.0)])
                rows.append(dict(tile=name, arm=arm, in_tar=1, row=r, col=c, x_off=x0, y_off=y0, valid_fraction="%.4f" % frac,
                                 mean_dn="%.2f" % arr[arr != 0].mean(), m_per_px_x="%.4f" % math.hypot(t.a, t.d),
                                 m_per_px_y="%.4f" % math.hypot(t.b, t.e), geo_err_m="%.1f" % err, center_lon="%.6f" % lon[0],
                                 center_lat="%.6f" % lat[0], sha256=hashlib.sha256(arr.tobytes()).hexdigest()[:16]))
    return rows, skipped


def registration(projected, tiles, count=6, half=256):
    """Compare patches of unprojected tiles with the projected image at the same coordinates.
    Returns one dict per patch: shift in metres (east, north) and the height of the correlation peak."""
    import numpy as np
    import rasterio
    from rasterio.warp import transform as warp
    out = []
    with rasterio.open(projected) as src:
        for path in tiles[:: max(1, len(tiles) // count)][:count]:
            with rasterio.open(path) as ds:
                a = ds.read(1)
                t, crs = ds.transform, ds.crs
            ok = np.argwhere(a != 0)
            cy, cx = np.median(ok, 0).astype(int)
            cx, cy = int(np.clip(cx, half, TILE - half)), int(np.clip(cy, half, TILE - half))
            ys, xs = np.mgrid[cy - half:cy + half, cx - half:cx + half] + 0.5
            gx, gy = t.a * xs + t.b * ys + t.c, t.d * xs + t.e * ys + t.f
            px, py = warp(crs, src.crs, gx.ravel().tolist(), gy.ravel().tolist())
            q = ~src.transform
            col = np.floor(q.a * np.array(px) + q.c).astype(int)
            row = np.floor(q.e * np.array(py) + q.f).astype(int)
            inside = (col >= 0) & (row >= 0) & (col < src.width) & (row < src.height)
            if inside.mean() < 0.9:
                continue
            c0, r0 = max(0, col.min()), max(0, row.min())
            block = src.read(1, window=((r0, min(src.height, row.max() + 1)), (c0, min(src.width, col.max() + 1))))
            b = np.zeros(col.size, np.uint8)
            b[inside] = block[row[inside] - r0, col[inside] - c0]
            b = b.reshape(xs.shape).astype(float)
            p = a[cy - half:cy + half, cx - half:cx + half].astype(float)
            if (p != 0).mean() < 0.9 or (b != 0).mean() < 0.9:
                continue
            win = np.hanning(2 * half)[:, None] * np.hanning(2 * half)
            p, b = (p - p.mean()) * win, (b - b.mean()) * win
            corr = np.fft.ifft2(np.fft.fft2(p) * np.conj(np.fft.fft2(b))).real / math.sqrt((p ** 2).sum() * (b ** 2).sum())
            k = np.unravel_index(corr.argmax(), corr.shape)
            dy, dx = [(v + half) % (2 * half) - half for v in k]
            out.append(dict(tile=os.path.basename(path), east_m=round(t.a * dx + t.b * dy, 1),
                            north_m=round(t.d * dx + t.e * dy, 1), peak=round(float(corr.max()), 3)))
    return out


# ---------------------------------------------------------------- the image

class Product(npp.Product):
    """nac_preprocess.Product with the extra arms hung onto its steps."""

    def __init__(self, spec, cfg, log):
        super().__init__(spec, cfg, log)
        self.scales = {}
        self.arms = [a for a in os.environ.get("PTEST_ARMS", ",".join(ALL_ARMS)).split(",") if a]
        self.keep_p = os.environ.get("PTEST_KEEP_P", "0") == "1"
        if not set(self.arms) <= set(ALL_ARMS):
            raise npp.UsageError("PTEST_ARMS must be from %s" % ",".join(ALL_ARMS))

    def drop(self, *paths):                            # the echo cube is still needed after cam2map
        super().drop(*[p for p in paths if not p.endswith(".echo.cub")])

    def capture(self, name, cmd):
        """What stretch would / did this gdal_translate command use?"""
        vrt = self.path(name + ".vrt")
        super().step(name, as_vrt(cmd, vrt), [vrt])
        with open(vrt) as fh:
            text = fh.read()
        try:
            lo_hi = vrt_scale(text, byte_input=name == "scale_downscale")
        except ValueError as e:
            raise npp.StepFailed(name, "%s: %s" % (name, e))
        os.remove(vrt)
        return lo_hi

    def step(self, name, cmd, outputs, **kw):
        if name in ("to8bit", "downscale"):
            self.scales[name] = self.capture("scale_" + name, cmd)
        entry = super().step(name, cmd, outputs, **kw)
        if name == "tiles":
            try:
                self.extra_arms(cmd[cmd.index("--input") + 1], outputs[0])
            except npp.StepFailed:
                raise
            except Exception as e:  # noqa: BLE001
                raise npp.StepFailed("unprojected", "%s: %s" % (type(e).__name__, e))
        return entry

    def ground(self, echo):
        import rasterio
        with rasterio.open(echo) as src:
            ns, nl = src.width, src.height
        xs = [1 + (ns - 1) * k / (GRID_SAMPLES - 1.0) for k in range(GRID_SAMPLES)]
        n = max(4, int(math.ceil((nl - 1) / float(GRID_LINE_STEP))))
        ys = [1 + (nl - 1) * k / float(n) for k in range(n + 1)]
        lst, out = self.path("grid.lst"), self.path("grid.txt")
        with open(lst, "w") as fh:
            fh.writelines("%.3f,%.3f\n" % (x, y) for y in ys for x in xs)
        super().step("campt", ["campt", "from=" + echo, "usecoordlist=true", "coordlist=" + lst, "coordtype=image",
                               "format=flat", "append=false", "allowerror=true", "to=" + out], [out])
        points = read_campt(out)
        if len(points) < 0.9 * len(xs) * len(ys):
            raise npp.StepFailed("campt", "only %d of %d points have coordinates" % (len(points), len(xs) * len(ys)))
        os.replace(out, os.path.join(self.logdir, self.pid + "_campt.txt"))
        return Ground(points), (ns, nl), len(points)

    def extra_arms(self, projected, summary):
        echo = self.path(self.pid + ".echo.cub")
        g, (ns, nl), n_points = self.ground(echo)
        lo, hi = self.scales["to8bit"]
        lo2, hi2 = self.scales["downscale"]
        own = self.capture("scale_unprojected", ["gdal_translate", "-a_nodata", "none", "-of", "GTiff", "-ot", "Byte", "-scale", echo, "x"])
        num = lambda v: repr(float(v)) if abs(v) >= 1e-4 else npp.plain_number(v)      # noqa: E731
        first, second = [num(lo), num(hi), "0", "255"], [num(lo2), num(hi2), "0", "255"]
        info = dict(arms=self.arms, stretch_projected=[lo, hi], second_stretch=[lo2, hi2], stretch_unprojected_own=list(own),
                    camera_size=[ns, nl], m_per_sample=round(g.mx, 4), m_per_line=round(g.my, 4), mirrored_x=bool(g.flip_x),
                    mirrored_y=bool(g.flip_y), turn_deg=round(math.degrees(math.atan2(g.whole[3], g.whole[0])), 2),
                    campt_points=n_points, tiles={})
        u8 = self.path(self.pid + ".u8.tif")
        super().step("u_to8bit", ["gdal_translate", "-a_nodata", "none", "-of", "GTiff", "-ot", "Byte", "-scale"] + first + [echo, u8], [u8])
        npp.remove_quietly(echo)
        rows, table = [], os.path.join(self.tiledir, "tiles.csv")
        with open(table, newline="") as fh:
            for r in csv.DictReader(fh):
                path = os.path.join(self.tiledir, r["tile"])
                rows.append(dict({k: r.get(k, "") for k in FIELDS}, arm="p", in_tar=int(self.keep_p), geo_err_m="0", sha256=pixel_sum(path)))
        info["tiles"]["p"] = len(rows)
        for arm in self.arms:
            img = self.path("%s.%s.tif" % (self.pid, arm))
            size = ["-outsize", str(int(round(ns * g.mx / RES))), str(int(round(nl * g.my / RES))), "-r", "cubicspline"] if arm == "u15" else []
            super().step("u_" + arm, ["gdal_translate"] + size + ["-of", "GTiff", "-ot", "Byte", "-scale"] + second + [u8, img], [img])
            new, skipped = cut(img, self.tiledir, self.pid, arm, g, (ns, nl), g.flip_x and arm == "u15", g.flip_y and arm == "u15")
            npp.remove_quietly(img)
            if not new:
                raise npp.StepFailed("unprojected", "arm %s has no tile" % arm)
            info["tiles"][arm] = len(new)
            info["skipped_" + arm] = skipped
            info["registration_" + arm] = registration(projected, [os.path.join(self.tiledir, r["tile"]) for r in new])
            rows += new
        npp.remove_quietly(u8)
        if not self.keep_p:
            for r in rows:
                if r["arm"] == "p":
                    os.remove(os.path.join(self.tiledir, r["tile"]))
        with open(table, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS)
            w.writeheader()
            w.writerows(rows)
        info["geo_err_max_m"] = max(float(r["geo_err_m"]) for r in rows)
        self.record["projection_test"] = info
        with open(summary) as fh:
            ts = json.load(fh)
        ts["tiles_written_projected"] = ts["tiles_written"]
        ts["tiles_written"] = sum(1 for r in rows if int(r["in_tar"]))       # what is really in the folder
        with open(summary, "w") as fh:
            json.dump(ts, fh, indent=1, sort_keys=True)
        self.log("   projection test: tiles %s, largest georeference error %.0f m" % (info["tiles"], info["geo_err_max_m"]))


def pixel_sum(path):
    import rasterio
    with rasterio.open(path) as ds:
        return hashlib.sha256(ds.read(1).tobytes()).hexdigest()[:16]


def main(argv=None):
    npp.Product = Product
    return npp.main(argv)


if __name__ == "__main__":
    sys.exit(main())
