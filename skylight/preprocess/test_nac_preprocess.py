#!/usr/bin/env python3
"""Offline tests for nac_preprocess.py and tile_geotiff.py.

No ISIS, no GDAL command line tools and no network are needed. The ISIS programs
and gdal_translate are replaced by small stand-in programs, so these tests check
the driver (order of steps, the exact command lines, logs, clean-up, retries,
exit codes) and the real tile step (cutting, padding, georeferencing) - not ISIS
or gdal_translate themselves.

Run:  python test_nac_preprocess.py
The tests that touch images need rasterio and numpy and are skipped without them.
"""
import csv
import json
import os
import shutil
import stat
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nac_preprocess as npp  # noqa: E402
import tile_geotiff as tg  # noqa: E402

try:
    import numpy as np
    import rasterio
    from rasterio.crs import CRS
    from rasterio.transform import Affine
    from rasterio.warp import transform as warp_transform
    HAVE_RASTERIO = True
except ImportError:
    HAVE_RASTERIO = False

PIT_LON, PIT_LAT = -56.9323, 13.0184
SINU = "+proj=sinu +lon_0=303.09 +x_0=0 +y_0=0 +R=1737400 +units=m +no_defs"
# what GDAL makes of a mosrange map file: equirectangular, centred on the image, longitudes 0..360
EQC = "+proj=eqc +lat_ts=13.02 +lat_0=0 +lon_0=303.07 +x_0=0 +y_0=0 +R=1737400 +units=m +no_defs"

STUB = r'''#!%(python)s
import os, shutil, sys, time
name = os.path.basename(sys.argv[0])
args = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
state = os.environ["STUB_STATE_DIR"]
with open(os.path.join(state, "calls.log"), "a") as fh:
    fh.write(name + " " + " ".join(sys.argv[1:]) + "\n")
product = os.path.basename(args.get("from", args.get("fromlist", ""))).split(".")[0]
for item in os.environ.get("STUB_SLEEP", "").split(","):
    if item.startswith(name + ":"):
        time.sleep(float(item.split(":")[1]))
for item in os.environ.get("STUB_FAIL", "").split(","):
    parts = item.split(":")
    if parts[0] == name and (len(parts) == 1 or parts[1] == product):
        print("**ERROR** stand-in %%s was told to fail." %% name)
        sys.exit(1)
if name == "spiceinit":
    counter = os.path.join(state, "spice_" + product)
    n = int(open(counter).read()) if os.path.exists(counter) else 0
    open(counter, "w").write(str(n + 1))
    if n < int(os.environ.get("STUB_SPICE_FAILS", "0")):
        print("**ERROR** stand-in spice server busy.")
        sys.exit(1)
    sys.exit(0)
to = args.get("to", "").split("+")[0]
if name == "percent":
    with open(to, "w") as fh:
        fh.write("Group = Results\n  Percentage = (0.5, 99.5)\n  Value      = (0.0125, 0.0875)\nEnd_Group\nEnd\n")
elif name == "mosrange":
    assert open(args["fromlist"]).read().strip().endswith(".echo.cub")
    with open(to, "w") as fh:
        fh.write("Group = Mapping\n  ProjectionName     = Equirectangular\n  TargetName         = Moon\n"
                 "  EquatorialRadius   = 1737400.0 <meters>\n  PolarRadius        = 1737400.0 <meters>\n"
                 "  LatitudeType       = Planetocentric\n  LongitudeDirection = PositiveEast\n"
                 "  LongitudeDomain    = 360\n  PixelResolution    = 1.27 <meters/pixel>\n"
                 "  Scale              = 23876.5 <pixels/degree>\n  CenterLongitude    = 303.07\n"
                 "  CenterLatitude     = 13.02\n  MinimumLatitude    = 12.1\n  MaximumLatitude    = 13.9\n"
                 "  MinimumLongitude   = 302.98\n  MaximumLongitude   = 303.16\nEnd_Group\nEnd\n")
elif name == "stats":
    special = os.environ.get("STUB_SPECIAL", "0")
    with open(to, "w") as fh:
        fh.write("Group = Results\n  From = x.cub\n  Band = 1\n  Average = 0.0421\n  Median = 0.0409\n"
                 "  Minimum = -0.0011\n  Maximum = 0.2137\n  TotalPixels = 1000000\n  ValidPixels = 900000\n"
                 "  NullPixels = 100000\n  LisPixels = 0\n  LrsPixels = 0\n  HisPixels = %%s\n  HrsPixels = 0\n"
                 "End_Group\nEnd\n" %% special)
else:
    with open(to, "wb") as fh:
        fh.write(b"stand-in output of " + name.encode() + b"\n" * 2000)
print(name, "ok")
'''


# Stand-in for gdal_translate. Without -tr (the 8-bit conversion) it copies the fixture image;
# with -tr (the change of pixel size) it resamples its input with rasterio, cubic spline.
GDAL_STUB = r'''#!%(python)s
import os, shutil, sys
argv = sys.argv[1:]
state = os.environ["STUB_STATE_DIR"]
with open(os.path.join(state, "calls.log"), "a") as fh:
    fh.write("gdal_translate " + " ".join(argv) + "\n")
src, dst = argv[-2], argv[-1]
kind = "downscale" if "-tr" in argv else "to8bit"
product = os.path.basename(src).split(".")[0]
for item in os.environ.get("STUB_FAIL", "").split(","):
    parts = item.split(":")
    if parts[0] == "gdal_translate" and (len(parts) == 1 or parts[1] in (kind, product)):
        print("ERROR 1: stand-in gdal_translate was told to fail.")
        sys.exit(1)
if not os.path.exists(src):
    print("ERROR 4: %%s: No such file or directory" %% src)
    sys.exit(1)
if kind == "to8bit":
    shutil.copyfile(os.environ["STUB_FIXTURE"], dst)
else:
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import Affine
    res = float(argv[argv.index("-tr") + 1])
    assert argv[argv.index("-r") + 1] == "cubicspline"
    with rasterio.open(src) as s:
        w = int(s.width * s.transform.a / res + 0.5)
        h = int(s.height * -s.transform.e / res + 0.5)
        data = s.read(1, out_shape=(h, w), resampling=Resampling.cubic_spline)
        profile = dict(driver="GTiff", width=w, height=h, count=1, dtype="uint8", crs=s.crs,
                       transform=Affine(res, 0, s.transform.c, 0, -res, s.transform.f))
    with rasterio.open(dst, "w", **profile) as d:
        d.write(data, 1)
print("gdal_translate stand-in ok")
'''


def make_stubs(folder):
    os.makedirs(folder, exist_ok=True)
    for prog, text in [(p, STUB) for p in npp.ISIS_PROGRAMS] + [("gdal_translate", GDAL_STUB)]:
        path = os.path.join(folder, prog)
        with open(path, "w") as fh:
            fh.write(text % {"python": sys.executable})
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)


def make_fake_isis(root):
    isisroot, isisdata = os.path.join(root, "isisroot"), os.path.join(root, "isisdata")
    for d in ("lro/calibration/nac_darks", "base/kernels/lsk", "base/dems"):
        os.makedirs(os.path.join(isisdata, d))
    os.makedirs(isisroot)
    for rel in ("lro/calibration/NAC_RadiometricResponsivity.0003.pvl", "lro/calibration/nac_darks/d.cub",
                "base/kernels/lsk/naif0012.tls", "base/dems/ldem_128ppd_test.cub"):
        open(os.path.join(isisdata, rel), "w").write("x")
    open(os.path.join(isisroot, "isis_version.txt"), "w").write("10.0.0 stand-in\n")
    return isisroot, isisdata


def make_fake_edr(path, records=40, record_bytes=5064, truncate=0):
    label = ("PDS_VERSION_ID = PDS3\r\nRECORD_TYPE = FIXED_LENGTH\r\nRECORD_BYTES = %d\r\n"
             "FILE_RECORDS = %d\r\nLABEL_RECORDS = 1\r\nEND\r\n" % (record_bytes, records)).encode()
    body = label + b" " * (record_bytes - len(label)) + b"\x07" * (record_bytes * (records - 1))
    with open(path, "wb") as fh:
        fh.write(body[:len(body) - truncate])


def make_raster(path, res=1.27, width=3300, height=5200, pit=(1500, 2100), pit_radius_px=33, margin=(40, 55),
                zero_box=None, proj=SINU):
    """A fake projected NAC strip around the South Marius Hills pit, with empty side margins."""
    crs = CRS.from_proj4(proj)
    geo = CRS.from_proj4("+proj=longlat +R=1737400 +no_defs")
    px, py = warp_transform(geo, crs, [PIT_LON], [PIT_LAT])
    left, top = px[0] - pit[0] * res, py[0] + pit[1] * res
    rng = np.random.default_rng(1)
    a = rng.integers(60, 200, size=(height, width), dtype=np.uint8)
    a[:, :margin[0]] = 0
    a[:, width - margin[1]:] = 0
    yy, xx = np.ogrid[:height, :width]
    a[(xx - pit[0]) ** 2 + (yy - pit[1]) ** 2 < pit_radius_px ** 2] = 3
    if zero_box:                      # a patch of 0, like a shadow below the lower stretch bound
        x0, y0, x1, y1 = zero_box
        a[y0:y1, x0:x1] = 0
    with rasterio.open(path, "w", driver="GTiff", width=width, height=height, count=1, dtype="uint8",
                       crs=crs, transform=Affine(res, 0, left, 0, -res, top), nodata=0) as dst:
        dst.write(a, 1)
    return a


class Env:
    """Temporarily replace environment variables."""

    def __init__(self, **values):
        self.values, self.saved = values, {}

    def __enter__(self):
        for k, v in self.values.items():
            self.saved[k] = os.environ.get(k)
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    def __exit__(self, *exc):
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


# ------------------------------------------------------------------ plain tests

def test_product_specs():
    s = npp.parse_product_spec("m181545193re")
    assert s == {"id": "M181545193RE", "url": None, "path": None}, s
    s = npp.parse_product_spec("M181545193RE=https://example.org/a/M181545193RE.IMG")
    assert s["id"] == "M181545193RE" and s["url"].endswith("M181545193RE.IMG")
    s = npp.parse_product_spec("M1099223300RE,https://example.org/x.IMG")
    assert s["id"] == "M1099223300RE" and s["url"] == "https://example.org/x.IMG"
    s = npp.parse_product_spec("/data/edr/M181545193RE.IMG")
    assert s["id"] == "M181545193RE" and s["path"] == "/data/edr/M181545193RE.IMG"
    s = npp.parse_product_spec("https://example.org/d/M181545193LE.IMG")
    assert s["id"] == "M181545193LE" and s["url"].startswith("https://")
    for bad in ("", "M181545193RC", "hello", "M12RE"):
        try:
            npp.parse_product_spec(bad)
        except npp.UsageError:
            continue
        raise AssertionError("accepted %r" % bad)


def test_list_files():
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "list.csv")
        with open(p, "w") as fh:
            fh.write("product_id,edr_product_id,edr_url,coverage_rank\n"
                     "M181545193RC,M181545193RE,https://example.org/M181545193RE.IMG,1\n"
                     "M1099223300RC,M1099223300RE,,2\n")
        got = npp.read_list(p)
        assert [g["id"] for g in got] == ["M181545193RE", "M1099223300RE"], got
        assert got[0]["url"].endswith("M181545193RE.IMG") and got[1]["url"] is None
        p = os.path.join(d, "list.txt")
        with open(p, "w") as fh:
            fh.write("# comment\nM181545193RE\n\nM1099223300RE=https://example.org/b.IMG\nM181545193RE\n")
        got = npp.unique_products(npp.read_list(p))
        assert [g["id"] for g in got] == ["M181545193RE", "M1099223300RE"], got
        open(os.path.join(d, "empty.txt"), "w").write("# nothing\n")
        try:
            npp.read_list(os.path.join(d, "empty.txt"))
        except npp.UsageError:
            pass
        else:
            raise AssertionError("empty list accepted")


def test_label_size_and_numbers():
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "M181545193RE.IMG")
        make_fake_edr(p, records=40)
        assert npp.pds_label_size(p) == 40 * 5064 == os.path.getsize(p)
        open(os.path.join(d, "junk.IMG"), "wb").write(b"\x00" * 100)
        assert npp.pds_label_size(os.path.join(d, "junk.IMG")) is None
    assert npp.plain_number(0.0125) == "0.0125"
    assert npp.plain_number(-0.001) == "-0.001"
    assert npp.plain_number(120.0) == "120"
    assert npp.plain_number(1e-7) == "0.0000001"
    assert "+" not in npp.plain_number(1e20) and "e" not in npp.plain_number(1e20)
    assert npp.plain_number(0.0) == "0"


def test_grid_plan():
    g = tg.plan_grid(0.0, 0.0, 1.27, 1.27, 5064, 52224, 1.5, 2048, 0)
    assert g["out_width"] == 4288 and g["out_height"] == 44217, g
    assert g["n_cols"] == 3 and g["n_rows"] == 22, g
    assert g["padded_width"] == 3 * 2048 and g["padded_height"] == 22 * 2048
    g = tg.plan_grid(0.0, 0.0, 1.5, 1.5, 2048, 4096, 1.5, 2048, 0)
    assert (g["n_cols"], g["n_rows"], g["padded_width"], g["padded_height"]) == (1, 2, 2048, 4096), g
    g = tg.plan_grid(0.0, 0.0, 1.5, 1.5, 5000, 2048, 1.5, 2048, 256)
    assert g["step"] == 1792 and g["n_cols"] == 3 and g["padded_width"] == 2 * 1792 + 2048, g
    assert tg.choose_resampling("auto", 1.27, 1.5) == "average"
    assert tg.choose_resampling("auto", 1.8, 1.5) == "cubic"
    assert tg.choose_resampling("auto", 1.5, 1.5) == "nearest"
    assert tg.choose_resampling("bilinear", 1.27, 1.5) == "bilinear"
    for bad in ((1.5, 2048, 2048), (0.0, 2048, 0), (1.5, 0, 0)):
        try:
            tg.plan_grid(0.0, 0.0, 1.0, 1.0, 10, 10, *bad)
        except tg.BadInput:
            continue
        raise AssertionError("accepted %r" % (bad,))


# ------------------------------------------------------------------ image tests

def test_tiles_resampled():
    with tempfile.TemporaryDirectory() as d:
        src = os.path.join(d, "strip.tif")
        make_raster(src)
        out = os.path.join(d, "tiles")
        summary = os.path.join(d, "summary.json")
        code = tg.main(["--input", src, "--out-dir", out, "--prefix", "T", "--res", "1.5", "--tile", "1024",
                        "--check-point=%s,%s" % (PIT_LON, PIT_LAT), "--summary", summary])
        assert code == 0
        s = json.load(open(summary))
        assert s["resampling"] == "average" and s["grid"]["n_cols"] == 3 and s["grid"]["n_rows"] == 5, s["grid"]
        assert s["tiles_written"] == 15 and s["tiles_skipped_empty"] == 0
        rows = list(csv.DictReader(open(os.path.join(out, "tiles.csv"))))
        assert len(rows) == 15 and rows[0]["tile"] == "T_r000_c000.tif"
        for row in rows:
            with rasterio.open(os.path.join(out, row["tile"])) as t:
                assert (t.width, t.height, t.count, t.dtypes[0], t.nodata) == (1024, 1024, 1, "uint8", 0.0)
                assert abs(t.transform.a - 1.5) < 1e-9 and abs(t.transform.e + 1.5) < 1e-9
                assert "sinu" in t.crs.to_proj4()
        # the pit sits at native pixel (1500, 2100): 1500 * 1.27 / 1.5 = 1270, 2100 * 1.27 / 1.5 = 1778
        cp = s["check_point"]
        assert cp["inside"] and cp["tile"] == "T_r001_c001.tif" and cp["tile_exists"], cp
        assert abs(cp["grid_col"] - 1270) < 0.01 and abs(cp["grid_row"] - 1778) < 0.01, cp
        with rasterio.open(os.path.join(out, cp["tile"])) as t:
            a = t.read(1)
            x, y = int(round(cp["pixel_in_tile"][0])), int(round(cp["pixel_in_tile"][1]))
            assert a[y, x] == 3, a[y, x]
            dark = np.flatnonzero(a[y, :] < 20)
            width_px = dark.max() - dark.min() + 1
            assert 54 <= width_px <= 58, width_px          # 66 native pixels of 1.27 m = 84 m = 56 pixels
            lon, lat = warp_transform(t.crs, CRS.from_proj4("+proj=longlat +R=1737400 +no_defs"),
                                      *[[v] for v in t.transform * (x + 0.5, y + 0.5)])
            assert abs((lon[0] - PIT_LON + 180) % 360 - 180) < 1e-4 and abs(lat[0] - PIT_LAT) < 1e-4, (lon, lat)
        with rasterio.open(os.path.join(out, "T_check_point.png")) as png:
            assert (png.width, png.height) == (256, 256) and png.read(1)[128, 128] == 3
        # the right-hand column is mostly padding
        last = [r for r in rows if r["tile"] == "T_r000_c002.tif"][0]
        assert 0.60 < float(last["valid_fraction"]) < 0.75, last


def test_tiles_exact_average_and_copy():
    with tempfile.TemporaryDirectory() as d:
        src = os.path.join(d, "half.tif")
        a = make_raster(src, res=0.75, width=1000, height=1400, pit=(500, 700), pit_radius_px=20, margin=(0, 0),
                        zero_box=(601, 801, 642, 832))
        out = os.path.join(d, "avg")
        assert tg.main(["--input", src, "--out-dir", out, "--prefix", "A", "--res", "1.5", "--tile", "256",
                        "--min-valid", "0"]) == 0
        want = a.reshape(700, 2, 500, 2).astype(np.float64).mean(axis=(1, 3))
        with rasterio.open(os.path.join(out, "A_r001_c001.tif")) as t:
            got = t.read(1).astype(np.float64)
        # the strip is 500 output pixels wide, so this tile holds 244 columns of data and 12 of padding
        diff = np.abs(got[:, :244] - want[256:512, 256:500])
        assert diff.max() <= 0.5 + 1e-6, diff.max()         # 2 x 2 block means, rounded to whole numbers
        assert (got[:, 244:] == 0).all()
        # zeros inside the image are averaged as plain black, not skipped and not turned into 1:
        # inside the box the result is 0, on its edge it is a mix of black and lit pixels
        assert want[405, 310] == 0 and got[405 - 256, 310 - 256] == 0
        assert 15 < want[400, 305] < 100 and abs(got[400 - 256, 305 - 256] - want[400, 305]) <= 0.5
        with rasterio.open(os.path.join(out, "A_r002_c001.tif")) as t:   # bottom row: 188 data lines, then padding
            b = t.read(1)
            assert (b[188:, :] == 0).all() and (b[:188, :244] != 0).all()

        out = os.path.join(d, "copy")
        assert tg.main(["--input", src, "--out-dir", out, "--prefix", "C", "--res", "0.75", "--tile", "512",
                        "--compress", "none"]) == 0
        with rasterio.open(os.path.join(out, "C_r001_c000.tif")) as t:
            assert (t.read(1) == a[512:1024, 0:512]).all()
        with rasterio.open(os.path.join(out, "C_r002_c001.tif")) as t:
            b = t.read(1)
            assert (b[:376, :488] == a[1024:1400, 512:1000]).all() and (b[376:, :] == 0).all() and (b[:, 488:] == 0).all()

        # an ISIS cube written by GDAL is read the same way as a GeoTIFF
        cub = os.path.join(d, "strip8.cub")
        with rasterio.open(src) as s:
            profile = dict(s.profile, driver="ISIS3")
            profile.pop("compress", None)
            for key in ("tiled", "blockxsize", "blockysize", "interleave"):
                profile.pop(key, None)
            with rasterio.open(cub, "w", **profile) as dst:
                dst.write(a, 1)
        out2 = os.path.join(d, "cub")
        assert tg.main(["--input", cub, "--out-dir", out2, "--prefix", "C", "--res", "0.75", "--tile", "512"]) == 0
        with rasterio.open(os.path.join(out2, "C_r001_c000.tif")) as t:
            assert (t.read(1) == a[512:1024, 0:512]).all()


def test_tiles_reject_bad_input_and_skip_empty():
    with tempfile.TemporaryDirectory() as d:
        bad = os.path.join(d, "float.tif")
        with rasterio.open(bad, "w", driver="GTiff", width=64, height=64, count=1, dtype="float32",
                           crs=CRS.from_proj4(SINU), transform=Affine(1.5, 0, 0, 0, -1.5, 0)) as dst:
            dst.write(np.ones((64, 64), dtype="float32"), 1)
        assert tg.main(["--input", bad, "--out-dir", os.path.join(d, "o1"), "--prefix", "X"]) == tg.EXIT_BAD_INPUT
        assert tg.main(["--input", os.path.join(d, "missing.tif"), "--out-dir", os.path.join(d, "o2"),
                        "--prefix", "X"]) != 0
        src = os.path.join(d, "mostly_empty.tif")
        a = np.zeros((600, 600), dtype=np.uint8)
        a[:256, :256] = 100
        with rasterio.open(src, "w", driver="GTiff", width=600, height=600, count=1, dtype="uint8",
                           crs=CRS.from_proj4(SINU), transform=Affine(1.5, 0, 0, 0, -1.5, 0), nodata=0) as dst:
            dst.write(a, 1)
        summary = os.path.join(d, "s.json")
        # every data pixel has the same grey level: refused as a failed stretch unless told otherwise
        assert tg.main(["--input", src, "--out-dir", os.path.join(d, "o3"), "--prefix", "E", "--tile", "256",
                        "--summary", summary]) == tg.EXIT_BAD_INPUT
        s = json.load(open(summary))
        assert s["dn"]["top_level"] == 100 and s["dn"]["top_level_share"] == 1.0, s["dn"]
        assert tg.main(["--input", src, "--out-dir", os.path.join(d, "o3"), "--prefix", "E", "--tile", "256",
                        "--summary", summary, "--check-point=10,80", "--max-level-share", "1"]) == 0
        s = json.load(open(summary))
        assert s["tiles_written"] == 1 and s["tiles_skipped_empty"] == 8, s
        assert s["check_point"]["inside"] is False


def test_tiles_cut_only_with_centre_longitude_above_180():
    """--resampling none: the tiles are exact windows of the input. The input is equirectangular with
    its centre at 303.07 E, as a mosrange map file gives it, and the point to find is given as 56.93 W."""
    with tempfile.TemporaryDirectory() as d:
        src = os.path.join(d, "eqc.tif")
        a = make_raster(src, res=1.5, width=3000, height=4500, pit=(1300, 2500), pit_radius_px=28, proj=EQC)
        out, summary = os.path.join(d, "cut"), os.path.join(d, "cut.json")
        base = ["--input", src, "--out-dir", out, "--prefix", "N", "--res", "1.5", "--tile", "1024",
                "--resampling", "none", "--compress", "none", "--summary", summary]
        assert tg.main(base + ["--check-point=%s,%s" % (PIT_LON, PIT_LAT)]) == 0
        s = json.load(open(summary))
        assert s["resampling"] == "none" and (s["grid"]["n_cols"], s["grid"]["n_rows"]) == (3, 5), s["grid"]
        assert (s["grid"]["out_width"], s["grid"]["out_height"]) == (3000, 4500)
        rows = list(csv.DictReader(open(os.path.join(out, "tiles.csv"))))
        assert len(rows) == 15 == s["tiles_written"]
        for row in rows:
            x, y = int(row["x_off"]), int(row["y_off"])
            want = np.zeros((1024, 1024), dtype=np.uint8)
            part = a[y:y + 1024, x:x + 1024]
            want[:part.shape[0], :part.shape[1]] = part
            with rasterio.open(os.path.join(out, row["tile"])) as t:
                assert (t.read(1) == want).all(), row["tile"]
                assert "+proj=eqc" in t.crs.to_proj4() and "+lon_0=303.07" in t.crs.to_proj4(), t.crs.to_proj4()
                assert abs(t.transform.a - 1.5) < 1e-9 and t.nodata == 0.0
        cp = s["check_point"]
        assert cp["inside"] and cp["tile"] == "N_r002_c001.tif" and cp["tile_exists"], cp
        assert abs(cp["grid_col"] - 1300) < 0.01 and abs(cp["grid_row"] - 2500) < 0.01, cp
        assert [round(v, 2) for v in cp["pixel_in_tile"]] == [276.0, 452.0], cp
        with rasterio.open(os.path.join(out, cp["tile"])) as t:
            assert t.read(1)[452, 276] == 3
        centre = [r for r in rows if r["tile"] == cp["tile"]][0]
        assert -57.1 < float(centre["center_lon"]) < -56.8 and 12.9 < float(centre["center_lat"]) < 13.1, centre
        dn = s["dn"]
        assert dn["distinct_nonzero_values"] > 100 and 60 <= dn["p01"] <= dn["p50"] <= dn["p99"] <= 200, dn
        # the same point written as an east longitude of 0..360
        assert tg.main(base + ["--check-point=%s,%s" % (PIT_LON + 360.0, PIT_LAT)]) == 0
        cp2 = json.load(open(summary))["check_point"]
        assert abs(cp2["grid_col"] - 1300) < 0.01 and cp2["tile"] == cp["tile"], cp2
        # an input with another pixel size is refused instead of being resampled silently
        other = os.path.join(d, "other.tif")
        make_raster(other, res=1.27, width=600, height=600, pit=(300, 300), proj=EQC)
        assert tg.main(["--input", other, "--out-dir", os.path.join(d, "o"), "--prefix", "X", "--res", "1.5",
                        "--resampling", "none"]) == tg.EXIT_BAD_INPUT


# ------------------------------------------------------------------ driver tests

class Sandbox:
    """A folder with stand-in ISIS programs, a fake ISIS data area and fake EDR files."""

    def __init__(self, root):
        self.root = root
        self.bin = os.path.join(root, "bin")
        self.state = os.path.join(root, "state")
        self.edr_src = os.path.join(root, "pds")
        self.work, self.out = os.path.join(root, "work"), os.path.join(root, "out")
        for d in (self.state, self.edr_src):
            os.makedirs(d)
        make_stubs(self.bin)
        self.isisroot, self.isisdata = make_fake_isis(root)
        self.fixture = os.path.join(root, "fixture.tif")
        make_raster(self.fixture, width=1700, height=2600, pit=(800, 1200), proj=EQC)
        self.ids = ["M181545193RE", "M1099223300RE"]
        for pid in self.ids:
            make_fake_edr(os.path.join(self.edr_src, pid + ".IMG"))

    def url(self, pid):
        return "file://" + os.path.join(self.edr_src, pid + ".IMG")

    def env(self, **extra):
        values = {"PATH": self.bin + os.pathsep + os.environ.get("PATH", ""), "ISISROOT": self.isisroot,
                  "ISISDATA": self.isisdata, "STUB_STATE_DIR": self.state, "STUB_FIXTURE": self.fixture,
                  "STUB_FAIL": None, "STUB_SLEEP": None, "STUB_SPICE_FAILS": None, "STUB_SPECIAL": None}
        values.update(extra)
        return Env(**values)

    def run(self, *args):
        base = ["--workdir", self.work, "--outdir", self.out, "--offline", "--tile", "1024",
                "--retry-wait", "0", "--min-free-gb", "0.01"]
        return npp.main(base + list(args))

    def record(self, pid):
        return json.load(open(os.path.join(self.out, "products", pid + ".json")))

    def calls(self):
        return open(os.path.join(self.state, "calls.log")).read().splitlines()


def test_driver_success():
    with tempfile.TemporaryDirectory() as d:
        sb = Sandbox(d)
        pid = sb.ids[0]
        with sb.env():
            code = sb.run(pid + "=" + sb.url(pid), "--check-point=%s,%s" % (PIT_LON, PIT_LAT))
        assert code == npp.EXIT_OK, code
        rec = sb.record(pid)
        assert rec["status"] == "ok" and rec["failed_step"] is None
        names = [s["step"] for s in rec["steps"]]
        assert names == ["fetch", "lronac2isis", "spiceinit", "lronaccal", "lronacecho", "mosrange", "cam2map",
                         "stats", "to8bit", "downscale", "tiles"], names
        for s in rec["steps"]:
            assert s["exit_code"] == 0 and s["seconds"] >= 0, s
        for s in rec["steps"][1:]:
            assert s["peak_rss_mb"] > 0 and os.path.isfile(os.path.join(sb.out, s["log"])), s
        assert rec["steps"][1]["outputs"][pid + ".raw.cub"] > 0
        assert rec["stretch"]["mode"] == "minmax" and (rec["stretch"]["low"], rec["stretch"]["high"]) == (-0.0011, 0.2137)
        assert rec["cube_stats"]["ValidPixels"] == 900000 and rec["cube_stats"]["HisPixels"] == 0, rec["cube_stats"]
        assert rec["map"]["ProjectionName"] == "Equirectangular" and rec["map"]["CenterLongitude"] == 303.07
        assert rec["map"]["PixelResolution"] == 1.27 and rec["map"]["LongitudeDomain"] == 360, rec["map"]
        assert "ProjectionName" in open(os.path.join(sb.out, "logs", pid, pid + ".map")).read()
        assert "warnings" not in rec
        assert rec["edr"]["bytes"] == 40 * 5064 and rec["edr"]["downloaded"] is True
        assert rec["tiles"]["tiles_written"] == 6 and rec["tiles"]["resampling"] == "none", rec["tiles"]
        assert rec["tiles"]["native_pixel_m"] == [1.5, 1.5] and rec["tiles"]["dn"]["distinct_nonzero_values"] > 100
        # the pit, given as a west longitude, is found in an image centred at 303.07 E
        cp = rec["tiles"]["check_point"]
        assert cp["inside"] and cp["tile"] == pid + "_r000_c000.tif" and cp["tile_exists"], cp
        assert abs(cp["grid_col"] - 800 * 1.27 / 1.5) < 0.5 and abs(cp["grid_row"] - 1200 * 1.27 / 1.5) < 0.5, cp
        with rasterio.open(os.path.join(sb.out, "tiles", pid, cp["tile"])) as tl:
            x, y = int(cp["pixel_in_tile"][0]), int(cp["pixel_in_tile"][1])
            assert tl.read(1)[y, x] < 20 and abs(tl.transform.a - 1.5) < 1e-9 and "+proj=eqc" in tl.crs.to_proj4()
            assert (tl.width, tl.height, tl.count, tl.dtypes[0]) == (1024, 1024, 1, "uint8")
        assert rec["peak_work_bytes"] > 0
        tiles = sorted(n for n in os.listdir(os.path.join(sb.out, "tiles", pid)) if n.endswith(".tif"))
        assert len(tiles) == 6 and tiles[0] == pid + "_r000_c000.tif", tiles
        assert os.path.isfile(os.path.join(sb.out, "tiles", pid, "tiles.csv"))
        assert os.path.isfile(os.path.join(sb.out, "tiles", pid, pid + "_check_point.png"))
        # nothing is left behind: no work folder, no downloaded EDR
        assert not os.path.exists(os.path.join(sb.work, pid))
        assert not os.path.exists(os.path.join(sb.work, "edr", pid + ".IMG"))
        assert os.path.isfile(os.path.join(sb.edr_src, pid + ".IMG"))
        calls = sb.calls()
        assert [c.split()[0] for c in calls] == ["lronac2isis", "spiceinit", "lronaccal", "lronacecho", "mosrange",
                                                 "cam2map", "stats", "gdal_translate", "gdal_translate"], calls
        w = os.path.join(sb.work, pid, pid)
        # the same command lines as the ESSA authors' scripts (apart from file names)
        assert calls[1] == "spiceinit from=%s.raw.cub spksmithed=true web=yes url=%s" % (w, npp.DEFAULT_SPICE_URL), calls[1]
        assert calls[2] == "lronaccal from=%s.raw.cub to=%s.cal.cub radiometrictype=IOF" % (w, w), calls[2]
        assert calls[3] == "lronacecho from=%s.cal.cub to=%s.echo.cub" % (w, w), calls[3]
        assert calls[4] == "mosrange fromlist=%s.lis projection=equirectangular to=%s.map" % (w, w), calls[4]
        assert calls[5] == "cam2map from=%s.echo.cub to=%s.map.cub map=%s.map matchmap=true" % (w, w, w), calls[5]
        assert calls[6].startswith("stats from=%s.map.cub to=" % w), calls[6]
        assert calls[7] == "gdal_translate -a_nodata none -of GTiff -ot Byte -scale %s.map.cub %s.map8.tif" % (w, w), calls[7]
        assert calls[8] == ("gdal_translate -tr 1.5 1.5 -r cubicspline -ot Byte -scale %s.map8.tif %s.scaled.tif"
                            % (w, w)), calls[8]
        rows = list(csv.DictReader(open(os.path.join(sb.out, "run_summary.csv"))))
        assert len(rows) == 1 and rows[0]["status"] == "ok" and rows[0]["tiles_written"] == "6"
        assert rows[0]["stretch_mode"] == "minmax" and rows[0]["stretch_low"] == "-0.0011" and rows[0]["dn_p50"] != ""
        pre = json.load(open(os.path.join(sb.out, "preflight.json")))
        assert pre["ok"] and any(c["check"] == "python:rasterio" and c["ok"] for c in pre["checks"])
        assert "done: 1 finished, 0 failed" in open(os.path.join(sb.out, "run_log.txt")).read()

        # a second run with --resume does not call anything again
        n_calls = len(calls)
        with sb.env():
            assert sb.run(pid + "=" + sb.url(pid), "--resume") == npp.EXIT_OK
        assert len(sb.calls()) == n_calls


def test_driver_options_reach_the_programs():
    with tempfile.TemporaryDirectory() as d:
        sb = Sandbox(d)
        pid = sb.ids[0]
        local = os.path.join(sb.edr_src, pid + ".IMG")
        mapfile = os.path.join(d, "my.map")
        open(mapfile, "w").write("Group = Mapping\n  ProjectionName = Equirectangular\nEnd_Group\n")
        with sb.env():
            code = sb.run(local, "--project-res", "target", "--res", "1.27", "--map-file", mapfile,
                          "--stretch-range", "0,0.1", "--radiometric", "radiance", "--spice", "local",
                          "--no-spk-smithed", "--patch-size", "64", "--keep-intermediate")
        assert code == npp.EXIT_OK, code
        calls = sb.calls()
        # own map file: no mosrange; fixed range: no percent; projected straight to the tile pixel size: no downscale
        assert [c.split()[0] for c in calls] == ["lronac2isis", "spiceinit", "lronaccal", "lronacecho", "cam2map",
                                                 "stats", "gdal_translate"], calls
        assert "web=" not in calls[1] and "spksmithed" not in calls[1], calls[1]
        assert "radiometrictype=RADIANCE" in calls[2]
        assert calls[4].endswith(".map.cub map=%s warpalgorithm=forwardpatch patchsize=64 pixres=mpp resolution=1.27"
                                 % mapfile), calls[4]
        assert " -ot Byte -scale 0 0.1 " in calls[6] and "-tr" not in calls[6], calls[6]
        rec = sb.record(pid)
        assert rec["edr"]["downloaded"] is False and rec["stretch"] == {"mode": "fixed", "low": 0.0, "high": 0.1}
        assert rec["tiles"]["resampling"] == "none" and "map" not in rec
        assert os.path.isfile(local)                                       # a local EDR is never deleted
        assert os.path.isfile(os.path.join(sb.work, pid, pid + ".map8.tif"))  # kept on request
        with rasterio.open(sb.fixture) as f:                               # nothing was resampled
            a = f.read(1)
        with rasterio.open(os.path.join(sb.out, "tiles", pid, pid + "_r001_c000.tif")) as tl:
            assert (tl.read(1) == a[1024:2048, 0:1024]).all()

        # ISIS's sinusoidal template, a percentile stretch, and resampling left to the tile step
        sb = Sandbox(os.path.join(d, "second"))
        with sb.env():
            code = sb.run(pid + "=" + sb.url(pid), "--projection", "sinusoidal", "--stretch-percent", "0.5,99.5",
                          "--resampling", "average")
        assert code == npp.EXIT_OK, code
        calls = sb.calls()
        assert [c.split()[0] for c in calls] == ["lronac2isis", "spiceinit", "lronaccal", "lronacecho", "cam2map",
                                                 "stats", "percent", "gdal_translate"], calls
        assert calls[4].endswith(".map.cub pixres=camera") and "map=" not in calls[4], calls[4]
        assert "percentage=0.5,99.5" in calls[6]
        assert " -ot Byte -scale 0.0125 0.0875 " in calls[7], calls[7]
        rec = sb.record(pid)
        assert rec["stretch"] == {"mode": "percent", "percent": [0.5, 99.5], "low": 0.0125, "high": 0.0875}
        assert rec["tiles"]["resampling"] == "average" and rec["tiles"]["native_pixel_m"] == [1.27, 1.27]

        # special pixels in the projected image: the valid minimum and maximum are handed to -scale
        sb = Sandbox(os.path.join(d, "third"))
        with sb.env(STUB_SPECIAL="7"):
            assert sb.run(pid + "=" + sb.url(pid)) == npp.EXIT_OK
        assert " -ot Byte -scale -0.0011 0.2137 " in sb.calls()[7], sb.calls()[7]
        rec = sb.record(pid)
        assert rec["stretch"]["mode"] == "minmax_given" and rec["stretch"]["special_pixels"] == 7, rec["stretch"]
        assert any("special pixels" in m for m in rec["warnings"]), rec["warnings"]

        # stats failing is only noted; the conversion is the plain command
        sb = Sandbox(os.path.join(d, "fourth"))
        with sb.env(STUB_FAIL="stats"):
            assert sb.run(pid + "=" + sb.url(pid)) == npp.EXIT_OK
        rec = sb.record(pid)
        assert rec["status"] == "ok" and rec["stretch"]["mode"] == "minmax" and rec["stretch"]["low"] is None
        assert any("stats did not give a result" in m for m in rec["warnings"]), rec["warnings"]
        assert " -ot Byte -scale /" in [c for c in sb.calls() if c.startswith("gdal_translate")][0]


def test_driver_failures_and_exit_codes():
    with tempfile.TemporaryDirectory() as d:
        sb = Sandbox(d)
        a, b = sb.ids
        specs = [a + "=" + sb.url(a), b + "=" + sb.url(b)]
        with sb.env(STUB_FAIL="lronaccal:" + b):
            code = sb.run(*specs)
        assert code == npp.EXIT_SOME_FAILED, code
        rec = sb.record(b)
        assert rec["status"] == "failed" and rec["failed_step"] == "lronaccal", rec
        assert "told to fail" in rec["error"] and "exit code 1" in rec["error"], rec["error"]
        assert [s["step"] for s in rec["steps"]] == ["fetch", "lronac2isis", "spiceinit", "lronaccal"]
        assert not os.path.exists(os.path.join(sb.out, "tiles", b))
        assert not os.path.exists(os.path.join(sb.work, b))
        assert sb.record(a)["status"] == "ok"
        rows = {r["product_id"]: r for r in csv.DictReader(open(os.path.join(sb.out, "run_summary.csv")))}
        assert rows[b]["failed_step"] == "lronaccal" and rows[a]["status"] == "ok"

        with sb.env(STUB_FAIL="cam2map"):
            assert sb.run(*specs) == npp.EXIT_ALL_FAILED

        with sb.env(STUB_FAIL="gdal_translate:downscale"):
            assert sb.run(specs[0]) == npp.EXIT_ALL_FAILED
        rec = sb.record(a)
        assert rec["failed_step"] == "downscale" and "told to fail" in rec["error"], rec["error"]
        assert not os.path.exists(os.path.join(sb.out, "tiles", a)) and not os.path.exists(os.path.join(sb.work, a))

        # an 8-bit image in which every data pixel is white (a failed stretch) is refused
        flat = os.path.join(d, "flat.tif")
        with rasterio.open(sb.fixture) as f:
            profile, white = f.profile, np.where(f.read(1) > 0, 255, 0).astype("uint8")
        with rasterio.open(flat, "w", **profile) as dst:
            dst.write(white, 1)
        with sb.env(STUB_FIXTURE=flat):
            assert sb.run(specs[0]) == npp.EXIT_ALL_FAILED
        rec = sb.record(a)
        assert rec["failed_step"] == "tiles" and "flat" in rec["error"], rec["error"]
        assert not os.path.exists(os.path.join(sb.out, "tiles", a))

        # --resume retries only the product that failed
        open(os.path.join(sb.state, "calls.log"), "w").close()
        with sb.env(STUB_FAIL="cam2map:" + b):
            sb.run(*specs)
        open(os.path.join(sb.state, "calls.log"), "w").close()
        with sb.env():
            assert sb.run(*specs, "--resume") == npp.EXIT_OK
        assert all(b in c for c in sb.calls()), sb.calls()


def test_driver_retry_timeout_and_bad_download():
    with tempfile.TemporaryDirectory() as d:
        sb = Sandbox(d)
        a, b = sb.ids
        with sb.env(STUB_SPICE_FAILS="1"):
            assert sb.run(a + "=" + sb.url(a)) == npp.EXIT_OK
        spice = [s for s in sb.record(a)["steps"] if s["step"] == "spiceinit"][0]
        assert spice["attempts"] == 2 and spice["exit_code"] == 0, spice

        with sb.env(STUB_SPICE_FAILS="9"):
            assert sb.run(a + "=" + sb.url(a), "--spice-tries", "2") == npp.EXIT_ALL_FAILED
        rec = sb.record(a)
        assert rec["failed_step"] == "spiceinit" and rec["steps"][-1]["attempts"] == 2, rec["steps"][-1]

        with sb.env(STUB_SLEEP="cam2map:30"):
            assert sb.run(a + "=" + sb.url(a), "--step-timeout", "1") == npp.EXIT_ALL_FAILED
        rec = sb.record(a)
        assert rec["failed_step"] == "cam2map" and "time limit" in rec["error"], rec["error"]
        assert rec["steps"][-1]["seconds"] < 10

        make_fake_edr(os.path.join(sb.edr_src, b + ".IMG"), truncate=100)
        with sb.env():
            assert sb.run(b + "=" + sb.url(b), "--download-tries", "1") == npp.EXIT_ALL_FAILED
        rec = sb.record(b)
        assert rec["failed_step"] == "fetch" and "label says" in rec["error"], rec["error"]
        assert not os.path.exists(os.path.join(sb.work, "edr", b + ".IMG"))

        with sb.env():   # a bare id, nothing on disk, look-ups switched off
            assert sb.run(a) == npp.EXIT_ALL_FAILED
        assert "no download address" in sb.record(a)["error"]


def test_preflight_and_usage():
    with tempfile.TemporaryDirectory() as d:
        sb = Sandbox(d)
        a = sb.ids[0]
        with sb.env(PATH="/usr/bin:/bin"):
            assert sb.run(a + "=" + sb.url(a)) == npp.EXIT_PREFLIGHT
        pre = json.load(open(os.path.join(sb.out, "preflight.json")))
        assert not pre["ok"]
        failed = [c["check"] for c in pre["checks"] if c["required"] and not c["ok"]]
        assert "program:spiceinit" in failed and "program:lronaccal" in failed, failed
        assert "program:mosrange" in failed and "program:gdal_translate" in failed, failed
        assert "program:percent" not in failed, failed          # only asked for with --stretch-percent
        assert not os.path.exists(os.path.join(sb.out, "products"))
        with sb.env(ISISDATA=os.path.join(d, "nowhere")):
            assert sb.run(a + "=" + sb.url(a)) == npp.EXIT_PREFLIGHT
        with sb.env():
            assert sb.run("--preflight-only") == npp.EXIT_OK
            assert sb.run() == npp.EXIT_USAGE
            assert sb.run("not-a-product") == npp.EXIT_USAGE
            assert sb.run(a, "--map-file", os.path.join(d, "missing.map")) == npp.EXIT_USAGE
            assert sb.run(a, "--stretch-range", "1,0") == npp.EXIT_USAGE
            assert sb.run(a, "--stretch-range", "0,1", "--stretch-percent", "1,99") == npp.EXIT_USAGE
            assert sb.run(a, "--patch-size", "0") == npp.EXIT_USAGE
            assert sb.run("--list", os.path.join(d, "missing.txt")) == npp.EXIT_USAGE


PLAIN_TESTS = [test_product_specs, test_list_files, test_label_size_and_numbers, test_grid_plan]
IMAGE_TESTS = [test_tiles_resampled, test_tiles_exact_average_and_copy, test_tiles_reject_bad_input_and_skip_empty,
               test_tiles_cut_only_with_centre_longitude_above_180,
               test_driver_success, test_driver_options_reach_the_programs, test_driver_failures_and_exit_codes,
               test_driver_retry_timeout_and_bad_download, test_preflight_and_usage]


def main():
    skipped = 0
    for t in PLAIN_TESTS + IMAGE_TESTS:
        if t in IMAGE_TESTS and not HAVE_RASTERIO:
            print("skip %s (rasterio or numpy missing)" % t.__name__)
            skipped += 1
            continue
        t()
        print("ok   %s" % t.__name__)
    print("all tests passed" + (" (%d skipped)" % skipped if skipped else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
