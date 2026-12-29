#!/usr/bin/env python3
"""Self-test for make_frigoris_image_list.py with made-up footprints.

Standard library only. Run:  python3 skylight/test_make_frigoris_image_list.py
It builds fake footprint zips (same attribute names as the LROC files) in a
temporary folder and checks the counts the script reports. It never touches
the network and never reads real LROC data.
"""

import csv
import io
import json
import os
import random
import struct
import sys
import tempfile
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_frigoris_image_list as m  # noqa: E402

FIELDS = [  # (name, length) all written as text columns
    ("PRODUCT_ID", 16), ("URL", 120), ("FILE_SPECI", 80), ("MISSION_PH", 40), ("START_TIME", 24),
    ("SLEW_ANGLE", 10), ("IMAGE_LINE", 8), ("LINE_SAMPL", 8), ("SAMPLE_BIT", 4),
    ("SCALEPIXWD", 10), ("SCALEPIXHT", 10), ("RESOLUTION", 10),
    ("EMSSN_ANG", 10), ("INC_ANGLE", 10), ("PHASE_ANGL", 10),
    ("CENTER_LAT", 12), ("CENTER_LON", 12),
    ("UPRGHT_LAT", 12), ("UPRGHT_LON", 12), ("LORGHT_LAT", 12), ("LORGHT_LON", 12),
    ("LOLEFT_LAT", 12), ("LOLEFT_LON", 12), ("UPLEFT_LAT", 12), ("UPLEFT_LON", 12),
]


def write_dbf(records, deleted=()):
    """Minimal dBASE III writer. records: list of dicts of text."""
    rec_len = 1 + sum(n for _f, n in FIELDS)
    head_len = 32 + 32 * len(FIELDS) + 1
    out = io.BytesIO()
    out.write(struct.pack("<BBBBIHH20x", 3, 126, 12, 21, len(records), head_len, rec_len))
    for name, length in FIELDS:
        out.write(struct.pack("<11sc4xBB14x", name.encode(), b"C", length, 0))
    out.write(b"\r")
    for i, rec in enumerate(records):
        out.write(b"*" if i in deleted else b" ")
        for name, length in FIELDS:
            out.write(str(rec.get(name, "")).encode("latin-1")[:length].ljust(length))
    out.write(b"\x1a")
    return out.getvalue()


def write_shp_polygons(polys):
    """Minimal .shp writer. polys: list of list-of-rings, ring = [(x, y), ...]."""
    body = io.BytesIO()
    for num, rings in enumerate(polys, 1):
        pts = [p for r in rings for p in r]
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        content = struct.pack("<i4dii", 5, min(xs), min(ys), max(xs), max(ys), len(rings), len(pts))
        start = 0
        for r in rings:
            content += struct.pack("<i", start)
            start += len(r)
        for x, y in pts:
            content += struct.pack("<2d", x, y)
        body.write(struct.pack(">ii", num, len(content) // 2))
        body.write(content)
    data = body.getvalue()
    header = struct.pack(">i5ii", 9994, 0, 0, 0, 0, 0, (100 + len(data)) // 2)
    header += struct.pack("<ii8d", 1000, 5, -180, -90, 180, 90, 0, 0, 0, 0)
    return header + data


def strip(pid, clat, clon, res, inc, emi, lon360=False, half_w=0.08, half_h=0.45):
    def lon(x):
        return "%.5f" % ((x + 360.0) if (lon360 and x < 0) else x)
    return {
        "PRODUCT_ID": pid, "URL": "https://example.invalid/EDR/%s.IMG" % pid,
        "MISSION_PH": "SCIENCE MISSION", "START_TIME": "2011-01-01T00:00:00",
        "SLEW_ANGLE": "0.0", "IMAGE_LINE": "52224", "LINE_SAMPL": "5064", "SAMPLE_BIT": "8",
        "SCALEPIXWD": "%.3f" % res, "SCALEPIXHT": "%.3f" % res, "RESOLUTION": "%.3f" % res,
        "EMSSN_ANG": "%.2f" % emi, "INC_ANGLE": "%.2f" % inc, "PHASE_ANGL": "%.2f" % inc,
        "CENTER_LAT": "%.5f" % clat, "CENTER_LON": lon(clon),
        "UPRGHT_LAT": "%.5f" % (clat + half_h), "UPRGHT_LON": lon(clon + half_w),
        "LORGHT_LAT": "%.5f" % (clat - half_h), "LORGHT_LON": lon(clon + half_w),
        "LOLEFT_LAT": "%.5f" % (clat - half_h), "LOLEFT_LON": lon(clon - half_w),
        "UPLEFT_LAT": "%.5f" % (clat + half_h), "UPLEFT_LON": lon(clon - half_w),
    }


def approx(a, b, tol):
    return abs(a - b) <= tol


def test_dbf():
    recs = [strip("M1LE", 53, -36, 0.5, 60, 1), strip("M2RE", 53, -36, 0.5, 60, 1),
            strip("M3LE", 53, -36, 0.5, 60, 1)]
    data = write_dbf(recs, deleted={1})
    names = m.dbf_field_names(io.BytesIO(data))
    assert names == [f for f, _n in FIELDS], names
    got = list(m.iter_dbf(io.BytesIO(data), ["PRODUCT_ID", "INC_ANGLE"]))
    assert [g["PRODUCT_ID"] for g in got] == ["M1LE", "M3LE"], got
    assert set(got[0].keys()) == {"PRODUCT_ID", "INC_ANGLE"}
    assert got[0]["INC_ANGLE"] == "60.00"


def test_edr_address():
    # real record (footprint file) and its real EDR address, checked on 2026-12-21
    spec = "LRO-L-LROC-3-CDR-V1.0/LROLRC_1010/DATA/SCI/2012018/NAC/M181545193RC.IMG"
    assert m.edr_from_cdr("M181545193RC", spec) == (
        "M181545193RE",
        "https://pds.lroc.im-ldi.com/data/LRO-L-LROC-2-EDR-V1.0/LROLRC_0010/"
        "DATA/SCI/2012018/NAC/M181545193RE.IMG")
    # volumes with a letter (2018 on)
    assert m.edr_from_cdr(
        "M1323334218LC",
        "LRO-L-LROC-3-CDR-V1.0/LROLRC_1041A/DATA/ESM4/2019260/NAC/M1323334218LC.IMG")[1] == (
        "https://pds.lroc.im-ldi.com/data/LRO-L-LROC-2-EDR-V1.0/LROLRC_0041A/"
        "DATA/ESM4/2019260/NAC/M1323334218LE.IMG")
    assert m.edr_from_cdr("M1LC", "LRO-L-LROC-3-CDR-V1.0/LROLRC_10411/DATA/M1LC.IMG") == ("M1LE", "")
    assert m.edr_from_cdr("M181545193RC", "") == ("M181545193RE", "")
    assert m.edr_from_cdr("M181545193RC", "SOMETHING/ELSE/M181545193RC.IMG") == ("M181545193RE", "")
    assert m.edr_from_cdr("M181545193RC", spec.replace("M181545193RC", "M999RC")) == ("M181545193RE", "")
    assert approx(m.edr_megabytes(52224, 5064), 264.4674, 0.001)   # real file: 264,467,400 bytes


def test_geometry():
    sq = [(0, 0), (2, 0), (2, 2), (0, 2)]
    hull = m.convex_hull([(2, 2), (0, 0), (0, 2), (2, 0)])  # any order
    assert len(hull) == 4 and m.point_in_convex((1, 1), hull)
    assert not m.point_in_convex((3, 1), hull)
    clipped = m.clip_to_box(sq, (1, 3, 1, 3))  # south, north, west, east
    assert approx(m.area_km2(clipped) / m.area_km2(sq), 0.25, 0.01)
    assert m.clip_to_box(sq, (5, 6, 5, 6)) == []
    # 1 x 1 degree at the equator is about 30.3 x 30.3 km
    assert approx(m.area_km2([(0, -0.5), (1, -0.5), (1, 0.5), (0, 0.5)]), 30.32 ** 2, 2.0)
    # at 60N the same box is half as wide
    assert approx(m.area_km2([(0, 59.5), (1, 59.5), (1, 60.5), (0, 60.5)]), 30.32 ** 2 / 2, 2.0)
    assert m.norm_lon(321.0) == -39.0 and m.norm_lon(-39.0) == -39.0
    assert m.scale_box((52, 55, -39, -33), 2.0, min_south=50.0) == (50.5, 56.5, -42.0, -30.0)
    assert m.scale_box((52, 55, -39, -33), 3.0, min_south=50.0)[0] == 50.0


def test_mare_and_shp():
    left_half = [[(-39, 52), (-39, 55), (-36, 55), (-36, 52), (-39, 52)]]
    with_hole = [[(20, 50), (20, 58), (34, 58), (34, 50), (20, 50)],
                 [(25, 52), (31, 52), (31, 55), (25, 55), (25, 52)]]
    shp = write_shp_polygons([left_half, with_hole])
    rings = m.read_shp_polygons(shp)
    assert len(rings) == 3 and len(rings[0]) == 5, rings
    tmp = tempfile.mkdtemp()
    zp = os.path.join(tmp, "mare.zip")
    with zipfile.ZipFile(zp, "w") as zf:
        zf.writestr("MARE.SHP", shp)
    edges = m.load_mare_edges(zp, (45, 66))
    assert approx(m.mare_fraction(edges, (52, 55, -39, -33)), 0.5, 0.03)
    assert approx(m.mare_fraction(edges, (52, 55, 25, 31)), 0.0, 0.001)   # the hole
    assert approx(m.mare_fraction(edges, (56, 57, 22, 30)), 1.0, 0.001)


def build_fixture(workdir):
    rng = random.Random(7)
    eq, np_ = [], []

    def centre():
        return rng.uniform(52.0, 55.0), rng.uniform(-39.0, -33.0)

    for i in range(400):   # pass ESSA
        lat, lon = centre()
        eq.append(strip("M1%05dLE" % i, lat, lon, rng.uniform(0.5, 1.45), rng.uniform(55, 69), 1.0,
                        lon360=(i % 2 == 0)))
    for i in range(200):   # relaxed only (resolution)
        lat, lon = centre()
        eq.append(strip("M2%05dRE" % i, lat, lon, rng.uniform(1.55, 2.0), 60.0, 1.0, lon360=True))
    for i in range(100):   # incidence too high
        lat, lon = centre()
        eq.append(strip("M3%05dLE" % i, lat, lon, 0.5, 75.0, 1.0))
    for i in range(50):    # emission too high
        lat, lon = centre()
        eq.append(strip("M4%05dLE" % i, lat, lon, 0.5, 60.0, 10.0))
    for i in range(30):    # far from Frigoris
        eq.append(strip("M5%05dLE" % i, 10.0, -36.0, 0.5, 60.0, 1.0))
    eq.append(strip("M600000LE", 53.0, -36.0, 1.5, 60.0, 1.0))   # exactly 1.5: relaxed only
    eq.append(dict(strip("M700000LE", 53.0, -36.0, 0.5, 60.0, 1.0), UPLEFT_LAT=""))  # no corner
    np_.extend(eq[:20])    # same products again in the polar file
    with zipfile.ZipFile(os.path.join(workdir, "NAC_EQ_SCIENCE_MISSION_180.ZIP"), "w") as zf:
        zf.writestr("NAC_EQ_SCIENCE_MISSION_180.DBF", write_dbf(eq))
        zf.writestr("NAC_EQ_SCIENCE_MISSION_180.SHP", b"not read")
    with zipfile.ZipFile(os.path.join(workdir, "NAC_NP_SCIENCE_MISSION.ZIP"), "w") as zf:
        zf.writestr("SHAPEFILE/NAC_NP_SCIENCE_MISSION.dbf", write_dbf(np_))
    mare = [[(-45, 50), (-45, 58), (-30, 58), (-30, 50), (-45, 50)]]
    with zipfile.ZipFile(os.path.join(workdir, m.MARE_ZIP), "w") as zf:
        zf.writestr("LROC_GLOBAL_MARE_180.SHP", write_shp_polygons([mare]))
    with open(os.path.join(workdir, m.PITS_CSV), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["Name", "Latitude", "Longitude", "Terrain"])
        wr.writerow(["Fake Pit 1", "53.5", "324.0", "Mare"])      # 36W, inside box W
        wr.writerow(["Fake Pit 2", "8.3", "33.2", "Mare"])


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def test_end_to_end():
    work, out = tempfile.mkdtemp(), tempfile.mkdtemp()
    build_fixture(work)
    # fixed box: every strip centred in the box keeps at least a quarter inside it
    rc = m.main(["--workdir", work, "--outdir", out, "--box", "52", "55", "-39", "-33", "--no-resize"])
    assert rc == 0
    with open(os.path.join(out, "frigoris_summary.json")) as fh:
        s = json.load(fh)
    assert s["images_in_window"] == 400 + 200 + 100 + 50 + 1, s["images_in_window"]
    assert s["cache_stats"]["duplicates"] == 20 and s["cache_stats"]["no_corners"] == 1
    assert s["essa"]["n_images"] == 400, s["essa"]
    assert s["relaxed"]["n_images"] == 601, s["relaxed"]
    assert approx(s["final_box_mare_frac"], 1.0, 0.001)
    assert [p["name"] for p in s["final_box_known_pits"]] == ["Fake Pit 1"]
    assert s["north_of_50N"] is True
    assert approx(s["essa"]["download_gb"], 400 * 52224 * 5064 / 1e9, 0.5)
    assert 0.9 < s["essa"]["coverage_frac"] <= 1.0
    rows = read_csv(os.path.join(out, "frigoris_images_essa.csv"))
    assert len(rows) == 400 and all(r["passes_essa"] == "1" for r in rows)
    assert all(-39.6 < float(r["center_lon"]) < -32.4 for r in rows)      # 0-360 input normalised
    ranks = [int(r["coverage_rank"]) for r in rows if int(r["coverage_rank"]) > 0]
    assert ranks == list(range(1, len(ranks) + 1)) and len(ranks) == s["essa"]["n_images_adding_coverage"]
    gains = [float(r["coverage_gain_pct"]) for r in rows[:len(ranks)]]
    assert all(a >= b for a, b in zip(gains, gains[1:])), "greedy gains must not increase"
    assert approx(sum(gains), 100 * s["essa"]["coverage_frac"], 0.5)
    with open(os.path.join(out, "frigoris_images_essa_urls.txt")) as fh:
        assert len(fh.read().split()) == 400
    # the made-up records carry no FILE_SPECI: EDR id is still derived, address falls back
    assert all(r["edr_product_id"].endswith("E") and r["edr_url"] == "" for r in rows)
    assert any("no EDR download address" in n for n in s["notes"]), s["notes"]
    assert 0 < s["essa"]["download_gb_adding_coverage"] <= s["essa"]["download_gb"]
    # the cut-down list holds exactly the images that add coverage, in the same order
    cover = read_csv(os.path.join(out, "frigoris_images_essa_coverage.csv"))
    assert [r["product_id"] for r in cover] == [r["product_id"] for r in rows if int(r["coverage_rank"]) > 0]
    assert len(cover) == s["essa"]["n_images_adding_coverage"] and cover[0]["coverage_rank"] == "1"
    with open(os.path.join(out, "frigoris_images_essa_coverage_urls.txt")) as fh:
        assert len(fh.read().split()) == len(cover)
    assert os.path.exists(os.path.join(out, "frigoris_images_relaxed_coverage.csv"))
    relaxed_rows = read_csv(os.path.join(out, "frigoris_images_relaxed.csv"))
    assert sum(r["passes_essa"] == "0" for r in relaxed_rows) == 201
    grid = read_csv(os.path.join(out, "frigoris_grid_counts.csv"))
    assert sum(int(g["images_all"]) for g in grid) == 751
    assert sum(int(g["images_essa"]) for g in grid) == 400

    # automatic choice + resize from the cache: box W is the only one with images
    out2 = tempfile.mkdtemp()
    rc = m.main(["--workdir", work, "--outdir", out2, "--target", "300"])
    assert rc == 0
    with open(os.path.join(out2, "frigoris_summary.json")) as fh:
        s2 = json.load(fh)
    assert s2["chosen_candidate"] == "W_west_frigoris", s2["chosen_candidate"]
    assert 285 <= s2["essa"]["n_images"] <= 315, s2["essa"]["n_images"]
    assert s2["final_box_south_north_west_east"][0] >= 50.0
    assert s2["sized_with"] == "essa"

    # too few ESSA images -> sized with the relaxed setting, and it says so
    out3 = tempfile.mkdtemp()
    rc = m.main(["--workdir", work, "--outdir", out3, "--target", "300", "--inc", "56"])
    assert rc == 0
    with open(os.path.join(out3, "frigoris_summary.json")) as fh:
        s3 = json.load(fh)
    assert s3["sized_with"] == "relaxed" and any("Too few" in n for n in s3["notes"]), s3["notes"]

    # no zips at all -> clear message, exit code 2
    assert m.main(["--workdir", tempfile.mkdtemp(), "--outdir", tempfile.mkdtemp()]) == 2


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("ok  " + name)
    print("all tests passed")
