#!/usr/bin/env python3
"""Build the LROC NAC image list for a Mare Frigoris pilot box (skylight search).

Standard library only (Python 3.8+). Nothing to install.

What it does
  1. (optional, --download) fetches the official LROC NAC footprint shapefiles
     (one zip per mission phase, EQ band 60S-60N and NP band 60N-90N), the
     LROC mare boundary shapefile and the Lunar Pit Atlas CSV.
  2. Reads only the attribute tables (.dbf) straight from the zips. Footprints
     are rebuilt from the four corner latitude/longitude attributes, so the
     map projection of the shapefile geometry does not matter.
  3. Keeps every NAC image whose footprint touches a wide Frigoris window and
     writes them to a cache CSV, so later runs with another box are instant.
  4. Scores the candidate boxes (image counts at the ESSA criteria and at one
     relaxed setting, area covered, download size, mare fraction, known pits).
  5. Picks a box (or takes --box), resizes it around its centre until about
     --target images pass, and writes the image lists and a summary.

Typical run on the Mac
  python3 skylight/make_frigoris_image_list.py --download \
      --workdir ~/lroc_footprints --outdir skylight/frigoris_list

If the built-in download fails (certificates, proxy), fetch the same files with
curl and run again without --download:
  mkdir -p ~/lroc_footprints && cd ~/lroc_footprints
  python3 <repo>/skylight/make_frigoris_image_list.py --print-urls | xargs -n 1 curl -fLO

Image criteria (ESSA, Le Corre et al. 2025): resolution better than 1.5 m/px,
incidence under 70 deg, emission under 5 deg. Relaxed setting: resolution up to
2.0 m/px, same angles (ESSA training images as coarse as about 1.83 m/px were
upscaled to 1.5 m/px).
"""

import argparse
import bisect
import csv
import datetime
import heapq
import io
import json
import math
import os
import struct
import sys
import time
import urllib.error
import urllib.request
import zipfile

R_MOON_KM = 1737.4
KM_PER_DEG = math.pi * R_MOON_KM / 180.0

BASE_URL = ("https://pds.lroc.im-ldi.com/data/LRO-L-LROC-5-RDR-V1.0/"
            "LROLRC_2001/EXTRAS/SHAPEFILE")

# Mission phases in time order. Names as used in the LROC shapefile products.
PHASES = [
    "COMMISSIONING",                    # 2009-06-23 .. 2009-09-15
    "NOMINAL_MISSION",                  # .. 2010-09-16
    "SCIENCE_MISSION",                  # .. 2012-09-15
    "EXTENDED_SCIENCE_MISSION",         # .. 2014-09-15
    "SECOND_EXTENDED_SCIENCE_MISSION",  # .. 2016-09-15
    "THIRD_EXTENDED_SCIENCE_MISSION",   # .. 2019-09-15
    "FOURTH_EXTENDED_SCIENCE_MISSION",  # .. 2022-10-01
    "FIFTH_EXTENDED_SCIENCE_MISSION",   # .. 2025-10-01
    "SIXTH_EXTENDED_SCIENCE_MISSION",   # 2025-10-01 ..
]

# The footprint files describe the calibrated (CDR) products: PRODUCT_ID ends
# in C, FILE_SPECI is the CDR path and URL is a product web page, not a file.
# The processing chain starts from the raw EDR, so the EDR id and address are
# derived from the CDR path (see edr_from_cdr).
PDS_DATA_URL = "https://pds.lroc.im-ldi.com/data/"

MARE_ZIP = "LROC_GLOBAL_MARE_180.ZIP"
MARE_URL = BASE_URL + "/LROC_GLOBAL_MARE/" + MARE_ZIP
PITS_CSV = "LUNAR_PIT_LOCATIONS.CSV"
PITS_URL = BASE_URL + "/LUNAR_PIT_LOCATIONS/" + PITS_CSV

# Wide window around Mare Frigoris (south, north, west, east; east-positive
# longitudes in -180..180). Every image touching it goes to the cache CSV.
WINDOW = (45.0, 66.0, -50.0, 45.0)

# Candidate pilot boxes, in order of preference (south, north, west, east).
# Positions come from general lunar geography, not from footprint data; the
# script checks each one against the mare boundary file and the image counts.
CANDIDATES = [
    ("W_west_frigoris", (52.0, 55.0, -39.0, -33.0),
     "West Frigoris east of Harpalus: lowest latitude part of the mare that "
     "is still north of 50N (more images under 70 deg incidence); the "
     "western mare is reported to hold the youngest basalts (not checked "
     "for this exact box)."),
    ("E_east_frigoris", (52.0, 55.0, 25.0, 31.0),
     "East Frigoris south-east of Galle: same latitude advantage; the "
     "eastern mare is reported to have older basalts and polygonal wrinkle "
     "ridges (not checked for this exact box)."),
    ("C_central_frigoris", (55.0, 58.0, -2.0, 4.0),
     "Central Frigoris around the IAU centre point (56.0N, 1.4E): widest "
     "part of the mare, higher latitude so fewer images pass the incidence "
     "limit."),
]

ESSA = {"name": "essa", "res_max": 1.5, "res_inclusive": False,
        "inc_max": 70.0, "emi_max": 5.0}
RELAXED = {"name": "relaxed", "res_max": 2.0, "res_inclusive": True,
           "inc_max": 70.0, "emi_max": 5.0}

CACHE_FIELDS = [
    "product_id", "mission_phase", "start_time", "resolution_m",
    "scale_width_m", "scale_height_m", "incidence_deg", "emission_deg",
    "phase_deg", "slew_deg", "center_lat", "center_lon",
    "ul_lat", "ul_lon", "ur_lat", "ur_lon", "lr_lat", "lr_lon",
    "ll_lat", "ll_lon", "image_lines", "line_samples", "sample_bits",
    "url", "file_spec", "source",
]

LIST_FIELDS = [
    "product_id", "pair_id", "nac_side", "mission_phase", "start_time",
    "resolution_m", "incidence_deg", "emission_deg", "phase_deg", "slew_deg",
    "center_lat", "center_lon", "image_lines", "line_samples", "est_edr_mb",
    "footprint_km2", "overlap_km2", "overlap_frac", "coverage_rank",
    "coverage_gain_pct", "passes_essa", "edr_product_id", "edr_url", "url",
    "source",
]


def log(msg):
    print(msg, flush=True)


def norm_lon(x):
    """East-positive longitude in -180..180."""
    return ((x + 180.0) % 360.0) - 180.0


# --------------------------------------------------------------------------
# Download
# --------------------------------------------------------------------------

def footprint_sources(phases, use_np=True):
    out = []
    for p in phases:
        name = "NAC_EQ_" + p
        out.append((name + "_180.ZIP", "%s/%s/%s_180.ZIP" % (BASE_URL, name, name)))
        if use_np:
            name = "NAC_NP_" + p
            out.append((name + ".ZIP", "%s/%s/%s.ZIP" % (BASE_URL, name, name)))
    return out


def download(url, dest, is_zip=True):
    """Fetch url to dest unless a good copy is already there. True if present."""
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        if not is_zip or zipfile.is_zipfile(dest):
            return True
        log("  existing file is not a valid zip, fetching again: " + dest)
    tmp = dest + ".part"
    req = urllib.request.Request(url, headers={"User-Agent": "nac-footprint-list/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as fh:
            total = 0
            while True:
                chunk = resp.read(1 << 20)
                if not chunk:
                    break
                fh.write(chunk)
                total += len(chunk)
    except (urllib.error.URLError, OSError) as exc:
        log("  NOT downloaded (%s): %s" % (exc, url))
        if os.path.exists(tmp):
            os.remove(tmp)
        return False
    if is_zip and not zipfile.is_zipfile(tmp):
        log("  NOT a zip file (kept nothing): " + url)
        os.remove(tmp)
        return False
    os.replace(tmp, dest)
    log("  downloaded %.1f MB  %s" % (total / 1e6, os.path.basename(dest)))
    return True


# --------------------------------------------------------------------------
# dBASE (.dbf) reader, streaming, no dependencies
# --------------------------------------------------------------------------

def _read_exact(fh, n):
    buf = b""
    while len(buf) < n:
        chunk = fh.read(n - len(buf))
        if not chunk:
            break
        buf += chunk
    return buf


def iter_dbf(fh, wanted=None):
    """Yield one dict per record: {FIELD_NAME: text}. Field names upper-cased.

    wanted: optional collection of field names; other columns are skipped.
    """
    head = _read_exact(fh, 32)
    if len(head) < 32:
        raise ValueError("dbf header too short")
    n_rec, head_len, rec_len = struct.unpack("<IHH", head[4:12])
    desc = _read_exact(fh, head_len - 32)
    fields = []
    pos = 1  # byte 0 of each record is the deletion flag
    for i in range(0, len(desc) - 31, 32):
        d = desc[i:i + 32]
        if d[0:1] == b"\r":
            break
        name = d[:11].split(b"\x00")[0].decode("latin-1").strip().upper()
        length = d[16]
        fields.append((name, pos, pos + length))
        pos += length
    if wanted is not None:
        wanted_u = set(w.upper() for w in wanted)
        fields = [f for f in fields if f[0] in wanted_u]
    for _ in range(n_rec):
        rec = _read_exact(fh, rec_len)
        if len(rec) < rec_len:
            break
        if rec[0:1] == b"*":
            continue
        yield {name: rec[a:b].decode("latin-1").strip() for name, a, b in fields}


def dbf_field_names(fh):
    head = _read_exact(fh, 32)
    head_len = struct.unpack("<H", head[8:10])[0]
    desc = _read_exact(fh, head_len - 32)
    names = []
    for i in range(0, len(desc) - 31, 32):
        d = desc[i:i + 32]
        if d[0:1] == b"\r":
            break
        names.append(d[:11].split(b"\x00")[0].decode("latin-1").strip().upper())
    return names


# Attribute names per the LROC shapefile README, with fallbacks.
FIELD_ALIASES = {
    "product_id": ["PRODUCT_ID", "PRODUCTID"],
    "mission_phase": ["MISSION_PH", "MISSION_PHASE_NAME"],
    "start_time": ["START_TIME"],
    "resolution_m": ["RESOLUTION", "RESOLUTIO"],
    "scale_width_m": ["SCALEPIXWD"],
    "scale_height_m": ["SCALEPIXHT"],
    "incidence_deg": ["INC_ANGLE", "INCIDENCE"],
    "emission_deg": ["EMSSN_ANG", "EMISSION"],
    "phase_deg": ["PHASE_ANGL", "PHASE_ANGLE"],
    "slew_deg": ["SLEW_ANGLE"],
    "center_lat": ["CENTER_LAT"],
    "center_lon": ["CENTER_LON"],
    "ul_lat": ["UPLEFT_LAT"], "ul_lon": ["UPLEFT_LON"],
    "ur_lat": ["UPRGHT_LAT"], "ur_lon": ["UPRGHT_LON"],
    "lr_lat": ["LORGHT_LAT"], "lr_lon": ["LORGHT_LON"],
    "ll_lat": ["LOLEFT_LAT"], "ll_lon": ["LOLEFT_LON"],
    "image_lines": ["IMAGE_LINE", "IMAGE_LINES"],
    "line_samples": ["LINE_SAMPL", "LINE_SAMPLES"],
    "sample_bits": ["SAMPLE_BIT", "SAMPLE_BITS"],
    "url": ["URL"],
    "file_spec": ["FILE_SPECI", "FILE_SPECIFICATION_NAME"],
}
REQUIRED = ["product_id", "center_lat", "center_lon", "incidence_deg",
            "emission_deg", "ul_lat", "ul_lon", "ur_lat", "ur_lon",
            "lr_lat", "lr_lon", "ll_lat", "ll_lon"]


def edr_from_cdr(product_id, file_spec):
    """EDR product id and download address for a footprint record.

    Rule (checked against known EDR addresses): data set LRO-L-LROC-3-CDR-V1.0
    -> LRO-L-LROC-2-EDR-V1.0, volume LROLRC_1nnn -> LROLRC_0nnn (volumes from
    2018 on carry a letter, LROLRC_1036A -> LROLRC_0036A), product id suffix
    C -> E. The address is "" when the record does not fit the rule.
    """
    pid = (product_id or "").strip()
    spec = (file_spec or "").strip().replace("\\", "/")
    if len(pid) < 3 or pid[-1] not in "CE":
        return "", ""
    edr_id = pid[:-1] + "E"
    parts = spec.split("/")
    if len(parts) < 3 or not parts[-1].upper().startswith(pid.upper()):
        return edr_id, ""
    if parts[0] == "LRO-L-LROC-3-CDR-V1.0":
        vol = parts[1]
        tail = vol[8:]
        if not (vol.startswith("LROLRC_1") and tail[:3].isdigit()
                and (len(tail) == 3 or (len(tail) == 4 and tail[3].isalpha()))):
            return edr_id, ""
        parts[0] = "LRO-L-LROC-2-EDR-V1.0"
        parts[1] = "LROLRC_0" + tail
    elif parts[0] != "LRO-L-LROC-2-EDR-V1.0":
        return edr_id, ""
    parts[-1] = edr_id + ".IMG"
    return edr_id, PDS_DATA_URL + "/".join(parts)


def edr_megabytes(lines, samples):
    """Size of the raw EDR file: 8-bit samples plus one label record."""
    return (lines + 1.0) * samples / 1e6 if lines and samples else 0.0


def to_float(text):
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def read_footprint_zip(path, window, stats):
    """Yield cache rows (dicts keyed by CACHE_FIELDS) for images touching window."""
    s, n, w, e = window
    with zipfile.ZipFile(path) as zf:
        dbfs = [m for m in zf.namelist() if m.lower().endswith(".dbf")]
        if not dbfs:
            log("  no .dbf inside " + os.path.basename(path))
            return
        for member in dbfs:
            with zf.open(member) as raw:
                names = dbf_field_names(io.BufferedReader(raw, 1 << 20))
            colmap = {}
            for key, aliases in FIELD_ALIASES.items():
                for a in aliases:
                    if a in names:
                        colmap[key] = a
                        break
            missing = [k for k in REQUIRED if k not in colmap]
            if "resolution_m" not in colmap and "scale_width_m" not in colmap:
                missing.append("resolution_m")
            if missing:
                log("  SKIPPED %s: missing attribute(s) %s" % (member, ", ".join(missing)))
                log("  attributes present: " + ", ".join(names))
                stats["members_skipped"] += 1
                continue
            wanted = set(colmap.values())
            src = os.path.basename(path)
            with zf.open(member) as raw:
                for rec in iter_dbf(io.BufferedReader(raw, 1 << 20), wanted):
                    stats["records_read"] += 1
                    lats = [to_float(rec[colmap[k]]) for k in ("ul_lat", "ur_lat", "lr_lat", "ll_lat")]
                    lons = [to_float(rec[colmap[k]]) for k in ("ul_lon", "ur_lon", "lr_lon", "ll_lon")]
                    if None in lats or None in lons:
                        stats["no_corners"] += 1
                        continue
                    if max(lats) < s or min(lats) > n:
                        continue
                    lons = [norm_lon(x) for x in lons]
                    if max(lons) - min(lons) > 30.0:
                        # crosses the +-180 seam or bad geometry; never Frigoris
                        continue
                    if max(lons) < w or min(lons) > e:
                        continue
                    row = {}
                    for key in FIELD_ALIASES:
                        row[key] = rec.get(colmap.get(key, ""), "")
                    row["ul_lon"], row["ur_lon"], row["lr_lon"], row["ll_lon"] = (
                        "%.5f" % x for x in lons)
                    clon = to_float(row["center_lon"])
                    if clon is not None:
                        row["center_lon"] = "%.5f" % norm_lon(clon)
                    row["source"] = src
                    stats["in_window"] += 1
                    yield row


def build_cache(zip_paths, window, cache_path):
    stats = {"records_read": 0, "in_window": 0, "no_corners": 0,
             "members_skipped": 0, "duplicates": 0}
    seen = set()
    t0 = time.time()
    tmp = cache_path + ".part"
    with open(tmp, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=CACHE_FIELDS)
        wr.writeheader()
        for path in zip_paths:
            before = stats["in_window"]
            log("reading " + os.path.basename(path))
            for row in read_footprint_zip(path, window, stats):
                pid = row["product_id"]
                if pid in seen:
                    stats["duplicates"] += 1
                    continue
                seen.add(pid)
                wr.writerow(row)
            log("  %d images in the Frigoris window so far (+%d)"
                % (len(seen), stats["in_window"] - before))
    os.replace(tmp, cache_path)
    stats["unique_in_window"] = len(seen)
    stats["seconds"] = round(time.time() - t0, 1)
    return stats


# --------------------------------------------------------------------------
# Geometry (longitude/latitude plane; fine for boxes a few degrees wide)
# --------------------------------------------------------------------------

def convex_hull(points):
    pts = sorted(set(points))
    if len(pts) < 3:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def area_km2(poly):
    """Area of a lon/lat polygon in km2 (equirectangular, cos of mean lat)."""
    if len(poly) < 3:
        return 0.0
    a = 0.0
    for i in range(len(poly)):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % len(poly)]
        a += x1 * y2 - x2 * y1
    mean_lat = sum(p[1] for p in poly) / len(poly)
    return abs(a) / 2.0 * KM_PER_DEG * KM_PER_DEG * math.cos(math.radians(mean_lat))


def clip_to_box(poly, box):
    """Sutherland-Hodgman clip of a convex lon/lat polygon to (s, n, w, e)."""
    s, n, w, e = box

    def clip(pts, inside, intersect):
        out = []
        for i in range(len(pts)):
            cur, prev = pts[i], pts[i - 1]
            cin, pin = inside(cur), inside(prev)
            if cin:
                if not pin:
                    out.append(intersect(prev, cur))
                out.append(cur)
            elif pin:
                out.append(intersect(prev, cur))
        return out

    def x_at(val):
        def f(p, q):
            t = (val - p[0]) / (q[0] - p[0])
            return (val, p[1] + t * (q[1] - p[1]))
        return f

    def y_at(val):
        def f(p, q):
            t = (val - p[1]) / (q[1] - p[1])
            return (p[0] + t * (q[0] - p[0]), val)
        return f

    pts = list(poly)
    for inside, inter in (
            (lambda p: p[0] >= w, x_at(w)),
            (lambda p: p[0] <= e, x_at(e)),
            (lambda p: p[1] >= s, y_at(s)),
            (lambda p: p[1] <= n, y_at(n))):
        if len(pts) < 3:
            return []
        pts = clip(pts, inside, inter)
    return pts


def point_in_convex(pt, hull):
    """True if pt is inside a counter-clockwise convex polygon."""
    x, y = pt
    for i in range(len(hull)):
        x1, y1 = hull[i]
        x2, y2 = hull[(i + 1) % len(hull)]
        if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) < 0:
            return False
    return True


def box_area_km2(box):
    s, n, w, e = box
    return area_km2([(w, s), (e, s), (e, n), (w, n)])


def scale_box(box, factor, min_south=None):
    s, n, w, e = box
    clat, clon = (s + n) / 2.0, (w + e) / 2.0
    hlat, hlon = (n - s) / 2.0 * factor, (e - w) / 2.0 * factor
    s2, n2, w2, e2 = clat - hlat, clat + hlat, clon - hlon, clon + hlon
    if min_south is not None and s2 < min_south:
        s2 = min_south
    return (round(s2, 3), round(n2, 3), round(w2, 3), round(e2, 3))


# --------------------------------------------------------------------------
# Image records and selection
# --------------------------------------------------------------------------

def load_cache(cache_path):
    recs = []
    bad = 0
    with open(cache_path, newline="") as fh:
        for row in csv.DictReader(fh):
            corners = []
            for k in ("ul", "ur", "lr", "ll"):
                lon, lat = to_float(row[k + "_lon"]), to_float(row[k + "_lat"])
                if lon is None or lat is None:
                    corners = None
                    break
                corners.append((lon, lat))
            res = to_float(row["resolution_m"])
            if res is None or res <= 0:
                sw, sh = to_float(row["scale_width_m"]), to_float(row["scale_height_m"])
                cands = [v for v in (sw, sh) if v is not None and v > 0]
                res = max(cands) if cands else None
            inc, emi = to_float(row["incidence_deg"]), to_float(row["emission_deg"])
            if corners is None or res is None or inc is None or emi is None:
                bad += 1
                continue
            hull = convex_hull(corners)
            if len(hull) < 3:
                bad += 1
                continue
            lines = to_float(row["image_lines"]) or 0.0
            samples = to_float(row["line_samples"]) or 0.0
            recs.append({
                "row": row, "pid": row["product_id"], "res": res, "inc": inc,
                "emi": emi, "hull": hull,
                "bbox": (min(p[0] for p in hull), min(p[1] for p in hull),
                         max(p[0] for p in hull), max(p[1] for p in hull)),
                "area": area_km2(hull),
                "mb": edr_megabytes(lines, samples),
            })
    return recs, bad


def passes(rec, crit):
    if crit["res_inclusive"]:
        if rec["res"] > crit["res_max"]:
            return False
    elif rec["res"] >= crit["res_max"]:
        return False
    return rec["inc"] < crit["inc_max"] and rec["emi"] < crit["emi_max"]


def overlap(rec, box):
    s, n, w, e = box
    b = rec["bbox"]
    if b[0] >= e or b[2] <= w or b[1] >= n or b[3] <= s:
        return 0.0, 0.0
    a = area_km2(clip_to_box(rec["hull"], box))
    return a, (a / rec["area"] if rec["area"] > 0 else 0.0)


def select(recs, box, crit, min_frac, min_km2):
    """Images passing crit whose footprint overlaps box enough."""
    out = []
    for rec in recs:
        if not passes(rec, crit):
            continue
        a, f = overlap(rec, box)
        if a > 0 and (f >= min_frac or a >= min_km2):
            out.append((rec, a, f))
    return out


def sample_points(box, grid):
    s, n, w, e = box
    pts = []
    for j in range(grid):
        lat = s + (j + 0.5) * (n - s) / grid
        for i in range(grid):
            pts.append((w + (i + 0.5) * (e - w) / grid, lat))
    return pts


def coverage_sets(selected, box, grid):
    """For each selected image, the set of sample point indices it covers."""
    s, n, w, e = box
    dlat, dlon = (n - s) / grid, (e - w) / grid
    sets = []
    for rec, _a, _f in selected:
        b = rec["bbox"]
        i0 = max(0, int(math.floor((b[0] - w) / dlon - 0.5)))
        i1 = min(grid - 1, int(math.ceil((b[2] - w) / dlon - 0.5)))
        j0 = max(0, int(math.floor((b[1] - s) / dlat - 0.5)))
        j1 = min(grid - 1, int(math.ceil((b[3] - s) / dlat - 0.5)))
        covered = set()
        for j in range(j0, j1 + 1):
            lat = s + (j + 0.5) * dlat
            for i in range(i0, i1 + 1):
                if point_in_convex((w + (i + 0.5) * dlon, lat), rec["hull"]):
                    covered.add(j * grid + i)
        sets.append(covered)
    return sets


def greedy_order(selected, sets, n_points):
    """Lazy greedy set cover. Returns (order, gains) as lists of indices/fractions.

    Images that add no new area keep rank 0 and gain 0.
    """
    covered = set()
    heap = [(-len(s), selected[i][0]["res"], selected[i][0]["inc"], i)
            for i, s in enumerate(sets) if s]
    heapq.heapify(heap)
    order, gains = [], {}
    while heap:
        neg, res, inc, i = heapq.heappop(heap)
        gain = len(sets[i] - covered)
        if gain == 0:
            continue
        if heap and gain < -heap[0][0]:
            heapq.heappush(heap, (-gain, res, inc, i))
            continue
        covered |= sets[i]
        order.append(i)
        gains[i] = gain / float(n_points)
    return order, gains, len(covered) / float(n_points) if n_points else 0.0


def describe(recs, box, crit, min_frac, min_km2, grid):
    sel = select(recs, box, crit, min_frac, min_km2)
    sets = coverage_sets(sel, box, grid)
    order, gains, cov = greedy_order(sel, sets, grid * grid)
    cum, n95 = 0.0, 0
    for k, i in enumerate(order, 1):
        cum += gains[i]
        if cov > 0 and cum >= 0.95 * cov:
            n95 = k
            break
    pairs = set(r["pid"][:-2] for r, _a, _f in sel)
    res_sorted = sorted(r["res"] for r, _a, _f in sel)
    return {
        "selected": sel, "order": order, "gains": gains,
        "n_images": len(sel), "n_pairs": len(pairs),
        "coverage_frac": round(cov, 4),
        "n_images_adding_coverage": len(order),
        "n_images_for_95pct_of_coverage": n95,
        "download_gb": round(sum(r["mb"] for r, _a, _f in sel) / 1000.0, 2),
        "download_gb_adding_coverage": round(sum(sel[i][0]["mb"] for i in order) / 1000.0, 2),
        "median_resolution_m": (res_sorted[len(res_sorted) // 2] if res_sorted else None),
    }


def count_only(recs, box, crit, min_frac, min_km2):
    return len(select(recs, box, crit, min_frac, min_km2))


def size_box(recs, box, crit, target, min_frac, min_km2, min_south,
             lo=0.2, hi=3.0):
    """Scale box about its centre so that about `target` images pass."""
    best = None

    def probe(f):
        nonlocal best
        b = scale_box(box, f, min_south)
        c = count_only(recs, b, crit, min_frac, min_km2)
        if best is None or abs(c - target) < abs(best[2] - target):
            best = (f, b, c)
        return c

    c_hi = probe(hi)
    c_lo = probe(lo)
    probe(1.0)
    if c_hi <= target:
        return scale_box(box, hi, min_south), c_hi, hi
    if c_lo >= target:
        return scale_box(box, lo, min_south), c_lo, lo
    a, b = lo, hi
    for _ in range(24):
        mid = (a + b) / 2.0
        c = probe(mid)
        if c < target:
            a = mid
        else:
            b = mid
    return best[1], best[2], best[0]


# --------------------------------------------------------------------------
# Mare boundary (.shp polygons) and pit atlas, both optional
# --------------------------------------------------------------------------

def read_shp_polygons(data):
    """Rings of every polygon record in a .shp file: list of [(lon, lat), ...]."""
    rings = []
    pos = 100
    while pos + 8 <= len(data):
        _num, length_words = struct.unpack(">ii", data[pos:pos + 8])
        start = pos + 8
        pos = start + 2 * length_words
        if length_words < 2:
            continue
        shape_type = struct.unpack("<i", data[start:start + 4])[0]
        if shape_type not in (5, 15, 25):
            continue
        n_parts, n_points = struct.unpack("<ii", data[start + 36:start + 44])
        parts = list(struct.unpack("<%di" % n_parts, data[start + 44:start + 44 + 4 * n_parts]))
        p0 = start + 44 + 4 * n_parts
        coords = struct.unpack("<%dd" % (2 * n_points), data[p0:p0 + 16 * n_points])
        parts.append(n_points)
        for k in range(n_parts):
            a, b = parts[k], parts[k + 1]
            rings.append([(norm_lon(coords[2 * i]), coords[2 * i + 1]) for i in range(a, b)])
    return rings


def load_mare_edges(zip_path, lat_range):
    """Edges of all mare rings that can cross a horizontal ray inside lat_range."""
    lo, hi = lat_range
    edges = []
    with zipfile.ZipFile(zip_path) as zf:
        for member in zf.namelist():
            if member.lower().endswith(".shp"):
                for ring in read_shp_polygons(zf.read(member)):
                    for i in range(len(ring) - 1):
                        (x1, y1), (x2, y2) = ring[i], ring[i + 1]
                        if abs(x2 - x1) > 180.0:
                            continue
                        if max(y1, y2) < lo or min(y1, y2) > hi:
                            continue
                        edges.append((x1, y1, x2, y2))
    return edges


def mare_fraction(edges, box, grid=24):
    """Share of the box's sample points that fall inside any mare polygon."""
    s, n, w, e = box
    near = [ed for ed in edges if max(ed[1], ed[3]) >= s and min(ed[1], ed[3]) <= n]
    inside = 0
    for j in range(grid):
        y = s + (j + 0.5) * (n - s) / grid
        xs = sorted(x1 + (y - y1) * (x2 - x1) / (y2 - y1)
                    for x1, y1, x2, y2 in near if (y1 > y) != (y2 > y))
        for i in range(grid):
            x = w + (i + 0.5) * (e - w) / grid
            # even-odd rule: crossings of the ray going east from the point
            inside += (len(xs) - bisect.bisect_right(xs, x)) % 2
    return inside / float(grid * grid)


def load_pits(csv_path):
    pits = []
    with open(csv_path, newline="", encoding="latin-1") as fh:
        rd = csv.reader(fh)
        header = [h.strip().lower() for h in next(rd)]

        def col(word):
            for i, h in enumerate(header):
                if h.startswith(word):
                    return i
            return None

        ci_lat, ci_lon = col("lat"), col("lon")
        ci_name, ci_ter = col("name"), col("terrain")
        if ci_lat is None or ci_lon is None:
            raise ValueError("no latitude/longitude columns in pit CSV: %s" % header)
        for row in rd:
            if len(row) <= max(ci_lat, ci_lon):
                continue
            lat, lon = to_float(row[ci_lat]), to_float(row[ci_lon])
            if lat is None or lon is None:
                continue
            pits.append({
                "name": row[ci_name].strip() if ci_name is not None else "",
                "terrain": row[ci_ter].strip() if ci_ter is not None else "",
                "lat": lat, "lon": norm_lon(lon)})
    return pits


def pits_in(pits, box):
    s, n, w, e = box
    return [p for p in pits if s <= p["lat"] <= n and w <= p["lon"] <= e]


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------

def write_list(path, desc, n_points):
    rank = {i: k for k, i in enumerate(desc["order"], 1)}
    rows = []
    for i, (rec, a, f) in enumerate(desc["selected"]):
        row = rec["row"]
        pid = rec["pid"]
        edr_id, edr_url = edr_from_cdr(pid, row.get("file_spec", ""))
        rows.append({
            "product_id": pid,
            "pair_id": pid[:-2] if len(pid) > 2 else pid,
            "nac_side": pid[-2:-1] if len(pid) > 2 else "",
            "mission_phase": row["mission_phase"],
            "start_time": row["start_time"],
            "resolution_m": "%.3f" % rec["res"],
            "incidence_deg": "%.2f" % rec["inc"],
            "emission_deg": "%.2f" % rec["emi"],
            "phase_deg": row["phase_deg"],
            "slew_deg": row["slew_deg"],
            "center_lat": row["center_lat"],
            "center_lon": row["center_lon"],
            "image_lines": row["image_lines"],
            "line_samples": row["line_samples"],
            "est_edr_mb": "%.0f" % rec["mb"],
            "footprint_km2": "%.1f" % rec["area"],
            "overlap_km2": "%.1f" % a,
            "overlap_frac": "%.3f" % f,
            "coverage_rank": rank.get(i, 0),
            "coverage_gain_pct": "%.2f" % (100.0 * desc["gains"].get(i, 0.0)),
            "passes_essa": "1" if passes(rec, ESSA) else "0",
            "edr_product_id": edr_id,
            "edr_url": edr_url,
            "url": row["url"],
            "source": row["source"],
        })
    # images that add coverage first (in greedy order), the rest by resolution
    rows.sort(key=lambda r: (r["coverage_rank"] == 0, r["coverage_rank"],
                             float(r["resolution_m"]), r["product_id"]))
    with open(path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=LIST_FIELDS)
        wr.writeheader()
        wr.writerows(rows)
    with open(os.path.splitext(path)[0] + "_urls.txt", "w") as fh:
        for r in rows:
            if r["edr_url"] or r["url"]:
                fh.write((r["edr_url"] or r["url"]) + "\n")
    # the same list cut down to the images that add coverage: one pass over the box
    cover = [r for r in rows if r["coverage_rank"] > 0]
    with open(os.path.splitext(path)[0] + "_coverage.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=LIST_FIELDS)
        wr.writeheader()
        wr.writerows(cover)
    with open(os.path.splitext(path)[0] + "_coverage_urls.txt", "w") as fh:
        for r in cover:
            if r["edr_url"] or r["url"]:
                fh.write((r["edr_url"] or r["url"]) + "\n")
    return len([r for r in rows if not r["edr_url"]])


def fmt_box(box):
    s, n, w, e = box

    def lon(x):
        return "%.2f%s" % (abs(x), "E" if x >= 0 else "W")
    return "%.2fN to %.2fN, %s to %s" % (s, n, lon(w), lon(e))


def public(desc):
    return {k: v for k, v in desc.items() if k not in ("selected", "order", "gains")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", default=os.path.expanduser("~/lroc_footprints"),
                    help="where the footprint zips and the cache CSV live (about 0.6 GB)")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                     "frigoris_list"),
                    help="where the lists and the summary are written")
    ap.add_argument("--download", action="store_true",
                    help="fetch missing footprint zips, mare boundary and pit CSV from LROC")
    ap.add_argument("--print-urls", action="store_true",
                    help="print the addresses of all input files and stop (for curl)")
    ap.add_argument("--rebuild-cache", action="store_true",
                    help="re-read the zips even if the cache CSV exists")
    ap.add_argument("--no-np", action="store_true", help="skip the 60N-90N footprint files")
    ap.add_argument("--box", nargs=4, type=float, metavar=("SOUTH", "NORTH", "WEST", "EAST"),
                    help="use this box (degrees, east-positive, west negative) instead of a candidate")
    ap.add_argument("--candidate", help="force one candidate by name")
    ap.add_argument("--target", type=int, default=300, help="images wanted in the pilot box")
    ap.add_argument("--no-resize", action="store_true", help="keep the box size as given")
    ap.add_argument("--min-south", type=float, default=50.0,
                    help="never let the box go south of this latitude (PitScan band edge)")
    ap.add_argument("--min-overlap-frac", type=float, default=0.2,
                    help="keep an image if this share of its footprint is in the box ...")
    ap.add_argument("--min-overlap-km2", type=float, default=40.0,
                    help="... or if at least this many km2 of it are in the box")
    ap.add_argument("--grid", type=int, default=60, help="sample points per side for coverage")
    ap.add_argument("--res", type=float, default=ESSA["res_max"])
    ap.add_argument("--inc", type=float, default=ESSA["inc_max"])
    ap.add_argument("--emi", type=float, default=ESSA["emi_max"])
    ap.add_argument("--relaxed-res", type=float, default=RELAXED["res_max"])
    ap.add_argument("--relaxed-inc", type=float, default=RELAXED["inc_max"])
    ap.add_argument("--relaxed-emi", type=float, default=RELAXED["emi_max"])
    args = ap.parse_args(argv)

    if args.print_urls:
        for _f, url in footprint_sources(PHASES, use_np=not args.no_np):
            print(url)
        print(MARE_URL)
        print(PITS_URL)
        return 0
    essa = dict(ESSA, res_max=args.res, inc_max=args.inc, emi_max=args.emi)
    relaxed = dict(RELAXED, res_max=args.relaxed_res, inc_max=args.relaxed_inc,
                   emi_max=args.relaxed_emi)
    os.makedirs(args.workdir, exist_ok=True)
    os.makedirs(args.outdir, exist_ok=True)
    cache_path = os.path.join(args.workdir, "nac_frigoris_window.csv")
    notes = []

    # ---- 1. footprint files -------------------------------------------------
    sources = footprint_sources(PHASES, use_np=not args.no_np)
    missing_sources = []
    if args.download:
        log("downloading footprint shapefiles to " + args.workdir)
        for fname, url in sources:
            if not download(url, os.path.join(args.workdir, fname)):
                missing_sources.append(fname)
        download(MARE_URL, os.path.join(args.workdir, MARE_ZIP))
        download(PITS_URL, os.path.join(args.workdir, PITS_CSV), is_zip=False)
    zip_paths = [os.path.join(args.workdir, f) for f, _u in sources
                 if os.path.exists(os.path.join(args.workdir, f))
                 and zipfile.is_zipfile(os.path.join(args.workdir, f))]
    have = set(os.path.basename(p) for p in zip_paths)
    missing_sources = [f for f, _u in sources if f not in have]

    cache_stats = None
    if args.rebuild_cache or not os.path.exists(cache_path):
        if not zip_paths:
            log("\nNo footprint zips in %s. Run again with --download, or put the "
                "zips there by hand. Expected files:" % args.workdir)
            for fname, url in sources:
                log("  %s\n      %s" % (fname, url))
            return 2
        cache_stats = build_cache(zip_paths, WINDOW, cache_path)
        cache_stats["zips_read"] = sorted(have)
        with open(os.path.join(args.workdir, "nac_frigoris_window.stats.json"), "w") as fh:
            json.dump(cache_stats, fh, indent=1)
    else:
        log("using cache " + cache_path + " (use --rebuild-cache to re-read the zips)")
        sp = os.path.join(args.workdir, "nac_frigoris_window.stats.json")
        if os.path.exists(sp):
            with open(sp) as fh:
                cache_stats = json.load(fh)
    if missing_sources:
        notes.append("Footprint files not available (their images are NOT in the counts): "
                     + ", ".join(missing_sources))

    with open(cache_path, newline="") as fh:
        cache_cols = next(csv.reader(fh), [])
    if "file_spec" not in cache_cols:
        log("The cache CSV was written by an older version (no file_spec column). "
            "Run again with --rebuild-cache.")
        return 2
    recs, bad = load_cache(cache_path)
    log("%d images in the Frigoris window (%d rows unusable)" % (len(recs), bad))
    if not recs:
        log("No usable images. Check the attribute names printed above.")
        return 2

    # ---- 2. optional layers --------------------------------------------------
    mare_edges = None
    mare_path = os.path.join(args.workdir, MARE_ZIP)
    if os.path.exists(mare_path) and zipfile.is_zipfile(mare_path):
        try:
            mare_edges = load_mare_edges(mare_path, (WINDOW[0], WINDOW[1]))
        except Exception as exc:  # optional layer, never fatal
            notes.append("Mare boundary file could not be read (%s); mare share not checked." % exc)
    else:
        notes.append("Mare boundary file missing; mare share of the boxes not checked.")
    pits = None
    pits_path = os.path.join(args.workdir, PITS_CSV)
    if os.path.exists(pits_path):
        try:
            pits = load_pits(pits_path)
        except Exception as exc:
            notes.append("Pit atlas CSV could not be read (%s); known pits not checked." % exc)
    else:
        notes.append("Pit atlas CSV missing; known pits in the boxes not checked.")

    # ---- 3. overview grid (2 x 4 deg cells, by image centre) -----------------
    bins = {}
    for r in recs:
        clat, clon = to_float(r["row"]["center_lat"]), to_float(r["row"]["center_lon"])
        if clat is None or clon is None:
            continue
        key = (int(math.floor((clat - 50.0) / 2.0)), int(math.floor((clon + 46.0) / 4.0)))
        b = bins.setdefault(key, [0, 0, 0])
        b[0] += 1
        b[1] += passes(r, essa)
        b[2] += passes(r, relaxed)
    grid_rows = []
    for jj in range(7):          # 50N .. 64N
        for ii in range(22):     # 46W .. 42E
            cell = (50.0 + 2 * jj, 52.0 + 2 * jj, -46.0 + 4 * ii, -42.0 + 4 * ii)
            n_all, n_e, n_r = bins.get((jj, ii), (0, 0, 0))
            grid_rows.append({
                "south": cell[0], "north": cell[1], "west": cell[2], "east": cell[3],
                "images_all": n_all, "images_essa": n_e, "images_relaxed": n_r,
                "mare_frac": ("%.2f" % mare_fraction(mare_edges, cell, 8)) if mare_edges else ""})
    with open(os.path.join(args.outdir, "frigoris_grid_counts.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(grid_rows[0].keys()))
        wr.writeheader()
        wr.writerows(grid_rows)

    # ---- 4. candidates -------------------------------------------------------
    cands = CANDIDATES
    if args.box:
        s, n, w, e = args.box
        if not (s < n and w < e):
            log("--box needs SOUTH < NORTH and WEST < EAST (west longitudes negative)")
            return 2
        cands = [("custom", (s, n, w, e), "Box given on the command line.")]
    elif args.candidate:
        cands = [c for c in CANDIDATES if c[0] == args.candidate]
        if not cands:
            log("unknown candidate; choose from: " + ", ".join(c[0] for c in CANDIDATES))
            return 2
    cand_rows = []
    for name, box, why in cands:
        de = describe(recs, box, essa, args.min_overlap_frac, args.min_overlap_km2, args.grid)
        dr = describe(recs, box, relaxed, args.min_overlap_frac, args.min_overlap_km2, args.grid)
        row = {
            "name": name, "box": box, "why": why,
            "area_km2": round(box_area_km2(box)),
            "mare_frac": round(mare_fraction(mare_edges, box), 3) if mare_edges else None,
            "known_pits": [p["name"] for p in pits_in(pits, box)] if pits is not None else None,
            "essa": public(de), "relaxed": public(dr),
        }
        cand_rows.append(row)
        log("%-20s %s | ESSA %d images, %.0f%% covered | relaxed %d, %.0f%% | mare %s"
            % (name, fmt_box(box), de["n_images"], 100 * de["coverage_frac"],
               dr["n_images"], 100 * dr["coverage_frac"],
               "n/a" if row["mare_frac"] is None else "%.0f%%" % (100 * row["mare_frac"])))

    # choice: first candidate (in order of preference) that is mostly mare and
    # at least half covered at the ESSA criteria; otherwise the best covered.
    ok = [c for c in cand_rows if c["mare_frac"] is None or c["mare_frac"] >= 0.8] or cand_rows
    good = [c for c in ok if c["essa"]["coverage_frac"] >= 0.5]
    chosen = good[0] if good else max(ok, key=lambda c: (c["essa"]["coverage_frac"],
                                                          c["relaxed"]["coverage_frac"]))

    # ---- 5. size the box and write the lists ---------------------------------
    crit_for_size, used = essa, "essa"
    final_box = chosen["box"]
    if not args.no_resize:
        b, c, f = size_box(recs, chosen["box"], essa, args.target, args.min_overlap_frac,
                           args.min_overlap_km2, args.min_south)
        if c < 0.5 * args.target:
            notes.append("Too few images pass the ESSA criteria even at the largest box "
                         "(%d at %.1fx): the box was sized with the relaxed setting." % (c, f))
            crit_for_size, used = relaxed, "relaxed"
            b, c, f = size_box(recs, chosen["box"], relaxed, args.target,
                               args.min_overlap_frac, args.min_overlap_km2, args.min_south)
        final_box = b
    de = describe(recs, final_box, essa, args.min_overlap_frac, args.min_overlap_km2, args.grid)
    dr = describe(recs, final_box, relaxed, args.min_overlap_frac, args.min_overlap_km2, args.grid)
    no_url = write_list(os.path.join(args.outdir, "frigoris_images_essa.csv"), de, args.grid ** 2)
    no_url += write_list(os.path.join(args.outdir, "frigoris_images_relaxed.csv"), dr, args.grid ** 2)
    if no_url:
        notes.append("%d list rows have no EDR download address (their footprint record "
                     "does not fit the CDR-to-EDR path rule)." % no_url)

    # counts at other thresholds for the final box (emission as in the ESSA setting)
    matrix = []
    for res in (1.0, 1.5, 2.0, 99.0):
        for inc in (60.0, 70.0, 80.0):
            crit = {"res_max": res, "res_inclusive": res >= 2.0, "inc_max": inc,
                    "emi_max": essa["emi_max"]}
            matrix.append({"res_max": res, "inc_max": inc,
                           "images": count_only(recs, final_box, crit,
                                                args.min_overlap_frac, args.min_overlap_km2)})

    summary = {
        "made_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M"),
        "chosen_candidate": chosen["name"],
        "why": chosen["why"],
        "box_before_resize": chosen["box"],
        "final_box_south_north_west_east": final_box,
        "final_box_text": fmt_box(final_box),
        "final_box_area_km2": round(box_area_km2(final_box)),
        "north_of_50N": final_box[0] >= 50.0,
        "sized_with": used,
        "target_images": args.target,
        "criteria": {"essa": essa, "relaxed": relaxed},
        "overlap_rule": {"min_frac": args.min_overlap_frac, "min_km2": args.min_overlap_km2},
        "final_box_mare_frac": round(mare_fraction(mare_edges, final_box), 3) if mare_edges else None,
        "final_box_known_pits": ([dict(p) for p in pits_in(pits, final_box)]
                                 if pits is not None else None),
        "known_pits_in_frigoris_window": (len(pits_in(pits, WINDOW)) if pits is not None else None),
        "essa": public(de), "relaxed": public(dr),
        "counts_by_threshold": matrix,
        "candidates": cand_rows,
        "images_in_window": len(recs),
        "cache_stats": cache_stats,
        "missing_footprint_files": missing_sources,
        "notes": notes,
    }
    with open(os.path.join(args.outdir, "frigoris_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    lines = [
        "# Mare Frigoris pilot box: NAC image list",
        "",
        "Made %s UTC by make_frigoris_image_list.py." % summary["made_utc"],
        "",
        "- Box: %s (%s, %d km2)" % (summary["final_box_text"], chosen["name"],
                                    summary["final_box_area_km2"]),
        "- North of 50N: %s" % ("yes" if summary["north_of_50N"] else "NO"),
        "- Mare share of the box: %s" % ("not checked" if summary["final_box_mare_frac"] is None
                                         else "%.0f%%" % (100 * summary["final_box_mare_frac"])),
        "- Known pits (Lunar Pit Atlas) in the box: %s"
        % ("not checked" if pits is None else (", ".join(p["name"] for p in pits_in(pits, final_box)) or "none")),
        ("- Box size kept as given (--no-resize)" if args.no_resize else
         "- Box sized with the %s setting to about %d images" % (used, args.target)),
        "",
        "| setting | resolution | incidence | emission | images | L/R pairs | box covered | "
        "images that add coverage | EDR download, all images |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for label, crit, d in (("ESSA", essa, de), ("relaxed", relaxed, dr)):
        lines.append("| %s | %s %.1f m/px | < %.0f | < %.0f | %d | %d | %.0f%% | %d | %.1f GB |"
                     % (label, "<=" if crit["res_inclusive"] else "<", crit["res_max"],
                        crit["inc_max"], crit["emi_max"], d["n_images"], d["n_pairs"],
                        100 * d["coverage_frac"], d["n_images_adding_coverage"], d["download_gb"]))
    lines += ["", "Images in the final box by threshold (emission < %.0f):" % essa["emi_max"], "",
              "| resolution | incidence < 60 | < 70 | < 80 |", "|---|---|---|---|"]
    for res in (1.0, 1.5, 2.0, 99.0):
        vals = [m["images"] for m in matrix if m["res_max"] == res]
        label = "any" if res > 50 else ("%s %.1f m/px" % ("<=" if res >= 2.0 else "<", res))
        lines.append("| %s | %d | %d | %d |" % (label, *vals))
    lines += ["", "Candidates:", "",
              "| name | box | mare | ESSA images | ESSA covered | relaxed images | relaxed covered |",
              "|---|---|---|---|---|---|---|"]
    for c in cand_rows:
        lines.append("| %s | %s | %s | %d | %.0f%% | %d | %.0f%% |" % (
            c["name"], fmt_box(c["box"]),
            "n/a" if c["mare_frac"] is None else "%.0f%%" % (100 * c["mare_frac"]),
            c["essa"]["n_images"], 100 * c["essa"]["coverage_frac"],
            c["relaxed"]["n_images"], 100 * c["relaxed"]["coverage_frac"]))
    lines += ["", "EDR download if only the images that add coverage are fetched: "
              "ESSA %.1f GB, relaxed %.1f GB." % (de["download_gb_adding_coverage"],
                                                 dr["download_gb_adding_coverage"]),
              "", "The footprint files list CDR products. edr_product_id and edr_url are derived "
              "from the CDR path (data set 3-CDR -> 2-EDR, volume 1nnn[x] -> 0nnn[x], suffix C -> E)."]
    if notes:
        lines += ["", "Notes:"] + ["- " + n for n in notes]
    lines += ["", "Files: frigoris_images_essa.csv, frigoris_images_relaxed.csv (plus *_urls.txt), "
              "the same two cut down to the images that add coverage (*_coverage.csv, "
              "*_coverage_urls.txt), frigoris_grid_counts.csv, frigoris_summary.json.", ""]
    with open(os.path.join(args.outdir, "frigoris_summary.md"), "w") as fh:
        fh.write("\n".join(lines))

    log("")
    log("\n".join(lines[4:14]))
    log("\nwrote lists and summary to " + args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
