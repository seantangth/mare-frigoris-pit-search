#!/usr/bin/env python3
"""Is there a detection near a known point? Used as the pass check of the first real run:
tiles of NAC image M181545193RE over the South Marius Hills Pit.

    python check_near.py --detections out/marius/detections.csv --lon -56.9323 --lat 13.0184

Exit code 0 = PASS (a detection with confidence >= --min-confidence within --radius-m),
1 = FAIL. Only the standard library is needed. Part of skylight/infer (RimSight).
"""
from __future__ import annotations

import argparse
import csv
import math
import sys

R = 1737400.0


def dist_m(lon1, lat1, lon2, lat2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dl = math.radians(lon2 - lon1)
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * R * math.asin(min(1.0, math.sqrt(a)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detections", required=True)
    ap.add_argument("--lon", type=float, required=True, help="east positive; 303.0677 and -56.9323 are the same")
    ap.add_argument("--lat", type=float, required=True)
    ap.add_argument("--radius-m", type=float, default=200.0, help="[200]")
    ap.add_argument("--min-confidence", type=float, default=0.8, help="[0.8, the ESSA survey threshold]")
    ap.add_argument("--show", type=int, default=5, help="list this many nearest detections [5]")
    a = ap.parse_args(argv)
    with open(a.detections, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    near = sorted(((dist_m(a.lon, a.lat, float(r["lon"]), float(r["lat"])), r) for r in rows), key=lambda t: t[0])
    print("%d detections in %s" % (len(rows), a.detections))
    for d, r in near[:a.show]:
        print("  %8.1f m  conf %.3f  %-8s size %6s m  %s" % (
            d, float(r["confidence"]), r.get("class_name", ""), r.get("size_m", "?"), r.get("det_id", "")))
    hits = [(d, r) for d, r in near if d <= a.radius_m and float(r["confidence"]) >= a.min_confidence]
    if hits:
        d, r = hits[0]
        print("PASS: %s is %.1f m from the point, confidence %.3f" % (r.get("det_id", "a detection"), d,
                                                                    float(r["confidence"])))
        return 0
    low = [(d, r) for d, r in near if d <= a.radius_m]
    if low:
        print("FAIL: nearest detection inside %.0f m has confidence %.3f, below %.2f" % (
            a.radius_m, float(low[0][1]["confidence"]), a.min_confidence))
    elif near:
        print("FAIL: nearest detection is %.1f m away (limit %.0f m)" % (near[0][0], a.radius_m))
    else:
        print("FAIL: the table has no detections")
    return 1


if __name__ == "__main__":
    sys.exit(main())
