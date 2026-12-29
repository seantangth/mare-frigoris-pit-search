#!/usr/bin/env python3
"""Merge the raw detections and reproduce the counts reported in the abstract.

    python3 skylight/count_detections.py            # print the counts and check them
    python3 skylight/count_detections.py --write    # also rewrite data/detections_merged.csv

Merging: single linkage on the detection positions. Two detections belong to the same feature if
they are closer than max(100 m, 0.5 x the smaller of the two sizes); a chain of such pairs is one
group. "Size" is the longer side of the bounding box (size_m). The detection with the highest
confidence stands for the group.

Only the Python standard library is needed. Exit code 1 if a count differs from the stated one.
"""
import argparse
import csv
import math
import os
import statistics
import sys

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
MOON_RADIUS_M = 1737400.0
BOX = (52.0, 55.0, 25.0, 31.0)          # eastern study box: south, north, west, east
WEST_RANGE = (50.0, 60.0, 11.0, 25.0)   # western area: only the mare inside this range counts
WEST_MARE_KM2 = 34142                   # its area, from the LROC mare boundary file (not recomputed here)
PRIMARY = 0.8                           # confidence cut of the ESSA survey
PIT_LIMIT_M = 500.0                     # pit-class detections smaller than this were inspected


def read(name):
    with open(os.path.join(DATA, name), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_detections(name="detections_raw.csv"):
    rows = read(name)
    for r in rows:
        for k in ("lon", "lat", "confidence", "size_m", "bbox_w_m", "bbox_h_m"):
            r[k] = float(r[k])
    return rows


def distance_m(a, b):
    p1, p2 = math.radians(a["lat"]), math.radians(b["lat"])
    dl = math.radians(a["lon"] - b["lon"])
    h = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * MOON_RADIUS_M * math.asin(min(1.0, math.sqrt(h)))


def merge(rows, frac=0.5, floor_m=100.0):
    """Groups of detections, strongest first; the first of each group stands for it."""
    rows = sorted(rows, key=lambda r: (-r["confidence"], r["det_id"]))
    label = list(range(len(rows)))

    def root(i):
        while label[i] != i:
            i = label[i]
        return i

    for i, a in enumerate(rows):
        for j in range(i):
            b = rows[j]
            if distance_m(a, b) < max(floor_m, frac * min(a["size_m"], b["size_m"])):
                ri, rj = root(i), root(j)
                label[max(ri, rj)] = min(ri, rj)
    groups = {}
    for i, r in enumerate(rows):
        groups.setdefault(root(i), []).append(r)
    return [groups[k] for k in sorted(groups)]


def inside(r, area):
    return area[0] <= r["lat"] <= area[1] and area[2] <= r["lon"] <= area[3]


def in_box(r):
    return inside(r, BOX)


def in_searched_mare(r):
    """In the box (all mare), or in the mare of the western area."""
    return in_box(r) or (inside(r, WEST_RANGE) and r["in_mare"] == "1")


def box_area_km2():
    r = MOON_RADIUS_M / 1000
    s, n, w, e = BOX
    return r * r * math.radians(e - w) * (math.sin(math.radians(n)) - math.sin(math.radians(s)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="rewrite data/detections_merged.csv")
    a = ap.parse_args(argv)

    raw = read_detections()
    selected, tiles = read("images.csv"), read("tiles_scanned.csv")
    images = [r for r in selected if r["status"] == "ok"]
    groups = merge(raw)
    kept = [g[0] for g in groups]
    prim = [r for r in kept if r["confidence"] >= PRIMARY]
    bprim = [r for r in prim if in_box(r)]
    mprim = [r for r in prim if in_searched_mare(r)]
    mare = [r for r in kept if in_searched_mare(r)]
    n = lambda rows, key, value: sum(r[key] == value for r in rows)
    sky = [r for r in kept if r["class_name"] == "skylight"]
    pits = [r["size_m"] for r in kept if r["class_name"] == "pit"]
    inc = [float(r["incidence_deg"]) for r in images]
    seen = {r["image_id"] for r in raw}
    pair = {}
    for r in sky:
        pair[r["image_id"][:-2]] = pair.get(r["image_id"][:-2], 0) + 1
    area = box_area_km2() + WEST_MARE_KM2

    to_inspect = {r["det_id"] for r in kept
                  if r["class_name"] == "skylight" or r["size_m"] < PIT_LIMIT_M}
    insp = read("inspection.csv")
    west = [r for r in insp if r["run"] == "west"]
    mare_ids = {r["det_id"] for r in mare}
    insp_mare = [r for r in insp if r["det_id"] in mare_ids]

    results = [   # what, value, value in the abstract or README.md
        ("images processed", len(images), 253),
        ("  eastern box", n(images, "run", "east"), 54),
        ("  western area", n(images, "run", "west"), 199),
        ("images that failed in processing", len(selected) - len(images), 1),
        ("tiles scanned", len(tiles), 15579),
        ("  eastern box", n(tiles, "run", "east"), 3426),
        ("  western area", n(tiles, "run", "west"), 12153),
        ("images without any detection", len(images) - len(seen), 114),
        ("merged detections, confidence >= 0.5", len(kept), 226),
        ("  eastern box images", n(kept, "run", "east"), 72),
        ("  western area images", n(kept, "run", "west"), 154),
        ("  skylight class", len(sky), 65),
        ("  pit class", len(pits), 161),
        ("primary detections, confidence >= 0.8", len(prim), 164),
        ("  skylight class", n(prim, "class_name", "skylight"), 46),
        ("  pit class", n(prim, "class_name", "pit"), 118),
        ("primary detections per image", round(len(prim) / len(images), 2), 0.65),
        ("searched mare, 1000 km2", round(area / 1000), 44),
        ("  merged detections in it", len(mare), 166),
        ("    of these in the eastern box", sum(in_box(r) for r in mare), 53),
        ("  primary detections in it", len(mprim), 124),
        ("    of these in the eastern box", len(bprim), 42),
        ("  primary per 1000 km2", round(1000 * len(mprim) / area, 1), 2.8),
        ("smallest pit-class size, km", round(min(pits) / 1000, 2), 0.23),
        ("largest pit-class size, km", round(max(pits) / 1000, 1), 3.1),
        ("median pit-class size, km", round(statistics.median(pits) / 1000, 1), 1.0),
        ("smallest skylight-class size, m", round(min(r["size_m"] for r in sky)), 24),
        ("largest skylight-class size, m", round(max(r["size_m"] for r in sky)), 114),
        ("skylight class, most in one image pair", max(pair.values()), 17),
        ("lowest incidence, deg", round(min(inc)), 53),
        ("highest incidence, deg", round(max(inc)), 70),
        ("median incidence, deg", round(statistics.median(inc)), 59),
        ("inspected detections", len(insp), 78),
        ("  per image", round(len(insp) / len(images), 2), 0.31),
        ("  skylight class", n(insp, "class_name", "skylight"), 65),
        ("  pit class smaller than 500 m", n(insp, "class_name", "pit"), 13),
        ("pit class of 500 m or more, not inspected", len(kept) - len(to_inspect), 148),
        ("final verdict: impact crater", n(insp, "final_verdict", "impact crater"), 60),
        ("final verdict: boulder", n(insp, "final_verdict", "boulder"), 18),
        ("final verdict: skylight", n(insp, "final_verdict", "skylight"), 0),
        ("inspected, inside the searched mare", len(insp_mare), 49),
        ("  final verdict: impact crater", n(insp_mare, "final_verdict", "impact crater"), 38),
        ("  final verdict: boulder", n(insp_mare, "final_verdict", "boulder"), 11),
        ("western area, first inspected blind", n(west, "first_verdict_blind", "yes"), 60),
        ("  first verdict skylight", n(west, "first_verdict", "skylight"), 6),
        ("  first verdict unclear", n(west, "first_verdict", "unclear"), 8),
        ("  seen again under other light", n(west, "evidence", "other light"), 15),
    ]
    bad = 0
    print("%-42s %10s %10s" % ("", "computed", "stated"))
    for what, got, want in results:
        bad += got != want
        print("%-42s %10s %10s%s" % (what, got, want, "" if got == want else "   DIFFERS"))

    same = to_inspect == {r["det_id"] for r in insp}
    bad += not same
    print("\ndetections the inspection rule selects: %d%s"
          % (len(to_inspect), "" if same else "   DIFFERS from data/inspection.csv"))

    by_candidate = {}
    for r in raw:
        if r["candidate_id"]:
            by_candidate.setdefault(r["candidate_id"], set()).add(r["det_id"])
    ours = {frozenset(r["det_id"] for r in g) for g in groups if g[0]["run"] == "west"}
    same = ours == {frozenset(v) for v in by_candidate.values()}
    bad += not same
    print("groups in the western area agree with candidate_id: %s" % ("yes" if same else "NO"))
    print("primary detections if the size factor is 0.25, 0.5, 1: "
          + ", ".join(str(sum(g[0]["confidence"] >= PRIMARY for g in merge(raw, f))) for f in (0.25, 0.5, 1.0)))

    if a.write:
        cols = ["run", "candidate_id", "det_id", "image_id", "lon", "lat", "confidence", "class_name", "size_m",
                "in_study_box", "in_searched_mare", "n_merged", "merged_det_ids"]
        with open(os.path.join(DATA, "detections_merged.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(cols)
            for g in groups:
                r = g[0]
                w.writerow([r["run"], r["candidate_id"], r["det_id"], r["image_id"], "%.7f" % r["lon"],
                            "%.7f" % r["lat"], "%.4f" % r["confidence"], r["class_name"], "%.1f" % r["size_m"],
                            int(in_box(r)), int(in_searched_mare(r)), len(g),
                            " ".join(x["det_id"] for x in g[1:])])
        print("wrote data/detections_merged.csv")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
