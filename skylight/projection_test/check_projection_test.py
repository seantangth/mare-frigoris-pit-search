#!/usr/bin/env python3
"""Count and compare the detections of the projection test again from the released tables.

    python3 skylight/projection_test/check_projection_test.py

Uses the functions of analyse.py on data/projection_test/ and on the tables of the survey, and compares the
outcome with result.json there and with the numbers in the README. The areas and the checks of the tiles in
result.json are not worked out again, because the tables of all tiles are not part of the release. Only the
Python standard library is needed. Takes a few seconds. Exit code 1 if anything differs.
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "data")
sys.path[:0] = [HERE, os.path.join(HERE, "..", "validation")]
import analyse as an
import score_known_pits as skp

KINDS = {"all_050": lambda d: float(d["confidence"]) >= .5, "all_080": lambda d: float(d["confidence"]) >= .8,
         "skylight_050": lambda d: d["class_name"] == "skylight", "pit_050": lambda d: d["class_name"] == "pit"}


def table(*parts):
    return an.rows(os.path.join(DATA, *parts))


def main():
    images = {r["edr_product_id"]: r for r in table("projection_test", "images_all.csv")}
    frigoris = [i for i in images if images[i]["set"] == "frigoris"]
    with open(os.path.join(DATA, "projection_test", "result.json"), encoding="utf-8") as fh:
        stored = json.load(fh)
    survey = table("detections_raw.csv") + table("validation", "known_pits", "round1", "detections.csv")
    test = table("projection_test", "detections.csv")
    det = {arm: collections.defaultdict(list) for arm in an.ARMS}
    for d in survey:
        det["p"][d["image_id"]].append(d)
    for d in test:
        if d["arm"] != "p":
            det[d["arm"]][d["image_id"]].append(d)
    inspected = {r["det_id"] for r in table("inspection.csv")}
    same = {}

    # Frigoris: counts, ratios, intervals, and which detections come back
    ours, turnover = {}, {}
    for arm in ("u15", "unat"):
        ours[arm] = {k: an.compare({i: sum(map(f, det["p"][i])) for i in frigoris},
                                   {i: sum(map(f, det[arm][i])) for i in frigoris}) for k, f in KINDS.items()}
        ours[arm]["merged_050"] = an.compare({i: an.merged(det["p"][i]) for i in frigoris},
                                             {i: an.merged(det[arm][i]) for i in frigoris})
        pairs, known, only = [], 0, set()
        for i in frigoris:
            m = an.match(det["p"][i], det[arm][i])
            pairs += [d for _x, _y, d in m]
            known += sum(det["p"][i][x]["det_id"] in inspected for x, _y, _d in m)
            hit = {y for _x, y, _d in m}
            only |= {d["det_id"] for k, d in enumerate(det[arm][i]) if k not in hit}
        n = sum(len(det["p"][i]) for i in frigoris)
        turnover[arm] = dict(survey=n, found_again=len(pairs), lost=n - len(pairs), only_unprojected=len(only),
                             matches_an_inspected_false_one=known, median_offset_m=round(sorted(pairs)[len(pairs) // 2], 1))
        same["column only_unprojected, " + arm] = only == {d["det_id"] for d in test if d["arm"] == arm and d["only_unprojected"] == "1"}
    same["detections in Frigoris"] = ours == stored["frigoris"]
    same["found again, lost, new"] = turnover == stored["turnover"]
    same["counts per image"] = all(int(r["%s_%s" % (arm, k)]) == sum(map(f, det[arm][r["image"]]))
                                   for r in table("projection_test", "per_image.csv") for arm in an.ARMS for k, f in KINDS.items())

    # the trial: four images whose projected tiles went through ESSA again
    trial = {i for i in images if images[i]["batch"] == "trial"}
    a = {d["det_id"]: d["confidence"] for d in survey if d["image_id"] in trial}
    b = {d["det_id"]: d["confidence"] for d in test if d["arm"] == "p"}
    same["projected tiles of the four trial images, run again"] = a == b

    # known pits
    views = [v for v in table("validation", "known_pits", "round1", "views.csv") if v["group"].startswith("mare") and v["bin"] != "control"]
    listed = {(r["pit_id"], r["edr_product_id"]): r for r in table("projection_test", "known_pit_views.csv")}
    found, pits = {arm: {} for arm in an.ARMS}, {}
    for arm in an.ARMS:
        by = collections.defaultdict(list)
        for v in views:
            near = [d for d in det[arm][v["edr_product_id"]]
                    if skp.dist(float(v["lat"]), float(v["lon"]), float(d["lat"]), float(d["lon"])) <= max(100.0, float(v["size_m"]))]
            hit = any(float(d["confidence"]) >= .5 and (d["class_name"] == "skylight" or min(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < 300)
                      for d in near)
            found[arm][v["pit_id"], v["edr_product_id"]] = int(hit)
            by[v["pit_id"]].append({"inspected": int(hit)})
        s = skp.summary(by, "inspected")
        pits[arm] = {k: s[k] for k in stored["known_pits"][arm]}
    same["known pits, chance per view"] = all(pits[arm] == stored["known_pits"][arm] for arm in an.ARMS)
    same["known pits, view by view"] = all(int(listed[k]["found_" + arm]) == f for arm in an.ARMS for k, f in found[arm].items()) and len(listed) == len(views)
    again = {arm: sum(found["p"][k] and found[arm][k] for k in found["p"]) for arm in ("u15", "unat")}

    # the incidence for which Wagner and Robinson (2026) give a rate; not part of the plan
    near62 = lambda r: 53 <= float(r["incidence_deg"]) <= 62
    s62 = [r for r in table("images.csv") if r["status"] == "ok" and near62(r)]
    s70 = [r for r in table("images.csv") if r["status"] == "ok" and 62 < float(r["incidence_deg"]) <= 70]
    raw = collections.Counter(d["image_id"] for d in table("detections_raw.csv"))
    rate = lambda s: sum(raw[r["edr_product_id"]] for r in s) / len(s)
    f62 = [i for i in frigoris if near62(images[i])]
    c62 = {arm: an.compare({i: len(det["p"][i]) for i in f62}, {i: len(det[arm][i]) for i in f62}) for arm in ("u15", "unat")}

    r1 = lambda x: int(10 * x + .5) / 10
    m, n = ours["u15"]["all_050"], ours["unat"]["all_050"]
    results = [   # what, value, value in the README
        ("Frigoris images", len(frigoris), 50),
        ("known-pit images", len(images) - len(frigoris), 33),
        ("detections, projected (survey)", m["p"], 49),
        ("detections, unprojected at 1.5 m", m["u"], 55),
        ("  ratio", r1(m["ratio"]), 1.1),
        ("    95% interval, low", r1(m["ratio95"][0]), 0.9),
        ("    95% interval, high", r1(m["ratio95"][1]), 1.5),
        ("  survey detections found again", turnover["u15"]["found_again"], 30),
        ("  detections only there", turnover["u15"]["only_unprojected"], 25),
        ("detections, native pixels", n["u"], 79),
        ("  ratio", r1(n["ratio"]), 1.6),
        ("    95% interval, low", r1(n["ratio95"][0]), 1.1),
        ("    95% interval, high", r1(n["ratio95"][1]), 2.6),
        ("  survey detections found again", turnover["unat"]["found_again"], 20),
        ("  detections only there", turnover["unat"]["only_unprojected"], 59),
        ("incidence 53-62 deg: survey images", len(s62), 157),
        ("  raw detections", sum(raw[r["edr_product_id"]] for r in s62), 121),
        ("  per image", r1(rate(s62)), 0.8),
        ("incidence 62-70 deg: survey images", len(s70), 93),
        ("  raw detections", sum(raw[r["edr_product_id"]] for r in s70), 130),
        ("  per image", r1(rate(s70)), 1.4),
        ("images of this test at 53-62 deg", len(f62), 31),
        ("  per image, projected", r1(c62["u15"]["per_image_p"]), 0.7),
        ("  per image, unprojected at 1.5 m", r1(c62["u15"]["per_image_u"]), 0.7),
        ("      ratio", r1(c62["u15"]["ratio"]), 1.0),
        ("        95% interval, low", r1(c62["u15"]["ratio95"][0]), 0.7),
        ("        95% interval, high", r1(c62["u15"]["ratio95"][1]), 1.6),
        ("  per image, native pixels", r1(c62["unat"]["per_image_u"]), 1.6),
        ("      ratio", r1(c62["unat"]["ratio"]), 2.3),
        ("        95% interval, low", r1(c62["unat"]["ratio95"][0]), 1.4),
        ("        95% interval, high", r1(c62["unat"]["ratio95"][1]), 4.4),
        ("test images finer than 0.6 m/px", sum(float(images[i]["resolution_m"]) < .6 for i in frigoris), 4),
        ("known-pit views", len(views), 34),
        ("  found, projected (survey)", pits["p"]["views_found"], 30),
        ("  found, unprojected at 1.5 m", pits["u15"]["views_found"], 28),
        ("    of the 30 found in the survey", again["u15"], 28),
        ("  found, native pixels", pits["unat"]["views_found"], 30),
        ("    of the 30 found in the survey", again["unat"], 28),
    ]
    bad = 0
    print("%-42s %10s %10s" % ("", "computed", "README"))
    for what, got, want in results:
        bad += got != want
        print("%-42s %10s %10s%s" % (what, got, want, "" if got == want else "   DIFFERS"))
    print()
    for what, ok in same.items():
        bad += not ok
        print("%-52s same as stored: %s" % (what, "yes" if ok else "NO"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
