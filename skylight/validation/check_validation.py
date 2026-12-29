#!/usr/bin/env python3
"""Score the validation tables again and compare the numbers with those in the abstract and the READMEs.

    python3 skylight/validation/check_validation.py

Runs score_known_pits.py, injection/score_injection.py and blind/score_readers.py on data/validation/,
compares their output with the result files stored there, counts the detections of the 35
second-light images and works out how much of the eastern box was seen under two different lights. Only the Python standard library is needed. Takes a few seconds. Exit code 1 if
anything differs.
"""
import bisect
import csv
import datetime
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "data")
VAL = os.path.join(DATA, "validation")


def path(*parts):
    return os.path.join(VAL, *parts)


def read(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def run(script, *args):
    return subprocess.run([sys.executable, os.path.join(HERE, script), *args], check=True,
                          capture_output=True, text=True).stdout


def known_pits(out, rounds):
    files = lambda name: [path("known_pits", r, name) for r in rounds]
    run("score_known_pits.py", "--views", *files("views.csv"), "--detections", *files("detections.csv"),
        "--scanned", *files("tiles.csv"), "--out", out)
    return load(os.path.join(out, "result.json"))


def pct(x):
    return int(100 * x + 0.5)


def two_lights(images, tiles, min_valid):
    """Share of the eastern box (52-55N, 25-31E) seen under two clearly different lights: sun azimuth at least
    30 deg apart, or incidence at least 8 deg apart. A tile counts as seen as a whole if at least min_valid of
    its pixels are valid. That is too much for tiles kept and too little for tiles dropped, so the share is an
    estimate that depends on min_valid. The sun is good to about 0.3 deg."""
    sin, cos = (lambda x: math.sin(math.radians(x))), (lambda x: math.cos(math.radians(x)))

    def subsolar(start):
        """latitude and longitude of the point under the sun (Meeus, Astronomical Algorithms, main terms)"""
        days = (datetime.datetime.fromisoformat(start[:19]) - datetime.datetime(2000, 1, 1, 12)).total_seconds()
        t = (days + 69) / 86400 / 36525
        m = 357.52911 + 35999.05029 * t
        sun = 280.46646 + 36000.76983 * t + 1.914602 * sin(m) + 0.019993 * sin(2 * m)
        au = 1.00014 - 0.01671 * cos(m) - 0.00014 * cos(2 * m)
        d, a = 297.8501921 + 445267.1114034 * t, 134.9633964 + 477198.8675055 * t
        f = 93.2720950 + 483202.0175233 * t
        lon = (218.3164477 + 481267.88123421 * t + 6.288774 * sin(a) + 1.274027 * sin(2 * d - a) + 0.658314 * sin(2 * d)
               + 0.213618 * sin(2 * a) - 0.185116 * sin(m) - 0.114332 * sin(2 * f) + 0.058793 * sin(2 * d - 2 * a)
               + 0.057066 * sin(2 * d - m - a) + 0.053322 * sin(2 * d + a) + 0.045758 * sin(2 * d - m))
        lat = 5.128122 * sin(f) + 0.280602 * sin(a + f) + 0.277693 * sin(a - f) + 0.173237 * sin(2 * d - f)
        ratio = (385000.56 - 20905.355 * cos(a) - 3699.111 * cos(2 * d - a) - 2955.968 * cos(2 * d)) / (au * 149597870.7)
        lon, lat = sun + 180 + 57.29578 * ratio * cos(lat) * sin(sun - lon), ratio * lat
        w, tilt = lon - (125.0445479 - 1934.1362891 * t), 1.54242
        x = math.degrees(math.atan2(sin(w) * cos(lat) * cos(tilt) - sin(lat) * sin(tilt), cos(w) * cos(lat)))
        return math.degrees(math.asin(-sin(w) * cos(lat) * sin(tilt) - sin(lat) * cos(tilt))), x - f

    under = {r["edr_product_id"]: subsolar(r["start_time"]) for r in images}
    lats, lons = [52.01 + 0.02 * i for i in range(150)], [25.02 + 0.04 * i for i in range(150)]
    seen = {}
    for r in tiles:
        if float(r["valid_frac"]) >= min_valid:
            south, north, west, east = (float(r[k]) for k in ("lat_min", "lat_max", "lon_min", "lon_max"))
            for la in lats[bisect.bisect_left(lats, south):bisect.bisect_right(lats, north)]:
                for lo in lons[bisect.bisect_left(lons, west):bisect.bisect_right(lons, east)]:
                    seen.setdefault((la, lo), set()).add(r["image_id"])
    got = 0
    for (la, lo), ids in seen.items():
        light = []
        for i in ids:
            slat, slon = under[i]
            h = lo - slon
            light.append((math.degrees(math.acos(sin(la) * sin(slat) + cos(la) * cos(slat) * cos(h))),
                          math.degrees(math.atan2(-cos(slat) * sin(h), sin(slat) * cos(la) - cos(slat) * sin(la) * cos(h)))))
        if any(abs(p[0] - q[0]) >= 8 or abs((p[1] - q[1] + 180) % 360 - 180) >= 30
               for p, q in itertools.combinations(light, 2)):
            got += cos(la)
    return got / (len(lons) * sum(cos(la) for la in lats))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        first = known_pits(os.path.join(tmp, "round1"), ["round1"])
        both = known_pits(os.path.join(tmp, "both"), ["round1", "round2"])
        syn = os.path.join(tmp, "synthetic")
        run(os.path.join("injection", "score_injection.py"), "--truth", path("synthetic_pits", "pits.csv"),
            "--detections", path("synthetic_pits", "detections.csv"), "--scanned", path("synthetic_pits", "tiles.csv"),
            "--baseline", os.path.join(DATA, "detections_raw.csv"),
            "--plan-summary", path("synthetic_pits", "plan_summary.json"),
            "--atlas", path("LUNAR_PIT_LOCATIONS.CSV"), "--reader-hit", "0.875",
            "--twins", path("synthetic_pits", "twins.csv"),
            "--known-views", path("known_pits", "round1", "views.csv"), "--out", syn)
        syn = load(os.path.join(syn, "result.json"))
    readers = json.loads(run(os.path.join("blind", "score_readers.py"), path("reader_test", "key.csv"),
                             os.path.join(DATA, "inspection.csv"), path("reader_test", "answers.csv")))
    reader = readers["readers"][0]
    low = {t["group"]: t for t in first["table"] if t["light"] == "low" and t["metric"] == "inspected"}
    size = {s["inner_m"]: pct(s["inspected"]["p"]) for s in syn["by_size"]}
    like = syn["population_like_known_mare_pits"]
    hit, unseen, again = (reader[k] for k in ("hit_rate_per_pit", "false_alarm_never_seen_before", "false_alarm_survey_again"))
    images, dets = read(path("second_light", "images.csv")), read(path("second_light", "detections.csv"))
    new = [d for d in dets if d["reader_test_item"]]
    survey, tiles = read(os.path.join(DATA, "images.csv")), read(os.path.join(DATA, "tiles_scanned.csv"))
    tiles2 = read(path("second_light", "tiles.csv"))
    mare = low["mare_all"]
    test = [r for r in read(path("reader_test", "key.csv")) if r["item"].startswith("T")]
    use = {p["pit_id"]: p["essa_use"] for p in read(path("pits.csv"))}
    three = {}      # untrained mare pits that ESSA did not find itself
    for v in read(path("known_pits", "round1", "views.csv")):
        if v["group"] == "mare_not_trained" and v["bin"] != "control" and use[v["pit_id"]] == "test":
            three.setdefault(v["pit_id"], []).append(int(v["inspected"]))

    results = [   # what, value, value in the abstract or a README
        ("known mare pits", mare["pits"], 17),
        ("  low-sun views, found", mare["views_found"], 30),
        ("  low-sun views, all", mare["views"], 34),
        ("  chance that one view finds a pit, %", pct(mare["recall_one_view"]), 83),
        ("    95% interval, low", pct(mare["recall_one_view_lo95"]), 58),
        ("    95% interval, high", pct(mare["recall_one_view_hi95"]), 97),
        ("  pits not used to train ESSA", low["mare_not_trained"]["pits"], 5),
        ("    chance per view, %", pct(low["mare_not_trained"]["recall_one_view"]), 73),
        ("    not found by ESSA itself, pits", len(three), 3),
        ("      chance per view, %", pct(sum(sum(x) / len(x) for x in three.values()) / len(three)), 67),
        ("impact-melt pits, found", low["melt_not_trained"]["views_found"], 2),
        ("impact-melt pits, all", low["melt_not_trained"]["pits"], 24),
        ("synthetic pits", len([p for p in read(path("synthetic_pits", "pits.csv")) if p["set"] == "i4"]), 7980),
        ("  recovered, 15 m, %", size[15.0], 17),
        ("  recovered, 25 m, %", size[25.0], 57),
        ("  recovered, 40 m, %", size[40.0], 89),
        ("  recovered, 60 to 180 m, lowest, %", min(v for k, v in size.items() if k >= 60), 95),
        ("  recovered, 60 to 180 m, highest, %", max(v for k, v in size.items() if k >= 60), 97),
        ("  twins of the known pits, %", pct(syn["twins"]["low_sun"]["twins"]), 78),
        ("    the known pits themselves, %", pct(syn["twins"]["low_sun"]["real"]), 83),
        ("  shaped like the known mare pits, %", pct(like["p"]), 84),
        ("upper limit, pits per 1000 km2", round(like["limit_per_1000km2"], 2), 0.09),
        ("  times the known mean density", round(like["limit_over_known_density"]), 31),
        ("  pits expected at that density", round(like["expected_at_known_density"], 1), 0.1),
        ("reader test, cut-outs", len(test), 60),
        ("  known pits shown", hit["pits"], 16),
        ("  recognised", round(hit["share"] * hit["pits"]), 14),
        ("    %", pct(hit["share"]), 88),
        ("    95% interval, low", pct(hit["exact95"][0]), 62),
        ("    95% interval, high", pct(hit["exact95"][1]), 98),
        ("  not in the Atlas, never seen before", unseen["n"], 12),
        ("    called a pit", unseen["yes"], 1),
        ("  survey detections shown again", again["n"], 20),
        ("    called a pit", again["yes"], 0),
        ("second-light images", len(images), 35),
        ("  box in two lights, tiles >= 50% valid, %", pct(two_lights(survey, tiles, .5)), 39),
        ("    with the 35 images, %", pct(two_lights(survey + images, tiles + tiles2, .5)), 81),
        ("  box in two lights, tiles >= 30% valid, %", pct(two_lights(survey, tiles, .3)), 50),
        ("    with the 35 images, %", pct(two_lights(survey + images, tiles + tiles2, .3)), 91),
        ("  new detections to inspect", len(new), 6),
        ("    judged impact crater", sum(d["verdict"] == "impact crater" for d in new), 6),
        ("    inside the eastern box", sum(52 <= float(d["lat"]) <= 55 and 25 <= float(d["lon"]) <= 31 for d in new), 3),
    ]
    bad = 0
    print("%-42s %10s %10s" % ("", "computed", "stated"))
    for what, got, want in results:
        bad += got != want
        print("%-42s %10s %10s%s" % (what, got, want, "" if got == want else "   DIFFERS"))
    print()
    for name, ours, stored in (("known pits, first round", first, path("known_pits", "result_round1.json")),
                               ("known pits, both rounds", both, path("known_pits", "result_both_rounds.json")),
                               ("synthetic pits", syn, path("synthetic_pits", "result.json")),
                               ("reader test", readers, path("reader_test", "result.json"))):
        same = ours == load(stored)
        bad += not same
        print("%-28s same as the stored result: %s" % (name, "yes" if same else "NO"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
