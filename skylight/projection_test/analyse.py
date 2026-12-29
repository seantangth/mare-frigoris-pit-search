#!/usr/bin/env python3
"""Compare the arms of the projection test. Rules fixed on 2026-12-28, before any unprojected image was made.

  python3 skylight/projection_test/analyse.py --release . --lists data/projection_test --run <results folder> --out result

It needs the output of the jobs, tables of all tiles included, which are not part of the release. To score the released
tables again, use check_projection_test.py.

--run is searched for essa/detections.csv + essa/tiles.csv (detection jobs) and tiles_csv/*.csv + products/*.json
(preprocessing jobs), however the jobs' folders are named. Arm "p" is the survey itself: its tables in the release.
Python standard library only.

MAIN COMPARISON   50 Frigoris images, u15 against p: raw detections of both classes at confidence >= 0.5.
  Number          ratio = detections u15 / detections p, all images together.
  Interval        95% percentile bootstrap (10,000) over observations; a left and right image taken together count as
                  one. The images share at most 10% of their ground, so observations are taken as independent.
  p value         sign flips of the per-observation differences (20,000), two-sided.
  Wording         interval above 1: "more false alarms without projection" (once inspected, before that "more
                  detections"); below 1: "fewer"; 1 inside: "no difference shown", always with the interval.
  The gap         Wagner and Robinson report about 8,000 false positives in 861 Frigoris images, 9.3 an image; the survey has
                  1.0 detections an image. If the upper limit is below 9.3, leaving out the projection cannot by itself
                  make that difference IN THIS PIPELINE. The test is not a repeat of their run: their slides do not
                  give the input, ESSA version, confidence limit, pixel size and stretch.
                  (Added after the run: their abstract, no. 6034, does say that the images were unprojected and finer than
                  0.6 m/px, and gives 4 false positives an image at 53-62 deg. See README.md for that comparison.)
SECONDARY (no p values, called secondary): unat against p; confidence >= 0.8; skylight and pit class apart; per 1000 km2
  of valid pixels; detections merged as in the survey (closer than 100 m or half the smaller size).
KNOWN PITS        the 34 low-sun views of the 17 mare pits, scored by score_known_pits.py of the survey, each arm; the
  difference is the mean over pits of (share of views found, u - p), bootstrap over pits.
FALSE OR NOT      no pit is known in Frigoris and every inspected survey detection was judged a crater or a boulder.
  A detection of an unprojected arm that matches an inspected one is a known false alarm; the others are "not
  inspected" and are called detections, not false alarms.
CHECKS that must hold before any number is used: the projected tiles made again here have the survey's tile
  names, valid shares; stretch taken from them; patches agree in place (median shift <= 30 m, median peak >= 0.5); every image of the
  list present in every arm, or named as missing and left out of ALL arms.
"""
import argparse, collections, csv, glob, importlib.util, json, math, os, random, re

R = 1737400.0
GAP = 8000 / 861
ARMS = ("p", "u15", "unat")


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def dist(a, b):
    la, lb = math.radians(float(a["lat"])), math.radians(float(b["lat"]))
    dl = math.radians(float(a["lon"]) - float(b["lon"]))
    h = math.sin((la - lb) / 2) ** 2 + math.cos(la) * math.cos(lb) * math.sin(dl / 2) ** 2
    return 2 * R * math.asin(math.sqrt(h))


def same(a, b):
    return dist(a, b) < max(100.0, 0.5 * min(float(a["size_m"]), float(b["size_m"])))


def merged(dets):
    """Number of groups of detections of one image, by the survey's rule."""
    left, n = list(dets), 0
    while left:
        n += 1; todo = [left.pop()]
        while todo:
            d = todo.pop(); near = [e for e in left if same(d, e)]
            left = [e for e in left if not any(e is x for x in near)]; todo += near
    return n


def match(a, b):
    """One-to-one pairs of detections of one image in two arms, nearest first."""
    c = sorted(((dist(x, y), i, j) for i, x in enumerate(a) for j, y in enumerate(b) if same(x, y)))
    ui, uj, out = set(), set(), []
    for d, i, j in c:
        if i not in ui and j not in uj: ui.add(i); uj.add(j); out.append((i, j, d))
    return out


def arm_of(tile_id):
    m = re.search(r"_(u15|unat)_r\d+_c\d+$", tile_id)
    return m.group(1) if m else "p"


def compare(cp, cu, seed=20261228, reps=10000, flips=20000):
    """cp, cu: {image: count}. Ratio, difference per image, intervals, sign-flip p."""
    obs = collections.defaultdict(lambda: [0, 0, 0])
    for i in cp:
        o = obs[i[:-2]]; o[0] += cp[i]; o[1] += cu[i]; o[2] += 1
    x = list(obs.values()); r = random.Random(seed); P, U, n = (sum(o[k] for o in x) for k in range(3))
    ratio, diff = [], []
    for _ in range(reps):
        s = r.choices(x, k=len(x)); p, u, m = (sum(o[k] for o in s) for k in range(3))
        ratio.append(u / p if p else math.inf); diff.append((u - p) / m)
    ratio.sort(); diff.sort(); q = lambda v: [round(v[int(.025 * reps)], 3), round(v[int(.975 * reps) - 1], 3)]     # noqa: E731
    d = [o[1] - o[0] for o in x]; t = abs(sum(d))
    hit = sum(abs(sum(v if r.random() < .5 else -v for v in d)) >= t for _ in range(flips))
    return dict(images=n, observations=len(x), p=P, u=U, per_image_p=round(P / n, 3), per_image_u=round(U / n, 3), ratio=round(U / P, 3) if P else None,
                ratio95=q(ratio), diff_per_image=round((U - P) / n, 3), diff95=q(diff), sign_flip_p=round((hit + 1) / (flips + 1), 4))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("release", "lists", "run", "out"): ap.add_argument("--" + k, required=True)
    ap.add_argument("--partial", action="store_true", help="only the images that are there (after the trial); numbers are not the result")
    a = ap.parse_args(); D = os.path.join(a.release, "data")
    images = {r["edr_product_id"]: r for r in rows(os.path.join(a.lists, "images_all.csv"))}
    get = lambda pat: sorted(glob.glob(os.path.join(a.run, "**", pat), recursive=True))      # noqa: E731
    new_det = {d["det_id"]: d for f in get("essa/detections.csv") for d in rows(f)}
    new_tiles = {t["tile_id"]: t for f in get("essa/tiles.csv") for t in rows(f)}
    made = {os.path.basename(f)[:-4]: rows(f) for f in get("tiles_csv/*.csv")}
    prod = {os.path.basename(f)[:-5]: json.load(open(f)) for f in get("products/*.json")}
    kp = os.path.join(D, "validation/known_pits/round1")
    old_det = [d for f in (os.path.join(D, "detections_raw.csv"), os.path.join(kp, "detections.csv")) for d in rows(f)]
    old_tiles = {t["tile_id"]: t for f in (os.path.join(D, "tiles_scanned.csv"), os.path.join(kp, "tiles.csv")) for t in rows(f)}

    # ------------------------------------------------ checks
    problems, missing, shifts, peaks, geo = [], {}, [], [], []
    for i in images:
        rec = prod.get(i, {})
        if rec.get("status") != "ok" or i not in made:
            missing[i] = "no preprocessing (%s)" % (rec.get("failed_step") or "absent"); continue
        want = {r["tile"][:-4]: r for r in made[i]}
        lost = [t for t, r in want.items() if r["arm"] != "p" and new_tiles.get(t, {}).get("status") != "ok"]
        if lost: missing[i] = "%d tiles without detection run" % len(lost); continue
        p = {t: r["valid_fraction"] for t, r in want.items() if r["arm"] == "p"}
        old = {t: r["valid_frac"] for t, r in old_tiles.items() if r["image_id"] == i}
        if set(p) != set(old) or any(abs(float(p[t]) - float(old[t])) > 1.01e-4 for t in p):
            problems.append("%s: projected tiles differ from the survey's (%d and %d tiles)" % (i, len(p), len(old)))
        info = rec["projection_test"]; geo.append(info["geo_err_max_m"])
        reg = info.get("registration_u15", []) + info.get("registration_unat", [])
        shifts += [math.hypot(r["east_m"], r["north_m"]) for r in reg]; peaks += [r["peak"] for r in reg]
        if not reg or sorted(math.hypot(r["east_m"], r["north_m"]) for r in reg)[len(reg) // 2] > 30 or sorted(r["peak"] for r in reg)[len(reg) // 2] < .5:
            problems.append("%s: patches do not agree in place: %s" % (i, [(r["east_m"], r["north_m"], r["peak"]) for r in reg][:6]))
    use = [i for i in images if i not in missing]
    again = [d for d in new_det.values() if arm_of(d["tile_id"]) == "p"]           # trial: projected tiles run again
    if again:
        ran = {t["image_id"] for t in new_tiles.values() if arm_of(t["tile_id"]) == "p"}
        o = {d["det_id"]: d for d in old_det if d["image_id"] in ran}; w = {d["det_id"]: d for d in again}
        if set(o) != set(w) or any(abs(float(o[k]["confidence"]) - float(w[k]["confidence"])) > .002 for k in o):
            problems.append("projected detections run again differ from the survey's: %d and %d" % (len(w), len(o)))
    if missing and not a.partial: problems.append("missing images: %s" % missing)

    # ------------------------------------------------ detections per arm and image
    det = {arm: collections.defaultdict(list) for arm in ARMS}
    for d in old_det: det["p"][d["image_id"]].append(d)
    for d in new_det.values():
        if arm_of(d["tile_id"]) != "p": det[arm_of(d["tile_id"])][d["image_id"]].append(d)
    area = {arm: collections.Counter() for arm in ARMS}
    for i in use:
        for r in made[i]:
            t = old_tiles.get(r["tile"][:-4]) if r["arm"] == "p" else None
            m2 = float(t["m_per_px"]) ** 2 if t else (float(r["m_per_px_x"]) * float(r["m_per_px_y"]) if r["arm"] != "p" else 2.25)
            area[r["arm"]][i] += float(r["valid_fraction"]) * 2048 ** 2 * m2 / 1e6
    F = [i for i in use if images[i]["set"] == "frigoris"]
    insp = {r["det_id"]: r for r in rows(os.path.join(D, "inspection.csv"))}
    kinds = {"all_050": lambda d: float(d["confidence"]) >= .5, "all_080": lambda d: float(d["confidence"]) >= .8,
             "skylight_050": lambda d: d["class_name"] == "skylight", "pit_050": lambda d: d["class_name"] == "pit"}
    res = dict(images_used=len(use), frigoris_images=len(F), missing=missing, problems=problems, partial=a.partial,
               patches=dict(n=len(shifts), median_shift_m=round(sorted(shifts)[len(shifts) // 2], 1) if shifts else None,
                            worst_shift_m=max(shifts, default=None), median_peak=sorted(peaks)[len(peaks) // 2] if peaks else None),
               geo_err_max_m=max(geo, default=None), frigoris={}, turnover={}, area_km2={})
    for arm in ("u15", "unat"):
        t = {k: compare({i: sum(map(f, det["p"][i])) for i in F}, {i: sum(map(f, det[arm][i])) for i in F}) for k, f in kinds.items()} if F else {}
        if F: t["merged_050"] = compare({i: merged(det["p"][i]) for i in F}, {i: merged(det[arm][i]) for i in F})
        res["frigoris"][arm] = t
        kept = new = known = 0; off = []
        for i in F:
            m = match(det["p"][i], det[arm][i]); kept += len(m); new += len(det[arm][i]) - len(m); off += [d for *_x, d in m]
            known += sum(det["p"][i][x]["det_id"] in insp for x, _y, _d in m)
        P = sum(len(det["p"][i]) for i in F)
        res["turnover"][arm] = dict(survey=P, found_again=kept, lost=P - kept, only_unprojected=new, matches_an_inspected_false_one=known,
                                    median_offset_m=round(sorted(off)[len(off) // 2], 1) if off else None)
    for arm in ARMS:
        A = sum(area[arm][i] for i in F); n = sum(len(det[arm][i]) for i in F)
        res["area_km2"][arm] = dict(valid_km2=round(A), per_1000_km2=round(1000 * n / A, 3) if A else None)

    # ------------------------------------------------ known pits
    spec = importlib.util.spec_from_file_location("skp", os.path.join(a.release, "skylight/validation/score_known_pits.py"))
    skp = importlib.util.module_from_spec(spec); spec.loader.exec_module(skp)
    views = [v for v in rows(os.path.join(kp, "views.csv")) if v["edr_product_id"] in use and v["group"].startswith("mare") and v["bin"] != "control"]
    table, share = [], {}
    for v in views:
        row = {k: v[k] for k in ("pit_id", "name", "group", "bin", "edr_product_id", "resolution_m", "incidence_deg")}
        for arm in ARMS:
            near = [d for d in det[arm][v["edr_product_id"]] if skp.dist(float(v["lat"]), float(v["lon"]), float(d["lat"]), float(d["lon"])) <= max(100.0, float(v["size_m"]))]
            q = [float(d["confidence"]) for d in near if d["class_name"] == "skylight" or min(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < 300]
            row["conf_" + arm] = max(q, default=0.0); row["found_" + arm] = int(row["conf_" + arm] >= .5)
        if row["found_p"] != int(v["inspected"]): problems.append("known pit view %s %s: survey score not reproduced" % (v["name"], v["edr_product_id"]))
        table.append(row)
    if table:
        res["known_pits"] = {}
        for arm in ARMS:
            pits = collections.defaultdict(list)
            for r in table: pits[r["pit_id"]].append({"inspected": r["found_" + arm]})
            share[arm] = {k: sum(x["inspected"] for x in q) / len(q) for k, q in pits.items()}
            s = skp.summary(pits, "inspected")
            res["known_pits"][arm] = {k: s[k] for k in ("pits", "views", "views_found", "recall_one_view", "recall_one_view_lo95", "recall_one_view_hi95")}
        for arm in ("u15", "unat"):
            x = [share[arm][k] - share["p"][k] for k in share["p"]]
            res["known_pits"][arm + "_minus_p"] = dict(mean=round(sum(x) / len(x), 3), boot95=skp.boot(x),
                views_gained=sum(r["found_" + arm] > r["found_p"] for r in table), views_lost=sum(r["found_" + arm] < r["found_p"] for r in table))

    # ------------------------------------------------ the wording
    m = res["frigoris"].get("u15", {}).get("all_050")
    if m:
        lo, hi = m["ratio95"]
        res["verdict"] = dict(main="more without projection" if lo > 1 else "fewer without projection" if hi < 1 else "no difference shown",
                              gap_per_image=round(GAP, 1), can_projection_alone_make_the_gap=bool(m["per_image_p"] * hi >= GAP), usable=not problems and not a.partial)
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    def save(name, sub):
        if sub:
            with open(os.path.join(a.out, name), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(sub[0]), lineterminator="\n"); w.writeheader(); w.writerows(sub)
    save("known_pit_views.csv", table)
    save("per_image.csv", [dict(image=i, incidence_deg=images[i]["incidence_deg"], resolution_m=images[i]["resolution_m"],
                                **{"%s_%s" % (arm, k): sum(map(f, det[arm][i])) for arm in ARMS for k, f in kinds.items()},
                                **{"km2_" + arm: round(area[arm][i], 1) for arm in ARMS}) for i in F])
    todo = []
    for arm in ("u15", "unat"):
        for i in F:
            hit = {j for _x, j, _d in match(det["p"][i], det[arm][i])}
            todo += [dict(arm=arm, **{k: d[k] for k in ("det_id", "image_id", "lon", "lat", "confidence", "class_name", "size_m")}) for j, d in enumerate(det[arm][i]) if j not in hit]
    save("only_unprojected.csv", todo)
    print(json.dumps(res, indent=1))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
