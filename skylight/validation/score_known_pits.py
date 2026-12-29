#!/usr/bin/env python3
"""Recall of the survey procedure on known pits, by group and light. Standard library only.

  cd data/validation/known_pits
  python3 ../../../skylight/validation/score_known_pits.py --views round1/views.csv \
      --detections round1/detections.csv --scanned round1/tiles.csv --out known_pit_result

Each option takes several files, so that both rounds can be scored together.

A view counts as found when a detection of the same image lies within max(100 m, pit size) of the pit.

MAIN NUMBER (fixed on 2026-12-25, before any run; round 1 only): recall_one_view of metric "inspected", light "low".
  inspected     = skylight class, or pit class with a box narrower than 300 m, at 0.5 confidence:
                  the detections that had been looked at in Mare Frigoris when this rule was fixed. The survey limit
                  was raised to 500 m later; --pit-class-limit 500 gives the numbers for that.
  recall_one_view = for each pit the share of its low-sun views in which it is found, averaged over the
                  pits, so that each pit counts once however many views it has. This is the chance that ONE
                  image finds a pit, the situation of most places in the survey.
  Interval      : lo95/hi95 = Clopper-Pearson limits with n = number of pits and k = sum of the shares. Views
                  of one pit are not independent; taking the pits as the sample keeps that out, and since a
                  share varies no more than a yes/no result the limits err on the wide side.
                  boot_lo/boot_hi = percentile bootstrap over pits, for comparison. It shrinks to nothing when
                  all pits agree, so it is not the main one.
Secondary, labelled as such:
  recall_two_views = the same with two different low-sun views of a pit: share of its view pairs in which at
                  least one finds it. Only pits with two or more views. The pairs differ in incidence by
                  design, repeat images of Frigoris may not, so this is an optimistic figure.
  found_any_view   = pits found in at least one of their up to three low-sun views. Too kind for the survey.
A view whose image failed is left out and listed. Rules for wording: see VERDICT.
"""
import argparse, collections, csv, itertools, json, math, os, random

R = 1737400.0


def dist(a, b, c, d):
    a, b, c, d = map(math.radians, (a, b, c, d))
    h = math.sin((c - a) / 2) ** 2 + math.cos(a) * math.cos(c) * math.sin((d - b) / 2) ** 2
    return 2 * R * math.asin(math.sqrt(h))


GOOD, BAD = 0.80, 0.50     # VERDICT on the main number: >= GOOD "good", <= BAD "bad", between: numbers only


def betainc(a, b, x):
    """Regularized incomplete beta function (continued fraction, Lentz)."""
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    if x > (a + 1) / (a + b + 2): return 1 - betainc(b, a, 1 - x)
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)) / a
    f, c, d = 1.0, 1.0, 0.0
    for i in range(400):
        k = i // 2
        t = 1.0 if i == 0 else (k * (b - k) * x / ((a + 2 * k - 1) * (a + 2 * k)) if i % 2 == 0
                                else -(a + k) * (a + b + k) * x / ((a + 2 * k) * (a + 2 * k + 1)))
        d = 1 / (1 + t * d or 1e-300); c = 1 + t / c or 1e-300; f *= c * d
        if abs(1 - c * d) < 1e-12: break
    return front * (f - 1)


def cp(k, n, al=0.05):
    """Clopper-Pearson limits; k may be a sum of shares, not only a whole number."""
    if n == 0: return None, None
    def quantile(p, a, b):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if betainc(a, b, m) < p else (lo, m)
        return (lo + hi) / 2
    return (0.0 if k <= 1e-9 else round(quantile(al / 2, k, n - k + 1), 3),
            1.0 if k >= n - 1e-9 else round(quantile(1 - al / 2, k + 1, n - k), 3))


def boot(x, seed=20261225, reps=10000):
    if not x: return None, None
    r = random.Random(seed); m = sorted(sum(r.choices(x, k=len(x))) / len(x) for _ in range(reps))
    return round(m[int(.025 * reps)], 3), round(m[int(.975 * reps) - 1], 3)


def summary(pits, metric):
    """pits: {pit_id: [row, ...]} for one light."""
    one = [sum(r[metric] for r in q) / len(q) for q in pits.values()]
    two = [sum(a[metric] or b[metric] for a, b in itertools.combinations(q, 2)) / math.comb(len(q), 2)
           for q in pits.values() if len(q) > 1]
    k = sum(any(r[metric] for r in q) for q in pits.values())
    d = dict(pits=len(one), views=sum(map(len, pits.values())), views_found=sum(r[metric] for q in pits.values() for r in q))
    for name, x in (("recall_one_view", one), ("recall_two_views", two)):
        lo, hi = cp(sum(x), len(x)); bl, bh = boot(x)
        d.update({name: round(sum(x) / len(x), 3) if x else None, name + "_lo95": lo, name + "_hi95": hi,
                  name + "_boot_lo": bl, name + "_boot_hi": bh})
    d["pits_with_two_views"] = len(two)
    d.update(found_any_view=k, found_any_view_lo95=cp(k, len(one))[0], found_any_view_hi95=cp(k, len(one))[1])
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--views", required=True, nargs="+"); ap.add_argument("--detections", required=True, nargs="+")
    ap.add_argument("--pit-class-limit", type=float, default=300, help="metres")
    ap.add_argument("--scanned", required=True, nargs="+", help="tiles.csv: image_id of every tile that was run")
    ap.add_argument("--out", required=True); a = ap.parse_args()
    read = lambda paths: [r for p in paths for r in csv.DictReader(open(p, encoding="utf-8"))]
    det = collections.defaultdict(list)
    for d in read(a.detections):
        det[d["image_id"]].append(d)
    ok = {t["image_id"] for t in read(a.scanned) if t.get("status", "ok") == "ok"}
    rows, skipped = [], []
    for v in read(a.views):
        if v["edr_product_id"] not in ok:
            skipped.append((v["name"], v["edr_product_id"])); continue
        tol = max(100.0, float(v["size_m"]))
        near = [d for d in det[v["edr_product_id"]]
                if dist(float(v["lat"]), float(v["lon"]), float(d["lat"]), float(d["lon"])) <= tol]
        conf = lambda q: max([float(d["confidence"]) for d in q], default=0.0)
        insp = [d for d in near if d["class_name"] == "skylight" or min(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < a.pit_class_limit]
        rows.append(dict(v, best_conf=conf(near), essa_050=int(conf(near) >= .5), essa_080=int(conf(near) >= .8),
                         inspected=int(conf(insp) >= .5), classes="+".join(sorted({d["class_name"] for d in near}))))
    os.makedirs(a.out, exist_ok=True)
    if rows:
        with open(os.path.join(a.out, "per_view.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    table = []; mare = [r for r in rows if r["group"].startswith("mare")]
    sets = [("mare_all", mare)] + [(g, [r for r in rows if r["group"] == g]) for g in sorted({r["group"] for r in rows})]
    for g, sub in sets:
        for light in ["low", "control"] + ([b for b in ("low1", "low2", "low3")] if g == "mare_all" else []):
            pits = collections.defaultdict(list)
            for r in sub:
                if (r["bin"] == light) or (light == "low" and r["bin"] != "control"): pits[r["pit_id"]].append(r)
            for metric in ("inspected", "essa_050", "essa_080"):
                if pits: table.append(dict(group=g, light=light, metric=metric, **summary(pits, metric)))
    main_row = next((t for t in table if (t["group"], t["light"], t["metric"]) == ("mare_all", "low", "inspected")), None)
    verdict = None
    if main_row:
        m = main_row["recall_one_view"]
        verdict = "good" if m >= GOOD else "bad" if m <= BAD else "numbers only"
    # the same pit in low sun against its own higher-sun control
    paired = {}
    for metric in ("inspected", "essa_050"):
        by = collections.defaultdict(lambda: ([], []))
        for r in mare: by[r["pit_id"]][r["bin"] == "control"].append(r[metric])
        x = [sum(l) / len(l) - sum(c) / len(c) for l, c in by.values() if l and c]
        paired[metric] = dict(pits_with_both=len(x), mean_low_minus_control=round(sum(x) / len(x), 3) if x else None, boot95=boot(x))
    res = dict(main=main_row, verdict=verdict, table=table, mare_low_minus_control=paired, skipped=skipped)
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1, ensure_ascii=False)
    print("MAIN (mare pits, one low-sun image):", json.dumps(main_row), "verdict:", verdict)
    for t in table: print(t["group"], t["light"], t["metric"], "one view %s [%s, %s]" % (t["recall_one_view"], t["recall_one_view_lo95"], t["recall_one_view_hi95"]),
                          "| two views %s" % t["recall_two_views"], "| any view %d/%d" % (t["found_any_view"], t["pits"]))
    print(paired); print("left out (image not scanned):", skipped)


if __name__ == "__main__":
    main()
