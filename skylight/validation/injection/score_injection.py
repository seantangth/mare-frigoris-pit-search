#!/usr/bin/env python3
"""Recovery of the injected pits, and the upper limit on pit density that follows. Standard library only.

  cd data/validation/synthetic_pits
  python3 ../../../skylight/validation/injection/score_injection.py --truth pits.csv --detections detections.csv \
      --scanned tiles.csv --baseline ../../detections_raw.csv --plan-summary plan_summary.json \
      --atlas ../LUNAR_PIT_LOCATIONS.CSV --out injection_result --reader-hit 0.875 \
      --twins twins.csv --known-views ../known_pits/round1/views.csv

In the release, pits.csv is truth.csv with the outcome of this script added; the added columns are overwritten.

Rules, fixed before the first run:
  found      a detection of the changed tile lies within max(100 m, outer diameter) of the pit, the rule of the
             known-pit test; with several pits in reach it counts for the nearest one.
  inspected  as in the survey: skylight class, or pit class with a box narrower than 300 m, at 0.5. MAIN metric.
  left out   pits put where the unchanged tile already has a detection within that distance.
  survey average  the three incidence bands weighted by the mare area scanned in each.
  upper limit     no pit in A km2 at recovery p: below 2.996 / (A p) per km2 with 95% confidence. Every place is
             treated as seen once, although about half was seen twice or more. The limit is also given with the
             lower 95% limit of p. Nothing is claimed for sizes where that lower limit is under 0.5.
  mix        p averaged over the diameters and depths of the mare pits in the Atlas (interpolated in the grid).
"""
import argparse, collections, csv, json, math, os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from score_known_pits import dist, cp, boot
read = lambda p, e="utf-8": list(csv.DictReader(open(p, encoding=e)))
KNOWN = 18 / (.16 * 37.93e6)                 # known mare pits per km2 of mare, for comparison only


def match(truth, det, base, ok):
    D = collections.defaultdict(list); B = collections.defaultdict(list); T = collections.defaultdict(list); lost = 0
    for d in det: D[d["tile_id"]].append(d)
    for d in base: B[d["tile_id"]].append(d)
    for t in truth:
        if t["det_tile"] in ok: T[t["det_tile"]].append(t)
        else: lost += 1
    out = []
    insp = lambda d: d["class_name"] == "skylight" or min(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < 300
    gap = lambda d, t: dist(float(t["lat"]), float(t["lon"]), float(d["lat"]), float(d["lon"]))
    for k, q in T.items():
        near = collections.defaultdict(list)
        for d in D[k]:
            c = min(((gap(d, t), i) for i, t in enumerate(q)))
            if c[0] <= max(100, float(q[c[1]]["outer_m"])): near[c[1]].append(d)
        for i, t in enumerate(q):
            old = any(gap(d, t) <= max(100, float(t["outer_m"])) for d in B[t["tile_id"]])
            f = lambda ds: max((float(d["confidence"]) for d in ds), default=0.)
            a, b = f(near[i]), f([d for d in near[i] if insp(d)])
            out.append(dict(t, conf_any=a, conf_inspected=b, already_there=int(old), inspected=int(b >= .5), essa_050=int(a >= .5), essa_080=int(a >= .8),
                            classes="+".join(sorted({d["class_name"] for d in near[i]}))))
    return out, lost


def rate(rows, w, metric="inspected"):
    """Band-weighted share, with limits from the effective number of pits."""
    by = collections.defaultdict(list)
    for r in rows: by[str(r["band"])].append(r[metric] if not callable(metric) else metric(r))
    W = sum(w[b] for b in by)
    if not W: return None
    p = sum(w[b] / W * sum(x) / len(x) for b, x in by.items()); n = 1 / sum((w[b] / W) ** 2 / len(x) for b, x in by.items())
    lo, hi = cp(p * n, n); return dict(n=len(rows), p=round(p, 3), lo95=lo, hi95=hi)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("truth", "detections", "scanned", "baseline", "plan-summary", "atlas", "out"): ap.add_argument("--" + x, required=True)
    ap.add_argument("--area-km2", type=float, default=44000); ap.add_argument("--reader-hit", type=float, default=1., help="share of real pits the reader recognises, from the blind test")
    ap.add_argument("--twins"); ap.add_argument("--known-views"); a = ap.parse_args()
    ok = {t["tile_id"] for t in read(a.scanned) if t.get("status", "ok") == "ok"}; det = read(a.detections)
    rows, lost = match(read(a.truth), det, read(a.baseline), ok); os.makedirs(a.out, exist_ok=True)
    with open(a.out + "/per_pit.csv", "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    s = json.load(open(a.plan_summary)); W = {str(k): v for k, v in s["scanned_mare_km2_by_band"].items()}
    R = [r for r in rows if r["set"] == "i4" and not r["already_there"]]; key = lambda r: (float(r["inner_m"]), float(r["ratio"]))
    sizes = sorted({key(r)[0] for r in R}); ratios = sorted({key(r)[1] for r in R}); res = dict(pits_used=len(R), not_scanned=lost, already_there=sum(r["already_there"] for r in rows if r["set"] == "i4"))
    sel = lambda **k: [r for r in R if all(str(r[x]) == str(y) or (x in ("inner_m", "ratio") and float(r[x]) == y) for x, y in k.items())]
    lim = lambda p: None if not p else round(2.996 / (a.area_km2 * p * a.reader_hit) * 1000, 4)     # per 1000 km2
    res["by_size_and_depth"] = []
    for d in sizes:
        for q in ratios:
            c = rate(sel(inner_m=d, ratio=q), W)
            if c: res["by_size_and_depth"].append(dict(inner_m=d, depth_over_diameter=q, **c, supported=bool(c["lo95"] >= .5), limit_per_1000km2=lim(c["p"]), limit_with_low_p=lim(c["lo95"])))
    res["by_size"] = [dict(inner_m=d, **{m: rate(sel(inner_m=d), W, m) for m in ("inspected", "essa_050", "essa_080")}) for d in sizes]
    res["by_size_and_band"] = [dict(inner_m=d, band=b, **rate(sel(inner_m=d, band=b), W)) for d in sizes for b in sorted(W) if sel(inner_m=d, band=b)]
    res["by_threshold"] = [dict(threshold=t, **rate(R, W, lambda r, t=t: int(r["conf_inspected"] >= t))) for t in (.5, .6, .7, .8, .9)]
    res["cut_by_tile_edge"] = {e: rate(sel(cut_by_tile_edge=e), W) for e in (0, 1) if sel(cut_by_tile_edge=e)}
    one = {r["pit"]: r for r in rows if r["set"] == "i1"}; both = [(one[r["pit"]]["inspected"], r["inspected"]) for r in R if r["pit"] in one]
    res["one_pit_per_tile_against_four"] = dict(pits=len(both), found_alone=sum(x for x, _ in both), found_with_three_others=sum(y for _, y in both))
    # population like the known mare pits: interpolate in log size and log depth ratio, clamped to the grid
    grid = {(c["inner_m"], c["depth_over_diameter"]): c["p"] for c in res["by_size_and_depth"]}
    def at(g, D, q):
        def pos(v, ax):
            v = min(max(v, ax[0]), ax[-1]); i = max(j for j in range(len(ax)) if ax[j] <= v); i = min(i, max(len(ax) - 2, 0))
            return (i, 0.) if len(ax) == 1 else (i, math.log(v / ax[i]) / math.log(ax[i + 1] / ax[i]))
        i, u = pos(D, sizes); j, v = pos(q, ratios); G = lambda i, j: g.get((sizes[min(i, len(sizes) - 1)], ratios[min(j, len(ratios) - 1)]), 0.)
        return (1 - u) * (1 - v) * G(i, j) + u * (1 - v) * G(i + 1, j) + (1 - u) * v * G(i, j + 1) + u * v * G(i + 1, j + 1)
    num = lambda v: float(v) if v not in ("", "N/A", None) else None; mix = []
    for r in read(a.atlas, "mac_roman"):
        x = [y for y in (num(r["Inner Max Diam"]), num(r["Inner Min Diam"])) if y]
        if r["Terrain"] == "Mare" and x and num(r["Depth_Num"]): D = sum(x) / len(x); mix.append((r["Name"], D, num(r["Depth_Num"]) / D))
    P = [at(grid, D, q) for _, D, q in mix]; p = sum(P) / len(P); rng = random.Random(20261225)
    tiles = collections.defaultdict(list); [tiles[r["tile_id"]].append(r) for r in R]; T = sorted(tiles); bs = []
    cell = collections.defaultdict(lambda: collections.defaultdict(list))
    for _ in range(300):                          # tiles and Atlas pits drawn again together
        n = collections.defaultdict(lambda: [0, 0])
        for t in rng.choices(T, k=len(T)):
            for r in tiles[t]: c = n[key(r) + (str(r["band"]),)]; c[0] += r["inspected"]; c[1] += 1
        g = {}
        for k in grid:
            v = [(W[b], n[k + (b,)]) for b in W if n[k + (b,)][1]]; g[k] = sum(w * c[0] / c[1] for w, c in v) / sum(w for w, _ in v) if v else 0.
        m = rng.choices(mix, k=len(mix)); bs.append(sum(at(g, D, q) for _, D, q in m) / len(m))
    bs.sort(); lo, hi = bs[int(.025 * len(bs))], bs[int(.975 * len(bs)) - 1]
    res["population_like_known_mare_pits"] = dict(pits_in_atlas=len(mix), p=round(p, 3), lo95=round(lo, 3), hi95=round(hi, 3), limit_per_1000km2=lim(p), limit_with_low_p=lim(lo),
        limit_over_known_density=round(lim(p) / 1000 / KNOWN, 1) if p else None, expected_at_known_density=round(KNOWN * a.area_km2 * p * a.reader_hit, 3), reader_hit=a.reader_hit, area_km2=a.area_km2)
    if a.twins and a.known_views:
        tw, l2 = match(read(a.twins), det, [], ok); real = {(r["pit_id"], r["bin"]): r for r in read(a.known_views)}; g = collections.defaultdict(list)
        for t in tw: g[(t["pit_id"], t["bin"])].append(t["inspected"])
        cmp = [dict(pit_id=k[0], bin=k[1], group=real[k]["group"], real=int(real[k]["inspected"]), twins=sum(v) / len(v)) for k, v in sorted(g.items()) if k in real]
        def pairs(sub):
            by = collections.defaultdict(list); [by[c["pit_id"]].append(c) for c in sub]; m = lambda k: [sum(c[k] for c in q) / len(q) for q in by.values()]
            x, y = m("real"), m("twins"); d = [u - v for u, v in zip(x, y)]
            return dict(pits=len(x), views=len(sub), real=round(sum(x) / len(x), 3), twins=round(sum(y) / len(y), 3), real_minus_twins=round(sum(d) / len(d), 3), boot95=boot(d)) if x else None
        res["twins"] = dict(all=pairs(cmp), low_sun=pairs([c for c in cmp if c["bin"] != "control"]), **{g: pairs([c for c in cmp if c["group"] == g]) for g in ("mare_trained", "mare_not_trained")}, not_scanned=l2, views=cmp)
    json.dump(res, open(a.out + "/result.json", "w"), indent=1); print(json.dumps({k: v for k, v in res.items() if k not in ("by_size_and_depth",)}, indent=0)[:6000])


if __name__ == "__main__": main()
