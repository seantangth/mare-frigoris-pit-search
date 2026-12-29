#!/usr/bin/env python3
"""Offline checks, no ESSA needed. usage: test_injection.py <folder with survey tiles> <release data folder> <atlas csv> <run_essa.py>
Works on whatever survey tiles are in the folder (12 were used on 2026-12-25). The tiles are not part of the release."""
import csv, json, math, os, subprocess, sys, tempfile
import numpy as np, rasterio
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import pitsim as P, inject as J
tiles, data, atlas, essa = sys.argv[1:5]; tmp = tempfile.mkdtemp(); py = sys.executable
run = lambda *c: subprocess.run([py, *map(str, c)], check=True, capture_output=True, text=True).stdout
# 1 shadow length on flat ground behind a straight step: depth x tan(incidence)
z = np.zeros((5, 4000)); z[:, :2500] = -20.; s = P.shadow(z, .25, 25); assert abs(s[2].sum() * .25 - 20 / math.tan(math.radians(25))) < .6
# 2 flat ground stays as it is, deep shadow is dark, sunlit side is on the far side from the sun
p = dict(P.shape(np.random.default_rng(1), 90, 27, .9, 1.4), shadow_frac=.03)
for az in (0, 90, 180, 270, 200):
    q = P.render(p, 62, az); n = q["n"]; assert abs(q["light"][0, 0] - 1) < .01 and q["light"].min() < .01
    r, c = np.nonzero(q["dark"] > .5); a = math.radians(az); assert (c.mean() - n) * math.sin(a) - (r.mean() - n) * math.cos(a) > 5, az
# 3 changing the finished 8-bit tile = changing the I/F image before the 8-bit step
worst = 0; have = J.find(tiles); img = {r["edr_product_id"]: r for r in J.read(data + "/images.csv")}
for t, f in sorted(have.items()):
    T = rasterio.open(f).read(1); im = img[t.split("_r")[0]]; lo, hi = float(im["stretch_low"]), float(im["stretch_high"])
    y, x = 1000, 1000
    if not T[900:1100, 900:1100].all(): continue
    rng = np.random.default_rng(5); I = lo + (T + rng.uniform(-.5, .5, T.shape)) / 255 * (hi - lo); a = T.copy()
    P.inject(a, x, y, p, 62, 200, lo, hi); P.inject(I, x, y, p, 62, 200, lo, hi, as_float=True)
    b = np.clip(np.floor((I - lo) / (hi - lo) * 255 + .5), 0, 255); v = np.abs(a.astype(float) - b)[850:1150, 850:1150]; worst = max(worst, np.percentile(v, 99.9))
assert worst <= 2, worst; print("8-bit against earlier injection: 99.9%% of the pixels differ by at most %.0f grey level(s)" % worst)
low = [(float(r["stretch_low"]), r) for r in img.values() if r["status"] == "ok"]
print("darkest possible shift if the pit had set the minimum of the image: %.1f grey levels" % max(l / (float(r["stretch_high"]) - l) * 255 for l, r in low))
# 4 whole chain with the stand-in detector of run_essa.py
run(H + "/inject.py", "plan", "--data", data, "--out", tmp + "/plan"); pl = J.read(tmp + "/plan/plan.csv"); ids = sorted(have)
one = ["%s_p%d" % (ids[i // 4], i % 4 + 1) for i in range(4 * len(ids))]; mini = []
for k, r in enumerate(pl[::len(pl) // len(one)][:len(one)]):
    t = ids[k // 4]; im = img[t.split("_r")[0]]; mini.append(dict(r, pit=one[k], tile_id=t, image_id=t.split("_r")[0], stretch_low=im["stretch_low"], stretch_high=im["stretch_high"], single=int(k % 4 == 0)))
J.write(tmp + "/mini.csv", mini); print(run(H + "/inject.py", "make", "--plan", tmp + "/mini.csv", "--tiles", tiles, "--out", tmp + "/tiles", "--truth", tmp + "/truth.csv").strip())
subprocess.run([py, essa, "--tiles", tmp + "/tiles", "--out", tmp + "/essa", "--stub-detector", "--no-cutouts"], check=True, capture_output=True)
out = run(H + "/score_injection.py", "--truth", tmp + "/truth.csv", "--detections", tmp + "/essa/detections.csv", "--scanned", tmp + "/essa/tiles.csv", "--baseline", data + "/detections_raw.csv",
          "--plan-summary", tmp + "/plan/plan_summary.json", "--atlas", atlas, "--out", tmp + "/res"); r = json.load(open(tmp + "/res/result.json")); print({k: r[k] for k in ("pits_used", "population_like_known_mare_pits")})
assert r["pits_used"] > 30
print("ok", tmp)
