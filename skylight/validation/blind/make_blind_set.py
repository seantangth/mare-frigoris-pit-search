#!/usr/bin/env python3
"""Picture set for the reader test. Needs numpy, pillow, rasterio, ephem.

  1 choose   make_blind_set.py choose --known-views per_view.csv [per_view_2.csv] --detections detections.csv [...] \
                 --inspection <release>/data/inspection.csv --images <release>/data/images.csv \
                 [--new-detections second_light/detections.csv --frigoris-images extra_images_35.csv --judged pit_class_under_500m_to_inspect.csv] --out blind
             writes items.csv (places only) and KEY_do_not_send.csv (answers, stays with whoever scores)
  2 build    make_blind_set.py build --items blind/items.csv --tiles <folders with tiles, <IMAGE>/*.tif> --out blind/pictures
             cuts the pictures where the tiles are
  3 score    score_readers.py
The page on which the reader ticked the answers is not part of the release.

Choice (fixed seed). Changed on 2026-12-26, before anybody judged a picture: 24 low-sun views of known MARE pits that ESSA
found, one of each pit found at least once and a second one, in other light, of others; up to 28 detections that belong to no known pit,
from the mare images of the known-pit tests; survey detections again, 8 or as many more as are needed for 60 pictures; and
the new skylight-class detections of the second-light images, which nobody has judged: for them the reader's answer is the
verdict and they are left out of the false-alarm rate. Practice: two views of the one mare pit
that ESSA found in no low-sun view, so it is not in the test, and one crater and one boulder of the survey (melt pits look too different to teach anything).
Only views that ESSA found are shown, because the reader only ever sees detections: the hit rate here times the recall of
ESSA is the chance for the whole procedure. Every picture is centred on the DETECTION, pits too; centred on the Atlas place the
pits would sit off centre and give themselves away. The first plan took melt pits and false detections from all images, but 134 of
the 142 found so far lie in fresh craters with melt, where a detection may be a real pit that the Atlas does not list.
"Not a pit" for a detection outside Frigoris means: not in the Atlas. After the judging these places are looked at again.
At the end of the page, outside the test: new pit-class detections under 500 m, 1500 m wide.
Every crop is 480 m wide, at the 1.5 m/px of the survey, with the same grey stretch rule, and turned so that the
sun comes from the upper left: otherwise the direction of the light would tell Mare Frigoris from the low latitudes.
Nobody gets the image name, place, size, ESSA score or the share of real pits."""
import argparse, csv, math, os, random, sys
from collections import defaultdict
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, ".."), os.path.join(H, "..", "injection")]
from score_known_pits import dist
SEED = 20261227; SIDE_M = 480; OUT = 480
read = lambda p: list(csv.DictReader(open(p, encoding="utf-8")))


def write(p, rows):
    os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
    with open(p, "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def choose(a):
    rng = random.Random(SEED); views = [v for p in a.known_views for v in read(p)]; time = {v["edr_product_id"]: v["start_time"] for v in views}
    dets = sorted((d for p in a.detections for d in read(p)), key=lambda d: d["det_id"]); new = [d for p in a.new_detections or [] for d in read(p)]
    small = lambda d: d["class_name"] == "skylight" or min(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < 300
    row = lambda kind, truth, i, t, la, lo, name, wide=SIDE_M: dict(kind=kind, truth=truth, image_id=i, start_time=t, lat=la, lon=lo, wide_m=wide, name=name)
    def pit(kind, v):                                               # centred on the detection that found the pit
        d = min((d for d in dets if d["image_id"] == v["edr_product_id"] and small(d)), key=lambda d: dist(float(v["lat"]), float(v["lon"]), float(d["lat"]), float(d["lon"])))
        return row(kind, "pit", v["edr_product_id"], v["start_time"], d["lat"], d["lon"], v["name"])
    by = defaultdict(list)
    for v in views:
        if v["group"].startswith("mare") and v["bin"] != "control" and v["inspected"] == "1": by[v["pit_id"]].append(v)
    pick = []
    for p in sorted(by): by[p].sort(key=lambda v: v["edr_product_id"]); pick.append(rng.choice(by[p]))
    second = []                                                    # a second view of some pits, in clearly different light
    for v in rng.sample(pick, len(pick)):
        c = [w for w in by[v["pit_id"]] if abs(float(w["incidence_deg"]) - float(v["incidence_deg"])) >= 3]
        if c and len(second) < 24 - len(pick): second.append(rng.choice(c))
    rows = [pit("pit", v) for v in pick + second]
    own = {v["pit_id"] for v in pick}; show = sorted((v for v in views if v["group"].startswith("mare") and v["pit_id"] not in own and (v["inspected"] == "1" or v["bin"] != "control")), key=lambda v: v["bin"])
    rows += [pit("practice", v) if v["inspected"] == "1" else row("practice", "pit", v["edr_product_id"], v["start_time"], v["lat"], v["lon"], v["name"]) for v in show[:2]]
    far = [(float(r["lat"]), float(r["lon"])) for r in read(os.path.join(H, "..", "..", "..", "data", "validation", "pits.csv"))]; q = read(a.inspection); seen = [(float(d["lat"]), float(d["lon"])) for d in q]
    ok = {v["edr_product_id"] for v in views if v["group"].startswith("mare")} - {v["edr_product_id"] for v in views if v["group"].startswith("melt")}
    at = lambda d: (float(d["lat"]), float(d["lon"])); clear = lambda d, m=300: all(dist(*at(d), x, y) > m for x, y in seen)
    f = []
    for d in dets:
        if d["image_id"] in ok and small(d) and min(dist(*at(d), x, y) for x, y in far) > 1000 and clear(d): f.append(d); seen.append(at(d))
    rng.shuffle(f); f = f[:28]; rows += [row("false", "not a pit", d["image_id"], time[d["image_id"]], d["lat"], d["lon"], d["det_id"]) for d in f]
    for p in a.frigoris_images or []: time.update({r["edr_product_id"]: r["start_time"] for r in read(p)})
    old = [at(d) for p in a.judged or [] for d in read(p)]; n = 0
    for d in sorted(new, key=lambda d: d["det_id"]):
        if small(d) and clear(d): n += 1; seen.append(at(d)); rows.append(row("new", "not judged yet", d["image_id"], time[d["image_id"]], d["lat"], d["lon"], d["det_id"]))
        elif d["class_name"] == "pit" and min(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < 500 and max(float(d["bbox_w_m"]), float(d["bbox_h_m"])) < 500 and all(dist(*at(d), x, y) > 300 for x, y in old):
            rows.append(row("large", "not judged yet", d["image_id"], time[d["image_id"]], d["lat"], d["lon"], d["det_id"], 1500))
    st = {r["edr_product_id"]: r["start_time"] for r in read(a.images)}; rng.shuffle(q); m = max(8, 60 - 24 - len(f) - n)
    rows += [row("repeat" if k < m else "practice", "not a pit", d["image_id"], st[d["image_id"]], d["lat"], d["lon"], d["id"]) for k, d in enumerate(q[:m] + [next(d for d in q[m:] if d["final_verdict"] == w) for w in ("impact crater", "boulder")])]
    t = [r for r in rows if r["kind"] not in ("practice", "large")]; rng.shuffle(t); pr = [r for r in rows if r["kind"] == "practice"]; rng.shuffle(pr); big = [r for r in rows if r["kind"] == "large"]
    rows = [dict(item="%s%02d" % (c, k + 1), **r) for c, g in (("P", pr), ("T", t), ("L", big)) for k, r in enumerate(g)]; write(a.out + "/KEY_do_not_send.csv", rows)
    write(a.out + "/items.csv", [{k: r[k] for k in ("item", "image_id", "start_time", "lat", "lon", "wide_m")} for r in rows])       # places only, no answers
    from collections import Counter; print(dict(Counter(r["kind"] for r in rows)), "pits:", len(pick), "false detections used:", len(f), "of 28 wanted")


def crop(tiles, r):
    """wide_m (480 m) around the place, joined over tile edges, sun turned to the upper left."""
    import rasterio, rasterio.warp as w
    from scipy import ndimage as nd
    from inject import sun
    la, lo = float(r["lat"]), float(r["lon"]); best = None
    for p in tiles[r["image_id"]]:
        s = rasterio.open(p); X, Y = w.transform(s.crs.from_string("+proj=longlat +R=1737400 +no_defs"), s.crs, [lo], [la]); c, y = ~s.transform * (X[0], Y[0]); best = best or []
        best.append((s, c, y))
    if not best: return None
    side = float(r.get("wide_m") or SIDE_M); n = int(side / 1.5 * .7072) + 4; canvas = np.zeros((2 * n, 2 * n), np.uint8)          # wide enough for any turn
    for s, c, y in best:
        c0, y0 = int(round(c)) - n, int(round(y)) - n
        if c0 >= s.width or y0 >= s.height or c0 + 2 * n <= 0 or y0 + 2 * n <= 0: continue
        T = s.read(1); a, b = max(c0, 0), max(y0, 0); q = T[b:y0 + 2 * n, a:c0 + 2 * n]; v = canvas[b - y0:b - y0 + q.shape[0], a - c0:a - c0 + q.shape[1]]; v[q > 0] = q[q > 0]
    if canvas[n, n] == 0 and not canvas[n - 40:n + 40, n - 40:n + 40].any(): return None
    az = sun(r["start_time"], la, lo)[1]; turn = math.radians(315 - az)               # clockwise on the picture
    k = np.arange(OUT) * (side / 1.5 / OUT) - side / 3; x, y = np.meshgrid(k, k); u = x * math.cos(turn) + y * math.sin(turn); v = -x * math.sin(turn) + y * math.cos(turn)
    o = nd.map_coordinates(canvas.astype(float), [v + n, u + n], order=3, mode="constant"); hole = nd.map_coordinates((canvas > 0).astype(float), [v + n, u + n], order=1) < .5
    good = o[~hole]; lo_, hi_ = np.percentile(good, .3), np.percentile(good, 99.7); o = np.clip((o - lo_) / max(hi_ - lo_, 1), 0, 1) ** .85 * 245 + 5; o[hole] = 0
    return o.astype(np.uint8)


def dial(im, R, az):
    """Sun disc in the corner, the same drawing as on the earlier review sheets."""
    from PIL import ImageDraw
    d = ImageDraw.Draw(im); c = R + 8; Y = (255, 214, 10); d.ellipse([8, 8, 8 + 2 * R, 8 + 2 * R], fill=(20, 20, 20), outline="white", width=2)
    x, y = math.sin(math.radians(az)), -math.cos(math.radians(az)); r = R * .2; s = (c + x * R * .6, c + y * R * .6); d.ellipse([s[0] - r, s[1] - r, s[0] + r, s[1] + r], fill=Y)
    b = (c - x * R * .45, c - y * R * .45); d.line([(c + x * R * .25, c + y * R * .25), b], fill=Y, width=4); e = (c - x * R * .85, c - y * R * .85); w = R * .22
    d.polygon([e, (b[0] - y * w, b[1] + x * w), (b[0] + y * w, b[1] - x * w)], fill=Y)


def build(a):
    from PIL import Image
    tiles = defaultdict(list)
    for root in a.tiles:
        for d, _, fs in os.walk(root):
            for f in fs:
                if f.lower().endswith(".tif"): tiles[f.split("_r")[0]].append(os.path.join(d, f))
    lost = []; n = 0; os.makedirs(a.out, exist_ok=True)
    for r in read(a.items):
        c = crop(tiles, r)
        if c is None: lost.append(r["item"]); continue
        im = Image.fromarray(c).convert("RGB"); n += 1             # the picture, and the same one turned by 180 degrees
        for k, t in (("a", 0), ("b", 1)): q = im.rotate(180 * t); dial(q, 34, 315 - 180 * t); q.save(f"{a.out}/{r['item']}{k}.webp", quality=92)
    print(dict(pictures=n, no_picture=lost))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); s = ap.add_subparsers(dest="cmd", required=True)
    p = s.add_parser("choose"); [p.add_argument("--" + x, required=True) for x in ("inspection", "images", "out")]; [p.add_argument("--" + x, required=True, nargs="+") for x in ("known-views", "detections")]; [p.add_argument("--" + x, nargs="+") for x in ("frigoris-images", "new-detections", "judged")]
    p = s.add_parser("build"); p.add_argument("--items", required=True); p.add_argument("--tiles", nargs="+", required=True); p.add_argument("--out", required=True)
    a = ap.parse_args(); globals()[a.cmd](a)
