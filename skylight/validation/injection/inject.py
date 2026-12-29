#!/usr/bin/env python3
"""Injection of synthetic pits into the finished 8-bit survey tiles. Needs numpy, scipy, rasterio, ephem.

  plan   decide which tiles get which pits. Free, no images needed. Fixed seed, so the plan can be saved first.
         inject.py plan --data <release data folder> [--mare-zip LROC_GLOBAL_MARE_180.ZIP] --out plan
  make   write the changed tiles for a plan and truth.csv with every pit that was really put in
         inject.py make --plan plan/plan.csv --tiles <survey tiles> --out <job>/tiles --truth truth.csv
  twins  realism check: next to every known pit of the known-pit test, in the same tile, three synthetic pits
         with the diameters and depth that the Lunar Pit Atlas gives for that pit
         inject.py twins --views known_pit_views.csv --atlas LUNAR_PIT_LOCATIONS.CSV --products <json folder>
                         --tiles <known-pit tiles> --out <job>/tiles --truth twins.csv
Then run_essa.py on <job>/tiles with its defaults, and score_injection.py.

Only mare is used: tiles whose centre lies in 52-55N 25-31E (all mare) and, with --mare-zip, tiles of 50-60N
11-25E whose centre is inside the LROC mare boundary. Without the file the plan covers the eastern box only."""
import argparse, bisect, csv, glob, json, math, os, random, sys
from collections import defaultdict
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, "..", "..")]
import pitsim

SEED = 20261225
INNER_M = [15, 25, 40, 60, 90, 130, 180]       # inner diameter; known mare pits: 11 to 175 m
RATIO = [.15, .3, .6, 1.]                      # depth / inner diameter; known mare pits: 0.17 to 1.2
BANDS = [(50, 58), (58, 63), (63, 70.01)]      # incidence, about a third of the survey each
PER_TILE = 4; GAP_M = 150
read = lambda p, enc="utf-8": list(csv.DictReader(open(p, encoding=enc)))


def write(path, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def sun(t, lat, lon):
    """Incidence and sun azimuth (degrees from north, clockwise) at a place, from the image time."""
    import ephem
    m = ephem.Moon(); m.compute(ephem.Date(t[:19].replace("-", "/").replace("T", " "))); d = float(m.subsolar_lat)
    p = math.radians(lat); h = math.radians(lon) - (math.pi / 2 - float(m.colong))
    return (math.degrees(math.acos(math.sin(p) * math.sin(d) + math.cos(p) * math.cos(d) * math.cos(h))),
            math.degrees(math.atan2(-math.cos(d) * math.sin(h), math.sin(d) * math.cos(p) - math.cos(d) * math.sin(p) * math.cos(h))) % 360)


def plan(a):
    img = {r["edr_product_id"]: r for r in read(a.data + "/images.csv") if r["status"] == "ok"}; edges = None
    if a.mare_zip:
        import make_frigoris_image_list as m
        edges = m.load_mare_edges(a.mare_zip, (49, 61))
    def mare(la, lo):
        if 52 <= la <= 55 and 25 <= lo <= 31: return True
        if not edges or not (50 <= la <= 60 and 11 <= lo < 25): return False
        xs = sorted(x1 + (la - y1) * (x2 - x1) / (y2 - y1) for x1, y1, x2, y2 in edges if (y1 > la) != (y2 > la))
        return bool((len(xs) - bisect.bisect_right(xs, lo)) % 2)
    pool = defaultdict(list); area = defaultdict(float)
    for t in read(a.data + "/tiles_scanned.csv"):
        la = (float(t["lat_min"]) + float(t["lat_max"])) / 2; lo = (float(t["lon_min"]) + float(t["lon_max"])) / 2
        if t["status"] != "ok" or t["image_id"] not in img or not mare(la, lo): continue
        i = float(img[t["image_id"]]["incidence_deg"]); b = next(k for k, (x, y) in enumerate(BANDS) if x <= i < y)
        v = float(t["valid_frac"]); area[b] += v * (2048 * float(t["m_per_px"]) / 1000) ** 2
        pool[b].append((t["tile_id"], t["image_id"], la, lo, v, float(t["m_per_px"])))
    rng = random.Random(SEED); rows = []; cells = [(d, r) for d in INNER_M for r in RATIO]
    for b in sorted(pool):
        need = [c for _ in range(math.ceil(a.per_cell / 1)) for c in rng.sample(cells, len(cells))]
        n = math.ceil(len(need) / PER_TILE); q = sorted(pool[b])
        # tiles drawn with a chance that follows their valid area, no tile twice
        q = sorted(q, key=lambda t: -rng.random() ** (1 / max(t[4], 1e-3)))[:n]
        for k, t in enumerate(q):
            im = img[t[1]]; inc, az = sun(im["start_time"], t[2], t[3])
            for j, (d, r) in enumerate(need[k * PER_TILE:(k + 1) * PER_TILE]):
                rows.append(dict(pit=f"{t[0]}_p{j + 1}", tile_id=t[0], image_id=t[1], band=b, incidence_deg=round(inc, 2), sun_az=round(az, 1),
                                 inner_m=d, ratio=r, depth_m=round(d * r, 1), m_per_px=t[5], stretch_low=im["stretch_low"],
                                 stretch_high=im["stretch_high"], single=int(k < a.single_tiles and j == 0), seed=rng.randrange(2 ** 31)))
    write(a.out + "/plan.csv", rows)
    s = dict(pits=len(rows), tiles=len({r["tile_id"] for r in rows}), tiles_with_one_pit=sum(r["single"] for r in rows),
             images=len({r["image_id"] for r in rows}), western_mare_used=bool(edges), bands=BANDS,
             scanned_mare_km2_by_band={b: round(area[b], 1) for b in sorted(area)})
    json.dump(s, open(a.out + "/plan_summary.json", "w"), indent=1); print(json.dumps(s))


def find(root):
    out = {}
    for d, _, fs in os.walk(root):
        for f in fs:
            if f.lower().endswith(".tif"): out[f[:-4]] = os.path.join(d, f)
    return out


def place(rng, tile, sizes, mpp, taken):
    """Random centres on valid pixels, edges included, apart from each other and from places in taken."""
    H, W = tile.shape; got = []
    for s in sizes:
        for _ in range(400):
            x, y = rng.uniform(0, W - 1), rng.uniform(0, H - 1)
            if tile[int(round(y)), int(round(x))] and all(math.hypot(x - u, y - v) * mpp > (s + w) / 2 + GAP_M for u, v, w in taken + [g for g in got if g]):
                got.append((x, y, s)); break
        else: got.append(None)
    return got


def save(src, arr, path):
    import rasterio
    os.makedirs(os.path.dirname(path), exist_ok=True); pr = src.profile.copy(); pr.update(compress="deflate")
    with rasterio.open(path, "w", **pr) as d: d.write(arr, 1)


def put(tile, r, xy, p, lo, hi, mpp, seed):
    i = pitsim.inject(tile, xy[0], xy[1], p, r["incidence_deg"], r["sun_az"], lo, hi, mpp, seed)
    return dict(px=round(xy[0], 1), py=round(xy[1], 1), **{k: (round(v, 3) if isinstance(v, float) else v) for k, v in p.items() if k not in ("inner_m", "depth_m")}, **i)


def lonlat(src, x, y):
    import rasterio.warp as w
    X, Y = src.transform * (x + .5, y + .5); lo, la = w.transform(src.crs, src.crs.from_string("+proj=longlat +R=1737400 +no_defs"), [X], [Y])
    return round((lo[0] + 180) % 360 - 180, 6), round(la[0], 6)


def one_tile(job):
    import rasterio
    q, path, out = job; tid = q[0]["tile_id"]; src = rasterio.open(path); T = src.read(1); mpp = float(q[0]["m_per_px"]); ps = []; truth = []
    for r in q:
        for k in ("incidence_deg", "sun_az", "inner_m", "depth_m", "stretch_low", "stretch_high"): r[k] = float(r[k])
        ps.append(pitsim.shape(np.random.default_rng(int(r["seed"])), r["inner_m"], r["depth_m"]))
    at = place(random.Random(int(q[0]["seed"])), T, [p["inner_m"] * p["funnel_ratio"] for p in ps], mpp, [])
    for kind, use in (("i4", range(len(q))), ("i1", [0] if q[0]["single"] == "1" else [])):
        new = T.copy(); n = 0
        for j in use:
            if at[j] is None: continue
            r = q[j]; i = put(new, r, at[j], ps[j], r["stretch_low"], r["stretch_high"], mpp, int(r["seed"])); lo, la = lonlat(src, *at[j][:2]); n += 1
            truth.append(dict(r, set=kind, det_tile=f"{tid}_{kind}", lon=lo, lat=la, **i))
        if n: save(src, new, f"{out}/{r['image_id']}/{tid}_{kind}.tif")
    return truth


def make(a):
    import multiprocessing
    have = find(a.tiles); by = defaultdict(list)
    for r in read(a.plan): by[r["tile_id"]].append(r)
    gone = sorted(t for t in by if t not in have); jobs = [(by[t], have[t], a.out) for t in sorted(by) if t in have]
    print(json.dumps(dict(tiles=len(jobs), tiles_missing=len(gone)))); print("missing:", gone[:20], flush=True)
    if len(gone) > .05 * len(by): sys.exit("more than 5% of the planned tiles are missing: stop, do not start the detection")
    with multiprocessing.Pool() as pool: truth = [t for q in pool.imap(one_tile, jobs, chunksize=4) for t in q]
    write(a.truth, truth); print("pits written:", len(truth))


def twins(a):
    import rasterio
    num = lambda v: float(v) if v not in ("", "N/A", None) else None
    A = {r["Name"]: r for r in read(a.atlas, "mac_roman")}; tiles = defaultdict(list); truth = []; skip = []
    for t, p in find(a.tiles).items(): tiles[t.split("_r")[0]].append((t, p))
    for v in read(a.views):
        k = A.get(v["name"])
        if not v["group"].startswith("mare"): continue
        if not k or not num(k["Depth_Num"]): skip.append((v["name"], "no depth in the Atlas")); continue
        inner = [x for x in (num(k["Inner Max Diam"]), num(k["Inner Min Diam"])) if x]; fun = [x for x in (num(k["Funnel Max Diam"]), num(k["Funnel Min Diam"])) if x]
        D = sum(inner) / len(inner); f = max(1.05, sum(fun) / len(fun) / D) if fun else 1.1; q = min(inner) / max(inner) if len(inner) == 2 else None
        pr = glob.glob(f"{a.products}/**/{v['edr_product_id']}.json", recursive=True)
        if not pr: skip.append((v["name"], v["edr_product_id"], "no record")); continue
        st = json.load(open(pr[0]))["cube_stats"]; lat, lon = float(v["lat"]), float(v["lon"]); hit = None
        for t, p in sorted(tiles[v["edr_product_id"]]):
            src = rasterio.open(p); import rasterio.warp as w
            X, Y = w.transform(src.crs.from_string("+proj=longlat +R=1737400 +no_defs"), src.crs, [lon], [lat]); c, r = ~src.transform * (X[0], Y[0])
            if 0 <= c < src.width and 0 <= r < src.height: hit = (t, src, c, r); break
        if not hit: skip.append((v["name"], v["edr_product_id"], "no tile")); continue
        t, src, c, r0 = hit; T = src.read(1); inc, az = sun(v["start_time"], lat, lon); rng = np.random.default_rng([SEED, len(truth)])
        # ground size of a pixel, east-west and north-south, at this place
        x2, y2 = lonlat(src, c + 50, r0 + 50); x1, y1 = lonlat(src, c, r0); g = math.radians(1737400) / 50
        mpp = (abs(x2 - x1) * math.cos(math.radians(lat)) * g + abs(y2 - y1) * g) / 2
        ps = [pitsim.shape(rng, D, num(k["Depth_Num"]), q, f) for _ in range(3)]
        at = place(random.Random(SEED + len(truth)), T, [D * f] * 3, mpp, [(c, r0, max(D * f, 150))]); new = T.copy()
        for j, (p, xy) in enumerate(zip(ps, at)):
            if xy is None: continue
            row = dict(pit=f"{v['pit_id']}_{v['bin']}_t{j + 1}", tile_id=t, image_id=v["edr_product_id"], pit_id=v["pit_id"], bin=v["bin"], incidence_deg=round(inc, 2),
                       sun_az=round(az, 1), inner_m=D, depth_m=num(k["Depth_Num"]))
            i = put(new, row, xy, p, st["Minimum"], st["Maximum"], mpp, j); lo, la = lonlat(src, *xy[:2]); truth.append(dict(row, set="twin", det_tile=t + "_tw", lon=lo, lat=la, **i))
        save(src, new, f"{a.out}/{v['edr_product_id']}/{t}_tw.tif")
    if truth: write(a.truth, truth)
    print(json.dumps(dict(twins=len(truth), known_pits=len({t["pit_id"] for t in truth})))); print("left out:", skip)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); s = ap.add_subparsers(dest="cmd", required=True)
    p = s.add_parser("plan"); p.add_argument("--data", required=True); p.add_argument("--mare-zip"); p.add_argument("--out", required=True)
    p.add_argument("--per-cell", type=int, default=95, help="pits per size, depth and incidence band"); p.add_argument("--single-tiles", type=int, default=100, help="tiles per band also run with one pit only")
    p = s.add_parser("make"); [p.add_argument("--" + x, required=True) for x in ("plan", "tiles", "out", "truth")]
    p = s.add_parser("twins"); [p.add_argument("--" + x, required=True) for x in ("views", "atlas", "products", "tiles", "out", "truth")]
    a = ap.parse_args(); globals()[a.cmd](a)
