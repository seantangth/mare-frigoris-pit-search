#!/usr/bin/env python3
"""Choose the images of the projection test. Fixed on 2026-12-28, before any unprojected image was made.

  python3 choose_images.py --release <folder of mare-frigoris-pit-search> --out lists

Frigoris, 50 images: from the 253 survey images, in random order (fixed seed), take an image if it shares at most 10% of its
ground with every image taken before, until each incidence band has its share. The bands are the thirds of the 253
images, so the sample has the survey's mix of light. The number of detections is not looked at.
Known pits: every image of the first known-pit round that shows a mare pit at low sun (53-70 deg): the views of the survey's
main recall number, nothing left out.
Trial: the first two Frigoris images of the random order, the first known-pit image with the finest and the one with the
coarsest pixels in which the survey found the pit. The trial images count in the result; they are not run twice.
Batches for the jobs hold about the same number of images; big files are spread.
"""
import argparse, collections, csv, json, math, os, random

SEED, N, SHARE = 20261228, 50, 0.10


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def ground(tiles):
    """Image -> set of small cells (0.02 x 0.04 deg) that it shows."""
    cells = collections.defaultdict(set)
    for t in tiles:
        if float(t["valid_frac"]) < 0.3: continue
        a, b, c, d = (float(t[k]) for k in ("lat_min", "lat_max", "lon_min", "lon_max"))
        for y in range(math.ceil(a / .02), math.ceil(b / .02)):
            for x in range(math.ceil(c / .04), math.ceil(d / .04)): cells[t["image_id"]].add((y, x))
    return cells


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--batches", type=int, default=4); a = ap.parse_args()
    D = os.path.join(a.release, "data")
    im = {r["edr_product_id"]: r for r in rows(os.path.join(D, "images.csv")) if r["status"] == "ok"}
    cells = ground(rows(os.path.join(D, "tiles_scanned.csv")))
    inc = sorted(float(r["incidence_deg"]) for r in im.values())
    cuts = [inc[len(inc) // 3], inc[2 * len(inc) // 3]]
    band = lambda i: sum(float(im[i]["incidence_deg"]) >= c for c in cuts)
    want = {b: round(N * k / 3) - round(N * (k - 1) / 3) for b, k in ((0, 1), (1, 2), (2, 3))}
    order = sorted(im); random.Random(SEED).shuffle(order)
    taken, have = [], collections.Counter()
    for i in order:
        if have[band(i)] < want[band(i)] and all(len(cells[i] & cells[j]) <= SHARE * min(len(cells[i]), len(cells[j])) for j in taken):
            taken.append(i); have[band(i)] += 1
    assert len(taken) == N, (len(taken), have)
    views = [v for v in rows(os.path.join(D, "validation/known_pits/round1/views.csv")) if v["group"].startswith("mare") and v["bin"] != "control"]
    pit = {}
    for v in views: pit.setdefault(v["edr_product_id"], v)
    found = sorted({v["edr_product_id"] for v in views if v["inspected"] == "1"}, key=lambda i: (float(pit[i]["resolution_m"]), i))
    trial = taken[:2] + [found[0], found[-1]]
    assert not set(taken) & set(pit)
    out = []
    for i in taken:
        r = im[i]
        out.append(dict(edr_product_id=i, edr_url=r["edr_url"], est_bytes=int(r["image_lines"]) * int(r["line_samples"]), set="frigoris",
                        incidence_deg=r["incidence_deg"], resolution_m=r["resolution_m"], survey_tiles=r["tiles_scanned"], band=band(i)))
    n_tiles = collections.Counter(t["image_id"] for t in rows(os.path.join(D, "validation/known_pits/round1/tiles.csv")))
    for i, v in pit.items():
        out.append(dict(edr_product_id=i, edr_url=v["edr_url"], est_bytes=v["est_bytes"], set="known_pit", incidence_deg=v["incidence_deg"],
                        resolution_m=v["resolution_m"], survey_tiles=n_tiles[i], band=""))
    rest = sorted((r for r in out if r["edr_product_id"] not in trial), key=lambda r: (-int(r["est_bytes"]), -float(r["resolution_m"]), r["edr_product_id"]))
    for k, r in enumerate(rest):
        q, m = divmod(k, a.batches); r["batch"] = "batch%d" % (1 + (m if q % 2 == 0 else a.batches - 1 - m))
    for r in out: r.setdefault("batch", "trial")
    os.makedirs(a.out, exist_ok=True)
    def save(name, sub):
        with open(os.path.join(a.out, name + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0]), lineterminator="\n"); w.writeheader(); w.writerows(sub)
    save("images_all", out)
    for b in ["trial"] + ["batch%d" % (k + 1) for k in range(a.batches)]: save(b, [r for r in out if r["batch"] == b])
    det = collections.Counter(d["image_id"] for d in rows(os.path.join(D, "detections_raw.csv")))
    s = dict(seed=SEED, frigoris=len(taken), incidence_cuts=cuts, per_band=dict(have), frigoris_survey_detections=sum(det[i] for i in taken),
             frigoris_area_km2=round(sum(float(im[i]["valid_km2"]) for i in taken)), known_pit_images=len(pit), known_pit_views=len(views),
             known_pits=len({v["pit_id"] for v in views}), views_found_in_survey=sum(v["inspected"] == "1" for v in views), trial=trial,
             batches=dict(collections.Counter(r["batch"] for r in out)), gb_to_download=round(sum(int(r["est_bytes"]) for r in out) / 1e9, 1))
    json.dump(s, open(os.path.join(a.out, "summary.json"), "w"), indent=1); print(json.dumps(s, indent=1))


if __name__ == "__main__":
    main()
