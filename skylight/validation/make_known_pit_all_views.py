#!/usr/bin/env python3
"""Second list for the known-pit test: more light conditions for the same 17 mare pits.

Written on 2026-12-25 before any result of the first test was seen. The first list and its result stay as they
are and remain the main number; this one answers how recall changes with incidence, and with which certainty.
  * same image criteria, same exclusion of ESSA training images, same 0.3 km margin as the first list;
  * images of the first list are left out, so nothing is run twice;
  * per pit up to 4 more images in each low-sun bin and up to 4 more at 30-50 deg, drawn at random, fixed seed.
The number of pits stays 17. More views per pit remove the luck of a single image, not the luck of which pits exist.

  python3 make_known_pit_all_views.py --workdir footprints \
      --essa-train training_images.csv --first known_pit_list --out known_pit_list_2
Score: give the files of both rounds to score_known_pits.py; read "mare_all" at low1, low2, low3 and control."""
import argparse, collections, csv, glob, hashlib, json, os, random, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]
import make_frigoris_image_list as m
from make_known_pit_image_list import BINS, MARGIN_KM, PITS, base_id, edge_margin_km, load_targets
SEED, PER_BIN = 20261226, 4


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("workdir", "essa-train", "first", "out"): ap.add_argument("--" + x, required=True)
    a = ap.parse_args(); a.workdir = os.path.expanduser(a.workdir)
    train = set(re.findall(r"M\d{6,}[LR]", open(os.path.expanduser(a.essa_train), encoding="utf-8", errors="replace").read().upper()))
    if len(train) < 50: sys.exit("ESSA training list not read: stop")
    first = {r["edr_product_id"] for r in csv.DictReader(open(a.first + "/known_pit_views.csv", encoding="utf-8"))}
    pits = [p for p in load_targets(PITS) if p["group"].startswith("mare")]
    stats = collections.Counter(); views = collections.defaultdict(list); seen = set()
    for z in sorted(glob.glob(os.path.join(a.workdir, "NAC_[EN][QP]_*.ZIP"))):
        for row in m.read_footprint_zip(z, (-90., 90., -180., 180.), stats):
            res, inc, emi = (m.to_float(row[k]) for k in ("resolution_m", "incidence_deg", "emission_deg")); pid = base_id(row["product_id"])
            if None in (res, inc, emi) or not (0 < res < 1.5 and 30 <= inc < 70 and emi < 5) or not pid or pid in seen: continue
            seen.add(pid); hull = m.convex_hull([(float(row[k + "_lon"]), float(row[k + "_lat"])) for k in ("ul", "ur", "lr", "ll")])
            if len(hull) < 3 or pid in train: continue
            for p in pits:
                if min(h[1] for h in hull) < p["lat"] < max(h[1] for h in hull) and edge_margin_km((p["lon"], p["lat"]), hull) >= MARGIN_KM:
                    edr, url = m.edr_from_cdr(row["product_id"], row["file_spec"])
                    if url and edr not in first:
                        views[p["pit_id"]].append(dict(edr_product_id=edr, edr_url=url, resolution_m=res, incidence_deg=inc, emission_deg=emi, start_time=row["start_time"],
                            lines=row["image_lines"], samples=row["line_samples"], est_bytes=int(1e6 * m.edr_megabytes(m.to_float(row["image_lines"]) or 0, m.to_float(row["line_samples"]) or 0))))
    rng = random.Random(SEED); rows = []
    for p in sorted(pits, key=lambda q: q["pit_id"]):
        for b, lo, hi in BINS:
            c = sorted((v for v in views[p["pit_id"]] if lo <= v["incidence_deg"] < hi), key=lambda v: v["edr_product_id"])
            rows += [dict(p, bin=b, n_available=len(c), **v) for v in rng.sample(c, min(PER_BIN, len(c)))]
    if not rows: sys.exit("no further image found")
    os.makedirs(a.out, exist_ok=True); path = a.out + "/known_pit_views.csv"; im = {r["edr_product_id"]: r for r in rows}
    with open(path, "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with open(a.out + "/known_pit_images.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["edr_product_id", "edr_url", "est_bytes", "resolution_m", "incidence_deg", "emission_deg", "start_time"], extrasaction="ignore"); w.writeheader(); w.writerows(im[i] for i in sorted(im))
    s = dict(seed=SEED, images=len(im), views=len(rows), pits=len({r["pit_id"] for r in rows}), views_by_bin=dict(collections.Counter(r["bin"] for r in rows)),
             views_per_pit=dict(collections.Counter(r["pit_id"] for r in rows)), download_gb=round(sum(int(r["est_bytes"]) for r in im.values()) / 1e9, 1), sha256_views=hashlib.sha256(open(path, "rb").read()).hexdigest())
    json.dump(s, open(a.out + "/summary.json", "w"), indent=1); print(json.dumps(s, indent=1))


if __name__ == "__main__": main()
