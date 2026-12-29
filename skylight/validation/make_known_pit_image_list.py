#!/usr/bin/env python3
"""Choose NAC images of KNOWN pits taken under Mare-Frigoris-like light (recall test).

Rules are fixed here, before any detection is run, so the list cannot be tuned to the result:
  * image criteria of the survey: < 1.5 m/px, emission < 5 deg, incidence < 70 deg;
  * for each mare pit one image in each low-sun bin (terciles of the 253 Frigoris images) and one
    higher-sun control (30-50 deg) of the same pit, drawn at random with a fixed seed;
  * impact-melt pits >= 40 m with no ESSA training image: per host crater the image that holds most
    of them at 53-70 deg, plus one control;
  * images listed in ESSA's training_images.csv are never used;
  * the pit must lie >= 0.3 km inside the footprint.
Standard library only. Reads the LROC NAC footprint zips (make_frigoris_image_list.py --download gets them) and
training_images.csv from the ESSA Zenodo record; downloads nothing.

  python3 make_known_pit_image_list.py --workdir footprints \
      --essa-train training_images.csv --out known_pit_list
"""
import argparse, collections, csv, glob, hashlib, json, math, os, random, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]
PITS = os.path.join(HERE, "..", "..", "data", "validation", "pits.csv")
import make_frigoris_image_list as m

SEED = 20261225
BINS = [("low1", 53.0, 57.5), ("low2", 57.5, 63.0), ("low3", 63.0, 70.0), ("control", 30.0, 50.0)]
MARGIN_KM = 0.3
MELT_MIN_M = 40.0
MAX_MELT_HOSTS = 13


def base_id(t):
    g = re.search(r"M\d{6,}[LR]", t.upper())
    return g.group(0) if g else ""


def edge_margin_km(pt, hull):
    """Distance in km from pt to the nearest edge of a counter-clockwise hull; < 0 = outside."""
    kx = m.KM_PER_DEG * math.cos(math.radians(pt[1])); ky = m.KM_PER_DEG
    best = 1e9
    for i in range(len(hull)):
        x1, y1 = (hull[i][0] - pt[0]) * kx, (hull[i][1] - pt[1]) * ky
        x2, y2 = (hull[(i + 1) % len(hull)][0] - pt[0]) * kx, (hull[(i + 1) % len(hull)][1] - pt[1]) * ky
        L = math.hypot(x2 - x1, y2 - y1)
        if L:
            best = min(best, (x1 * y2 - x2 * y1) / L)
    return best


def load_targets(path):
    out = []
    for r in csv.DictReader(open(path, newline="", encoding="utf-8")):
        size = float(r["size_m"] or 0)
        if r["terrain"] == "mare" and size >= 30:
            g = "mare_not_trained" if r["essa_use"] in ("test", "found_by_essa") else "mare_trained"
        elif r["terrain"] == "impact_melt" and size >= MELT_MIN_M and r["essa_train_image"] == "0":
            g = "melt_not_trained"
        else:
            continue
        out.append(dict(pit_id=r["pit_id"], name=r["name"], group=g, host=r["host_feature"],
                        lat=float(r["lat"]), lon=float(r["lon"]), size_m=size))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", required=True); ap.add_argument("--essa-train", required=True)
    ap.add_argument("--pits", default=PITS); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    train = {x for x in re.findall(r"M\d{6,}[LR]", open(os.path.expanduser(a.essa_train), encoding="utf-8", errors="replace").read().upper())}
    if len(train) < 50:
        sys.exit("only %d NAC ids read from the ESSA training list (83 expected): stop" % len(train))
    pits = load_targets(a.pits)
    zips = sorted(glob.glob(os.path.join(os.path.expanduser(a.workdir), "NAC_[EN][QP]_*.ZIP")))
    if not zips:
        sys.exit("no NAC footprint zips in " + a.workdir)
    stats = collections.Counter(); views = collections.defaultdict(list); seen = set()
    for z in zips:
        print("reading", os.path.basename(z), flush=True)
        for row in m.read_footprint_zip(z, (-90.0, 90.0, -180.0, 180.0), stats):
            res, inc, emi = (m.to_float(row[k]) for k in ("resolution_m", "incidence_deg", "emission_deg"))
            if None in (res, inc, emi) or not (0 < res < 1.5 and 30 <= inc < 70 and emi < 5):
                continue
            pid = base_id(row["product_id"])
            if not pid or pid in seen:
                continue
            seen.add(pid)
            hull = m.convex_hull([(float(row[k + "_lon"]), float(row[k + "_lat"])) for k in ("ul", "ur", "lr", "ll")])
            if len(hull) < 3:
                continue
            y0, y1 = min(p[1] for p in hull), max(p[1] for p in hull)
            for p in pits:
                if y0 < p["lat"] < y1 and edge_margin_km((p["lon"], p["lat"]), hull) >= MARGIN_KM:
                    if pid in train:
                        stats["excluded_essa_training"] += 1; continue
                    edr, url = m.edr_from_cdr(row["product_id"], row["file_spec"])
                    if not url:
                        stats["no_edr_url"] += 1; continue
                    views[p["pit_id"]].append(dict(edr_product_id=edr, edr_url=url, resolution_m=res, incidence_deg=inc,
                                                   emission_deg=emi, start_time=row["start_time"], lines=row["image_lines"], samples=row["line_samples"],
                                                   est_bytes=int(1e6 * m.edr_megabytes(m.to_float(row["image_lines"]) or 0, m.to_float(row["line_samples"]) or 0))))
    rng = random.Random(SEED); rows = []; missing = []
    for p in sorted((q for q in pits if q["group"] != "melt_not_trained"), key=lambda q: q["pit_id"]):
        for b, lo, hi in BINS:
            c = sorted((v for v in views[p["pit_id"]] if lo <= v["incidence_deg"] < hi), key=lambda v: v["edr_product_id"])
            if c:
                rows.append(dict(p, bin=b, n_available=len(c), **rng.choice(c)))
            else:
                missing.append((p["name"], b))
    hosts = collections.defaultdict(list)
    for p in pits:
        if p["group"] == "melt_not_trained":
            hosts[p["host"]].append(p)
    for h in sorted(hosts, key=lambda h: (-len(hosts[h]), h))[:MAX_MELT_HOSTS]:
        for b, lo, hi in (("low", 53.0, 70.0), ("control", 30.0, 50.0)):
            cover = collections.defaultdict(list)
            for p in hosts[h]:
                for v in views[p["pit_id"]]:
                    if lo <= v["incidence_deg"] < hi:
                        cover[v["edr_product_id"]].append((p, v))
            if not cover:
                missing.append((h, b)); continue
            top = max(len(x) for x in cover.values())
            best = rng.choice(sorted(k for k in cover if len(cover[k]) == top))
            rows += [dict(p, bin=b, n_available=len(cover), **v) for p, v in cover[best]]
    os.makedirs(a.out, exist_ok=True)
    if not rows:
        sys.exit("no usable image found")
    path = os.path.join(a.out, "known_pit_views.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    im = {r["edr_product_id"]: r for r in rows}
    ip = os.path.join(a.out, "known_pit_images.csv")
    with open(ip, "w", newline="") as fh:
        k = ["edr_product_id", "edr_url", "est_bytes", "resolution_m", "incidence_deg", "emission_deg", "start_time"]
        w = csv.DictWriter(fh, fieldnames=k, extrasaction="ignore"); w.writeheader(); w.writerows(im[i] for i in sorted(im))
    s = dict(seed=SEED, images=len(im), views=len(rows), records_read=stats["records_read"],
             pits_by_group={g: len({r["pit_id"] for r in rows if r["group"] == g}) for g in sorted({r["group"] for r in rows})},
             views_by_bin=dict(collections.Counter(r["group"] + ":" + r["bin"] for r in rows)),
             excluded_essa_training=stats["excluded_essa_training"], no_edr_url=stats["no_edr_url"], missing=missing,
             download_gb=round(sum(m.edr_megabytes(m.to_float(r["lines"]) or 0, m.to_float(r["samples"]) or 0) for r in im.values()) / 1e3, 1),
             sha256_views=hashlib.sha256(open(path, "rb").read()).hexdigest())
    json.dump(s, open(os.path.join(a.out, "summary.json"), "w"), indent=1, ensure_ascii=False)
    print(json.dumps(s, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
