#!/usr/bin/env python3
"""Image list for the western search area: the mare inside 50-60N, 11-25E.

Uses the functions of skylight/make_frigoris_image_list.py unchanged (footprint cache, ESSA image
criteria, overlap rule, mare boundary, pit atlas, EDR address rule, lazy greedy cover) and adds
only what a single box cannot do:

  * the target is the MARE inside the range, not a rectangle: sample points 0.05 deg in latitude
    by 0.1 deg in longitude (the spacing of the 60 x 60 grid on the 3 x 6 deg east box) that fall
    inside a polygon of the LROC mare boundary file;
  * the range is worked through in longitude bands from --east going west. Each band is covered
    on its own, after removing the points already covered by the images that were run before
    (--done) and by the images chosen for the bands east of it. So when the bands 1..n are done,
    the mare in them is covered, whatever happens to the bands after;
  * it stops at the last whole band that keeps the number of new images at or under --max-new;
  * the bands are grouped, in order, into lists for one preprocessing job each (whole bands; a
    band with more images than one job takes is cut by latitude).

Image criteria: ESSA (resolution < 1.5 m/px, incidence < 70, emission < 5), footprint overlap with
the candidate window at least 20 % of the footprint or 40 km2, as for the first 54 images.
Every image that adds coverage in its band is kept (no cut of the tail), as for the first 54.

Standard library only. make_frigoris_image_list.py must have been run before with --download, so that
--workdir holds the footprint cache, the mare boundary and the pit list:
  python3 skylight/make_west_image_list.py --module skylight/make_frigoris_image_list.py \
      --workdir footprints --done first54.csv --out lists_west
first54.csv is a CSV with a product_id column: the 54 images of the eastern box.
"""
import argparse
import bisect
import csv
import datetime
import hashlib
import importlib.util
import json
import math
import os
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--done", required=True, help="CSV with a product_id column: images already run")
    ap.add_argument("--out", default=None, help="folder to write to (omit: numbers only)")
    ap.add_argument("--south", type=float, default=50.0, help="PitScan band edge: nothing south of it is a target")
    ap.add_argument("--north", type=float, default=60.0)
    ap.add_argument("--east", type=float, default=25.0, help="west edge of the box already scanned")
    ap.add_argument("--west-floor", type=float, default=0.0, help="the bands never go west of this")
    ap.add_argument("--band-deg", type=float, default=1.0)
    ap.add_argument("--dlat", type=float, default=0.05)
    ap.add_argument("--dlon", type=float, default=0.1)
    ap.add_argument("--max-new", type=int, default=200)
    ap.add_argument("--job-max-images", type=int, default=12)
    ap.add_argument("--job-max-gb", type=float, default=3.3)
    ap.add_argument("--prefix", default="west")
    a = ap.parse_args()

    spec = importlib.util.spec_from_file_location("mfl", a.module)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)

    S, N, E, WF = a.south, a.north, a.east, a.west_floor
    DLAT, DLON = a.dlat, a.dlon
    per_band = int(round(a.band_deg / DLON))
    if abs(per_band * DLON - a.band_deg) > 1e-9 or per_band < 1:
        sys.exit("--band-deg must be a multiple of --dlon")
    nj = int(round((N - S) / DLAT))
    ni = int(round((E - WF) / DLON))
    n_bands_max = ni // per_band

    def lat_of(j):
        return S + (j + 0.5) * DLAT

    def lon_of(i):                       # column 0 is the one next to --east; columns count westward
        return E - (i + 0.5) * DLON

    def km2_of(j):
        return DLAT * m.KM_PER_DEG * DLON * m.KM_PER_DEG * math.cos(math.radians(lat_of(j)))

    recs, bad = m.load_cache(os.path.join(a.workdir, "nac_frigoris_window.csv"))
    done = set()
    with open(a.done, newline="") as fh:
        for row in csv.DictReader(fh):
            done.add(row["product_id"].strip())
    done_recs = [r for r in recs if r["pid"] in done]
    if len(done_recs) != len(done):
        sys.exit("only %d of the %d images already run are in the footprint cache" % (len(done_recs), len(done)))

    edges = m.load_mare_edges(os.path.join(a.workdir, m.MARE_ZIP), (S, N))
    mare = set()
    for j in range(nj):
        y = lat_of(j)
        xs = sorted(x1 + (y - y1) * (x2 - x1) / (y2 - y1) for x1, y1, x2, y2 in edges if (y1 > y) != (y2 > y))
        for i in range(ni):
            if (len(xs) - bisect.bisect_right(xs, lon_of(i))) % 2:      # even-odd rule, as mare_fraction()
                mare.add(j * 100000 + i)

    def cover(rec):
        b = rec["bbox"]
        i0 = max(0, int(math.floor((E - b[2]) / DLON - 0.5)))
        i1 = min(ni - 1, int(math.ceil((E - b[0]) / DLON - 0.5)))
        j0 = max(0, int(math.floor((b[1] - S) / DLAT - 0.5)))
        j1 = min(nj - 1, int(math.ceil((b[3] - S) / DLAT - 0.5)))
        out = set()
        for j in range(j0, j1 + 1):
            for i in range(i0, i1 + 1):
                code = j * 100000 + i
                if code in mare and m.point_in_convex((lon_of(i), lat_of(j)), rec["hull"]):
                    out.add(code)
        return out

    window = (S, N, WF, E)
    cands = [(r, ar, fr) for (r, ar, fr) in m.select(recs, window, m.ESSA, 0.2, 40.0) if r["pid"] not in done]
    csets = [cover(r) for r, _a, _f in cands]
    covered = set()
    for r in done_recs:
        covered |= cover(r)
    covered_by_done = set(covered)

    def band_of(code):
        return (code % 100000) // per_band

    pts_by_band = {}
    for code in mare:
        pts_by_band.setdefault(band_of(code), set()).add(code)

    chosen = []          # dicts
    taken = set()        # candidate indices
    bands = []
    for b in range(n_bands_max):
        pts = pts_by_band.get(b, set())
        todo = pts - covered
        idx = [k for k in range(len(cands)) if k not in taken]
        sets = [csets[k] & todo for k in idx]
        sel = [cands[k] for k in idx]
        order, gains, _cov = m.greedy_order(sel, sets, max(1, len(todo)))
        if len(chosen) + len(order) > a.max_new:
            break
        gained = set()
        for rank, o in enumerate(order, 1):
            k = idx[o]
            taken.add(k)
            new_here = sets[o] - gained
            gained |= sets[o]
            chosen.append({"k": k, "band": b, "band_rank": rank, "gain_pts": len(new_here),
                           "gain_km2": sum(km2_of(c // 100000) for c in new_here)})
        left = todo - gained
        for o in order:
            covered |= csets[idx[o]]
        bands.append({
            "band": b, "west": E - (b + 1) * a.band_deg, "east": E - b * a.band_deg,
            "mare_pts": len(pts), "mare_km2": sum(km2_of(c // 100000) for c in pts),
            "covered_before_pts": len(pts) - len(todo),
            "covered_by_first54_pts": len(pts & covered_by_done),
            "new_images": len(order), "newly_covered_pts": len(gained),
            "not_coverable_pts": len(left), "not_coverable_km2": sum(km2_of(c // 100000) for c in left),
            "mare_lat_min": min((lat_of(c // 100000) for c in pts), default=None),
            "mare_lat_max": max((lat_of(c // 100000) for c in pts), default=None),
        })
    if not bands:
        sys.exit("no band fits")
    west_final = bands[-1]["west"]

    # ---- rows, ordered: band east -> west, inside a band south -> north ------------------
    rows = []
    for c in chosen:
        rec = cands[c["k"]][0]
        row = rec["row"]
        edr_id, edr_url = m.edr_from_cdr(rec["pid"], row.get("file_spec", ""))
        lines, samples = int(float(row["image_lines"])), int(float(row["line_samples"]))
        bb = rec["bbox"]
        rows.append({
            "edr_product_id": edr_id, "edr_url": edr_url, "est_bytes": (lines + 1) * samples,
            "incidence_deg": "%.2f" % rec["inc"], "emission_deg": "%.2f" % rec["emi"],
            "resolution_m": "%.3f" % rec["res"], "center_lat": row["center_lat"], "center_lon": row["center_lon"],
            "start_time": row["start_time"], "image_lines": lines, "line_samples": samples,
            "band": c["band"], "band_west": "%.2f" % (E - (c["band"] + 1) * a.band_deg),
            "band_east": "%.2f" % (E - c["band"] * a.band_deg), "band_rank": c["band_rank"],
            "gain_pts": c["gain_pts"], "gain_km2": "%.1f" % c["gain_km2"],
            "footprint_km2": "%.1f" % rec["area"],
            "fp_lon_min": "%.4f" % bb[0], "fp_lat_min": "%.4f" % bb[1],
            "fp_lon_max": "%.4f" % bb[2], "fp_lat_max": "%.4f" % bb[3],
            "product_id": rec["pid"], "mission_phase": row["mission_phase"], "job": "",
        })
    rows.sort(key=lambda r: (r["band"], float(r["center_lat"]), r["edr_product_id"]))

    # ---- jobs: whole bands in order; a band too big for one job is cut by latitude -----------
    max_b = int(a.job_max_gb * 1e9)
    by_band = {}
    for r in rows:
        by_band.setdefault(r["band"], []).append(r)
    jobs, cur = [], []

    def fits(lst):
        return len(lst) <= a.job_max_images and sum(x["est_bytes"] for x in lst) <= max_b

    for b in sorted(by_band):
        lst = by_band[b]
        if fits(cur + lst):
            cur = cur + lst
            continue
        if cur:
            jobs.append(cur)
            cur = []
        if fits(lst):
            cur = list(lst)
            continue
        parts = 2
        while True:                      # near-equal runs along latitude, each small enough
            size = int(math.ceil(len(lst) / float(parts)))
            chunks = [lst[q:q + size] for q in range(0, len(lst), size)]
            if all(fits(ch) for ch in chunks):
                break
            parts += 1
        jobs.extend(chunks)
    if cur:
        jobs.append(cur)
    letters = [chr(ord("a") + q) if q < 26 else "z" + chr(ord("a") + q - 26) for q in range(len(jobs))]
    for name, lst in zip(letters, jobs):
        for r in lst:
            r["job"] = name
    rows = [r for lst in jobs for r in lst]

    pits = m.load_pits(os.path.join(a.workdir, m.PITS_CSV))
    pits_range = m.pits_in(pits, (S, N, west_final, E))
    fp_bounds = (min(float(r["fp_lat_min"]) for r in rows), max(float(r["fp_lat_max"]) for r in rows),
                 min(float(r["fp_lon_min"]) for r in rows), max(float(r["fp_lon_max"]) for r in rows))
    pits_fp = m.pits_in(pits, fp_bounds)
    incs = sorted(float(r["incidence_deg"]) for r in rows)
    ress = sorted(float(r["resolution_m"]) for r in rows)
    tot_pts = sum(b["mare_pts"] for b in bands)
    summary = {
        "made_taipei": datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).strftime("%Y-%m-%d %H:%M"),
        "range_south_north_west_east": [S, N, west_final, E],
        "target": "sample points %.2f x %.2f deg inside the LROC mare boundary polygons" % (DLAT, DLON),
        "band_deg": a.band_deg, "bands": len(bands), "max_new": a.max_new,
        "criteria": dict(m.ESSA), "overlap_rule": {"min_frac": 0.2, "min_km2": 40.0, "window": list(window)},
        "images_already_run": len(done), "candidates_passing": len(cands),
        "new_images": len(rows), "jobs": len(jobs),
        "est_download_gb": round(sum(r["est_bytes"] for r in rows) / 1e9, 2),
        "mare_pts": tot_pts, "mare_km2": round(sum(b["mare_km2"] for b in bands)),
        "range_box_km2": round(m.box_area_km2((S, N, west_final, E))),
        "mare_share_of_range_box": round(tot_pts / float(len(bands) * per_band * nj), 4),
        "mare_latitude_range": [min(b["mare_lat_min"] for b in bands if b["mare_lat_min"] is not None) - DLAT / 2,
                                max(b["mare_lat_max"] for b in bands if b["mare_lat_max"] is not None) + DLAT / 2],
        "mare_pts_covered_by_first54": sum(b["covered_by_first54_pts"] for b in bands),
        "mare_pts_not_coverable": sum(b["not_coverable_pts"] for b in bands),
        "mare_km2_not_coverable": round(sum(b["not_coverable_km2"] for b in bands), 1),
        "incidence_min_median_max": [incs[0], incs[len(incs) // 2], incs[-1]],
        "resolution_min_median_max": [ress[0], ress[len(ress) // 2], ress[-1]],
        "footprint_bounds_south_north_west_east": list(fp_bounds),
        "known_pits_in_range": pits_range, "known_pits_under_footprint_bounds": pits_fp,
        "rows_without_edr_url": sum(1 for r in rows if not r["edr_url"]),
        "next_band_would_need": None,
    }
    print(json.dumps({k: v for k, v in summary.items() if k not in ("criteria",)}, indent=1))
    print("band  west   east  mare_pts mare_km2 before new_img newly  left")
    for b in bands:
        print("%4d %6.2f %6.2f %7d %8.0f %6d %7d %5d %5d" % (
            b["band"], b["west"], b["east"], b["mare_pts"], b["mare_km2"], b["covered_before_pts"],
            b["new_images"], b["newly_covered_pts"], b["not_coverable_pts"]))
    print("job images GB bands lat_range")
    job_rows = []
    for name, lst in zip(letters, jobs):
        bs = sorted(set(r["band"] for r in lst))
        jr = {"job": name, "images": len(lst), "est_gb": round(sum(r["est_bytes"] for r in lst) / 1e9, 2),
              "bands": "%d-%d" % (bs[0], bs[-1]), "west": min(float(r["band_west"]) for r in lst),
              "east": max(float(r["band_east"]) for r in lst),
              "center_lat_min": min(float(r["center_lat"]) for r in lst),
              "center_lat_max": max(float(r["center_lat"]) for r in lst)}
        job_rows.append(jr)
        print("%3s %3d %5.2f %6s  %.2f-%.2fE  centre lat %.2f-%.2f" % (
            name, jr["images"], jr["est_gb"], jr["bands"], jr["west"], jr["east"], jr["center_lat_min"], jr["center_lat_max"]))

    if not a.out:
        return 0
    os.makedirs(os.path.join(a.out, "lists"), exist_ok=True)
    fields = ["job", "edr_product_id", "edr_url", "est_bytes", "incidence_deg", "emission_deg", "resolution_m",
              "center_lat", "center_lon", "start_time", "image_lines", "line_samples", "band", "band_west",
              "band_east", "band_rank", "gain_pts", "gain_km2", "footprint_km2", "fp_lon_min", "fp_lat_min",
              "fp_lon_max", "fp_lat_max", "product_id", "mission_phase"]
    written = []

    def write_csv(path, fieldnames, data):
        with open(path, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
            wr.writeheader()
            wr.writerows(data)
        written.append(path)

    write_csv(os.path.join(a.out, a.prefix + "_images.csv"), fields, rows)
    write_csv(os.path.join(a.out, a.prefix + "_bands.csv"), list(bands[0].keys()), bands)
    write_csv(os.path.join(a.out, a.prefix + "_jobs.csv"), list(job_rows[0].keys()), job_rows)
    for name, lst in zip(letters, jobs):
        write_csv(os.path.join(a.out, "lists", "%s_%s.csv" % (a.prefix, name)), fields[1:], lst)
    with open(os.path.join(a.out, a.prefix + "_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    written.append(os.path.join(a.out, a.prefix + "_summary.json"))
    with open(os.path.join(a.out, "SHA256SUMS.txt"), "w") as fh:
        for p in written:
            with open(p, "rb") as f:
                fh.write("%s  %s\n" % (hashlib.sha256(f.read()).hexdigest(), os.path.relpath(p, a.out)))
    print("wrote %d files to %s" % (len(written) + 1, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
