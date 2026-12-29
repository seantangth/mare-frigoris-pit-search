#!/usr/bin/env python3
"""Test of analyse.py with invented results: python3 skylight/projection_test/test_analyse.py [release folder]"""
import csv, io, json, os, random, sys, tempfile
from contextlib import redirect_stdout
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
LISTS = os.path.join(HERE, "..", "..", "data", "projection_test")
import analyse as an


def fake(run, release, factor, spoil=None):
    """u15 = the survey's detections moved by 20 m plus (factor - 1) times as many new ones; unat = the survey's, one in three lost."""
    r = random.Random(3); D = os.path.join(release, "data"); kp = os.path.join(D, "validation/known_pits/round1")
    ids = {x["edr_product_id"]: x for x in an.rows(os.path.join(LISTS, "images_all.csv"))}
    dets = [d for f in (os.path.join(D, "detections_raw.csv"), os.path.join(kp, "detections.csv")) for d in an.rows(f) if d["image_id"] in ids]
    tiles = [t for f in (os.path.join(D, "tiles_scanned.csv"), os.path.join(kp, "tiles.csv")) for t in an.rows(f) if t["image_id"] in ids]
    for x in ("a/tiles_csv", "a/products", "b/essa"): os.makedirs(os.path.join(run, x))
    made, outt, outd = {i: [] for i in ids}, [], []
    for t in tiles:
        vf = t["valid_frac"]
        if spoil == "tiles" and t is tiles[0]: vf = "0.1234"
        made[t["image_id"]].append(dict(tile=t["tile_id"] + ".tif", arm="p", valid_fraction=vf, m_per_px_x="", m_per_px_y=""))
        for arm in ("u15", "unat"):
            tid = t["tile_id"].replace("_r", "_%s_r" % arm)
            made[t["image_id"]].append(dict(tile=tid + ".tif", arm=arm, valid_fraction=t["valid_frac"], m_per_px_x="1.5", m_per_px_y="1.5"))
            outt.append(dict(tile_id=tid, image_id=t["image_id"], status="ok"))
    keep = ("det_id", "image_id", "tile_id", "lon", "lat", "confidence", "class_name", "size_m", "bbox_w_m", "bbox_h_m")
    def add(d, arm, k, **kw):
        e = {x: d[x] for x in keep}; e["tile_id"] = d["tile_id"].replace("_r", "_%s_r" % arm); e["det_id"] = "%s_%s" % (e["tile_id"], k); e.update(kw); outd.append(e)
    for k, d in enumerate(dets):
        add(d, "u15", k, lat="%.7f" % (float(d["lat"]) + 20 / 30323.0))
        for q in range(int(factor - 1) + (r.random() < (factor - 1) % 1)):
            add(d, "u15", "%d_%d" % (k, q), lat="%.7f" % (float(d["lat"]) + .1 * (q + 1)))
        if k % 3: add(d, "unat", k)
    def save(p, x):
        with open(os.path.join(run, p), "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(x[0])); w.writeheader(); w.writerows(x)
    reg = [dict(east_m=3, north_m=-4, peak=.8)] * 3
    for i, x in made.items():
        if spoil == "missing" and i == list(ids)[0]: continue
        save("a/tiles_csv/%s.csv" % i, x)
        json.dump(dict(status="ok", projection_test=dict(geo_err_max_m=12, registration_u15=reg, registration_unat=reg)), open(os.path.join(run, "a/products", i + ".json"), "w"))
    save("b/essa/detections.csv", outd); save("b/essa/tiles.csv", outt)


def go(release, factor, spoil=None):
    with tempfile.TemporaryDirectory() as d:
        run = os.path.join(d, "run"); os.makedirs(run); fake(run, release, factor, spoil)
        sys.argv = ["x", "--release", release, "--lists", LISTS, "--run", run, "--out", os.path.join(d, "o")]
        with redirect_stdout(io.StringIO()): code = an.main()
        return code, json.load(open(os.path.join(d, "o/result.json")))


if __name__ == "__main__":
    rel = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..")
    code, r = go(rel, 1); m = r["frigoris"]["u15"]["all_050"]
    assert code == 0 and m["ratio"] == 1 and m["images"] == 50 and m["p"] == 49 and r["verdict"]["main"] == "no difference shown" and r["verdict"]["usable"], (code, r["problems"], m)
    t = r["turnover"]["u15"]; assert t["found_again"] == 49 and t["only_unprojected"] == 0 and 19 < t["median_offset_m"] < 21 and t["matches_an_inspected_false_one"] > 5, t
    k = r["known_pits"]; assert k["p"]["views_found"] == 30 and k["p"]["recall_one_view"] == .833 and k["u15_minus_p"]["mean"] == 0 and k["unat_minus_p"]["views_lost"] > 3, k
    assert .5 < r["frigoris"]["unat"]["all_050"]["ratio"] < .85 and abs(r["area_km2"]["p"]["valid_km2"] - 18617) < 30, r["area_km2"]
    code, r = go(rel, 3); m = r["frigoris"]["u15"]["all_050"]
    assert m["ratio"] == 3 and m["ratio95"][0] > 2.9 and m["sign_flip_p"] < .001 and r["verdict"]["main"].startswith("more") and not r["verdict"]["can_projection_alone_make_the_gap"], (m, r["verdict"])
    code, r = go(rel, 1, "tiles"); assert code == 1 and "differ from the survey" in r["problems"][0], r["problems"]
    code, r = go(rel, 1, "missing"); assert code == 1 and len(r["missing"]) == 1 and r["frigoris_images"] == 49 and not r["verdict"]["usable"], r["missing"]
    print("ok")
    # after the trial: four images only, projected tiles run again
    with tempfile.TemporaryDirectory() as d:
        run = os.path.join(d, "run"); os.makedirs(run); fake(run, rel, 1)
        trial = {r["edr_product_id"] for r in an.rows(os.path.join(LISTS, "images_all.csv")) if r["batch"] == "trial"}
        for sub in ("tiles_csv", "products"):
            for f in os.listdir(os.path.join(run, "a", sub)):
                if f.rsplit(".", 1)[0] not in trial: os.remove(os.path.join(run, "a", sub, f))
        sys.argv = ["x", "--partial", "--release", rel, "--lists", LISTS, "--run", run, "--out", os.path.join(d, "o")]
        with redirect_stdout(io.StringIO()): code = an.main()
        r = json.load(open(os.path.join(d, "o/result.json")))
        assert code == 0 and r["images_used"] == 4 and r["frigoris_images"] == 2 and len(r["missing"]) == 79 and not r["verdict"]["usable"], (code, r["problems"])
    print("ok  trial")
