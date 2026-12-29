"""Offline test with invented footprints and detections (no real lunar data)."""
import csv, json, os, struct, subprocess, sys, tempfile, zipfile
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import score_known_pits as s
from make_known_pit_image_list import PITS
def dbf(rows, f):
    names = list(rows[0]); L = 90
    b = struct.pack("<BBBBIHH20x", 3, 126, 1, 1, len(rows), 32 + 32 * len(names) + 1, 1 + L * len(names))
    for n in names: b += n.encode().ljust(11, b"\0") + b"C" + b"\0" * 4 + bytes([L, 0]) + b"\0" * 14
    b += b"\r"
    for r in rows: b += b" " + b"".join(str(r[n]).ljust(L).encode() for n in names)
    return b
pits = [r for r in csv.DictReader(open(PITS, encoding="utf-8")) if r["terrain"] == "mare" and float(r["size_m"]) >= 30]
rec = []; k = 0
for p in pits:
    for inc in (40, 55, 60, 66, 66, 75):
        for off in (0, 0.2):              # 0.2 deg east = pit outside the 0.15 deg wide footprint
            k += 1; la, lo = float(p["lat"]), float(p["lon"]) + off; i = "M%09dLC" % (100000000 + k)
            rec.append(dict(PRODUCT_ID=i, MISSION_PH="X", START_TIME="t", RESOLUTION=1.2, INC_ANGLE=inc, EMSSN_ANG=1, CENTER_LAT=la, CENTER_LON=lo,
                UPLEFT_LAT=la + .5, UPLEFT_LON=lo - .075, UPRGHT_LAT=la + .5, UPRGHT_LON=lo + .075, LORGHT_LAT=la - .5, LORGHT_LON=lo + .075,
                LOLEFT_LAT=la - .5, LOLEFT_LON=lo - .075, IMAGE_LINE=52224, LINE_SAMPL=5064,
                FILE_SPECI="LRO-L-LROC-3-CDR-V1.0/LROLRC_1020/DATA/ESM/2014194/NAC/%s.IMG" % i, URL="u"))
with tempfile.TemporaryDirectory() as t:
    with zipfile.ZipFile(t + "/NAC_EQ_TEST_180.ZIP", "w") as z: z.writestr("a.dbf", dbf(rec, None))
    tr = [r["PRODUCT_ID"][:-1] for r in rec if r["INC_ANGLE"] == 66][:1] + ["M9%08dL" % i for i in range(60)]
    open(t + "/train.csv", "w").write("\n".join(tr))
    c = [sys.executable, H + "/make_known_pit_image_list.py", "--workdir", t, "--essa-train", t + "/train.csv", "--out", t + "/o"]
    subprocess.run(c, check=True, stdout=subprocess.DEVNULL); h1 = json.load(open(t + "/o/summary.json"))
    subprocess.run(c, check=True, stdout=subprocess.DEVNULL); assert h1 == json.load(open(t + "/o/summary.json"))
    v = list(csv.DictReader(open(t + "/o/known_pit_views.csv", encoding="utf-8")))
    assert len(v) == 4 * len(pits) == 4 * 17, len(v)
    assert h1["excluded_essa_training"] == 1 and tr[0] + "E" not in {r["edr_product_id"] for r in v}
    assert not any(float(r["incidence_deg"]) >= 70 for r in v)
    assert all("LRO-L-LROC-2-EDR" in r["edr_url"] for r in v)
    c2 = [sys.executable, H + "/make_known_pit_all_views.py", "--workdir", t, "--essa-train", t + "/train.csv", "--first", t + "/o", "--out", t + "/o2"]
    subprocess.run(c2, check=True, stdout=subprocess.DEVNULL); v2 = list(csv.DictReader(open(t + "/o2/known_pit_views.csv", encoding="utf-8")))
    assert not {r["edr_product_id"] for r in v2} & {r["edr_product_id"] for r in v} and list(v2[0]) == list(v[0]) and sum("procellarum" not in r["pit_id"] for r in v2) == 14, len(v2)   # the two Procellarum pits share images
    # invented result: every control found; low sun found only for the first 10 pits; one image failed
    order = sorted({r["pit_id"] for r in v}); d = []
    for r in v[:-1]:
        if r["bin"] == "control" or order.index(r["pit_id"]) < 10:
            d.append(dict(image_id=r["edr_product_id"], lat=r["lat"], lon=r["lon"], confidence=.9, class_name="pit", bbox_w_m=250, bbox_h_m=350))
    csv.DictWriter(f := open(t + "/d.csv", "w"), list(d[0])).writeheader(); csv.DictWriter(f, list(d[0])).writerows(d); f.close()
    open(t + "/s.csv", "w").write("image_id,status\n" + "".join(r["edr_product_id"] + ",ok\n" for r in v[:-1]))
    subprocess.run([sys.executable, H + "/score_known_pits.py", "--views", t + "/o/known_pit_views.csv", "--detections", t + "/d.csv", "--scanned", t + "/s.csv", "--out", t + "/r"], check=True, stdout=subprocess.DEVNULL)
    r = json.load(open(t + "/r/result.json"))
    m = r["main"]                          # 10 of 17 pits found in all their low-sun views, 7 in none
    assert m["pits"] == 17 and abs(m["recall_one_view"] - 10 / 17) < .001 and m["found_any_view"] == 10 and r["verdict"] == "numbers only", m
    assert len(r["skipped"]) == 1 and r["mare_low_minus_control"]["inspected"]["mean_low_minus_control"] < 0
assert s.cp(5, 5) == (0.478, 1.0) and s.cp(9, 18) == (0.260, 0.740) and s.cp(0, 17)[0] == 0, (s.cp(5, 5), s.cp(9, 18))
# one view is stricter than any view: pit a found in 1 of 3 views, pit b in 3 of 3
q = lambda *v: [dict(z=x) for x in v]
d = s.summary({"a": q(1, 0, 0), "b": q(1, 1, 1)}, "z")
assert d["recall_one_view"] == .667 and d["recall_two_views"] == .833 and d["found_any_view"] == 2, d
print("ok")
