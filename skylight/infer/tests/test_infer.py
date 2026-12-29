"""Tests for skylight/infer. Run from the repo root:

    python -m unittest discover -s skylight/infer/tests -v

Needs numpy, rasterio and Pillow. The tests marked "torch" also need torch + torchvision and
are skipped without them; they use a random-weight network, never the real ESSA checkpoint.
The scoring test runs only when skylight/eval/score.py is present (or SKYLIGHT_EVAL_DIR points
to a copy of that folder).
"""
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INFER = os.path.dirname(HERE)
sys.path.insert(0, INFER)

import check_near  # noqa: E402
import inferlib as L  # noqa: E402
import make_synthetic_tiles as synth  # noqa: E402
import run_essa  # noqa: E402

try:
    import torch  # noqa: F401
    import torchvision  # noqa: F401
    HAVE_TORCH = True
except Exception:
    HAVE_TORCH = False

PIT_LON, PIT_LAT = -56.9323, 13.0184  # South Marius Hills Pit, as in ESSA's shapefile (reported)


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def rows_of(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


class SyntheticCase(unittest.TestCase):
    """One set of synthetic tiles and one stub-detector run shared by the tests below."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="skylight_infer_test_")
        cls.tiles = os.path.join(cls.tmp, "tiles")
        cls.truth = synth.make_tiles(cls.tiles, lon=PIT_LON, lat=PIT_LAT)
        cls.out = os.path.join(cls.tmp, "out")
        cls.code = run_essa.main(["--tiles", cls.tiles, "--out", cls.out, "--stub-detector"])
        cls.dets = rows_of(os.path.join(cls.out, "detections.csv"))
        cls.tile_rows = rows_of(os.path.join(cls.out, "tiles.csv"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_run_finishes_and_counts(self):
        self.assertEqual(self.code, 0)
        status = {r["tile_id"]: r["status"] for r in self.tile_rows}
        self.assertEqual(sum(1 for s in status.values() if s == "ok"), 4)
        self.assertEqual(status["M999999999LE_r02_c00"], "skipped_empty")
        self.assertEqual(len(self.dets), len(self.truth))
        info = load_json(os.path.join(self.out, "run_info.json"))
        self.assertEqual(info["totals"]["detections"], len(self.truth))
        self.assertIn("stub", info["detector"])

    def test_every_fake_pit_is_located_within_a_metre(self):
        for t in self.truth:
            d = min(L.haversine_m(float(t["lon"]), float(t["lat"]), float(r["lon"]), float(r["lat"]))
                    for r in self.dets)
            self.assertLess(d, 1.0, t["name"])

    def test_sizes_in_metres(self):
        for t in self.truth:
            r = min(self.dets, key=lambda r: L.haversine_m(float(t["lon"]), float(t["lat"]),
                                                           float(r["lon"]), float(r["lat"])))
            self.assertAlmostEqual(float(r["bbox_w_m"]), float(t["width_m"]), delta=0.2)
            self.assertAlmostEqual(float(r["bbox_h_m"]), float(t["height_m"]), delta=0.2)
            self.assertAlmostEqual(float(r["mask_area_m2"]), int(t["n_px"]) * 1.5 * 1.5, delta=0.01 * int(t["n_px"]) * 2.25)
            self.assertAlmostEqual(float(r["m_per_px"]), 1.5, delta=0.002)

    def test_table_columns_and_ids(self):
        self.assertEqual(list(self.dets[0].keys()), L.DETECTION_COLUMNS)
        self.assertEqual(len({r["det_id"] for r in self.dets}), len(self.dets))
        for r in self.dets:
            self.assertEqual(r["image_id"], "M999999999LE")
            self.assertTrue(r["det_id"].startswith(r["tile_id"]))
            self.assertTrue(-180.0 <= float(r["lon"]) <= 180.0)
            self.assertTrue(0.0 <= float(r["confidence"]) <= 1.0)

    def test_cutouts_exist_and_have_the_stated_scale(self):
        from PIL import Image
        for r in self.dets:
            for col in ("cutout", "cutout_marked"):
                p = os.path.join(self.out, r[col])
                self.assertTrue(os.path.exists(p), p)
                with Image.open(p) as im:
                    self.assertEqual(im.size, (512, 512))
                    self.assertEqual(im.mode, "L")
            self.assertAlmostEqual(float(r["cutout_m_per_px"]) * 512, float(r["cutout_side_px"]) * float(r["m_per_px"]),
                                   delta=0.5)
        # the clean cut-out of the big pit is dark in the middle, bright at the corner
        big = min(self.dets, key=lambda r: L.haversine_m(PIT_LON, PIT_LAT, float(r["lon"]), float(r["lat"])))
        with Image.open(os.path.join(self.out, big["cutout"])) as im:
            a = np.asarray(im)
        self.assertLess(a[256, 256], 30)
        self.assertGreater(a[10, 10], 60)

    def test_pass_check_script(self):
        det = os.path.join(self.out, "detections.csv")
        self.assertEqual(check_near.main(["--detections", det, "--lon", str(PIT_LON), "--lat", str(PIT_LAT)]), 0)
        self.assertEqual(check_near.main(["--detections", det, "--lon", str(PIT_LON + 360), "--lat", str(PIT_LAT)]), 0)
        self.assertEqual(check_near.main(["--detections", det, "--lon", "10", "--lat", "10"]), 1)
        self.assertEqual(check_near.main(["--detections", det, "--lon", str(PIT_LON), "--lat", str(PIT_LAT),
                                          "--min-confidence", "0.999"]), 1)

    def test_tile_footprints_and_scanned_lists(self):
        fp = rows_of(os.path.join(self.out, "footprints_scanned.csv"))
        self.assertEqual(len(fp), 4)  # the empty tile is not listed as scanned
        with open(os.path.join(self.out, "scanned_images.txt")) as f:
            self.assertEqual(f.read().split(), ["M999999999LE"])
        first = next(r for r in self.tile_rows if r["tile_id"].endswith("r00_c00"))
        nums = [float(v) for v in first["wkt"].replace("POLYGON ((", "").replace("))", "").replace(",", " ").split()]
        lons, lats = nums[0::2], nums[1::2]
        self.assertTrue(min(lons) < PIT_LON < max(lons) and min(lats) < PIT_LAT < max(lats))
        side_m = L.haversine_m(lons[0], lats[0], lons[1], lats[1])
        self.assertAlmostEqual(side_m, 2048 * 1.5, delta=3.0)

    def test_half_empty_tile_flags_surroundings_not_shadows(self):
        last = [r for r in self.dets if r["tile_id"].endswith("r01_c01")]
        self.assertTrue(last)
        row = next(r for r in self.tile_rows if r["tile_id"].endswith("r01_c01"))
        self.assertAlmostEqual(float(row["valid_frac"]), 0.5, delta=0.01)
        for r in self.dets:  # dark pit interiors alone never count as no-data surroundings
            if not r["tile_id"].endswith("r01_c01"):
                self.assertEqual(float(r["surround_invalid_frac"]), 0.0)

    def test_second_run_needs_resume_or_overwrite(self):
        with self.assertRaises(SystemExit):
            run_essa.main(["--tiles", self.tiles, "--out", self.out, "--stub-detector"])

    def test_resume_after_a_cut_off_run(self):
        out = os.path.join(self.tmp, "out_resume")
        run_essa.main(["--tiles", self.tiles, "--out", out, "--stub-detector", "--limit", "2", "--no-cutouts"])
        # pretend the second tile was cut off after its detections were written
        t = rows_of(os.path.join(out, "tiles.csv"))
        L.write_rows(os.path.join(out, "tiles.csv"), L.TILE_COLUMNS, t[:1])
        code = run_essa.main(["--tiles", self.tiles, "--out", out, "--stub-detector", "--resume", "--no-cutouts"])
        self.assertEqual(code, 0)
        dets = rows_of(os.path.join(out, "detections.csv"))
        key = lambda r: (r["det_id"], r["lon"], r["lat"])  # noqa: E731
        self.assertEqual(sorted(map(key, dets)), sorted(map(key, self.dets)))
        self.assertEqual(len(rows_of(os.path.join(out, "tiles.csv"))), 5)

    def test_tile_list_file_and_limit(self):
        lst = os.path.join(self.tmp, "list.txt")
        names = sorted(n for n in os.listdir(self.tiles) if n.endswith(".tif"))
        with open(lst, "w") as f:
            f.write("# comment\n" + "\n".join(os.path.join("tiles", n) for n in names[:2]) + "\n")
        out = os.path.join(self.tmp, "out_list")
        run_essa.main(["--tile-list", lst, "--out", out, "--stub-detector", "--no-cutouts"])
        self.assertEqual(len(rows_of(os.path.join(out, "tiles.csv"))), 2)
        self.assertFalse(os.path.exists(os.path.join(out, "cutouts")))

    def test_scoring_script_takes_the_tables_as_they_are(self):
        eval_dir = os.environ.get("SKYLIGHT_EVAL_DIR") or os.path.join(os.path.dirname(INFER), "eval")
        score = os.path.join(eval_dir, "score.py")
        if not os.path.exists(score):
            self.skipTest("skylight/eval/score.py not in this checkout")
        pits = os.path.join(self.tmp, "pits.csv")
        with open(pits, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["pit_id", "name", "terrain", "host_feature", "lat", "lon", "funnel_max_m", "split"])
            for i, t in enumerate(self.truth):
                w.writerow(["S%d" % i, t["name"], "mare", "Host %d" % i, t["lat"], t["lon"],
                            max(float(t["width_m"]), float(t["height_m"])), "tune"])
        out = os.path.join(self.tmp, "score_out")
        res = subprocess.run([sys.executable, score, "--detections", os.path.join(self.out, "detections.csv"),
                              "--footprints", os.path.join(self.out, "footprints_scanned.csv"),
                              "--pits", pits, "--out", out], capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        summary = load_json(os.path.join(out, "summary.json"))
        # the stub's flat 0.99 confidences may draw the "lowest confidence" remark; nothing else may appear
        self.assertEqual([w for w in summary["warnings"] if "lowest confidence" not in w], [])
        self.assertEqual(summary["scanned"]["images"], 1)
        self.assertEqual(summary["headline"]["pits_found"], len(self.truth))
        self.assertEqual(summary["headline"]["false_positives"], 0)


class GeoAndHelpers(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="skylight_infer_geo_")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _write(self, name, crs, transform, array=None, **kw):
        import rasterio
        array = np.full((64, 64), 100, dtype=np.uint8) if array is None else array
        p = os.path.join(self.tmp, name)
        with rasterio.open(p, "w", driver="GTiff", width=array.shape[1], height=array.shape[0], count=1,
                           dtype=str(array.dtype), crs=crs, transform=transform, **kw) as ds:
            ds.write(array, 1)
        return p

    def test_equirectangular_matches_the_formula(self):
        from rasterio.crs import CRS
        from rasterio.transform import from_origin
        for lat_ts, lon0, lon, lat in ((13, -57, -56.9323, 13.0184), (53, 28, 27.5, 53.7), (0, 180, 179.99, -2.0)):
            crs = CRS.from_proj4("+proj=eqc +lat_ts=%s +lat_0=0 +lon_0=%s +x_0=0 +y_0=0 +a=1737400 +b=1737400 "
                                 "+units=m +no_defs" % (lat_ts, lon0))
            x, y = synth.eqc_forward(lon, lat, lon0, lat_ts)
            tile = L.Tile(self._write("eqc_%s.tif" % lat_ts, crs, from_origin(x - 30 * 1.5, y + 20 * 1.5, 1.5, 1.5)))
            glon, glat = tile.pixel_to_lonlat([30.0, 0.0, 64.0], [20.0, 0.0, 64.0])
            self.assertLess(L.haversine_m(lon, lat, glon[0], glat[0]), 0.01)
            elon, elat = synth.eqc_inverse(x + 34 * 1.5, y - 44 * 1.5, lon0, lat_ts)
            self.assertLess(L.haversine_m(elon, elat, glon[2], glat[2]), 0.01)
            mx, my = tile.m_per_px(32, 32)
            self.assertAlmostEqual(my, 1.5, delta=1e-3)
            self.assertAlmostEqual(mx, 1.5 * math.cos(math.radians(glat[0])) / math.cos(math.radians(lat_ts)), delta=2e-3)

    def test_geographic_tiles_and_east_longitudes_over_180(self):
        from rasterio.crs import CRS
        from rasterio.transform import from_origin
        crs = CRS.from_proj4(L.MOON_LONLAT_PROJ4)
        tile = L.Tile(self._write("geo.tif", crs, from_origin(303.0, 13.1, 0.001, 0.001)))
        lon, lat = tile.pixel_to_lonlat([10.0], [10.0])
        self.assertAlmostEqual(lon[0], -56.99, places=6)
        self.assertAlmostEqual(lat[0], 13.09, places=6)

    def test_footprint_across_the_180_meridian_stays_in_one_piece(self):
        self.assertEqual(L.unwrap_lons([179.9, -179.9, -179.9, 179.9]), [179.9, 180.1, 180.1, 179.9])
        self.assertEqual(L.unwrap_lons([-179.9, 179.9]), [-179.9, -180.1])

    def test_tiles_that_cannot_be_used_are_refused_with_a_reason(self):
        from rasterio.crs import CRS
        from rasterio.transform import from_origin
        crs = CRS.from_proj4(L.MOON_LONLAT_PROJ4)
        p16 = self._write("u16.tif", crs, from_origin(0, 0, 0.001, 0.001), np.full((64, 64), 1000, dtype=np.uint16))
        with self.assertRaisesRegex(ValueError, "8-bit"):
            L.Tile(p16)
        from PIL import Image
        plain = os.path.join(self.tmp, "plain.tif")
        Image.fromarray(np.full((64, 64), 9, dtype=np.uint8)).save(plain)
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with self.assertRaisesRegex(ValueError, "geo-referencing"):
                L.Tile(plain)
        # in a run these become error rows, the run goes on and returns 1
        ok = self._write("M123456789LE_ok.tif", crs, from_origin(10, 10, 0.0001, 0.0001))
        out = os.path.join(self.tmp, "out")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            code = run_essa.main(["--tiles", self.tmp, "--out", out, "--stub-detector", "--allow-other-sizes"])
        self.assertEqual(code, 1)
        st = {r["tile_id"]: r["status"] for r in rows_of(os.path.join(out, "tiles.csv"))}
        self.assertEqual(st["M123456789LE_ok"], "ok")
        self.assertEqual(st["u16"], "error")
        self.assertEqual(st["plain"], "error")
        self.assertTrue(os.path.basename(ok))

    def test_wrong_tile_size_is_an_error_unless_allowed(self):
        from rasterio.crs import CRS
        from rasterio.transform import from_origin
        self._write("M123456789RE_small.tif", CRS.from_proj4(L.MOON_LONLAT_PROJ4), from_origin(10, 10, 0.0001, 0.0001))
        out = os.path.join(self.tmp, "out")
        self.assertEqual(run_essa.main(["--tiles", self.tmp, "--out", out, "--stub-detector"]), 1)
        r = rows_of(os.path.join(out, "tiles.csv"))[0]
        self.assertEqual(r["status"], "error")
        self.assertIn("expected 2048x2048", r["error"])
        self.assertEqual(r["image_id"], "M123456789RE")

    def test_nodata_tag_is_used_when_present(self):
        from rasterio.crs import CRS
        from rasterio.transform import from_origin
        a = np.full((64, 64), 100, dtype=np.uint8)
        a[:, :16] = 255
        a[0:8, 32:40] = 0  # a shadow: valid when the tag says no-data is 255
        crs = CRS.from_proj4(L.MOON_LONLAT_PROJ4)
        tagged = L.Tile(self._write("tag.tif", crs, from_origin(0, 0, 0.001, 0.001), a, nodata=255))
        self.assertAlmostEqual(float(tagged.valid.mean()), 0.75)
        untagged = L.Tile(self._write("notag.tif", crs, from_origin(0, 0, 0.001, 0.001), a))
        self.assertAlmostEqual(float(untagged.valid.mean()), 1 - 64 / 4096)
        forced = L.Tile(self._write("forced.tif", crs, from_origin(0, 0, 0.001, 0.001), a), nodata_value=100)
        self.assertAlmostEqual(float(forced.valid.mean()), (16 * 64 + 64) / 4096)

    def test_image_ids(self):
        self.assertEqual(L.nac_image_id("m181545193re_r02_c01"), "M181545193RE")
        self.assertEqual(L.nac_image_id("M1097279479LC.map.tif"), "M1097279479LC")
        self.assertIsNone(L.nac_image_id("tile_0007"))
        self.assertEqual(L.image_id_for_tile("/data/M181545193RE/tile_0007.tif"), "M181545193RE")
        self.assertEqual(L.image_id_for_tile("/data/x/tile_0007.tif", "MOSAIC_A"), "MOSAIC_A")
        self.assertIsNone(L.image_id_for_tile("/data/x/tile_0007.tif"))

    def test_same_tile_name_in_two_folders(self):
        ids = L.assign_tile_ids(["/d/M111111111LE/t_0001.tif", "/d/M222222222RE/t_0001.tif", "/d/a/b.tif"])
        self.assertEqual(ids, ["M111111111LE__t_0001", "M222222222RE__t_0001", "b"])

    def test_cutout_window_stays_inside_the_tile(self):
        self.assertEqual(L.cutout_window(2048, 2048, (1000, 1000, 1020, 1030)), (882, 887, 256))
        self.assertEqual(L.cutout_window(2048, 2048, (0, 0, 10, 10)), (0, 0, 256))
        self.assertEqual(L.cutout_window(2048, 2048, (2040, 2040, 2048, 2048)), (1792, 1792, 256))
        self.assertEqual(L.cutout_window(2048, 2048, (100, 100, 1900, 1900)), (0, 0, 2048))
        self.assertEqual(L.cutout_window(2048, 2048, (500, 500, 700, 600))[2], 800)

    def test_surround_invalid_fraction(self):
        valid = np.ones((200, 200), dtype=bool)
        valid[90:110, 90:110] = False  # only inside the box
        self.assertEqual(L.surround_invalid_frac(valid, (90, 90, 110, 110)), 0.0)
        valid[:, 100:] = False
        self.assertAlmostEqual(L.surround_invalid_frac(valid, (90, 90, 110, 110)), 0.5, delta=0.01)


@unittest.skipUnless(HAVE_TORCH, "torch / torchvision not installed")
class TorchPath(unittest.TestCase):
    """The real network code path with random weights (no ESSA checkpoint needed)."""

    @classmethod
    def setUpClass(cls):
        import torch
        cls.tmp = tempfile.mkdtemp(prefix="skylight_infer_torch_")
        torch.manual_seed(0)
        cls.model = run_essa.build_essa_model()
        cls.ckpt = os.path.join(cls.tmp, "fake_essa_layout.pt")
        opt = torch.optim.SGD(cls.model.parameters(), lr=0.01, momentum=0.9)
        # same layout as a training checkpoint: weights under 'model_state_dict' plus other entries
        torch.save({"epoch": 1, "model_state_dict": cls.model.state_dict(),
                    "optimizer_state_dict": opt.state_dict(), "loss": 0.5}, cls.ckpt)
        cls.tiles = os.path.join(cls.tmp, "tiles")
        synth.make_tiles(cls.tiles, lon=PIT_LON, lat=PIT_LAT, n_rows=1, n_cols=1)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_network_is_the_one_essa_py_builds(self):
        m = self.model
        self.assertEqual(m.roi_heads.box_predictor.cls_score.out_features, 3)
        self.assertEqual(m.roi_heads.box_predictor.bbox_pred.out_features, 12)
        self.assertEqual(m.roi_heads.mask_predictor.mask_fcn_logits.out_channels, 91)
        self.assertEqual(tuple(m.transform.min_size), (800,))
        self.assertEqual(m.transform.max_size, 1333)
        self.assertEqual(m.roi_heads.nms_thresh, 0.5)
        self.assertEqual(m.roi_heads.detections_per_img, 100)
        # ESSA.py's own construction (without downloading ImageNet weights) has the same parameters
        from torchvision.models.detection import maskrcnn_resnet50_fpn_v2
        from torchvision.models.detection.faster_rcnn import FastRCNNPredictor
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ref = maskrcnn_resnet50_fpn_v2(weights_backbone=None, trainable_backbone_layers=5)
        ref.roi_heads.box_predictor = FastRCNNPredictor(ref.roi_heads.box_predictor.cls_score.in_features, num_classes=3)
        a, b = m.state_dict(), ref.state_dict()
        self.assertEqual(list(a.keys()), list(b.keys()))
        self.assertTrue(all(a[k].shape == b[k].shape for k in a))

    def test_nms_matches_essa_py_loop(self):
        import torch
        from torchvision.ops import box_iou, nms

        def essa_nms(boxes, scores, iou_threshold):  # transcription of ESSA.py's loop
            n = scores.numel()
            _, order = torch.sort(scores, descending=True)
            keep = torch.ones(n, dtype=torch.bool)
            ious = box_iou(boxes[order], boxes[order]).fill_diagonal_(0)
            for i in range(n):
                if keep[i]:
                    keep[torch.nonzero((ious[i, :] * keep) > iou_threshold)] = 0
            return order[keep]

        g = torch.Generator().manual_seed(3)
        for _ in range(20):
            xy = torch.rand(40, 2, generator=g) * 300
            wh = torch.rand(40, 2, generator=g) * 150 + 5
            boxes = torch.cat([xy, xy + wh], dim=1)
            scores = torch.rand(40, generator=g)
            self.assertEqual(essa_nms(boxes, scores, 0.5).tolist(), nms(boxes, scores, 0.5).tolist())

    def test_full_run_with_random_weights(self):
        out = os.path.join(self.tmp, "out")
        code = run_essa.main(["--tiles", self.tiles, "--out", out, "--weights", self.ckpt, "--device", "cpu",
                              "--threshold", "0.3", "--limit", "1", "--expect-md5", L.file_digests(self.ckpt)[0]])
        self.assertEqual(code, 0)
        info = load_json(os.path.join(out, "run_info.json"))
        self.assertEqual(info["detector"], "essa")
        self.assertFalse(info["weights"]["md5_matches_zenodo_record"])
        self.assertIn("model_state_dict", info["checkpoint_keys"])
        dets = rows_of(os.path.join(out, "detections.csv"))
        self.assertTrue(dets, "random weights should give some boxes over 0.3")
        tile = rows_of(os.path.join(out, "tiles.csv"))[0]
        nums = [float(v) for v in tile["wkt"].replace("POLYGON ((", "").replace("))", "").replace(",", " ").split()]
        for r in dets:
            self.assertGreaterEqual(float(r["confidence"]), 0.3)
            self.assertIn(r["class"], ("1", "2"))
            self.assertTrue(min(nums[0::2]) <= float(r["lon"]) <= max(nums[0::2]))
            self.assertTrue(min(nums[1::2]) <= float(r["lat"]) <= max(nums[1::2]))
            self.assertTrue(os.path.exists(os.path.join(out, r["cutout"])))
        # a higher threshold keeps exactly the higher-scoring part of the same run
        out2 = os.path.join(self.tmp, "out_high")
        cut = sorted(float(r["confidence"]) for r in dets)[len(dets) // 2] + 1e-5
        run_essa.main(["--tiles", self.tiles, "--out", out2, "--weights", self.ckpt, "--device", "cpu",
                       "--threshold", "%.6f" % cut, "--limit", "1", "--no-cutouts"])
        hi = rows_of(os.path.join(out2, "detections.csv"))
        expect = sorted((r["lon"], r["lat"]) for r in dets if float(r["confidence"]) >= cut + 1e-4)
        got = sorted((r["lon"], r["lat"]) for r in hi if float(r["confidence"]) >= cut + 1e-4)
        self.assertEqual(got, expect)

    def test_wrong_files_are_refused(self):
        import torch
        bad = os.path.join(self.tmp, "bad.pt")
        torch.save({"model_state_dict": {"not_a_layer": torch.zeros(3)}}, bad)
        with self.assertRaises(SystemExit):
            run_essa.main(["--tiles", self.tiles, "--out", os.path.join(self.tmp, "o1"), "--weights", bad])
        with self.assertRaises(SystemExit):
            run_essa.main(["--tiles", self.tiles, "--out", os.path.join(self.tmp, "o2"), "--weights", self.ckpt,
                           "--expect-md5", "zenodo"])
        with self.assertRaises(SystemExit):
            run_essa.main(["--tiles", self.tiles, "--out", os.path.join(self.tmp, "o3"),
                           "--weights", os.path.join(self.tmp, "missing.pt")])


if __name__ == "__main__":
    unittest.main()
