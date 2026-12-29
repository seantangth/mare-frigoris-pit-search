#!/usr/bin/env python3
"""Run the ESSA pit / skylight detector over a folder (or list) of GeoTIFF tiles and write
one detections table plus a small cut-out image per detection.

ESSA (Entrances to Sub-Surface Areas) is the Mask R-CNN of
    Le Corre, D., et al. (2025), "New candidate cave entrances on the Moon found using deep
    learning", Icarus 441, 116675.  Code: https://github.com/dlecorre387/Entrances-to-Sub-Surface-Areas
    (Apache-2.0).  Checkpoint: https://doi.org/10.5281/zenodo.15438463 (CC BY 4.0).

The model construction, the input scaling (8-bit grey / 255, one channel), the score filter
followed by class-agnostic NMS at IoU 0.5 and the 0.5 mask cut are taken from ESSA.py so that
the checkpoint behaves as published.  What this wrapper changes: no GDAL / OpenCV (rasterio
and Pillow instead), CPU or GPU and batch size as options, checkpoint loaded with
map_location and weights_only, a CSV table with a lon/lat point per detection instead of a
polygon shapefile, cut-out images, a table of the tiles scanned, and resume.
See NOTICE.md and README.md in this folder.

Example:
    python run_essa.py --tiles tiles/ --weights ESSA_ResNet50FPN_best_version.pt --out out/marius
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import inferlib as L  # noqa: E402

WRAPPER_VERSION = "0.1.0"
ZENODO_MD5 = "b49c17eae6d7f217fa3df14f5f4ac8e5"  # as listed on the Zenodo record page for the .pt file


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_argument_group("input")
    src.add_argument("--tiles", help="folder of GeoTIFF tiles (searched recursively)")
    src.add_argument("--tile-list", help="text file with one tile path per line, or CSV with a tile_path column")
    src.add_argument("--image-id", help="source image id for every tile (default: NAC id found in the "
                                        "tile file name or its folder name)")
    src.add_argument("--tile-size", type=int, default=2048, help="expected tile width and height in pixels [2048]")
    src.add_argument("--allow-other-sizes", action="store_true",
                     help="run tiles that are not tile-size squares (the model rescales every tile to 800 px, "
                          "so other sizes change the scale it sees; not how ESSA was trained)")
    src.add_argument("--nodata-value", type=float, default=None,
                     help="pixel value that means no data (default: the GeoTIFF's own tag or mask, else 0)")
    src.add_argument("--min-valid-frac", type=float, default=0.01,
                     help="skip tiles with less than this share of valid pixels [0.01]")
    src.add_argument("--limit", type=int, default=None, help="only the first N tiles (for a quick try)")

    mod = ap.add_argument_group("model")
    mod.add_argument("--weights", help="path to ESSA_ResNet50FPN_best_version.pt")
    mod.add_argument("--expect-md5", default=None,
                     help="stop if the weights file's md5 differs (use 'zenodo' for the value on the record page)")
    mod.add_argument("--trust-checkpoint", action="store_true",
                     help="load the checkpoint with full pickle if the safe loader refuses it; only for a "
                          "file whose md5 matches the Zenodo record")
    mod.add_argument("--device", default="auto", help="auto, cpu, cuda, cuda:0, mps [auto = cuda if present else cpu]")
    mod.add_argument("--batch-size", type=int, default=1, help="tiles per forward pass [1, as ESSA.py]")
    mod.add_argument("--threshold", type=float, default=0.5,
                     help="keep detections with confidence >= this [0.5]. ESSA.py's default and the paper's "
                          "survey used 0.8; 0.5 keeps the lower ones for the scoring script's threshold sweep")
    mod.add_argument("--nms-iou", type=float, default=0.5, help="class-agnostic NMS IoU [0.5, as ESSA.py]")
    mod.add_argument("--mask-threshold", type=float, default=0.5, help="mask probability cut [0.5, as ESSA.py]")
    mod.add_argument("--stub-detector", action="store_true",
                     help="TEST ONLY: replace ESSA by a dark-blob finder (no torch, no weights) to try the "
                          "pipeline on synthetic tiles")

    out = ap.add_argument_group("output")
    out.add_argument("--out", required=True, help="output folder")
    out.add_argument("--resume", action="store_true", help="continue a run in --out, skipping tiles already done")
    out.add_argument("--overwrite", action="store_true", help="start over in --out, replacing earlier tables")
    out.add_argument("--no-cutouts", action="store_true", help="do not write cut-out images")
    out.add_argument("--no-marked-cutouts", action="store_true", help="skip the copies with the box drawn")
    out.add_argument("--cutout-min-px", type=int, default=256, help="smallest cut-out window in tile pixels [256]")
    out.add_argument("--cutout-pad", type=float, default=4.0, help="cut-out window = this x longest box side [4]")
    out.add_argument("--cutout-out-px", type=int, default=512,
                     help="cut-outs are resized to this many pixels a side; 0 keeps tile pixels [512]")
    out.add_argument("--drop-surround-invalid-above", type=float, default=None,
                     help="drop detections whose surroundings are more than this share no-data (default: keep all)")
    args = ap.parse_args(argv)
    if not args.tiles and not args.tile_list:
        ap.error("give --tiles and/or --tile-list")
    if not args.stub_detector and not args.weights:
        ap.error("--weights is required (unless --stub-detector)")
    if args.resume and args.overwrite:
        ap.error("--resume and --overwrite exclude each other")
    if args.batch_size < 1:
        ap.error("--batch-size must be at least 1")
    return args


# ------------------------------------------------------------------ model
def build_essa_model():
    """Same network as ESSA.py: torchvision Mask R-CNN v2 (ResNet50 + FPN), box head for
    3 classes (background, skylight, pit), mask head left at torchvision's default 91 outputs,
    default input transform (every tile is rescaled so its short side is 800 px).
    ESSA.py asks for ImageNet backbone weights before loading its checkpoint; they are
    overwritten by the checkpoint, so none are downloaded here."""
    from torchvision.models.detection import maskrcnn_resnet50_fpn_v2
    from torchvision.models.detection.faster_rcnn import FastRCNNPredictor

    model = maskrcnn_resnet50_fpn_v2(weights=None, weights_backbone=None)
    in_features = model.roi_heads.box_predictor.cls_score.in_features
    model.roi_heads.box_predictor = FastRCNNPredictor(in_features, num_classes=3)
    return model


def load_checkpoint(model, path, trust=False):
    import pickle

    import torch

    try:
        ckpt = torch.load(path, map_location="cpu", weights_only=True)
    except (pickle.UnpicklingError, RuntimeError) as exc:
        if not trust:
            raise SystemExit(
                "The safe loader refused this checkpoint (%s).\nIf its md5 matches the Zenodo record, "
                "run again with --trust-checkpoint." % str(exc).splitlines()[0])
        ckpt = torch.load(path, map_location="cpu", weights_only=False)
    state = ckpt["model_state_dict"] if isinstance(ckpt, dict) and "model_state_dict" in ckpt else ckpt
    try:
        model.load_state_dict(state, strict=True)
    except (RuntimeError, AttributeError, TypeError) as exc:
        raise SystemExit("This file does not fit the ESSA network: %s" % str(exc)[:600])
    return sorted(k for k in ckpt.keys()) if isinstance(ckpt, dict) and "model_state_dict" in ckpt else []


class EssaDetector:
    name = "essa"

    def __init__(self, weights, device, threshold, nms_iou, mask_threshold, trust=False):
        import torch

        self.torch = torch
        if device == "auto":
            device = "cuda" if torch.cuda.is_available() else "cpu"
        self.device = torch.device(device)
        self.threshold, self.nms_iou, self.mask_threshold = threshold, nms_iou, mask_threshold
        self.model = build_essa_model()
        self.checkpoint_keys = load_checkpoint(self.model, weights, trust)
        # The network drops boxes scoring under 0.05 by itself. Raising that floor to our own
        # threshold gives the same detections (lower-scoring boxes never suppress higher ones)
        # and saves building masks that would be thrown away.
        self.model.roi_heads.score_thresh = max(0.0, min(threshold, 0.999999) - 1e-6)
        self.model.to(self.device).eval()

    def detect(self, arrays):
        """arrays: list of uint8 (H, W). Returns per tile a list of (box, score, label, mask_bool)."""
        torch = self.torch
        from torchvision.ops import nms

        # ESSA.py: image / 255 as a single-channel float32 tensor; the model's own
        # normalisation broadcasts it to three channels.
        images = [torch.as_tensor(np.expand_dims(a / 255, axis=0), dtype=torch.float32, device=self.device)
                  for a in arrays]
        with torch.inference_mode():
            outputs = self.model(images)
        results = []
        for out in outputs:
            keep = out["scores"] >= self.threshold
            boxes, scores, labels, masks = out["boxes"][keep], out["scores"][keep], out["labels"][keep], out["masks"][keep]
            if scores.numel() > 1:
                order = nms(boxes, scores, self.nms_iou)  # class-agnostic, highest score first
                boxes, scores, labels, masks = boxes[order], scores[order], labels[order], masks[order]
            masks = (masks[:, 0] >= self.mask_threshold).cpu().numpy()
            boxes, scores, labels = boxes.cpu().numpy(), scores.cpu().numpy(), labels.cpu().numpy()
            results.append([(boxes[j], float(scores[j]), int(labels[j]), masks[j]) for j in range(len(scores))])
        return results


class StubDetector:
    """TEST ONLY. Finds dark blobs on synthetic tiles so that geo-referencing, tables and
    cut-outs can be tried without torch or the ESSA weights. Not a pit detector."""
    name = "stub-dark-blob (test only, not ESSA)"
    device = "cpu"
    checkpoint_keys = []

    def __init__(self, dark_below=30, min_px=20):
        self.dark_below, self.min_px = dark_below, min_px

    def detect(self, arrays):
        results = []
        for a in arrays:
            dark = (a < self.dark_below) & (a > 0)
            todo = set(zip(*np.nonzero(dark)))
            dets = []
            while todo:
                seed = todo.pop()
                comp, stack = [seed], [seed]
                while stack:
                    r, c = stack.pop()
                    for nb in ((r + 1, c), (r - 1, c), (r, c + 1), (r, c - 1)):
                        if nb in todo:
                            todo.remove(nb)
                            comp.append(nb)
                            stack.append(nb)
                if len(comp) < self.min_px:
                    continue
                rr = np.array([p[0] for p in comp])
                cc = np.array([p[1] for p in comp])
                mask = np.zeros(a.shape, dtype=bool)
                mask[rr, cc] = True
                box = np.array([cc.min(), rr.min(), cc.max() + 1, rr.max() + 1], dtype=float)
                dets.append((box, 0.99, 1, mask))
            dets.sort(key=lambda d: (d[0][1], d[0][0]))
            results.append(dets)
        return results


# ------------------------------------------------------------------ run
def versions():
    v = {"python": platform.python_version(), "numpy": np.__version__}
    for mod in ("torch", "torchvision", "rasterio", "PIL"):
        try:
            v[mod] = __import__(mod).__version__
        except Exception:  # not installed (stub runs need no torch)
            v[mod] = None
    return v


def main(argv=None):
    args = parse_args(argv)
    t_start = time.time()
    paths = L.list_tiles(args.tiles, args.tile_list)
    if not paths:
        raise SystemExit("no .tif / .tiff tiles found")
    tile_ids = L.assign_tile_ids(paths)
    if args.limit:
        paths, tile_ids = paths[:args.limit], tile_ids[:args.limit]

    os.makedirs(args.out, exist_ok=True)
    det_path = os.path.join(args.out, "detections.csv")
    tile_path = os.path.join(args.out, "tiles.csv")
    done = {}
    if os.path.exists(det_path) or os.path.exists(tile_path):
        if args.overwrite:
            for p in (det_path, tile_path):
                if os.path.exists(p):
                    os.remove(p)
        elif args.resume:
            tile_rows = [r for r in L.read_rows(tile_path) if r.get("status") != "error"]
            done = {r["tile_id"]: r for r in tile_rows}
            # detections of a tile that was cut off before its tiles.csv row was written are dropped
            det_rows = [r for r in L.read_rows(det_path) if r.get("tile_id") in done]
            L.write_rows(tile_path, L.TILE_COLUMNS, tile_rows)
            L.write_rows(det_path, L.DETECTION_COLUMNS, det_rows)
        else:
            raise SystemExit("%s already holds a run: add --resume to continue it or --overwrite to replace it"
                             % args.out)

    weights_info = None
    if args.stub_detector:
        detector = StubDetector()
        print("TEST ONLY: stub dark-blob detector in place of ESSA", flush=True)
    else:
        if not os.path.exists(args.weights):
            raise SystemExit("weights file not found: %s" % args.weights)
        md5, sha = L.file_digests(args.weights)
        expect = ZENODO_MD5 if args.expect_md5 == "zenodo" else args.expect_md5
        weights_info = {"file": os.path.basename(args.weights), "bytes": os.path.getsize(args.weights),
                        "md5": md5, "sha256": sha, "md5_matches_zenodo_record": md5 == ZENODO_MD5}
        print("weights md5 %s (%s the Zenodo record's value)" % (
            md5, "matches" if md5 == ZENODO_MD5 else "DIFFERS from"), flush=True)
        if expect and md5 != expect.lower():
            raise SystemExit("weights md5 is %s, expected %s" % (md5, expect))
        detector = EssaDetector(args.weights, args.device, args.threshold, args.nms_iou,
                                args.mask_threshold, args.trust_checkpoint)
    print("detector: %s on %s | %d tiles (%d already done) | threshold %g" % (
        detector.name, detector.device, len(paths), sum(1 for t in tile_ids if t in done), args.threshold), flush=True)

    det_out = L.Appender(det_path, L.DETECTION_COLUMNS)
    tile_out = L.Appender(tile_path, L.TILE_COLUMNS)
    counts = {"ok": 0, "skipped_empty": 0, "error": 0, "detections": 0, "dropped_surround_invalid": 0}
    no_image_id = 0
    todo = [(p, t) for p, t in zip(paths, tile_ids) if t not in done]
    t_loop = time.time()

    def flush_batch(batch):
        if not batch:
            return
        t0 = time.time()
        try:
            results = detector.detect([b["tile"].array for b in batch])
        except Exception as exc:  # e.g. out of memory: report on every tile of the batch
            for b in batch:
                b["row"].update(status="error", error="detector: %s" % str(exc)[:300])
                tile_out.write(b["row"])
                counts["error"] += 1
            return
        per_tile = (time.time() - t0) / len(batch)
        for b, dets in zip(batch, results):
            tile, row = b["tile"], b["row"]
            n_kept = n_empty = 0
            for box, score, label, mask in dets:
                if mask is not None and not mask.any():
                    n_empty += 1  # ESSA.py writes nothing for an empty mask
                    continue
                geo = L.describe_detection(tile, box, mask)
                if (args.drop_surround_invalid_above is not None
                        and float(geo["surround_invalid_frac"]) > args.drop_surround_invalid_above):
                    counts["dropped_surround_invalid"] += 1
                    continue
                n_kept += 1
                det_id = "%s_d%03d" % (row["tile_id"], n_kept)
                rec = {"det_id": det_id, "image_id": row["image_id"], "tile_id": row["tile_id"],
                       "confidence": "%.4f" % score, "class": label,
                       "class_name": L.CLASS_NAMES.get(label, "class%d" % label)}
                rec.update(geo)
                if not args.no_cutouts:
                    clean = os.path.join("cutouts", det_id + ".png")
                    marked = None if args.no_marked_cutouts else os.path.join("cutouts_marked", det_id + ".png")
                    side, scale = L.save_cutouts(
                        tile.array, [float(v) for v in box], os.path.join(args.out, clean),
                        os.path.join(args.out, marked) if marked else None,
                        args.cutout_min_px, args.cutout_pad, args.cutout_out_px)
                    rec.update(cutout=clean, cutout_marked=marked or "", cutout_side_px=side,
                               cutout_m_per_px="%.4f" % (float(geo["m_per_px"]) / scale))
                det_out.write(rec)
            row.update(status="ok", n_detections=n_kept, n_empty_mask=n_empty, seconds="%.2f" % per_tile)
            tile_out.write(row)
            counts["ok"] += 1
            counts["detections"] += n_kept

    batch = []
    for i, (path, tile_id) in enumerate(todo, 1):
        image_id = L.image_id_for_tile(path, args.image_id)
        if image_id is None:
            image_id, no_image_id = tile_id, no_image_id + 1
        row = {"tile_id": tile_id, "image_id": image_id, "tile_path": path, "n_detections": 0, "n_empty_mask": 0}
        try:
            tile = L.Tile(path, nodata_value=args.nodata_value)
            if (tile.width, tile.height) != (args.tile_size, args.tile_size) and not args.allow_other_sizes:
                raise ValueError("tile is %dx%d, expected %dx%d (see --allow-other-sizes)" % (
                    tile.width, tile.height, args.tile_size, args.tile_size))
            mx, my = tile.m_per_px(tile.width / 2.0, tile.height / 2.0)
            lon, lat = tile.pixel_to_lonlat([tile.width / 2.0], [tile.height / 2.0])
            row.update(width=tile.width, height=tile.height, valid_frac="%.4f" % float(tile.valid.mean()),
                       m_per_px="%.4f" % ((mx + my) / 2.0), center_lon="%.7f" % lon[0],
                       center_lat="%.7f" % lat[0], wkt=tile.footprint_wkt())
        except Exception as exc:
            row.update(status="error", error=str(exc)[:300])
            tile_out.write(row)
            counts["error"] += 1
            print("  error %s: %s" % (tile_id, row["error"]), flush=True)
            continue
        if float(row["valid_frac"]) < args.min_valid_frac:
            row.update(status="skipped_empty")
            tile_out.write(row)
            counts["skipped_empty"] += 1
            continue
        if batch and (len(batch) >= args.batch_size or batch[0]["tile"].array.shape != tile.array.shape):
            flush_batch(batch)
            batch = []
        batch.append({"tile": tile, "row": row})
        if len(batch) >= args.batch_size:
            flush_batch(batch)
            batch = []
        if i % 20 == 0 or i == len(todo):
            el = time.time() - t_loop
            print("  %d / %d tiles, %d detections, %.1f s per tile" % (i, len(todo), counts["detections"], el / i),
                  flush=True)
    flush_batch(batch)
    det_out.close()
    tile_out.close()

    # files the scoring script can take as they are
    tile_rows = L.read_rows(tile_path)
    ok_rows = [r for r in tile_rows if r.get("status") == "ok"]
    L.write_rows(os.path.join(args.out, "footprints_scanned.csv"), ["image_id", "tile_id", "wkt"], ok_rows)
    with open(os.path.join(args.out, "scanned_images.txt"), "w", encoding="utf-8") as f:
        for iid in sorted({r["image_id"] for r in ok_rows}):
            f.write(iid + "\n")
    n_det_total = len(L.read_rows(det_path))
    info = {
        "wrapper": "skylight/infer/run_essa.py", "wrapper_version": WRAPPER_VERSION,
        "model": "ESSA (Le Corre et al. 2025), https://github.com/dlecorre387/Entrances-to-Sub-Surface-Areas, "
                 "checkpoint https://doi.org/10.5281/zenodo.15438463",
        "detector": detector.name, "device": str(detector.device), "weights": weights_info,
        "checkpoint_keys": detector.checkpoint_keys,
        "args": {k: v for k, v in sorted(vars(args).items())},
        "versions": versions(),
        "tiles_listed": len(paths), "tiles_done_before_this_run": len(done),
        "this_run": counts, "tiles_without_nac_id_in_name": no_image_id,
        "totals": {"tiles_ok": len(ok_rows),
                   "tiles_skipped_empty": sum(1 for r in tile_rows if r.get("status") == "skipped_empty"),
                   "tiles_error": sum(1 for r in tile_rows if r.get("status") == "error"),
                   "images": len({r["image_id"] for r in ok_rows}), "detections": n_det_total},
        "seconds": round(time.time() - t_start, 1),
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    with open(os.path.join(args.out, "run_info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=2, ensure_ascii=False)
    print("done: %(tiles_ok)d tiles scanned, %(tiles_skipped_empty)d empty, %(tiles_error)d errors, "
          "%(images)d images, %(detections)d detections" % info["totals"], flush=True)
    if no_image_id:
        print("note: %d tiles had no NAC id in their name; their tile id was used as image id "
              "(give --image-id or name tiles after the image)" % no_image_id, flush=True)
    print("tables in %s" % os.path.abspath(args.out), flush=True)
    return 1 if info["totals"]["tiles_error"] else 0


if __name__ == "__main__":
    sys.exit(main())
