# Credits and licences for skylight/infer

This folder runs **ESSA (Entrances to Sub-Surface Areas)**, a Mask R-CNN that detects pits and
skylights in LROC NAC images. ESSA is not our work.

- Paper: Le Corre, D., Mason, N., Bernard-Salas, J., Mary, D., Cox, N. (2025), "New candidate cave
  entrances on the Moon found using deep learning", *Icarus* 441, 116675,
  https://doi.org/10.1016/j.icarus.2025.116675. Cite it in anything that uses these detections.
- Code: https://github.com/dlecorre387/Entrances-to-Sub-Surface-Areas, file `ESSA.py`
  (commit 8ab04b2, 2025-05-16), licensed under the Apache License 2.0. A copy of that licence is in
  `LICENSE-ESSA-Apache-2.0.txt`.
- Checkpoint `ESSA_ResNet50FPN_best_version.pt` and detection shapefiles:
  https://doi.org/10.5281/zenodo.15438463, Creative Commons Attribution 4.0 (as shown on the record
  page). The checkpoint is **not** stored in this repository; anyone passing it on must keep the attribution.

## What was taken from ESSA.py, and what was changed

`run_essa.py` was written for RimSight after reading `ESSA.py`. These parts follow it, so that the
published checkpoint behaves as its authors intended:

- the network: torchvision `maskrcnn_resnet50_fpn_v2`, box predictor replaced by a 3-class
  `FastRCNNPredictor`, everything else at torchvision defaults;
- the input: 8-bit grey tile divided by 255, passed as a one-channel float tensor;
- the post-processing: score filter, then class-agnostic non-maximum suppression at IoU 0.5,
  masks cut at 0.5, detections with an empty mask not written;
- the output frame: longitude / latitude on a sphere of radius 1,737,400 m;
- the class numbers: 1 = skylight, 2 = pit.

Changes made here (2026-12-21):

- tiles are read with rasterio and cut-outs written with Pillow; GDAL and OpenCV are not needed;
- the ImageNet backbone weights that `ESSA.py` requests before loading its checkpoint are not
  downloaded (the checkpoint overwrites them);
- the checkpoint is loaded with `map_location="cpu"` and `weights_only=True`, and must fit the network exactly;
- device, batch size, thresholds and all paths are options; the default score threshold is 0.5 instead of 0.8;
- the result is a CSV with one lon/lat point per detection (mask centroid) and sizes in metres, not a
  polygon shapefile; confidence is written as 0 to 1, not 0 to 100;
- added: source image id and tile id per detection, cut-out images, a table of scanned tiles with
  their footprints, skipping of empty tiles, resume, a run record with file checksums and versions.

The other files in this folder (`inferlib.py`, `check_near.py`, `make_synthetic_tiles.py`, tests) are new.
