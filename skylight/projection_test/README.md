# Test without map projection

Does ESSA give more detections in Mare Frigoris if the images are not map-projected first?

Wagner and Robinson ([2026](https://www.hou.usra.edu/meetings/mapsitapril2026/pdf/6034.pdf)) ran ESSA on 861
randomly selected images of eastern Mare Frigoris (0-40°E, 50-65°N; incidence 52-73°). They found no pits, and
about four false positives per image at incidence 53-62°, with more in some images above about 62°: about 7-13 at
62-70°, read by eye from the averages in their Fig. 2c. Our survey gave 0.8 raw detections per image at 53-62° (121 in
157 images) and 1.4 at 62-70° (130 in 93), so the gap is not smaller at high incidence. Two differences are known: their images were
not map-projected, and they were finer than 0.6 m/px. Their abstract does not state the confidence limit, the
stretch or any resampling. This test looks at the first difference only, **in this pipeline. It does not
reproduce their run**, or that of any other group.

The images, the comparison and its wording were fixed on 2026-12-28 before any unprojected image was made
(top of `choose_images.py` and `analyse.py`). The run took place the same day.

## What was compared

| Name | Pixels | Difference from the survey |
|---|---|---|
| `p` | the survey: map-projected, 1.5 m/px, north up | |
| `u15`, main | not projected, resized to 1.5 m/px, mirrored so that north is up and east is right | the warp only: a turn of some degrees, small shifts from terrain, interpolation, and where the tile edges fall |
| `unat`, secondary | the camera's native pixels, neither resized nor mirrored | the same, plus pixel size, pixel shape and orientation, which this test cannot tell apart |

The 8-bit stretch is the same in all three. For `p` the detections of the survey were used. Its tiles were made
again as a check, and for four images ESSA was run on them again with identical detections.

Images: 50 survey images of Mare Frigoris, drawn at random in three equal bands of incidence without looking at
their detections, and all 33 low-sun images (34 views) of the 17 known mare pits of the
[first round](../validation/README.md).

## Result

| 50 Frigoris images | Raw detections | Ratio to the survey (95% interval) |
|---|---|---|
| Projected (the survey) | 49 | |
| **Not projected, 1.5 m/px** | **55** | **1.1 (0.9-1.5): no difference shown** |
| Not projected, native pixels | 79 | 1.6 (1.1-2.6) |

| 34 views of known mare pits | Found |
|---|---|
| Projected (the survey) | 30 |
| Not projected, 1.5 m/px | 28 |
| Not projected, native pixels | 30: two lost, two gained |

Raw detections are those of both classes at a confidence of 0.5 or more, before merging. Native pixels of these
50 images are 0.5 to 1.5 m across.

**What this says about the gap.** Map projection alone does not explain it in our pipeline: without the projection
and at the same pixel size, the count hardly changes. Native pixels give more detections. The finer pixel scale of
Wagner and Robinson was hardly tested, since only 4 of the 50 images are finer than 0.6 m/px, so the gap remains
unexplained.

**The new detections were not inspected.** They are detections, not false positives or candidates.

**Seen afterwards (post hoc), not part of the plan: incidence 53-62° only.** Of the 50 images, 31 have an
incidence of 53-62°. They gave 0.7 raw detections per image in the survey, 0.7 at 1.5 m/px (ratio 1.0, 0.7-1.6) and
1.6 in native pixels (ratio 2.3, 1.4-4.4). Native pixels may thus account for part of the gap to about four per
image, but not for all of it here. The group is small and was not chosen beforehand.

The plan was written when only the [slides](https://www.hou.usra.edu/meetings/mapsitapril2026/presentations/Thursday/0920_Wagner.pdf)
of that talk were known to us. They give about 8000 false positives, or 9.3 per image over all incidences, and that is
the figure `analyse.py` and `result.json` compare with.

**Seen afterwards (post hoc), not part of the plan: which detections return.** The detections are not the same ones. Of the 49 in the survey, 30
came back at 1.5 m/px and 20 in native pixels, by the merging rule of the survey; 25 and 59 others were new. Of
the 30 views in which a known pit had been found, 28 were found again either way. Most of these pits were used
to train ESSA and they differ in size from the detections, so this is a hint and no more.

## Files

| File | Use |
|---|---|
| `choose_images.py` | draws the images: `--release . --out lists` |
| `nac_projection_test.py` | makes the unprojected tiles; called like `../preprocess/nac_preprocess.py`, whose steps it runs unchanged. Needs the same ISIS and GDAL |
| `analyse.py` | the comparison, from the full output of the jobs |
| `check_projection_test.py` | counts and compares again from the released tables. Python 3 only |
| `test_analyse.py` | tests `analyse.py` with invented results |

```sh
python3 skylight/projection_test/check_projection_test.py
```

The tables are in [data/projection_test/](../../data/projection_test/), columns in
[data/README.md](../../data/README.md). ESSA was run with `skylight/infer/` as in the survey, threshold 0.5. Not included:
the job scripts that handle several images at once, the tables of all 10,133 tiles, and the offline test of
the tile script, which needs those job scripts. Only file paths and usage texts were changed for this release.
