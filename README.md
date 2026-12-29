# Detection sensitivity and a density limit for lunar pits in eastern Mare Frigoris: data and code

Detections, image lists and scripts behind the abstract "Detection Sensitivity and a Density Limit for Lunar
Pits in Eastern Mare Frigoris" (Tze-Hsiang Tang, prepared for the 58th Lunar and Planetary Science
Conference, 2027).

The public ESSA detector (Le Corre et al., 2025) was run on 253 LROC NAC images of two areas: a box at
52-55°N, 25-31°E (54 images) and the mare inside 50-60°N, 11-25°E (199 images). Together they hold
about 44,000 km² of mare. **No credible pit or skylight candidate was found in these images.** That is a
statement about these images, not proof that the area has no pits; see [Limits](#limits). Of the 78
detections that were inspected, 60 were judged to be impact craters and 18 boulders. The positions of all
of them are in [data/inspection.csv](data/inspection.csv), so that anyone can check. The [tests](#tests)
on known and synthetic pits show what the search can and cannot find.

This is not the first ESSA search of Mare Frigoris. Wagner and Robinson
([2026](https://www.hou.usra.edu/meetings/mapsitapril2026/pdf/6034.pdf)) ran ESSA on 861 randomly selected,
unprojected NAC images of eastern Mare Frigoris (0-40°E, 50-65°N; finer than 0.6 m/px; incidence 52-73°). They
found no pits, and about four false positives per image at incidence 53-62°.

ESSA is the work of its authors, not ours. Its weights are not stored here; get them from
[Zenodo](https://doi.org/10.5281/zenodo.15438463).

## Result in numbers

| | Eastern box images | Western area images | Both |
|---|---|---|---|
| Images | 54 | 199 | 253 |
| Tiles of 2048 x 2048 pixels | 3426 | 12,153 | 15,579 |
| Merged detections, confidence ≥ 0.5 | 72 (7 skylight class, 65 pit class) | 154 (58, 96) | 226 (65, 161) |
| Primary detections, confidence ≥ 0.8 | 53 (5, 48) | 111 (41, 70) | 164 (46, 118) |
| Primary detections per image | 0.98 | 0.56 | 0.65 |
| Mare searched | 9845 km² | 34,142 km² | about 44,000 km² |
| Merged detections in that mare | 53 | 113 | 166 |
| Primary detections in that mare | 42 | 82 | 124 |
| Primary detections per 1000 km² of mare | 4.3 | 2.4 | 2.8 |

A 200th image of the western area, M1274097584RE, failed in processing twice and was not scanned. The
images cover more than 99% of the mare in the box and 99.6% of the mare in the western area. They reach beyond
both and hold about 67,400 km² in all. "Skylight" and "pit" are the names of ESSA's two output classes,
not our interpretation.

Check these numbers yourself, with Python 3 and nothing to install:

```sh
python3 skylight/count_detections.py
```

## Inspection

One person, the author, inspected every skylight-class detection, and every pit-class detection smaller
than 500 m, against the ESSA definition of a skylight (no raised rim, steep or overhanging walls,
pronounced shadow). That makes 78, or 0.31 per image: 65 of the skylight class and 13 of the pit class. The other 148 are
pit-class detections of 500 m or more; they were counted, not assessed.

These counts are for whole images, which reach beyond the searched mare. Inside it lie 49 of the 78: 38
impact craters and 11 boulders.

| Detections | First verdict | Final verdict |
|---|---|---|
| 48 | impact crater | impact crater |
| 14 | boulder | boulder |
| 6 | skylight | impact crater |
| 6 | unclear | impact crater |
| 4 | unclear | boulder |

**The rule was widened once.** At first only pit-class detections narrower than 300 m were inspected, 68
detections in all. The limit went up to 500 m on 2026-12-25; the ten detections this added were all judged
to be impact craters. They are marked in the `note` column.

**What was blind and what was not.** The first verdicts on 60 western detections were given without
seeing the ESSA confidence. The verdicts on the eight eastern detections of the first round, on the ten
added later, and every later change, do not count as blind.

**What changed.** Fifteen western detections were looked at again in one to four other NAC images
taken under a higher sun, six of them also in calibrated I/F values, because the 8-bit stretch clips
deep shadow. All six that had passed the first inspection as skylights turned out to be small craters.
So did four of the eight that had been unclear, and five craters stayed craters. One of these five is C066,
re-examined after the reader test because it is closest in size to the two pits missed there. The other four unclear
ones were settled as boulders from the survey image alone. In the eastern images, two detections were
unclear at first and settled as craters.

**Where the evidence is weaker:**

- **C014** is the least certain. It has bright rays, but its shadow suggests a depth of about 0.3 of its
  diameter (a rough estimate), deeper than usual for a small crater.
- **C034** was called a skylight at first. The sun is only 2° higher in its comparison images, against
  10° to 12° in the best image of each of the other five.
- **C015, C033, C045 and C047** were unclear at first and are called boulders without an image under
  other light.

`data/inspection.csv` gives, for each of the 78, the position, the first and the final verdict, the
comparison images and the reason.

## Tests

[skylight/validation/README.md](skylight/validation/README.md) describes the tests and their limits; the
tables are in `data/validation/`.

| Test | Result |
|---|---|
| 17 known mare pits, single images at the survey's incidence (53-70°) | found in 30 of 34 views; 83% as a mean over pits (95% interval 58-97%) |
| the five of them not used to train ESSA | 73% (23-99%); two of the five are finds of ESSA itself, the other three alone give 67% |
| 24 pits in impact melt | 2 found |
| 7980 synthetic pits in survey tiles, by inner diameter | 17% at 15 m, 57% at 25 m, 89% at 40 m, 95-97% at 60-180 m |
| known mare pits recognised by the reader in unlabelled cut-outs | 14 of 16 (88%, 62-98%) |
| detections not in the Pit Atlas that the reader called a pit | 1 of 12 never seen before (unresolved, not in Mare Frigoris), 0 of 20 seen before |

With these numbers, and if pits occur independently (Poisson) and recovery is the same everywhere in the area
(84% times the reader's 88%), the survey limits pits like the known mare pits to fewer than 0.09 per 1000 km² (95%),
about 31 times their mean density in all maria. At that mean density only 0.1 pit is expected in the
searched area, so **the search does not show that Mare Frigoris lacks pits.**

The reader test was **not fully blind**: the reader is the author, knew roughly how many pits the set held,
and had seen the 20 survey detections before.

**Second light.** 35 further images of the eastern box raised the share seen under two clearly different
illuminations from roughly 40% to 85%, an estimate that depends on how partly valid tiles are counted. ESSA
gave 35 detections in them. Six are new and meet the inspection rule, three inside the box and three south of
it in the same images; the author judged all six to be craters. This was a search for new detections, not a test of
whether the survey detections appear again under other light. These images are not part of the 253, and their
detections are not in the counts above.

```sh
python3 skylight/validation/check_validation.py
```

scores the tests again and checks the numbers, with Python 3 and nothing to install.

## Without map projection

Our survey gave fewer detections per image than Wagner and Robinson report, at low and at high incidence:

| Incidence | Wagner and Robinson, false positives per image | This survey, raw detections per image |
|---|---|---|
| 53-62° | about 4 | 0.8 (121 in 157 images) |
| 62-70° | about 7-13, read by eye from their Fig. 2c | 1.4 (130 in 93 images) |

The gap is not smaller above 62°. Their images were unprojected. To see whether map projection matters in our
pipeline, 50 of the survey images and 33 images of known mare pits were run again without it. The plan was fixed before the results.

| 50 Frigoris images | Raw detections | Ratio (95% interval) |
|---|---|---|
| Projected (the survey) | 49 | |
| Not projected, 1.5 m/px (main comparison) | 55 | 1.1 (0.9-1.5) |
| Not projected, native pixels (secondary) | 79 | 1.6 (1.1-2.6) |

The main comparison shows no difference, so map projection alone does not explain the gap in our pipeline. Native
pixels gave more detections. The finer pixel scale of Wagner and Robinson was hardly tested, since only 4 of the
50 images are finer than 0.6 m/px, and the gap remains unexplained. Looked at afterwards (post hoc), the ratio for native pixels is 2.3 (1.4-4.4) in the 31 images at
53-62°, so native pixels may account for part of it. The new detections were not inspected, and they are not in the counts above. This does not
reproduce the run of Wagner and Robinson or of any other group;
[skylight/projection_test/README.md](skylight/projection_test/README.md) has the details.

```sh
python3 skylight/projection_test/check_projection_test.py
```

## First check on a known pit

Before the survey, the same scripts were run on NAC image M181545193RE, one of the images in which
ESSA's authors detected the South Marius Hills Pit. ESSA found the pit again: skylight class,
confidence 0.990, about 30 m from the position they published. The 66 tiles gave four more detections,
all pit class and 0.8 to 2.4 km across, which were not assessed. This repeats a published detection; it is not an independent test.

```sh
python3 skylight/infer/check_near.py --detections data/marius_hills/detections.csv --lon -56.9322 --lat 13.0188
```

## Files

| Path | Content |
|---|---|
| `data/images.csv` | the 253 images and the one that failed: illumination, resolution, download address, tiles and detections per image, 8-bit stretch limits |
| `data/tiles_scanned.csv` | all 15,579 tiles, with extent and share of valid pixels, including those without a detection |
| `data/detections_raw.csv` | the 253 detections as ESSA gave them, confidence ≥ 0.5 (that there are as many as images is chance) |
| `data/detections_merged.csv` | the same after merging repeats of one feature: 226 rows |
| `data/inspection.csv` | the 78 inspected detections, first and final verdicts |
| `data/images_qualifying_489.csv` | all 489 images that meet the selection criteria in the eastern box; the first 54 rows are the ones processed |
| `data/image_selection_west_200.csv` | the 200 images chosen for the western area, and the mare each one adds |
| `data/image_selection_summary_east.json`, `..._west.json` | settings and counts of the two selections |
| `data/marius_hills/` | detections and tiles of the first check image |
| `data/validation/known_pits/` | known pits: image list with the outcome of each view, detections, tiles, results |
| `data/validation/synthetic_pits/` | synthetic pits: every pit with its shape, place and outcome, detections, tiles, results |
| `data/validation/reader_test/` | reader test: key, answers, results |
| `data/validation/second_light/` | the 35 second-light images, detections with verdicts, tiles |
| `data/projection_test/` | test without map projection: images, detections, results |
| `data/validation/pits.csv`, `LUNAR_PIT_LOCATIONS.CSV` | the known pits used, and the Lunar Pit Atlas table |
| `skylight/make_frigoris_image_list.py`, `skylight/make_west_image_list.py` | select the images from the LROC NAC footprint files |
| `skylight/preprocess/` | raw NAC image to 8-bit, 1.5 m/px tiles (ISIS, GDAL) |
| `skylight/infer/` | runs ESSA on the tiles |
| `skylight/count_detections.py` | merges the detections and reproduces the counts |
| `skylight/validation/` | the tests: image lists, synthetic pits, reader test, scoring |
| `skylight/projection_test/` | the test without map projection: choice of images, tiles, analysis |

[data/README.md](data/README.md) explains every column. The NAC images themselves are not included:
`edr_url` in the image tables is the address of each raw image.

## Repeating the run

1. **Image lists.** The eastern box first, then the western area, which leaves out what the first 54 images cover:

   ```sh
   python3 skylight/make_frigoris_image_list.py --download --workdir footprints --outdir lists --candidate E_east_frigoris --no-resize
   head -55 data/images_qualifying_489.csv > first54.csv
   python3 skylight/make_west_image_list.py --module skylight/make_frigoris_image_list.py --workdir footprints --done first54.csv --out lists_west
   ```
2. **Tiles.** See [skylight/preprocess/README.md](skylight/preprocess/README.md). Needs Linux x86-64 and 50 GB of disk.
3. **Detection.** See [skylight/infer/README.md](skylight/infer/README.md). A CPU is enough.
4. **Counts.** Put the detections in `data/detections_raw.csv` and run `skylight/count_detections.py`.
5. **Tests.** See [skylight/validation/README.md](skylight/validation/README.md) and
   [skylight/projection_test/README.md](skylight/projection_test/README.md).

The scripts in `skylight/preprocess/` and `skylight/infer/` are the exact files used for both runs, on
2026-12-22 and 2026-12-23, with their default settings. Only the README files were rewritten for this
release, and the usage text at the top of `make_west_image_list.py`. The tools that cut out the pictures
for the inspection, and the version of the conversion that keeps I/F values, are not included. The images of
the tests, of the second light and of the test without map projection were converted with a variant that handles several images at once, not
included either; in a trial on eight images its tiles were identical to those of the released scripts.
"RimSight" in a few comments is the working name of the project.

## Limits

- Most places were seen in one or two images, always at solar incidence above 50°. Synthetic pits with an
  inner diameter of 25 m or less were often missed.
- Under one illumination small craters can look like skylights: six passed the first inspection. Most of
  the 78 were judged from the survey image alone.
- No known pit lies in the searched mare, so the tests on known pits come from elsewhere. They rest on 17
  pits, 12 of them used to train ESSA. The synthetic pits are idealised. Neither says anything about pits
  unlike the known mare pits, and pits in impact melt were mostly missed.
- One person, the author, judged all detections and was the only reader in the reader test.
- The 148 pit-class detections of 500 m or more were not inspected.
- Positions come from uncontrolled NAC images. For the South Marius Hills Pit, the detection lies about
  30 m from the position given by Le Corre et al. (2025), which the command above uses.

## Licences

- **Code:** Copyright 2026 Tze-Hsiang Tang, Apache License 2.0, see [LICENSE](LICENSE). `skylight/infer/run_essa.py` follows parts of
  ESSA's own `ESSA.py`, also Apache 2.0; [skylight/infer/NOTICE.md](skylight/infer/NOTICE.md) lists
  what was taken and what was changed.
- **Data:** everything else in `data/` is under Creative Commons Attribution 4.0 International, see
  [data/LICENSE](data/LICENSE).
- **Lunar Pit Atlas:** `data/validation/LUNAR_PIT_LOCATIONS.CSV` is the unchanged table of the LROC online
  product [SHAPEFILE_LUNAR_PIT_LOCATIONS](https://data.lroc.im-ldi.com/lroc/view_rdr/SHAPEFILE_LUNAR_PIT_LOCATIONS)
  (public domain, updated 2021-03-09), not ours. The counts used here, 278 pits with 16 in mare, are
  counts of this table.
- **Not included:** the ESSA weights (CC BY 4.0, on Zenodo) and the LROC NAC images (public domain, from
  the LROC node of NASA's Planetary Data System).

## How to cite

See [CITATION.cff](CITATION.cff). Anything that uses the detections should also cite ESSA and LROC:

- Le Corre D., Mason N., Bernard-Salas J., Mary D. and Cox N. (2025) New candidate cave entrances on the
  Moon found using deep learning. *Icarus, 441,* 116675. <https://doi.org/10.1016/j.icarus.2025.116675>
- Le Corre D. (2025) ESSA weights and detections. *Zenodo.* <https://doi.org/10.5281/zenodo.15438463>
- Wagner R. V. and Robinson M. S. (2026) Comparison of lunar pit detection algorithms. *MAPSIT April 2026
  Meeting,* LPI Contribution 3151, Abstract 6034. For the earlier ESSA run on Mare Frigoris.
- Wagner R. V. and Robinson M. S. (2021) *52nd Lunar and Planetary Science Conference,* Abstract 2530.
  The paper to cite for the Atlas table. Its own text gives slightly different counts: about 281 pits in impact
  melt, 15 in mare and 5 in highland.
- Robinson M. S. et al. (2010) Lunar Reconnaissance Orbiter Camera (LROC) instrument overview.
  *Space Science Reviews, 150,* 81-124.
