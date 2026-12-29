# Tests of the search

Four tests, all run after the survey, in December 2026, on the same ESSA weights and settings. Tables and
results are in [data/validation/](../../data/validation/), columns in [data/README.md](../../data/README.md).

```sh
python3 skylight/validation/check_validation.py
```

scores everything again from the tables and compares it with the abstract and this page. Python 3 is enough.

## 1. Known pits

How often does one image taken at the survey's incidence find a pit that is known to be there?

- `make_known_pit_image_list.py` draws the images: 17 mare pits of 30 m or more and 29 impact-melt pits, with
  the image criteria of the survey, none of them an ESSA training image. The rules and the random seed were
  fixed before the run.
- `score_known_pits.py` counts a pit as found if a detection lies within max(100 m, pit size). The share of
  views in which a pit is found is averaged over the pits. The interval takes the pits as the sample.
- `make_known_pit_all_views.py` draws a second round with more images of the same mare pits.

| Pits | Views found | Mean over pits | 95% interval |
|---|---|---|---|
| **17 mare pits, incidence 53-70°, first round** | 30 of 34 | **83%** | 58-97% |
| five of them not used to train ESSA | 7 of 9 | 73% | 23-99% |
| - three of the five that ESSA did not find itself | 4 of 5 | 67% | |
| twelve of them used to train ESSA | 23 of 25 | 88% | 56-99% |
| 24 impact-melt pits | 2 of 24 | 8% | 1-27% |
| the 17 mare pits, both rounds | 59 of 66 | 84% | 58-97% |

Two of the five untrained pits, Bel'kovich A and South Marius Hills, are finds of ESSA itself (Le Corre et al.,
2025), so they favour it. The other three (Mare Tranquillitatis, Marius Hills, West Marius Hills) average 67%,
but three pits are too few for a rate.

The first round is the main result, as decided beforehand. The method therefore stands for mare pits only.

The scoring uses the inspection rule of the time: skylight class, or pit class narrower than 300 m. With the
500 m limit that the survey uses now, all five numbers stay the same (`--pit-class-limit 500`).

Detections in these images far from any listed pit were not assessed, apart from the 12 in the reader test.

## 2. Synthetic pits

How does recovery change with size and depth?

- `injection/pitsim.py` builds the relief of a pit (steep wall, funnel, talus, rubble floor), casts its shadow
  for the sun of the image, shades it and blurs it to the sharpness of the tiles.
- `injection/inject.py` put 7980 of them into 1995 survey tiles: inner diameter 15 to 180 m, depth 0.15 to 1
  of the diameter, three bands of incidence.
- `injection/score_injection.py` gives the recovery and the upper limit on pit density.

| Inner diameter | 15 m | 25 m | 40 m | 60 m | 90 m | 130 m | 180 m |
|---|---|---|---|---|---|---|---|
| Recovered | 17% | 57% | 89% | 95% | 97% | 97% | 97% |

**Are they too easy?** Three synthetic twins with the size and depth of each known pit were put into the same
image. At low sun 78% of the twins were found, against 83% of the 15 real pits. Pits that ESSA was trained on
were found more often than their twins, by 14 points over all illuminations.

**Limit on density.** Pits with the sizes and depths of the 16 mare pits in the Atlas table would be recovered in 84%
of cases (71-94%). With the reader's 88%, no pit in 44,000 km² means fewer than 0.09 per 1000 km² (95%
confidence). This assumes that pits occur independently (Poisson) and that recovery, 84% times the reader's 88%,
is the same everywhere in the area. It counts every place as seen once. The mean density used for comparison
is 18 known mare pits over 16% of the lunar surface.

**Not simulated:** overhangs, block fields, neighbouring rilles, and any effect of map projection.

## 3. Reader test

Does the person who inspects recognise a pit?

- `blind/make_blind_set.py` chose 60 cut-outs of 480 m, all centred on an ESSA detection and turned so that the
  sun comes from the upper left: 24 views of 16 known mare pits, 12 detections away from any listed pit, 20
  survey detections shown again, 4 new detections from the second-light images. Four practice pictures came
  first and two larger detections at the end.
- `blind/score_readers.py` scores the answers.

| | Result |
|---|---|
| Known pits recognised | 14 of 16 (88%, 62-98%); 22 of 24 views |
| Never seen before, not in the Pit Atlas: called a pit | 1 of 12 (item T03, unresolved) |
| Survey detections shown again: called a pit | 0 of 20 |
| Survey detections shown again: same verdict as before | 19 of 20 |

**This was not a fully blind test.** The only reader was the author, who knew roughly how many pits the set
held and had seen the 20 survey detections before. Only pits that ESSA had found were shown.

The two pits missed, Mare Moscoviense Pit and North Procellarum 2 Pit, are wide bowls with rubble floors.

The one detection called a pit is item T03, 46 m across, about 26 km from Runge Pit and far from Mare Frigoris. It
is not in the Pit Atlas. The author looked at it again in three images under different light, two of them images in
which ESSA had detected nothing there, and called it a pit a second time; measurements in the same images fit a
fresh crater as well. It is confirmed neither as a pit nor as a crater. The score keeps the rule fixed before the
test, by which a detection not in the Atlas counts as not a pit, so the 1 of 12 is not a proven false call.

The set was chosen with the 68 rows that `data/inspection.csv` held then. To repeat the choice, leave out the
ten rows whose note says they were added later, and give those ten as `--judged`.

## 4. Second light

Does another illumination show something the survey missed?

`second_light/second_light.py` picked 35 more images that raise the share of the eastern box seen under two
clearly different illuminations (sun azimuth 30° apart, or incidence 8° apart) from roughly 40% to 85%. That
is an estimate. By the tile tables the share goes from 39% to 81% if a tile counts as seen when at least half
of its pixels are valid, and from 50% to 91% if 30% is enough (`check_validation.py`). `second_light.py` chose
the images before the run by their footprints, drawn as full rectangles, which gives about 35% to 90%.

ESSA gave 35 detections in them, 4 of the skylight class and 31 of the pit class.

- Six are new and meet the inspection rule. Three lie inside the eastern box and three south of it, in the same
  images. The author judged all six to be impact craters, in the reader test.
- One lies at the place of E12, a survey detection already judged to be a crater. This does not show that a
  detection holds under other light: there the sun differs by only 22° in azimuth and 6° in incidence from the
  survey image, less than the rule above asks for.
- The other 28 are pit-class detections of 500 m or more. They were not inspected.

The share of the box is not a statement about each detection. At some of the survey detections the new images
have nearly the same light, so these images are no test of whether the survey detections recur under another
illumination.

## Running the scripts

The scoring scripts need only Python 3. `inject.py` needs numpy, scipy, rasterio and ephem,
`make_blind_set.py` also pillow, `second_light.py` numpy, pandas and ephem. The tiles are not part of the
release; `edr_url` in the image tables gives the raw images, and `skylight/preprocess/` makes the tiles.
`test_known_pits.py` tests the first part with invented data; `injection/test_injection.py` needs survey tiles.

Changed for this release: file paths, usage texts, several input files at once and the `--pit-class-limit`
option in `score_known_pits.py`, and the page on which the reader ticked the answers, which was taken out of
`make_blind_set.py`. The scripts give the same results as before.
