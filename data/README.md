# Columns

Longitudes and latitudes are in degrees, east and north positive, on a sphere of radius 1737.4 km.
Files are UTF-8 CSV with one header row, apart from `validation/LUNAR_PIT_LOCATIONS.CSV` (Mac Roman).

## detections_raw.csv, marius_hills/detections.csv

One row per detection, as written by `skylight/infer/run_essa.py`. Four columns that pointed to
cut-out pictures, which are not part of this release, were removed.

| Column | Meaning |
|---|---|
| `run` | `east` = the 54 images of the box, `west` = the western area. Not in the Marius Hills files, like the next two |
| `candidate_id` | number of the merged feature, C001 to C154, given when the western run was reported. Empty for `east` |
| `in_mare` | 1 = the merged feature lies inside the LROC mare boundary. Only for `west`; the eastern box is all mare |
| `det_id`, `image_id`, `tile_id` | detection, NAC image (EDR product id) and tile. `r014_c003` is tile row 14 from the north, column 3 from the west |
| `lon`, `lat` | centroid of the detection mask |
| `confidence` | ESSA score, 0 to 1 |
| `class`, `class_name` | 1 = skylight, 2 = pit: ESSA's classes |
| `size_m` | longer side of the bounding box |
| `bbox_w_m`, `bbox_h_m` | bounding box, east-west and north-south |
| `mask_area_m2`, `mask_diam_m` | mask area, and diameter of a circle with that area |
| `m_per_px` | ground resolution at that place |
| `px_x`, `px_y`, `bbox_x0` to `bbox_y1` | position in the tile, pixels |
| `touches_edge` | 1 = the bounding box touches the tile edge, so the feature may be cut |
| `surround_invalid_frac` | share of pixels without data around the detection |

## detections_merged.csv

Written by `skylight/count_detections.py --write`. Two detections were joined if they lie closer than
100 m, or than half the smaller of the two sizes; chains of such pairs form one group. Each row shows the
detection with the highest confidence. `n_merged` is the size of the group and `merged_det_ids` lists the
others. `in_study_box` is 1 inside 52-55°N, 25-31°E. `in_searched_mare` is 1 there and in the mare inside
50-60°N, 11-25°E.

## inspection.csv

The 65 skylight-class detections and the 13 pit-class detections smaller than 500 m (`size_m`, the longer
side of the bounding box).

| Column | Meaning |
|---|---|
| `run`, `id` | E1 to E16 in the eastern images, E9 to E16 added later; the `candidate_id` in the western ones |
| `det_id` to `bbox_h_m` | as in `detections_raw.csv` |
| `first_verdict` | the author's first judgement: skylight, impact crater, boulder or unclear |
| `first_verdict_blind` | yes = given without seeing the ESSA confidence |
| `final_verdict`, `changed` | the author's final judgement, and whether it differs from the first. Final verdicts that came later were not blind |
| `evidence` | what the final verdict rests on: `survey image` = the scanned image alone, `other light` = also images under a higher sun, `other images` = also other survey images |
| `comparison_images` | those other images, EDR product ids |
| `comparison_sun_higher_deg` | how many degrees higher the sun stands in each, in the same order |
| `note` | reasons, where the evidence is weaker, and which ten detections were added when the rule for the pit class went from 300 m to 500 m |

## images.csv

The 254 images selected for the two areas, 253 of them processed. `status` is `failed` for M1274097584RE:
its calibrated minimum and maximum are far outside the normal range, and the tiling step stopped with an
error.

| Column | Meaning |
|---|---|
| `edr_product_id`, `product_id` | raw (E) and calibrated (C) product. Processing starts from the raw one |
| `mission_phase` to `line_samples` | viewing conditions, image centre and size, from the LROC footprint files |
| `footprint_km2` | footprint area |
| `tiles_scanned`, `detections_raw` | tiles run through ESSA, and detections in them |
| `valid_km2` | area with valid pixels. The images overlap, so these add up to more than the area covered |
| `stretch_mode`, `stretch_low`, `stretch_high` | linear 8-bit stretch: minimum and maximum of the image in I/F, as measured by ISIS `stats` |
| `dn_p01`, `dn_p50`, `dn_p99` | grey levels of the 8-bit tiles, percentiles of the non-zero pixels |
| `edr_url` | address of the raw image |

## images_qualifying_489.csv

Made from the attribute tables of the LROC NAC footprint files. Criteria: resolution < 1.5 m/px,
incidence < 70°, emission < 5°, and at least 20% of the footprint or 40 km² inside the box.

| Column | Meaning |
|---|---|
| `pair_id`, `nac_side` | observation, and left or right camera |
| `phase_deg`, `slew_deg`, `est_edr_mb` | viewing conditions, and size of the raw image |
| `overlap_km2`, `overlap_frac` | the part of the footprint inside the box |
| `coverage_rank`, `coverage_gain_pct` | order in which a greedy set cover picks the images, and the share of the box each one adds. 0 = adds nothing |
| `passes_essa` | 1 = meets the criteria above |
| `url`, `source` | LROC product page, and footprint file |

The other columns are as in `images.csv`.

## image_selection_west_200.csv

The same criteria, applied to the mare inside 50-60°N, 11-25°E in bands of 1° of longitude, from east to
west. Within a band the images are picked by the same greedy cover.

| Column | Meaning |
|---|---|
| `band`, `band_west`, `band_east` | number and limits of the band |
| `band_rank` | order of the image in its band |
| `gain_pts`, `gain_km2` | mare that the image adds: sample points (0.05° x 0.1°), and their area |
| `fp_lon_min` to `fp_lat_max` | extent of the footprint |

## tiles_scanned.csv, marius_hills/tiles_scanned.csv

One row per 2048 x 2048 tile: `run` (not in the Marius Hills file), `status`, number of raw detections, share of pixels with data
(`valid_frac`), resolution, and extent (`lon_min` to `lat_max`).

## image_selection_summary_east.json, image_selection_summary_west.json

Settings and counts written by `skylight/make_frigoris_image_list.py` and
`skylight/make_west_image_list.py`.

# Columns of the tables in validation/

What the tests are is described in [skylight/validation/README.md](../skylight/validation/README.md).
`detections.csv` and `tiles.csv` have the columns of `detections_raw.csv` and `tiles_scanned.csv` in every
folder. Four columns of the detections that pointed to cut-out pictures were removed here too. The
`result*.json` files are the unchanged output of the scoring scripts.

## pits.csv

The 278 pits of the Lunar Pit Atlas and the two of Le Corre et al. (2025). The 278 (257 in impact melt, 16 in
mare, 5 in highland) are the rows of `LUNAR_PIT_LOCATIONS.CSV`, the table of the LROC online product
SHAPEFILE_LUNAR_PIT_LOCATIONS, updated 2021-03-09.

| Column | Meaning |
|---|---|
| `pit_id`, `name`, `terrain`, `atlas_type`, `host_feature`, `lat`, `lon` | from the Atlas; `terrain` is mare, highland or impact_melt |
| `funnel_max_m` to `inner_min_m` | diameters of the outer funnel and of the inner pit |
| `size_m` | `funnel_max_m`, or `inner_max_m` where that is empty |
| `essa_use` | for mare pits: used by ESSA's authors to `train` or `test`, or `found_by_essa` |
| `essa_train_image` | 1 = the Atlas image of the pit is in ESSA's list of training images |

## known_pits/round1/views.csv, round2/views.csv

One row per pit and image.

| Column | Meaning |
|---|---|
| `group` | `mare_trained` or `mare_not_trained`: used to train ESSA or not. `melt_not_trained`: impact-melt pits |
| `bin` | incidence: `low1` 53-57.5°, `low2` 57.5-63°, `low3` 63-70°, `low` 53-70°, `control` 30-50° |
| `n_available` | images that met the rules, from which this one was drawn |
| `best_conf` | highest confidence of a detection within max(100 m, pit size). 0 = none |
| `essa_050`, `essa_080` | 1 = found at confidence 0.5 or 0.8 |
| `inspected` | 1 = found by a detection that the inspection rule of the time would have picked. The main measure |
| `classes` | ESSA classes of the detections near the pit |

## synthetic_pits/pits.csv, twins.csv

One row per synthetic pit. `twins.csv` holds those made to look like a known pit, without the outcome.

| Column | Meaning |
|---|---|
| `pit`, `tile_id`, `image_id` | the pit, and the survey tile it was put into |
| `band` | incidence of the image: 0 = 50-58°, 1 = 58-63°, 2 = 63-70° |
| `incidence_deg`, `sun_az` | sun at that place; azimuth clockwise from north |
| `inner_m`, `ratio`, `depth_m` | inner diameter, depth over diameter, depth |
| `stretch_low`, `stretch_high` | limits of the 8-bit stretch of the image, I/F |
| `set`, `det_tile` | `i4` = the main set, up to four pits in a tile; `i1` = 300 of them again, alone in the tile. `det_tile` is the changed tile |
| `px`, `py` | position in the tile, pixels |
| `axis_ratio` to `shape_seed`, `outer_m` | shape: see `shape()` in `pitsim.py` |
| `cut_by_tile_edge` | 1 = the pit reaches over the tile edge |
| `conf_any`, `conf_inspected`, `inspected`, `essa_050`, `essa_080`, `classes` | outcome, as for the known pits |
| `already_there` | 1 = the unchanged tile has a detection at that place; left out of the score |

`plan_summary.json` gives the number of pits and tiles, and the mare area scanned in each band.

## reader_test/key.csv, answers.csv

| Column | Meaning |
|---|---|
| `item` | P = practice, T = the 60 cut-outs of the test, L = two larger detections judged at the end |
| `kind` | `pit` = known pit; `false` = detection away from any listed pit, not seen before; `repeat` = survey detection shown again; `new`, `large` = second-light detections nobody had judged; `practice` |
| `truth` | the answer. "not a pit" means: not listed in the Atlas, or judged so before. The label of T03 was changed after the test to "not in the Pit Atlas, unresolved"; the score goes by `kind` and still counts it as not a pit, by the rule fixed beforehand |
| `wide_m` | width of the cut-out |
| `name` | the pit, the detection or the `id` in `inspection.csv` |
| `answer` | what the reader said. `skylight` stands for any pit, `unsure` for "cannot tell" |

## second_light/images.csv, detections.csv

| Column | Meaning |
|---|---|
| `box_share_with_two_lights` | share of the eastern box seen under two clearly different illuminations once this image and those above it are added. Worked out before the run from footprints drawn as full rectangles, so it differs from the share by tiles; see section 4 of the tests |
| `same_as_survey_detection` | the detection of the survey at the same place, by the merging rule. This says nothing about the light, which can be nearly the same at that place |
| `verdict` | the author's judgement. `not inspected` = pit class of 500 m or more |
| `reader_test_item` | the cut-out on which a new detection was judged |

# Columns of the tables in projection_test/

The test is described in [skylight/projection_test/README.md](../skylight/projection_test/README.md). `p` stands
for the map-projected survey, `u15` for unprojected at 1.5 m/px, `unat` for unprojected in native pixels.

## detections.csv

The columns of `detections_raw.csv` from `det_id` on, and before them:

| Column | Meaning |
|---|---|
| `arm` | `u15` or `unat`. `p` = the survey's own tiles of the four trial images, run again as a check |
| `set` | `frigoris` or `known_pit` image |
| `only_unprojected` | 1 = no survey detection of the same image matches it, by the merging rule. Only for Frigoris. None of these was inspected |

Longitude and latitude come from an affine map fitted to each tile, with an error of up to 33 m.

## images_all.csv

| Column | Meaning |
|---|---|
| `est_bytes`, `survey_tiles` | size of the raw image, and tiles it gave in the survey |
| `band` | third of the survey's incidence range, 0 = lowest. Empty for known pits |
| `batch` | the job that ran it; `trial` = the four run first |

`image_choice_summary.json` holds the settings and counts of the choice.

## per_image.csv, known_pit_views.csv

| Column | Meaning |
|---|---|
| `p_all_050` to `unat_pit_050` | detections per image: all at confidence 0.5 and 0.8, and each class at 0.5 |
| `km2_p`, `km2_u15`, `km2_unat` | area with valid pixels |
| `conf_p`, `conf_u15`, `conf_unat` | highest confidence of a detection at the known pit, 0 = none |
| `found_p`, `found_u15`, `found_unat` | 1 = found at confidence 0.5 or more, by the rule of the known-pit test |

`result.json` is the unchanged output of `analyse.py`.
