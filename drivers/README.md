# sSMLM histone-modification analysis drivers

Scripts that run the manuscript's analysis ("Quantifying spatial interactions of
post-translational histone modifications using sSMLM") end to end on real data,
using the `hmt_v3` library. Set paths and parameters in `config.py`; the step
scripts don't need editing.

[pipeline_flow.html](../pipeline_flow.html) in the repo root is an interactive
flowchart of every calculation in steps 01–05; open it in a browser.

## Input
`DATA_DIR` holds RainbowSTORM exports already split by spectral classification:
`<cell_id>_me3.csv` and `<cell_id>_ac.csv` (columns `x [nm]`, `y [nm]`, `z [nm]`).
The condition comes from the cell_id via `CONDITION_PATTERNS`. By default, any
cell_id containing `act` is ActD and everything else is NT.

## Steps
| Step | Script | What it does | Manuscript |
|---|---|---|---|
| 01 | `01_preprocess.py` | axial filter, nucleus mask (auto threshold), 100 radial contours, nucleoli | Methods; Fig. 3b |
| 02 | `02_calibrate.py`  | inverse Monte Carlo: simulate a matching nucleus with known domains (nucleoli left empty), subsample to 10 densities, fit DBSCAN eps(density) and min_samples(density) | Fig. 4 |
| 03 | `03_cluster.py`    | density-corrected DBSCAN per cell and mark, then per-nanodomain size/count | Fig. 2d/e |
| 04 | `04_spatial.py`    | radial density profiles (per chromatin pixel), SNCR curves, SNCR exponential decay rate | Figs. 3c/f |

**Nucleoli.** The nucleus mask has its holes filled, so the radial bands follow the
nuclear envelope. Step 01 then finds the nucleoli again as enclosed regions with
almost no signal from either mark. With `EXCLUDE_NUCLEOLI = True` (the default) they
are empty space, not nucleoplasm, in every step: the simulated nucleus leaves them
empty; the calibration crop, step 03 and the nanodomains per 100 µm² in step 05 use
localizations per chromatin area (mask minus nucleoli); and the radial profiles are
per chromatin pixel (a core band the nucleoli cut below `RADIAL_MIN_CHROMATIN_PX`
pixels is left blank). SNCR needs no change: it compares two counts in the same disk.
| 05 | `05_compare.py`    | pool cells, NT vs ActD statistics, condition figures | Fig. 6, Fig. S3 |

```
python drivers/run_all.py --quick     # smoke test (small calibration, separate output dir)
python drivers/run_all.py             # full run
python drivers/03_cluster.py --cells k27_k27_thaw009 --overwrite   # redo one cell
```
Every step skips cells whose outputs already exist unless you pass `--overwrite`.

`DOMAIN_SCALE_NM` is `None` by default: step 02 then splits the RDF into its burst (~30 nm) and
nanodomain (~100 nm) scales, builds nanodomains from the nanodomain part with their localizations in
bursts, and reads the domain scale off the data. The background fraction is fitted too
(`NOISE_FRACTION = None`). To hand-set a cutoff radius instead (the earlier model), compare values with
`sweep_domain_scale.py`. For each candidate scale it rebuilds the calibration cell's simulated nucleus
and reports how many ground-truth domains overlap their neighbour and how well DBSCAN recovers them.
It then suggests a scale per mark (a few minutes per scale and mark):

```
python drivers/sweep_domain_scale.py                                  # default scales, both marks
python drivers/sweep_domain_scale.py --channels me3 --scales 80 120 160
```
Step 02 is slow. Its cost is roughly (#density fractions x #min_samples x ~30
DBSCAN runs) per mark per calibration.

## Simulated sSMLM movies from SR-EV (`srev_movie.py`)
Not part of steps 01–05: it makes test data. It takes one SR-EV chromatin configuration, labels
heterochromatin with AF647 and euchromatin with CF680 through primary and secondary antibodies,
blinks the dyes and renders both into one zeroth-order and one first-order stack, as
`hmt_v1/Simulation/master2.m` did.

```
python drivers/srev_movie.py                                   # hmt_v1/Simulation/config-1.txt, 25 000 frames
python drivers/srev_movie.py --config "sr-ev_raw/SRRW-.../config-7.txt.gz" --out srev_movies/a1p2_7
python drivers/srev_movie.py --frames 2000 --active-per-frame 1
```
Output (default `srev_movies/<config name>/`): `spatial.tif` and `spectral.tif` (frame-aligned),
`resolved_localizations_gt.parquet` (one row per blink: true x / y / z, dye, true spectral centroid),
`run_config.json` (every parameter and the wavelength → pixel calibration), `calibration/` (an image
pair to calibrate RainbowSTORM from), `channels/<me3|ac>/` (monomers → primaries → secondaries → dyes →
blinks per channel) and `qc.png`. `--active-per-frame` sets how many dyes are on per frame (default
0.5); a whole configuration is only ~1.3 µm across, so more than about one gives overlapping spectra.
Coordinates in the tables are in nm from the top-left corner of the image, as ThunderSTORM reports them.

## Check before trusting results
- `cells/<id>/qc_mask.png`: the mask should cover the whole nucleus. Fix bad
  masks with `MASK_THRESH_OVERRIDES`.
- `cells/<id>/qc_nucleoli.png`: the cyan outlines should sit on the empty
  nucleoli, not on sparse chromatin (`NUCLEOLUS_REL_DENSITY`,
  `NUCLEOLUS_MIN_AREA_UM2`). Step 02 leaves these regions empty in the
  simulation (`EXCLUDE_NUCLEOLI`), and the calibration and step 03 then measure
  density per chromatin area.
- `calibration/<key>/<ch>_pair_correlation.png`: the simulated g(r) and L(r)
  should overlay the real ones.
- `calibration/<key>/<ch>_size_vs_density.png`: corrected sizes should stay
  flat across density, while fixed parameters should drift (Fig. 4b vs 4c).
- `cluster.json` `extrapolated: true`: this cell's density was outside the
  calibrated range.
