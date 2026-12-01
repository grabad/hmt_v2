"""
Optional, after step 02 -- compare the size-matching calibration objective with matched-domain F1.

Step 02 picks, per density fraction, the DBSCAN (eps, min_samples) whose MEAN cluster diameter is
closest to the simulated domains' diameter (calibrate.optimize_dbscan_size_matching). A mean can be
right while the clusters are not the simulated domains. This script runs the alternative objective,
calibrate.optimize_dbscan_domain_matching -- the (eps, min_samples) that recovers the most simulated
domains one-to-one (IoU-matched F1) -- and scores both objectives' optima the same way
(calibrate.compare_calibration_objectives).

By default it runs on the WHOLE simulated nucleus step 02 saved (density = localizations / mask
area, as for a real cell in step 03); --region crop restricts it to step 02's calibration crop.
Both objectives are optimised here on the same grid, the same localizations and the same density
fractions, so the comparison is like for like. The size-matching optimum is therefore the best grid
point, without step 02's scalar eps refinement; step 02's own result is not re-used or changed.

Nothing step 02 wrote is touched, and steps 03-05 keep using <ch>_calibration.json. Writes, next to it:
    <ch>_domain_matching_<region>_calibration.json   F1-optimised result (same curve keys as step 02's)
    <ch>_objective_grid_<region>.csv                 every (fraction, eps, min_samples), both scores
    <ch>_objective_comparison_<region>.csv / .png    both objectives' optima, per density fraction

One neighbour search per density fraction serves the whole grid, so a nucleus of a few hundred
thousand localizations takes minutes per mark, not hours. The neighbour graph (every pair within the
largest eps) needs a few GB of RAM for a dense nucleus; lower --eps-max if it does not fit.

    python drivers/compare_objectives.py                              # reference condition, whole nucleus
    python drivers/compare_objectives.py --region crop --channels me3
    python drivers/compare_objectives.py --condition ActD --eps-max 150
"""
import argparse

import numpy as np
import pandas as pd

import config as C
from common import calibration_dir, capture_figures, density_area_nm2, hmt, load_cell, load_json, log, save_json

F1_THRESHOLD = 0.3   # a fraction enters the domain-matching curve fit only if its best F1 reaches this
IOU_THRESHOLD = 0.5  # a cluster counts as a simulated domain if their localization sets overlap this much
EPS_STEP_NM = 15.0   # eps grid step (step 02's coarse grid: 10, 25, ... nm)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--condition", default=C.CONDITION_ORDER[0],
                        help="calibration key (folder under calibration/) to compare on (default: %(default)s)")
    parser.add_argument("--channels", nargs="+", default=list(C.CHANNELS), choices=list(C.CHANNELS))
    parser.add_argument("--region", choices=("nucleus", "crop"), default="nucleus",
                        help="whole simulated nucleus (default) or step 02's calibration crop")
    parser.add_argument("--eps-max", type=float, default=220.0, help="largest eps searched, nm (default: %(default)s)")
    args = parser.parse_args()

    out = calibration_dir(args.condition)
    eps_grid = np.arange(10.0, args.eps_max + 1e-9, EPS_STEP_NM)

    for j, ch in enumerate(args.channels):
        stored = load_json(out / f"{ch}_calibration.json")
        use_z = stored["use_z"]
        sim_df = pd.read_parquet(out / f"{ch}_simulated.parquet")
        if args.region == "nucleus":
            region_df = sim_df
            # the step-03 density denominator: chromatin area if the calibration left the nucleoli empty
            area_nm2 = density_area_nm2(load_cell(stored["source_cell"]), stored.get("nucleoli_excluded", False))
        else:
            x0, x1, y0, y1 = stored["crop_bounds_nm"]
            region_df = sim_df[sim_df["x [nm]"].between(x0, x1, inclusive="left") &
                               sim_df["y [nm]"].between(y0, y1, inclusive="left")]
            area_nm2 = stored["calibration_area_nm2"]

        rng = np.random.default_rng(C.RANDOM_SEED + C.CHANNELS.index(ch))
        fractions = stored["density_fractions"]
        fraction_dfs = [region_df if f >= 1.0 else region_df.sample(frac=f, random_state=int(rng.integers(2**31)))
                        for f in fractions]
        n_domains = region_df.loc[region_df["cluster_label"] >= 0, "cluster_label"].nunique()
        log(f"[{ch}] {args.region} of {stored['source_cell']}: {len(region_df):,} locs, {n_domains:,} simulated "
            f"domains, {len(region_df) / area_nm2 * 1e6:.0f} locs/um^2; {len(fraction_dfs)} density fractions")

        result = hmt.calibrate.optimize_dbscan_domain_matching(
            fraction_dfs, area_nm2, min_samples_range=stored["min_samples_range"], eps_grid=eps_grid,
            iou_threshold=IOU_THRESHOLD, f1_threshold=F1_THRESHOLD, cost_threshold=C.SIZE_COST_THRESHOLD_NM,
            percentile=C.SIZE_PERCENTILE, use_z=use_z, verbose=True)
        grid = result.pop("grid")
        grid.to_csv(out / f"{ch}_objective_grid_{args.region}.csv", index=False)

        table = hmt.calibrate.compare_calibration_objectives(
            fraction_dfs, area_nm2, result["size_matching"], result, use_z=use_z,
            iou_threshold=IOU_THRESHOLD, percentile=C.SIZE_PERCENTILE)
        table.to_csv(out / f"{ch}_objective_comparison_{args.region}.csv", index=False)
        with capture_figures(out / f"{ch}_objective_comparison_{args.region}"):
            hmt.calibrate.plot_objective_comparison(
                table, iou_threshold=IOU_THRESHOLD,
                title=f"{C.CHANNEL_LABELS[ch]}, {args.condition} ({'whole nucleus' if args.region == 'nucleus' else 'crop'}): "
                      f"size matching vs domain matching (ground-truth diameter {result['gt_target']:.0f} nm)")

        result.update({"region": args.region, "calibration_area_nm2": area_nm2, "use_z": use_z,
                       "density_fractions": fractions, "min_samples_range": stored["min_samples_range"],
                       "eps_grid": eps_grid, "source_cell": stored["source_cell"],
                       "converged": len(result["densities"]) >= 2})
        save_json(result, out / f"{ch}_domain_matching_{args.region}_calibration.json")

        for method, g in table.groupby("method", sort=False):
            log(f"  [{ch}] {method:>15}: F1 {g['f1'].min():.2f}-{g['f1'].max():.2f}, "
                f"{g['n_pred_clusters'].min()}-{g['n_pred_clusters'].max()} clusters for "
                f"{g['n_true_domains'].min()}-{g['n_true_domains'].max()} true domains, "
                f"size cost {g['size_cost_nm'].min():.1f}-{g['size_cost_nm'].max():.1f} nm")
        if not result["converged"]:
            log(f"  [{ch}] no domain-matching curve: fewer than 2 fractions reach F1 >= {F1_THRESHOLD}. "
                "The simulated domains are not recoverable by DBSCAN (see sweep_domain_scale.py).")
    log(f"tables and plots -> {out}")


if __name__ == "__main__":
    main()
