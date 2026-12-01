"""
DBSCAN parameter calibration against simulated ground truth (manuscript Fig. 4).

A fixed DBSCAN (eps, min_samples) over- or under-merges nanodomains as the
labelling density changes, which biases measured domain sizes. The calibration
simulates a nucleus matching a real cell (simulate.generate_nucleus), thins it
to a ladder of densities (preprocess.sample_lower_densities), finds the best
(eps, min_samples) at each density, and fits

    eps(density)         = eps_coef * density ** eps_exp
    min_samples(density) = min_samples_slope * density + min_samples_intercept

which cluster.cluster_dbscan_density_corrected then evaluates per cell.

    size matching (used by the drivers)
        optimize_dbscan_size_matching, minimising domain_size_cost: mean
        predicted domain diameter vs. the ground-truth diameter
    ground-truth diagnostics
        diagnose_domain_packing (do simulated domains physically overlap?),
        sweep_domain_scale (pick generate_nucleus's domain_scale)
    ARI / F1 objective (earlier approach, kept for comparison)
        optimize_epsilon, optimize_dbscan_params, epsilon_cost_cluster,
        domain_detection_f1
    matched-domain objective (alternative to size matching; see drivers/compare_objectives.py)
        match_domains (one-to-one domain matching: F1, per-domain size ratio,
        split / merged counts), domain_match_cost, score_dbscan_grid (both
        objectives from one DBSCAN run; fast enough for a whole nucleus),
        optimize_dbscan_domain_matching, compare_calibration_objectives +
        plot_objective_comparison (size matching vs domain matching, scored the
        same way)
"""
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics.cluster import contingency_matrix

from .measure import calculate_geometric_gt_target
from .simulate import generate_nucleus


# --- Size-matching calibration (used by the drivers) -----------------------------

def domain_size_cost(eps, coords, gt_target, min_samples=8, min_points=10,
                     percentile=75.0, continent_multiple=4.0, use_z=False):
    """
    Cost function for size-matching calibration: |mean predicted-cluster
    diameter - gt_target|, in nm. Ported from this project's original
    calibration approach (predates the ARI-based search in optimize_epsilon /
    optimize_dbscan_params).

    Unlike epsilon_cost_cluster (1 - ARI), this never compares point-level
    labels — it only asks whether DBSCAN's clusters are, ON AVERAGE, the right
    physical size. That is a much smoother, less brittle search signal: a
    handful of genuinely hard-to-recover domains barely moves a mean diameter,
    where ARI's point-pair sum and domain_detection_f1's exact IoU threshold
    can collapse from the same handful of errors. The tradeoff is that it is a
    coarser criterion — it cannot distinguish "right average size, wrong
    domain-to-domain correspondence" from a genuinely correct recovery. Treat
    it as a search objective, not a substitute for validating a converged
    calibration with domain_detection_f1 / ARI.

    Cluster diameter uses the same 2x-percentile-radius statistic as
    calculate_geometric_gt_target, so the two are directly comparable.
    Predicted clusters with fewer than min_points are still counted, but with
    a small fixed placeholder size rather than skipped (matching the original
    implementation) — this penalises DBSCAN fragmenting domains into tiny,
    noise-like litter by pulling the mean size down, rather than ignoring the
    fragments outright. Clusters whose diameter exceeds
    continent_multiple * gt_target are flagged as merged domains ("continents")
    and given a large fixed penalty scaled to gt_target — this is what makes
    the search actively avoid over-merging, rather than just averaging over it
    (a few oversized "continents" would otherwise barely nudge a large mean).

    Args:
        eps:                DBSCAN neighbourhood radius in nm
        coords:             (N, 3) array of [x, y, z] in nm
        gt_target:          target mean domain diameter in nm, from
                            calculate_geometric_gt_target
        min_samples:        DBSCAN min_samples parameter
        min_points:         minimum points a predicted cluster needs before
                            its actual size (rather than the placeholder) is
                            measured; must match calculate_geometric_gt_target
        percentile:         percentile of point-to-centroid distance defining
                            cluster radius; must match calculate_geometric_gt_target
        continent_multiple: a cluster with diameter > continent_multiple *
                            gt_target is treated as multiple merged domains
        use_z:              if True, cluster in 3D (XYZ); the diameter itself
                            is still always measured in 2D (xy), matching the
                            original implementation

    Returns:
        float >= 0: |mean predicted diameter - gt_target| in nm (lower is
        better); a large fixed value if DBSCAN found no valid clusters
    """
    fit_coords = coords[:, :3] if use_z else coords[:, :2]
    labels = DBSCAN(eps=eps, min_samples=min_samples, n_jobs=-1).fit_predict(fit_coords)

    valid = labels != -1
    if not np.any(valid):
        return 1e5

    xy = coords[valid, :2]
    valid_labels = labels[valid]
    continent_cutoff = continent_multiple * gt_target
    continent_penalty = continent_cutoff * 5.0

    sizes = []
    for cluster_id in np.unique(valid_labels):
        cluster_xy = xy[valid_labels == cluster_id]
        if len(cluster_xy) < min_points:
            sizes.append(20.0)  # matches the original implementation's fixed placeholder
            continue
        centroid = cluster_xy.mean(axis=0)
        distances = np.linalg.norm(cluster_xy - centroid, axis=1)
        diameter = 2.0 * np.percentile(distances, percentile)
        sizes.append(continent_penalty if diameter > continent_cutoff else diameter)

    if not sizes:
        return 1e5

    return abs(float(np.mean(sizes)) - gt_target)


def optimize_dbscan_size_matching(fraction_dfs, calibration_area_nm2, gt_target=None,
                                  min_samples_range=range(3, 21), continent_multiple=4.0,
                                  min_points=10, percentile=75.0, cost_threshold=50.0,
                                  use_z=False, show_plot=True, verbose=True):
    """
    Finds the DBSCAN (epsilon, min_samples) pair whose predicted clusters best
    match a target domain SIZE, for each density fraction, then fits power-law
    calibration curves for both parameters vs. density.

    This is a port of this project's original calibration approach
    (legacy/hmt_functions.py: epsilon_cost / optimize_epsilon_hybrid), extended to search
    min_samples jointly with epsilon (the original only optimised epsilon at a
    fixed min_samples). It minimises domain_size_cost: the absolute difference
    between DBSCAN's mean predicted-cluster diameter and a ground-truth target
    diameter (calculate_geometric_gt_target) — it never compares point-level
    cluster labels at all, purely whether DBSCAN's clusters are, on average,
    the right physical size. See domain_size_cost's docstring for the
    reasoning and its known limitation (right average size doesn't guarantee
    correct domain-to-domain correspondence — it can be fooled when true
    domains overlap heavily, since merging them then doesn't inflate the
    merged cluster's footprint much).

    gt_target is computed once — from fraction_dfs[0] via
    calculate_geometric_gt_target — and reused for every fraction, since
    domain diameter is a physical property of the simulation and shouldn't be
    re-derived from increasingly sparse subsampled data (sample_lower_densities
    already orders fractions from full density down, so fraction_dfs[0] is the
    full/un-subsampled fraction). Pass gt_target explicitly to override.

    Args:
        fraction_dfs:          list of DataFrames, one per density fraction,
                               each with [x [nm], y [nm], z [nm], cluster_label]
        calibration_area_nm2:  nucleus area in nm² used to compute density
        gt_target:             target mean domain diameter in nm; if None,
                               computed from fraction_dfs[0]
        min_samples_range:     iterable of candidate min_samples values to search
        continent_multiple:    forwarded to domain_size_cost
        min_points:            forwarded to domain_size_cost / calculate_geometric_gt_target
        percentile:            forwarded to domain_size_cost / calculate_geometric_gt_target
        cost_threshold:        a fraction is kept in the eps/min_samples calibration
                               fit only if its best size-match error is below
                               this many nm
        use_z:                 if True, cluster in 3D (XYZ); if False, 2D (XY only)
        show_plot:             if True, plots eps/min_samples calibration curves
                               plus the size-match-error diagnostic
        verbose:               if True (default), prints per-min_samples progress
                               within each fraction and a final summary

    Returns:
        dict with keys:
            'gt_target': the target diameter used (nm)
            'eps_coef', 'eps_exp', 'eps_r_squared':
                eps = eps_coef * density^eps_exp, and its log-log fit R²
            'min_samples_slope', 'min_samples_intercept', 'min_samples_r_squared':
                min_samples = slope * density + intercept, and its linear fit R²
            'densities', 'best_epsilons', 'best_min_samples', 'best_size_errors':
                values for fractions that passed cost_threshold (used in the fits)
            'all_densities', 'all_epsilons', 'all_min_samples', 'all_size_errors':
                the same, for EVERY fraction that produced a result, regardless
                of cost_threshold
    """
    if gt_target is None:
        gt_target = calculate_geometric_gt_target(fraction_dfs[0], min_points=min_points,
                                                   percentile=percentile)

    min_samples_list = list(min_samples_range)
    densities = []
    best_epsilons = []
    best_min_samples_list = []
    best_size_errors = []

    all_densities = []
    all_epsilons = []
    all_min_samples = []
    all_size_errors = []

    dims = "3D (XYZ)" if use_z else "2D (XY)"
    n_combos = len(fraction_dfs) * len(min_samples_list)
    if verbose:
        print(f"Starting joint (eps, min_samples) SIZE-MATCHING optimisation over {len(fraction_dfs)} "
              f"fractions [{dims}], target diameter {gt_target:.1f} nm, min_samples in "
              f"[{min_samples_list[0]}, {min_samples_list[-1]}] ({n_combos} combinations total)...")

    combo_count = 0
    for i, df in enumerate(fraction_dfs):
        coords = df[["x [nm]", "y [nm]", "z [nm]"]].to_numpy()

        if len(coords) < min(min_samples_list):
            if verbose:
                print(f"Fraction {i+1}/{len(fraction_dfs)}: Skipped (too few localisations)")
            combo_count += len(min_samples_list)
            continue

        density = len(coords) / calibration_area_nm2
        if verbose:
            print(f"Fraction {i+1}/{len(fraction_dfs)}: {len(coords):,} locs, "
                  f"density {density:.6e} locs/nm²")

        frac_best_eps = None
        frac_best_min_samples = None
        frac_best_error = np.inf
        frac_start = time.perf_counter()

        for min_samples in min_samples_list:
            combo_count += 1

            if len(coords) < min_samples:
                if verbose:
                    print(f"    [{combo_count}/{n_combos}] min_samples={min_samples:2d}: "
                          f"skipped (fewer locs than min_samples)")
                continue

            # --- Stage 1: coarse grid search over epsilon ---
            coarse_grid = np.arange(10, 225, 15.0)
            best_coarse_eps = coarse_grid[0]
            best_coarse_cost = np.inf

            for test_eps in coarse_grid:
                cost = domain_size_cost(test_eps, coords, gt_target, min_samples,
                                        min_points=min_points, percentile=percentile,
                                        continent_multiple=continent_multiple, use_z=use_z)
                if cost < best_coarse_cost:
                    best_coarse_cost = cost
                    best_coarse_eps = test_eps

            # --- Stage 2: bounded scalar minimisation within ±15 nm of coarse winner ---
            search_min = max(10.0, best_coarse_eps - 15.0)
            search_max = min(225.0, best_coarse_eps + 15.0)

            res = minimize_scalar(
                domain_size_cost,
                bounds=(search_min, search_max),
                args=(coords, gt_target, min_samples, min_points, percentile, continent_multiple, use_z),
                method='bounded',
                options={'xatol': 0.2},
            )

            if not res.success:
                if verbose:
                    print(f"    [{combo_count}/{n_combos}] min_samples={min_samples:2d}: optimisation failed")
                continue

            error = res.fun
            is_new_best = error < frac_best_error
            if verbose:
                marker = "  <- new best for this fraction" if is_new_best else ""
                print(f"    [{combo_count}/{n_combos}] min_samples={min_samples:2d}: "
                      f"eps={res.x:6.2f} nm  size error={error:.1f} nm{marker}")
            if is_new_best:
                frac_best_error = error
                frac_best_eps = res.x
                frac_best_min_samples = min_samples

        elapsed = time.perf_counter() - frac_start

        if frac_best_eps is None:
            if verbose:
                print(f"Fraction {i+1}/{len(fraction_dfs)}: Density {density:.6e} | "
                      f"FAILED (no successful optimisation)  [{elapsed:.1f}s]")
            continue

        all_densities.append(density)
        all_epsilons.append(frac_best_eps)
        all_min_samples.append(frac_best_min_samples)
        all_size_errors.append(frac_best_error)

        passed = frac_best_error < cost_threshold
        if passed:
            densities.append(density)
            best_epsilons.append(frac_best_eps)
            best_min_samples_list.append(frac_best_min_samples)
            best_size_errors.append(frac_best_error)

        if verbose:
            status = "" if passed else f"  | above cost_threshold={cost_threshold:.0f}nm, excluded from calibration fit"
            print(f"Fraction {i+1}/{len(fraction_dfs)}: Density {density:.6e} -> "
                  f"Eps {frac_best_eps:.2f} nm, min_samples {frac_best_min_samples}  "
                  f"(size error {frac_best_error:.1f} nm){status}  [{elapsed:.1f}s]")

    result = {
        'gt_target': gt_target,
        'eps_coef': 0.0, 'eps_exp': 0.0, 'eps_r_squared': 0.0,
        'min_samples_slope': 0.0, 'min_samples_intercept': 0.0, 'min_samples_r_squared': 0.0,
        'densities': densities, 'best_epsilons': best_epsilons,
        'best_min_samples': best_min_samples_list, 'best_size_errors': best_size_errors,
        'all_densities': all_densities, 'all_epsilons': all_epsilons,
        'all_min_samples': all_min_samples, 'all_size_errors': all_size_errors,
    }

    if len(densities) < 2:
        if verbose:
            print(f"\nNot enough fractions passed cost_threshold={cost_threshold:.0f}nm for a calibration fit "
                  f"({len(densities)}/{len(all_densities)} passed) — no eps/min_samples calibration curve.")
        return result

    # --- Fit eps as a power law in log-log space, min_samples as a linear function of density ---
    log_dens = np.log10(densities)
    dens_arr = np.array(densities, dtype=float)

    log_eps = np.log10(best_epsilons)
    eps_par = np.polyfit(log_dens, log_eps, 1)
    eps_exp, eps_coef = eps_par[0], 10 ** eps_par[1]
    eps_r_squared = np.corrcoef(log_dens, log_eps)[0, 1] ** 2

    ms_arr = np.array(best_min_samples_list, dtype=float)
    ms_par = np.polyfit(dens_arr, ms_arr, 1)
    ms_slope, ms_intercept = ms_par[0], ms_par[1]
    ms_r_squared = np.corrcoef(dens_arr, ms_arr)[0, 1] ** 2

    result.update({
        'eps_coef': eps_coef, 'eps_exp': eps_exp, 'eps_r_squared': eps_r_squared,
        'min_samples_slope': ms_slope, 'min_samples_intercept': ms_intercept,
        'min_samples_r_squared': ms_r_squared,
    })

    if verbose:
        print(f"\nCalibration complete (target diameter {gt_target:.1f} nm):")
        print(f"  Eps         = {eps_coef:.2f} * Density^{eps_exp:.2f}  (R² = {eps_r_squared:.4f})")
        print(f"  min_samples = {ms_slope:.4g} * Density + {ms_intercept:.2f}  (R² = {ms_r_squared:.4f})")

    if show_plot:
        dens_smooth = np.linspace(dens_arr.min(), dens_arr.max(), 200)

        fig, axes = plt.subplots(2, 1, figsize=(7, 8))

        axes[0].scatter(dens_arr, best_epsilons, color='blue', label='Optimised epsilons')
        axes[0].plot(dens_smooth, eps_coef * dens_smooth ** eps_exp, color='red', linestyle='--',
                    label=f'Fit: eps = {eps_coef:.2f} · dens^{eps_exp:.2f}')
        axes[0].set_xlabel('Density [locs/nm²]')
        axes[0].set_ylabel('Epsilon [nm]')
        axes[0].set_title('Epsilon Calibration')
        axes[0].legend()
        axes[0].grid(True, alpha=0.3)

        axes[1].scatter(dens_arr, best_min_samples_list, color='blue', label='Optimised min_samples')
        axes[1].plot(dens_smooth, ms_slope * dens_smooth + ms_intercept, color='red', linestyle='--',
                    label=f'Fit: min_samples = {ms_slope:.4g} · dens + {ms_intercept:.2f}')
        axes[1].set_xlabel('Density [locs/nm²]')
        axes[1].set_ylabel('min_samples')
        axes[1].set_title('min_samples Calibration')
        axes[1].legend()
        axes[1].grid(True, alpha=0.3)

        plt.suptitle('DBSCAN Calibration (size-matched, joint eps + min_samples)')
        plt.tight_layout()
        plt.show()

    return result


# --- Ground-truth diagnostics ----------------------------------------------------

def diagnose_domain_packing(df, domain_scale=None, use_z=True):
    """
    Checks whether true domains (ground-truth cluster_label) are packed close
    enough to geometrically overlap, independent of any clustering algorithm.

    For each true domain (cluster_label != -1), computes its centroid and a
    characteristic radius (the RMS distance of its own points from that
    centroid, unless domain_scale overrides it — see Args). It then finds each
    domain's nearest neighbouring domain by centroid distance and compares that
    distance against the sum of the two domains' radii.

    If a domain's nearest-neighbour distance is LESS than the sum of the two
    radii, their point clouds are expected to interpenetrate — no DBSCAN
    (eps, min_samples) choice, and no choice of use_z, can separate two domains
    whose localizations are genuinely interspersed in space, because that
    information isn't in the data. A high frac_overlapping here means an
    ARI/F1 ceiling is coming from how densely generate_nucleus's Thomas-process
    seed placement packs domains (fit to match the real inter-domain g(r)), not
    from the clustering search — run this before spending more time tuning
    DBSCAN on a fraction that shows a high overlap fraction.

    Args:
        df:           DataFrame with [x [nm], y [nm], z [nm], cluster_label]
                      (ground truth; noise rows with cluster_label == -1 are
                      excluded)
        domain_scale: if given, use this fixed radius (nm) for every domain
                      instead of each domain's own point scatter — pass the
                      r_domain that generate_nucleus reports so small/sparse
                      domains (few points, especially after subsampling to a
                      low density fraction) don't get an unreliable radius
                      estimated from just a handful of points
        use_z:        if True (default), compute centroids/radii/distances in
                      3D (XYZ); if False, 2D (XY only) — match whatever you're
                      about to cluster with

    Returns:
        dict with keys:
            'n_domains':        number of true domains found
            'centroids':        (n_domains, 2 or 3) array of domain centroids
            'radii':            (n_domains,) array of per-domain radii (nm)
            'nn_distance':      (n_domains,) nearest-neighbour centroid
                                 distance from each domain to its closest
                                 other domain (nm)
            'overlap_margin':   (n_domains,) nn_distance - (own radius +
                                 neighbour's radius); negative means that pair
                                 geometrically overlaps
            'frac_overlapping': fraction of domains whose nearest neighbour
                                 overlaps them
    """
    cols = ["x [nm]", "y [nm]", "z [nm]"] if use_z else ["x [nm]", "y [nm]"]
    domains_only = df[df["cluster_label"] != -1]

    centroids = []
    radii = []
    for _, sub in domains_only.groupby("cluster_label")[cols]:
        pts = sub.to_numpy()
        centroid = pts.mean(axis=0)
        centroids.append(centroid)
        if domain_scale is not None:
            radii.append(float(domain_scale))
        else:
            radii.append(float(np.sqrt(np.mean(np.sum((pts - centroid) ** 2, axis=1)))))

    centroids = np.asarray(centroids)
    radii = np.asarray(radii)
    n_domains = len(centroids)

    if n_domains < 2:
        return {
            'n_domains': n_domains, 'centroids': centroids, 'radii': radii,
            'nn_distance': np.array([]), 'overlap_margin': np.array([]),
            'frac_overlapping': 0.0,
        }

    tree = cKDTree(centroids)
    dist, idx = tree.query(centroids, k=2)  # column 0 is the self-match
    nn_distance = dist[:, 1]
    overlap_margin = nn_distance - (radii + radii[idx[:, 1]])
    frac_overlapping = float(np.mean(overlap_margin < 0))

    return {
        'n_domains': n_domains,
        'centroids': centroids,
        'radii': radii,
        'nn_distance': nn_distance,
        'overlap_margin': overlap_margin,
        'frac_overlapping': frac_overlapping,
    }


def sweep_domain_scale(df, contour_bands, x_min, y_min, domain_scales, crop_bounds,
                       noise_fraction=None, min_samples_range=range(5, 55, 10),
                       use_z=True, ari_threshold=0.3, iou_threshold=0.5,
                       generate_kwargs=None, rng_seed=0, show_plot=True, verbose=True):
    """
    Sweeps generate_nucleus's domain_scale to find a value where simulated
    domains are BOTH geometrically separable (diagnose_domain_packing) and
    density-resolvable by DBSCAN (domain_detection_f1) — rather than tuning
    either one in isolation, which is what led to the domain_scale=100 (90%
    geometric overlap) vs domain_scale=300 (0% domain recovery from density
    dilution/over-merging) whiplash: a value that fixes one can break the
    other, so both need to be checked together.

    For each candidate domain_scale: reruns generate_nucleus with a fixed rng
    seed (so only domain_scale/noise_fraction differ across candidates, not
    the random draw), crops the result to crop_bounds (matching your
    calibration crop), measures geometric overlap with diagnose_domain_packing,
    and runs ONE quick optimize_dbscan_params call on that single fraction
    (not a full density sweep) to get its ARI/F1. Checking only the crop's own
    density (no subsampling) is enough: if a domain_scale can't be separated by
    DBSCAN at full density, it won't be recoverable at any lower density either
    — subsampling only makes an already-broken layout sparser, not more
    separable (this is exactly why F1 came back 0 at every density fraction
    for domain_scale=300 rather than just the low-density ones).

    Args:
        df:                 masked single-channel DataFrame (e.g. me3_df), as
                            passed to generate_nucleus
        contour_bands, x_min, y_min: from create_radial_contours / mask_origin,
                            as passed to generate_nucleus
        domain_scales:      list of candidate domain_scale values (nm) to try
        crop_bounds:        (xmin, xmax, ymin, ymax) in nm — generate_nucleus's
                            noisy output is cropped to this window before
                            measuring packing/F1; use the same crop as your
                            calibration
        noise_fraction:     fixed noise_fraction passed to every generate_nucleus
                            call, or None (default) to let each domain_scale
                            re-derive its own g(r)-based estimate. None is
                            recommended: the g(r) noise estimate is itself
                            sensitive to domain_scale (see generate_nucleus),
                            so holding noise_fraction fixed while only varying
                            domain_scale silently conflates the two
        min_samples_range:  candidate min_samples values for the quick DBSCAN
                            check — kept coarse by default since this sweep is
                            meant to narrow down a region, not be the final
                            calibration; pass a finer range once you've picked
                            a domain_scale
        use_z:              cluster in 3D (XYZ) if True, else 2D (XY only)
        ari_threshold:      forwarded to optimize_dbscan_params (only affects
                            its internal power-law fit, which this function
                            doesn't use — irrelevant here, kept for parity)
        iou_threshold:      forwarded to domain_detection_f1
        generate_kwargs:    extra kwargs forwarded to generate_nucleus (e.g.
                            match_spacing, noise_mode); do not include
                            domain_scale, noise_fraction, rng, or verbose —
                            those are set by this function
        rng_seed:           fixed seed reused for every candidate domain_scale,
                            so differences across candidates reflect
                            domain_scale/noise_fraction, not a different
                            random draw
        show_plot:          if True, plots geometric overlap fraction and
                            ARI/F1 side by side vs domain_scale
        verbose:            if True, prints one summary line per candidate

    Returns:
        pd.DataFrame, one row per domain_scale, with columns:
            domain_scale, noise_fraction_used, n_domains_in_region,
            frac_overlapping, median_overlap_margin, eps, min_samples,
            ari, f1, precision, recall
    """
    generate_kwargs = generate_kwargs or {}
    xmin, xmax, ymin, ymax = crop_bounds
    calibration_area_nm2 = (xmax - xmin) * (ymax - ymin)

    records = []
    if verbose:
        print(f"Sweeping domain_scale over {list(domain_scales)}...")

    for domain_scale in domain_scales:
        rng = np.random.default_rng(rng_seed)
        np.random.seed(rng_seed)  # spawn_nanodomains / add_noise_locs draw from the global state, not rng
        _, noisy_df, info = generate_nucleus(
            df, contour_bands, x_min, y_min,
            domain_scale=domain_scale, noise_fraction=noise_fraction,
            rng=rng, verbose=False, **generate_kwargs,
        )

        cropped = noisy_df[noisy_df["x [nm]"].between(xmin, xmax) &
                           noisy_df["y [nm]"].between(ymin, ymax)].copy()

        packing = diagnose_domain_packing(cropped, domain_scale=domain_scale, use_z=use_z)

        dbscan_result = optimize_dbscan_params(
            [cropped], calibration_area_nm2, min_samples_range=min_samples_range,
            use_z=use_z, ari_threshold=ari_threshold, iou_threshold=iou_threshold,
            show_plot=False, verbose=False,
        )

        has_result = len(dbscan_result['all_aris']) > 0
        eps = dbscan_result['all_epsilons'][0] if has_result else np.nan
        n_min_samples = dbscan_result['all_min_samples'][0] if has_result else np.nan
        ari = dbscan_result['all_aris'][0] if has_result else np.nan
        f1 = dbscan_result['all_f1s'][0] if has_result else np.nan
        precision = dbscan_result['all_precisions'][0] if has_result else np.nan
        recall = dbscan_result['all_recalls'][0] if has_result else np.nan

        records.append({
            'domain_scale': domain_scale,
            'noise_fraction_used': info['f_noise'],
            'n_domains_in_region': packing['n_domains'],
            'frac_overlapping': packing['frac_overlapping'],
            'median_overlap_margin': (float(np.median(packing['overlap_margin']))
                                      if packing['n_domains'] >= 2 else np.nan),
            'eps': eps, 'min_samples': n_min_samples,
            'ari': ari, 'f1': f1, 'precision': precision, 'recall': recall,
        })

        if verbose:
            eps_str = f"{eps:.1f} nm, min_samples={n_min_samples:.0f}" if has_result else "no result"
            ari_str = f"ARI={ari:.3f}, F1={f1:.3f} [P={precision:.2f} R={recall:.2f}]" if has_result else ""
            print(f"domain_scale={domain_scale:6.0f} nm | noise_fraction={info['f_noise']:.2f} | "
                  f"n_domains={packing['n_domains']:4d} | overlap={packing['frac_overlapping']:.0%} | "
                  f"{eps_str} -> {ari_str}")

    results_df = pd.DataFrame.from_records(records)

    if show_plot and len(results_df) > 0:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))

        axes[0].plot(results_df['domain_scale'], results_df['frac_overlapping'], 'o-', color='steelblue')
        axes[0].set_xlabel('domain_scale [nm]')
        axes[0].set_ylabel('Fraction of domains overlapping\ntheir nearest neighbour')
        axes[0].set_title('Geometric separability\n(diagnose_domain_packing)')
        axes[0].set_ylim(-0.05, 1.05)
        axes[0].grid(True, alpha=0.3)

        axes[1].plot(results_df['domain_scale'], results_df['f1'], 'o-', color='darkorange', label='F1')
        axes[1].plot(results_df['domain_scale'], results_df['ari'], 's--', color='steelblue', alpha=0.7, label='ARI')
        axes[1].set_xlabel('domain_scale [nm]')
        axes[1].set_ylabel('Score')
        axes[1].set_title('DBSCAN recoverability\n(single fraction, no subsampling)')
        axes[1].set_ylim(-0.05, 1.05)
        axes[1].legend()
        axes[1].grid(True, alpha=0.3)

        plt.suptitle('domain_scale sweep: separability vs. recoverability — look for both curves healthy at once')
        plt.tight_layout()
        plt.show()

    return results_df


# --- ARI / F1 calibration (earlier objective, kept for comparison) ---------------

def epsilon_cost_cluster(eps, coords, true_labels, min_samples=8, use_z=False):
    """
    Cost function for epsilon optimisation: returns 1 - ARI.

    Runs DBSCAN on XY (use_z=False) or XYZ (use_z=True) coords and compares
    predicted labels against ground-truth cluster_label values using ARI.
    ARI = 1 means perfect agreement; returning 1 - ARI converts it to a
    cost that scalar minimisers can drive toward zero.

    Noise points (label == -1 in either array) are treated as their own
    cluster by ARI, which penalises both over-splitting and over-merging.

    Args:
        eps:         DBSCAN neighbourhood radius in nm
        coords:      (N, 3) array of [x, y, z] in nm
        true_labels: (N,) array of ground-truth cluster IDs (cluster_label column)
        min_samples: DBSCAN min_samples parameter
        use_z:       if True, cluster in 3D (XYZ); if False, cluster in 2D (XY only)

    Returns:
        float in [0, 2]: 1 - ARI (lower is better)
    """
    fit_coords = coords[:, :3] if use_z else coords[:, :2]
    labels = DBSCAN(eps=eps, min_samples=min_samples, n_jobs=-1).fit_predict(fit_coords)
    if np.all(labels == -1):
        return 1.0
    return 1.0 - adjusted_rand_score(true_labels, labels)


def domain_detection_f1(true_labels, pred_labels, iou_threshold=0.5):
    """
    Domain-level detection F1: matches each true domain to its best-overlapping
    predicted DBSCAN cluster and scores whether that overlap is good enough to
    count the domain as "found", rather than scoring every point pair the way
    ARI does.

    Why this complements ARI (see epsilon_cost_cluster): ARI is a pairwise
    agreement score over ALL points, noise included. With the 15-50% background
    noise typical of generate_nucleus, noise-noise pairs can dominate the pair
    count, and a handful of adjacent domains merging can crater ARI even when
    most individual domains are cleanly recovered — ARI has no notion of "this
    specific domain was found." This metric asks that question directly: of the
    N true domains, how many have a predicted cluster covering most of their
    points and little else (Intersection-over-Union >= iou_threshold — the
    standard object-detection matching convention)? That is insensitive to the
    total noise count and to how many OTHER domains exist, so it does not
    inherit ARI's sensitivity to having many small clusters.

    Noise (label == -1) is excluded on both sides: a true domain can never be
    "matched" to predicted noise, and predicted noise is never scored as a
    spurious cluster (both would otherwise trivially inflate/deflate precision).

    Args:
        true_labels:   (N,) ground-truth cluster_label array (-1 = noise)
        pred_labels:   (N,) DBSCAN-predicted label array (-1 = noise)
        iou_threshold: minimum Intersection-over-Union for a match to count as
                       "found" (0.5 is the standard object-detection convention)

    Returns:
        dict with keys:
            'precision', 'recall', 'f1': domain-detection scores
            'tp', 'fp', 'fn':            matched / spurious / missed domain counts
            'n_true_domains', 'n_pred_clusters': counts excluding noise
    """
    true_labels = np.asarray(true_labels)
    pred_labels = np.asarray(pred_labels)

    true_unique = np.unique(true_labels)
    pred_unique = np.unique(pred_labels)

    C = contingency_matrix(true_labels, pred_labels, sparse=True).tocsr()
    true_sizes = np.asarray(C.sum(axis=1)).ravel()
    pred_sizes = np.asarray(C.sum(axis=0)).ravel()

    pred_noise_idx = np.where(pred_unique == -1)[0]
    pred_noise_col = int(pred_noise_idx[0]) if len(pred_noise_idx) else None

    matched_pred_cols = set()
    tp = 0

    for i, t in enumerate(true_unique):
        if t == -1:
            continue
        row = C.getrow(i)
        if row.nnz == 0:
            continue
        cols, overlaps = row.indices, row.data
        if pred_noise_col is not None:
            keep = cols != pred_noise_col
            cols, overlaps = cols[keep], overlaps[keep]
        if len(cols) == 0:
            continue

        best = np.argmax(overlaps)
        j, overlap = cols[best], overlaps[best]
        union = true_sizes[i] + pred_sizes[j] - overlap
        iou = overlap / union if union > 0 else 0.0
        if iou >= iou_threshold:
            tp += 1
            matched_pred_cols.add(j)

    n_true_domains = int(np.sum(true_unique != -1))
    n_pred_clusters = int(np.sum(pred_unique != -1))
    fn = n_true_domains - tp
    fp = n_pred_clusters - len(matched_pred_cols)

    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0.0

    return {
        'precision': precision, 'recall': recall, 'f1': f1,
        'tp': tp, 'fp': fp, 'fn': fn,
        'n_true_domains': n_true_domains, 'n_pred_clusters': n_pred_clusters,
    }


def optimize_epsilon(fraction_dfs, calibration_area_nm2, min_samples=8, use_z=False, show_plot=True):
    """
    Finds the optimal DBSCAN epsilon for each density fraction by maximising
    correct cluster assignment (ARI against ground-truth cluster_label).

    Each DataFrame in fraction_dfs must have columns
    [x [nm], y [nm], z [nm], cluster_label], where cluster_label is the
    ground-truth assigned by spawn_nanodomains (use -1 for noise from
    add_noise_locs). The function sweeps epsilon via a coarse grid then
    refines with bounded scalar minimisation, accepts the result if
    ARI > 0.3, and fits a power law eps = coef * density^exp in log-log
    space across all accepted fractions.

    Args:
        fraction_dfs:          list of DataFrames, one per density fraction
        calibration_area_nm2:  nucleus area in nm² used to compute density
        min_samples:           DBSCAN min_samples parameter
        use_z:                 if True, cluster in 3D (XYZ); if False, cluster in 2D (XY only)
        show_plot:             if True, plots log-log and linear density vs epsilon

    Returns:
        coef (float), exp (float), densities (list), best_epsilons (list)
        where eps = coef * density^exp
    """
    densities = []
    best_epsilons = []

    dims = "3D (XYZ)" if use_z else "2D (XY)"
    print(f"Starting ARI-based epsilon optimisation over {len(fraction_dfs)} fractions [{dims}]...")

    for i, df in enumerate(fraction_dfs):
        coords = df[["x [nm]", "y [nm]", "z [nm]"]].to_numpy()
        true_labels = df["cluster_label"].to_numpy()

        if len(coords) < min_samples:
            print(f"Fraction {i+1}: Skipped (too few localisations)")
            continue

        density = len(coords) / calibration_area_nm2

        # --- Stage 1: coarse grid search ---
        coarse_grid = np.arange(10, 225, 15.0)
        best_coarse_eps = coarse_grid[0]
        best_coarse_cost = 2.0

        for test_eps in coarse_grid:
            cost = epsilon_cost_cluster(test_eps, coords, true_labels, min_samples, use_z)
            if cost < best_coarse_cost:
                best_coarse_cost = cost
                best_coarse_eps = test_eps

        # --- Stage 2: bounded scalar minimisation within ±15 nm of coarse winner ---
        search_min = max(10.0, best_coarse_eps - 15.0)
        search_max = min(225.0, best_coarse_eps + 15.0)

        res = minimize_scalar(
            epsilon_cost_cluster,
            bounds=(search_min, search_max),
            args=(coords, true_labels, min_samples, use_z),
            method='bounded',
            options={'xatol': 0.2},
        )

        if res.success and (1.0 - res.fun) > 0.1:
            ari = 1.0 - res.fun
            densities.append(density)
            best_epsilons.append(res.x)
            print(f"Fraction {i+1}: Density {density:.6e} -> Eps {res.x:.2f} nm  (ARI {ari:.4f})")
        else:
            ari_str = f"{1.0 - res.fun:.4f}" if res.success else "opt failed"
            print(f"Fraction {i+1}: Density {density:.6e} | FAILED (ARI {ari_str})")

    if len(densities) < 2:
        print("\nError: not enough valid fractions for power-law fit.")
        return 0, 0, densities, best_epsilons

    # --- Fit power law in log-log space ---
    log_dens = np.log10(densities)
    log_eps = np.log10(best_epsilons)
    par = np.polyfit(log_dens, log_eps, 1)

    exp = par[0]
    coef = 10 ** par[1]
    r_squared = np.corrcoef(log_dens, log_eps)[0, 1] ** 2

    print(f"\nCalibration complete: Eps = {coef:.2f} * Density^{exp:.2f}  (R² = {r_squared:.4f})")

    if show_plot:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))

        fit_line = par[0] * np.array(log_dens) + par[1]
        axes[0].scatter(log_dens, log_eps, color='blue', label='Optimised epsilons')
        axes[0].plot(log_dens, fit_line, color='red', linestyle='--',
                     label=f'Fit: eps = {coef:.2f} · dens^{exp:.2f}')
        axes[0].set_xlabel('Log10(Density [locs/nm²])')
        axes[0].set_ylabel('Log10(Epsilon [nm])')
        axes[0].set_title('Log-Log Scale')
        axes[0].legend()
        axes[0].grid(True, alpha=0.3)

        dens_arr = np.array(densities)
        dens_smooth = np.linspace(dens_arr.min(), dens_arr.max(), 200)
        axes[1].scatter(dens_arr, best_epsilons, color='blue', label='Optimised epsilons')
        axes[1].plot(dens_smooth, coef * dens_smooth ** exp, color='red', linestyle='--',
                     label=f'Fit: eps = {coef:.2f} · dens^{exp:.2f}')
        axes[1].set_xlabel('Density [locs/nm²]')
        axes[1].set_ylabel('Epsilon [nm]')
        axes[1].set_title('Standard Scale')
        axes[1].legend()
        axes[1].grid(True, alpha=0.3)

        plt.suptitle(f'DBSCAN Epsilon Calibration (ARI-optimised)\nR² = {r_squared:.4f}')
        plt.tight_layout()
        plt.show()

    return coef, exp, densities, best_epsilons


def _plot_ari_vs_f1(ax_ari, ax_f1, densities, aris, f1s, precisions, recalls, iou_threshold):
    """
    Draws the ARI-vs-domain-detection-F1 diagnostic used by optimize_dbscan_params
    onto a pair of existing axes, so it can be shown either standalone (when too
    few fractions pass ari_threshold for a power-law fit) or as a row within the
    full calibration figure.
    """
    order = np.argsort(densities)
    dens_arr = np.asarray(densities)[order]

    ax_ari.plot(dens_arr, np.asarray(aris)[order], 'o-', color='steelblue')
    ax_ari.set_xlabel('Density [locs/nm²]')
    ax_ari.set_ylabel('ARI')
    ax_ari.set_title('ARI at winning (eps, min_samples)')
    ax_ari.set_ylim(-0.05, 1.05)
    ax_ari.grid(True, alpha=0.3)

    ax_f1.plot(dens_arr, np.asarray(f1s)[order], 'o-', color='darkorange', label='F1')
    ax_f1.plot(dens_arr, np.asarray(precisions)[order], 's--', color='seagreen', alpha=0.6, label='Precision')
    ax_f1.plot(dens_arr, np.asarray(recalls)[order], '^--', color='indianred', alpha=0.6, label='Recall')
    ax_f1.set_xlabel('Density [locs/nm²]')
    ax_f1.set_ylabel('Domain detection score')
    ax_f1.set_title(f'Domain-detection F1 (IoU ≥ {iou_threshold}) at same params')
    ax_f1.set_ylim(-0.05, 1.05)
    ax_f1.legend()
    ax_f1.grid(True, alpha=0.3)


def optimize_dbscan_params(fraction_dfs, calibration_area_nm2, min_samples_range=range(3, 21),
                           use_z=False, ari_threshold=0.3, iou_threshold=0.5,
                           show_plot=True, verbose=True):
    """
    Finds the DBSCAN (epsilon, min_samples) pair that maximises ARI against
    ground-truth cluster_label for each density fraction, then fits power-law
    calibration curves for BOTH parameters as functions of localization density.

    Extends optimize_epsilon() by searching min_samples jointly with epsilon
    instead of holding it fixed. min_samples interacts with epsilon — the
    noise/domain separation a given epsilon achieves shifts as min_samples
    changes — so optimizing epsilon alone at a fixed min_samples can miss the
    true joint optimum. For each candidate min_samples in min_samples_range,
    this runs the same two-stage search as optimize_epsilon (coarse grid, then
    bounded refinement around the coarse winner) and keeps whichever
    (eps, min_samples) pair achieves the highest ARI for that fraction.

    The search itself is still driven by ARI (unchanged objective). At each
    fraction's winning (eps, min_samples), DBSCAN is re-run once more and scored
    with domain_detection_f1 as well, purely for comparison — see that
    function's docstring for why ARI and domain-detection F1 can disagree (ARI
    is pairwise and noise-sensitive; F1 asks whether each individual domain was
    recovered). This F1 comparison is computed and reported for EVERY fraction
    that produced a result, independent of ari_threshold — if every fraction's
    ARI happens to fall below threshold (e.g. ARI is uniformly low), you still
    get the F1/precision/recall comparison instead of nothing, which is the
    whole point of checking whether ARI is even the right benchmark here.

    Each DataFrame in fraction_dfs must have columns
    [x [nm], y [nm], z [nm], cluster_label], where cluster_label is the
    ground-truth assigned by spawn_nanodomains / generate_nucleus (use -1 for
    noise). ari_threshold only controls which fractions feed the eps/min_samples
    power-law FIT (same convention as optimize_epsilon) — it does not gate
    whether a fraction gets reported or plotted at all; see 'all_*' below.

    Args:
        fraction_dfs:          list of DataFrames, one per density fraction
        calibration_area_nm2:  nucleus area in nm² used to compute density
        min_samples_range:     iterable of candidate min_samples values to search
        use_z:                 if True, cluster in 3D (XYZ); if False, 2D (XY only)
        ari_threshold:         minimum ARI for a fraction to be kept in the
                                eps/min_samples power-law fit (does not affect
                                whether F1 is computed/reported for that fraction)
        iou_threshold:         IoU threshold passed to domain_detection_f1 for the
                                comparison score (does not affect the ARI-driven search)
        show_plot:             if True, plots the ARI-vs-F1 diagnostic; also plots
                                the eps/min_samples calibration curves if at least
                                2 fractions passed ari_threshold
        verbose:               if True (default), prints per-min_samples progress within
                                each fraction (candidate eps/ARI, running best, elapsed
                                time) in addition to the per-fraction and final summary
                                lines. The full grid can take a while (two-stage epsilon
                                search x every min_samples x every fraction), so this is
                                on by default to make long runs easy to follow. Set to
                                False for a silent run.

    Returns:
        dict with keys:
            'eps_coef', 'eps_exp':                 eps = eps_coef * density^eps_exp
            'min_samples_coef', 'min_samples_exp':  min_samples = coef * density^exp
            'eps_r_squared', 'min_samples_r_squared': R² of each log-log fit
            'densities', 'best_epsilons', 'best_min_samples',
            'best_aris', 'best_f1s', 'best_precisions', 'best_recalls':
                values for fractions that passed ari_threshold (used in the fits)
            'all_densities', 'all_epsilons', 'all_min_samples',
            'all_aris', 'all_f1s', 'all_precisions', 'all_recalls':
                the same, for EVERY fraction that produced a result, regardless
                of ari_threshold — use these to inspect the ARI-vs-F1 comparison
                when few or no fractions passed the threshold
    """
    min_samples_list = list(min_samples_range)
    densities = []
    best_epsilons = []
    best_min_samples_list = []
    best_aris = []
    best_f1s = []
    best_precisions = []
    best_recalls = []

    # Unthresholded: every fraction that produced ANY result, regardless of
    # ari_threshold, so the ARI-vs-F1 comparison survives even when every
    # fraction's ARI falls below threshold.
    all_densities = []
    all_epsilons = []
    all_min_samples = []
    all_aris = []
    all_f1s = []
    all_precisions = []
    all_recalls = []

    dims = "3D (XYZ)" if use_z else "2D (XY)"
    n_combos = len(fraction_dfs) * len(min_samples_list)
    if verbose:
        print(f"Starting joint (eps, min_samples) ARI optimisation over {len(fraction_dfs)} fractions "
              f"[{dims}], min_samples in [{min_samples_list[0]}, {min_samples_list[-1]}] "
              f"({n_combos} (fraction, min_samples) combinations total)...")

    combo_count = 0
    for i, df in enumerate(fraction_dfs):
        coords = df[["x [nm]", "y [nm]", "z [nm]"]].to_numpy()
        true_labels = df["cluster_label"].to_numpy()

        if len(coords) < min(min_samples_list):
            if verbose:
                print(f"Fraction {i+1}/{len(fraction_dfs)}: Skipped (too few localisations)")
            combo_count += len(min_samples_list)
            continue

        density = len(coords) / calibration_area_nm2
        if verbose:
            print(f"Fraction {i+1}/{len(fraction_dfs)}: {len(coords):,} locs, "
                  f"density {density:.6e} locs/nm²")

        frac_best_eps = None
        frac_best_min_samples = None
        frac_best_ari = -1.0
        frac_start = time.perf_counter()

        for min_samples in min_samples_list:
            combo_count += 1

            if len(coords) < min_samples:
                if verbose:
                    print(f"    [{combo_count}/{n_combos}] min_samples={min_samples:2d}: "
                          f"skipped (fewer locs than min_samples)")
                continue

            # --- Stage 1: coarse grid search over epsilon ---
            coarse_grid = np.arange(10, 225, 15.0)
            best_coarse_eps = coarse_grid[0]
            best_coarse_cost = 2.0

            for test_eps in coarse_grid:
                cost = epsilon_cost_cluster(test_eps, coords, true_labels, min_samples, use_z)
                if cost < best_coarse_cost:
                    best_coarse_cost = cost
                    best_coarse_eps = test_eps

            # --- Stage 2: bounded scalar minimisation within ±15 nm of coarse winner ---
            search_min = max(10.0, best_coarse_eps - 15.0)
            search_max = min(225.0, best_coarse_eps + 15.0)

            res = minimize_scalar(
                epsilon_cost_cluster,
                bounds=(search_min, search_max),
                args=(coords, true_labels, min_samples, use_z),
                method='bounded',
                options={'xatol': 0.2},
            )

            if not res.success:
                if verbose:
                    print(f"    [{combo_count}/{n_combos}] min_samples={min_samples:2d}: optimisation failed")
                continue

            ari = 1.0 - res.fun
            is_new_best = ari > frac_best_ari
            if verbose:
                marker = "  <- new best for this fraction" if is_new_best else ""
                print(f"    [{combo_count}/{n_combos}] min_samples={min_samples:2d}: "
                      f"eps={res.x:6.2f} nm  ARI={ari:.4f}{marker}")
            if is_new_best:
                frac_best_ari = ari
                frac_best_eps = res.x
                frac_best_min_samples = min_samples

        elapsed = time.perf_counter() - frac_start

        if frac_best_eps is None:
            # every min_samples candidate failed to optimise at all
            if verbose:
                print(f"Fraction {i+1}/{len(fraction_dfs)}: Density {density:.6e} | "
                      f"FAILED (no successful optimisation)  [{elapsed:.1f}s]")
            continue

        # One extra DBSCAN fit at the ARI-winning params, purely to compute the
        # domain-detection F1 comparison score (see domain_detection_f1). Computed
        # unconditionally — not gated by ari_threshold — so a uniformly-low-ARI
        # run still yields a comparison instead of nothing.
        fit_coords = coords[:, :3] if use_z else coords[:, :2]
        pred_labels = DBSCAN(eps=frac_best_eps, min_samples=frac_best_min_samples,
                             n_jobs=-1).fit_predict(fit_coords)
        f1_result = domain_detection_f1(true_labels, pred_labels, iou_threshold=iou_threshold)

        all_densities.append(density)
        all_epsilons.append(frac_best_eps)
        all_min_samples.append(frac_best_min_samples)
        all_aris.append(frac_best_ari)
        all_f1s.append(f1_result['f1'])
        all_precisions.append(f1_result['precision'])
        all_recalls.append(f1_result['recall'])

        passed = frac_best_ari > ari_threshold
        if passed:
            densities.append(density)
            best_epsilons.append(frac_best_eps)
            best_min_samples_list.append(frac_best_min_samples)
            best_aris.append(frac_best_ari)
            best_f1s.append(f1_result['f1'])
            best_precisions.append(f1_result['precision'])
            best_recalls.append(f1_result['recall'])

        if verbose:
            status = "" if passed else f"  | below ari_threshold={ari_threshold}, excluded from power-law fit"
            print(f"Fraction {i+1}/{len(fraction_dfs)}: Density {density:.6e} -> "
                  f"Eps {frac_best_eps:.2f} nm, min_samples {frac_best_min_samples}  "
                  f"(ARI {frac_best_ari:.4f}, domain F1 {f1_result['f1']:.4f} "
                  f"[P={f1_result['precision']:.2f} R={f1_result['recall']:.2f}, "
                  f"{f1_result['tp']} tp / {f1_result['fp']} fp / {f1_result['fn']} fn])"
                  f"{status}  [{elapsed:.1f}s]")

    result = {
        'eps_coef': 0.0, 'eps_exp': 0.0, 'eps_r_squared': 0.0,
        'min_samples_coef': 0.0, 'min_samples_exp': 0.0, 'min_samples_r_squared': 0.0,
        'densities': densities, 'best_epsilons': best_epsilons,
        'best_min_samples': best_min_samples_list, 'best_aris': best_aris,
        'best_f1s': best_f1s, 'best_precisions': best_precisions, 'best_recalls': best_recalls,
        'all_densities': all_densities, 'all_epsilons': all_epsilons, 'all_min_samples': all_min_samples,
        'all_aris': all_aris, 'all_f1s': all_f1s, 'all_precisions': all_precisions, 'all_recalls': all_recalls,
    }

    if len(densities) < 2:
        if verbose:
            print(f"\nNot enough fractions passed ari_threshold={ari_threshold} for a power-law fit "
                  f"({len(densities)}/{len(all_densities)} passed) — no eps/min_samples calibration curve.")
        if show_plot and len(all_densities) > 0:
            fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
            _plot_ari_vs_f1(axes[0], axes[1], all_densities, all_aris, all_f1s,
                            all_precisions, all_recalls, iou_threshold)
            plt.suptitle('ARI vs domain-detection F1 (all fractions — too few passed ari_threshold to fit eps/min_samples)')
            plt.tight_layout()
            plt.show()
        return result

    # --- Fit power laws in log-log space ---
    log_dens = np.log10(densities)

    log_eps = np.log10(best_epsilons)
    eps_par = np.polyfit(log_dens, log_eps, 1)
    eps_exp, eps_coef = eps_par[0], 10 ** eps_par[1]
    eps_r_squared = np.corrcoef(log_dens, log_eps)[0, 1] ** 2

    log_min_samples = np.log10(best_min_samples_list)
    ms_par = np.polyfit(log_dens, log_min_samples, 1)
    ms_exp, ms_coef = ms_par[0], 10 ** ms_par[1]
    ms_r_squared = np.corrcoef(log_dens, log_min_samples)[0, 1] ** 2

    result.update({
        'eps_coef': eps_coef, 'eps_exp': eps_exp, 'eps_r_squared': eps_r_squared,
        'min_samples_coef': ms_coef, 'min_samples_exp': ms_exp, 'min_samples_r_squared': ms_r_squared,
    })

    if verbose:
        print(f"\nCalibration complete:")
        print(f"  Eps         = {eps_coef:.2f} * Density^{eps_exp:.2f}  (R² = {eps_r_squared:.4f})")
        print(f"  min_samples = {ms_coef:.2f} * Density^{ms_exp:.2f}  (R² = {ms_r_squared:.4f})")

    if show_plot:
        dens_arr = np.array(densities)
        dens_smooth = np.linspace(dens_arr.min(), dens_arr.max(), 200)

        fig, axes = plt.subplots(3, 2, figsize=(12, 12))

        axes[0, 0].scatter(log_dens, log_eps, color='blue', label='Optimised epsilons')
        axes[0, 0].plot(log_dens, eps_par[0] * log_dens + eps_par[1], color='red', linestyle='--',
                        label=f'Fit: eps = {eps_coef:.2f} · dens^{eps_exp:.2f}')
        axes[0, 0].set_xlabel('Log10(Density [locs/nm²])')
        axes[0, 0].set_ylabel('Log10(Epsilon [nm])')
        axes[0, 0].set_title('Epsilon Calibration — Log-Log Scale')
        axes[0, 0].legend()
        axes[0, 0].grid(True, alpha=0.3)

        axes[0, 1].scatter(dens_arr, best_epsilons, color='blue', label='Optimised epsilons')
        axes[0, 1].plot(dens_smooth, eps_coef * dens_smooth ** eps_exp, color='red', linestyle='--',
                        label=f'Fit: eps = {eps_coef:.2f} · dens^{eps_exp:.2f}')
        axes[0, 1].set_xlabel('Density [locs/nm²]')
        axes[0, 1].set_ylabel('Epsilon [nm]')
        axes[0, 1].set_title('Epsilon Calibration — Standard Scale')
        axes[0, 1].legend()
        axes[0, 1].grid(True, alpha=0.3)

        axes[1, 0].scatter(log_dens, log_min_samples, color='blue', label='Optimised min_samples')
        axes[1, 0].plot(log_dens, ms_par[0] * log_dens + ms_par[1], color='red', linestyle='--',
                        label=f'Fit: min_samples = {ms_coef:.2f} · dens^{ms_exp:.2f}')
        axes[1, 0].set_xlabel('Log10(Density [locs/nm²])')
        axes[1, 0].set_ylabel('Log10(min_samples)')
        axes[1, 0].set_title('min_samples Calibration — Log-Log Scale')
        axes[1, 0].legend()
        axes[1, 0].grid(True, alpha=0.3)

        axes[1, 1].scatter(dens_arr, best_min_samples_list, color='blue', label='Optimised min_samples')
        axes[1, 1].plot(dens_smooth, ms_coef * dens_smooth ** ms_exp, color='red', linestyle='--',
                        label=f'Fit: min_samples = {ms_coef:.2f} · dens^{ms_exp:.2f}')
        axes[1, 1].set_xlabel('Density [locs/nm²]')
        axes[1, 1].set_ylabel('min_samples')
        axes[1, 1].set_title('min_samples Calibration — Standard Scale')
        axes[1, 1].legend()
        axes[1, 1].grid(True, alpha=0.3)

        # Diagnostic: does ARI actually track domain-detection F1? Uses ALL
        # fractions that produced a result (not just the ari_threshold-passing
        # subset used for the fits above), so it stays informative even when
        # most fractions failed to pass threshold. If the two diverge (e.g. F1
        # stays high while ARI collapses), that points at ARI's noise-pair-count
        # sensitivity rather than a real drop in cluster quality.
        _plot_ari_vs_f1(axes[2, 0], axes[2, 1], all_densities, all_aris, all_f1s,
                        all_precisions, all_recalls, iou_threshold)

        plt.suptitle(f'DBSCAN Calibration (ARI-optimised, joint eps + min_samples)')
        plt.tight_layout()
        plt.show()

    return result


# --- Matched-domain calibration (alternative objective to size matching) ----------

def match_domains(true_labels, pred_labels, xy=None, iou_threshold=0.5, min_points=10, percentile=75.0):
    """
    One-to-one matching of predicted DBSCAN clusters to ground-truth domains,
    scored per domain instead of as a population average.

    A predicted cluster and a true domain are a candidate pair if they share
    localizations; the pair's score is the Intersection-over-Union (IoU) of
    their localization sets. Pairs are accepted greedily from the highest IoU
    down, each domain and each cluster used at most once, and only pairs with
    IoU >= iou_threshold count as a detection. Noise (label -1) is never
    matched on either side.

    Differences from domain_detection_f1 (kept unchanged): the matching is
    strictly one-to-one and ranked by IoU (not by raw overlap), and this also
    returns what a detection score alone cannot say -- how well the SIZE of
    each found domain is measured, and in which direction the errors go
    (domains split into several clusters vs. several domains merged into one).

    Args:
        true_labels:   (N,) ground-truth cluster_label array (-1 = noise)
        pred_labels:   (N,) predicted label array (-1 = noise)
        xy:            optional (N, 2+) coordinates in nm. If given, each matched
                       pair's diameter (2 x percentile of point-to-centroid
                       distance in xy, as in calculate_geometric_gt_target) is
                       measured on both sides and their ratio reported.
        iou_threshold: minimum IoU for a pair to count as a detection
        min_points:    a matched pair's size ratio is only measured when both
                       the domain and the cluster have at least this many points
        percentile:    percentile defining the diameter

    Returns:
        dict with keys:
            'precision', 'recall', 'f1', 'tp', 'fp', 'fn'
            'n_true_domains', 'n_pred_clusters': counts excluding noise
            'n_split':   true domains from which two or more predicted clusters
                         each draw most (> 50%) of their points (over-segmentation)
            'n_merged':  predicted clusters that hold most (> 50%) of the points
                         of two or more true domains (under-segmentation)
            'frac_clustered': fraction of localizations assigned to any cluster
            'matches':   DataFrame, one row per detection: true_label, pred_label,
                         iou, n_true, n_pred (+ true_diameter, pred_diameter,
                         size_ratio if xy was given)
            'median_size_ratio', 'size_ratio_q25', 'size_ratio_q75': predicted /
                         true diameter over the detections (NaN without xy or
                         without a measurable detection)
    """
    true_labels = np.asarray(true_labels)
    pred_labels = np.asarray(pred_labels)
    true_unique, true_inv = np.unique(true_labels, return_inverse=True)
    pred_unique, pred_inv = np.unique(pred_labels, return_inverse=True)

    cont = contingency_matrix(true_labels, pred_labels, sparse=True).tocoo()
    true_sizes = np.bincount(true_inv, minlength=len(true_unique))
    pred_sizes = np.bincount(pred_inv, minlength=len(pred_unique))

    keep = (true_unique[cont.row] != -1) & (pred_unique[cont.col] != -1)
    rows, cols, overlap = cont.row[keep], cont.col[keep], cont.data[keep].astype(float)
    iou = overlap / (true_sizes[rows] + pred_sizes[cols] - overlap)

    # greedy one-to-one assignment, best IoU first
    candidates = np.flatnonzero(iou >= iou_threshold)
    candidates = candidates[np.argsort(-iou[candidates], kind="stable")]
    used_true, used_pred, matched = set(), set(), []
    for k in candidates:
        r, c = int(rows[k]), int(cols[k])
        if r in used_true or c in used_pred:
            continue
        used_true.add(r)
        used_pred.add(c)
        matched.append((r, c, float(iou[k])))

    n_true = int(np.sum(true_unique != -1))
    n_pred = int(np.sum(pred_unique != -1))
    tp = len(matched)
    fp, fn = n_pred - tp, n_true - tp
    precision = tp / n_pred if n_pred else 0.0
    recall = tp / n_true if n_true else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0.0

    # error direction
    mostly_this_domain = overlap / pred_sizes[cols] > 0.5   # cluster drawn mostly from this domain
    most_of_domain = overlap / true_sizes[rows] > 0.5       # cluster holds most of this domain
    n_split = int(np.sum(np.bincount(rows[mostly_this_domain], minlength=len(true_unique)) >= 2))
    n_merged = int(np.sum(np.bincount(cols[most_of_domain], minlength=len(pred_unique)) >= 2))

    matches = pd.DataFrame({
        "true_label": [true_unique[r] for r, _, _ in matched],
        "pred_label": [pred_unique[c] for _, c, _ in matched],
        "iou": [v for _, _, v in matched],
        "n_true": [int(true_sizes[r]) for r, _, _ in matched],
        "n_pred": [int(pred_sizes[c]) for _, c, _ in matched],
    })

    ratios = np.array([])
    if xy is not None:
        xy = np.asarray(xy)[:, :2]
        true_groups = _group_indices(true_inv)
        pred_groups = _group_indices(pred_inv)

        def diameter(idx):
            if len(idx) < min_points:
                return np.nan
            pts = xy[idx]
            return 2.0 * np.percentile(np.linalg.norm(pts - pts.mean(axis=0), axis=1), percentile)

        matches["true_diameter"] = [diameter(true_groups[r]) for r, _, _ in matched]
        matches["pred_diameter"] = [diameter(pred_groups[c]) for _, c, _ in matched]
        matches["size_ratio"] = matches["pred_diameter"] / matches["true_diameter"]
        ratios = matches["size_ratio"].dropna().to_numpy(dtype=float)

    q25, q50, q75 = np.percentile(ratios, [25, 50, 75]) if len(ratios) else (np.nan, np.nan, np.nan)
    return {
        "precision": precision, "recall": recall, "f1": f1, "tp": tp, "fp": fp, "fn": fn,
        "n_true_domains": n_true, "n_pred_clusters": n_pred,
        "n_split": n_split, "n_merged": n_merged,
        "frac_clustered": float(np.mean(pred_labels != -1)) if len(pred_labels) else 0.0,
        "matches": matches,
        "median_size_ratio": float(q50), "size_ratio_q25": float(q25), "size_ratio_q75": float(q75),
    }


def _group_indices(codes):
    """[indices of the points with code 0, code 1, ...] for an integer code array (one sort, no per-group mask)."""
    order = np.argsort(codes, kind="stable")
    counts = np.bincount(codes)
    return np.split(order, np.cumsum(counts)[:-1])


def _size_cost_from_labels(xy, labels, gt_target, min_points=10, percentile=75.0, continent_multiple=4.0):
    """
    domain_size_cost's value for an existing clustering (same placeholder and
    continent rules), plus the plain mean diameter of the clusters with at
    least min_points. Lets one DBSCAN run be scored by both objectives.

    Returns:
        (cost_nm, mean_diameter_nm, n_clusters); cost 1e5 and NaN if no cluster
    """
    valid = labels != -1
    if not np.any(valid):
        return 1e5, np.nan, 0
    xy = xy[valid]
    codes = np.unique(labels[valid], return_inverse=True)[1]
    continent_cutoff = continent_multiple * gt_target
    sizes, real = [], []
    for idx in _group_indices(codes):
        if len(idx) < min_points:
            sizes.append(20.0)
            continue
        pts = xy[idx]
        diameter = 2.0 * np.percentile(np.linalg.norm(pts - pts.mean(axis=0), axis=1), percentile)
        real.append(diameter)
        sizes.append(continent_cutoff * 5.0 if diameter > continent_cutoff else diameter)
    return abs(float(np.mean(sizes)) - gt_target), (float(np.mean(real)) if real else np.nan), len(sizes)


def domain_match_cost(eps, coords, true_labels, min_samples=8, iou_threshold=0.5, use_z=False):
    """
    Cost function for matched-domain calibration: 1 - F1 of match_domains.

    Where domain_size_cost asks "are the clusters, on average, the right size?",
    this asks "is each true domain found as its own cluster?". It cannot be
    satisfied by a few clusters of the right mean size, by fragments cancelling
    merged clusters, or by any set of clusters that are not the simulated domains.

    Args:
        eps:           DBSCAN neighbourhood radius in nm
        coords:        (N, 3) array of [x, y, z] in nm
        true_labels:   (N,) ground-truth cluster_label array (-1 = noise)
        min_samples:   DBSCAN min_samples parameter
        iou_threshold: forwarded to match_domains
        use_z:         if True, cluster in 3D (XYZ); if False, 2D (XY only)

    Returns:
        float in [0, 1] (lower is better); 1.0 if DBSCAN found no cluster
    """
    fit_coords = coords[:, :3] if use_z else coords[:, :2]
    labels = DBSCAN(eps=eps, min_samples=min_samples, n_jobs=-1).fit_predict(fit_coords)
    if np.all(labels == -1):
        return 1.0
    return 1.0 - match_domains(true_labels, labels, iou_threshold=iou_threshold)["f1"]


def score_dbscan_grid(df, eps_grid, min_samples_range, gt_target, use_z=False, iou_threshold=0.5,
                      min_points=10, percentile=75.0, continent_multiple=4.0, share_neighbors=True):
    """
    Runs DBSCAN at every (eps, min_samples) of a grid on one localization table
    and scores each clustering with BOTH calibration objectives: matched-domain
    F1 (match_domains) and the size-matching cost (domain_size_cost's value).

    Built to be usable on a whole nucleus (hundreds of thousands of
    localizations), not only a crop: with share_neighbors, the neighbour search
    -- nearly all of DBSCAN's run time -- is done once, at the largest eps, and
    every (eps, min_samples) reuses that neighbour graph (DBSCAN on a
    precomputed sparse distance graph gives the same clusters as DBSCAN on the
    coordinates). The graph holds every pair of localizations within max(eps);
    if that does not fit in memory, set share_neighbors=False (plain DBSCAN per
    grid point, much slower) or lower the largest eps.

    Args:
        df:                 DataFrame with [x [nm], y [nm], z [nm], cluster_label]
        eps_grid:           eps candidates in nm
        min_samples_range:  min_samples candidates
        gt_target:          ground-truth diameter in nm (for the size cost)
        use_z:              if True, cluster in 3D (XYZ); if False, 2D (XY only)
        iou_threshold:      forwarded to match_domains
        min_points, percentile, continent_multiple: as in domain_size_cost
        share_neighbors:    reuse one neighbour graph for the whole grid

    Returns:
        DataFrame, one row per (eps, min_samples): eps, min_samples, f1,
        precision, recall, n_true_domains, n_pred_clusters, frac_clustered,
        size_cost_nm, mean_diameter_nm
    """
    coords = df[["x [nm]", "y [nm]", "z [nm]"]].to_numpy()
    true_labels = df["cluster_label"].to_numpy()
    fit_coords = coords[:, :3] if use_z else coords[:, :2]
    eps_grid = np.asarray(eps_grid, dtype=float)

    graph = None
    if share_neighbors:
        from sklearn.neighbors import NearestNeighbors, sort_graph_by_row_values
        nn = NearestNeighbors(radius=float(eps_grid.max()), n_jobs=-1).fit(fit_coords)
        graph = nn.radius_neighbors_graph(fit_coords, mode="distance")  # includes each point itself (distance 0)
        graph = sort_graph_by_row_values(graph, warn_when_not_sorted=False)

    rows = []
    for eps in eps_grid:
        for min_samples in min_samples_range:
            if len(coords) < min_samples:
                continue
            if graph is not None:
                labels = DBSCAN(eps=eps, min_samples=min_samples, metric="precomputed", n_jobs=-1).fit_predict(graph)
            else:
                labels = DBSCAN(eps=eps, min_samples=min_samples, n_jobs=-1).fit_predict(fit_coords)
            score = match_domains(true_labels, labels, iou_threshold=iou_threshold)
            cost, mean_diameter, _ = _size_cost_from_labels(coords[:, :2], labels, gt_target, min_points,
                                                            percentile, continent_multiple)
            rows.append({"eps": float(eps), "min_samples": int(min_samples),
                         **{k: score[k] for k in ("f1", "precision", "recall", "n_true_domains",
                                                  "n_pred_clusters", "frac_clustered")},
                         "size_cost_nm": cost, "mean_diameter_nm": mean_diameter})
    return pd.DataFrame(rows)


def _fit_calibration_curves(densities, epsilons, min_samples):
    """eps = coef * density^exp (log-log fit) and min_samples = slope * density + intercept, with R^2 of each."""
    dens = np.asarray(densities, dtype=float)
    eps_arr = np.asarray(epsilons, dtype=float)
    ms_arr = np.asarray(min_samples, dtype=float)

    def r_squared(x, y):  # 0 for a constant series (no trend to explain), not NaN
        return float(np.corrcoef(x, y)[0, 1] ** 2) if np.ptp(x) > 0 and np.ptp(y) > 0 else 0.0

    eps_exp, eps_log_coef = np.polyfit(np.log10(dens), np.log10(eps_arr), 1)
    ms_slope, ms_intercept = np.polyfit(dens, ms_arr, 1)
    return {
        "eps_coef": float(10 ** eps_log_coef), "eps_exp": float(eps_exp),
        "eps_r_squared": r_squared(np.log10(dens), np.log10(eps_arr)),
        "min_samples_slope": float(ms_slope), "min_samples_intercept": float(ms_intercept),
        "min_samples_r_squared": r_squared(dens, ms_arr),
    }


def optimize_dbscan_domain_matching(fraction_dfs, calibration_area_nm2, gt_target=None,
                                    min_samples_range=range(3, 21), eps_grid=None,
                                    iou_threshold=0.5, f1_threshold=0.3, cost_threshold=50.0,
                                    min_points=10, percentile=75.0, continent_multiple=4.0,
                                    use_z=False, share_neighbors=True, verbose=True):
    """
    Matched-domain counterpart of optimize_dbscan_size_matching: for each
    density fraction, the DBSCAN (eps, min_samples) with the highest
    domain-detection F1 (match_domains), then the same calibration curves

        eps = eps_coef * density^eps_exp
        min_samples = min_samples_slope * density + min_samples_intercept

    so cluster.cluster_dbscan_density_corrected can evaluate either result.

    The search is a plain grid (score_dbscan_grid) rather than a grid plus
    scalar refinement: F1 is piecewise constant in eps, and one shared
    neighbour graph per fraction makes the whole grid cheap enough to run on an
    entire simulated nucleus as well as on a crop. fraction_dfs can be either;
    calibration_area_nm2 must be the matching area (mask area for a nucleus,
    in-mask crop area for a crop).

    Every grid point is scored with the size-matching cost too, so the result
    also carries the size-matching optimum ON THE SAME GRID AND DATA
    ('size_matching'), which is what compare_calibration_objectives needs for a
    like-for-like comparison. Ties in F1 are broken by the lower size cost.

    A fraction enters the curve fits only if its best F1 reaches f1_threshold:
    an (eps, min_samples) that finds almost no domain is not an optimum worth
    fitting, however it ranks against its neighbours. If fewer than two
    fractions pass, no curve is fitted ('densities' has < 2 entries) -- that
    means the simulated ground truth is not recoverable by DBSCAN on this grid
    (see diagnose_domain_packing), not that the search failed.

    Args:
        fraction_dfs:          list of DataFrames, one per density fraction,
                               each with [x [nm], y [nm], z [nm], cluster_label]
        calibration_area_nm2:  area in nm^2 used to compute density
        gt_target:             ground-truth diameter in nm for the size cost; if
                               None, calculate_geometric_gt_target(fraction_dfs[0])
        min_samples_range:     min_samples candidates
        eps_grid:              eps candidates in nm (default 10..220 in steps of
                               15, optimize_dbscan_size_matching's coarse grid)
        iou_threshold:         forwarded to match_domains
        f1_threshold:          minimum best F1 for a fraction to enter the fits
        cost_threshold:        size-matching's own inclusion rule (nm), applied
                               to the 'size_matching' sub-result
        min_points, percentile, continent_multiple: as in domain_size_cost
        use_z:                 if True, cluster in 3D (XYZ); if False, 2D (XY only)
        share_neighbors:       see score_dbscan_grid
        verbose:               print per-fraction progress and a summary

    Returns:
        dict with keys:
            'objective': 'domain_matching', 'gt_target', 'iou_threshold', 'f1_threshold'
            'eps_coef', 'eps_exp', 'eps_r_squared',
            'min_samples_slope', 'min_samples_intercept', 'min_samples_r_squared'
            'densities', 'best_epsilons', 'best_min_samples', 'best_f1s':
                fractions that passed f1_threshold (used in the fits)
            'all_densities', 'all_epsilons', 'all_min_samples', 'all_f1s',
            'all_precisions', 'all_recalls': every fraction
            'size_matching': the same layout for the size-matching optimum of the
                same grid ('all_size_errors' / 'best_size_errors' instead of F1)
            'grid': DataFrame of every (fraction, eps, min_samples) score
                (score_dbscan_grid's columns + fraction_index, density)
    """
    if gt_target is None:
        gt_target = calculate_geometric_gt_target(fraction_dfs[0], min_points=min_points, percentile=percentile)
    eps_grid = np.arange(10, 225, 15.0) if eps_grid is None else np.asarray(eps_grid, dtype=float)
    min_samples_list = list(min_samples_range)

    if verbose:
        print(f"Starting (eps, min_samples) grid scored by DOMAIN MATCHING and size matching over "
              f"{len(fraction_dfs)} fractions [{'3D (XYZ)' if use_z else '2D (XY)'}]: IoU >= {iou_threshold}, "
              f"target diameter {gt_target:.1f} nm, {len(eps_grid)} eps in [{eps_grid[0]:.0f}, {eps_grid[-1]:.0f}] nm "
              f"x {len(min_samples_list)} min_samples in [{min_samples_list[0]}, {min_samples_list[-1]}]...")

    match = {k: [] for k in ("densities", "epsilons", "min_samples", "f1s", "precisions", "recalls")}
    size = {k: [] for k in ("densities", "epsilons", "min_samples", "size_errors")}
    grids = []
    for i, df in enumerate(fraction_dfs):
        if len(df) < min(min_samples_list):
            if verbose:
                print(f"Fraction {i+1}/{len(fraction_dfs)}: Skipped (too few localisations)")
            continue
        density = len(df) / calibration_area_nm2
        start = time.perf_counter()
        grid = score_dbscan_grid(df, eps_grid, min_samples_list, gt_target, use_z=use_z,
                                 iou_threshold=iou_threshold, min_points=min_points, percentile=percentile,
                                 continent_multiple=continent_multiple, share_neighbors=share_neighbors)
        grids.append(grid.assign(fraction_index=i, density=density))

        m = grid.sort_values(["f1", "size_cost_nm"], ascending=[False, True]).iloc[0]
        s = grid.sort_values(["size_cost_nm", "f1"], ascending=[True, False]).iloc[0]
        for k, v in zip(match, (density, m["eps"], int(m["min_samples"]), m["f1"], m["precision"], m["recall"])):
            match[k].append(v)
        for k, v in zip(size, (density, s["eps"], int(s["min_samples"]), s["size_cost_nm"])):
            size[k].append(v)
        if verbose:
            print(f"Fraction {i+1}/{len(fraction_dfs)}: {len(df):,} locs, {int(m['n_true_domains'])} true domains "
                  f"[{time.perf_counter() - start:.0f}s]\n"
                  f"    domain matching: eps {m['eps']:.0f} nm, min_samples {int(m['min_samples'])} -> F1 {m['f1']:.3f} "
                  f"(P {m['precision']:.2f}, R {m['recall']:.2f}), {int(m['n_pred_clusters'])} clusters, "
                  f"size cost {m['size_cost_nm']:.1f} nm\n"
                  f"    size matching:   eps {s['eps']:.0f} nm, min_samples {int(s['min_samples'])} -> F1 {s['f1']:.3f} "
                  f"(P {s['precision']:.2f}, R {s['recall']:.2f}), {int(s['n_pred_clusters'])} clusters, "
                  f"size cost {s['size_cost_nm']:.1f} nm")

    def assemble(every, passed, score_key):
        res = {"eps_coef": 0.0, "eps_exp": 0.0, "eps_r_squared": 0.0,
               "min_samples_slope": 0.0, "min_samples_intercept": 0.0, "min_samples_r_squared": 0.0,
               "densities": [v for v, p in zip(every["densities"], passed) if p],
               "best_epsilons": [v for v, p in zip(every["epsilons"], passed) if p],
               "best_min_samples": [v for v, p in zip(every["min_samples"], passed) if p],
               f"best_{score_key}": [v for v, p in zip(every[score_key], passed) if p],
               **{f"all_{k}": v for k, v in every.items()}}
        if sum(passed) >= 2:
            res.update(_fit_calibration_curves(res["densities"], res["best_epsilons"], res["best_min_samples"]))
        return res

    result = {"objective": "domain_matching", "gt_target": gt_target,
              "iou_threshold": iou_threshold, "f1_threshold": f1_threshold}
    result.update(assemble(match, [f >= f1_threshold for f in match["f1s"]], "f1s"))
    result["size_matching"] = {"objective": "size_matching (grid)", "gt_target": gt_target,
                               **assemble(size, [e < cost_threshold for e in size["size_errors"]], "size_errors")}
    result["grid"] = pd.concat(grids, ignore_index=True) if grids else pd.DataFrame()

    if verbose:
        n_pass = len(result["densities"])
        if n_pass < 2:
            print(f"\nNo domain-matching curve: {n_pass}/{len(match['f1s'])} fractions reached F1 >= {f1_threshold} "
                  f"(best F1 {max(match['f1s'], default=0.0):.3f}). The simulated domains are not recoverable "
                  f"by DBSCAN on this grid.")
        else:
            print(f"\nDomain-matching calibration ({n_pass}/{len(match['f1s'])} fractions with F1 >= {f1_threshold}):")
            print(f"  Eps         = {result['eps_coef']:.2f} * Density^{result['eps_exp']:.2f}  "
                  f"(R² = {result['eps_r_squared']:.4f})")
            print(f"  min_samples = {result['min_samples_slope']:.4g} * Density + "
                  f"{result['min_samples_intercept']:.2f}  (R² = {result['min_samples_r_squared']:.4f})")
    return result


def compare_calibration_objectives(fraction_dfs, calibration_area_nm2, size_result, match_result,
                                   gt_target=None, use_z=False, iou_threshold=0.5, min_points=10,
                                   percentile=75.0):
    """
    Scores the size-matching and the domain-matching optimum of every density
    fraction with the same set of measurements, so the two objectives can be
    compared directly. Each method is evaluated at its own per-fraction optimum
    ('all_epsilons' / 'all_min_samples'), not at its fitted curve: this compares
    what each objective picks, before any curve fitting.

    Args:
        fraction_dfs:          the fractions BOTH results were optimised on
                               (whole nucleus or crop)
        calibration_area_nm2:  area in nm^2 used to compute density
        size_result:           output of optimize_dbscan_size_matching, or
                               optimize_dbscan_domain_matching(...)['size_matching']
        match_result:          output of optimize_dbscan_domain_matching
        gt_target:             ground-truth diameter in nm (default: size_result's)
        use_z, iou_threshold, min_points, percentile: as in the optimisers

    Returns:
        DataFrame, one row per (fraction, method), with columns:
            method ('size matching' | 'domain matching'), density_per_um2, n_locs,
            eps, min_samples,
            f1, precision, recall, n_true_domains, n_pred_clusters, clusters_per_domain,
            n_split, n_merged, frac_clustered,
            mean_diameter_nm (clusters with >= min_points; NaN if none), diameter_ratio
            (mean_diameter_nm / gt_target), size_cost_nm (the size-matching objective),
            median_size_ratio, size_ratio_q25, size_ratio_q75 (predicted / true
            diameter over the matched domains), n_size_ratios (how many matched
            domains that median rests on)
    """
    gt_target = size_result["gt_target"] if gt_target is None else gt_target
    rows = []
    for df in fraction_dfs:
        coords = df[["x [nm]", "y [nm]", "z [nm]"]].to_numpy()
        true_labels = df["cluster_label"].to_numpy()
        density = len(coords) / calibration_area_nm2
        fit_coords = coords[:, :3] if use_z else coords[:, :2]

        for method, res in (("size matching", size_result), ("domain matching", match_result)):
            hit = np.flatnonzero(np.isclose(res["all_densities"], density, rtol=1e-9))
            if len(hit) == 0:  # this objective produced nothing for this fraction
                continue
            eps, min_samples = float(res["all_epsilons"][hit[0]]), int(res["all_min_samples"][hit[0]])
            labels = DBSCAN(eps=eps, min_samples=min_samples, n_jobs=-1).fit_predict(fit_coords)
            score = match_domains(true_labels, labels, xy=coords, iou_threshold=iou_threshold,
                                  min_points=min_points, percentile=percentile)
            cost, mean_diameter, _ = _size_cost_from_labels(coords[:, :2], labels, gt_target, min_points, percentile)

            row = {"method": method, "density_per_um2": density * 1e6, "n_locs": len(coords),
                   "eps": eps, "min_samples": min_samples}
            row.update({k: score[k] for k in ("f1", "precision", "recall", "n_true_domains", "n_pred_clusters")})
            row["clusters_per_domain"] = score["n_pred_clusters"] / max(score["n_true_domains"], 1)
            row.update({k: score[k] for k in ("n_split", "n_merged", "frac_clustered")})
            row.update({"mean_diameter_nm": mean_diameter, "diameter_ratio": mean_diameter / gt_target,
                        "size_cost_nm": cost})
            row.update({k: score[k] for k in ("median_size_ratio", "size_ratio_q25", "size_ratio_q75")})
            row["n_size_ratios"] = int(score["matches"]["size_ratio"].notna().sum())
            rows.append(row)
    return pd.DataFrame(rows)


def plot_objective_comparison(table, title=None, iou_threshold=0.5):
    """
    Size matching vs domain matching, panel by panel, from the table of
    compare_calibration_objectives. Top row: is each simulated domain found
    (F1, recall, precision, clusters per true domain)? Bottom row: is its size
    right (mean cluster diameter and matched-pair diameter, both relative to
    ground truth), and which parameters each objective chose.

    Args:
        table:         output of compare_calibration_objectives
        title:         optional figure title
        iou_threshold: IoU used for the matching (for the panel title only)

    Returns:
        the matplotlib Figure
    """
    styles = {"size matching": dict(color="#eb6834", marker="o"),
              "domain matching": dict(color="#2a78d6", marker="s")}
    panels = [
        ("f1", f"Domain-detection F1 (IoU ≥ {iou_threshold})", (0, 1.02), 1.0),
        ("recall", "Recall: true domains found", (0, 1.02), 1.0),
        ("precision", "Precision: clusters that are a true domain", (0, 1.02), 1.0),
        ("clusters_per_domain", "Clusters found per true domain", None, 1.0),
        ("diameter_ratio", "Mean cluster diameter ÷ ground truth", None, 1.0),
        ("median_size_ratio", "Matched domains: measured ÷ true diameter", None, 1.0),
        ("eps", "Chosen eps (nm)", None, None),
        ("min_samples", "Chosen min_samples", None, None),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(17, 7.5), sharex=True)
    for ax, (col, label, ylim, ideal) in zip(axes.ravel(), panels):
        if ideal is not None:
            ax.axhline(ideal, color="0.45", lw=1, ls=":", zorder=1)
        for method, style in styles.items():
            g = table[table["method"] == method].sort_values("density_per_um2")
            if g.empty:
                continue
            ax.plot(g["density_per_um2"], g[col], lw=2, ms=6, mec="white", mew=1, label=method, zorder=3, **style)
            if col == "median_size_ratio":  # interquartile range of the per-domain ratios
                ok = g["median_size_ratio"].notna()
                ax.vlines(g.loc[ok, "density_per_um2"], g.loc[ok, "size_ratio_q25"], g.loc[ok, "size_ratio_q75"],
                          color=style["color"], lw=1.2, alpha=0.6, zorder=2)
        ax.set_title(label, fontsize=10, loc="left")
        if ylim is not None:
            ax.set_ylim(*ylim)
        elif ideal is not None:  # start at zero and keep the ideal line in view
            ax.set_ylim(0, max(ax.get_ylim()[1], ideal * 1.15))
        else:
            ax.set_ylim(0, ax.get_ylim()[1] * 1.05)
        if col == "median_size_ratio" and table[col].notna().sum() == 0:
            ax.text(0.5, 0.5, "no matched domain\nlarge enough to measure", transform=ax.transAxes,
                    ha="center", va="center", color="0.4", fontsize=9)
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel("Localization density (locs/µm²)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(0.985, 1.0), ncol=2, frameon=False, fontsize=10)
    fig.suptitle(title or "Calibration objective: size matching vs domain matching", x=0.01, ha="left", fontsize=12)
    fig.text(0.01, 0.005, "Dotted line = ideal value. Each method is scored at its own optimum for that density "
             "fraction; bars in the matched-domain panel are the interquartile range.", fontsize=8.5, color="0.35")
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))
    plt.show()
    return fig
