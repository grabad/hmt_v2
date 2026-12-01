"""
Simulated two-colour sSMLM movie from one SR-EV chromatin configuration -- the hmt_v3 version of
hmt_v1/Simulation/master2.m. Separate from steps 01-05 (it makes test data, it does not analyse any).

    config-N.txt(.gz)
      -> heterochromatin / euchromatin per monomer (coordination number, on the whole configuration)
      -> primary + secondary antibody + dyes on each compartment:
             heterochromatin -> AF647 ("me3" channel)      euchromatin -> CF680 ("ac" channel)
      -> blinking, at a rate set so that on average --active-per-frame dyes are on per frame
      -> spatial.tif (zeroth order, both dyes) + spectral.tif (first order), frame-aligned, with camera noise
      -> ground-truth tables, the spectral calibration (run_config.json + a calibration image pair), qc.png

Labelling follows master2.m / sim_anti.m: 25 % of monomers get a primary, AF647 on heterochromatin and
CF680 on euchromatin, 25 000 frames, 100 nm pixels, 10 background photons per pixel. Photons per frame
(1000, split 45 : 55 between the two orders) and the dye spectra come from the single-dye controls in
hmt_v1/Simulation/blink_stats. Everything else is the default of the hmt_v3.srev config classes; edit
channel_config() below to change a parameter.

    python drivers/srev_movie.py                                   # hmt_v1/Simulation/config-1.txt
    python drivers/srev_movie.py --config "sr-ev_raw/SRRW-.../config-7.txt.gz" --out srev_movies/a1p2_7
    python drivers/srev_movie.py --frames 2000                     # quick look

Next (outside Python): fit spatial.tif with ThunderSTORM, calibrate RainbowSTORM from calibration/ (or
run_config.json["spectral_calibration"]), read the centroids off spectral.tif, and score positions and
dye assignment against resolved_localizations_gt.parquet.
"""
import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
from hmt_v3 import srev  # noqa: E402  (needs the repo root on sys.path first)

# compartment -> (channel name, dye), as in master2.m (identity 2 = heterochromatin = AF647)
CHANNELS = (
    ("heterochromatin", "me3", srev.spectral.AF647),
    ("euchromatin", "ac", srev.spectral.CF680),
)


def channel_config(compartment, name, dye, n_frames, labeling_efficiency, seed):
    """One channel's SrEvSimConfig. The camera, PSF and frame count must be the same for every channel."""
    return srev.pipeline.SrEvSimConfig(
        labeling=srev.labeling.LabelingConfig(labeling_efficiency=labeling_efficiency),
        photophysics=srev.photophysics.PhotophysicsConfig(n_frames=n_frames, mean_photons_per_frame=1000.0),
        camera=srev.render.CameraConfig(pixel_size_nm=100.0, background_photons_per_pixel=10.0, read_noise_e=1.0),
        render=srev.render.RenderConfig(),
        compartment_filter=compartment, channel_name=name, dye=dye, seed=seed,
    )


def count_fluorophores(monomers, configs):
    """Dyes each channel will carry: a labelling-only pass with the channel's own seed (so the real run places the same ones)."""
    counts = []
    for cfg in configs:
        targets = srev.pipeline.select_labeling_targets(monomers, cfg).reset_index(drop=True).copy()
        targets["monomer_id"] = np.arange(len(targets), dtype=np.int64)
        counts.append(len(srev.labeling.label_monomers(targets, cfg.labeling, rng=np.random.default_rng(cfg.seed))[2]))
    return counts


def qc_figure(result, spectral_config, camera, path):
    """Max projections of both stacks, one frame with its true emitters, and the centroid check on isolated blinks."""
    spatial = tifffile.imread(result["written"]["spatial_tiff"])
    spectral = tifffile.imread(result["written"]["spectral_tiff"])
    gt = pd.read_parquet(result["written"]["resolved_localizations_gt"])
    px = camera.pixel_size_nm

    # blinks with no other emitter on during any of their frames: their spectrum is theirs alone
    active = srev.render.expand_active_frames(result["fluorophores"], result["blink_events"], extra_columns=("dye",))
    per_frame = active.groupby("frame")["blink_id"].transform("size")
    alone = set(active["blink_id"][per_frame == 1]) - set(active["blink_id"][per_frame > 1])
    iso = gt[gt["blink_id"].isin(alone)].copy()
    measured, adu = srev.spectral.measure_spectral_centroids(
        result["written"]["spectral_tiff"], iso["frame_start"], iso["x [nm]"], iso["y [nm]"],
        camera, spectral_config, background="camera",
        column_window_px=tuple(np.add(srev.spectral.kernel_extent_px(result["kernels"], spectral_config), (-3, 3))),
    )
    iso["measured_nm"] = measured

    by_frame = active.groupby("frame")["dye"].agg(["size", "nunique"])
    both = by_frame.index[(by_frame["size"] == 2) & (by_frame["nunique"] == 2)]
    show = int(both[0]) if len(both) else int(by_frame["size"].idxmax())
    on = active[active["frame"] == show]

    fig, axes = plt.subplots(2, 3, figsize=(16, 7), gridspec_kw={"width_ratios": [1, 2, 1.6]})
    axes[0, 0].imshow(spatial.mean(axis=0), cmap="gray"); axes[0, 0].set_title(f"spatial.tif: mean of {len(spatial)} frames")
    axes[0, 1].imshow(spectral.mean(axis=0), cmap="gray"); axes[0, 1].set_title("spectral.tif: mean")
    axes[1, 0].imshow(spatial[show], cmap="gray"); axes[1, 0].set_title(f"spatial frame {show}")
    axes[1, 1].imshow(spectral[show], cmap="gray"); axes[1, 1].set_title(f"spectral frame {show} (circles: true positions)")
    for _, row in on.iterrows():
        for ax in axes[1, :2]:
            ax.plot(row["x [nm]"] / px - 0.5, row["y [nm]"] / px - 0.5, "o", mfc="none", ms=14,
                    mec="tab:red" if row["dye"] == "AF647" else "tab:cyan")

    ax = axes[0, 2]
    for dye, color in (("AF647", "tab:red"), ("CF680", "tab:cyan")):
        sub = result["fluorophores"][result["fluorophores"]["dye"] == dye]
        ax.scatter(sub["x [nm]"] / px, sub["y [nm]"] / px, s=0.2, color=color, label=f"{dye}: {len(sub):,} dyes")
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.legend(markerscale=20, fontsize=8); ax.set_title("true dye positions (px)")

    ax = axes[1, 2]
    bins = np.arange(640, 740, 2)
    for dye, color in (("AF647", "tab:red"), ("CF680", "tab:cyan")):
        sub = iso[(iso["dye"] == dye) & np.isfinite(iso["measured_nm"])]
        if len(sub):
            ax.hist(sub["measured_nm"], bins=bins, alpha=0.6, color=color,
                    label=f"{dye}: true {sub['emission_centroid_nm'].mean():.1f}, measured median {sub['measured_nm'].median():.1f} nm (n={len(sub)})")
    ax.set_xlabel("spectral centroid of blinks alone in their frames (nm)"); ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return iso


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "hmt_v1" / "Simulation" / "config-1.txt",
                        help="SR-EV config-N.txt or config-N.txt.gz")
    parser.add_argument("--out", type=Path, default=None, help="output folder (default: srev_movies/<config name>)")
    parser.add_argument("--frames", type=int, default=25000, help="frames in the movie (master2.m: 25000)")
    parser.add_argument("--active-per-frame", type=float, default=0.5,
                        help="mean number of dyes on per frame, both channels together; sets k_on")
    parser.add_argument("--labeling-efficiency", type=float, default=0.25, help="fraction of monomers given a primary antibody")
    parser.add_argument("--seed", type=int, default=0, help="base seed (channels use seed+1, seed+2; rendering noise uses seed)")
    args = parser.parse_args()
    out = args.out or REPO_ROOT / "srev_movies" / args.config.name.split(".")[0]

    t0 = time.time()
    params = srev.io.resolve_srev_run_params(args.config)
    monomers, meta = srev.io.parse_config_txt(args.config, length_unit_to_nm=params.get("length_unit_to_nm", 10.0))
    monomers = srev.compartments.classify_compartments(monomers)
    print(f"{args.config.name}: {len(monomers):,} monomers  {monomers['compartment'].value_counts().to_dict()}")

    configs = [channel_config(comp, name, dye, args.frames, args.labeling_efficiency, args.seed + 1 + i)
               for i, (comp, name, dye) in enumerate(CHANNELS)]
    n_dyes = count_fluorophores(monomers, configs)
    k_on = srev.photophysics.k_on_for_active_emitters(sum(n_dyes), args.active_per_frame, configs[0].photophysics)
    configs = [replace(cfg, photophysics=replace(cfg.photophysics, k_on_per_ms=k_on)) for cfg in configs]
    print(f"dyes: {dict(zip((c[1] for c in CHANNELS), n_dyes))}  ->  k_on = {k_on:.3g} /ms for {args.active_per_frame} on per frame")

    spectral_config = srev.spectral.SpectralConfig()
    result = srev.pipeline.run_multichannel_pipeline(
        monomers, configs, spectral_config, out, source_path=args.config,
        input_meta={**meta, "run_params": params}, seed=args.seed,
    )

    camera = replace(configs[0].camera, frame_shape=result["frame_shape"])
    H, W = result["frame_shape"]
    px = camera.pixel_size_nm
    srev.spectral.render_calibration_pair(
        np.linspace(0.15, 0.45, 3) * W * px, np.linspace(0.2, 0.8, 3) * H * px, (620, 660, 700, 740, 780),
        photons_per_line=3000.0, frame_shape=(H, W), camera_config=camera, render_config=configs[0].render,
        spectral_config=spectral_config, rng=np.random.default_rng(args.seed), output_dir=out / "calibration",
    )
    iso = qc_figure(result, spectral_config, camera, out / "qc.png")

    blinks = result["blink_events"]
    print(f"frame {H} x {W} px, {args.frames} frames, {blinks['n_frames_on'].sum() / args.frames:.2f} dyes on per frame")
    for name, ch in result["channels"].items():
        sec, fl = ch["secondaries"], ch["fluorophores"]
        print(f"  {name}: {len(ch['monomers']):,} monomers -> {len(ch['primaries']):,} primaries -> {len(sec):,} secondaries -> "
              f"{len(fl):,} dyes ({len(fl) / max(len(sec), 1):.2f} per secondary) -> {len(ch['blink_events']):,} blinks")
    for dye, sub in iso[np.isfinite(iso["measured_nm"])].groupby("dye"):
        print(f"  {dye} centroid, blinks alone in their frames: true {sub['emission_centroid_nm'].mean():.1f} nm, "
              f"measured median {sub['measured_nm'].median():.1f} nm (n={len(sub)})")
    print(f"written to {out}  ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
