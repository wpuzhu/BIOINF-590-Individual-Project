"""CPU benchmark for a local edge-coherence extension of Refit Moran."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_svg_optimization import evaluate, simulate
from stbench.multiscale_svg import calibrated_moran


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed-start", type=int, default=7100)
    parser.add_argument("--replicates", type=int, default=8)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    args.out.mkdir(parents=True, exist_ok=False)
    ranking, calibration = [], []
    for seed in range(args.seed_start, args.seed_start + args.replicates):
        for stress in (False, True):
            for depth in (1., .25):
                for all_null in (False, True):
                    coords, counts, exposure, labels = simulate(seed, depth, stress, all_null)
                    if stress:
                        exposure_rng = np.random.default_rng(seed + 200000)
                        exposure = np.maximum(.0125, exposure_rng.poisson(80 * exposure) / 80)
                    rng = np.random.default_rng(seed + 100001)
                    broad, joint = calibrated_moran(counts, exposure, coords, rng, focal=True)
                    names = ("Refit Moran", "Refit Moran + focal")
                    rows, null = evaluate(labels, dict(zip(names, (broad[0], joint[0]))),
                                          dict(zip(names, (broad[1], joint[1]))),
                                          dict(seed=seed, depth=depth, stress=stress, all_null=all_null))
                    ranking.extend(rows)
                    calibration.extend(null)
        print(f"Finished seed {seed}", flush=True)
    pd.DataFrame(ranking).to_csv(args.out / "ranking.csv", index=False)
    pd.DataFrame(calibration).to_csv(args.out / "calibration.csv", index=False)
    (args.out / "design.json").write_text(json.dumps(dict(
        seed_start=args.seed_start, replicates=args.replicates, pilot_draws=32,
        null_draws=199, neighborhoods=[6, 8, 24]), indent=2) + "\n")


if __name__ == "__main__":
    main()
