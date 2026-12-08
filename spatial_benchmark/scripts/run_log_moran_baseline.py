"""Backfill classical log-normalized Moran on the saved Experiment B scenarios."""
import argparse
from pathlib import Path

import pandas as pd

from run_svg_optimization import evaluate, simulate
from stbench.methods import knn_weights, lognorm, morans_i


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--existing", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    keys = ["seed", "depth", "stress", "all_null"]
    configurations = pd.read_csv(args.existing / "calibration.csv")[keys].drop_duplicates()
    ranking, calibration = [], []
    for row in configurations.itertuples(index=False):
        info = row._asdict()
        xy, x, _, labels = simulate(**info)
        score, p = morans_i(lognorm(x), knn_weights(xy))
        a, b = evaluate(labels, {"Log Moran": score}, {"Log Moran": p}, info)
        ranking.extend(a)
        calibration.extend(b)
    args.out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(ranking).to_csv(args.out / "ranking.csv", index=False)
    pd.DataFrame(calibration).to_csv(args.out / "calibration.csv", index=False)


if __name__ == "__main__":
    main()
