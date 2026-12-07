"""Summarize per-gene spatial stability and conditional Monte Carlo uncertainty."""
import argparse
from pathlib import Path

import pandas as pd

from run_spatial_resampling import STRATA


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    spatial, calibration, examples = [], [], []
    for f in sorted(args.results.glob("*_spatial.csv.gz")):
        sample = f.name.removesuffix("_spatial.csv.gz")
        s = pd.read_csv(f)
        c = pd.read_csv(args.results / f"{sample}_mc.csv.gz")
        if not s.gene.equals(c.gene):
            raise ValueError(f"Unmatched gene order in {sample}")
        for k in (50, 100):
            for model in STRATA:
                top = s[f"{model} rank"] <= k
                selected = s.loc[top, f"{model} top{k}_frequency"]
                widths = s.loc[top, f"{model} rank_high"] - s.loc[top, f"{model} rank_low"]
                spatial.append(dict(sample=sample, model=model, k=k,
                                    median_top_k_frequency=selected.median(),
                                    median_rank_interval_width=widths.median(),
                                    at_least_80pct=int((selected >= .8).sum())))
        for model in STRATA:
            fixed, refit = f"{model} fixed", f"{model} refit"
            a, b = c[f"{fixed} BH q"] <= .10, c[f"{refit} BH q"] <= .10
            lo, hi = c[f"{model} refit_minus_fixed_tail_low"], c[f"{model} refit_minus_fixed_tail_high"]
            calibration.append(dict(sample=sample, model=model, fixed_calls=int(a.sum()),
                                    refit_calls=int(b.sum()), fixed_only=int((a & ~b).sum()),
                                    refit_only=int((b & ~a).sum()),
                                    refit_lower_tail_interval=int((hi < 0).sum()),
                                    refit_higher_tail_interval=int((lo > 0).sum())))
            for idx in c.index[a ^ b]:
                examples.append(dict(sample=sample, model=model, gene=c.gene[idx],
                                     rank=s[f"{model} rank"][idx],
                                     rank_low=s[f"{model} rank_low"][idx],
                                     rank_high=s[f"{model} rank_high"][idx],
                                     top100_frequency=s[f"{model} top100_frequency"][idx],
                                     fixed_q=c[f"{fixed} BH q"][idx], refit_q=c[f"{refit} BH q"][idx],
                                     fixed_tail_low=c[f"{fixed} tail_low"][idx],
                                     fixed_tail_high=c[f"{fixed} tail_high"][idx],
                                     refit_tail_low=c[f"{refit} tail_low"][idx],
                                     refit_tail_high=c[f"{refit} tail_high"][idx]))
    for name, rows in (("stability_summary", spatial), ("calibration_summary", calibration),
                       ("threshold_disagreements", examples)):
        pd.DataFrame(rows).to_csv(args.results / f"{name}.csv", index=False)


if __name__ == "__main__":
    main()
