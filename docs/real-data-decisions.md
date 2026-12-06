# Choosing SVG candidates when ground truth is unknown

The goal is to recover more true spatial signals **at a comparable cost in false discoveries**, or to show clearly when a method buys sensitivity at the expense of reliability. At a fixed ranking, expanding the list can add both real signals and false calls. Changing the ranking can improve both outcomes, but that gain must be demonstrated on data with known truth. On measured tissue, neither the true SVG count nor the realised FDR is directly observable.

| Evidence | What it can tell us | What can go wrong |
|---|---|---|
| Known signals and null controls | How candidate recovery changes as a decision threshold is relaxed, and whether null calls exceed their intended rate | Results depend on whether the controls represent real nuisance structure |
| Matched top-25, 50, 100 and 200 lists | How much results agree at the same follow-up budget | Agreement can reflect shared depth or tissue-composition effects |
| Adjacent sections and independent donors | Whether candidates recur within one specimen and across people | Biology can differ between donors. Shared capture artifacts can also recur |
| Depth perturbation and spatial maps | Whether a candidate depends on shallow spots, a few outliers, or a specific spatial scale | Stable artifacts can survive both checks. Spot-level perturbations do not create biological replicates |

## A practical reporting rule

1. **Choose the follow-up budget before looking at replication.** Compare methods at the same list sizes. For formal testing, freeze the procedure and validate calibration with matched negative controls or realistic synthetic nulls. Avoid treating the nominal p-values as demonstrated real-tissue FDR.
2. **Report a core list and an exploratory list.** When follow-up is expensive, prioritize candidates high in the discovery ranking with support in independent donors and a coherent spatial pattern. Keep reproducible small patches and plausible donor-specific candidates in an exploratory list, with their support and uncertainty recorded. Report both list sizes and the evidence used to promote a candidate.
3. **Check the whole curve.** Show overlap across budgets, report individual donor-pair results, and inspect the maps for disagreements. Use held-out data for evaluating any threshold or rule chosen on discovery data. Additional donor-level replication, depth thinning, negative probes, and map agreement would strengthen this decision.

Our contribution is to test whether depth-adjusted ranking moves the trade-off in a useful direction and to show where the evidence stops. A stronger real-tissue ranking is supported by reproducibility and complementary controls. Estimating the fraction of biologically true discoveries requires additional assumptions or independent measurements.
