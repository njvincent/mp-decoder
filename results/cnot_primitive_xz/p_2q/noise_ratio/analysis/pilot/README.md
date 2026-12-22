# What drives the falling crossings?

**The clearest downward drift occurs in memory with unusually noisy
measurements.** When the measurement flip rate is 15 times the data flip
rate in one sector, the crossing falls by 24% from the 5/7 pair to 13/19.
At the two lower ratios the first two crossings stay level or rise. The
available hub data show a large effect of gate noise on the failure rate,
with no evidence yet of an additional downward drift.

This December 21 pilot addresses [priority 1](../../../../../../plans/meeting_12_11_plan.md#3-hybrid-diagnostics)
using 696,400 local trials and 14,760,000 archived trials. All results below
use the default logarithmic depth and the unchanged synchronous decoder.
A crossing is a finite-size estimate. These sizes cannot establish an
asymptotic threshold or a required depth scaling.

![Crossings in the memory, baseline and target-hub experiments](crossings.png)

## Check against X-only memory

At `T = L`, the two-sector driver uses single-qubit depolarizing probability
`p₁ = 1.5p` and measurement flip probability `q = p`. The X component flips
with probability `η = 2p₁/3 = p`, matching the X-only experiment. The
comparison uses final X failure, three message sweeps and up to `2L` ideal
cleanup rounds. See Lake, [§IV D, Fig. 7 and Table II](https://arxiv.org/pdf/2510.08056v3#page=18)
for the equal-bit-flip numerical benchmark.

Across 15 matched points at `L = 5, 7, 13` and `p = 1.3–1.7%`, the
root-mean-square difference was **0.85 standard errors** and the largest
absolute difference was 1.71. The pointwise rates agree within sampling
uncertainty. The 5/7 crossing is particularly sensitive to small fluctuations
because the two curves are close.

| X-sector crossing | M1check | Archived X-only |
| --- | ---: | ---: |
| 5/7 | 1.493% [1.460, 1.604] | 1.437% [1.422, 1.450] |
| 7/13 | 1.471% [1.422, 1.512] | 1.469% [1.455, 1.490] |

## Compare like size pairs

Each entry is the **ordinary data flip rate η in percent** where the
memory block or target hub has the same probability of final failure in
either sector for the two sizes. Brackets give 68% intervals from binomial
resampling. A dash means that the pilot lacks one of the sizes.

| Run | q/η | 5/7 | 7/11 | 11/13 | 13/19 |
| --- | ---: | ---: | ---: | ---: | ---: |
| M1 | 1 | 1.457 [1.397, 1.521] | 1.466 [1.445, 1.495] | — | — |
| M1.5 | 1.5 | 1.171 [1.162, 1.181] | 1.206 [1.197, 1.213] | 1.168 [1.159, 1.178] | — |
| M15 | 15 | 0.241 [0.230, 0.244] | 0.211 [0.208, 0.214] | 0.194 [0.193, 0.195] | 0.184 [0.182, 0.187] |
| Hprev | 1.5 | 0.403 [0.399, 0.405] | 0.454 [0.452, 0.455] | 0.466 [0.459, 0.473] | 0.471 [0.470, 0.473] |
| Hhom | 1.5 | 0.880 [0.846, 0.928] | 0.920 [0.908, 1.007] | — | — |

**Measurement noise.** All three memory runs last `2L` rounds. From 5/7
to 7/11, M15 falls by 12.4%, while M1 changes by +0.6% and M1.5 by +3.0%.
M1.5 returns near its starting value at 11/13. This supports a contribution
from the relative measurement rate. Larger M1 and M1.5 sizes remain open.

**Gate noise.** Both hub schedules have `N = L` partners and a gap of five
ordinary rounds. At `L = 11` and `p₁ = q = 0.7%` (`η = 0.467%`), the target
failed in 48,676 of 100,000 Hprev trials (`p₂ = 7%`) and 8 of 800 Hhom
trials (`p₂ = 0.7%`). The larger gate noise substantially increased the
failure probability. Both central crossing estimates rise from 5/7 to 7/11,
with overlapping intervals for Hhom. Hprev continues to rise through 13/19.
The comparison changes total noise as well as its concentration on gate
rounds. The hub lasts `8L − 5` rounds, longer than M1.5. Only two pairs are
shared by both hub runs, and Hhom has 800 trials per point.

## Data and reproducibility

- [Point counts and rates](points.csv) include the archived trial count in
  each aggregate, X and Z failures, and unfinished cleanups. Unfinished
  cleanups are counted separately and stayed below 0.8% at every two-sector
  point. [Matched rates](matched.csv) compare M1check with X-only, and
  Hprev with Hhom at equal ordinary noise. The difference is first minus
  second. The standard error combines independent binomial variances.
- [Crossings](crossings.csv) include both the run's `p` and the common `η`
  axis, plus the sector results. All CSV probabilities are fractions.
  Use the [implementation notes](../../../../../../docs/implementation.md#468-hybrid-noise-diagnostics)
  for the saturation cut, interpolation, intervals and archive conventions.
  Adjacent pairs reuse one size, so differences between crossings are
  descriptive. The reported intervals are pointwise.
- The archived X-only, M1.5 and Hprev runs have 100,000 trials per point.
  The original M15 grid has 20,000 per point. M15's 5/7 crossing was
  beyond the original upper limit of 3.4%, so the pilot extends the grid to
  4%. New trials use Julia 1.12.6 with four threads. Treat the recorded
  elapsed times as local wall times only. Several runs had long pauses.

Open the [XZ noise ratio notebook](../../../../../../notebooks/cnot_primitive_xz_noise_ratio_analysis.ipynb)
with its default settings or reproduce the analysis from the project root
in the notebook Python environment. The optional output path must be new.

```bash
python notebooks/noise_ratio.py --batch pilot
```

The following commands reproduce the local grids under a separate batch
name. They use the original seeds, so the resulting trials are duplicates
of the pilot and should be analyzed separately.

```bash
export BATCH=pilot_replay THREADS_PER_TASK=4
pilot_run() { bash jobs/cnot_primitive_xz_noise_ratio_scan.sh "$1" --local; }
L_LIST="5 7 13" P_LIST="0.013 0.014 0.015 0.016 0.017" TOTAL_TRIALS=8000 pilot_run M1check
L_LIST="5 7" P_LIST="0.013 0.014 0.015 0.016 0.017" TOTAL_TRIALS=12000 SEED_BASE=12112027 pilot_run M1check
L_LIST="5 7 11" P_LIST="0.012 0.013 0.014 0.015 0.016 0.017" TOTAL_TRIALS=5000 pilot_run M1
L_LIST="11" P_LIST="0.025 0.027 0.028 0.029 0.030 0.031 0.032" TOTAL_TRIALS=4000 pilot_run M15
L_LIST="11" P_LIST="0.025 0.027 0.028 0.029 0.030 0.031 0.032 0.033 0.034" TOTAL_TRIALS=8000 SEED_BASE=12112027 pilot_run M15
L_LIST="5 7" P_LIST="0.035 0.036 0.037 0.038 0.039 0.040" TOTAL_TRIALS=20000 pilot_run M15
L_LIST="5 7 11" P_LIST="0.006 0.007 0.008 0.009 0.010 0.011 0.012 0.013 0.014 0.015 0.016" TOTAL_TRIALS=800 pilot_run Hhom
```

The most informative extension is to add M1 at 13 and 19, M1.5 at 19,
and Hhom at 13 and 19 with more trials. That would give all five runs the
same four size pairs before extending Hprev and Hhom to 29.
