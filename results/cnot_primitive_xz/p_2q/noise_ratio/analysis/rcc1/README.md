# Noise ratio and crossing drift through L = 41

**The memory crossings fall at all three measurement-to-data ratios.**
Between the 7/13 and 29/41 size pairs, the estimated crossing falls by
20.1% in M1, 21.0% in M1.5 and 19.1% in M15. The [pilot](../pilot/README.md)
saw the clearest decline at high measurement noise. Extending the scan
shows that the decline also occurs when the measurement and per-sector
data flip probabilities are equal, without CNOTs.

The [executed notebook](../../../../../../notebooks/cnot_primitive_xz_noise_ratio_analysis.ipynb)
shows the 12 odd prime sizes from 3 through 41, the X and Z sectors, hub controls and the separate
X-only check. This report covers the five main runs at the default depth
`Z = ceil(log₁.₅ L)` with up to `2L` rounds of ideal cleanup.

## Consecutive prime sizes

![Block and sector crossings for consecutive prime sizes](crossings.png)

The horizontal axis places each pair at the geometric mean of its sizes.
The vertical axis is the per-sector data flip probability η = 2p₁/3 in
percent. Arrows mark the limits of the sampled grid. A cross marks a
reversal after a downward crossing. Dashed bars span wide gaps between
sampled rates. The [crossing table](crossings.csv) also includes the
probability that any control fails.

- The M15 5/7 crossing lies above 3.4% on its own p axis. The pilot separately extended
  this grid to 4%.
- The M1 block crossing falls from 1.606% at 17/19 to 1.158% at 19/23.
  Depth increases from 7 to 8 for the first pair and stays at 8 for the
  second. At the [fixed sampled rates](fixed_rates.csv), every run's
  failure estimate falls from 17 to 19, rises from 19 to 23 and falls
  again from 37 to 41. Several changes are small relative to their errors.
  Separating depth from size requires data at different depths for the same size.
- At 37/41, Hprev has 2 versus 1 target failures at p = 3% and 9 versus 10
  at 3.5%, each out of 20,000. The ordering reverses at 4%. The formal
  3.25% crossing comes from this low-count fluctuation.

## Memory against the target hub

The [wider pairs](wide_crossings.csv) extend the 7/13 and 13/19 comparisons
in the [meeting plan](../../../../../../plans/meeting_12_11_plan.md#2-what-the-existing-results-establish).
Entries give the block crossing in **η (%)**. Parentheses contain pointwise
68% binomial bootstrap intervals. The Hhom ranges in the last two columns
are the sampled brackets.

| Run | q/η | 7/13 | 13/19 | 19/29 | 29/41 |
| --- | ---: | ---: | ---: | ---: | ---: |
| M1 | 1 | 1.476 (1.468–1.485) | 1.416 (1.401–1.427) | 1.234 (1.228–1.302) | 1.180 (1.164–1.254) |
| M1.5 | 1.5 | 1.190 (1.184–1.196) | 1.141 (1.130–1.148) | 1.022 (1.003–1.035) | 0.940 (0.832–0.951) |
| M15 | 15 | 0.198 (0.197–0.201) | 0.184 (0.182–0.187) | 0.158 (0.157–0.168) | 0.161 (0.152–0.162) |
| Hprev | 1.5 | 0.457 (0.455–0.458) | 0.471 (0.470–0.473) | 0.404 (0.401–0.406) | 0.340 (0.335–0.345) |
| Hhom | 1.5 | 0.895 (0.891–0.901) | 0.851 (0.844–0.860) | 0.500–0.733 | 0.500–0.733 |

![Crossings relative to each run's own 7/13 crossing](relative_crossings.png)

Each curve and its error bars use its measured 7/13 crossing as a fixed
divisor. Neighboring pairs share one size. These ratios describe drift
over finite sizes. They do not establish an asymptotic threshold.

**Gate noise.** Hprev has a higher target failure rate at all 36
[matched points](matched.csv). At L = 41 and p₁ = q = 0.7%, increasing
p₂ from 0.7% to 7% increases the observed failure rate from 11/20,000
(0.055%) to 13,979/20,000 (69.895%). The two hubs use the same target
schedule with L CNOTs and five ordinary rounds between gates. The hub
lasts 8L − 5 rounds, whereas memory lasts 2L rounds.

**Remaining uncertainty.** Hprev's block crossing falls 25.5% between
7/13 and 29/41. Hhom's 19/29 and 29/41 curves both change order between
p = 0.75% and 1.10%. For 29/41, the counts go from 28 versus 15 to
1,911 versus 2,379 out of 20,000. There are no samples inside that gap.
Linear interpolation gives p = 0.759%, but its bootstrap interval
describes only counting noise. Sampling Hhom inside this gap at
L = 19, 29 and 41 would constrain the relative drift of the two hubs.

## Coverage and reproduction

The 1,373 selected RCC files have distinct seeds and give
677 points at 20,000 trials each. Another 187 compatible points come from
the archive, 119 at 100,000 trials and 68 at 20,000. Together these give
**26,800,000 trials at 864 points**. The [point counts](points.csv)
include archive contributions. The X-only pilot check stays separate.

From the project root, use the notebook Python environment. To save
another copy of the figures and tables, append `--output` with a new
directory. See [the implementation notes](../../../../../../docs/implementation.md#468-hybrid-noise-diagnostics)
for the noise conventions, saturation cut and uncertainty estimates.

```bash
python notebooks/noise_ratio.py --batch rcc1
```
