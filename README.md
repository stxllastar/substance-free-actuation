# Substance-free actuation: socially driven sound change on Martha's Vineyard

R code for an iterated Bayesian learning model of diphthong centralization on
Martha's Vineyard (Labov 1963). The model adapts the framework of Kirby &
Sonderegger (2015, 2024) so that all of its forces are social:

- **Outside pressure** (`lambda`): a constant push toward the lowered onset [a]
  (the mainland norm), applied to group B only.
- **Identification with the island** (`tau`): a Gaussian prior centered on the
  island norm, shared by all learners. Smaller `tau` gives a stronger pull.
- **Social weighting** (`aProb`, `aWeight`, `bProb`, `bWeight`): how much each
  group hears of the other group, and how much it weights those tokens.

Two groups are simulated: **A**, the reference group (the up-island fishermen,
starting centralized), and **B**, the rest of the English-descent population
(starting near [a]). Results are reported as the degree of centralization
`p` (Hz), where `p = 0` is [a], `p ≈ 100` is the island norm (the reference
group's initial mean), and `p = 200` is the central-vowel end of the range.

## Files

| File | Purpose |
|---|---|
| `substance_free.R` | The model, plus a single run at one setting of `lambda` and `tau`, saved with its trajectory plots |
| `parameter_sweep.R` | Runs the model over a grid of two parameters and saves heatmaps of each group's final mean |

## Requirements

R (4.x) with the `ggplot2` package. `parameter_sweep.R` also uses `parallel`,
which comes with R.

```r
install.packages("ggplot2")
```

Run all commands from the folder that contains both scripts.

## 1. Trajectories: `substance_free.R`

Runs the model once and records each group's mean and spread of `p` in every
generation.

```
Rscript substance_free.R <lambda> <tau>
```

All other parameters take the values in the `settings` list in the RUN block of
the script. Without arguments, the script uses `lambda` and `tau` from that list
(the baseline, 5 and 10).

The four settings used in the paper, increasingly unfavorable to
centralization:

```
Rscript substance_free.R 5 10
Rscript substance_free.R 5 20
Rscript substance_free.R 10 20
Rscript substance_free.R 20 20
```

Each run writes to its own folder, named by its parameter values, e.g.
`output/lam10_om2_aP0.2_bP0.2_aW0.7_bW0.3_tau20_lamB_seed1/`:

| Output | Contents |
|---|---|
| `results.rds` | Full results (summary statistics, densities, parameters) |
| `summary_stats.csv` | Mean, SD, and quantiles of `p` per group and generation |
| `params.csv` | Parameters and final means and SDs |
| `mean.png` | Mean of each group with a band of ±1.96 SD |
| `spread.png` | Median of each group with a 5th–95th percentile band |
| `density.png` | Density of `p` over time, one panel per group |

Each plot is titled with its values of `lambda` and `tau`.

## 2. Parameter sweeps: `parameter_sweep.R`

Varies two parameters over a grid, runs the model once for each combination,
and records each group's mean after the last generation. All other parameters
stay at their baseline values unless stated below.

**Sweep 1: `lambda` × `tau`** (outside pressure against identification)

```
Rscript parameter_sweep.R 1
```

`tau` from 2 to 40 Hz in steps of 2, `lambda` from 0 to 40 Hz in steps of 4.
Output: `output/sweep_tau_x_lambda/`.

**Sweep 2: `aWeight` × `aProb`** (group B's exposure to and weighting of the
reference group), at a fixed `lambda` and `tau`

```
Rscript parameter_sweep.R 2 <lambda> <tau>
```

`aWeight` from 0 to 1 and `aProb` from 0 to 0.5, both in steps of 0.05.
`bProb` and `bWeight` stay at their baseline values. The paper runs it at the
same four settings as the trajectories:

```
Rscript parameter_sweep.R 2 5 10
Rscript parameter_sweep.R 2 5 20
Rscript parameter_sweep.R 2 10 20
Rscript parameter_sweep.R 2 20 20
```

Output: `output/sweep_aWeight_x_aProb_lam<lambda>_tau<tau>/`.

Each sweep folder contains:

| Output | Contents |
|---|---|
| `sweep_results.csv` | All runs in one table, with final means and SDs |
| `heatmap_finalMeanB.png` | Final mean of group B |
| `heatmap_finalMeanA.png` | Final mean of group A |
| `runs/` | One `.params` file per run |

The colour scale runs from blue (`p = 0`, [a]) through white (halfway) to red
(`p = 100`, the island norm).

To redraw the heatmaps without rerunning, rebuild the table from the saved runs with
`collectParams("output/<sweep folder>/runs")`.

## References

- Kirby, J. and Sonderegger, M. (2015). Bias and population structure in the
  actuation of sound change. *arXiv preprint arXiv:1507.04420*.
- Kirby, J. and Sonderegger, M. (2024). Actuation without production bias.
  Preprint, June 2024.
- Labov, W. (1963). The social motivation of a sound change. *Word*,
  19(3):273–309.