# `lsqvce.Results`

Every run of `lsqvce.fit` returns one `lsqvce.Results`. Its full help block, with every
property and method, is in the chapter *Help of the user-tier units*; this chapter is
the map.

## Properties

| property | size | content |
|---|---|---|
| `x` | nc×1 | the common-parameter estimate |
| `sigma0` | scalar | a-posteriori standard deviation of unit weight |
| `stopReason` | string | `"single"`, `"converged"`, `"maxPasses"`, `"userStop"`, `"diverged"` (Gauss–Newton found no downhill step) or `"noiseFloor"` (Gauss–Newton with `GaussNewton.NoiseFloor`, or IRLS by `RobustOpts.Stall`: stopped at the floor its arithmetic resolves; `R.noise.floorSigma`) |
| `converged` | logical | whether the iteration converged (true for a single solve) |
| `sol` | struct | the solve: `.x`, `.sigma0`, `.Cxx` (covariance scaled by σ₀²), `.r` (the redundancy), `.vPv` (v'Pv), … |
| `diag` | struct | per-observation diagnostics: residuals in the whitened frame, redundancy numbers, test statistics, minimal detectable biases, the robust check |
| `history` | 1×I struct | one record per pass of an iterative run (empty for a single solve) |
| `noise` | struct | the estimated stochastic model: per stream `.stream` keys and `.model{k}` (`.sigma` the level, `.C` the law's autocovariance); `.S` / `.Sgroups` the bin spectra per pool group; `.Cgroups` the autocovariance per pool group; `.priors`, `.priorHistory`; `.checks` (when the model's assumptions fail); `.robust` (influence, scale per stream, one factor per epoch, `.truncation`, `.frozen`); on a nonlinear batched task with `Groups`, `.groups` (G×1 `.name`, `.factor`, `.sigmaScale`, `.m`, `.r`, `.vPv`, `.ratio`, `.held`; `.estimated`, `.converged`, `.history`, `.passes`) |
| `acc` | `BlockAccumulator` | the accumulator: re-solve, inspect blocks, residuals |
| `systems` | 1×M struct | what ran per system: id, nl, day list, name |
| `meta` | struct | provenance: `.toolboxVersion`, `.matlabRelease`, `.createdUTC`, `.seeds`, `.options` (the resolved options), `.warnings` |

## Methods

| method | returns |
|---|---|
| `R.report()` | the verdict and its evidence, levels 0 to 4 (`lsqvce.report`) |
| `R.summary()` | one row per stream: final σ, law, whiteness (iterative runs) |
| `R.convergence()` | one row per pass: the stream levels, whiteness, `maxDev`, and the stop-rule quantities `binRatio` and `levelDev`, with the solution's step `xStep` (iterative runs) |
| `R.coefficients(Alpha=a)` | estimates with formal errors and (1 − a) confidence bounds |
| `R.toTable(task)` | one table of every parameter instance (`System`, `Name`, `Scope`, `Day`, `Arc`, `Estimate`, `Std`); `System` is `""` for commons |
| `R.residuals(...)` | whitened (and raw) residuals per stream, re-read from the arcs; `Snoop=6` also tests every epoch for a gross error and names the epochs to exclude from the next fit |
| `R.contributions()` | every (system, day)'s reduced contribution under the run's final weights, for `lsqvce.solveContributions` and `lsqvce.solveLinkedDays` (one more pass over the data) |
| `R.linkedResiduals(L)` | the residuals of `lsqvce.solveLinkedDays`' solution `L`, every day with its own common parameters |
| `R.contribution(...)` | the share of every group in the common solution, t_g = tr(N⁻¹N_g) (Level 2: per parameter) |
| `R.redundancy()` | the total redundancy n − u |
| `R.reliability()` | per observation: r, w, the minimal detectable bias and its quadrant |
| `R.systematic(...)` | unmodelled signal in the residuals: Ljung–Box, runs, binned means |
| `R.snoop(...)` | iterative data snooping with a clean re-solve; R is not changed |
| `R.compare(Rred)` | the nested-model F test against a reduced fit, under one fixed weighting: fits with estimated weights (`Estimate = "noise"`, `Robust`) are refused (`lsqvce:Results:compareEstimatedWeights`) |
| `R.ellipse(i, j, ...)` | the confidence ellipse of a parameter pair |
| `R.plot(kind)` | `"residuals"`, `"contribution"`, `"psd"`, `"convergence"`: one figure per question |

The readers that need an iteration (`summary`, `convergence`) raise
`lsqvce:Results:noHistory` on a single solve; those that need the accumulator
(`residuals`, `contribution`) raise `lsqvce:Results:noAccumulator` on the in-memory
kinds.

## `lsqvce.solveContributions` — a bootstrap over days

`C = R.contributions()` streams every day once more and eliminates each day's own local
parameters, so that the day's reduced normal equations remain. `out =
lsqvce.solveContributions(C, c)` solves any weighted combination of the days:

    N* = sum_d c_d N_d,   n* = sum_d c_d n_d,   l'l* = sum_d c_d l'l_d,   r* = sum_d c_d r_d

`c` holds one multiplicity per day of `C.days`: how often a replicate drew the day (0, 1,
2, ...), or any non-negative real for a Bayesian bootstrap. On the QR backend the days'
square-root rows are stacked (times √c_d); the common prior is added once, and the solve is
fit's own. One replicate costs O(D·nc²), independent of how many observations a day held.

| output | meaning |
|---|---|
| `out.x`, `out.Cxx`, `out.sigma0`, `out.s0sq`, `out.r`, `out.vPv` | the combination's solution |
| `out.weights` | `.estimate`, `.robust`, `.fixed = true`: the weights every day carries |
| `out.locals` | with `'Locals', true`: per drawn day `.sysID`, `.day`, `.multiplicity`, `.localIdx`, `.y`, `.Cyy` |

The weights are the run's final ones, fixed: a noise run's estimated variance components
and a robust run's hard weights are not re-estimated per combination (a bootstrap of the
estimator under fixed weights); a robust run's σ0 is divided by its truncation factor, as
fit's is. Contributions exist only where the days are separable:

| identifier | cause |
|---|---|
| `lsqvce:BlockAccumulator:localsCoupleDays` | a local parameter takes observations on two days (declare it per day or per arc) |
| `lsqvce:BlockAccumulator:regularisedLocals` | the accumulation regularised a local block |
| `lsqvce:BlockAccumulator:dayLocalsRankDeficient` | a day leaves its own locals undetermined |
| `lsqvce:Results:contributionsNonlinear` | a Gauss–Newton run (its rows are linearised about x) |
| `lsqvce:Results:contributionsInconsistent` | the redundancies of the days do not add up to the run's |
| `lsqvce:solveContributions:badContributions` | `C` is not the struct `R.contributions()` returns |
| `lsqvce:solveContributions:badMultiplicity` | `c` does not fit `C.days`, or is negative, or draws nothing |

## `lsqvce.solveLinkedDays` — common parameters that vary from day to day

`L = lsqvce.solveLinkedDays(C, columns, sigma, correlationDays)` gives the common parameters
named by `columns` a departure per day. Day k observes x + E d_k, and the departures follow a
first-order Gauss–Markov process, one per column:

    cov(d_k, d_l) = sigma^2 exp(-|t_k - t_l| / correlationDays)

A departure is estimated from its own day and, with weights that fall off in time, from the
others. `C = R.contributions()` comes from a fit without daily parameters: a departure enters
the observations as its common parameter does, so no data are read again. The solution is the
least-squares one of all days together, in one square-root step per day and a backward pass.
`sigma` and `correlationDays` hold one value or one per column, `sigma` in the parameter's own
unit.

| output | meaning |
|---|---|
| `L.x`, `L.Cxx`, `L.sigma0`, `L.s0sq`, `L.r`, `L.vPv` | the common parameters (the process's mean) and the solution's sums; `vPv` holds the departures' prior (`L.priorVPv`) |
| `L.days`, `L.departure`, `L.departureStd` | the departures, one column per day |
| `L.valueStd` | standard deviations of the days' values, x plus the departure |
| `L.mean`, `L.Cmean` | x plus the mean departure over `L.days` |
| `L.logLikelihood` | up to a constant of `C`: compares two choices of `sigma` and `correlationDays` |
| `L.locals` | per system and day `.sysID`, `.day`, `.localIdx`, `.y`, `.Cyy`, `.yProbe` |
| `L.probe` | with `Probe`: `.column`, `.x`, `.departure` of every probe |

`'Days', days` adds days without data: their departures are predicted from the others, and
`L.mean` is then the mean over all of them. `R.linkedResiduals(L)` returns the residuals.

`'Probe', p` shows how much of the noise the parameters absorb. A probe is a second observation
vector, noise of a known spectrum, sent through the same solution. Declare it as a common
parameter whose partials are the noise and name its column: it is then no unknown (`L.x(p)` is 0),
the data's solution is that of the fit without it, and `.sys(k).obs(j).vProbe` of
`R.linkedResiduals(L)` holds what the solution leaves of the noise. The ratio of the two spectra is
the share left at each frequency.

| identifier | cause |
|---|---|
| `lsqvce:solveLinkedDays:badContributions` | `C` is not the struct `R.contributions()` returns |
| `lsqvce:solveLinkedDays:needsFactor` | the fit ran with `Backend = "normal"` |
| `lsqvce:solveLinkedDays:badColumns` | `columns` are not distinct indices of common parameters |
| `lsqvce:solveLinkedDays:badProcess` | `sigma` or `correlationDays` of another size or outside its range |
| `lsqvce:solveLinkedDays:badProbe` | `Probe` holds no distinct common columns, one of `columns`, one with a prior, or all of them |
| `lsqvce:solveLinkedDays:badDays` | `Days` not finite and distinct, or without a day of `C` |
| `lsqvce:solveLinkedDays:rankDeficient` | the days together do not determine the common parameters |
| `lsqvce:Results:notLinked` | `linkedResiduals` got something else than this output for this run |

