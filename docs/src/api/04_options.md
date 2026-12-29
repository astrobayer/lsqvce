# `lsqvce.Options`

`lsqvce.Options` is a typed value class: every knob has a type, a range and a default,
checked at assignment (`MATLAB:validators:*`) or at construction (`lsqvce:Options:*`).
It says *how to run*; everything about the problem, including regularisation, is
declared on the task. Three equivalent spellings:

```matlab
opts = lsqvce.Options(Estimate="noise", MaxPasses=6);   R = lsqvce.fit(task, opts);
opts.NoiseEstimation.Grid = 120;                                   % change one later (validated)
R = lsqvce.fit(task, Estimate="noise", MaxPasses=6);     % name-value pairs straight on fit
```

`disp(opts)` lists every knob, marking the defaults with `*`.

## What to estimate

| knob | values | default | meaning |
|---|---|---|---|
| `Estimate` | `"none"`, `"noise"` | `"none"` | `"none"`: one generalised least-squares solve under the declared laws. `"noise"`: the joint variance-component estimator — per pool group the spectral shape of the noise, per stream its level, per arc a factor (with `ArcFactors`), and the σ of every prior group with `estimate = "scale"`. |
| `Pool` | `"stream"`, `"obsType"`, `"all"` | `"stream"` | which streams share one estimated spectral shape: every (system, type) stream on its own, the streams of one observation type across systems, or all streams of the run. Every stream keeps its own level. The default was `"all"` until v6.33. Measured: pooling identical spectra gained nothing in x, while pooling different ones failed badly (efficiency 37–132, levels 2–3× off). Pool streams of the same physics deliberately (`"obsType"`). |
| `ArcFactors` | logical | `true` | one variance factor per arc on top of the stream's level; the factor weights the solve. `false`: one level per stream. Turn off when arcs are few or short. |
| `Robust` | `"none"`, `"huber"`, `"igg3"`, `"bisquare"` | `"none"` | M-estimation. With `Estimate = "none"`: stand-alone IRLS on the law-whitened innovations with a MAD scale per pass (budget `RobustOpts`, factors in `R.history(end).factor`). With `Estimate = "noise"`: a robust weight per epoch inside the joint estimator, on the residuals descaled by the declared accuracy (budget `MaxPasses`, factors in `R.noise.robust.factor`). Prefer `"igg3"` or `"bisquare"` for gross blunders. |

## The loop

| knob | values | default | meaning |
|---|---|---|---|
| `MaxPasses` | integer ≥ 1 | 10 | pass budget of the variance-component loop and of Gauss–Newton (IRLS uses `RobustOpts.MaxPasses`). Exhausting it returns the last pass with `R.stopReason = "maxPasses"` and one warning. |
| `Tolerance` | > 0 | 1e-2 | stop rule of the variance-component loop: every arc factor's change ≤ `Tolerance`, every spectral bin's change ≤ `Tolerance`·max(1, sqrt(200/r)), r its redundancy (at the default a tenth of the bin's standard error sqrt(2/r) where that is larger); for Gauss–Newton the relative step in units of the formal error |
| `NumProbes` | integer ≥ 1 | 100 | Hutchinson probes for the per-lag redundancies of the joint estimator |
| `TraceSeed` | `[]` or double | `[]` | seed for the probes, recorded in `R.meta.seeds` |

## Run control

| knob | values | default | meaning |
|---|---|---|---|
| `Backend` | `"qr"`, `"normal"` | `"qr"` | square-root information (Householder QR) or normal equations (Cholesky); the same numbers to rounding, QR the safer on ill-conditioned common blocks |
| `CacheDays` | > 0 | 1 | built days kept resident per system; `Inf` keeps the calendar and builds each day once per run (a built type-day is m × nc doubles); a system's `prepareDay` result is the current day's only, whatever `CacheDays` |
| `Verbose` | logical, or 0 / 1 / 2 | `false` | screen messages: 0 silent, 1 progress (2 is accepted and acts as 1) |
| `FileID` | `[]` or a file identifier | `[]` | where the run's messages go: a file identifier from `fopen` (-1: none); `[]` keeps `lsqvce.util.log`'s (ci-admin R8, 10.1.0) |
| `ShowOnScreen` | `[]` or logical | `[]` | whether the run's messages appear on screen; `[]` keeps `lsqvce.util.log`'s (R8, 10.1.0) |
| `OnPass` | `[]` or `@(ctx)` | `[]` | inspection hook called after every pass of every iterative run (below) |

### `OnPass`

The hook receives one struct: `driver`, `pass`, `x`, `Cxx`, `sigma0`, `s0sq`; the loop
state (noise loop: `S`, `Sgroups` (the bin spectra), `C`, `Cgroups`, `sigma2`, `arcKeys`, `streams`, `sigma`, `white`,
`whitePval`, `maxDev`, `binRatio`, `xStep`, `skips`; IRLS: `factor`, `keys`, `scale`, `dx`; Gauss–Newton:
`vPv`, `dxRel`, `lambda`); `acc`, the live accumulator; `data`, the compiled declaration (`task.declaration()` when `fit` was given a
`lsqvce.TaskDefinition`); `processingOptions{k}`, system k's as declared. Return nothing to
continue, `false` to stop after the pass (`R.stopReason = "userStop"`). An error in the
hook arrives as `lsqvce:callUser:threw` with your error as its cause.

## The groups

A group is a struct; assign a whole or partial struct, or one field. A partial struct
is merged onto the defaults; an unknown field is refused
(`lsqvce:Options:badGroupField`).

### `NoiseEstimation` — how the stochastic model is estimated

| field | default | meaning |
|---|---|---|
| `Grid` | 60 | spectral bins of the estimated law between 0 and Nyquist (its resolution), an integer ≥ 2; the law is exact at every lag of every arc whatever the Grid |
| `Whitener` | `"toeplitz"` | how every `psd` law (the estimated one and the declared ones) whitens an arc: exact Toeplitz Cholesky over the whole arc, or a fitted AR / ARMA filter (`"ar"`, `"arma"`; any case; another value is refused, `lsqvce:Options:badWhitener`) |
| `Smooth` | 1 | moving-average half-width on the estimated spectrum, in bins (0 = none). The default 1 (it was 0) was measured better on short and long arcs: x's variance 1.02–1.11 × an oracle that knows the true covariance (0: 1.10–1.23), formal errors within 6 % of the oracle's (0: 16–27 % too large), unbiased levels, half the passes |
| `FreezeRedundancy` | 1 | a bin whose redundancy is below this keeps its value instead of being updated |
| `SkipThreshold` | 0.2 | the share of skipped arcs of a stream above which a pass is refused |

### `RobustOpts` — IRLS

| field | default | meaning |
|---|---|---|
| `Tuning` | `[]` | tuning constant of the influence function; empty = Huber 1.345, IGG3 (1.5, 2.5), bisquare 4.685 |
| `MaxPasses` | 30 | IRLS passes |
| `Tolerance` | 1e-8 | IRLS stops when every parameter moved by less than `Tolerance` of its own formal sigma between two passes (or by less than its own rounding, 64 eps \|x\|) |
| `Stall` | 1e-3 | the noise-floor stop, in formal sigma: when the step has not reached a new smallest value for 3 passes and none of those steps exceeds `Stall`, the passes circle a fixed point that rounding does not let them reach (the residuals carry each coordinate's last bits into the weights). The run stops `converged` with `stopReason = "noiseFloor"`, no warning, and `R.noise.floorSigma` the largest of those steps. 0 turns it off; `Tolerance` then has to be met or `MaxPasses` ends the run (v7.4, WP-174) |

### `Diagnostics` — the per-observation tests

| field | default | meaning |
|---|---|---|
| `Alpha` | 1e-3 | significance level of the outlier test |
| `Bonferroni` | `true` | divide α by the number of tests |
| `Beta` | 0.2 | type-II error; the power of the minimal detectable bias is 1 − β |
| `RMin` | 0.01 | redundancy number below which an observation is untestable |
| `RWeak` | 0.1 | redundancy number below which it is weakly controlled |
| `Test` | `"auto"` | `"pope"` (σ₀ estimated), `"baarda"` (σ₀ known), `"mad"` (robust scale), or automatic; `"none"` leaves the whole pass out: `R.report`, `R.systematic`, `R.snoop`, `R.reliability` and `R.ellipse` then refuse |
| `RobustCheck` | `true` | run the MAD-scale check that flags a contaminated fit |
| `Store` | `"all"` | keep the per-observation arrays for all observations, only `"flagged"` ones, or `"none"` |
| `NWorst` | 1000 | how many worst observations `R.report` keeps |

### `Parallel`

| field | default | meaning |
|---|---|---|
| `Mode` | `"serial"` | `"parfor"` or `"spmd"` with the Parallel Computing Toolbox; serial with one warning without it |
| `DistributeDays` | `false` | distribute the day loop of the accumulation over workers (bitwise-identical fold order) |
| `Threshold` | 8 | number of days below which distribution is not attempted |

### `GaussNewton` — `fromBatches(..., X0=x0)`

| field | default | meaning |
|---|---|---|
| `TolF` | 1e-10 | relative change of the objective that ends the iteration |
| `Lambda0` | 1e-6 | initial Marquardt damping (rows `sqrt(λ·diag(JᵀPJ))·dx ≈ 0`); a rejected step multiplies it by 10 (from 0: 1e-3), an accepted one divides it (below 1e-12: 0) |
| `NoiseFloor` | `false` | `true` stops at the measured noise floor of the objective: when two rejected steps in a row are predicted to lower it by less than their observed change differs from the prediction, the objective cannot resolve the step (a model with noise or undeclared kinks). `stopReason` is `"noiseFloor"`, warning `lsqvce:adjustNonlinear:noiseFloor`; `R.noise.floorF` is that difference and `R.noise.floorSigma` the undamped step left at the estimate in formal sigmas; when that step is below `Tolerance` the run met `Tolerance` by its own measure and reads `"converged"`, without a warning (`R.noise.reason` says it was found at the floor); above it, the run counts as converged only when that step is below one sigma. Off, a rejected step is re-solved shorter until `Tolerance` is met by a damped step or `MaxPasses` ends the run (v7.1, WP-166) |
