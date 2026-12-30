---
title: "lsqvce 10.4.0 — API Reference"
subtitle: "least-squares adjustment with variance component estimation"
---

# The task definition

Everything the toolbox knows about a problem enters through one object, a
`lsqvce.TaskDefinition`, handed to `lsqvce.fit(task, opts)`. It is filled with flat calls
that take name–value arguments; every call checks its arguments when it is made and names
the one at fault. Nothing is read before `fit` runs. `help lsqvce.TaskDefinition` and
`doc lsqvce.TaskDefinition` show the same contract.

| how it is made | for |
|---|---|
| `lsqvce.TaskDefinition(Days=days)` and its `add` calls | **streaming**: arc-wise data read day by day through your `Build` functions, local unknowns eliminated on the fly, estimated stochastic models |
| `lsqvce.TaskDefinition.fromMatrices(A, l, Weights=p)` | **matrices**: a design matrix that fits in memory, no local unknowns, diagonal weights |
| `lsqvce.TaskDefinition.fromBatches(@batchFcn, NumBatches=K, NumUnknowns=u)` or `X0=x0` | **batched**: a design too large for one matrix, or a nonlinear model |

## `lsqvce.TaskDefinition(Name=Value)`

| name | type / size | default | meaning |
|---|---|---|---|
| `Days` | double 1×D, integers, each once | `[]` (then every system sets its own `Days`) | the default calendar (e.g. MJD); the loader cache is keyed on the days |
| `Name` | string | `""` | a label for the run, shown by `disp(task)` |

| method | returns | meaning |
|---|---|---|
| `addCommon(names, Name=Value)` | — | common parameters |
| `sys = addSystem(name, Name=Value)` | `lsqvce.SystemDefinition` | an observing system |
| `addPrior(name, Name=Value)` | — | a prior group on the common parameters (chapter *Priors*) |
| `lay = layout()` | struct | the columns of A and B, with names (below) |
| `data = declaration()` | struct | the compiled engine-tier struct (chapter *The compiled declaration*) |
| `disp(task)` | — | parameter templates per scope, systems, streams and priors |

## `addCommon(names, Name=Value)` and `sys.addLocal(names, Name=Value)`

One call adds one **template** per name, all of one scope. A template becomes one
parameter per instance of its scope.

| name | type / size | default | meaning |
|---|---|---|---|
| `names` | string array | required | unique within the task (commons) or within the system (locals); a local may not share a name with a common |
| `Scope` | `"common"`, `"day"` (commons); `"arc"`, `"day"`, `"system"` (locals) | `"common"` / `"arc"` | over which span the parameter is constant |
| `Valid` | double 1×2 `[start end]`, fractional MJD, or `[]` | `[]` (always) | a `"day"` or `"arc"` template exists only on days its interval overlaps (start < d+1 and end > d); `"common"` and `"system"` templates are always present |
| `Info` | table, one row per name | none | your own columns; `Prepare` and `Build` read each template's row as a struct, `ctx.Common.Info{k}` / `ctx.Local.Info{k}` |

| scope | instantiated as | typical use |
|---|---|---|
| `"common"` | one column of A, always | spherical-harmonic coefficients |
| `"day"` (common) | one column of A per calendar day that carries at least one arc in at least one system | a daily common parameter |
| `"arc"` | one column of the system's B per (day, arc) | initial state, per-arc empirical parameters; needs an arc schedule |
| `"day"` (local) | one column per day of the system that carries ≥ 1 arc — every calendar day without a schedule | accelerometer scale / bias / drift |
| `"system"` | one column for the whole adjustment | instrument constants |

**Column layout of A.** The `"common"` templates first, in `addCommon` order; then one day
block per calendar day (the sorted union of every system's days), holding that day's
`"day"` commons. **Column layout of B (per system).** Per day, in calendar order: the arc
blocks in sorted arc-id order (each the `"arc"` templates in `addLocal` order), then the
day block; after all days one trailing `"system"` block. Your code never computes these
positions: `Build` gives partials by name, or takes columns from `ctx.cols`.

## `sys = addSystem(name, Name=Value)`

| name | type / size | default | meaning |
|---|---|---|---|
| `name` | string, unique in the task | required | the system's name in reports |
| `Prepare` | function handle `@(day, ctx)` | none | the work every stream of a day shares, run once per build of the day (chapter *Prepare and Build*) |
| `Settings` | 1×1 struct | `struct()` | anything your functions need (paths, force models); `ctx.Settings`. The field name `prepared` is reserved |
| `Days` | double 1×D, integers, each once | the task's `Days` | this system's calendar |
| `Arcs` | count, id vector, or `@(day, stream)` | none | the arc schedule (chapter *Prepare and Build*); required by `"arc"` locals |
| `Id` | finite double scalar or single char | its position | an identifier, unique across systems; give every system an id or none |

A system is complete with one `addStream`. Its methods:

| method | meaning |
|---|---|
| `addLocal(names, Name=Value)` | local parameters (above) |
| `addStream(name, Name=Value)` | an observation stream (below) |
| `addPrior(name, Name=Value)` | a prior group on this system's locals (chapter *Priors*) |

## `sys.addStream(name, Name=Value)`

| name | type / size | default | meaning |
|---|---|---|---|
| `name` | string, a MATLAB identifier, unique in the system | required | the observation type; streams are processed in the order added |
| `Build` | function handle `@(day, ctx)` | required | returns the stream's arcs of one day (chapter *Prepare and Build*) |
| `Noise` | 1×1 `lsqvce.Noise` | required | the temporal law and its level (chapter *Noise laws*) |
| `Estimate` | `"law"`, `"scale"`, `"none"` | `"law"` (`"scale"` for a per-row `sigma`) | what `Estimate = "noise"` may change: shape and level, the level only, nothing |
| `ArcFactors` | logical | `Options.ArcFactors` | per-arc variance factors for this stream |
| `Axes` | integer ≥ 1 | 1 | axes per epoch; rows are epoch-major |
| `Arcs` | as `addSystem` | the system's | this stream's own schedule; a system gives every stream a schedule, or none |

## `fromMatrices` and `fromBatches`

| call | arguments | meaning |
|---|---|---|
| `fromMatrices(A, l, Weights=p)` | A m×u, l m×1, p m×1 | weights are the diagonal of P (`1./sigma.^2`); absent = unit weights |
| `fromBatches(@batchFcn, NumBatches=K, NumUnknowns=u)` | `[A, l, p] = batchFcn(k)`, k = 1…K | one batch of design rows, observations and weights at a time |
| `fromBatches(@batchFcn, NumBatches=K, X0=x0)` | `[J, w, p] = batchFcn(k, x)` | the nonlinear form: the Jacobian at x and `w = l − f(x)`; damped Gauss–Newton; u = `numel(x0)` |
| `fromBatches(@batchFcn, NumBatches=K, X0=x0, Groups=names)` | `[J, w, p, g] = batchFcn(k, x)` | the nonlinear form with **observation groups**: `g` (m×1) is each row's index into `names` (1 × G strings, distinct) |

Both take priors by `L` only (they have no parameter names) and run with
`Estimate = "none"` (variance components need streams, `lsqvce:fit:modelKind`) — except
the nonlinear form with `Groups`: there `Estimate = "noise"` estimates one variance
factor per group around Gauss–Newton (simplified Helmert, `f_g ← f_g v_g'P_g v_g / r_g`;
`MaxPasses` / `Tolerance` are its budget and its factor change), and `R.noise.groups`
reports the factors with their redundancy contributions under either `Estimate`. A full
weight matrix `p` must not couple two groups (`lsqvce:batchSystem:groupCoupling`). `Robust`
selects M-estimation, except on the nonlinear form (`lsqvce:fit:notYet`). Their
per-observation diagnostics are in the whitened frame, `R.diag.v = sqrt(p).*v`.

## `lay = task.layout()` — the columns announced

```matlab
lay = task.layout();                           % before fit runs; reads no data
lay.nc, lay.common(j)                          % .name, .row, .day of column j of A
lay.systems(k).name, lay.systems(k).nl
lay.systems(k).local(c)                        % .name, .row, .day, .arc of column c of B
c = lay.systems(k).col(row, day, arc);         % lookup by template row, 0 = not instantiated
c = lay.colCommon(row, day);
```

This is the column map a prior operator `L` is written in, and the one `R.toTable(task)`
uses. `row` is the position of a name in `addCommon` / `addLocal` order.

## Errors while declaring

| identifier | raised by | meaning |
|---|---|---|
| `lsqvce:TaskDefinition:duplicateName` | `addCommon`, `addLocal`, `addSystem`, `addStream`, `addPrior`, `declaration` | a name used twice where it must be unique (also a local named like a common) |
| `lsqvce:SystemDefinition:badName` | `addStream` | a stream name that is not a MATLAB identifier |
| `lsqvce:TaskDefinition:badValid` | `addCommon`, `addLocal` | `Valid` is not `[]` or `[start end]` with start ≤ end |
| `lsqvce:TaskDefinition:infoRows` | `addCommon`, `addLocal` | `Info` has not one row per name |
| `lsqvce:TaskDefinition:badHandle` | `addSystem`, `addStream` | `Prepare` or `Build` is not a function handle taking `(day, ctx)` |
| `lsqvce:TaskDefinition:missingArgument` | `addPrior`, `fromBatches` | `Sigma` or `NumBatches` missing |
| `lsqvce:SystemDefinition:missingArgument` | `addStream` | `Build` or `Noise` missing |
| `lsqvce:TaskDefinition:priorTarget` | `addPrior` | both `On` and `L`, or neither |
| `lsqvce:TaskDefinition:badGroups` | `fromBatches` | `Groups` without `X0`, or names that are empty or repeated |
| `lsqvce:TaskDefinition:wrongKind` | `addCommon`, `addSystem`, `addPrior`, `layout` | a streaming call on an in-memory task |
| `lsqvce:SystemDefinition:badArcs` | `declaration` | some streams of a system have a schedule and others none |
| `lsqvce:TaskDefinition:incomplete` | `declaration` | no common parameter or no system |
| `lsqvce:SystemDefinition:incomplete` | `declaration` | a system without a stream, or no calendar |
| `MATLAB:validators:*` | every call | a value of the wrong kind (a `Scope` that does not exist, a negative `Sigma`, …) |
| `lsqvce:fit:structDeclaration`, `lsqvce:Results:structDeclaration` | `fit`, `R.toTable` | a `data` struct where a task belongs (since 7.0.0; the struct is the engine tier's, chapter *The compiled declaration*) |

The checks the engines make on the compiled struct (chapter *The compiled declaration*)
still run when `fit` starts; they carry `lsqvce:fit:` identifiers.


# Prepare and Build — the functions you write

Two kinds of function produce the data on demand. Each has one home:

```matlab
sys = task.addSystem(name, Prepare=@prepare, ...);   % P   = prepare(day, ctx)
sys.addStream(name, Build=@build, Noise=noise, ...);  % out = build(day, ctx)
```

| function | runs | receives | returns |
|---|---|---|---|
| `Prepare` (optional, per system) | once per build of a day, before the first stream of that day | the day and a `lsqvce.DayContext` | anything; it reaches every `Build` of the day as `ctx.Prepared` |
| `Build` (required, per stream) | once per build of a day, for its stream | the day and a `lsqvce.DayContext` | the `lsqvce.DayData` of `ctx.newDay()`, filled with `addArc` |

Both take exactly two arguments. Every pass over the data reads each day twice
(accumulation, then the residual sweep), and an iterative run multiplies that by its
passes. Hence two rules:

1. **Determinism.** The same day must give byte-identical output: no random numbers,
   clocks or mutable globals (seed a simulator on the day and the stream).
2. **Share the day's common work through `Prepare`.** The toolbox keeps
   `Options.CacheDays` built days resident (default one). Work that several streams of a
   day need — reading a file, integrating the orbits and their partials — goes into the
   system's `Prepare`, which runs once for all of them each time the day is built.

| `Prepare` rule | |
|---|---|
| how often | once each time the day is built: once per run with `Options.CacheDays = Inf`; with the default `CacheDays = 1` a day is built twice per pass, so it runs as often; with `Options.Parallel` every worker holds its own copy of the loader, so it runs on every worker that builds the day |
| memory | the result of the current day only, whatever `CacheDays` |
| refused | `Settings` with a field `prepared` (`lsqvce:makeLoader:preparedField`, reported by `fit` under its own prefix, the original attached as the cause) |
| when it fails | `lsqvce:makeLoader:prepareDay` names the day; your error is the cause (an `lsqvce:*` error passes unchanged) |

## `lsqvce.DayContext` — what the functions know

| property | type | meaning |
|---|---|---|
| `Day` | double | the day being built |
| `System`, `Stream` | string | the names of the system and the stream (`Stream` is `""` in `Prepare`) |
| `Settings` | struct | the system's `Settings` |
| `Prepared` | any | what `Prepare` returned for this day (`[]` in `Prepare`, or without one) |
| `NumCommon` | double | nc, the columns of A |
| `NumLocal` | double | nl, the columns of the system's B (0 without locals) |
| `ArcIds` | double 1×A | the stream's scheduled arcs of the day; in `Prepare`, the system's; `[]` without a schedule |
| `Common`, `Local` | table | one row per template: `Name`, `Scope`, `OnDay` (the template exists on this day), `Info` (a cell; the template's `Info` row as a struct, `struct()` without one) |

| method | returns | meaning |
|---|---|---|
| `newDay()` | `lsqvce.DayData` | an empty day of this stream |
| `cols(names)` | double 1×n | the columns of named parameters on this day: of `"common"` and `"day"` commons in A, of `"day"` and `"system"` locals in B |
| `cols(names, Arc=id)` | double 1×n | the same for `"arc"` locals of scheduled arc `id` |

One `cols` call names commons or locals, not both.

## `out.addArc(A, l, t, Name=Value)` — the arcs of the day

| argument | type / size | default | meaning |
|---|---|---|---|
| `A` | m × nc | required | design of the common parameters, columns in A's layout (chapter *The task definition*) |
| `l` | m × 1 | required | observed minus computed, raw: never whitened or weighted |
| `t` | m × 1 | required | epoch of each row in **seconds** (the whitener needs the lags) |
| `Local` | n × 2 cell `{names, P; ...}` | none | local partials by name, P m × numel(names); each name's scope decides its column (this arc's, this day's or the system's block) |
| `B` | m × nl, may be sparse | none | the local design as one matrix, every column from `ctx.cols`. Give `Local` or `B`, never both; neither = an arc that sees no local parameter |
| `Sigma` | e×1, e×d or e×d×d | none | the per-epoch accuracy of the arc (below) |
| `Excluded` | m × 1 logical | none | rows of **weight 0**: zero in A, the local partials and l, kept for their index (residuals, diagnostics) but not observations — out of the degrees of freedom, `rejected` in the verdict. Excluded rows are deleted from the law's covariance exactly, so they do not condition their neighbours |
| `Arc` | a scheduled arc id | the next | places this arc in the schedule |

Arc lengths may differ freely. An arc with 0 rows is a **data gap** and is skipped.

### `Sigma` — the per-epoch accuracy

| shape | meaning | the numbers are |
|---|---|---|
| e × 1 | scalar stream with per-epoch accuracy | standard deviations |
| e × d | multi-axis stream, axes uncorrelated within an epoch | standard deviations per axis |
| e × d × d | multi-axis stream, full per-epoch covariance (d ≥ 2) | covariance matrices |

A scalar stream's `Sigma` is always **standard deviations**. MATLAB stores an e × 1 × 1
array as e × 1, so a per-epoch *variance* array would be read as sigmas: pass the square
root. A full `Sigma` is composed through its Cholesky factor in the given axis order; when
it varies along the arc, the composed covariance therefore depends on the frame and the
axis order (XYZ against NEU: about 2 % of C). A constant or diagonal `Sigma` does not.

The axis count d is `size(Sigma, 2)`, the same for the whole day, and must agree with the
stream's `Axes` when one above 1 is declared; e·d must equal the arc's row count. Rows of a multi-axis stream are
**epoch-major** (x₁ y₁ z₁ x₂ …) and every arc holds whole epochs. `Sigma` is relative to
the law's `sigma`: declare `lsqvce.Noise.white(1)` when `Sigma` already carries the
absolute accuracy. A multi-axis day without `Sigma` is whitened with D = I and reported
once per run (`lsqvce:makeLoader:noCep`); a `var` law takes no `Sigma`.

## The arc schedule — `Arcs`

| form | meaning |
|---|---|
| omitted | the arcs of a day are those `Build` adds (ids 1…n); days may differ in their count. `"day"` locals live on every calendar day; a calendar day with no arc in any stream is refused (`lsqvce:makeLoader:emptyDay`) |
| `4` or `[1 2 4]` | static: arcs 1…4, or these ids, on every day |
| `@(day, stream) ids` | a resolver returning the ids of a day *without reading data* (ragged schedules, gaps, manoeuvres) |

With a schedule, `ctx.ArcIds` lists the day's arcs; `addArc` fills them in order, `Arc=id`
places an arc out of order, and an arc the day schedules but `Build` never adds is a data
gap. `"arc"` locals require a schedule. A stream may carry its own `Arcs` on `addStream`;
then every stream of the system needs one (from the system or its own).

## Checks while reading

| identifier | meaning |
|---|---|
| `lsqvce:makeLoader:buildDay` | a `Build` threw (the message names the day and the stream); your error is attached as the cause (an `lsqvce:*` error passes unchanged) |
| `lsqvce:DayContext:badReturn` | `Build` returned something other than its `ctx.newDay()` |
| `lsqvce:DayContext:unknownName` | a name in `Local` or `cols` that is not a parameter of the system (or task), or not instantiated on this day |
| `lsqvce:DayContext:arcRequired` | an `"arc"` local without `Arc=id`, or with an id the day does not schedule |
| `lsqvce:DayContext:mixedTables` | one `cols` call names commons and locals |
| `lsqvce:DayData:localAndB` | one arc gives both `Local` and `B` |
| `lsqvce:DayData:badLocal` | `Local` is not `{names, P}` rows with P m × numel(names), or names a parameter twice in one arc |
| `lsqvce:DayData:badArc` | `Arc` without a schedule, an unscheduled id, an arc added twice, more arcs than scheduled |
| `lsqvce:makeLoader:dayShape` | an arc's `A`, `B`, `l`, `t` disagree in rows |
| `lsqvce:BlockAccumulator:arcBadNc` / `arcBadNl` | `A` or `B` has the wrong number of columns |
| `lsqvce:makeLoader:arcCount` | a declared schedule names n arcs and the day carries a different number |
| `lsqvce:makeLoader:emptyDay` | without a schedule, a calendar day returned no arc in any stream |
| `lsqvce:makeLoader:badArc` | an arc of a multi-axis day that does not hold whole epochs |
| `lsqvce:makeLoader:badDayCep` | `Sigma` is malformed or does not match the arc's rows |
| `lsqvce:makeLoader:axisConflict` | `Axes` disagrees with `Sigma` or does not divide the row count |
| `lsqvce:covModel:cepOnVar` | a `var` law with a `Sigma` |
| `lsqvce:makeLoader:noCep` | *(warning, once per run)* a multi-axis day without `Sigma` |


# Noise laws

`sys.addStream(name, Noise=n, Estimate=e, ArcFactors=f)` declares a stream's noise in two
parts: the **temporal law** with its **level**, a `lsqvce.Noise` object, and what the
estimator may change about it, the stream's `Estimate` and `ArcFactors`. The per-epoch
accuracy is not declared here: it travels with each arc as `Sigma` (chapter *Prepare and
Build*). The toolbox composes the covariance of an arc as C = D (R_t ⊗ I_d) D. Full
reference: `doc lsqvce.Noise`, `doc lsqvce.engine.covModel`.

## Laws

| constructor | arguments | describes | whitening cost (b rows per batch, m per arc) |
|---|---|---|---|
| `lsqvce.Noise.white(sigma)` | `sigma` scalar, or a column of per-row standard deviations | white noise | O(b) |
| `lsqvce.Noise.arma(ar, sigma, MA=ma)` | `ar = [1 a₁ … a_p]`, `MA` (default 1), `sigma` (innovation std) | a known whitening filter | O(b·p) |
| `lsqvce.Noise.psd(f, S)` | `f` (n_f×1, Hz, one-sided, **from 0**), `S` (n_f×1, unit²/Hz) | a measured noise spectrum | O(m³) per arc (Toeplitz) or O(b·p) (AR filter) |
| `lsqvce.Noise.acf(@rho, sigma)` | `rho(dt, opt)`, `sigma` | correlation as a function of the lag | O(m³) per arc |
| `lsqvce.Noise.var(ar, Sigma)` | `ar` (d×d×p), `Sigma` (d×d) | vector AR: cross-axis temporal correlation (no per-arc `Sigma`) | O(b·p·d²) |
| `lsqvce.Noise.custom(@covFcn)` | `covFcn(t, opt)` | any dense covariance | O(m³) per arc |

Every constructor takes `MaxDenseArc=m` (default 20 000 epochs), the longest arc
factorised densely. `sigma` is always a **standard deviation**, never a variance.

A `psd` grid starts at f = 0. The autocovariance integrates the piecewise-linear spectrum
over the grid only, so a grid that starts higher leaves out the band below its first point.
On 512 bins starting at the first nonzero bin, an AR(0.99) law lost 34 % of its variance
that way. A grid whose missing band, estimated as f(1)·S(1), exceeds 10⁻⁶ of the variance is
refused (`lsqvce:psd2acv:noZeroFrequency`). The toolbox does not guess the spectrum there:
prepend f = 0 with its value, for example `[0; f]` and `[S(1); S]` for a flat extension.

## What the estimator may change — on `addStream`

| setting | values | default | meaning under `Estimate = "noise"` |
|---|---|---|---|
| `Estimate` | `"law"`, `"scale"`, `"none"` | `"law"`; `"scale"` for a per-row `sigma` | `"law"`: spectral shape and level are estimated; `"scale"`: the declared shape is kept, only the level is estimated; `"none"`: the stream is used exactly as declared |
| `ArcFactors` | logical | `Options.ArcFactors` | per-arc variance factors for this stream |

A per-row `sigma` column makes the law a fixed structure: it can carry a level but not a
spectral shape: its default is `"scale"`, and `Estimate = "law"` on it is refused (`lsqvce:fit:lawOnFixedStructure`).
A per-arc `Sigma` does not trigger this — per-epoch accuracy together with an estimated
temporal law is the supported combination.

`Options.Pool` decides which streams share one estimated spectral shape; every stream
keeps its own level.

## How a law is whitened

- `Options.NoiseEstimation.Whitener` selects how every `psd` law whitens — the estimated law and
  every declared one: `"toeplitz"` (default, exact), `"ar"` or `"arma"` (a fitted
  filter). Check an AR fit with `lsqvce.engine.checkPSD` (the relative error of the
  reproduced autocovariance should be below 1e-3).
- Filter laws are applied in batches of up to 20 000 rows that overlap by the filter
  memory (for an MA part, until the impulse response of 1/B(z) has decayed to rounding),
  so the result does not depend on the batching. Dense laws (`acf`, `custom`, Toeplitz
  `psd`) are factorised over the whole arc (exact; O(m³), m² memory: 3.2 GB at 20 000
  epochs). An arc longer than the law's `MaxDenseArc` is refused
  (`lsqvce:covModel:denseArcTooLong`): give a `psd` law a filter (`Whitener = "ar"`), cut
  the arcs shorter, or raise `MaxDenseArc` when the memory is there.
- An `arma` law whose MA polynomial has a root on or outside the unit circle is refused
  (`lsqvce:covModel:maNotInvertible`). Its exact start-up is a dense block as long as the
  impulse response of 1/B(z), so `MaxDenseArc` bounds that too: an MA root close to the
  unit circle on a long arc is refused (`lsqvce:covModel:denseArcTooLong`). The same limit
  bounds the whitener of an arc with many robust nuggets or excluded rows (m·k epoch
  products for k corrected epochs).
- `Whitener = "arma"` reduces the AR fit of the spectrum to an ARMA (Durbin's method,
  `lsqvce.kernel.ar2arma`). A reduction that comes back non-stationary or with a
  non-invertible MA part falls back to the AR fit, with the warning
  `lsqvce:ar2arma:unstable` or `lsqvce:ar2arma:nonInvertibleMA`.
- Under `Estimate = "law"` the declared law contributes only its `sigma` (the starting
  level): the shape is estimated from a white start.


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


# Priors

A prior is a group of pseudo-observations `L·x = x₀ + v` with weight `1/σ²`, declared on
the object whose parameters it constrains:

```matlab
task.addPrior(name, Name=Value)   % on the common parameters: L in the columns of A
sys.addPrior(name, Name=Value)    % on system sys's local parameters: L in the columns of B
```

## Settings

| name | meaning |
|---|---|
| `name` | the group's name, unique per owner; a local group becomes the stream `prior_<name>` of its system |
| `On` | a regular expression on parameter names. The toolbox builds L: one row per matched name per instance (per day for a `"day"` template, per arc for an `"arc"` template, once for `"common"` / `"system"`) |
| `L` | the explicit operator (q × nc, or q × nl) in the columns `task.layout()` announces. Give `On` **or** `L`, never both (`lsqvce:TaskDefinition:priorTarget`); in-memory tasks take `L` only |
| `Value` | a-priori values (q × 1, or a scalar); default 0 |
| `Sigma` | ONE standard deviation for all rows of the group (required); relative weights inside a group go into L |
| `From` | the pass at which the group becomes active (default 1). A single solve reports a group with `From > 1` (`lsqvce:fit:priorNotActive`) and skips it |
| `Estimate` | `"none"` (default): σ fixed; `"scale"`: σ is estimated in every pass of `Estimate = "noise"` (in a run that cannot estimate it — `Estimate = "none"`, or the in-memory kinds — the group keeps its declared σ, with the warning `lsqvce:fit:priorScaleHeld`) |

A pattern that matches no name, or an `L` of the wrong width, is refused when `fit` starts
(`lsqvce:fit:badPrior`).

## Rules

- **Several rows make σ estimable.** A group with one row has redundancy ≤ 1: its σ is
  re-estimated every pass from that one residual (only a group with redundancy r ≤ 0 is
  left unchanged, flagged in `R.noise.priorHistory`). Give a `"scale"` group several rows,
  or declare it `"none"`.
- **Local rows live in one day.** Every row of a local group has its non-zero columns
  inside one day's local block or the system block; days are coupled through common
  parameters only.
- **A datum is a group of its own, or several.** Minimum constraints `L = Bᵀ` on the null
  space, value 0, give the minimum-constraint solution and covariance for any σ. The datum
  may be split over groups (translation and rotation declared separately): every group the
  data cannot see belongs to it, as long as it does not overlap a group the data does see.
  A group that only partly lies in the null space, or overlaps an information group, is
  information.
- **Datum rows are not observations.** Their redundancy is 0 by construction; the
  diagnostics keep them in Σr and vPv but do not test or count them (`D.nTests`,
  `D.datumRows`; quadrant `"datum"` in `R.reliability()`). A local group's row counts as a
  datum row when the data see less than a millionth of it (r ≤ 10⁻⁶).
- **Prior rows are declarations.** `R.snoop()` never rejects a prior row, common or local,
  and `R.systematic()` leaves the priors' rows out of its sequences (`D.priorRows`).

## Where the result is reported

| | common groups | local groups |
|---|---|---|
| σ per pass | `R.noise.priorHistory` | `R.history.sigma`, column `satKey|prior_<name>` |
| final σ | `R.noise.priors` (absolute) | `R.noise.model{k}.sigma` of stream `satKey|prior_<name>`: the factor **relative** to the group's declared σ (σ_final = declared σ × this factor) |

The rows of every prior enter `R.residuals()` and the redundancy count.

## From a parameter table

A row of a GRAVFIRE-style parameter table carrying `{'Tikhonov', fromPass, sigma[, label]}`
in its 11th column means exactly one prior group; `examples/template/gravfire_data.m` emits them:
rows sharing a label become one group with `Estimate = "scale"`, rows without a label one
fixed-σ group each.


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


# The compiled declaration (engine tier)

A `lsqvce.TaskDefinition` compiles to the struct below (`task.declaration()`), and the
engines read only that struct: `lsqvce.engine.fitDeclaration` (what `lsqvce.fit(task)`
calls with `task.declaration()`), `lsqvce.engine.declaration`, `makeLoader` and the
drivers. It is documented here for the engine tier and for what `Options.OnPass` hands
your hook as `ctx.data`. Since 7.0.0 the user tier takes no struct: `lsqvce.fit`
and `R.toTable` refuse one (`lsqvce:fit:structDeclaration`,
`lsqvce:Results:structDeclaration`). A user declares a
task (chapter *The task definition*); the mapping of
every add-call to a field of this struct is in `CHANGELOG.md` (the v6 → v7 migration
table). The struct's own `buildDay` is generated by the task from the streams' `Build`
functions, and its `prepareDay` from the system's `Prepare`.

## The `data` struct

On the engine tier the declaration is one plain MATLAB struct, `data`, handed to
`lsqvce.engine.fitDeclaration(data, opts)`, which tells three **kinds** apart by the
fields present:

| kind | fields | for |
|---|---|---|
| **streaming** | `commonParams`, `days`, `systems` (+ `priors`, `paramColumns`) | arc-wise data read day by day through a `buildDay` function, local unknowns eliminated on the fly, estimated stochastic models |
| **matrices** | `A`, `l`, `p` (+ `priors`) | a design matrix that fits in memory, no local unknowns, diagonal weights |
| **batched** | `batchFcn`, `numBatches`, `numUnknowns` or `x0` (+ `priors`) | a design too large for one matrix, or a nonlinear model |

`data` is a **scalar struct**; field names are case-sensitive (lowerCamelCase). An
unknown field is an error (`lsqvce:fit:unknownField`), so a misspelt field cannot be
ignored silently.

### The streaming kind

| field | type / size | required | meaning |
|---|---|---|---|
| `commonParams` | cell R×C, C ≥ 1 | yes | the common parameter **templates** (below) |
| `days` | double 1×D | unless every system has its own `days` | the default calendar: integer day identifiers, each once (the loader cache is keyed on them: a non-integer list is refused, `lsqvce:fit:badDays`, a repeated day too, `lsqvce:fit:duplicateDay`) |
| `systems` | struct 1×M, M ≥ 1 | yes | one entry per observing system (below) |
| `priors` | struct array | no | prior groups on the common parameters (section Priors) |
| `paramColumns` | struct | no | which table columns hold a row's validity and its name (below) |

#### `commonParams` — the common parameter table

One row per **template**. **Column 1 is the scope token**, columns 2…C are your own
convention (degree, order, name, epoch …) and are passed through to `buildDay`:

| token | instantiated as | typical use |
|---|---|---|
| `'common'` | one column of A, always | spherical-harmonic coefficients |
| `'day'` | one column per calendar day that carries at least one arc in at least one system | a daily common parameter |

`'arc'` is not allowed in this table (`lsqvce:fit:badScope`): arcs belong to a system.
nc, the number of columns of A, is **derived** from the expansion and never declared.

**Column layout of A.** The `'common'` rows first, in table order; then one day block
per calendar day, in calendar order (the sorted union of every system's day list).
`buildDay` receives the position of the current day's block as
`info.commonDayOffset` / `info.commonDayCount`. A minimal table:
`[repmat({'common'}, nc, 1), num2cell((1:nc).')]`.

#### `systems(k)` — one entry per observing system

All entries share the same fields; fill an unused optional field with `[]`.

| field | type / size | default | meaning |
|---|---|---|---|
| `buildDay` | function handle | *(required)* | your day builder (section `buildDay`) |
| `covariance` | struct | *(required)* | one field per observation type holding a covariance spec (section Covariance specifications). **The fieldnames are the observation types**, in processing order; `buildDay` is called once per (day, type). |
| `localParams` | cell R×C | `{}` | the local parameter templates (below); not declared → nl = 0 |
| `arcs` | double, struct or function handle | *(none)* | the arc schedule (section `buildDay`); required only by `'arc'` template rows |
| `days` | double 1×D | `data.days` | this system's calendar: integers, each once (`lsqvce:fit:duplicateDay`) |
| `id` | finite double scalar or single char | the index k | identifier, unique across systems; all ids of one kind -- numbers or characters (the index default is a number: give every system an id, or none; `lsqvce:fit:mixedIdTypes`) |
| `name` | char / string | `''` | label used in reports |
| `processingOptions` | struct | `struct()` | anything `buildDay` needs (paths, force models); its 5th argument |
| `prepareDay` | function handle | none | the work every stream of a day shares, run once per build of the day, before its first stream (not once per stream); its result reaches `buildDay` as `procOpt.prepared`, inside its 5th argument (section `buildDay`, *What all streams of a day share*) |
| `priors` | struct array | none | prior groups on this system's local parameters (section Priors) |

`buildDay` + `covariance` is a complete system.

#### `localParams` — the local parameter table

Column 1 is the scope token, columns 2…C your convention:

| token | one block per … | typical use |
|---|---|---|
| `'arc'` | (day, arc) of the system | initial state, per-arc empirical parameters |
| `'day'` | day of the system that carries ≥ 1 arc — every calendar day when no schedule is declared | accelerometer scale / bias / drift |
| `'system'` | whole adjustment | instrument constants |

`'arc'` rows require a declared arc schedule; `'day'` rows without a schedule live on
every calendar day of the system; `'system'`-only tables need neither. nl is derived.

**Column layout of B (per system).** Per day, in calendar order: the arc blocks in
sorted arc-id order (each block = the `'arc'` rows in table order), then the `'day'`
block; after all days one trailing `'system'` block. A day whose declared schedule
names no arc gets no block at all. `buildDay` never computes an offset: every offset
arrives in its `info` argument.

A template has the same rows for every arc. Arcs with genuinely different parameter
counts are an engine-tier feature (`lsqvce.engine.makeLoader` with `LocalsPerArc`).

#### `paramColumns` — validity and names

| field | meaning |
|---|---|
| `start`, `end` | the columns of both tables that hold a row's validity (`[MJD seconds]` pairs or fractional MJD; `[]` = always valid; any other entry, or a start after its end, is refused: `lsqvce:fit:badValidity`). A `'day'` / `'arc'` row is then instantiated only on calendar days its validity overlaps (start < d+1 and end > d); `'common'` / `'system'` rows are always present. |
| `name` | the column holding a row's name, matched by the `group` field of a prior (default 2) |

Without `paramColumns` every row is valid always. `buildDay`'s `info` then lists which
template rows exist on the day (`info.arcRows`, `info.dayRows`, `info.sysRows`,
`info.commonDayRows`).

#### `lsqvce.engine.layoutDeclaration(data)` — the columns announced

```matlab
lay = lsqvce.engine.layoutDeclaration(data);
lay.nc, lay.common(j)                          % template row (and day) of column j of A
lay.systems(k).nl, lay.systems(k).local(c)     % (row, day, arc) of column c of B
c = lay.systems(k).col(row, day, arc);          % lookup, 0 = not instantiated
c = lay.colCommon(row, day);
```

This is the column map a prior operator `L` is written in, and the one the hidden
engine-tier `R.declarationTables(data)` uses to write estimates back into the struct's
tables (`R.toTable(task)` reads them into one table).

### The matrices kind

| field | size | meaning |
|---|---|---|
| `A` | m×u | design matrix |
| `l` | m×1 | observed minus computed |
| `p` | m×1 | weights (the diagonal of P); absent = unit weights |
| `priors` | struct array | prior groups (section Priors) |

### The batched kind

| field | size | meaning |
|---|---|---|
| `batchFcn` | function handle | `[A, l, p] = batchFcn(k)`, k = 1…`numBatches`: one batch of design rows, observations and weights. With `x0`: `[A, w, p] = batchFcn(k, x)` returns the Jacobian at `x` and `w = l − f(x)`. |
| `numBatches` | scalar | the number of batches |
| `numUnknowns` | scalar | u, linear form only |
| `x0` | u×1 | the starting point; makes the problem **nonlinear** (damped Gauss–Newton). u = `numel(x0)`; `numUnknowns` must then be absent (`lsqvce:fit:uCount`). |
| `priors` | struct array | prior groups (section Priors) |
| `groups` | 1×G string | observation groups, nonlinear form only: `batchFcn` returns `[J, w, p, g]`; distinct non-empty names (`lsqvce:fit:badGroups`) |

Both in-memory kinds run with `Estimate = "none"` (variance components need the
streams of a streaming system, `lsqvce:fit:modelKind`) — except the nonlinear form
with `groups`, where `Estimate = "noise"` estimates one variance factor per group
(`lsqvce.engine.adjustNonlinear`, `R.noise.groups`); `Robust` selects
M-estimation, except on the nonlinear form: `Robust` with `x0` is refused
(`lsqvce:fit:notYet`; linearise first). Their per-observation diagnostics are in the whitened frame,
`R.diag.v = sqrt(p).*v`.

## `buildDay` — the function you write

### Signature

`fit` passes as many of these arguments as the handle declares (`nargin`); a
`varargin` builder receives all six:

```matlab
D = buildDay(day, obsType)
D = buildDay(day, obsType, common, local, procOpt)
D = buildDay(day, obsType, common, local, procOpt, info)
```

| argument | what it is |
|---|---|
| `day` | one entry of the system's calendar (numeric) |
| `obsType` | one entry of `fieldnames(covariance)` (char) |
| `common` | `data.commonParams` |
| `local` | this system's `localParams` (or `{}`) |
| `procOpt` | this system's `processingOptions`; with a `prepareDay`, also the field `prepared` (its result — the name is then reserved) |
| `info` | this day's expansion: every column offset of A and B (below); `[]` when nothing is scoped |

`fit` calls `buildDay` once per (day, observation type). Every pass over the data reads
each day twice (accumulation, then the residual sweep), and an iterative run multiplies
that by its passes. Hence two rules:

1. **Determinism.** The same arguments must give byte-identical output: no random
   numbers, clocks or mutable globals.
2. **Share the day's common work through `prepareDay`.** The toolbox keeps
   `Options.CacheDays` built days resident (default one). Work that several observation
   types of a day need — reading a file, integrating the orbits and their partials — goes
   into the system's `prepareDay`, which runs once for all of them each time the day is
   built (next section).

### Where the handle goes — one per system

`buildDay` is not an option of `fit`; it is part of the data. Every entry of
`data.systems` carries its own handle in the field `buildDay`, next to its own
`covariance`, `localParams`, `days`, `arcs` and `processingOptions`, and `fit` calls each
system's handle on that system's calendar only. `lsqvce.Options` says how one run
proceeds (`OnPass` among it); the `data` struct says what is read and by whom.

| your situation | what to do |
|---|---|
| several instruments or satellites in **one** adjustment | one entry of `data.systems` each, each with its own handle; they share only the common parameters |
| **one reader**, several setups (data directory, background models, editing thresholds) | pass the setup in as data: plain values in `processingOptions` (the 5th argument), or a closure that binds a configuration object |
| data sets that do **not** share common parameters | one `data` struct each, one `fit` call each |

```matlab
% two instruments, two readers, one adjustment
data.systems(1).buildDay = @buildDayKbr;
data.systems(1).covariance.kbr = struct('type', 'diag', 'sigma', 1e-7);
data.systems(2).buildDay = @buildDayPos;
data.systems(2).covariance.pos = struct('type', 'diag', 'sigma', 0.02);

% one reader, the setup as data: processingOptions is the 5th argument ...
s.buildDay          = @myBuildDay;     % D = myBuildDay(day, obsType, common, local, procOpt)
s.processingOptions = struct('dataDir', '/data/setupA', 'gravityModel', 'GOCO06s');

% ... or bound by a closure (the examples do this)
cfg = mySetup('setupB');
s.buildDay = @(day, obsType, common, local, procOpt, info) ...
                 myBuildDay(cfg, day, obsType, common, local, procOpt, info);
```

A closure declares its own argument count, and that count is what `fit` passes
(`nargin`, above): declare `info` when your rows need the column offsets of local or
`'day'` parameters. What the handle captures must not change during the run — it is
called again on every pass (rule 1). It is also the place for a cache of your own that
outlives a pass — the raw files of a day, say, when they are smaller than the built rows;
what the streams of one day share goes into `prepareDay` (rule 2).
`buildDay` that is not a function handle is refused before any data is read
(`lsqvce:fit:builderKind`).

### What all streams of a day share — `prepareDay`

`buildDay` is called once per (day, observation type). When the streams of a day rest on
one expensive computation — the reference orbits and the variational partials of both
satellites, used by the kinematic orbits **and** the range-rates — give the system a
`prepareDay` handle. `fit` calls it **once per build of a day**, before the first stream of
that day is built, and hands its result to every `buildDay` of that day as
`procOpt.prepared`:

```matlab
s.prepareDay = @prepareGrace;       % P = prepareGrace(day, common, local, procOpt, info)
s.buildDay   = @buildDayGrace;      % D = buildDayGrace(day, obsType, common, local, procOpt, info)

function P = prepareGrace(day, ~, ~, procOpt, info)
    P.C = integrateWithPartials('C', day, procOpt, info);   % r, v and d[r;v]/dp, whole day
    P.D = integrateWithPartials('D', day, procOpt, info);
end

function D = buildDayGrace(day, obsType, ~, ~, procOpt, info)
    P = procOpt.prepared;               % what prepareGrace returned for this day
    switch obsType
        case 'posC', D = kinematicRows(P.C, day, info);
        case 'posD', D = kinematicRows(P.D, day, info);
        case 'kbr',  D = rangeRateRows(P.C, P.D, day, info);
    end
end
```

| rule | |
|---|---|
| arguments | as many of `(day, common, local, procOpt, info)` as the handle declares, none to all five; `info` is the same day slice `buildDay` gets, `procOpt` the plain `processingOptions` |
| how often | once each time the day is built, for all its streams: once per run with `Options.CacheDays = Inf`; with the default `CacheDays = 1` a day is built twice per pass (accumulation, residual sweep), so the hook runs as often; with `Options.Parallel` every worker holds its own copy of the loader, so it runs on every worker that builds the day |
| memory | the result of the current day only, whatever `CacheDays`: the toolbox keeps the built streams, not the result |
| determinism | like `buildDay`: it runs again whenever its day is built again |
| refused | a handle of another class (`lsqvce:fit:builderKind`); a `buildDay` that declares fewer than five arguments and so never sees `procOpt` (`lsqvce:makeLoader:prepareUnused`); a `processingOptions` that already has a field `prepared` (`lsqvce:makeLoader:preparedField`) — `fit` reports both under its own prefix, the original attached as the cause |
| when it fails | `lsqvce:makeLoader:prepareDay` names the day; your error is the cause (an `lsqvce:*` error passes unchanged); a handle that does not resolve is reported the same way |

### The `info` argument

```matlab
info.arcId            % 1xA  ids of this day's arcs
info.offsetOf         % @(arcId) -> column offset of that arc's block in B
info.count            % 1xA  columns of each arc block (= number of 'arc' rows)
info.dayOffset        % 1x1  this day's 'day' block offset in B ([] if none)
info.dayCount         % 1x1  its width (0 if none)
info.sysOffset        % 1x1  the 'system' block offset in B
info.sysCount         % 1x1  its width
info.nl               % 1x1  total local count of the system
info.nc               % 1x1  total common count
info.commonCount      % 1x1  width of A's leading 'common' block
info.commonDayOffset  % 1x1  this day's common day-block offset in A ([] if none)
info.commonDayCount   % 1x1  its width (0 if none)
info.arcRows, info.dayRows, info.sysRows, info.commonDayRows
                      %      template rows that exist on this day (with paramColumns)
```

Fill `B(rows, info.offsetOf(id) + (1:k))` and `A(:, info.commonDayOffset + (1:w))`.

### The return value: one cell per arc

Every field is a **1 × nArc cell**; cell a is arc a. A day with one arc returns `{A}`;
a day without data returns empty cells.

| field | each cell | meaning |
|---|---|---|
| `A` | m_a × nc | design matrix of the common unknowns |
| `B` | m_a × nl | design matrix of the local unknowns; may be `sparse` |
| `l` | m_a × 1 | observed minus computed (the reduced observation) |
| `t` | m_a × 1 | epoch of each row in **seconds** (the whitener needs the lags) |
| `Cep` | n_a×1, n_a×d or n_a×d×d | *optional* — the per-epoch accuracy of the arc (below) |
| `nAxis` | scalar | *optional* — the axis count of a multi-axis stream without `Cep` |
| `excluded` | m_a × 1 logical | *optional* — rows of **weight 0**: zero in `A`, `B` and `l`, kept for their index (residuals, diagnostics) but not observations — out of the degrees of freedom, `rejected` in the verdict. Excluded rows are deleted from the law's covariance exactly, so they do not condition their neighbours: whole epochs, single axes of an epoch, and every row of a `var` law. Only independent rows (a `diag` law without a full `Cep`) need nothing. Keep a rejected epoch on the grid this way rather than removing it |

Arc lengths may differ freely. An arc whose cells have 0 rows is a **data gap** and is
skipped. Return **raw, unwhitened** matrices: the toolbox whitens every arc from the
covariance spec and reweights it during the variance-component loop. No other field is
allowed (`lsqvce:makeLoader:badDay`).

#### `Cep` — the per-epoch accuracy

| shape | meaning | the numbers are |
|---|---|---|
| n_a × 1 | scalar stream with per-epoch accuracy | standard deviations |
| n_a × d | multi-axis stream, axes uncorrelated within an epoch | standard deviations per axis |
| n_a × d × d | multi-axis stream, full per-epoch covariance (d ≥ 2) | covariance matrices |

A scalar stream's `Cep` is always **standard deviations**. MATLAB stores an n_a × 1 × 1
array as n_a × 1, so a per-epoch *variance* array would be read as sigmas: pass the
square root. A full `Cep` is composed through its Cholesky factor in the given axis order.
When it varies along the arc, the composed covariance therefore depends on the frame and
the axis order (XYZ against NEU: about 2 % of C). A constant or diagonal `Cep` does not.

The axis count d is `size(Cep, 2)`, the same for the whole day; n_a·d must equal the
arc's row count. Rows of a multi-axis stream are **epoch-major** (x₁ y₁ z₁ x₂ …) and
every arc holds whole epochs. `Cep` is relative to the level `sigma` of the covariance
spec: declare `sigma = 1` when `Cep` already carries the absolute accuracy. A
multi-axis day without `Cep` is whitened with D = I and reported once per run
(`lsqvce:makeLoader:noCep`); a `var` law takes no `Cep`.

### The arc schedule — `systems(k).arcs`

| form | meaning |
|---|---|
| omitted | the arcs of a day are the cells `buildDay` returns (ids 1…nArc); days may differ in their count. `'day'` rows live on every calendar day; a calendar day returning no arc in any stream is refused (`lsqvce:makeLoader:emptyDay`). |
| `4` or `[1 2 4]` | static: these arc ids on every day |
| `struct('kbr', 2, 'pos', 4)` | static, per observation type |
| `@(day, obsType) ids` | a resolver returning the ids of a day *without reading data* (ragged schedules, gaps, manoeuvres) |

With a declared schedule cell a is the a-th scheduled id, and the number of cells must
match (`lsqvce:makeLoader:arcCount`). An arc a scheduled day does not carry is returned
as an empty cell. `'arc'` template rows require a declared schedule.

### Checks while reading

| identifier | meaning |
|---|---|
| `lsqvce:makeLoader:buildDay` | `buildDay` threw; its error is attached as the cause (an `lsqvce:*` error passes unchanged) |
| `lsqvce:makeLoader:badDay` | a required field is missing or not a 1×nArc cell, or an unknown field is present, or `excluded` marks a row that is not zero |
| `lsqvce:makeLoader:dayShape` | the cells disagree in number, or an arc's `A`, `B`, `l`, `t` disagree in rows |
| `lsqvce:BlockAccumulator:arcBadNc` / `arcBadNl` | `A` or `B` has the wrong number of columns |
| `lsqvce:makeLoader:arcCount` | a declared schedule names n arcs and the day returned a different number of cells |
| `lsqvce:makeLoader:emptyDay` | without a schedule, a calendar day returned no arc in any stream |
| `lsqvce:makeLoader:badArc` | an arc id outside the declared schedule, or an arc of a multi-axis day that does not hold whole epochs |
| `lsqvce:makeLoader:badDayCep` | `Cep` is malformed or does not match the arc's rows |
| `lsqvce:makeLoader:axisConflict` | `nAxis` disagrees with `Cep` or does not divide the row count |
| `lsqvce:makeLoader:cepTwice` | the covariance spec carries a `Cep` and the day returns one |
| `lsqvce:covModel:cepOnVar` | a `var` law with a `Cep` |
| `lsqvce:makeLoader:noCep` | *(warning, once per run)* a multi-axis day without `Cep` |

Errors in the declaration itself are raised by `fit` before any data is read and carry
`lsqvce:fit:` identifiers (`unknownField`, `noSystems`, `noCommon`, `missingField`,
`noDays`, `badDays`, `duplicateDay`, `badId`, `mixedIdTypes`, `duplicateSystem`, `builderKind`,
`badArcs`, `badScope`, …).

## Covariance specifications

`data.systems(k).covariance.(obsType)` is one struct per observation type. Its `type`
selects the **temporal law** — how the errors of one stream correlate down the epochs —
and `sigma` its **level**. The per-epoch accuracy is not declared here: it travels with
the day as `Cep` (section `buildDay`). The toolbox composes the covariance of an arc
as C = D (R_t ⊗ I_d) D. Full reference: `doc lsqvce.engine.covModel`.

### Laws

| `type` | fields | describes | whitening cost (b rows per batch, m per arc) |
|---|---|---|---|
| `'diag'` | `sigma` (scalar, or a vector of per-row standard deviations) | white noise | O(b) |
| `'arma'` | `ar` = `[1 a₁ … a_p]`, `ma` (default 1), `sigma` (innovation std) | a known whitening filter | O(b·p) |
| `'psd'` | `f` (n_f×1, Hz, one-sided, **from 0**), `S` (n_f×1, unit²/Hz) | a measured noise spectrum | O(m³) per arc (Toeplitz) or O(b·p) (AR filter) |
| `'acf'` | `acf = @(dt, opt)`, `sigma` | correlation as a function of the lag | O(m³) per arc |
| `'var'` | `ar` (d×d×p), `sigma` (d×d) | vector AR: cross-axis temporal correlation (no `Cep`) | O(b·p·d²) |
| `'custom'` | `fcn = @(t, opt)` | any dense covariance | O(m³) per arc |

`sigma` is always a **standard deviation**, never a variance.

A `psd` grid starts at f = 0. The autocovariance integrates the piecewise-linear spectrum
over the grid only, so a grid that starts higher leaves out the band below its first point.
On 512 bins starting at the first nonzero bin, an AR(0.99) law lost 34 % of its variance
that way. A grid whose missing band, estimated as f(1)·S(1), exceeds 10⁻⁶ of the variance is
refused (`lsqvce:psd2acv:noZeroFrequency`). The toolbox does not guess the spectrum there:
prepend f = 0 with its value, for example `[0; f]` and `[S(1); S]` for a flat extension.

### Policy fields

| field | values | default | meaning under `Estimate = "noise"` |
|---|---|---|---|
| `estimate` | `"law"`, `"scale"`, `"none"` | `"law"` | `"law"`: spectral shape and level are estimated; `"scale"`: the declared shape is kept, only the level is estimated; `"none"`: the stream is used exactly as declared |
| `arcFactors` | logical | `Options.ArcFactors` | per-arc variance factors for this stream |

A per-row `sigma` vector makes the spec a fixed structure: it can carry a level but not
a spectral shape, so `estimate = "law"` on it is refused
(`lsqvce:fit:lawOnFixedStructure`). A `Cep` does not trigger this — per-epoch accuracy
together with an estimated temporal law is the supported combination.

`Options.Pool` decides which streams share one estimated spectral shape; every stream
keeps its own level.

### How a law is whitened

- `Options.NoiseEstimation.Whitener` selects how every `psd` law whitens — the estimated law and
  every declared one: `"toeplitz"` (default, exact), `"ar"` or `"arma"` (a fitted
  filter). Check an AR fit with `lsqvce.engine.checkPSD` (the relative error of the
  reproduced autocovariance should be below 1e-3).
- Filter laws are applied in batches of up to 20 000 rows that overlap by the filter
  memory (for an MA part, until the impulse response of 1/B(z) has decayed to rounding),
  so the result does not depend on the batching. Dense laws (`acf`, `custom`, Toeplitz
  `psd`) are factorised over the whole arc (exact; O(m³), m² memory: 3.2 GB at 20 000
  epochs). An arc longer than the spec's `maxDenseArc` (default 20 000 epochs) is refused
  (`lsqvce:covModel:denseArcTooLong`): give a `psd` law a filter (`Whitener = "ar"`), cut
  the arcs shorter, or raise `maxDenseArc` when the memory is there.
- An `arma` law whose MA polynomial has a root on or outside the unit circle is refused
  (`lsqvce:covModel:maNotInvertible`). Its exact start-up is a dense block as long as the
  impulse response of 1/B(z), so `maxDenseArc` bounds that too: an MA root close to the
  unit circle on a long arc is refused (`lsqvce:covModel:denseArcTooLong`). The same limit
  bounds the whitener of an arc with many robust nuggets or deleted rows (m·k epoch
  products for k corrected epochs).
- `Whitener = "arma"` reduces the AR fit of the spectrum to an ARMA (Durbin's method,
  `lsqvce.kernel.ar2arma`). A reduction that comes back non-stationary or with a
  non-invertible MA part falls back to the AR fit, with the warning
  `lsqvce:ar2arma:unstable` or `lsqvce:ar2arma:nonInvertibleMA`.
- Under `estimate = "law"` the declared law contributes only its `sigma` (the starting
  level): the shape is estimated from a white start.

## Priors

A prior is a group of pseudo-observations `L·x = x₀ + v` with weight `1/σ²`, declared in
your columns:

```matlab
data.priors(j)            = struct(...)   % on the common parameters: L in the columns of A
data.systems(k).priors(l) = struct(...)   % on system k's local parameters: L in the columns of B
```

### Fields

| field | meaning |
|---|---|
| `group` | a regular expression on the name column of the table (`data.paramColumns.name`, default column 2). The toolbox builds L: one row per matched template row per instance (per day for a `'day'` row, per arc for an `'arc'` row, once for `'common'` / `'system'`). |
| `L` | the explicit operator (q × nc, or q × nl) in the columns `lsqvce.engine.layoutDeclaration(data)` announces. Give `group` **or** `L`, never both. |
| `x0` | a-priori values (q × 1, or a scalar); default 0 |
| `sigma` | ONE standard deviation for all rows of the group; relative weights inside a group go into L |
| `from` | the pass at which the group becomes active (default 1). A single solve reports a group with `from > 1` (`lsqvce:fit:priorNotActive`) and skips it. |
| `name` | label (default: the pattern); a local group becomes the stream `prior_<name>` of its system |
| `estimate` | `"none"` (default): σ fixed; `"scale"`: σ is estimated in every pass of `Estimate = "noise"` (in a run that cannot estimate it — `Estimate = "none"`, or the in-memory kinds — the group keeps its declared σ, with the warning `lsqvce:fit:priorScaleHeld`) |

Malformed fields, or an `L` of the wrong width, are refused by name
(`lsqvce:fit:badPrior`).

### Rules

- **Several rows make σ estimable.** A group with one row has redundancy ≤ 1: its σ is
  re-estimated every pass from that one residual (only a group with redundancy r ≤ 0 is
  left unchanged, flagged in `R.noise.priorHistory`). Give a `"scale"` group several rows,
  or declare it `"none"`.
- **Local rows live in one day.** Every row of a local group has its non-zero columns
  inside one day's local block or the system block; days are coupled through common
  parameters only.
- **A datum is a group of its own, or several.** Minimum constraints `L = Bᵀ` on the null
  space, `x0 = 0`, give the minimum-constraint solution and covariance for any σ. The datum
  may be split over groups (translation and rotation declared separately): every group the
  data cannot see belongs to it, as long as it does not overlap a group the data does see.
  A group that only partly lies in the null space, or overlaps an information group, is
  information.
- **Datum rows are not observations.** Their redundancy is 0 by construction; the
  diagnostics keep them in Σr and vPv but do not test or count them (`D.nTests`,
  `D.datumRows`; quadrant `"datum"` in `R.reliability()`). A local group's row counts as a
  datum row when the data see less than a millionth of it (r ≤ 10⁻⁶).
- **Prior rows are declarations.** `R.snoop()` never rejects a prior row, common or local,
  and `R.systematic()` leaves the priors' rows out of its sequences (`D.priorRows`).

### Where the result is reported

| | common groups | local groups |
|---|---|---|
| σ per pass | `R.noise.priorHistory` | `R.history.sigma`, column `satKey|prior_<name>` |
| final σ | `R.noise.priors` (absolute) | `R.noise.model{k}.sigma` of stream `satKey|prior_<name>`: the factor **relative** to the group's declared σ (σ_final = declared σ × this factor) |

The rows of every prior enter `R.residuals()` and the redundancy count.

### From a parameter table

A row of a GRAVFIRE-style parameter table carrying `{'Tikhonov', fromPass, sigma[, label]}`
in its 11th column means exactly one such struct; `examples/template/gravfire_data.m` emits them:
rows sharing a label become one `group` with `estimate = "scale"`, rows without a label
one fixed-σ group each.


# Help of the user-tier units

The help blocks of the ten user-tier units, verbatim: `help lsqvce.<name>` shows the same text and `doc lsqvce.<name>` the same page. Generated from the code at build time.


## lsqvce.TaskDefinition

LSQVCE.TASKDEFINITION  Declare a least-squares task: parameters, systems, streams, priors.

```
LSQVCE.TASKDEFINITION  Declare a least-squares task: parameters, systems, streams, priors.

  task = lsqvce.TaskDefinition(Days=days)
  task = lsqvce.TaskDefinition(Days=days, Name=label)
  task = lsqvce.TaskDefinition.fromMatrices(A, l)
  task = lsqvce.TaskDefinition.fromMatrices(A, l, Weights=p)
  task = lsqvce.TaskDefinition.fromBatches(@batchFcn, NumBatches=K, NumUnknowns=u)
  task = lsqvce.TaskDefinition.fromBatches(@batchFcn, NumBatches=K, X0=x0)

  A TaskDefinition is a handle object you fill with flat add-calls. Every
  call checks its arguments at once and names the one at fault (a system's
  Arcs when the first stream that reads them is added); what spans systems
  or streams -- unique Ids of one kind, a schedule on every stream or none --
  is checked when the task compiles. Nothing is read until
  LSQVCE.FIT(task, ...) runs. disp(task) prints what was declared: parameter
  templates per scope, systems, streams and priors.

  WHERE THE DAILY WORK GOES. A system's Prepare function (addSystem) runs
  once per system and day, before its streams; each stream's Build function
  (addStream) runs once per stream and day and returns that day's arcs.
  Both are called as  f(day, ctx)  with a LSQVCE.DAYCONTEXT.

  The task compiles to the declaration struct of the engines
  (task.declaration()); the estimate, the noise model and every diagnostic
  are the engines' own -- this class does no arithmetic.

  METHODS
    addCommon(task, names, Name=Value)    common parameters (every system sees them)
      Scope  "common" (default) | "day"   constant over the run, or one per calendar day
      Valid  [start end] fractional MJD (GPS time) | [] (default: always)   when a "day"
             row exists: on day d when start < d + 1 and end > d (see TIME below)
      Info   table, one row per name      your own columns, readable in ctx.Common
    sys = addSystem(task, name, Name=Value)   an observing system (LSQVCE.SYSTEMDEFINITION)
      Prepare  @(day, ctx) -> anything    once per system and day; result = ctx.Prepared
      Settings struct                     paths, models, thresholds; ctx.Settings
      Days     integer row vector         the system's calendar (default: the task's;
                                          see TIME below)
      Arcs     count | id vector | @(day, stream) -> ids   the arc schedule; needed by
                                          Scope="arc" locals (default: none, the arcs
                                          are what Build returns)
      Id       number | single character  an identifier (give every system one, or none);
                                          it names the system in R's stream keys
                                          "<sys>|<stream>": x<Id> for a number, the
                                          character itself; without Id, x<k> for the
                                          k-th system
    addPrior(task, name, Name=Value)      a prior group on the common parameters
      On       regular expression on parameter names (give On or L)
      L        q x nc operator in the columns task.layout() announces
      Value    a-priori value, scalar or q x 1 (default 0)
      Sigma    one standard deviation for the group, absolute, in the unit of the
               parameters (required; not the relative Sigma of DayData.addArc)
      Estimate "none" (default) | "scale"   estimate the group's sigma
      From     pass at which the group becomes active (default 1)
    lay = layout(task)                    the columns of A and B, with names, before fit
                                          runs (help lsqvce.TaskDefinition.layout)
    data = declaration(task)              the engine-tier declaration struct
  STATIC CONSTRUCTORS (in-memory tasks, no Days; both take addPrior with L only)
    fromMatrices(A, l, Weights=p)         A m x u, l m x 1, p m x 1 weights (1./sigma.^2)
    fromBatches(@batchFcn, NumBatches=K, NumUnknowns=u)   [A, l, p] = batchFcn(k)
    fromBatches(@batchFcn, NumBatches=K, X0=x0)          [J, w, p] = batchFcn(k, x)
    fromBatches(@batchFcn, NumBatches=K, X0=x0, Groups=names)   [J, w, p, g] = batchFcn(k, x)
      Groups  1 x G string   observation groups of the nonlinear form:
                             g (m x 1) is each row's index into names.
                             lsqvce.fit(task, Estimate="noise") estimates one
                             variance factor per group; R.noise.groups reports
                             the factors with their redundancies (both
                             Estimate values)

  TIME  (the one statement; every other help refers here)
    Days   integer MJD in GPS time; day d covers [d, d+1) (fractional MJD, GPS
           time, in Valid). Any distinct integers work when no Valid window is
           used -- the EXAMPLE's Days=1:3 is such a case.
    t      seconds on any origin (DayData.addArc); only lags enter the noise
           law; psd/arma laws assume uniform sampling within an arc.

  INPUT
    Days  1 x D double   integer day identifiers, each once (MJD, GPS time; see TIME)
    Name  1x1 string     a label for the run (default "")
  OUTPUT
    task  1x1 lsqvce.TaskDefinition   the declaration, empty until filled

  ACCURACY
    Not applicable: bookkeeping -- names, scopes and handles turned into the
    engines' declaration; no floating-point result. A fit of a
    TaskDefinition equals the fit of the hand-written declaration BITWISE
    (test_taskDefinition, testCompiledTaskFitsBitwiseLikeTheStruct).

  ERRORS  (raised by the call that makes the mistake, before any data is read)
    lsqvce:TaskDefinition:duplicateName    a name is used twice: commons, the
                                           locals of a system, a local named like
                                           a common, systems, streams, priors
    lsqvce:SystemDefinition:badName        a stream name that is not a valid
                                           MATLAB identifier (it becomes a field)
    lsqvce:TaskDefinition:badValid         Valid is not [] or [start end] with
                                           start <= end
    lsqvce:TaskDefinition:infoRows         Info has not one row per name
    lsqvce:TaskDefinition:badHandle        Prepare or Build is not a function
                                           handle taking (day, ctx)
    lsqvce:TaskDefinition:missingArgument  a required Name-Value argument is
                                           missing (Sigma, NumBatches)
    lsqvce:SystemDefinition:missingArgument
                                           addStream without Build or Noise
    lsqvce:TaskDefinition:priorTarget      a prior gives both On and L, or neither
    lsqvce:TaskDefinition:wrongKind        addCommon / addSystem / a prior with On
                                           on an in-memory task
    lsqvce:TaskDefinition:badGroups        Groups without X0, or names that are
                                           empty or repeated (fromBatches)
    lsqvce:SystemDefinition:badArcs        an Arcs that is no count, no vector of
                                           distinct positive integer ids and no
                                           function handle (raised by the addStream
                                           that reads it); a system mixes scheduled
                                           and unscheduled streams
    lsqvce:SystemDefinition:badId          a system's Id is neither a finite real
                                           number nor a single character
    lsqvce:TaskDefinition:incomplete       declaration() of a task without a
                                           common parameter or a system
    lsqvce:SystemDefinition:incomplete     declaration() of a task with a system
                                           without a stream or a calendar
    MATLAB:validators:*                    a Name-Value value of the wrong kind
                                           (Scope, Estimate, Days, ...)

  EXAMPLE
    % the Build: one expression (addArc returns the day's DayData); it returns the
    % same rows for the same day on every read (its noise is seeded by the day)
    tOf = @(day) (0:99).' + 100 * day;
    obs = @(day) 2 + 3e-3 * tOf(day) + 0.1 * randn(RandStream('twister', 'Seed', day), 100, 1);
    buildLine = @(day, ctx) ctx.newDay().addArc([ones(100, 1), tOf(day) / 1e3], obs(day), tOf(day));
    task = lsqvce.TaskDefinition(Days=1:3);
    task.addCommon(["a" "b"]);
    sys = task.addSystem("line");
    sys.addStream("y", Build=buildLine, Noise=lsqvce.Noise.white(0.1));
    R = lsqvce.fit(task);

  See also LSQVCE.SYSTEMDEFINITION, LSQVCE.NOISE, LSQVCE.DAYCONTEXT, LSQVCE.DAYDATA,
           LSQVCE.FIT, LSQVCE.OPTIONS
```


## lsqvce.SystemDefinition

LSQVCE.SYSTEMDEFINITION  One observing system of a task: local parameters, streams, priors.

```
LSQVCE.SYSTEMDEFINITION  One observing system of a task: local parameters, streams, priors.

  sys = task.addSystem(name, Name=Value)        made by LSQVCE.TASKDEFINITION only
  sys.addLocal(names, Name=Value)
  sys.addStream(name, Build=@build, Noise=noise, Name=Value)
  sys.addPrior(name, Name=Value)

  A system is one satellite, one receiver, or a pair whose observation
  depends on the local parameters of both (a range-rate between two
  spacecraft is ONE system). Systems share only the common parameters;
  each has its own locals, streams, calendar and priors.

  WHERE THE DAILY WORK GOES. The system's Prepare (given to addSystem) runs
  once per day, before the first stream of the day; each stream's Build
  (given to addStream) runs once per day and returns the stream's arcs:
      P   = prepare(day, ctx)       % its result reaches every Build as ctx.Prepared
      out = build(day, ctx)         % out = ctx.newDay(); out.addArc(...)
  (LSQVCE.DAYCONTEXT, LSQVCE.DAYDATA). With Options.CacheDays = 1 a day is
  built twice per pass (accumulation, residual sweep); CacheDays = Inf builds
  it once per run. Both functions must return the same result for the same day.

  METHODS
    addLocal(sys, names, Name=Value)      local parameters, eliminated arc by arc
      Scope  "arc" (default) | "day" | "system"   constant over one arc, one day of
                                          the system, or the whole run; "arc" needs
                                          an Arcs schedule on the system or stream
      Valid  [start end] fractional MJD | [] (default: always)   when the row exists
             (Days and validity windows: MJD, GPS time; see LSQVCE.TASKDEFINITION)
      Info   table, one row per name      your own columns, readable in ctx.Local
    addStream(sys, name, Name=Value)      an observation stream (one observation type);
                                          name is the stream name in R's stream keys
                                          "<system Id>|<name>" and in Options.Pool
      Build      @(day, ctx) -> LSQVCE.DAYDATA   required; once per stream and day
      Noise      LSQVCE.NOISE              required; the temporal law and its level
      Estimate   "law" | "scale" | "none"  what Options.Estimate="noise" may change: the
                                          shape and level (default "law"; "scale"
                                          for a per-row sigma), the level only, or
                                          nothing
      ArcFactors logical                   one variance factor per arc (default:
                                          Options.ArcFactors)
      Axes       integer >= 1              axes per epoch, rows epoch-major (default 1)
      Arcs       as addSystem's Arcs       this stream's own schedule (default: the
                                          system's)
    addPrior(sys, name, Name=Value)       a prior group on this system's locals
      On, L, Value, Sigma, Estimate, From  as LSQVCE.TASKDEFINITION/ADDPRIOR, with L
                                          q x nl in the columns task.layout() announces

  INPUT   (addSystem's, stored read-only)
    Name      1x1 string     the system's name, unique in the task
    Prepare   function_handle | []   @(day, ctx)
    Settings  1x1 struct     your values; ctx.Settings in Prepare and Build
    Days      1 x D double   the system's calendar ([] = the task's); MJD, GPS time
                             (see LSQVCE.TASKDEFINITION)
    Arcs      [] | double | function_handle   the arc schedule
    Id        [] | number | char   the system's identifier; names the system in R's
                                   stream keys (see LSQVCE.TASKDEFINITION)
  OUTPUT
    sys       1x1 lsqvce.SystemDefinition   a handle: add-calls change the task

  ACCURACY
    Not applicable: bookkeeping (names, scopes, handles); no floating-point
    result. Its compiled system is pinned bitwise against the hand-written
    one in test_taskDefinition.

  ERRORS
    lsqvce:SystemDefinition:badName          a stream name that is not a MATLAB identifier
    lsqvce:SystemDefinition:missingArgument  addStream without Build or Noise
    lsqvce:SystemDefinition:badArcs          addStream: the stream's Arcs, or the system's
                                             it inherits, is no count, no vector of
                                             distinct positive integer ids and no
                                             function handle; (at declaration) some
                                             streams have a schedule and others none
    lsqvce:SystemDefinition:badId            addSystem: Id is neither a finite real number
                                             nor a single character
    lsqvce:SystemDefinition:incomplete       (at declaration) a system without a stream,
                                             or without a calendar
    raised by the checks this class shares with LSQVCE.TASKDEFINITION:
    lsqvce:TaskDefinition:duplicateName      a local, stream or prior name used twice
    lsqvce:TaskDefinition:badValid           Valid is not [] or [start end], start <= end
    lsqvce:TaskDefinition:infoRows           Info has not one row per name
    lsqvce:TaskDefinition:badHandle          Build is not a function handle of (day, ctx)
    lsqvce:TaskDefinition:missingArgument    a prior without Sigma
    lsqvce:TaskDefinition:priorTarget        a prior gives both On and L, or neither
    MATLAB:validators:*                      Scope, Estimate, Axes of the wrong kind

  EXAMPLE
    task = lsqvce.TaskDefinition(Days=59396:59426);
    task.addCommon(compose("C%d_%d", [2 2 2].', [0 1 2].'));
    grace = task.addSystem("GRACE-FO", Prepare=@prepareGrace, Arcs=4);
    grace.addLocal(["x0" "y0" "z0" "vx0" "vy0" "vz0"], Scope="arc");
    grace.addLocal("accScale", Scope="day");
    grace.addPrior("accScale", On="^accScale", Value=1, Sigma=0.02, Estimate="scale");
    grace.addStream("kbr", Build=@buildKbr, Noise=lsqvce.Noise.white(1e-7));

  See also LSQVCE.TASKDEFINITION, LSQVCE.NOISE, LSQVCE.DAYCONTEXT, LSQVCE.DAYDATA
```


## lsqvce.Noise

LSQVCE.NOISE  The temporal law and level of one stream's noise.

```
LSQVCE.NOISE  The temporal law and level of one stream's noise.

  n = lsqvce.Noise.white(sigma)            white noise
  n = lsqvce.Noise.arma(ar, sigma)         a known whitening filter, MA = 1
  n = lsqvce.Noise.arma(ar, sigma, MA=ma)
  n = lsqvce.Noise.psd(f, S)               a measured one-sided spectrum, f from 0 Hz
  n = lsqvce.Noise.acf(@rho, sigma)        correlation as a function of the lag
  n = lsqvce.Noise.var(ar, Sigma)          vector AR: axes correlated in time
  n = lsqvce.Noise.custom(@covFcn)         any dense covariance of an arc
  n = lsqvce.Noise.<law>(..., MaxDenseArc=m)

  One constructor per law replaces the struct('type', ...) specification of
  a stream. The object states the LAW and its LEVEL only; what
  Options.Estimate="noise" may change about it is a setting of the stream
  (LSQVCE.SYSTEMDEFINITION/ADDSTREAM: Estimate, ArcFactors). The accuracy
  of each epoch is not part of the law either: Build passes it with each
  arc (LSQVCE.DAYDATA/ADDARC, Sigma=). Lower-case sigma is always a
  STANDARD DEVIATION in the unit of the observation, never a variance; the
  upper-case Sigma of var() is the innovation COVARIANCE (unit^2). Under the stream's Estimate="law" (the
  default) only sigma is used, as the starting level, and the shape is
  estimated from white noise.

  LAWS
    white(sigma)        sigma scalar, or a column of per-row sigmas (a fixed
                        structure: its level can be estimated, its shape not).
                        The column has one entry per row of EVERY arc of the
                        stream, so all arcs must be equally long (fit refuses
                        another length, lsqvce:covModel:sigmaLength); for a
                        per-epoch accuracy use DayData.addArc(..., Sigma=)
    arma(ar, sigma)     ar = [1 a1 ... ap] (p = 0, ar = 1, is allowed), sigma
                        the innovation standard deviation; MA = [1 b1 ... bq]
                        (default 1), roots strictly inside the unit circle
    psd(f, S)           f (Hz, one-sided, starting at 0) and S (unit^2/Hz),
                        columns of one length; prepend f = 0 when the grid
                        starts higher ([0; f], [S(1); S])
    acf(@rho, sigma)    rho(DT, opt) the correlation at lag DT (seconds), called
                        ELEMENTWISE on the m x m matrix of lags t - t.' (it
                        returns an m x m matrix; rho(0) = 1)
    var(ar, Sigma)      ar d x d x p (p >= 1), Sigma d x d the innovation
                        covariance (unit^2); no per-arc Sigma with it
    custom(@covFcn)     C = covFcn(t, opt) the m x m covariance of an arc at its
                        m x 1 epochs t (seconds)
  NAME-VALUE (every law)
    MaxDenseArc  positive integer   the longest arc factorised densely
                                    (default 20 000 epochs; 3.2 GB of factor)
  COST per arc of m rows: white O(m), arma O(m p), var O(m p d^2), psd O(m^3)
  (Toeplitz) or O(m p) with Options.NoiseEstimation.Whitener = "ar", acf / custom O(m^3).

  INPUT   as the call forms above; every number finite
  OUTPUT  n  1x1 lsqvce.Noise   properties Law (string), Parameters (struct),
                                MaxDenseArc ([] = the default)

  ACCURACY
    Not applicable: it stores a specification; the law's arithmetic is
    LSQVCE.ENGINE.COVMODEL's. Each constructor equals the engines' covariance
    specification field by field (test_taskDefinition).

  ERRORS
    MATLAB:validators:*                 a non-positive or non-finite sigma, a
                                        handle that is not a function handle, a
                                        non-integer MaxDenseArc
    MATLAB:validation:UnableToConvert   a non-numeric argument
    (the law's own consistency -- spectrum grid, MA invertibility -- is checked
    by LSQVCE.ENGINE.COVMODEL when fit runs, under lsqvce:covModel:*)

  EXAMPLE
    lsqvce.Noise.white(1e-7)                       % let the data find the colour
    lsqvce.Noise.arma([1 -1.6 0.9 -0.25], 1e-7)    % a known whitening filter
    lsqvce.Noise.psd([0; 1e-3; 1e-2], [4e-14; 4e-14; 1e-14])

  See also LSQVCE.SYSTEMDEFINITION, LSQVCE.TASKDEFINITION, LSQVCE.ENGINE.COVMODEL,
           LSQVCE.ENGINE.CHECKPSD
```


## lsqvce.DayContext

LSQVCE.DAYCONTEXT  What Prepare and Build know about the day they serve (read-only).

```
LSQVCE.DAYCONTEXT  What Prepare and Build know about the day they serve (read-only).

  P   = prepare(day, ctx)                 a system's Prepare (addSystem)
  out = build(day, ctx)                   a stream's Build (addStream)
  out  = ctx.newDay()                     an empty LSQVCE.DAYDATA for this stream
  cols = ctx.cols(names)                  columns of named parameters on this day
  cols = ctx.cols(names, Arc=id)          the same for Scope="arc" locals of arc id

  The toolbox makes one DayContext per call of your Prepare and Build. It
  carries the day, the names of the system and stream, your Settings, the
  result of Prepare, the parameter templates by name, and the arc schedule
  of the day. Build fills ctx.newDay() with arcs (LSQVCE.DAYDATA/ADDARC) and
  returns it.

  COLUMNS BY NAME. Local partials are normally given BY NAME
  (out.addArc(A, l, t, Local={names, P})): the toolbox places them. When the
  partials already form one matrix B (m x ctx.NumLocal), take every column
  from ctx.cols and never compute an offset:
      B = sparse(m, ctx.NumLocal);
      B(:, ctx.cols(["x0" "y0" "z0"], Arc=id)) = Pxyz;
      B(:, ctx.cols("accScale")) = Pacc;
      out.addArc(A, l, t, B=B);
  ctx.cols of common parameters gives columns of A (a Scope="day" common
  moves with the day); of local parameters, columns of B. One call names
  commons or locals, not both.

  PROPERTIES (read-only)
    Day        1x1 double     the day being built (an entry of the calendar; Days
                              and validity windows: MJD, GPS time, see
                              LSQVCE.TASKDEFINITION)
    System     1x1 string     the system's name
    Stream     1x1 string     the stream's name ("" in Prepare)
    Settings   1x1 struct     the system's Settings
    Prepared   any            what Prepare returned for this day ([] in Prepare,
                              or without Prepare)
    NumCommon  1x1 double     nc, the columns of A
    NumLocal   1x1 double     nl, the columns of B of this system (0 without locals)
    ArcIds     1 x A double   the stream's scheduled arc ids of this day; in
                              Prepare, the system's scheduled arcs of the day ([]
                              when the system declares no schedule: the arcs are
                              what Build adds)
    Common     table          Name, Scope, OnDay, Info of every common template
    Local      table          Name, Scope, OnDay, Info of every local template
  METHODS
    newDay(ctx)                  -> LSQVCE.DAYDATA
    cols(ctx, names, Arc=id)     names 1 x n string -> 1 x n double columns;
                                 Arc (a scheduled arc id) is needed by Scope="arc"
                                 locals and ignored by the others

  INPUT   (made by the toolbox; you never construct one)
  OUTPUT  ctx  1x1 lsqvce.DayContext

  ACCURACY
    Not applicable: integer bookkeeping over the engines' column plans; the
    columns equal the engines' layout (test_taskDefinition).

  ERRORS  (raised while the day is read; fit passes them unchanged)
    lsqvce:DayContext:unknownName   a name that is not a parameter of this task
                                    and system, or not instantiated on this day
    lsqvce:DayContext:arcRequired   a Scope="arc" local asked for without Arc=id,
                                    or with an id the day does not schedule
    lsqvce:DayContext:mixedTables   one cols call names commons and locals
    lsqvce:DayContext:badReturn     Build returned something other than the
                                    LSQVCE.DAYDATA of ctx.newDay()

  EXAMPLE
    % the Build: one expression (addArc returns the day's DayData). ctx.Prepared is what
    % Prepare returned today; the two addArc calls fill the day's two scheduled arcs
    gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
    obs   = @(t, s) gauge(t) * [0.8; -0.3] + 0.5 + 0.1 * randn(RandStream('twister', 'Seed', s), numel(t), 1);
    arc   = @(out, t, s) out.addArc(gauge(t), obs(t, s), t, Local={'bias', ones(numel(t), 1)});
    buildGauge = @(day, ctx) arc(arc(ctx.newDay(), ctx.Prepared + 3600, 10 * day + 1), ...
                                 ctx.Prepared + 7200, 10 * day + 2);
    task = lsqvce.TaskDefinition(Days=1:2);
    task.addCommon(["cosAmp" "sinAmp"]);
    sys = task.addSystem("gauge", Prepare=@(day, ctx) 86400 * day + 30 * (0:119).', Arcs=2);
    sys.addLocal("bias", Scope="arc");
    sys.addStream("y", Build=buildGauge, Noise=lsqvce.Noise.white(0.1));
    R = lsqvce.fit(task);

  See also LSQVCE.DAYDATA, LSQVCE.SYSTEMDEFINITION, LSQVCE.TASKDEFINITION
```


## lsqvce.DayData

LSQVCE.DAYDATA  The arcs one Build returns for one stream and one day.

```
LSQVCE.DAYDATA  The arcs one Build returns for one stream and one day.

  out = ctx.newDay()                              made by LSQVCE.DAYCONTEXT only
  out.addArc(A, l, t)                             one arc, no local parameters
  out.addArc(A, l, t, Local={names, P; ...})      local partials by name
  out.addArc(A, l, t, B=B)                        local partials as one m x nl matrix
  out.addArc(..., Sigma=s, Excluded=e, Arc=id)
  out = out.addArc(...)                           the same DayData back, so a Build can
                                                  be one expression (see EXAMPLE)

  Build adds the arcs of its day one by one and returns OUT. Every row is
  RAW: observed minus computed, never whitened or scaled by a weight -- the
  toolbox whitens each arc from the stream's LSQVCE.NOISE and its per-epoch
  Sigma, and eliminates the local parameters arc by arc. An arc may be
  empty (0 rows): a data gap.

  LOCAL PARTIALS, ONE OF TWO WAYS PER ARC
    Local={names, P}   P m x numel(names); several rows {names1, P1; names2, P2}.
                       The scope of each name decides its column: this arc's
                       block (Scope="arc"), this day's (Scope="day") or the
                       system's (Scope="system"). The usual way.
    B=B                m x ctx.NumLocal (may be sparse), every column taken from
                       ctx.cols(names, Arc=id) -- for partials that already form
                       one matrix. Never computes an offset by hand.
  Neither: the arc sees no local parameter (B is all zero).

  ARC SCHEDULE. Without a declared schedule (no Arcs on the system or
  stream) the arcs are those added, in order. With one, the arcs are
  ctx.ArcIds: addArc fills them in order, Arc=id places an arc out of
  order, and a scheduled id never added is a data gap.

  INPUT (addArc)
    A         m x nc double      design of the common parameters, nc = ctx.NumCommon,
                                 columns in addCommon order (Scope="day" commons at
                                 ctx.cols(names))
    l         m x 1 double       observed minus computed
    t         m x 1 double       epoch of each row in SECONDS, any origin (only lags
                                 enter the noise law; Days and t: see
                                 LSQVCE.TASKDEFINITION)
  NAME-VALUE (addArc)
    Local     n x 2 cell         {names, partials} rows (default: none)
    B         m x nl double      the local design as one matrix (default: none)
    Sigma     e x 1 | e x d | e x d x d double   the per-epoch accuracy, a
                                 dimensionless scale relative to the law's sigma:
                                 standard deviations per epoch or per axis, or a
                                 relative covariance when e x d x d (e = m / d
                                 epochs) (default: none, D = I)
    Excluded  m x 1 logical      rows of weight 0, kept for their index; YOU set
                                 them to zero in A, B and l (fit refuses a marked
                                 row that is not zero, lsqvce:makeLoader:badDay)
                                 (default: none)
    Arc       scheduled arc id   place this arc (default: the next scheduled one)
  OUTPUT
    out       1x1 lsqvce.DayData   a handle: addArc adds to it, and returns it
                                   when asked for an output

  ACCURACY
    Not applicable: it places given numbers into the engines' arc cells
    without arithmetic. Local= and the equivalent B= give the bitwise same
    fit (test_taskDefinition).

  ERRORS  (raised while the day is read; fit passes them unchanged)
    lsqvce:DayData:localAndB        one arc gives both Local and B
    lsqvce:DayData:badLocal         Local is not an n x 2 cell of {names, P} with P
                                    m x numel(names), or names a column twice
    lsqvce:DayData:badArc           Arc without a schedule, an id the day does not
                                    schedule, an arc added twice, or more arcs than
                                    scheduled
    lsqvce:DayContext:unknownName   a Local name that is not a local parameter of the
                                    system on this day
    lsqvce:DayContext:arcRequired   an arc-scoped Local without a scheduled arc
    lsqvce:makeLoader:*             the engines' checks of the day (row counts,
                                    Sigma shapes), with day and stream named

  EXAMPLE
    % the Build: one expression (addArc returns the day's DayData), two arcs a day
    gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
    tOf   = @(a) 3600 * a + 30 * (0:119).';
    bad   = @(a) (1:120).' == 7 & a == 2;                  % one flagged epoch on arc 2
    keep  = @(M, a) M .* ~bad(a);                          % a flagged row is zeroed by you
    obs   = @(day, a) gauge(tOf(a)) * [0.8; -0.3] + 0.5 * a ...
                      + 0.1 * randn(RandStream('twister', 'Seed', 10 * day + a), 120, 1);
    P     = [ones(120, 1), 30 * (0:119).' / 3600];         % bias and drift partials
    arc   = @(out, day, a) out.addArc(keep(gauge(tOf(a)), a), keep(obs(day, a), a), tOf(a), ...
                Local={'bias', keep(P(:, 1), a); 'drift', keep(P(:, 2), a)}, Excluded=bad(a));
    buildArcs = @(day, ctx) arc(arc(ctx.newDay(), day, 1), day, 2);
    task = lsqvce.TaskDefinition(Days=1:2);
    task.addCommon(["cosAmp" "sinAmp"]);
    sys = task.addSystem("gauge", Arcs=2);
    sys.addLocal(["bias" "drift"], Scope="arc");
    sys.addStream("y", Build=buildArcs, Noise=lsqvce.Noise.white(0.1));
    R = lsqvce.fit(task);

  See also LSQVCE.DAYCONTEXT, LSQVCE.SYSTEMDEFINITION, LSQVCE.NOISE
```


## lsqvce.fit

LSQVCE.FIT  Fit a least-squares adjustment (optionally with VCE) to a declared task.

```
LSQVCE.FIT  Fit a least-squares adjustment (optionally with VCE) to a declared task.

  R = lsqvce.fit(task)                        every default (one GLS solve)
  R = lsqvce.fit(task, opts)                  a lsqvce.Options object
  R = lsqvce.fit(task, Name, Value, ...)      the Options properties, straight on fit
  R = lsqvce.fit(task, opts, Name, Value)     both: the pairs override opts

  THE ONE VERB. You declare the problem as a lsqvce.TaskDefinition, say
  what to do with lsqvce.Options, and get a lsqvce.Results back:

      task = lsqvce.TaskDefinition(Days=59396:59425);
      task.addCommon(coeffNames);
      sys = task.addSystem("grace", Prepare=@prepareOrbit, Arcs=4);
      sys.addLocal(["x0" "y0" "z0" "vx0" "vy0" "vz0"], Scope="arc");
      sys.addStream("kbrr", Build=@buildKbrr, Noise=lsqvce.Noise.white(1e-7));
      R = lsqvce.fit(task, Estimate="noise", Pool="obsType", OnPass=@myInspect);
      R.report;  R.plot("psd");  T = R.toTable(task);

  THREE KINDS OF TASK, made by the constructor that fits the data, all on
  ONE accumulator:
    streaming   lsqvce.TaskDefinition(Days=...) and its add-calls: arc-wise
                data read day by day through each stream's Build, local
                parameters eliminated per system, the noise declared per
                stream (LSQVCE.TASKDEFINITION, LSQVCE.SYSTEMDEFINITION)
    in memory   lsqvce.TaskDefinition.fromMatrices(A, l, Weights=p)
    batched     lsqvce.TaskDefinition.fromBatches(@batchFcn, NumBatches=K,
                NumUnknowns=u), or X0=x0 for the nonlinear form
  WHAT RUNS (opts.Estimate / opts.Robust / X0):
    Estimate "none"    one generalised solve under the declared laws
    Estimate "noise"   the joint variance-component estimator: one spectral
                       shape per Pool group, one level per stream, per-arc
                       factors when ArcFactors; a prior group declared with
                       Estimate="scale" gets its sigma by Helmert /
                       Koch-Kusche, one step per pass
    Robust "huber" | "igg3" | "bisquare"   IRLS on the same loop (inside the
                       joint loop with Estimate "noise"); not on a nonlinear
                       task (X0: lsqvce:fit:notYet)
    X0                 Gauss-Newton with damping (fromBatches only)
  REGULARISATION is declared on the task, never an option: task.addPrior on
  the common parameters, sys.addPrior on a system's locals.
  Days and validity windows: MJD, GPS time (see LSQVCE.TASKDEFINITION).
  WATCHING A RUN: Options.OnPass fires after every pass with the pass state,
  the live accumulator, ctx.data (the compiled declaration) and every
  system's Settings.

  INPUT
    task   1x1 lsqvce.TaskDefinition   the declaration; fit compiles it with
                         task.declaration() and fits that with
                         LSQVCE.ENGINE.FITDECLARATION
    opts   1x1 lsqvce.Options   default lsqvce.Options()
    Name, Value          any property of lsqvce.Options
  OUTPUT
    R      1x1 lsqvce.Results   x, sigma0, sol (Cxx, r, vPv), diag, acc, history,
                                noise (S, Sgroups, C, Cgroups, stream, model, priors,
                                checks), stopReason, meta (options as resolved,
                                warnings, seeds, version); methods report, summary,
                                convergence, residuals, contribution, contributions,
                                compare, plot, toTable, coefficients, reliability,
                                systematic, snoop, ellipse, redundancy (LSQVCE.RESULTS)

  ACCURACY
    fit adds no arithmetic of its own: it compiles the task (bookkeeping;
    test_taskDefinition pins fit(task) BITWISE equal to the fit of the
    equivalent hand-written struct) and returns LSQVCE.ENGINE.FITDECLARATION's
    result -- see its ACCURACY for the estimate, the verdict and the plug-in
    formal errors of an estimated noise model.

  ERRORS
    lsqvce:fit:structDeclaration   a struct was passed: since 7.0.0 the
                                   declaration is a lsqvce.TaskDefinition
                                   (CHANGELOG, "Migrating a declaration
                                   from v6 to v7"); the struct is the engine
                                   tier's, LSQVCE.ENGINE.FITDECLARATION
    MATLAB:validators:mustBeA      neither a struct nor a lsqvce.TaskDefinition
    lsqvce:TaskDefinition:incomplete / duplicateName,
    lsqvce:SystemDefinition:incomplete / badArcs
                                   the task does not compile
                                   (task.declaration())
    lsqvce:fit:*, lsqvce:makeLoader:*, lsqvce:DayContext:*, lsqvce:DayData:*
                                   raised by the compiled declaration's
                                   checks and while the days are read;
                                   LSQVCE.ENGINE.FITDECLARATION lists them

  See also LSQVCE.TASKDEFINITION, LSQVCE.OPTIONS, LSQVCE.RESULTS,
           LSQVCE.ENGINE.FITDECLARATION
```


## lsqvce.Options

LSQVCE.OPTIONS  The one settings object for LSQVCE.FIT: 12 knobs and 5 groups.

```
LSQVCE.OPTIONS  The one settings object for LSQVCE.FIT: 12 knobs and 5 groups.

  opts = lsqvce.Options()                       every default
  opts = lsqvce.Options(Name, Value, ...)       override some (names in any case, as
                                                on fit; an unknown name or an unpaired
                                                argument is refused by MATLAB)
  opts.Name = Value                             change one later (a typed knob and a
                                                group field name are checked at once;
                                                Verbose, OnPass, NoiseEstimation.Grid
                                                and NoiseEstimation.Whitener when
                                                fit runs)
  R = lsqvce.fit(task, Name, Value, ...)        the same names, straight on fit

  WHAT TO ESTIMATE, HOW TO RUN. Everything ABOUT A STREAM (its law, whether
  its law / level / arc factors are estimated) is declared on the stream
  (sys.addStream(name, Noise=..., Estimate=..., ArcFactors=...));
  this object holds only RUN policy: 12 knobs plus five typed groups.

  TOP LEVEL
    Estimate   "none" | "noise"   "none": one GLS solve under the declared
                                  laws. "noise": the joint (Ellmer) variance
                                  component estimator on every stream whose
                                  spec allows it (estimate ~= "none"), with
                                  the policy below
    Pool       "stream" | "obsType" | "all"   which streams SHARE one estimated
                                  spectral shape (every stream keeps its own
                                  level regardless); default "stream" (WP-157,
                                  it was "all"): MEASURED in the review's
                                  closed loop, pooling identical spectra gained
                                  nothing in x (eff 1.00-1.08 pooled, 0.90-1.08
                                  per stream), pooling different ones failed
                                  (eff 37 / 132, levels 2-3 x off); pool streams
                                  of one physics deliberately with "obsType":
                                  streams with the same addStream name (across
                                  systems) share one shape; "stream": every
                                  stream its own; "all": one shape for all
    ArcFactors logical            per-arc variance factors on (Ellmer 6.5.4),
                                  default true; false = one level per stream.
                                  The factor is the arc's ABSOLUTE Helmert
                                  factor and weights the solve, so sigma0
                                  settles near 1. TO READ AN ARC'S STANDARD
                                  DEVIATION back, use all three terms:
                                    declared sigma * sqrt(factor) * R.sigma0
    Robust     "none" | "huber" | "igg3" | "bisquare"   IRLS on the same
                                  loop, on every task except a nonlinear one
                                  (fromBatches with X0 refuses it,
                                  lsqvce:fit:notYet; details in RobustOpts).
                                  With Estimate "noise" the robust pass runs
                                  INSIDE the joint loop: one residual sweep
                                  per pass, the factors in every arc's
                                  whitener on the next pass; MaxPasses is the
                                  budget, RobustOpts.Tuning the constants
                                  (RobustOpts.MaxPasses / .Tolerance belong to
                                  the stand-alone IRLS only)
    MaxPasses  double  10         the pass budget of the variance-component
                                  loop and of Gauss-Newton. IRLS has its OWN
                                  budget, RobustOpts.MaxPasses
    Tolerance  double  1e-2       the variance-component loop stops when
                                  every arc factor changed by less than it,
                                  and every spectral bin by less than it
                                  times max(1, sqrt(200/r)), r the bin's
                                  redundancy: at the default a tenth of the
                                  bin's own standard error sqrt(2/r) where
                                  that is larger (WP-147: bins the data
                                  barely determine need no finer step than
                                  their estimate has; R.history.binRatio).
                                  On a nonlinear batched task with Groups
                                  both are also the group-factor loop's:
                                  updates, and max factor change
    Backend    "qr" | "normal"    square-root vs normal equations
    NumProbes  double  100        Hutchinson probes for the per-lag
                                  redundancies; an integer >= 1 (Ellmer's
                                  value is 100). The joint estimator has no
                                  exact route, so 0 is refused
    TraceSeed  [] | double        RNG seed for the probes (recorded)
    CacheDays  double  1          built days kept resident per system; Inf =
                                  the whole calendar (one build per run). A
                                  system's Prepare result is the current
                                  day's only, whatever CacheDays
    Verbose    logical | integer 0..2   screen messages: 0 / false silent,
                                  1 / true progress. 2 is accepted (the range
                                  of LSQVCE.UTIL.VERBOSITY) but fit passes
                                  logical(Verbose) to every driver, so 2
                                  behaves as 1: the DETAIL level is not
                                  reachable through fit
    FileID     [] | double        file identifier from fopen the run's messages go
                                  to (-1: none); [] keeps lsqvce.util.log's
                                  (ci-admin R8, 10.1.0)
    ShowOnScreen [] | logical     print the run's messages on screen; [] keeps
                                  lsqvce.util.log's (R8, 10.1.0)
    OnPass     [] | @(ctx)        YOUR inspection hook, called at the end of
                                  EVERY pass of every iterative run (the
                                  variance-component loop, IRLS, Gauss-Newton)
                                  with ONE ctx struct: .driver .pass .x .Cxx
                                  .sigma0 .s0sq, the loop state (noise: .S
                                  .Sgroups .C .Cgroups
                                  .sigma2 .arcKeys .streams .sigma .white
                                  .whitePval .maxDev .binRatio .xStep
                                  .skips; IRLS: .factor
                                  .keys .scale .dx; Gauss-Newton: .vPv .dxRel
                                  .lambda), .acc (the LIVE accumulator: call
                                  lsqvce.engine.residuals(ctx.acc, ...) or any
                                  engine function inside the hook), .data (the
                                  compiled declaration, task.declaration()) and
                                  .processingOptions (every system's Settings,
                                  as given to addSystem).
                                  Plot, drawnow, save wherever you like; return
                                  nothing to continue, false to stop after this
                                  pass (stopReason "userStop"). A throwing hook
                                  is NOT swallowed (lsqvce:callUser:threw with
                                  your error as cause)

  GROUPS (structs; set fields one at a time or give a whole struct)
    NoiseEstimation  how the noise is estimated (Estimate "noise") and how a
                 PSD law whitens -- not a law itself: a stream's law is its
                 Noise= (LSQVCE.NOISE)
                 Grid 60             spectral bins of the estimated law, 0 ..
                                     Nyquist (an integer >= 2); exact at every
                                     lag for any Grid
                 Whitener "toeplitz"|"ar"|"arma"  how a PSD law whitens:
                                                  the estimated law and every
                                                  declared 'psd' law; under
                                                  Estimate "noise" a filter
                                                  speeds up the SOLVE only (the
                                                  sweep forms each arc's law
                                                  densely, up to the law's
                                                  MaxDenseArc), and
                                                  "ar" approximates the
                                                  estimated shape
                 Smooth 1                         moving average on the PSD,
                                                  half-width in bins (WP-154:
                                                  the default is 1, it was 0)
                                                  -- MEASURED in the review's
                                                  closed loop (256-epoch arcs,
                                                  AR(1) 0.5..0.99, 10 seeds):
                                                  x's variance 1.02-1.11 x the
                                                  oracle's (0: 1.10-1.23), the
                                                  formal sigma 1.00-1.06 x
                                                  (0: 1.16-1.27), the levels
                                                  as unbiased, half the passes;
                                                  2048-epoch arcs unchanged.
                                                  Fewer bins instead (16 / 32)
                                                  biased the level low at high
                                                  phi (-12 % / -5 % at 0.98)
                 FreezeRedundancy 1               components below it hold
                 SkipThreshold 0.2                skip RATE of ONE stream's arcs
                                                  that refuses the pass
    RobustOpts   Tuning [], MaxPasses 30 (IRLS passes), Tolerance 1e-8 (step, in
                 formal sigma),                  (Stall: IRLS circling below
                 Stall 1e-3                      Stall sigma for 3 passes stops
                                                 "converged", stopReason
                                                 "noiseFloor"; 0 = off, WP-174)
    Diagnostics  the per-observation tests after the fit (LSQVCE.ENGINE.VERDICT.DIAGNOSE):
                 Alpha 1e-3        significance of each test
                 Bonferroni true   correct Alpha for the number of tests
                 Beta 0.2          type-II error of the minimal detectable bias
                 RMin 0.01         redundancy number below which a row is
                                   uncontrolled (no test reported)
                 RWeak 0.1         redundancy number below which a row is
                                   weakly controlled (flagged)
                 Test "auto"|"pope"|"baarda"|"mad"|"none"   the outlier statistic;
                                   "none" leaves the whole pass out (R.report,
                                   R.systematic, R.snoop, R.reliability and
                                   R.ellipse then refuse),
                                   "auto" = "pope" (estimated sigma0),
                                   "baarda" assumes sigma0 known, "mad" a
                                   robust scale
                 RobustCheck true  also form the MAD scale and the
                                   contamination gauge
                 Store "all"|"flagged"|"none"   which rows R keeps per-row
                                   results for ("flagged": the tripped rows
                                   and the NWorst worst)
                 NWorst 1000       rows kept under Store "flagged"
    Parallel     Mode "serial"|"parfor"|"spmd", DistributeDays false, Threshold 8
    GaussNewton  nonlinear tasks only (fromBatches with X0); MaxPasses / Tolerance
                 are the budget and the step tolerance (max |dx_j / sigma_j|):
                 TolF 1e-10        a stop candidate when the relative change of
                                   the objective F is below it
                 Lambda0 1e-6      the starting damping (0 = start undamped:
                                   the damping falls tenfold per accepted
                                   step, and with weakly determined
                                   unknowns it holds the steps back until
                                   it is 0, seven steps on; a rejected
                                   step turns it on again either way)
                 NoiseFloor false  true stops at the measured floor of F,
                                   stopReason "noiseFloor"
                                   (lsqvce.engine.adjustNonlinear, WP-166)

  REGULARISATION is not an option: it is DECLARED on the task, as
  pseudo-observations on named parameters -- task.addPrior on the common
  parameters (L in the columns of A) and sys.addPrior on a system's locals
  (L in the columns of B), each with On or L, Value, Sigma, From, Estimate.

  METHODS
    engineArgs(target)   the Name-Value list a driver takes (validated)
    toStruct()           every public property as a struct (provenance)
    disp()               grouped display, engine defaults marked *

  ACCURACY
    Not applicable: a settings object -- typed knobs, their validation at
    assignment and the forwarding of their values to the engine
    (engineArgs); it forms no floating-point result. WP-139.

  ERRORS
    MATLAB:validators:*          a typed property receives a value outside
                                 its type / set / range (at assignment)
    (the next four at construction, or when fit runs after opts.Name = Value)
    lsqvce:Options:badGrid       NoiseEstimation.Grid is not an integer >= 2
    lsqvce:Options:badVerbose    Verbose is neither logical nor an integer 0..2
    lsqvce:Options:badOnPass     OnPass is neither [] nor a function handle
    lsqvce:Options:badWhitener   NoiseEstimation.Whitener is not "toeplitz" | "ar" | "arma"
                                 (any case)
    lsqvce:Options:badGroupField a group struct carries an unknown field
    lsqvce:Options:badTarget     engineArgs target is unknown

  EXAMPLE
    opts = lsqvce.Options(Estimate="noise", Pool="obsType");
    opts.NoiseEstimation.Grid = 2160;  opts.Parallel.Mode = "parfor";
    % Robust ~= "none" together with Estimate = "noise" runs the robust pass
    % inside the joint loop:
    opts.Robust = "huber";
    disp(opts)                   % the run policy, engine defaults marked *
    % R = lsqvce.fit(task, opts) then runs a task (LSQVCE.TASKDEFINITION) under it

  See also LSQVCE.FIT, LSQVCE.RESULTS, the API reference, CHANGELOG.md
```


## lsqvce.Results

LSQVCE.RESULTS  The outcome of a recovery: solution, diagnostics, provenance.

```
LSQVCE.RESULTS  The outcome of a recovery: solution, diagnostics, provenance.
  R = lsqvce.Results(sol, D, acc, diagSol, batchFcn, nBatch, systems)
  R = lsqvce.Results(sol, D, acc, diagSol, batchFcn, nBatch, systems, meta)

  Returned by every driver LSQVCE.FIT dispatches to -- LSQVCE.ENGINE.ADJUSTBLOCK,
  ADJUSTVCEJOINT, ADJUSTROBUST, ADJUSTNONLINEAR. It gathers
  everything a user needs to read and judge an adjustment in one object, and
  keeps the lower layers reachable for experts. You rarely construct it
  yourself; you receive it from lsqvce.fit and call R.report().

  PROPERTIES (read-only)
    x          nc x 1   double   Common-parameter estimate (the field).
    sigma0     1x1      double   A-posteriori standard deviation of unit
                                 weight, sqrt(sol.s0sq) (global; a std, not
                                 a variance).
    stopReason 1x1      string   Why the loop stopped: "single" |
                                 "converged" | "maxPasses" | "userStop" |
                                 "diverged" (Gauss-Newton) | "noiseFloor"
                                 (Gauss-Newton or IRLS stopped at the
                                 floor its arithmetic resolves; R.noise
                                 .floorSigma). Convergence
                                 failure is a RESULT: the last pass is
                                 returned with its covariance and one warning.
    converged  1x1      logical  Did the pipeline converge? (true for a single
                                 solve; set by the iterative engines.)
    diag       1x1      struct   Per-observation diagnostics (LSQVCE.ENGINE.VERDICT.DIAGNOSE):
                                 redundancy, leverage, w-tests, MDB, ...
    history    struct           Per-iteration record, in one of TWO shapes:
                                 empty for a single solve;
                                 1x1 under Estimate "noise"
                                 (LSQVCE.ENGINE.ADJUSTVCEJOINT): one row per
                                 pass inside each field -- .maxDev .levelDev
                                 .binRatio .xStep (nPass x 1), .S (nPass x bins),
                                 .sigma .white .whitePval (nPass x streams,
                                 columns in the order of .streams), .skips,
                                 .nIter, and under Robust the per-pass
                                 .robustScale (one column per stream) .nDown
                                 .nZero;
                                 1 x nPass, one element per pass, for the
                                 stand-alone IRLS (LSQVCE.ENGINE.ADJUSTROBUST:
                                 .pass .scale .dx .nDown .nZero, and .factor
                                 .keys on the last pass) and for Gauss-Newton
                                 (LSQVCE.ENGINE.ADJUSTNONLINEAR: .pass .vPv
                                 .dxRel .lambda .accepted, rejected steps
                                 included).
    noise      1x1      struct   Fitted noise models per stream (empty until
                                 the variance-component loop populates it):
                                 .stream (keys) .model{k} (.sigma the level,
                                 .C the law's ACV) .S (the law: the bin
                                 spectrum, LSQVCE.KERNEL.HATACV) .Sgroups /
                                 .Cgroups (one per pool group)
                                 .priors .priorHistory, .checks (the
                                 model checks after convergence), and
                                 .robust (.influence, .scale per stream,
                                 .streams, .factor ONE PER EPOCH in sweep
                                 order, .keys, .truncation, .frozen; empty
                                 fields under "none"). The stand-alone IRLS
                                 (Robust without Estimate "noise") fills
                                 .influence .scale .floorSigma at the TOP
                                 level instead (R.noise.influence, not
                                 R.noise.robust.influence).
    sol        1x1      struct   Raw output of acc.solve() (.x, .sigma0, ...).
    acc        1x1      lsqvce.engine.BlockAccumulator   The accumulator (drop here
                                 to re-solve, inspect blocks, get residuals).
    source     1x1      struct   Bridged solution from LSQVCE.ENGINE.VERDICT.SOURCE.
    batchFcn   1x1      function_handle   Re-reader used by LSQVCE.ENGINE.VERDICT.DIAGNOSE.
    nBatch     1x1      double   Batch count from the bridge.
    systems    1xM      struct   The resolved system specs (sysID/nl/dayList).
    meta       1x1      struct   Run provenance. Field list is
                                 ADD-ONLY across versions, never renamed:
                                 .toolboxVersion 1xK char  from Contents.m,
                                                 the ONE version source
                                 .matlabRelease  1xK char  version('-release')
                                 .createdUTC     1xK char  ISO 8601, trailing Z
                                 .seeds          1x1 struct every RNG seed the
                                                 run resolved (struct() when
                                                 none; a resolved-but-unset
                                                 seed is stored as [])
                                 .options        1x1 struct the RESOLVED
                                                 options the run actually used
                                 .warnings       every warning identifier
                                                 the run raised
                                 A bare construction (7 arguments) gets a
                                 meta with empty seeds/options -- the field
                                 is never missing.

  METHODS
    V = R.report(Name,Value,...)   Print/return the level-0..4 verdict
                                   (LSQVCE.REPORT); options pass straight through.
    r = R.redundancy()             Total redundancy sum(r_i) = n - u.
    res = R.residuals(Name,Value)  Raw and whitened residuals by a second data
                                   pass (options and fields: R.residuals help).
    C = R.contributions()          Every (system, day)'s reduced contribution under
                                   the run's final weights, for
                                   LSQVCE.SOLVECONTRIBUTIONS (a bootstrap over days)
                                   and LSQVCE.SOLVELINKEDDAYS.
    res = R.linkedResiduals(L)     The residuals of LSQVCE.SOLVELINKEDDAYS' solution L.
    con = R.contribution(...)      Per-group information share.
    T = R.convergence(Name,Value)  Per-ITERATION trajectory: when the loop
                                   settled (needs .history).
    F = R.compare(Rred)            Nested-model F test against a reduced fit.
    S = R.systematic(Name,Value)   Unmodelled signal in the residuals: Ljung-Box,
                                   runs, binned means.
    [D, REJ, sol] = R.snoop(...)   Iterative data snooping; R is not changed.
    T = R.reliability()            Per-observation r, w, MDB and (w, r) quadrant.
    E = R.ellipse(i, j, ...)       Confidence ellipse of the parameter pair (i, j).
    fh = R.plot(kind)              "residuals" | "contribution" | "psd" | "convergence"
                                   (one figure per question, nothing exported).
  STREAM KEYS. A stream is named "<system key>|<stream name>": the system
  key is x<Id> for a numeric Id, the character itself for a character Id,
  x<k> for the k-th system without Id (LSQVCE.TASKDEFINITION, addSystem Id);
  the stream name is the addStream name. R.plot("residuals", Stream=)
  matches the key EXACTLY; R.convergence(Stream=) and R.plot("convergence",
  Stream=) keep every key that CONTAINS the text. A Stream that matches no
  key is refused (lsqvce:Results:unknownStream), never widened to every
  stream.
    T = R.toTable(task)            One table of every parameter of a lsqvce.TaskDefinition:
                                   System, Name, Scope, Day, Arc, Estimate, Std
    T = R.summary()                Per-STREAM final state: sigma, AR order,
                                   whiteness (needs .history).
    T = R.coefficients(Alpha=a)    The estimates as a table with formal
                                   errors and (1-a) confidence bounds
                                   (default a = 0.05).
    disp(R)                        One-screen summary.

  THE TWO ITERATION READERS ARE COMPLEMENTARY. convergence() reduces across
  STREAMS (one row per pass); summary() reduces across PASSES (one row per
  stream). A converged loop can still hide a single stream that never
  whitened -- the per-pass view reports the worst p-value without naming it.

  EXAMPLE
    A = [ones(60, 1), (1:60).' / 60];  l = A * [2; 0.5] + 0.1 * randn(60, 1);
    R = lsqvce.fit(lsqvce.TaskDefinition.fromMatrices(A, l, Weights=100 * ones(60, 1)));
    R.report();                            % the verdict, levels 0-4
    if ~R.converged, warning('my:fit:notConverged', 'stopped: %s', R.stopReason); end
    x = R.x;   s0 = R.sigma0;              % s0 near 1: the weights 1 / 0.1^2 fit the noise

  ERRORS
    lsqvce:Results:noVPv          compare() on a Results without a finite v'Pv
    lsqvce:Results:noHistory      convergence() / summary() / plot("convergence")
                                  on a Results without the noise loop's
                                  per-stream history: a single solve, or a
                                  stand-alone Robust / Nonlinear run (their
                                  passes are R.history, one record each --
                                  WP-135); use Estimate = "noise"
    lsqvce:Results:noCovariance   coefficients() on a Results whose sol
                                  carries no Cxx
    lsqvce:Results:noTests        report()/systematic()/snoop()/reliability()/ellipse() on a
                                  fit with Diagnostics.Test "none"
    lsqvce:Results:noAccumulator  residuals()/contribution() on a Results
                                  built without an accumulator (by hand;
                                  every task kind of lsqvce.fit carries one)
    lsqvce:Results:noPerObservation reliability() on a fit whose diagnostics
                                  kept no per-observation vectors
    lsqvce:Results:badPlotKind    plot() with an unknown kind
    lsqvce:Results:unknownStream  a Stream that matches no stream key:
                                  convergence() / plot("convergence") (no key
                                  contains it, WP-193), plot("residuals") (no
                                  key equals it, WP-196)
    lsqvce:Results:tableMismatch  toTable() with a declaration that is not
                                  the one this Results came from
    lsqvce:Results:compareEstimatedWeights  compare() on fits whose weights
                                  were estimated (one fixed weighting needed)
    lsqvce:Results:contributionsNonlinear   contributions() of a
                                  Gauss-Newton run
    lsqvce:Results:contributionsInconsistent contributions() whose days'
                                  redundancies do not add up to the run's
    lsqvce:Results:notLinked      linkedResiduals() of a struct that is not
                                  lsqvce.solveLinkedDays' for this run

  ACCURACY
    Results adds no numerics: x and sigma0 are the engine's (sigma0 is the
    A-POSTERIORI std of unit weight; sol.Cxx the covariance scaled by it --
    the streaming contract every producer must establish; a v'Pv the
    backend refused as cancelled is the verdict's residual pass,
    LSQVCE.ENGINE.VERDICT.SUPERSEDE),
    report() is lsqvce.report on .diag, coefficients() is arithmetic on x
    and diag(Cxx) with the two-sided Student-t critical value on sol.r
    (lsqvce.kernel.stat.tCrit; the normal z only without a positive
    sol.r), t(0.975, 5) to 1e-12 relative (R.coefficients help).

  See also LSQVCE.FIT, LSQVCE.ENGINE.ADJUSTBLOCK, LSQVCE.ENGINE.ADJUSTVCEJOINT, LSQVCE.REPORT,
           LSQVCE.ENGINE.VERDICT, LSQVCE.ENGINE.BLOCKACCUMULATOR
```


## lsqvce.report

LSQVCE.REPORT  Judge a least-squares adjustment and say so in words.

```
LSQVCE.REPORT  Judge a least-squares adjustment and say so in words.

  V = LSQVCE.REPORT(D) takes the struct from lsqvce.engine.verdict.diagnose and prints a
  verdict. It returns a struct of machine-readable findings so the same logic
  can drive an automated pipeline.

  The report is ordered so that a failure at one level invalidates the levels
  below it. It refuses to report parameter precision for an adjustment whose
  integrity checks failed, because a sigma computed from a broken system is
  not a conservative estimate -- it is a fabrication.

  LEVELS
    0  INTEGRITY   sum(r) == n-u, vPv >= 0, vPv consistent between passes.
                   These test the CODE, not the data. Failure here means
                   every number below is meaningless.
    1  GLOBAL      variance factor vs chi-square.
    2  LOCALISE    outliers (data snooping), with Bonferroni.
    3  RELIABILITY redundancy numbers, MDB, external reliability.
                   This is the level that says which observations you are
                   NOT ABLE TO CHECK.
    4  PARAMETERS  correlations, conditioning, precision.

  NAME-VALUE
    'Verbose'  true  print the report (default true)
    'Width'    78    line width (>= 40)
    'FileID'   []    file identifier from fopen the report goes to (-1: none);
                     [] keeps lsqvce.util.log's (ci-admin R8, 10.1.0)
    'ShowOnScreen' [] print the report on screen; [] keeps lsqvce.util.log's
    'Provenance' struct()  a run-provenance struct (LSQVCE.RESULTS .meta);
                     when non-empty, ONE level-0 NOTE line
                     (code 'PROVENANCE') states toolbox version, MATLAB
                     release, and creation time. R.report() forwards it
                     automatically; a bare lsqvce.report(D) prints none.
    'Iteration'  struct()  the loop state of an ITERATIVE run:
                     .converged, .stopReason, .nIter and optionally .loop
                     (which loop iterated: 'noise' -- the default, the
                     stochastic model -- 'irls' or 'gaussNewton'; WP-138:
                     a code, it was the display label .what; another value
                     is refused, lsqvce:report:badIteration). When non-empty and the
                     run was not a single solve, ONE level-1 line says
                     whether the stochastic model settled -- 'NOISE_SETTLED'
                     (NOTE) or 'NOISE_UNSETTLED' (WARN). Every number from
                     level 1 down rests on those weights, so a model that was
                     still moving qualifies all of them. R.report() forwards
                     it automatically. An optional .influence (char) names
                     the robust influence of an IRLS run; when non-empty ONE
                     level-1 NOTE ('ROBUST_FIT') says sigma0 and the
                     covariance are those of the reweighted problem.

  OUTPUT V
    V.verdict   'PASS' | 'PASS WITH WARNINGS' | 'SUSPECT' | 'INVALID'
    V.findings  cell array of struct(level, severity, code, msg)
    V.message   the one-paragraph explanation printed under the verdict
    V.nError, V.nWarn, V.nNote
    V.integrityOK  true when every level-0 check held

  INPUT
    D         1x1 struct  diagnostics from LSQVCE.ENGINE.VERDICT.DIAGNOSE; D.sigma0
                          is the A-PRIORI sigma0 (1 for whitened rows), D.s0
                          the a-posteriori one (R.sigma0)
    Name/Value: 'Verbose', 'Width', 'Provenance', 'Iteration' (above).
              The test settings (alpha, rWeak, ...) are not report options:
              they shape D, through lsqvce.Options' Diagnostics group.

  EXAMPLE
      A = [ones(200, 1), (1:200).' / 200];  l = A * [2; 0.5] + 0.1 * randn(200, 1);
      src = @(k) deal(A(k:4:end, :), l(k:4:end), 100 * ones(50, 1));   % batch k: [A, l, p]
      task = lsqvce.TaskDefinition.fromBatches(src, NumBatches=4, NumUnknowns=2);
      R = lsqvce.fit(task, Verbose=false);
      V = lsqvce.report(R.diag);         % prints the five levels (= R.report)

      % V.verdict    'PASS' | 'PASS WITH WARNINGS' | 'SUSPECT' | 'INVALID'
      % V.findings   machine-readable: {level, severity, code, msg}

      % Drive a pipeline off the codes rather than the text:
      codes = cellfun(@(f) f.code, V.findings, 'UniformOutput', false);
      if ismember('SNOOP_CONTAMINATED', codes)
          error('my:pipeline:contaminated', ...
                'Pope is blind here -- re-run with Diagnostics.Test = "mad".');
      end

  ACCURACY
    Not applicable to the verdict: it reads D (LSQVCE.ENGINE.VERDICT.DIAGNOSE
    states the accuracy of every number it prints) and forms one band of
    its own, the variance factor's chi2(r) / r at 0.5 % / 99.5 %, by
    LSQVCE.KERNEL.STAT.CHI2INV (|F(x) - p| / p < 1e-11 for r <= 1e7; its
    own ACCURACY). WP-138.

  ERRORS
    lsqvce:report:badIteration  Iteration.loop names no loop the report
                                knows ('noise', 'irls', 'gaussNewton'), or
                                Iteration carries the retired .what

  See also LSQVCE.ENGINE.VERDICT.DIAGNOSE, LSQVCE.ENGINE.VERDICT.SYSTEMATIC.
```


## lsqvce.solveContributions

LSQVCE.SOLVECONTRIBUTIONS  Solve a weighted combination of a run's days without re-reading them.

```
LSQVCE.SOLVECONTRIBUTIONS  Solve a weighted combination of a run's days without re-reading them.

  out = LSQVCE.SOLVECONTRIBUTIONS(C, c)
  out = LSQVCE.SOLVECONTRIBUTIONS(C, c, 'Locals', true)

  For a bootstrap over days (WP-158, issue #183). C = R.contributions()
  holds every (system, day)'s reduced contribution of a fit; c gives each
  day a multiplicity -- how often a replicate drew it (0, 1, 2, ...), or any
  non-negative real for a Bayesian bootstrap. The combination's reduced
  normal equations are the weighted sum of the days',
      N* = sum_d c_d N_d,  n* = sum_d c_d n_d,  l'l* = sum_d c_d l'l_d,
      r* = sum_d c_d r_d (the redundancy),
  formed on the square root (each day's rows times sqrt(c_d)) on the QR
  backend, and solved exactly as fit solves its accumulation: the common
  prior added ONCE, the same rank rule and cancellation guards. A day drawn
  twice contributes 2 N_d -- no relabelling around lsqvce:fit:duplicateDay.
  One replicate costs O(D nc^2) for D days and nc common parameters,
  independent of the number of observations per day.

  THE WEIGHTS ARE FIXED. Every day carries the run's final weights: a noise
  run's estimated variance components and a robust run's final (hard)
  weights are NOT re-estimated per combination -- a bootstrap of the
  estimator under fixed weights. out.weights says which weights those
  were. A bootstrap that re-estimates them needs a full fit per replicate.
  A robust run's s0sq (and Cxx) is divided by its truncation factor tau
  (C.truncation), so sigma0 = sqrt(s0sq) by sqrt(tau), as fit's hard
  solution is: every combination of days is a sample of kept epochs
  truncated alike.

  INPUT
    C   1x1 struct   R.contributions() of a linear fit
    c   1 x D double multiplicity per day, aligned to C.days; finite, >= 0,
                     at least one day > 0

  OPTIONS (Name/Value)
    'Locals'  logical  also back-substitute the local parameters of every
                       day drawn (c_d > 0), with their covariance (default false)

  OUTPUT
    out.x       nc x 1   the common parameters
    out.Cxx     nc x nc  their covariance (s0sq times the cofactor)
    out.sigma0  1x1      sqrt(s0sq), the a-posteriori std of unit weight;
                         out.s0sq, out.r, out.vPv as fit's solve
    out.weights 1x1      C.weights: .estimate, .robust, .fixed = true
    out.locals  struct array, with 'Locals' true, one per system and drawn
                day: .sysID (the system Id), .day, .multiplicity, .localIdx (the system's
                local indices), .y, .Cyy; [] otherwise

  EXAMPLE
    % the Build: one expression (addArc returns the day's DayData)
    tOf   = @(day) 86400 * day + 30 * (0:239).';
    gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
    noise = @(day) 0.1 * randn(RandStream('twister', 'Seed', day), 240, 1);   % same rows every read
    obs   = @(day) gauge(tOf(day)) * [0.8; -0.3] + noise(day);
    lineDay = @(day, ctx) ctx.newDay().addArc(gauge(tOf(day)), obs(day), tOf(day));
    task = lsqvce.TaskDefinition(Days=1:4);
    task.addCommon(["cosAmp" "sinAmp"]);
    task.addSystem("gauge").addStream("y", Build=lineDay, Noise=lsqvce.Noise.white(0.1));
    R = lsqvce.fit(task);
    C = R.contributions();                       % one data pass
    D = numel(C.days);  B = 100;  X = zeros(numel(R.x), B);
    for b = 1:B
        draw = randi(D, 1, D);                   % D days with replacement
        c = accumarray(draw(:), 1, [D 1]).';
        X(:, b) = lsqvce.solveContributions(C, c).x;
    end
    Cboot = cov(X.');                            % the bootstrap covariance of x

  ACCURACY
    With every multiplicity 1 the combination reproduces fit's x, Cxx and
    sigma0 on the QR backend to 1e-8 relative, the issue's acceptance
    bound (measured 2e-10 in x and Cxx, 2e-14 in sigma0 at cond(A) ~ 9e4:
    the days' reduced rows are stacked and re-factorised where fit stacked
    each system's); with a multiplicity vector it equals a full fit over the
    expanded day list (a day drawn twice entered twice, under the same
    fixed weights) to 1e-8 (measured 9e-10); the locals of a drawn day equal
    fit's back-substitution to 1e-8 (measured 2e-10); a noise run and a
    robust run (sigma0 with tau) reproduce their fit alike (test_fit
    (testContributionsReproduceTheFit, testContributionsEqualAFitOverTheExpandedDays,
    testContributionsReturnTheDrawnDaysLocals, testContributionsOfANoiseAndARobustRun)).
    On the normal backend the agreement is that of the normal equations
    themselves, cond(N) eps: at cond(N) ~ 7e9 fit's own normal solve is
    5e-4 from the QR one (testContributionsOnTheNormalBackend uses a
    well-conditioned fixture).

  ERRORS
    lsqvce:solveContributions:badContributions  C is not R.contributions()'s struct
    lsqvce:solveContributions:badMultiplicity   c is not 1 x numel(C.days), finite,
                                                >= 0 with one day > 0
    (and the solve's own: lsqvce:BlockAccumulator:priorNotPD, lsqvce:QRSystem:*)

  See also LSQVCE.FIT, LSQVCE.RESULTS
```


## lsqvce.solveLinkedDays

LSQVCE.SOLVELINKEDDAYS  Common parameters that vary from day to day, the days linked by a prior.

```
LSQVCE.SOLVELINKEDDAYS  Common parameters that vary from day to day, the days linked by a prior.

  out = LSQVCE.SOLVELINKEDDAYS(C, columns, sigma, correlationDays)
  out = LSQVCE.SOLVELINKEDDAYS(C, columns, sigma, correlationDays, 'Days', days)
  out = LSQVCE.SOLVELINKEDDAYS(C, columns, sigma, correlationDays, 'Probe', p)

  A fit has one value of every common parameter for all its days. Here the
  parameters named by columns may depart from it, day by day: day k observes
      x + E d_k,      E the columns named,
  x the common parameters, d_k the day's departure. The departures are a
  stationary first-order Gauss-Markov process with zero mean, independent
  from column to column:
      cov(d_k(i), d_l(i)) = sigma(i)^2 exp(-|t_k - t_l| / correlationDays(i)),
  t the day numbers, so a gap counts with its true length. A departure is
  estimated from its own day and from the neighbouring days, the less the
  farther they are. The use: the daily gravity fields of a month, which one
  day's data determine poorly.

  C = R.contributions() holds the days' reduced rows of a fit WITHOUT daily
  parameters: a departure enters the observations as its common parameter
  does, so these rows hold all that is needed and no data are read. The
  solution is the least-squares one of all days, all departures and x
  together; one step per day (a square-root information filter, orthogonal
  transformations only), then a backward pass for the departures and all
  covariances. The cost is O(D (nc + 2 nd)^3) for D days, nc common and nd
  varying parameters.

  PROBES. How much of the noise do the parameters absorb? A probe is a second
  observation vector n, known noise, sent through the same solution. It enters
  the fit as a common parameter: its partials are n. 'Probe' names that column.
  It is then no unknown here: x(p) is 0, and the solution of n (weights and
  priors as the data's, the priors' values zero) is in out.probe. The spectrum
  of R.linkedResiduals(out)'s .vProbe against that of n is the share of noise
  left at each frequency.

  INPUT
    C        1x1 struct   R.contributions() of a linear fit, Backend "qr"
    columns  1 x nd | nd x 1   indices of the common parameters that vary, distinct
    sigma    1x1 | nd x 1  standard deviation of a departure, > 0, in the
                      parameter's own unit (absolute: like a prior's Sigma it
                      belongs to noise laws given in absolute units)
    correlationDays 1x1 | nd x 1  correlation time in days, finite, >= 0;
                      0: independent days

  OPTIONS (Name/Value)
    'Days'    1 x M double  the day numbers to solve for: every day of C.days and
                      any without data, whose departure is then predicted
                      from the others ([]: the days of C)
    'Probe'   1 x P double  common columns that are observation vectors of their
                      own and not unknowns ([]: none); none of columns

  OUTPUT
    out.x        nc x 1   the common parameters: where columns vary, the
                          process's mean
    out.Cxx      nc x nc  their covariance (with the factor s0sq, as fit's)
    out.sigma0, out.s0sq, out.r, out.vPv   as fit's; vPv holds the
                          departures' prior, r counts its rows
    out.logLikelihood 1x1 the restricted log-likelihood of the days' data at
                          sigma0 = 1, up to a constant of C: its difference
                          between two calls with the same C compares their
                          sigma and correlationDays (larger is better)
    out.days     1 x M    the days, ascending
    out.columns  nd x 1   columns
    out.departure     nd x M  d_k
    out.departureStd  nd x M  their standard deviations (with s0sq)
    out.valueStd nd x M   standard deviations of the days' values x(columns) + d_k
                          (with s0sq): what a day knows of its parameter
    out.mean     nc x 1   x plus the mean departure over out.days: the mean of
                          the days' values (with 'Days' the whole month, the
                          month's mean)
    out.Cmean    nc x nc  its covariance (with s0sq)
    out.priorVPv 1x1      the departures' share of vPv
    out.locals   struct array, one per system and day: .sysID, .day,
                          .localIdx (the system's local indices), .y, .Cyy
    out.probe    1 x P struct  the probes' solutions: .column, .x (nc x 1, as
                          out.x, with -1 at the probe's own column: its
                          residuals are -A x - B y), .departure (nd x M). The
                          locals' are out.locals.yProbe (one column per probe)
    out.weights  1x1      C.weights
  R.linkedResiduals(out) returns the residuals of this solution.

  EXAMPLE
    % a level that wanders over 20 days, each day observed 50 times
    level = 5 + cumsum(0.3 * randn(RandStream('twister', 'Seed', 1), 20, 1));
    draw  = @(day) 0.5 * randn(RandStream('twister', 'Seed', 100 + day), 50, 1);
    build = @(day, ctx) ctx.newDay().addArc(ones(50, 1), level(day) + draw(day), (1:50).');
    task = lsqvce.TaskDefinition(Days=1:20);
    task.addCommon("level");
    task.addSystem("gauge").addStream("y", Build=build, Noise=lsqvce.Noise.white(0.5));
    R = lsqvce.fit(task);                                % one level for all days
    L = lsqvce.solveLinkedDays(R.contributions(), 1, 1, 10);
    plot(L.days, L.x + L.departure, 1:20, level)         % the estimate and the truth

  ACCURACY
    Against the dense generalised least squares of the same model (the
    departures' covariance in the observations', solved by its Cholesky
    factor) x, the departures, their covariances and the mean agree to 1e-9
    relative, differences of the likelihood to 1e-8 (test_linkedDays
    (testEqualsTheDenseGeneralisedLeastSquares)). A probe's solution is that
    of a run whose data are the probe, to 1e-9 relative
    (testAProbeIsTheSolutionOfItsOwnData). With sigma toward 0 it is
    LSQVCE.SOLVECONTRIBUTIONS, with correlationDays 0 a fit with one free
    set of parameters per day under its prior (testTheLimitsAreKnownFits).

  ERRORS
    lsqvce:solveLinkedDays:badContributions C is not R.contributions()'s struct
    lsqvce:solveLinkedDays:needsFactor      C is of Backend "normal": a day alone
                                            need not determine the commons, and its
                                            normal matrix has then no factor
    lsqvce:solveLinkedDays:badColumns       columns are not distinct indices 1..C.nc
    lsqvce:solveLinkedDays:badProcess       sigma or correlationDays of another size, or
                                            outside its range
    lsqvce:solveLinkedDays:badProbe         Probe holds no distinct common columns, one of
                                            columns, one with a prior, or all of them
    lsqvce:solveLinkedDays:badDays          Days not finite and distinct, or without a day of C
    lsqvce:solveLinkedDays:rankDeficient    the days together do not determine x

  LIMITATIONS
    The weights are the run's final ones, as in LSQVCE.SOLVECONTRIBUTIONS.
    One correlation time per column: a sum of two processes is not offered.

  See also LSQVCE.FIT, LSQVCE.RESULTS, LSQVCE.SOLVECONTRIBUTIONS
```


# The engine, kernel and util tiers

What `fit` dispatches to and what it is built from: one line per public unit, from the `Contents.m` files (generated). `doc lsqvce.engine.<name>` opens the full page. Calls go downward only: the user tier calls the engine, the engine calls kernel and util.


## lsqvce.engine — drivers, accumulator, loaders, sweeps, diagnostics

| unit | what |
|---|---|
| `adjustNonlinear` | Gauss-Newton / Levenberg as a policy on the block path |
| `batchSystem` | a batch source as one local-free streaming system |
| `adjustRobust` | IRLS (Huber/IGG3/bisquare) as a policy on the block path |
| `adjustBlock` | one GLS solve over the streaming block-arrow pipeline |
| `adjustVCEjoint` | Ellmer ten-step joint co-estimation with keyed arc factors |
| `applyRegularisation` | regularisation of the reduced system |
| `arcVarianceFactors` | per-arc variance factors |
| `BlockAccumulator` | block-arrow accumulation with per-system Schur pre-elimination |
| `BlockCofactor` | the cofactor of the full parameter set, kept as blocks |
| `checkPSD` | PSD sanity check |
| `collectResiduals` | residual collection per stream |
| `CommonPrior` | prior on the common block (regularisation as observations) |
| `contribution` | information contribution per group |
| `covComponent` | covariance component estimation |
| `covModel` | covariance spec -> whitening operators (per arc) |
| `datum` | datum defect detection and handling |
| `declaration` | validate a kind-A data struct and build its loaders |
| `fitDeclaration` | fit a compiled declaration struct (the engine tier of lsqvce.fit) |
| `gcvLambda` | GCV choice of the regularisation weight |
| `jointModelOpt` | joint-mode model -> loader UserOpt translation |
| `layoutDeclaration` | column layout of a compiled declaration struct |
| `localDiagnostics` | diagnostics of the local blocks |
| `localColumns` | which (row, day, arc) owns each column of B |
| `makeLoader` | day-builder -> Loader (built inside fit from the data struct) |
| `mapreduce` | serial / parfor / spmd task runner with ordered reduce |
| `NormalEqSystem` | normal-equation backend |
| `outliers` | outlier listing from diagnostics |
| `psdVCE` | PSD amplitude + arc-factor VCE (Ellmer workhorse) |
| `QRSystem` | QR backend |
| `ReducedContribution` | reduced-normal contribution bookkeeping |
| `redundancy` | redundancy numbers (data pass) |
| `residuals` | second data pass: residuals and quadratic forms |
| `resolveNc` | common-parameter count derived from the systems |
| `synthLoader` | synthetic block-arrow loader (engine-tier fixture; leaves in M4) |
| `sharedProbe` | shared Hutchinson probe generator (RNG contract) |
| `streamContribution` | contribution per stream |
| `traceEstimate` | stochastic trace estimate |
| `vce` | Helmert group variance components (exact | hutchinson) |
| `verdict` | the verdict: diagnostics, snooping, systematics, F test, ellipse |
| `runMeta` | immutable provenance record for Results.meta |

## lsqvce.kernel — the numerical kernels

| unit | what |
|---|---|
| `ar2arma` | AR -> ARMA conversion |
| `armaACV` | ARMA autocovariance |
| `armaWhiten` | ARMA whitening filter (batched) |
| `crossCorr` | cross-correlation of residual streams |
| `dctI` | DCT-I transform |
| `decorrFactor` | decorrelation factor of a dense covariance |
| `hatACV` | ACV of every bin of a piecewise-linear spectrum |
| `levinsonDurbin` | Levinson-Durbin recursion |
| `psd2acv` | PSD -> autocovariance |
| `lawInverse` | explicit inverse of an arc's covariance law |
| `redundancyLags` | redundancy per lag without the dense W^-1 |
| `truncationDeficit` | the redundancy a robust sample loses to its truncation |
| `winsorDeficit` | Huber's winsorisation of an arc and the redundancy it costs |
| `epochSnoop` | data snooping of a solved arc's epochs, on its robust scale |
| `wSnoop` | Baarda's w per epoch with iterative data snooping |
| `separableWhiten` | separable (temporal x axis) whitening |
| `stat` | distributions and test thresholds, base MATLAB only |
| `toeplitzCofactor` | Toeplitz cofactor construction |
| `varACV` | VAR autocovariance |
| `varWhiten` | VAR whitening |
| `whitenessCorr` | largest absolute autocorrelation over lags 1..maxLag |
| `whittle` | multichannel Levinson (Whittle) VAR fit |
| `robustWeights` | IRLS weight factors from standardised residuals |

## lsqvce.util — plumbing

| unit | what |
|---|---|
| `callUser` | call a user function: outputs counted once, errors wrapped |
| `getfielddef` | struct field with default |
| `toolboxVersion` | the version string from Contents.m (one source) |
| `onPass` | fire the per-pass inspection hook (Options.OnPass) |
| `rowWeightKey` | the one key convention for per-arc robust weights |
| `streamKey` | the one stream key '<system key>|<stream name>' |
| `priorStream` | the prior pseudo-streams' obsType, made and recognised once |
| `arcKey` | the one arc key of the joint estimator |
| `log` | toolbox-wide logging state |
| `mergeStruct` | struct merge (later wins) |
| `verbosity` | verbosity level resolution and formatting |


# Error and warning identifiers

Every identifier the package raises (generated from the identifier catalogue, which is kept closed both ways: nothing is raised that is not listed, nothing is listed that is not raised). One family is not listed by name: an `lsqvce:makeLoader:<reason>` raised while `fit` builds a system's loader reaches you as `lsqvce:fit:<reason>`, with the original attached as the cause.

| identifier | raised by | kind | introduced |
|---|---|---|---|
| `lsqvce:BlockCofactor:badBlocks` | engine.BlockCofactor | error | v6.3.0 |
| `lsqvce:BlockCofactor:multiSystemRow` | engine.BlockCofactor | error | v6.3.0 |
| `lsqvce:Options:badGrid` | Options | error | v4.0 |
| `lsqvce:Options:badGroupField` | Options | error | v4.0 |
| `lsqvce:Options:badOnPass` | Options | error | v4.0 |
| `lsqvce:Options:badTarget` | Options | error | v4.0 |
| `lsqvce:Options:badVerbose` | Options | error | v4.0 |
| `lsqvce:Options:badWhitener` | Options | error | v6.22.0 |
| `lsqvce:Results:badPlotKind` | Results | error | v4.0 |
| `lsqvce:Results:contributionsInconsistent` | Results | error | v6.35.0 |
| `lsqvce:Results:contributionsNonlinear` | Results | error | v6.35.0 |
| `lsqvce:Results:noAccumulator` | Results | error | v4.0 |
| `lsqvce:Results:noCovariance` | Results | error | v4.0 |
| `lsqvce:Results:noHistory` | Results | error | v4.0 |
| `lsqvce:Results:noPerObservation` | Results | error | v6.5.0 |
| `lsqvce:Results:noTests` | Results | error | v10.2.0 |
| `lsqvce:Results:notLinked` | Results | error | v10.3.0 |
| `lsqvce:Results:noVPv` | Results | error | v4.0 |
| `lsqvce:Results:compareEstimatedWeights` | Results | error | v6.28.0 |
| `lsqvce:Results:tableMismatch` | Results | error | v4.0 |
| `lsqvce:Results:unknownStream` | Results | error | v8.0.1 |
| `lsqvce:BlockAccumulator:dayLocalsRankDeficient` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:localsCoupleDays` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:noContributionStore` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:regularisedLocals` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:lawInverse:notPD` | kernel.lawInverse | error | v6.34.0 |
| `lsqvce:lawInverse:notSquare` | kernel.lawInverse | error | v6.34.0 |
| `lsqvce:QRSystem:droppedNonzero` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:report:badIteration` | report | error | v6.24.0 |
| `lsqvce:BlockAccumulator:arcBadNc` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:arcBadNl` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:arcNotFinite` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:arcRowMismatch` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badArc` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badId` | engine.BlockAccumulator | error | v8.0.2 |
| `lsqvce:BlockAccumulator:badCxx` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badLoader` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badMeta` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badPrior` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badSpecs` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badThresholds` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:badX` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:blockSchurFailed` | engine.BlockAccumulator | warning | v8.0.0 |
| `lsqvce:BlockAccumulator:cancellation` | engine.BlockAccumulator | warning | v8.0.0 |
| `lsqvce:BlockAccumulator:duplicateSystem` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:localNotRedundant` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:localSummarySkipped` | engine.BlockAccumulator | warning | v8.0.0 |
| `lsqvce:BlockAccumulator:metaMismatch` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:noArcs` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:noDays` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:noStore` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:noSystems` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:notWholeEpochs` | engine.private.arcBatchWhiten | error | v8.0.0 |
| `lsqvce:BlockAccumulator:pinvFallback` | engine.BlockAccumulator | warning | v8.0.0 |
| `lsqvce:BlockAccumulator:priorNotPD` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:priorSize` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:unknownSystem` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:adjustBlock:badCell` | engine.private.normalizeSystems | error | v4.0 |
| `lsqvce:adjustBlock:badLoader` | engine.private.normalizeSystems | error | v4.0 |
| `lsqvce:adjustBlock:badStruct` | engine.private.normalizeSystems | error | v4.0 |
| `lsqvce:adjustBlock:badSystems` | engine.private.normalizeSystems | error | v4.0 |
| `lsqvce:adjustBlock:noDays` | engine.private.normalizeSystems | error | v4.0 |
| `lsqvce:adjustNonlinear:badX0` | engine.adjustNonlinear | error | v4.0 |
| `lsqvce:adjustNonlinear:diverged` | engine.adjustNonlinear | warning | v4.0 |
| `lsqvce:adjustNonlinear:groupMaxIter` | engine.adjustNonlinear | warning | v7.2 |
| `lsqvce:adjustNonlinear:groupNotEstimable` | engine.adjustNonlinear | warning | v7.2 |
| `lsqvce:adjustNonlinear:maxIter` | engine.adjustNonlinear | warning | v4.0 |
| `lsqvce:adjustNonlinear:noiseFloor` | engine.adjustNonlinear | warning | v7.1 |
| `lsqvce:adjustNonlinear:nonFinite` | engine.adjustNonlinear | error | v4.0 |
| `lsqvce:adjustRobust:collapsed` | engine.adjustRobust | error | v4.0 |
| `lsqvce:adjustRobust:notConverged` | engine.adjustRobust | warning | v4.0 |
| `lsqvce:adjustVCEjoint:arcMismatch` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:badAxisRows` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:badS0` | engine.adjustVCEjoint | error | v6.7.0 |
| `lsqvce:adjustVCEjoint:badSigma2_0` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:localNotPD` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:needCfcn` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:noArcs` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:collapsed` | engine.adjustVCEjoint | error | v6.1 |
| `lsqvce:adjustVCEjoint:notConverged` | engine.adjustVCEjoint | warning | v4.0 |
| `lsqvce:adjustVCEjoint:arcFactorsDiverging` | engine.adjustVCEjoint | warning | v5.3 |
| `lsqvce:adjustVCEjoint:notPD` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:skipThreshold` | engine.adjustVCEjoint | error | v4.0 |
| `lsqvce:adjustVCEjoint:levelVaries` | engine.adjustVCEjoint | warning | v6.32.0 |
| `lsqvce:adjustVCEjoint:memoryVsArc` | engine.adjustVCEjoint | warning | v6.32.0 |
| `lsqvce:adjustVCEjoint:poolNotWhite` | engine.adjustVCEjoint | warning | v6.32.0 |
| `lsqvce:adjustVCEjoint:tightRejection` | engine.adjustVCEjoint | warning | v8.0.0 |
| `lsqvce:applyRegularisation:badLambda` | engine.applyRegularisation | error | v8.0.0 |
| `lsqvce:applyRegularisation:badRegMatrix` | engine.applyRegularisation | error | v8.0.0 |
| `lsqvce:applyRegularisation:notPD` | engine.applyRegularisation | error | v8.0.0 |
| `lsqvce:applyRegularisation:sizeMismatch` | engine.applyRegularisation | error | v8.0.0 |
| `lsqvce:applyRegularisation:unknown` | engine.applyRegularisation | error | v8.0.0 |
| `lsqvce:ar2arma:degenerate` | kernel.ar2arma | error | v4.0 |
| `lsqvce:ar2arma:degenerateMA` | kernel.ar2arma | warning | v4.0 |
| `lsqvce:ar2arma:nonInvertibleMA` | kernel.ar2arma | warning | v6.14.0 |
| `lsqvce:ar2arma:tooShort` | kernel.ar2arma | error | v4.0 |
| `lsqvce:ar2arma:unstable` | kernel.ar2arma | warning | v4.0 |
| `lsqvce:arcVarianceFactors:arcMismatch` | engine.arcVarianceFactors | error | v4.0 |
| `lsqvce:arcVarianceFactors:badMean` | engine.arcVarianceFactors | warning | v4.0 |
| `lsqvce:arcVarianceFactors:clamped` | engine.arcVarianceFactors | warning | v4.0 |
| `lsqvce:armaACV:nonStationary` | kernel.armaACV | error | v4.0 |
| `lsqvce:armaACV:zeroLeadingAR` | kernel.armaACV | error | v4.0 |
| `lsqvce:armaACV:notNormalised` | kernel.armaACV | error | v8.0.0 |
| `lsqvce:armaWhiten:acvTooShort` | kernel.armaWhiten | error | v4.0 |
| `lsqvce:armaWhiten:badSigma` | kernel.armaWhiten | error | v4.0 |
| `lsqvce:armaWhiten:sizeMismatch` | kernel.armaWhiten | error | v4.0 |
| `lsqvce:armaWhiten:startupNotPD` | kernel.armaWhiten | warning | v4.0 |
| `lsqvce:batchSystem:badGroups` | engine.batchSystem | error | v7.2 |
| `lsqvce:batchSystem:badMatrix` | engine.batchSystem | error | v4.0 |
| `lsqvce:batchSystem:badSource` | engine.batchSystem | error | v4.0 |
| `lsqvce:batchSystem:groupCoupling` | engine.batchSystem | error | v7.2 |
| `lsqvce:batchSystem:weightMatrix` | engine.batchSystem | error | v4.0 |
| `lsqvce:callUser:badHandle` | util.callUser | error | v4.0 |
| `lsqvce:callUser:threw` | util.callUser | error | v4.0 |
| `lsqvce:callUser:tooFew` | util.callUser | error | v4.0 |
| `lsqvce:checkPSD:badFit` | engine.checkPSD | warning | v4.0 |
| `lsqvce:checkPSD:badModel` | engine.checkPSD | error | v4.0 |
| `lsqvce:checkPSD:marginalFit` | engine.checkPSD | warning | v4.0 |
| `lsqvce:checkPSD:unstable` | engine.checkPSD | warning | v4.0 |
| `lsqvce:collectResiduals:badRes` | engine.collectResiduals | error | v4.0 |
| `lsqvce:covComponent:badLag` | engine.covComponent | error | v4.0 |
| `lsqvce:covComponent:lagTooLarge` | engine.covComponent | error | v4.0 |
| `lsqvce:covModel:badCep` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:badDeleteRows` | engine.covModel | error | v6.31.0 |
| `lsqvce:covModel:badPsdMode` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:badSigma` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:badWhitenMode` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:cepOnVar` | engine.covModel | error | v5.3 |
| `lsqvce:covModel:denseArcTooLong` | engine.covModel | error | v6.14.0 |
| `lsqvce:covModel:degeneratePSD` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:maNotInvertible` | engine.covModel | error | v6.13.0 |
| `lsqvce:covModel:negativePSD` | engine.covModel | warning | v4.0 |
| `lsqvce:covModel:noACF` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noAR` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noCovForm` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noFcn` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noFilterForm` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noPSD` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noSigma` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noType` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:noVAR` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:notWholeEpochs` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:psdSanitationEscape` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:sigmaLength` | engine.covModel | error | v4.0 |
| `lsqvce:covModel:unknownType` | engine.covModel | error | v4.0 |
| `lsqvce:crossCorr:shortSeries` | kernel.crossCorr | warning | v4.0 |
| `lsqvce:crossCorr:cross_axis_zero_lag` | kernel.crossCorr | warning | v8.0.0 |
| `lsqvce:crossCorr:needs_var` | kernel.crossCorr | warning | v8.0.0 |
| `lsqvce:crossCorr:ar_order_low` | kernel.crossCorr | warning | v8.0.0 |
| `lsqvce:datum:BnotNull` | engine.datum | warning | v4.0 |
| `lsqvce:datum:autoDetected` | engine.datum | warning | v4.0 |
| `lsqvce:datum:badB` | engine.datum | error | v4.0 |
| `lsqvce:datum:rankDeficientB` | engine.datum | error | v4.0 |
| `lsqvce:datum:zeroN` | engine.datum | error | v4.0 |
| `lsqvce:dctI:tooShort` | kernel.dctI | error | v4.0 |
| `lsqvce:decorrFactor:notPD` | kernel.decorrFactor | error | v4.0 |
| `lsqvce:decorrFactor:notPDFloored` | kernel.decorrFactor | warning | v8.0.0 |
| `lsqvce:diagnose:badPmatrix` | engine.verdict | error | v4.0 |
| `lsqvce:diagnose:batchMismatch` | engine.verdict | error | v4.0 |
| `lsqvce:diagnose:nBatch` | engine.verdict | error | v4.0 |
| `lsqvce:diagnose:noRobustScale` | engine.verdict | error | v4.0 |
| `lsqvce:verdict:needKeepLocal` | engine.verdict | error | v8.0.0 |
| `lsqvce:verdict:noSystems` | engine.verdict | error | v8.0.0 |
| `lsqvce:ellipse:badPair` | engine.verdict | error | v4.0 |
| `lsqvce:ellipse:samePair` | engine.verdict | error | v4.0 |
| `lsqvce:epochSnoop:badSize` | kernel.epochSnoop | error | v10.2.0 |
| `lsqvce:fit:badArcs` | engine.declaration | error | v4.0 |
| `lsqvce:fit:badEstimate` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:badGroups` | engine.fitDeclaration | error | v7.2 |
| `lsqvce:fit:badId` | engine.declaration | error | v4.0 |
| `lsqvce:fit:badMatrix` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:badParamColumns` | engine.declaration | error | v4.0 |
| `lsqvce:fit:badPrior` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:badScope` | engine.declaration | error | v4.0 |
| `lsqvce:fit:builderKind` | engine.declaration | error | v4.0 |
| `lsqvce:fit:duplicateSystem` | engine.declaration | error | v4.0 |
| `lsqvce:fit:lawOnFixedStructure` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:missingField` | engine.declaration, engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:modelKind` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:noCommon` | engine.declaration | error | v4.0 |
| `lsqvce:fit:noDays` | engine.declaration | error | v4.0 |
| `lsqvce:fit:noSystems` | engine.declaration | error | v4.0 |
| `lsqvce:fit:notYet` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:priorNotActive` | engine.fitDeclaration | warning | v4.0 |
| `lsqvce:fit:priorScaleHeld` | engine.fitDeclaration | warning | v6.28.0 |
| `lsqvce:fit:uCount` | engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:varUnderNoise` | engine.fitDeclaration | error | v6.1.5 |
| `lsqvce:fit:unknownField` | engine.declaration, engine.fitDeclaration | error | v4.0 |
| `lsqvce:fit:badValidity` | engine.declaration | error | v6.22.0 |
| `lsqvce:fit:duplicateDay` | engine.declaration | error | v6.22.0 |
| `lsqvce:fit:badDays` | engine.declaration | error | v6.24.0 |
| `lsqvce:fit:mixedIdTypes` | engine.declaration | error | v6.24.0 |
| `lsqvce:ftest:differentData` | engine.verdict | error | v4.0 |
| `lsqvce:ftest:invalidPremise` | engine.verdict | warning | v4.0 |
| `lsqvce:ftest:missingField` | engine.verdict | error | v8.0.1 |
| `lsqvce:ftest:noRedundancy` | engine.verdict | error | v4.0 |
| `lsqvce:ftest:notNested` | engine.verdict | error | v4.0 |
| `lsqvce:ftest:zeroVariance` | engine.verdict | error | v4.0 |
| `lsqvce:gcvLambda:atLowerBound` | engine.gcvLambda | warning | v8.0.0 |
| `lsqvce:gcvLambda:atUpperBound` | engine.gcvLambda | warning | v8.0.0 |
| `lsqvce:gcvLambda:degenerate` | engine.gcvLambda | warning | v8.0.0 |
| `lsqvce:hatACV:badX` | kernel.hatACV | error | v6.7.0 |
| `lsqvce:jointArcParts:sizeMismatch` | engine.private.jointArcParts | error | v4.0 |
| `lsqvce:jointModelOpt:badS` | engine.jointModelOpt | error | v6.7.0 |
| `lsqvce:jointModelOpt:badModel` | engine.jointModelOpt | error | v4.0 |
| `lsqvce:jointModelOpt:badStream` | engine.jointModelOpt | error | v4.0 |
| `lsqvce:levinsonDurbin:notPD` | kernel.levinsonDurbin | error | v8.0.0 |
| `lsqvce:levinsonDurbin:notPDTruncated` | kernel.levinsonDurbin | warning | v8.0.0 |
| `lsqvce:levinsonDurbin:orderTooHigh` | kernel.levinsonDurbin | error | v8.0.0 |
| `lsqvce:localDiagnostics:notFinite` | engine.localDiagnostics | error | v4.0 |
| `lsqvce:log:noParallelQueue` | util.log | warning | v4.0 |
| `lsqvce:makeKeyFcn:badGroupBy` | engine.private.makeKeyFcn | error | v4.0 |
| `lsqvce:makeLoader:arcCount` | engine.makeLoader | error | v6.0 |
| `lsqvce:makeLoader:badArc` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:badArcs` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:axisConflict` | engine.makeLoader | error | v5.3 |
| `lsqvce:makeLoader:badDay` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:badDayCep` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:badPrior` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:badScope` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:badValidity` | engine.private.validityOf | error | v4.0 |
| `lsqvce:makeLoader:cepTwice` | engine.makeLoader | error | v5.3 |
| `lsqvce:makeLoader:buildDay` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:dayShape` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:emptyDay` | engine.makeLoader | error | v6.0 |
| `lsqvce:makeLoader:localPlan` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:ncConflict` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:nlConflict` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:noCep` | engine.makeLoader | warning | v5.3 |
| `lsqvce:makeLoader:noArcs` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:noCov` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:noObsTypes` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:paramType` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:prepareDay` | engine.makeLoader | error | v6.25.0 |
| `lsqvce:makeLoader:prepareUnused` | engine.makeLoader | error | v6.25.0 |
| `lsqvce:makeLoader:preparedField` | engine.makeLoader | error | v6.25.0 |
| `lsqvce:makeLoader:priorType` | engine.makeLoader | error | v4.0 |
| `lsqvce:makeLoader:rowWeightSize` | engine.makeLoader | error | v4.0 |
| `lsqvce:mapreduce:badTask` | engine.mapreduce | error | v4.0 |
| `lsqvce:mapreduce:serialFallback` | engine.mapreduce | warning | v4.0 |
| `lsqvce:NormalEqSystem:badMerge` | engine.NormalEqSystem | error | v8.0.0 |
| `lsqvce:NormalEqSystem:badWidth` | engine.NormalEqSystem | error | v8.0.0 |
| `lsqvce:NormalEqSystem:cancellation` | engine.NormalEqSystem | warning | v8.0.0 |
| `lsqvce:NormalEqSystem:noData` | engine.NormalEqSystem | error | v8.0.0 |
| `lsqvce:NormalEqSystem:noRedundancy` | engine.NormalEqSystem | error | v8.0.0 |
| `lsqvce:NormalEqSystem:notSPD` | engine.NormalEqSystem | error | v8.0.0 |
| `lsqvce:NormalEqSystem:sizeMismatch` | engine.NormalEqSystem | error | v8.0.0 |
| `lsqvce:CommonPrior:badGroup` | engine.CommonPrior | error | v8.0.0 |
| `lsqvce:CommonPrior:badTarget` | engine.CommonPrior | error | v8.0.0 |
| `lsqvce:probeMatrix:badDist` | engine.private.probeMatrix | error | v4.0 |
| `lsqvce:psd2acv:aboveNyquist` | kernel.psd2acv | warning | v4.0 |
| `lsqvce:psd2acv:nonPositiveVariance` | kernel.psd2acv | error | v4.0 |
| `lsqvce:psd2acv:noZeroFrequency` | kernel.psd2acv | error | v6.31.0 |
| `lsqvce:psd2acv:tooFewPoints` | kernel.psd2acv | error | v4.0 |
| `lsqvce:psdVCE:arcMismatch` | engine.psdVCE | error | v4.0 |
| `lsqvce:psdVCE:shapeMismatch` | engine.psdVCE | error | v4.0 |
| `lsqvce:QRSystem:badMerge` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:QRSystem:badWidth` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:QRSystem:cancellation` | engine.QRSystem | warning | v8.0.0 |
| `lsqvce:QRSystem:noData` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:QRSystem:noRedundancy` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:QRSystem:rankDeficient` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:QRSystem:singularR` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:QRSystem:sizeMismatch` | engine.QRSystem | error | v8.0.0 |
| `lsqvce:ReducedContribution:notSquare` | engine.ReducedContribution | error | v8.0.0 |
| `lsqvce:ReducedContribution:sizeMismatch` | engine.ReducedContribution | error | v8.0.0 |
| `lsqvce:redundancy:hutchFailed` | engine.redundancy | warning | v4.0 |
| `lsqvce:redundancy:hutchinsonExperimental` | engine.redundancy | warning | v4.0 |
| `lsqvce:redundancy:identityViolated` | engine.redundancy | warning | v4.0 |
| `lsqvce:redundancy:noStore` | engine.redundancy | error | v4.0 |
| `lsqvce:redundancy:smallGroup` | engine.redundancy | warning | v4.0 |
| `lsqvce:redundancy:spmdNoCollect` | engine.redundancy | warning | v4.0 |
| `lsqvce:redundancyLags:badEbar` | kernel.redundancyLags | error | v4.0 |
| `lsqvce:redundancyLags:badLocal` | kernel.redundancyLags | error | v4.0 |
| `lsqvce:redundancyLags:badUiZ` | kernel.redundancyLags | error | v4.0 |
| `lsqvce:redundancyLags:badW` | kernel.redundancyLags | error | v4.0 |
| `lsqvce:residuals:badSol` | engine.residuals | error | v4.0 |
| `lsqvce:residuals:noEpochLaw` | engine.private.snoopArc | error | v10.2.0 |
| `lsqvce:residuals:noStore` | engine.residuals | error | v4.0 |
| `lsqvce:residuals:snoopNeedsSeries` | engine.residuals | error | v10.2.0 |
| `lsqvce:residuals:sigma0Mismatch` | engine.residuals | warning | v4.0 |
| `lsqvce:residuals:supersedesSol` | engine.residuals | warning | v4.0 |
| `lsqvce:resolveNc:conflict` | engine.resolveNc | error | v4.0 |
| `lsqvce:resolveNc:empty` | engine.resolveNc | error | v4.0 |
| `lsqvce:resolveNc:missing` | engine.resolveNc | error | v4.0 |
| `lsqvce:robust:atBreakdown` | engine.private.warnAtBreakdown | warning | v6.1.4 |
| `lsqvce:robustWeights:badInfluence` | kernel.robustWeights | error | v4.0 |
| `lsqvce:robustWeights:badTuning` | kernel.robustWeights | error | v4.0 |
| `lsqvce:robustWeights:scaleFallback` | kernel.robustWeights | warning | v6.1.4 |
| `lsqvce:runMeta:badArg` | engine.runMeta | error | v4.0 |
| `lsqvce:separableWhiten:acvTooShort` | kernel.separableWhiten | error | v8.0.0 |
| `lsqvce:separableWhiten:badSigma` | kernel.separableWhiten | error | v8.0.0 |
| `lsqvce:separableWhiten:badSigmaShape` | kernel.separableWhiten | error | v8.0.0 |
| `lsqvce:separableWhiten:epochNotPD` | kernel.separableWhiten | error | v8.0.0 |
| `lsqvce:separableWhiten:notWholeEpochs` | kernel.separableWhiten | error | v8.0.0 |
| `lsqvce:separableWhiten:sigmaLength` | kernel.separableWhiten | error | v8.0.0 |
| `lsqvce:separableWhiten:startupNotPD` | kernel.separableWhiten | warning | v8.0.0 |
| `lsqvce:sharedProbe:badProbeBlock` | engine.sharedProbe | error | v8.0.0 |
| `lsqvce:sharedProbe:notSquare` | engine.sharedProbe | error | v4.0 |
| `lsqvce:snoop:breakdown` | engine.verdict | error | v4.0 |
| `lsqvce:snoop:contaminated` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:correlatedBatch` | engine.verdict | error | v4.0 |
| `lsqvce:snoop:downdateFailed` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:forcedBreakdown` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:forcedContaminated` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:forcedOverCap` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:indeterminate` | engine.verdict | warning | v6.23.0 |
| `lsqvce:snoop:lowRedundancy` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:maxReject` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:rejectFraction` | engine.verdict | warning | v4.0 |
| `lsqvce:snoop:tooContaminated` | engine.verdict | error | v4.0 |
| `lsqvce:solveContributions:badContributions` | solveContributions | error | v6.35.0 |
| `lsqvce:solveContributions:badMultiplicity` | solveContributions | error | v6.35.0 |
| `lsqvce:solveLinkedDays:badColumns` | solveLinkedDays | error | v10.3.0 |
| `lsqvce:solveLinkedDays:badContributions` | solveLinkedDays | error | v10.3.0 |
| `lsqvce:solveLinkedDays:badDays` | solveLinkedDays | error | v10.3.0 |
| `lsqvce:solveLinkedDays:badProbe` | solveLinkedDays | error | v10.4.0 |
| `lsqvce:solveLinkedDays:badProcess` | solveLinkedDays | error | v10.3.0 |
| `lsqvce:solveLinkedDays:needsFactor` | solveLinkedDays | error | v10.3.0 |
| `lsqvce:solveLinkedDays:rankDeficient` | solveLinkedDays | error | v10.3.0 |
| `lsqvce:stat:badDof` | kernel.stat | error | v4.0 |
| `lsqvce:stat:badProb` | kernel.stat | error | v4.0 |
| `lsqvce:stat:sizeMismatch` | kernel.stat | error | v4.0 |
| `lsqvce:streamContribution:badSol` | engine.streamContribution | error | v4.0 |
| `lsqvce:streamContribution:cNotPD` | engine.streamContribution | error | v4.0 |
| `lsqvce:streamContribution:noArcs` | engine.streamContribution | error | v4.0 |
| `lsqvce:streamContribution:noStore` | engine.streamContribution | error | v4.0 |
| `lsqvce:synthLoader:badArc` | engine.synthLoader | error | v4.0 |
| `lsqvce:synthLoader:noNoiseModel` | engine.synthLoader | error | v4.0 |
| `lsqvce:synthLoader:robustFactors` | engine.synthLoader | error | v6.22.0 |
| `lsqvce:systematic:badCovariate` | engine.verdict | error | v4.0 |
| `lsqvce:systematic:lbUnreliable` | engine.verdict | warning | v4.0 |
| `lsqvce:systematic:noResiduals` | engine.verdict | error | v4.0 |
| `lsqvce:systematic:tooFew` | engine.verdict | warning | v4.0 |
| `lsqvce:toeplitzCofactor:badVariance` | kernel.toeplitzCofactor | warning | v4.0 |
| `lsqvce:toeplitzCofactor:empty` | kernel.toeplitzCofactor | error | v4.0 |
| `lsqvce:toeplitzCofactor:notACV` | kernel.toeplitzCofactor | warning | v4.0 |
| `lsqvce:traceEstimate:badOperator` | engine.traceEstimate | error | v4.0 |
| `lsqvce:traceEstimate:needSize` | engine.traceEstimate | error | v4.0 |
| `lsqvce:traceEstimate:notSquare` | engine.traceEstimate | error | v4.0 |
| `lsqvce:traceEstimate:sizeMismatch` | engine.traceEstimate | error | v4.0 |
| `lsqvce:truncationDeficit:badSize` | kernel.truncationDeficit | error | v6.34.0 |
| `lsqvce:winsorDeficit:badSize` | kernel.winsorDeficit | error | v8.0.0 |
| `lsqvce:winsorDeficit:badTuning` | kernel.winsorDeficit | error | v8.0.0 |
| `lsqvce:log:badKey` | util.log | error | v8.0.0 |
| `lsqvce:varACV:badA` | kernel.varACV | error | v4.0 |
| `lsqvce:varACV:notStationary` | kernel.varACV | error | v4.0 |
| `lsqvce:varWhiten:badA` | kernel.varWhiten | error | v4.0 |
| `lsqvce:varWhiten:badSigma` | kernel.varWhiten | error | v4.0 |
| `lsqvce:varWhiten:badStartup` | kernel.varWhiten | error | v4.0 |
| `lsqvce:varWhiten:notWholeEpochs` | kernel.varWhiten | error | v4.0 |
| `lsqvce:vce:badAccFcn` | engine.vce | error | v4.0 |
| `lsqvce:vce:badInitialSigma` | engine.vce | error | v8.0.0 |
| `lsqvce:vce:groupMismatch` | engine.vce | error | v4.0 |
| `lsqvce:vce:hutchGroupMismatch` | engine.vce | error | v4.0 |
| `lsqvce:vce:lowRedundancy` | engine.vce | warning | v4.0 |
| `lsqvce:vce:notConverged` | engine.vce | warning | v4.0 |
| `lsqvce:verbosity:badLevel` | util.verbosity | error | v4.0 |
| `lsqvce:verbosity:badTag` | util.verbosity | error | v4.0 |
| `lsqvce:wSnoop:badSize` | kernel.wSnoop | error | v6.34.0 |
| `lsqvce:whittle:badG` | kernel.whittle | error | v4.0 |
| `lsqvce:whittle:notPD` | kernel.whittle | error | v4.0 |
| `lsqvce:covModel:badNugget` | engine.covModel | error | v6.6.0 |
| `lsqvce:covModel:nuggetNeedsWholeArc` | engine.covModel | error | v6.6.0 |
| `lsqvce:redundancyLags:badNugget` | kernel.redundancyLags | error | v6.6.0 |
| `lsqvce:BlockAccumulator:noRedundancy` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:notBlockDiagonal` | engine.BlockAccumulator | warning | v8.0.0 |
| `lsqvce:BlockAccumulator:duplicateDay` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:BlockAccumulator:mixedIdTypes` | engine.BlockAccumulator | error | v8.0.0 |
| `lsqvce:CommonPrior:zeroRow` | engine.CommonPrior | error | v8.0.0 |
| `lsqvce:arcVarianceFactors:held` | engine.arcVarianceFactors | warning | v6.21.0 |
| `lsqvce:armaACV:truncated` | kernel.armaACV | warning | v6.21.0 |
| `lsqvce:covModel:unevenGrid` | engine.covModel | warning | v6.21.0 |
| `lsqvce:crossCorr:badLength` | kernel.crossCorr | error | v6.21.0 |
| `lsqvce:gcvLambda:badData` | engine.gcvLambda | error | v8.0.0 |
| `lsqvce:gcvLambda:nullUnobserved` | engine.gcvLambda | error | v8.0.0 |
| `lsqvce:TaskDefinition:duplicateName` | SystemDefinition, TaskDefinition | error | v7.0.0 |
| `lsqvce:SystemDefinition:badName` | SystemDefinition | error | v8.0.0 |
| `lsqvce:TaskDefinition:badValid` | TaskDefinition | error | v7.0.0 |
| `lsqvce:TaskDefinition:infoRows` | TaskDefinition | error | v7.0.0 |
| `lsqvce:TaskDefinition:badHandle` | TaskDefinition | error | v7.0.0 |
| `lsqvce:TaskDefinition:missingArgument` | TaskDefinition | error | v7.0.0 |
| `lsqvce:SystemDefinition:missingArgument` | SystemDefinition | error | v8.0.0 |
| `lsqvce:TaskDefinition:priorTarget` | TaskDefinition | error | v7.0.0 |
| `lsqvce:TaskDefinition:badGroups` | TaskDefinition | error | v7.2 |
| `lsqvce:TaskDefinition:wrongKind` | TaskDefinition | error | v7.0.0 |
| `lsqvce:SystemDefinition:badArcs` | SystemDefinition | error | v8.0.0 |
| `lsqvce:SystemDefinition:badId` | SystemDefinition | error | v8.0.0 |
| `lsqvce:TaskDefinition:incomplete` | TaskDefinition | error | v7.0.0 |
| `lsqvce:SystemDefinition:incomplete` | SystemDefinition | error | v8.0.0 |
| `lsqvce:DayContext:unknownName` | DayContext | error | v7.0.0 |
| `lsqvce:DayContext:arcRequired` | DayContext | error | v7.0.0 |
| `lsqvce:DayContext:mixedTables` | DayContext | error | v7.0.0 |
| `lsqvce:DayContext:badReturn` | DayContext | error | v7.0.0 |
| `lsqvce:DayData:localAndB` | DayData | error | v8.0.0 |
| `lsqvce:DayData:badLocal` | DayData | error | v8.0.0 |
| `lsqvce:DayData:badArc` | DayData | error | v8.0.0 |
| `lsqvce:fit:structDeclaration` | fit | error | v7.0.0 |
| `lsqvce:Results:structDeclaration` | Results | error | v7.0.0 |
