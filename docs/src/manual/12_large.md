# Large problems

A GRACE-FO month at degree 60 has millions of observations, about 3700 common and tens of
thousands of local parameters. This chapter lists the settings that decide whether such a
run fits in time and memory. The defaults are safe; change them when you have measured.

## Memory

The accumulator holds the reduced common system, nc × nc. Local parameters are
eliminated arc by arc and never enter it. The largest transient object is one built day:
m × nc doubles per observation type — at degree 60 about 190 MB for a six-hour three-axis
arc.

`CacheDays` (default 1) is the number of built days kept resident per system. An
iterative run reads every day twice per pass; `CacheDays = Inf` builds each day once per
run if the calendar fits in memory. A system's `Prepare` result is kept for the
current day only, whatever `CacheDays`: it adds one day's worth, and runs again whenever
a day is rebuilt. If reading the raw files is the expensive part, cache those inside your
`Build` closure instead.

## Time

| setting | effect |
|---|---|
| `NoiseEstimation.Whitener = "ar"` | whitens a long arc in O(m·p) instead of the O(m³) of the dense Toeplitz factor, which is formed over the whole arc (m² memory, refused above `maxDenseArc` = 20 000 epochs); check the AR fit once with `lsqvce.engine.checkPSD`. It speeds up the SOLVE: under `Estimate = "noise"` the estimator's sweep still forms every arc's covariance densely (m² memory, O(m³) per arc and pass), and the same `maxDenseArc` refuses a longer arc there — cut long arcs, or estimate the law on a subset and solve the whole with `Estimate = "none"` |
| `NumProbes` | the cost of the redundancy sweep grows linearly with it; 100 is the standard, fewer gives noisier redundancies |
| `Parallel = struct('Mode', "parfor", 'DistributeDays', true)` | distributes the day loop of the accumulation over workers; the result is bitwise identical to the serial run |
| `MaxPasses`, `Tolerance` | the number of passes of an iterative run |

## Resampling days

A bootstrap over days refits the problem once per replicate, and each refit re-reads and
re-eliminates days the first fit already reduced. `R.contributions()` keeps every day's
reduced contribution (one more pass over the data), and `lsqvce.solveContributions(C, c)`
solves a replicate from them in O(D·nc²): `c` says how often the replicate drew each day.
The days keep the run's final weights; the noise model and robust weights are not
re-estimated per replicate. Declare day-specific unknowns per day or per arc: a local that
spans days couples them, and the days then have no separate contributions.

## Parameters that vary from day to day

A common parameter has one value for all days. Where it changes and a single day determines
it poorly, `lsqvce.solveLinkedDays(R.contributions(), columns, sigma, correlationDays)` gives it
a value per day and links the days by a Gauss–Markov process. Fit without daily parameters
first; the days' contributions hold all that is needed. Choose `sigma` and `correlationDays` by
`L.logLikelihood`, and check the choice on days that were left out.

## Backend

`Backend = "qr"` (default) keeps the square-root information form and is the safer choice
on ill-conditioned common blocks; `"normal"` forms the normal equations and is faster on
well-conditioned ones. Both give the same numbers to rounding where both work.
`examples/bench_qr_vs_normal.m` measures the trade-off on your machine.

## Before a long run

1. Run one day with `Estimate = "none"` and read the report.
2. Run a few days with `Estimate = "noise"` and `MaxPasses = 3` and look at
   `R.plot("psd")` and `R.summary()`.
3. Fix `TraceSeed` so the long run is reproducible, and save `R` with its `meta`.
