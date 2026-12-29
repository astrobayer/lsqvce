# Installation

## Requirements

MATLAB R2024a or later. The Parallel Computing Toolbox is optional (`Parallel.Mode =
"parfor" | "spmd"`); without it the toolbox runs serially and says so once per run.

## Install

```matlab
cd <toolbox root>          % the folder holding +lsqvce
setup_lsqvce               % or setup_lsqvce('install')
```

Run this once, from the folder that holds `+lsqvce`. `setup_lsqvce` is the only setup. It
checks the MATLAB release and the toolboxes lsqvce needs (none), adds exactly two path
entries — the root with the `lsqvce.*` packages, and `examples/` — builds the Help browser
index so that `doc lsqvce` opens this Manual, saves the path, and prints a check report.
`template/` is not added: you copy a template into your own project.

It downloads nothing and stores no data location. The package reads no data; for the one
product a template reads (GRACE-FO Level-1B, `examples/template/kbr_variational.m`) the report
names the source, the files, their format and the folder below a data folder of your
choice. `setup_lsqvce("check", DataPool="E:\DATAPOOL")` also says whether it is there.

To change the path for this MATLAB session only, without writing `pathdef.m`:

```matlab
setup_lsqvce("install", Save=false)    % also setup_lsqvce("uninstall", Save=false)
setup_lsqvce("install", Docs=false)    % without the Help browser index
```

## Run the tests

```matlab
runTest_lsqvce             % the fast tier: what every pull request runs (minutes)
runTest_lsqvce("deep")     % the fast tier, then the benchmarks and the full-size cases
```

`runTest_lsqvce` is the only test entry point. It sets the path itself, restores the path
it found, writes `tests/last_run_all.txt` and errors when the run is not green. The
tests generate their data: no data folder is read.

## Check

```matlab
setup_lsqvce('check')      % version, path entries, doc index, whether lsqvce.fit resolves
```

Then run one example end to end. It takes a few seconds and needs no data of yours:

```matlab
[R, s] = demo_tutorialStreaming();  % prints a report ending in "VERDICT: PASS"
```

If that prints the report, the installation works. The chapter *Tutorials*
(tutorial 3) explains what you just ran.

## Uninstall

```matlab
setup_lsqvce('uninstall')  % removes the two path entries and the Help browser index;
                           % the folder itself is untouched
```

## What is in the folder

| folder / file | content |
|---|---|
| `+lsqvce/` | the package: the user tier (`fit`, `Options`, `Results`, `report`, `solveContributions`, `solveLinkedDays`) and the `engine`, `kernel` and `util` tiers below it |
| `examples/` | runnable examples (chapter *The examples*); start with the three `demo_tutorial*` |
| `template/` | starting points for your own case: `kbr_variational.m` (GRACE-FO Level-1B range-rates and orbits), `gravfire_data.m` (a GRAVFIRE bundle to a task definition), `lsqvce_template.m` |
| `html/` | this Manual, the API reference and one page per public unit |
| `docs/lsqvce_manual.pdf`, `docs/lsqvce_api.pdf`, `docs/lsqvce_theory.pdf` | the three documents as PDF |
| `CHANGELOG.md` | what changed in each version |
| `dev/` | development: tests, documentation sources, the development record |
