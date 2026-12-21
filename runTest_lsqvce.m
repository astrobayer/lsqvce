function runTest_lsqvce(tier, opts)
%RUNTEST_LSQVCE  The ONE test entry point: full suite + coverage + log, or error.
%
%   runTest_lsqvce()            the FAST tier: what every pull request runs
%   runTest_lsqvce("deep")      the DEEP tier: the fast tier, then the deep points
%   runTest_lsqvce(tier, Exit=true)   batch: end MATLAB with status 0 (green) or 1
%
%   The only test entry point of this repository, in its root and named after
%   it as in every astrobayer toolbox (docs/DATA_POOL.md section 5; WP-202:
%   it was tests/ci_gate.m). Called by the CI (`runTest_lsqvce`
%   on the self-hosted Windows runner, tier B) and interactively over the
%   MATLAB MCP bridge / `matlab -batch "runTest_lsqvce"` (tier A), from any
%   folder once setup_lsqvce has run, else from the root. It calls
%   setup_lsqvce("install", Save=false, Docs=false) itself, adds tests and
%   restores the path it found. It reads no data folder: the tests generate
%   their fixtures, so there is no DataPool option. It is
%   the gate the D8 loop protects `main` with - NEVER a bare `runtests`:
%   a bare runtests reports failures but says nothing about coverage, and a
%   suite that fails to LOAD would pass unseen (§0a-2, the 2026-07-19
%   test_util lesson).
%
%   WHAT IT DOES
%     1. Runs RUN_ALL_LSQVCE on the toolbox root (the folder above tests/).
%     2. Under CI (environment variable LSQVCE_CI=1):
%        - runs every registered suite but test_speedBudget (below), the
%          pool suite test_parallel included (R6
%          WP-103: the self-hosted runner is the user's PC and carries the
%          Parallel Computing Toolbox; the hosted-runner skip and its
%          2-worker pool cap are gone, so the CI run IS the full gate on
%          the target platform -- one gate, no postflight debt);
%        - creates figures invisible (MATLAB -batch is display-less; this
%          guards tests that open figures).
%        - skips test_speedBudget (ratio budgets, a benchmark; owner
%          2026-11-14), and the test points of the deep list (WP-173,
%          WP-199), which the deep tier executes (below). A skip is PRINTED by
%          run_all and recorded in the log, never silent.
%     3. Globs tests/test_*.m and hands run + skip + disk + the
%        documented benchmark exclusion (test_speed) + the time the run
%        started (WP-145: the log must be THIS run's) to GATEVERDICT.
%     4. Prints the verdict; on red it ERRORS so the CI job (and any
%        -batch invocation) exits non-zero.
%
%   THE TWO TIERS (WP-173; WP-199, CI_GUIDE D-27 / A.8: the whole pull-request
%   job aims at 5 minutes on A8, 8 the stop; a point's tier follows from what
%   it protects, not from its time)
%     fast   every registered suite but test_speedBudget, and every suite
%            WITHOUT the test points named in the deep list below. The
%            points are taken out by name (function-based suites carry no
%            TestTags); run_all prints and logs them, the verdict counts
%            them against the declared points, and a listed name that no
%            longer exists turns the gate red -- the list cannot go stale.
%     deep   the fast tier first (a red fast tier ends the run), then
%            test_speedBudget, the benchmark test_speed, and the points of
%            the deep list: examples run, full-size and many-seed cases,
%            each with the fast points that represent it in every pull
%            request (no oracle is dropped to save time). Started by the CI
%            workflow's manual run with tier=deep, on A8 where the speed
%            budgets were measured; before every MINOR or MAJOR release.
%            A failure ERRORS.
%
%   INPUT
%     tier  1x1 char/string  "fast" (default) or "deep". Policy lives
%                            here, mechanism in RUN_ALL_LSQVCE: the set of
%                            skips and the deep list are decided in THIS
%                            file only (rule 3).
%     Exit  1x1 logical      name-value, default false. true ends MATLAB when
%                            the run is over: status 0 for a green run, 1 for a
%                            red one or an error (for `matlab -batch`).
%
%   OUTPUT
%     (none)      side effects: console summary, tests/last_run_all.txt
%                 (written by RUN_ALL_LSQVCE, uploaded as the CI artifact),
%                 and an error on red.
%
%   ERRORS
%     runTest_lsqvce:red   the run is not green: >0 failed, >0 incomplete, a suite
%                   failed to load, a test_*.m file on disk was neither run
%                   nor skipped/excluded, a phantom suite ran, the log
%                   was not written by this run, a new warning identifier
%                   was inventoried, a probe suite's capture is blind or
%                   the deep list names a point that does not exist.
%                   The message lists every reason. In the deep tier: a
%                   failed or incomplete point.
%     runTest_lsqvce:badTier          tier is not "fast" or "deep".
%     runTest_lsqvce:staleDeepPoint   (deep tier) the deep list names a point
%                              that its suite does not have.
%
%   EXAMPLE
%     % local postflight, exactly what the CI runs:
%     %   matlab -batch "runTest_lsqvce"
%     runTest_lsqvce();
%     % the deep tier, what the manual CI run with tier=deep executes:
%     %   matlab -batch "runTest_lsqvce('deep', Exit=true)"
%
%   See also RUN_ALL_LSQVCE, GATEVERDICT, SETUP_LSQVCE
%
%   Updated 2026-12-11 (CET, UTC+01:00), WP-202: moved from tests to the
%   root under the repository's name; the deep tier runs the fast tier first;
%   Exit; the setup call (one test entry point per repository, 9.0.0). With
%   assistance from Claude (Anthropic), model Claude Fable 5.2.
%   Updated 2026-12-09 (CET, UTC+01:00), WP-199: the deep tier (renamed from
%   speed) and its list by what a point protects, each row with its kind and
%   its fast representatives (CI_GUIDE D-27 / A.8). With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-11-29 (CET, UTC+01:00), WP-173: the fast and the speed
%   tier; twelve slow test points move to the speed tier (the plan of
%   2026-11-29, D5/D6). With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.
%   Updated 2026-11-14 (CET, UTC+01:00): test_speedBudget skipped in the
%   gate (benchmarks apart from the unit tests, owner decision). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-16 (CEST, UTC+02:00), WP-145: the run's start time goes
%   to GATEVERDICT, so a stale log cannot pass as this run's. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-09-09 (CEST, UTC+02:00), R6 WP-103: the CI skip of
%   test_parallel and the 2-worker pool cap removed -- the self-hosted
%   runner has the PCT (user, 2026-09-09). With assistance from Claude
%   (Anthropic), model Claude Fable 5.1.
%   Created 2026-08-18 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.

arguments
    tier = 'fast'
    opts.Exit (1,1) logical = false
end
    if isempty(tier)
        tier = 'fast';
    end
    if ~((ischar(tier) && isrow(tier)) || (isstring(tier) && isscalar(tier))) ...
            || ~ismember(char(tier), {'fast', 'deep'})
        error('runTest_lsqvce:badTier', 'tier must be "fast" or "deep".');
    end
    tier = char(tier);
    if opts.Exit
        % The status is the run's: any error below, the red verdict included,
        % ends MATLAB with 1 after its report is printed.
        try
            runTest_lsqvce(tier);
        catch ME
            fprintf(2, '%s\n', getReport(ME));
            exit(1);
        end
        exit(0);
    end
    root = fileparts(mfilename('fullpath'));       % toolbox root (WP-202)
    here = fullfile(root, 'tests');         % the suites and the log
    % The path this call found is the path it leaves (L8, WP-69). The setup
    % adds root and examples for this session only and builds no Help index
    % (WP-202); tests is the gate's own.
    pathBefore  = path();
    restorePath = onCleanup(@() path(pathBefore)); %#ok<NASGU>
    evalc('setup_lsqvce("install", Save=false, Docs=false)');
    addpath(here);

    % --- CI policy (the ONE place it is decided) --------------------------
    % R6 WP-103: nothing is skipped and no pool is capped -- the self-hosted
    % runner is the target platform with the PCT, so the CI run and the
    % interactive run judge the SAME suites (the hosted-runner skip of
    % test_parallel lived here 2026-08-18 .. 2026-09-09).
    isCI = strcmp(getenv('LSQVCE_CI'), '1');
    % 2026-11-14 (owner): benchmarks run apart from the unit tests. The
    % ratio budgets of test_speedBudget are SKIPPED here -- visibly, run_all
    % prints and logs the skip -- and run by the deep tier (WP-173, WP-199:
    % the CI workflow's manual run with tier=deep, runTest_lsqvce("deep")). The
    % suite stays registered, so the category matrix (audit check 16)
    % still counts its speed points.
    skip = {'test_speedBudget'};
    % THE DEEP LIST (WP-173; since WP-199 CI_GUIDE D-27 / A.8): test points
    % the fast tier leaves out and the deep tier runs. Chosen by what a point
    % PROTECTS, not by its time. One row per point: the point, its kind (A.8:
    % D1 speed, D2 demos and examples run, D3 the same assertion at full size,
    % D4 statistical breadth, D5 release measurements) and its FAST
    % REPRESENTATIVES -- the fast points that keep its code path and claim in
    % every pull request. A D3 or D4 row names at least one; a representative
    % must be a point of the fast tier. audit_tree.py check 35 holds the list
    % to that (statically), and gateVerdict rule 8 to existing points.
    deepList = { ...
        'test_examples/testEveryExampleRuns', 'D2', { ...
            'test_fit/testDemoFitRuns', 'test_fit/testDemoPriorsIsTheWorkedLayoutExample', ...
            'test_fit/testDemoTutorialBatchIsTheManualsTutorial', ...
            'test_fit/testDemoTutorialMatrixIsTheManualsTutorial', ...
            'test_fit/testDemoTutorialStreamingIsTheManualsTutorial', ...
            'test_physOracle/testDemoGravityRunsEndToEnd', ...
            'test_vcePolicy/testDemoNoisePolicyIsTheWorkedPolicyExample'}; ...
        'test_helpExamples/testEveryHelpExampleRuns', 'D2', {}; ...
        'test_physOracle/testKbrClosedLoopThroughFitOverADay', 'D3', { ...
            'test_physOracle/testKbrClosedLoopThroughFit'}; ...
        'test_fit/testDistributeDaysThroughFitEqualsFused', 'D3', { ...
            'test_parallel/testDistributeDaysEqualsFusedSerial', ...
            'test_fit/testDistributeDaysOptionsReachTheFit'}; ...
        'test_vcePolicy/testRobustLevelOfARedStreamMatchesThePlainRun', 'D4', { ...
            'test_vcePolicy/testRobustLevelOfARedStreamOnFourSeeds'}; ...
        'test_vcePolicy/testRobustKeepsTheVarianceOfARedStreamUnderTruncation', 'D4', { ...
            'test_vcePolicy/testRobustKeepsTheVarianceOfARedStreamOnTwoSeeds', ...
            'test_precision/testDeficitMakesEveryLagConsistent'}; ...
        'test_vcePolicy/testHuberKeepsTheCleanLevel', 'D4', { ...
            'test_precision/testWinsorDeficitMakesEveryLagConsistent', ...
            'test_vcePolicy/testHuberUnderNoiseIsRobust'}};
    deepPoints = deepList(:, 1).';
    if isCI
        set(groot, 'DefaultFigureVisible', 'off');  % -batch is display-less
    end
    % --- run --------------------------------------------------------------
    runStart = datenum(datetime('now'));           % WP-145 (A9): rule 5's reference
    results = run_all_lsqvce(root, [skip, deepPoints]);

    % --- gather the coverage evidence ------------------------------------
    d = [dir(fullfile(here, 'test_*.m')); ...
         dir(fullfile(here, 'tOptions*.m')); ...    % the carried suites (options standard)
         dir(fullfile(here, 'tLogbook.m'))];        % carried (R8, 10.1.0)
    onDisk = cellfun(@(f) f(1:end-2), {d.name}, 'UniformOutput', false);
    excluded = {'test_speed'};      % benchmark, not pass/fail (see the
                                    % note in run_all_lsqvce's suite list).
    logFile = fullfile(here, 'last_run_all.txt');

    % --- judge ------------------------------------------------------------
    v = gateVerdict(results, skip, onDisk, excluded, logFile, runStart);
    fprintf('\nrunTest_lsqvce: %s\n', v.summary);
    if ~v.ok
        error('runTest_lsqvce:red', 'runTest_lsqvce RED:\n  %s', ...
              strjoin(v.reasons, sprintf('\n  ')));
    end
    % --- the deep tier: after a green fast tier (WP-202) -------------------
    if strcmp(tier, 'deep')
        runDeepTier(root, here, [skip, {'test_speed'}], deepPoints);
    end
end


function runDeepTier(root, here, suites, points)
%RUNDEEPTIER  The deep tier: whole benchmark suites + the listed points.
%   A listed point that does not exist ERRORS (the list cannot go stale),
%   and so does any failed or incomplete point.
    addpath(root);
    addpath(fullfile(root, 'examples'));
    addpath(here);
    deepSuite = matlab.unittest.Test.empty;
    for k = 1:numel(suites)
        deepSuite = [deepSuite, testsuite(fullfile(here, [suites{k} '.m']))]; %#ok<AGROW>
    end
    for k = 1:numel(points)
        s = strsplit(points{k}, '/');
        t = testsuite(fullfile(here, [s{1} '.m']));
        t = t(strcmp({t.Name}, points{k}));
        if isempty(t)
            error('runTest_lsqvce:staleDeepPoint', ...
                'deep list names %s, which is not a test point.', points{k});
        end
        deepSuite = [deepSuite, t]; %#ok<AGROW>
    end
    r = run(deepSuite);
    disp(table(r));
    fprintf('\nrunTest_lsqvce deep: %d/%d passed, %d failed, %d incomplete (%.1f s)\n', ...
        sum([r.Passed]), numel(r), sum([r.Failed]), sum([r.Incomplete]), ...
        sum([r.Duration]));
    if any([r.Failed]) || any([r.Incomplete])
        error('runTest_lsqvce:red', 'runTest_lsqvce deep RED: %s', ...
            strjoin({r([r.Failed] | [r.Incomplete]).Name}, ', '));
    end
end
