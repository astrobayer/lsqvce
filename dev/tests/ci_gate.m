function ci_gate(tier)
%CI_GATE  The ONE CI entry point: full suite + coverage + log, or error.
%
%   ci_gate()            the FAST tier: what every pull request runs
%   ci_gate("speed")     the SPEED tier: what a manual dispatch runs
%
%   Called by the CI (`matlab-actions/run-command`: `cd('dev/tests'); ci_gate`
%   on the self-hosted Windows runner, tier B) and interactively over the
%   MATLAB MCP bridge / `matlab -batch` (tier A). It is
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
%          2026-11-14), and the test points of the speed list (WP-173),
%          which the speed tier executes (below). A skip is PRINTED by
%          run_all and recorded in the log, never silent.
%     3. Globs dev/tests/test_*.m and hands run + skip + disk + the
%        documented benchmark exclusion (test_speed) + the time the run
%        started (WP-145: the log must be THIS run's) to GATEVERDICT.
%     4. Prints the verdict; on red it ERRORS so the CI job (and any
%        -batch invocation) exits non-zero.
%
%   THE TWO TIERS (WP-173, plan of 2026-11-29: the pull-request job takes
%   5 minutes or less, speed work runs only when started by hand)
%     fast   every registered suite but test_speedBudget, and every suite
%            WITHOUT the test points named in the speed list below. The
%            points are taken out by name (function-based suites carry no
%            TestTags); run_all prints and logs them, the verdict counts
%            them against the declared points, and a listed name that no
%            longer exists turns the gate red -- the list cannot go stale.
%     speed  test_speedBudget, the benchmark test_speed, and the points of
%            the speed list: the slow oracles and loops, moved, not
%            deleted (no oracle is dropped to save time). Started by the CI
%            workflow's manual run with tier=speed, on A8 where the speed
%            budgets were measured. A failure ERRORS.
%
%   INPUT
%     tier  1x1 char/string  "fast" (default) or "speed". Policy lives
%                            here, mechanism in RUN_ALL_LSQVCE: the set of
%                            skips and the speed list are decided in THIS
%                            file only (rule 3).
%
%   OUTPUT
%     (none)      side effects: console summary, dev/tests/last_run_all.txt
%                 (written by RUN_ALL_LSQVCE, uploaded as the CI artifact),
%                 and an error on red.
%
%   ERRORS
%     ci_gate:red   the run is not green: >0 failed, >0 incomplete, a suite
%                   failed to load, a test_*.m file on disk was neither run
%                   nor skipped/excluded, a phantom suite ran, the log
%                   was not written by this run, a new warning identifier
%                   was inventoried, a probe suite's capture is blind or
%                   the speed list names a point that does not exist.
%                   The message lists every reason. In the speed tier: a
%                   failed or incomplete point.
%     ci_gate:badTier          tier is not "fast" or "speed".
%     ci_gate:staleSpeedPoint  (speed tier) the speed list names a point
%                              that its suite does not have.
%
%   EXAMPLE
%     % local postflight, exactly what the CI runs:
%     %   matlab -batch "cd('dev/tests'); ci_gate"
%     ci_gate();
%     % the speed tier, what the manual CI run with tier=speed executes:
%     %   matlab -batch "cd('dev/tests'); ci_gate('speed')"
%
%   See also RUN_ALL_LSQVCE, GATEVERDICT, LSQVCE_SETUP
%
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

    if nargin < 1 || isempty(tier)
        tier = 'fast';
    end
    if ~((ischar(tier) && isrow(tier)) || (isstring(tier) && isscalar(tier))) ...
            || ~ismember(char(tier), {'fast', 'speed'})
        error('ci_gate:badTier', 'tier must be "fast" or "speed".');
    end
    tier = char(tier);
    here = fileparts(mfilename('fullpath'));       % .../dev/tests (L8, WP-69)
    root = fileparts(fileparts(here));             % toolbox root
    % L8 (WP-69): temporary path, restored when the gate returns -- the CI
    % invocation is `cd('dev/tests'); ci_gate`, no lsqvce_setup involved.
    pathBefore  = path();
    restorePath = onCleanup(@() path(pathBefore)); %#ok<NASGU>

    % --- CI policy (the ONE place it is decided) --------------------------
    % R6 WP-103: nothing is skipped and no pool is capped -- the self-hosted
    % runner is the target platform with the PCT, so the CI run and the
    % interactive run judge the SAME suites (the hosted-runner skip of
    % test_parallel lived here 2026-08-18 .. 2026-09-09).
    isCI = strcmp(getenv('LSQVCE_CI'), '1');
    % 2026-11-14 (owner): benchmarks run apart from the unit tests. The
    % ratio budgets of test_speedBudget are SKIPPED here -- visibly, run_all
    % prints and logs the skip -- and run by the speed tier (WP-173: the CI
    % workflow's manual run with tier=speed, ci_gate("speed")). The
    % suite stays registered, so the category matrix (audit check 16)
    % still counts its speed points.
    skip = {'test_speedBudget'};
    % WP-173 (plan of 2026-11-29): the SPEED LIST -- test points the fast
    % tier leaves out and the speed tier runs. Chosen by measured time
    % (local timed run of 2026-11-29, 224 s of the 431 s of the 14 largest
    % suites); every suite listed keeps fast points for the same units.
    speedPoints = { ...
        'test_vcePolicy/testPriorActivationAndGroupPattern', ...
        'test_physOracle/testKbrClosedLoopThroughFit', ...
        'test_vcePolicy/testRobustLevelOfARedStreamMatchesThePlainRun', ...
        'test_vcePolicy/testLatePriorBeyondTheLastPassIsReported', ...
        'test_vcePolicy/testPriorScaleReachesTheHelmertFixedPoint', ...
        'test_fit/testDistributeDaysThroughFitEqualsFused', ...
        'test_vcePolicy/testRobustKeepsTheVarianceOfARedStreamUnderTruncation', ...
        'test_fit/testArmaAndPsdLawsAgreeNoWorseUnderIrls', ...
        'test_fit/testWhitenerReachesADeclaredPsdLaw', ...
        'test_vcePolicy/testDemoNoisePolicyIsTheWorkedPolicyExample', ...
        'test_vcePolicy/testRobustPassInsideTheJointLoopRecoversTheLawUnderOutliers', ...
        'test_vcePolicy/testOnPassFiresEveryPassWithTheContext'};
    if isCI
        set(groot, 'DefaultFigureVisible', 'off');  % -batch is display-less
    end
    if strcmp(tier, 'speed')
        runSpeedTier(root, here, [skip, {'test_speed'}], speedPoints);
        return
    end

    % --- run --------------------------------------------------------------
    runStart = datenum(datetime('now'));           % WP-145 (A9): rule 5's reference
    results = run_all_lsqvce(root, [skip, speedPoints]);

    % --- gather the coverage evidence ------------------------------------
    d = dir(fullfile(here, 'test_*.m'));
    onDisk = cellfun(@(f) f(1:end-2), {d.name}, 'UniformOutput', false);
    excluded = {'test_speed'};      % benchmark, not pass/fail (see the
                                    % note in run_all_lsqvce's suite list).
    logFile = fullfile(here, 'last_run_all.txt');

    % --- judge ------------------------------------------------------------
    v = gateVerdict(results, skip, onDisk, excluded, logFile, runStart);
    fprintf('\nci_gate: %s\n', v.summary);
    if ~v.ok
        error('ci_gate:red', 'ci_gate RED:\n  %s', ...
              strjoin(v.reasons, sprintf('\n  ')));
    end
end


function runSpeedTier(root, here, suites, points)
%RUNSPEEDTIER  The speed tier: whole benchmark suites + the listed points.
%   A listed point that does not exist ERRORS (the list cannot go stale),
%   and so does any failed or incomplete point.
    addpath(root);
    addpath(fullfile(root, 'examples'));
    addpath(here);
    speedSuite = matlab.unittest.Test.empty;
    for k = 1:numel(suites)
        speedSuite = [speedSuite, testsuite(fullfile(here, [suites{k} '.m']))]; %#ok<AGROW>
    end
    for k = 1:numel(points)
        s = strsplit(points{k}, '/');
        t = testsuite(fullfile(here, [s{1} '.m']));
        t = t(strcmp({t.Name}, points{k}));
        if isempty(t)
            error('ci_gate:staleSpeedPoint', ...
                'speed list names %s, which is not a test point.', points{k});
        end
        speedSuite = [speedSuite, t]; %#ok<AGROW>
    end
    r = run(speedSuite);
    disp(table(r));
    fprintf('\nci_gate speed: %d/%d passed, %d failed, %d incomplete (%.1f s)\n', ...
        sum([r.Passed]), numel(r), sum([r.Failed]), sum([r.Incomplete]), ...
        sum([r.Duration]));
    if any([r.Failed]) || any([r.Incomplete])
        error('ci_gate:red', 'ci_gate speed RED: %s', ...
            strjoin({r([r.Failed] | [r.Incomplete]).Name}, ', '));
    end
end
