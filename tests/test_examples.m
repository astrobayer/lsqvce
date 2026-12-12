function tests = test_examples
%TEST_EXAMPLES  Every script in examples/ runs, once, in isolation.
%   tests = test_examples
%
%   WHY THIS SUITE EXISTS. The postflight cited in every pull request of review
%   R6 ends "examples N/N", and until this round that N came from a harness
%   that lived in a scratch directory and was rebuilt by hand each round: the
%   claim had no authority in the tree, and 8 of the 15 files in examples/ were
%   executed by NOTHING here -- bench_qr_vs_normal, demo_combine, demo_grace,
%   demo_gravfire, demo_lsqvce, demo_messaging, demo_sensors, demo_workflow.
%   A demo nobody runs rots, and R6 spent two rounds proving it: WP-95 found 54
%   confirmed defects in what the examples SAID, and every one of them had
%   survived a green gate.
%
%   WHAT IT ASSERTS, and the two halves are not the same claim:
%     * every example RUNS -- one call each, in its own workspace, figures off;
%     * every example is IN THE TABLE -- a call table nobody updates is worse
%       than no table, so adding examples/demo_new.m without a row FAILS here,
%       naming the file;
%     * no example CLEARS THE SESSION -- no clc, clear, close all (WP-174).
%
%   WHAT IT DOES NOT ASSERT. Nothing about the numbers a demo prints. Those
%   belong to the demo's own guarding test (demo_fit in test_fit, demo_gravity
%   in test_physOracle, demo_priors in test_fit, demo_noisePolicy in
%   test_vcePolicy), where the planted truth is. This suite is a smoke test and
%   says so.
%
%   ISOLATION MATTERS, measured: the first version of this harness ran every
%   example in ONE shared workspace and clobbered itself -- a script's own
%   variables overwrote the loop counter and the run died with "Unrecognized
%   function or variable 'nm'". Each call therefore runs inside its own
%   function (runOne / runScript) and figures are closed between them.
%
%   WARNINGS ARE HEARD (WP-145). runOne silences an example's printed text,
%   not its warnings: ECHOWARNINGS hands them to run_all_lsqvce's capture, so
%   GATEVERDICT rule 7 judges them, and testExampleCaptureReachesTheGate is the
%   probe that proves the path is open on every run.
%
%   See also RUN_ALL_LSQVCE, RUNTEST_LSQVCE, TEST_PHYSORACLE, ECHOWARNINGS
%
%   Created 2026-09-08 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5 -- R6 WP-99: the example harness had lived
%   in a scratch directory all review long (HANDOVER 12.23).
%   Updated 2026-10-17 (CEST, UTC+02:00), WP-144 (A7): demo_gravfire runs on
%   a generated bundle. With assistance from Claude (Anthropic), model Claude
%   Opus 5.5.
%   Updated 2026-10-29 (CET, UTC+01:00), WP-159: the row of demo_tutorial,
%   the Manual's tutorial. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.
%   Updated 2026-11-30 (CET, UTC+01:00), WP-174: no example clears the
%   session (clc, clear, close all). With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.
%   Updated 2026-10-16 (CEST, UTC+02:00), WP-145: the examples' warnings
%   reach the gate, and the suite carries its capture probe. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    pathBefore = path;   % R7-45: a standalone run (run_lsqvce / runtests) leaves the path as found
    tc.addTeardown(@() path(pathBefore));
    here = fileparts(mfilename('fullpath'));
    root = fileparts(here);
    tc.TestData.root  = root;
    tc.TestData.exDir = fullfile(root, 'examples');
    addpath(root);  addpath(tc.TestData.exDir);  addpath(fullfile(root, 'examples', 'template'));
    vis = get(groot, 'DefaultFigureVisible');
    set(groot, 'DefaultFigureVisible', 'off');
    tc.addTeardown(@() set(groot, 'DefaultFigureVisible', vis));
    tc.addTeardown(@() close('all', 'force'));
end

function testEveryExampleIsInTheCallTable(tc)
% categories: contract
    % The half that keeps the other half honest. exampleCalls is a hand-written
    % table because the calls are not uniform -- two examples take required
    % arguments and two are scripts -- so the table can only be trusted if
    % nothing can be added to examples/ without appearing in it.
    onDisk = dir(fullfile(tc.TestData.exDir, '*.m'));
    onDisk = sort({onDisk.name});
    onDisk = cellfun(@(f) f(1:end-2), onDisk, 'UniformOutput', false);
    inTable = sort(exampleCalls(tc.TestData.exDir, 'names'));
    tc.verifyEqual(inTable, onDisk, ...
        sprintf(['examples/ and the call table disagree. Missing from the table: %s. ' ...
                 'In the table but not on disk: %s.'], ...
                 strjoin([setdiff(onDisk, inTable), {'(none)'}], ', '), ...
                 strjoin([setdiff(inTable, onDisk), {'(none)'}], ', ')));
end

function testNoExampleClearsTheSession(tc)
% categories: contract
    % WP-174: four examples ran clc (two also clear, one close all). evalc
    % captures text, not clc, so an interactive runTest_lsqvce wiped its own Command
    % Window halfway, and a user who ran demo_workflow lost their workspace and
    % their figures. Under matlab -batch none of it shows, so CI never saw it.
    % An example leaves the caller's session alone: no statement of these.
    files = dir(fullfile(tc.TestData.exDir, '*.m'));
    % a statement start, the command, then no identifier character and no
    % assignment (home = ... or clearance = ... are variables, not commands)
    pat = ['(^|[;,])\s*(clc|home|clearvars|clear|close\s+all|' ...
           'close\s*\(\s*''all''|close\s*\(\s*"all")(?!\w)(?!\s*=[^=])'];
    bad = {};
    for k = 1:numel(files)
        txt = splitlines(string(fileread(fullfile(files(k).folder, files(k).name))));
        inBlock = false;
        for j = 1:numel(txt)
            ln = strtrim(txt(j));
            if ln == "%{", inBlock = true;  continue, end
            if ln == "%}", inBlock = false; continue, end
            if inBlock || startsWith(ln, "%"), continue, end
            if ~isempty(regexp(ln, pat, 'once'))
                bad{end+1} = sprintf('%s:%d  %s', files(k).name, j, ln); %#ok<AGROW>
            end
        end
    end
    tc.verifyEmpty(bad, sprintf('examples that clear the session: %s', strjoin(bad, ' | ')));
end

function testEveryExampleRuns(tc)
% categories: robustness
    % One call each, every failure collected before any is reported: a run that
    % stops at the first broken demo hides the other fourteen.
    [names, calls] = exampleCalls(tc.TestData.exDir, 'both');
    bad = {};
    for k = 1:numel(names)
        try
            runOne(calls{k});
        catch ME
            bad{end+1} = sprintf('%s (%s: %s)', names{k}, ME.identifier, ...
                                 strrep(ME.message, newline, ' ')); %#ok<AGROW>
        end
        close('all', 'force');
    end
    tc.verifyEmpty(bad, sprintf('examples that failed to run: %s', strjoin(bad, ' | ')));
end

function testExampleCaptureReachesTheGate(tc)
% categories: robustness | tags: diagnostics
    % THE PROBE of this suite's capture (WP-145, A1). A warning raised inside
    % runOne must leave this suite's capture, so gateVerdict requires the one
    % allowed identifier from test_examples as it does from test_ci_gate: if
    % runOne ever swallows warnings again, the gate reports the capture BLIND
    % instead of judging fifteen examples it cannot hear. It must NOT be muted.
    runOne(@() warning('lsqvce:internal:testProbe', ...
        'gate probe: a warning inside an example''s capture reaches the inventory'));
    tc.verifyTrue(true);
end

%==========================================================================
function varargout = exampleCalls(exDir, what)
%EXAMPLECALLS  THE table: one row per file in examples/, with the call that
%   exercises it. Two examples take required arguments and two are scripts, so
%   this cannot be derived from the folder listing -- which is why the census
%   test above refuses to let it drift. Arguments are chosen for SPEED: this
%   suite is a smoke test inside a gate that already takes minutes, so every
%   knob that shortens a run without changing what is exercised is turned down.
    orbit = struct('u', linspace(0, 4*pi, 400).', 'lam0', linspace(0, 0.3, 400).', ...
                   'incl', 89*pi/180, 'r', 1.07);
    % demo_gravfire runs on a GENERATED bundle (FIXTURE_GRAVFIRE_BUNDLE, saved
    % to a temporary file): the whole pipeline on every machine, the same on
    % every tier. (WP-144, A7: it was given a path that cannot exist, so only
    % its no-bundle print ran and examples/template/gravfire_data.m ran nowhere; "" would
    % have been tier-dependent, a real bundle next to the toolbox on one
    % machine and a print on CI. The real bundle never enters the repository.)
    T = { ...
      'bench_qr_vs_normal',      @() bench_qr_vs_normal('u', [10 20], 'n', 2e4, 'nk', 2000); ...
      'demo_combine',            @() demo_combine(); ...
      'demo_fit',                @() demo_fit(); ...
      'demo_grace',              @() demo_grace('verbose', false); ...
      'demo_grace_dataLoader',   @() demo_grace_dataLoader(); ...
      'demo_gravfire',           @() gravfireOnGeneratedBundle(); ...
      'demo_gravity',            @() demo_gravity(); ...
      'demo_gravity_dataLoader', @() demo_gravity_dataLoader(); ...
      'demo_gravity_design',     @() demo_gravity_design(4, orbit); ...
      'demo_lsqvce',             @() runScript('demo_lsqvce'); ...
      'demo_messaging',          @() demo_messaging(); ...
      'demo_noisePolicy',        @() demo_noisePolicy(); ...
      'demo_priors',             @() demo_priors(); ...
      'demo_sensors',            @() demo_sensors(); ...
      'demo_tutorialBatch',      @() demo_tutorialBatch(); ...
      'demo_tutorialMatrix',     @() demo_tutorialMatrix(); ...
      'demo_tutorialStreaming',  @() demo_tutorialStreaming(); ...
      'demo_workflow',           @() runScript('demo_workflow')};
    if strcmp(what, 'names')
        varargout = {sort(T(:, 1).')};
    else
        varargout = {T(:, 1).', T(:, 2).'};
    end
    assert(~isempty(exDir), 'the examples folder must be known');
end

function R = gravfireOnGeneratedBundle()
%GRAVFIREONGENERATEDBUNDLE  demo_gravfire on FIXTURE_GRAVFIRE_BUNDLE, written to
%   a temporary file and removed again (WP-144, A7).
    f = [tempname '.mat'];
    [commonData, myOptions, systemsData] = fixture_gravfire_bundle();
    % the labels off: a labelled group is "scale", which the demo's dry-run
    % single solve holds and says so (lsqvce:fit:priorScaleHeld, WP-150); the
    % label mapping is tested in test_physOracle, where that warning is muted
    commonData.parameter(:, 11) = cellfun(@unlabel, commonData.parameter(:, 11), 'UniformOutput', false);
    systemsData{1}.parameter(:, 11) = cellfun(@unlabel, systemsData{1}.parameter(:, 11), 'UniformOutput', false);
    save(f, 'commonData', 'myOptions', 'systemsData');
    c = onCleanup(@() delete(f));
    % the bundle's numbers are random ("they mean nothing"): its pooled streams
    % are white under no law, which WP-154's poolNotWhite reports -- off here
    w = warning('off', 'lsqvce:adjustVCEjoint:poolNotWhite');
    cw = onCleanup(@() warning(w));
    R = demo_gravfire(f, Verbose=0);
    assert(isa(R, 'lsqvce.Results'), 'demo_gravfire ran the pipeline, not its no-bundle print');
end

function c = unlabel(c)
%UNLABEL  {'Tikhonov', from, sigma, label} -> {'Tikhonov', from, sigma}.
    if iscell(c) && numel(c) >= 4, c = c(1:3); end
end

function runOne(fh)
%RUNONE  One example, silently, in a workspace of its own -- but not deaf.
%   WP-145 (A1): the capture used to be discarded whole, warnings included,
%   so a warning an example raised never reached run_all_lsqvce's inventory
%   (measured: four examples raised one and the gate stayed green). Its
%   printed text is still dropped; its warnings are handed back out.
    capt = evalc('fh()');
    echoWarnings(capt);
end

function runScript(name)
%RUNSCRIPT  A SCRIPT example: it needs a workspace to write its variables into,
%   and this function is it. Sharing one would let a script overwrite the
%   harness's own variables -- measured, it did. No capture of its own: it
%   always runs inside runOne, whose capture already silences it (WP-145).
    eval(name);
end
