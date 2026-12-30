function results = run_all_lsqvce(root, skip)
%RUN_ALL_LSQVCE  Run every lsqvce test suite file-by-file and print a summary.
%   results = run_all_lsqvce()          uses the folder this file lives in
%   results = run_all_lsqvce(root)      root is the toolbox root (contains +lsqvce)
%   results = run_all_lsqvce(root, skip)  additionally skips the named suites
%                                         and test points
%
%   WHY FILE-BY-FILE, NOT runtests('tests','IncludeSubfolders',true)
%     Each accum test file defines a local helper makeCfg(); running the whole
%     tree in one runtests call is fine, but running file-by-file keeps every
%     invocation short enough to finish under a 4-minute MCP timeout and makes a
%     hang attributable to a single file. It also isolates the parallel suites,
%     which spin up a pool.
%
%   INPUT
%     root  1x1 char/string  toolbox root (contains +lsqvce). Default: the
%                            parent of the folder this file lives in.
%     skip  1xS cell/string  suite names (file names WITHOUT extension, e.g.
%                            'test_parallel') to SKIP. Skipped suites are
%                            printed in the summary AND recorded in the log
%                            file, so a skip is always visible, never silent.
%                            Default: {} (skip nothing). The POLICY of what
%                            to skip and when lives in RUNTEST_LSQVCE (one place per
%                            decision); this argument is only the mechanism.
%                            An entry 'suite/point' (WP-173) leaves ONE test
%                            point of a suite that otherwise runs to the
%                            deep tier. The count is recorded per suite
%                            (.tiered), an entry that names no point of the
%                            suite is recorded too (.tierStale), and the
%                            log's headline says how many points were left
%                            out. The suite of such an entry must be
%                            registered (run_all_lsqvce:badSkip otherwise).
%
%   OUTPUT
%     results  1xF struct  one row per suite file with fields
%              .name    char     the test file (no extension)
%              .passed  1x1      number of passing test points
%              .total   1x1      total test points
%              .failed  1x1      number of failing test points
%              .incomplete 1x1   number that did not complete
%              .secs    1x1      wall-clock seconds for that suite. Compare
%                                these between runs: a test that quietly starts
%                                running a full VCE loop costs seconds and shows
%                                up NOWHERE in a pass count.
%              .declared 1x1     test points DECLARED in the file (static
%                                count, DECLAREDPOINTS). GATEVERDICT reds on
%                                declared ~= total: a suite that runs fewer
%                                points than it declares is hiding tests
%                                (WP-47; NaN for a suite that failed to load).
%              .tiered   1x1     test points left to the deep tier (the
%                                'suite/point' entries of skip; WP-173).
%                                GATEVERDICT compares declared with
%                                total + tiered.
%              .tierStale 1xQ cell 'suite/point' entries of skip that name
%                                no point of this suite (GATEVERDICT reds).
%              .warnIds  1xW cell warning identifiers seen in this suite's
%                                capture ('<unidentified>' for a warning
%                                without one). GATEVERDICT allows exactly
%                                lsqvce:internal:testProbe (WP-47; warnings
%                                raised on parallel workers may not reach
%                                the capture -- known limitation).
%
%   PER-POINT DURATIONS (WP-199): the log lists every test point's duration,
%   slowest first, and the console prints the slowest ten -- the evidence the
%   tier inventory of CI_GUIDE D-27 rests on.
%
%   `run_lsqvce('all')` delegates here, so it is the same run under a different
%   name -- one gate, one implementation. Use RUN_LSQVCE for a single suite or a
%   name pattern while iterating.
%
%   ERRORS
%     run_all_lsqvce:noToolbox   root does not contain a +lsqvce package.
%     run_all_lsqvce:badSkip     skip is not a cell array of char / string
%                                array of suite names, or a 'suite/point'
%                                entry names a suite that is not registered.
%
%   See also RUN_LSQVCE, RUNTEST_LSQVCE
%
%   Created 2026-07-16 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
%   model Claude Opus 4.8.
%   Updated 2026-12-09 (CET, UTC+01:00), WP-199: every test point's duration
%   in the log, the slowest ten on the console (CI_GUIDE D-27). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-11-29 (CET, UTC+01:00), WP-173: 'suite/point' entries of
%   skip leave single test points to the deep tier, counted (.tiered) and
%   checked for existence (.tierStale). With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-16 (CEST, UTC+02:00), WP-145: a log that cannot be
%   written is reported, not skipped in silence (RUNTEST_LSQVCE reds on it). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-09-20 (CEST, UTC+02:00), R6 WP-109: a failing suite NAMES
%   its points on the console and a warning is printed with its MESSAGE, not
%   only into last_run_all.txt. The artifact is not always reachable, and
%   "1 fail" with no name is a verdict that cannot answer the question it
%   was run to answer. Attribution of a warning to its POINT was tried and
%   does not work -- runtests prints one "Running <suite>" and a dot per
%   point, so there is no per-point marker to attribute to; the message's
%   own numbers identify the call instead. With assistance from Claude
%   (Anthropic), model Claude Opus 5.
%   Updated 2026-08-20 (CEST, UTC+02:00), WP-47: declared-vs-executed per
%   suite (adopted external handover 2.6.4) and the warning inventory by
%   identifier (2.5). With assistance from Claude (Anthropic), model
%   Claude Fable 5.
%   Updated 2026-08-18 (CEST, UTC+02:00): added the `skip` argument (WP-30;
%   the CI gate skips pool suites on runners without PCT — visibly, in the
%   summary and the log). With assistance from Claude (Anthropic), model
%   Claude Fable 5.
    if nargin < 1 || isempty(root)
        here = fileparts(mfilename('fullpath'));   % .../dev/tests (L8, WP-69)
        root = fileparts(here);         % toolbox root
    end
    if nargin < 2 || isempty(skip)
        skip = {};
    end
    if isstring(skip), skip = cellstr(skip); end
    if ~iscellstr(skip)                                        %#ok<ISCLSTR>
        error('run_all_lsqvce:badSkip', ...
            'skip must be a cell array of char or a string array of suite names.');
    end
    if exist(fullfile(root, '+lsqvce'), 'dir') ~= 7
        error('run_all_lsqvce:noToolbox', ...
            '%s does not contain a +lsqvce package.', root);
    end
    % L8 (WP-69): the path is TEMPORARY -- captured here, restored when this
    % function returns (also on error/Ctrl-C). Tests never rely on
    % setup_lsqvce, and they leave the session's path exactly as found.
    pathBefore   = path();
    restorePath  = onCleanup(@() path(pathBefore));            %#ok<NASGU>
    addpath(root);                                 % the +lsqvce package
    addpath(fullfile(root, 'examples'));           % demo loaders / fixtures
    addpath(fullfile(root, 'tests'));       % the suites themselves

    suites = { ...
        fullfile(root, 'tests','test_lsqvce.m'), ...
        fullfile(root, 'tests','test_lsqvce_ext.m'), ...
        fullfile(root, 'tests','test_lsqvce_opts.m'), ...
        fullfile(root, 'tests','test_options.m'), ...
        fullfile(root, 'tests','test_fit.m'), ...
        fullfile(root, 'tests','test_util.m'), ...
        fullfile(root, 'tests','test_traceEstimate.m'), ...
        fullfile(root, 'tests','test_ellmer.m'), ...
        fullfile(root, 'tests','test_lsqAccum.m'), ...
        fullfile(root, 'tests','test_vceMath.m'), ...
        fullfile(root, 'tests','test_parallel.m'), ...
        fullfile(root, 'tests','test_vceFunction.m'), ...
        fullfile(root, 'tests','test_signalCore.m'), ...
        fullfile(root, 'tests','test_streamUtils.m'), ...
        fullfile(root, 'tests','test_precision.m'), ...
        fullfile(root, 'tests','test_reliability.m'), ...
        fullfile(root, 'tests','test_adjustBlock.m'), ...
        fullfile(root, 'tests','test_contribution.m'), ...
        fullfile(root, 'tests','test_linkedDays.m'), ...
        fullfile(root, 'tests','test_ci_gate.m'), ...
        fullfile(root, 'tests','test_physOracle.m'), ...
        fullfile(root, 'tests','test_instruments.m'), ...
        fullfile(root, 'tests','test_errorDoctrine.m'), ...
        fullfile(root, 'tests','test_vcePolicy.m'), ...
        fullfile(root, 'tests','test_metamorphic.m'), ...
        fullfile(root, 'tests','test_speedBudget.m'), ...
        fullfile(root, 'tests','test_examples.m'), ...
        fullfile(root, 'tests','test_taskDefinition.m'), ...  % WP-160
        fullfile(root, 'tests','test_helpExamples.m'), ...    % WP-189
        fullfile(root, 'tests','test_optionSet.m'), ...       % the options standard
        fullfile(root, 'tests','tOptionsEngine.m'), ...       % carried (options standard)
        fullfile(root, 'tests','tOptionsConformance.m'), ...  % carried (options standard)
        fullfile(root, 'tests','tLogbook.m') };               % carried (R8, 10.1.0)
    % Note: test_speed.m is a benchmark, not a pass/fail suite; run it manually.

    % WP-173: 'suite/point' entries leave single points to the deep tier.
    isPoint = contains(skip, '/');
    skipPts = skip(isPoint);
    skip    = skip(~isPoint);
    ptSuite = regexprep(skipPts, '/.*$', '');
    [~, regNames] = cellfun(@fileparts, suites, 'UniformOutput', false);
    unknown = setdiff(ptSuite, regNames);
    if ~isempty(unknown)
        error('run_all_lsqvce:badSkip', ...
            'skip names points of unregistered suite(s): %s.', ...
            strjoin(unknown, ', '));
    end
    results = struct('name', {}, 'passed', {}, 'total', {}, ...
                     'failed', {}, 'incomplete', {}, 'secs', {}, ...
                     'declared', {}, 'tiered', {}, 'tierStale', {}, ...
                     'warnIds', {});
    % WP-47: warnings carry their identifier in the capture, so the
    % inventory below can be counted by id (external handover 2.5).
    verbPrev = warning('query', 'verbose');
    warning('on', 'verbose');
    restoreVerb = onCleanup(@() warning(verbPrev.state, 'verbose'));
    grandP = 0; grandT = 0; grandF = 0;
    % A file that does not LOAD is the worst outcome there is: it hides an
    % unknown number of tests. It used to be printed and then dropped, so
    % the headline still read '0 failed' while 41 tests never ran (a
    % duplicated function name in test_util, 2026-07-19). Counted now.
    loadErrors = {};
    capture = {};
    skipped = {};
    % WP-199 (CI_GUIDE D-27): every test point's duration, for the tier
    % inventory -- which points cost the fast tier its time. Written to the
    % log, slowest first; the console prints the slowest ten.
    ptNames = {};
    ptSecs  = zeros(1, 0);
    for i = 1:numel(suites)
        f = suites{i};
        [~, nm] = fileparts(f);
        if ismember(nm, skip)
            % A skip is a DECISION, so it is printed like a result line and
            % written to the log below - a suite that silently vanishes is
            % the same failure class as one that fails to load (§0a-2).
            fprintf('  %-20s : SKIPPED (requested via the skip argument)\n', nm);
            skipped{end+1} = nm;                               %#ok<AGROW>
            continue
        end
        if exist(f, 'file') ~= 2
            fprintf('  %-20s : MISSING (%s)\n', nm, f);
            continue
        end
        try
            % Capture the console output so warnings and failure diagnostics
            % land in the log file rather than scrolling past. The summary
            % printed below is unaffected.
            dcl = declaredPoints(f);        % WP-47: static count, pre-run
            myPts = skipPts(strcmp(ptSuite, nm));
            tiered = 0;
            stale = {};
            tSuite = tic;
            if isempty(myPts)
                capt = evalc('r = runtests(f);');
            else
                % WP-173: the suite without its deep-tier points
                ts = testsuite(f);
                stale = reshape(setdiff(myPts, {ts.Name}), 1, []);
                drop = ismember({ts.Name}, myPts);
                tiered = sum(drop);
                ts = ts(~drop);
                capt = evalc('r = run(ts);');
            end
            secs = toc(tSuite);
            ptNames = [ptNames, {r.Name}];                     %#ok<AGROW>
            ptSecs  = [ptSecs, [r.Duration]];                  %#ok<AGROW>
            capture{end+1} = sprintf('\n===== %s =====\n%s', nm, capt); %#ok<AGROW>
            p = sum([r.Passed]); t = numel(r);
            fl = sum([r.Failed]); ic = sum([r.Incomplete]);
            % WP-47 warning inventory: with 'verbose' on, every displayed
            % warning carries a 'warning off <id>' hint line; collect the
            % ids, and count a Warning line WITHOUT an id as the pseudo-id
            % '<unidentified>' so it can never hide. (Known limitation:
            % warnings raised ON parallel workers may not reach this
            % capture -- recorded in HANDOVER 10.8.)
            wid = regexp(capt, 'warning\s*\(?''?off''?,?\s*''?([A-Za-z]\w*(?::\w+)+)', 'tokens');
            wid = cellfun(@(c) c{1}, wid, 'UniformOutput', false);
            nWarnLines = numel(regexp(capt, '(?m)^\s*(\[\x08)?Warning:', 'start'));
            if nWarnLines > numel(wid)
                wid(end+1 : nWarnLines) = {'<unidentified>'};
            end
            wid = unique(wid);
        catch ME
            fprintf('  %-20s : LOAD ERROR %s   <-- NOTHING IN THIS FILE RAN\n', ...
                    nm, ME.message);
            loadErrors{end+1} = sprintf('%s: %s', nm, ME.message); %#ok<AGROW>
            results(end+1) = struct('name',nm,'passed',0,'total',NaN, ...
                                    'failed',NaN,'incomplete',NaN,'secs',NaN, ...
                                    'declared',NaN,'tiered',0, ...
                                    'tierStale',{{}},'warnIds',{{}}); %#ok<AGROW>
            capture{end+1} = sprintf(['\n===== %s =====\nLOAD ERROR: %s\n' ...
                'NOTHING IN THIS FILE RAN. The pass counts below EXCLUDE it, ' ...
                'so a green total here does not mean the suite is green.\n'], ...
                nm, ME.message); %#ok<AGROW>
            continue
        end
        results(end+1) = struct('name',nm,'passed',p,'total',t, ...
                                'failed',fl,'incomplete',ic,'secs',secs, ...
                                'declared',dcl,'tiered',tiered, ...
                                'tierStale',{stale},'warnIds',{wid}); %#ok<AGROW>
        grandP = grandP + p; grandT = grandT + t; grandF = grandF + fl;
        flag = '';
        if fl > 0 || ic > 0, flag = '   <-- CHECK'; end
        if tiered > 0
            flag = sprintf('%s   (+%d in the deep tier)', flag, tiered);
        end
        if dcl ~= t + tiered
            % WP-47 (2.6.4): a suite that EXECUTES fewer points than it
            % DECLARES is hiding tests -- flagged here, red in gateVerdict.
            flag = sprintf('   <-- DECLARED %d, RAN %d, DEEP TIER %d', ...
                           dcl, t, tiered);
        end
        if ~isempty(stale)
            flag = sprintf('%s   <-- NO SUCH POINT: %s', flag, strjoin(stale, ', '));
        end
        fprintf('  %-20s : %3d/%-3d pass, %d fail, %d incomplete  %6.1fs%s\n', ...
                nm, p, t, fl, ic, secs, flag);
        % R6 WP-109: NAME what broke, on the CONSOLE. The names were already
        % in hand -- r.Name and wid -- and went only into last_run_all.txt,
        % the uploaded artifact. A reader who cannot fetch that artifact (an
        % egress policy, an expired link, a runner that died before the
        % upload) sees "1 fail" and cannot tell WHICH claim broke. That is
        % the granularity defect WP-108 met one level down, where three
        % verifications in one test point could only report "1 failed": a
        % verdict has to be reportable at the granularity of the question.
        % Nothing is printed on a green suite, so a clean run reads as before.
        if fl > 0
            fprintf('       FAILED     : %s\n', strjoin({r([r.Failed]).Name}, ', '));
        end
        if ic > 0
            fprintf('       INCOMPLETE : %s\n', strjoin({r([r.Incomplete]).Name}, ', '));
        end
        foreignW = setdiff(wid, {'lsqvce:internal:testProbe'});
        if ~isempty(foreignW)
            % attributed to the point that raised it: gateVerdict refuses ANY
            % foreign identifier, so the next question is always "raised where?"
            fprintf('       WARNED     : %s\n', strjoin(foreignW, ', '));
            % R7 WP-116: iterate a ROW -- warningLines can return an empty
            % column cell, whose one column made wl{1} index past the end and
            % crashed the runner before it wrote its log (CI on a55f6f4)
            for wl = reshape(warningLines(capt), 1, [])
                fprintf('                  >> %s\n', wl{1});
            end
        end
    end

    % WALL CLOCK. Recorded because a slowdown is otherwise unattributable: a
    % test that quietly starts running a full VCE loop costs seconds and shows up
    % nowhere in a pass count. Compare the per-suite seconds between runs.
    totalSecs = sum([results.secs], 'omitnan');
    fprintf('\n==== GRAND TOTAL : %d / %d passed, %d failed  (%.1fs) ====\n', ...
            grandP, grandT, grandF, totalSecs);
    allW = unique([results.warnIds]);
    if isempty(allW)
        fprintf('==== WARNING INVENTORY : (empty) ====\n');
    else
        fprintf('==== WARNING INVENTORY : %s ====\n', strjoin(allW, ', '));
    end
    if ~isempty(skipped)
        fprintf('==== %d SUITE(S) SKIPPED ON REQUEST: %s ====\n', ...
                numel(skipped), strjoin(skipped, ', '));
    end
    nTiered = sum([results.tiered]);
    if nTiered > 0
        fprintf('==== %d TEST POINT(S) LEFT TO THE DEEP TIER ====\n', nTiered);
    end
    [ptSecs, order] = sort(ptSecs, 'descend');
    ptNames = ptNames(order);
    if ~isempty(ptSecs)
        fprintf('==== SLOWEST TEST POINTS (of %d, %.1f s in points) ====\n', ...
                numel(ptSecs), sum(ptSecs));
        for i = 1:min(10, numel(ptSecs))
            fprintf('  %7.2f s  %s\n', ptSecs(i), ptNames{i});
        end
    end
    if ~isempty(loadErrors)
        fprintf(['==== %d FILE(S) FAILED TO LOAD - THE TOTAL ABOVE IS ' ...
                 'INCOMPLETE ====\n'], numel(loadErrors));
        for i = 1:numel(loadErrors)
            fprintf('       %s\n', loadErrors{i});
        end
    end

    % Full log, same convention as RUN_LSQVCE, so a run can be inspected or
    % shared verbatim afterwards instead of scrolling the command window.
    logFile = fullfile(fileparts(mfilename('fullpath')), 'last_run_all.txt');
    fid = fopen(logFile, 'w');
    if fid > 0
        c = onCleanup(@() fclose(fid));
        fprintf(fid, '=== run_all_lsqvce log ===\n');
        fprintf(fid, 'when   : %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS')); %#ok<TNOW1,DATST>
        fprintf(fid, 'total  : %.1f s wall clock\n', totalSecs);
        fprintf(fid, 'result : %d / %d passed, %d failed\n', ...
                grandP, grandT, grandF);
        if ~isempty(skipped)
            % On the HEADLINE, same reason as the load errors: the first
            % line anyone reads must say the run was not the full set.
            fprintf(fid, 'result : %d SUITE(S) SKIPPED ON REQUEST: %s\n', ...
                    numel(skipped), strjoin(skipped, ', '));
        end
        if nTiered > 0
            fprintf(fid, 'result : %d TEST POINT(S) LEFT TO THE DEEP TIER: %s\n', ...
                    nTiered, strjoin(skipPts, ', '));
        end
        if isempty(loadErrors)
            fprintf(fid, '\n');
        else
            % Said on the HEADLINE, because that is the line anyone reads first.
            fprintf(fid, ['result : %d FILE(S) FAILED TO LOAD - the count ' ...
                          'above EXCLUDES them\n'], numel(loadErrors));
            for i = 1:numel(loadErrors)
                fprintf(fid, '         %s\n', loadErrors{i});
            end
            fprintf(fid, '\n');
        end
        if isempty(allW)
            fprintf(fid, 'warning inventory : (empty)\n\n');
        else
            fprintf(fid, 'warning inventory : %s\n\n', strjoin(allW, ', '));
        end
        for i = 1:numel(results)
            fprintf(fid, ['  %-20s : %3d/%-3d pass, %d fail, %d incomplete' ...
                    '  %6.1fs  declared %d, deep tier %d\n'], ...
                    results(i).name, results(i).passed, results(i).total, ...
                    results(i).failed, results(i).incomplete, ...
                    results(i).secs, results(i).declared, results(i).tiered);
        end
        fprintf(fid, '\nper-point durations (WP-199, CI_GUIDE D-27), slowest first:\n');
        for i = 1:numel(ptSecs)
            fprintf(fid, '  %8.3f s  %s\n', ptSecs(i), ptNames{i});
        end
        for i = 1:numel(capture)
            fprintf(fid, '%s', capture{i});
        end
        fprintf('full log: %s\n', logFile);
    else
        % WP-145 (A9): said, not skipped in silence -- the log on disk is
        % then an OLDER run's, and RUNTEST_LSQVCE's rule 5 reds on its date
        fprintf(2, 'full log NOT written: cannot open %s (read-only or held open?)\n', logFile);
    end
end


function msgs = warningLines(capt)
%WARNINGLINES  The Warning messages of a captured suite run, one per cell.
%   Attribution, WP-109 round 2. The first attempt named the POINT, using the
%   "Running <suite>/<point>" marker the capture was assumed to carry; it does
%   not -- runtests prints "Running <suite>" once and a dot per point, so the
%   marker resolved to the suite and named nothing. The message itself does
%   better: lsqvce warnings carry their numbers (residuals prints both sigma0
%   routes and the relative difference), and those identify the call that
%   raised it. Reported only; it never changes a verdict.
    msgs = {};
    lines = strsplit(capt, newline);
    for i = 1:numel(lines)
        if ~isempty(regexp(lines{i}, '^\s*(\[\x08)?Warning:', 'once'))
            txt = strtrim(lines{i});
            for j = i+1 : min(i+3, numel(lines))     % MATLAB wraps the message
                nxt = strtrim(lines{j});
                if isempty(nxt) || ~isempty(regexp(nxt, '^(\[\x08)?(Warning|Running|Done)', 'once'))
                    break
                end
                txt = [txt ' ' nxt]; %#ok<AGROW>
            end
            if numel(txt) > 300, txt = [txt(1:300) ' ...']; end
            msgs{end+1} = txt; %#ok<AGROW>
        end
    end
    msgs = unique(msgs);
    if numel(msgs) > 4, msgs = msgs(1:4); end
end
