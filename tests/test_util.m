function tests = test_util
%TEST_UTIL  Direct tests for the internal helpers lsqvce.util.getfielddef and
%   lsqvce.util.mergeStruct. Both had ~10 internal callers but no assertion on
%   their own behaviour (roadmap item 2). Mirrored first in
%   validation/v8verify.py.
%
%   Run:
%     results = runtests('tests/test_util');  disp(table(results))
%
%   See also LSQVCE.UTIL.GETFIELDDEF, LSQVCE.UTIL.MERGESTRUCT
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-022; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-09 (CET, UTC+01:00), WP-199: the setup tests stub
%   builddocsearchdb and count its calls (CI_GUIDE D-27). With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
    tests = functiontests(localfunctions);
end

%% ================================================= getfielddef
function testGetFieldPresent(tc)
% categories: contract
    s = struct('arOrder', 30, 'type', 'psd');
    tc.verifyEqual(lsqvce.util.getfielddef(s, 'arOrder', 99), 30);
end

function testGetFieldMissingReturnsDefault(tc)
% categories: contract
    s = struct('arOrder', 30);
    tc.verifyEqual(lsqvce.util.getfielddef(s, 'nope', 99), 99);
end

function testGetFieldEmptyIsAbsent(tc)
% categories: robustness
% The distinction the function exists to make: an empty field means "use the
% default", NOT "use []". This is why 'BatchOverlap',[] selects the safe
% default overlap instead of zero (zero overlap silently destroys accuracy).
    s = struct('BatchOverlap', []);
    tc.verifyEqual(lsqvce.util.getfielddef(s, 'BatchOverlap', 7), 7);
end

function testGetFieldNonStruct(tc)
% categories: contract
    tc.verifyEqual(lsqvce.util.getfielddef([], 'x', 5), 5);
    tc.verifyEqual(lsqvce.util.getfielddef('not a struct', 'x', 5), 5);
end

function testGetFieldNonScalarStructUsesDefault(tc)
% categories: contract
    s(1).x = 1; s(2).x = 2;                 % 1x2 struct array -> not scalar
    tc.verifyEqual(lsqvce.util.getfielddef(s, 'x', 42), 42);
end

%% ================================================= mergeStruct
function testMergeOverrides(tc)
% categories: contract
    a = struct('type', 'psd', 'arOrder', 30);
    b = struct('arOrder', 60);
    c = lsqvce.util.mergeStruct(a, b);
    tc.verifyEqual(c.arOrder, 60);          % overridden
    tc.verifyEqual(c.type, 'psd');          % kept
end

function testMergeAddsNewField(tc)
% categories: contract
    a = struct('type', 'psd');
    c = lsqvce.util.mergeStruct(a, struct('sigma', 2.5));
    tc.verifyEqual(c.type, 'psd');
    tc.verifyEqual(c.sigma, 2.5);
end

function testMergeEmptyOverlayIsNoOp(tc)
% categories: robustness
    a = struct('type', 'psd', 'arOrder', 30);
    tc.verifyEqual(lsqvce.util.mergeStruct(a, struct()), a);
    tc.verifyEqual(lsqvce.util.mergeStruct(a, []), a);
end

function testMergeNonStructBase(tc)
% categories: contract
    b = struct('x', 1);
    tc.verifyEqual(lsqvce.util.mergeStruct([], b), b);
end

function testMergeCovOverridePattern(tc)
% categories: contract
% The real use: overlay a runtime covariance override onto a static spec.
    covStatic = struct('type', 'diag', 'sigma', 1.0);
    covRun    = struct('sigma', 2.5);
    cm = lsqvce.util.mergeStruct(covStatic, covRun);
    tc.verifyEqual(cm.type, 'diag');
    tc.verifyEqual(cm.sigma, 2.5);
end

%% ================================================= lsqvce.util.log
function testLogDefaultsAreOneAndTrue(tc)
% categories: contract
    lsqvce.util.log.reset();
    [fid, screen] = lsqvce.util.log.get();
    tc.verifyEqual(fid, 1);
    tc.verifyTrue(screen);
end

function testLogMsgWritesToFile(tc)
% categories: contract
    % msg must write to 'fid'; with a file fid and screen=false, the text lands
    % in the file and NOT on screen.
    f = [tempname, '.log'];
    fid = fopen(f, 'w');
    c1 = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.set('FileID', fid, 'ShowOnScreen', false);
    lsqvce.util.log.msg('hello %d\n', 42);
    lsqvce.util.log.reset();
    fclose(fid);
    txt = fileread(f);
    tc.verifyTrue(contains(txt, 'hello 42'));
end

function testLogWarnRaisesAndMirrors(tc)
% categories: contract
    % warn must raise a real MATLAB warning (catchable) AND mirror to the file.
    f = [tempname, '.log'];
    fid = fopen(f, 'w');
    c1 = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.set('FileID', fid, 'ShowOnScreen', false);
    ws = warning('off', 'lsqvce:test:logwarn');
    c2 = onCleanup(@() warning(ws));
    lastwarn('');
    lsqvce.util.log.warn('lsqvce:test:logwarn', 'bad value %g', 3.5);
    [~, id] = lastwarn();
    lsqvce.util.log.reset();
    fclose(fid);
    tc.verifyEqual(id, 'lsqvce:test:logwarn');   % real warning was raised
    txt = fileread(f);
    tc.verifyTrue(contains(txt, 'bad value 3.5')); % and mirrored to the log file
end

function testLogSetPartial(tc)
% categories: contract
    lsqvce.util.log.reset();
    lsqvce.util.log.set('ShowOnScreen', false);        % set only one field
    [fid, screen] = lsqvce.util.log.get();
    tc.verifyEqual(fid, 1);                       % fid untouched
    tc.verifyFalse(screen);
    lsqvce.util.log.reset();
end

function testLogStartParallelSafeWithoutPool(tc)
% categories: contract, robustness
    % startParallel must be a safe no-op when the PCT / a pool is unavailable:
    % it returns [] and does NOT disturb the (fid, screen) state. With a pool it
    % returns a DataQueue; either way stopParallel must clean up without error.
    lsqvce.util.log.reset();
    q = lsqvce.util.log.startParallel();
    hasPar = ~isempty(ver('parallel')) && ...
             exist('parallel.pool.DataQueue', 'class') == 8;
    if hasPar
        % A queue may or may not be created depending on whether a pool opens;
        % if one was created it must be the right type.
        if ~isempty(q)
            tc.verifyClass(q, 'parallel.pool.DataQueue');
        end
    else
        tc.verifyEmpty(q, 'no PCT -> startParallel must return []');
    end
    [fid, screen] = lsqvce.util.log.get();        % state untouched
    tc.verifyEqual(fid, 1);
    tc.verifyTrue(screen);
    lsqvce.util.log.stopParallel();               % idempotent, no error
    lsqvce.util.log.stopParallel();
end

function testLogSendToQueueFalseOnClient(tc)
% categories: robustness
    % On the CLIENT (no worker task), sendToQueue must return false even after a
    % sink is installed, so client-side msg/warn still emit locally as before.
    lsqvce.util.log.reset();
    lsqvce.util.log.startParallel();
    c = onCleanup(@() lsqvce.util.log.stopParallel());
    tc.verifyFalse(lsqvce.util.log.sendToQueue('msg', 'x'));
    % and a client msg still reaches the file
    f = [tempname, '.log'];  fid = fopen(f, 'w');
    c2 = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.set('FileID', fid, 'ShowOnScreen', false);
    lsqvce.util.log.msg('client %d\n', 7);
    lsqvce.util.log.reset();
    tc.verifyTrue(contains(fileread(f), 'client 7'));
end

function testLogDrainWritesToFid(tc)
% categories: robustness
    % The client-side drain callback must write a {kind,txt} worker message to
    % the captured fid, prefixing warnings like warn does.
    f = [tempname, '.log'];  fid = fopen(f, 'w');
    c = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.drain(fid, false, {'msg',  'from worker 3\n'});
    lsqvce.util.log.drain(fid, false, {'warn', 'r_g low'});
    fclose(fid);
    txt = fileread(f);
    tc.verifyTrue(contains(txt, 'from worker 3'));
    tc.verifyTrue(contains(txt, 'Warning: r_g low'));
    lsqvce.util.log.reset();
end

function cleanupLog(fid, f)
    try, if ~isempty(fopen(fid)), fclose(fid); end, catch, end
    lsqvce.util.log.reset();
    if exist(f, 'file'), delete(f); end
end

%% ================================================= showExport
function testVerbosityLogicalMapsToOldBehaviour(tc)
% categories: contract
    % The boolean must keep its exact former meaning, or every existing call
    % site silently changes what it prints.
    tc.verifyEqual(lsqvce.util.verbosity.resolve(false), 0);
    tc.verifyEqual(lsqvce.util.verbosity.resolve(true),  1);
end

function testVerbosityNumericLevelsPassThrough(tc)
% categories: contract
    for lvl = 0:2
        tc.verifyEqual(lsqvce.util.verbosity.resolve(lvl), lvl);
    end
end

function testVerbosityRejectsRetiredLevelThree(tc)
% categories: contract
    % Level 3 was merged into 2 on 2026-07-19. Erroring is deliberate: someone
    % asking for 3 wants MORE output, and silently clamping to 2 would leave
    % them wondering why nothing changed.
    tc.verifyError(@() lsqvce.util.verbosity.resolve(3), 'lsqvce:verbosity:badLevel');
end

function testVerbosityEmptyDefaultsToProgress(tc)
% categories: robustness
    tc.verifyEqual(lsqvce.util.verbosity.resolve([]), 1);
end

function testVerbosityRejectsBadLevel(tc)
% categories: contract
    tc.verifyError(@() lsqvce.util.verbosity.resolve(4), 'lsqvce:verbosity:badLevel');
    tc.verifyError(@() lsqvce.util.verbosity.resolve(-1), 'lsqvce:verbosity:badLevel');
    tc.verifyError(@() lsqvce.util.verbosity.resolve(1.5), 'lsqvce:verbosity:badLevel');
    tc.verifyError(@() lsqvce.util.verbosity.resolve([1 2]), 'lsqvce:verbosity:badLevel');
    tc.verifyError(@() lsqvce.util.verbosity.resolve(9),     'lsqvce:verbosity:badLevel');
end

function testVerbosityPredicatesAreCumulative(tc)
% categories: contract
    % Each level INCLUDES those below it. A regression to equality testing
    % (v == 2) would silence detail at a higher level, so pin the whole grid.
    want = [false false      % v = 0
            true  false      % v = 1
            true  true ];    % v = 2
    for lvl = 0:2
        got = [lsqvce.util.verbosity.progress(lvl), ...
               lsqvce.util.verbosity.detail(lvl)];
        tc.verifyEqual(got, want(lvl+1, :), ...
            sprintf('predicate grid wrong at level %d', lvl));
    end
end

function testVerbosityBannersAllShareOneWidth(tc)
% categories: contract | tags: diagnostics
    % The point of centralising: the 2026-07-18 log showed '[resid ]' 499 times
    % and '[resid   ]' 63 times -- the same tag at two widths in ONE run.
    tags = {'Variance components','Adjustment','Stochastic model','Convergence', ...
            'Contribution','Joint estimation','residuals','redundancy', ...
            'normal equations','conditioning','data snooping','group pooling'};
    w = cellfun(@(t) numel(lsqvce.util.verbosity.banner(t)), tags);
    tc.verifyEqual(numel(unique(w)), 1, ...
        'every stage label must render to one width so log columns line up');
    tc.verifyEqual(unique(w), lsqvce.util.verbosity.labelWidth(), ...
        'labelWidth must report the width callers should indent continuations by');
end

function testVerbosityBannerIsPlainWordsNotBrackets(tc)
% categories: contract
    % Labels are human-readable words, NOT bracketed abbreviations: the old
    % '[SCALE   ]' invented a term ('scale' is not what anyone calls
    % variance-component estimation) and then repeated the message text.
    b = lsqvce.util.verbosity.banner('Variance components');
    tc.verifyFalse(contains(b, '['), 'labels must not be bracketed');
    tc.verifyTrue(startsWith(b, 'Variance components'));
end

function testVerbosityBannerPreservesCase(tc)
% categories: contract
    % BANNER must not normalise case: the capitalisation convention is enforced
    % at the call sites (all labels are Capitalised since 2026-07-18), and a
    % function that silently re-cased its input would hide a call site that
    % broke the convention.
    tc.verifyTrue(startsWith(lsqvce.util.verbosity.banner('Adjustment'), 'Adjustment'));
    tc.verifyTrue(startsWith(lsqvce.util.verbosity.banner('residuals'), 'residuals'));
end

function testAllStageLabelsAreCapitalised(tc)
% categories: robustness
    % The convention itself, checked where it actually lives -- the call sites.
    % A lowercase label would break the column's visual consistency and is the
    % kind of thing that creeps back in one call site at a time.
    root = fileparts(fileparts(mfilename('fullpath')));   % tests -> root (L8)
    files = dir(fullfile(root, '+lsqvce', '**', '*.m'));
    bad = {};
    for i = 1:numel(files)
        txt = fileread(fullfile(files(i).folder, files(i).name));
        if endsWith(files(i).name, 'verbosity.m'), continue, end
        tok = regexp(txt, 'verbosity\.banner\(''([a-z][^'']*)''\)', 'tokens');
        for j = 1:numel(tok)
            bad{end+1} = sprintf('%s: %s', files(i).name, tok{j}{1}); %#ok<AGROW>
        end
    end
    tc.verifyEmpty(bad, sprintf( ...
        'these stage labels are not capitalised:\n  %s', strjoin(bad, '\n  ')));
end

function testVerbosityBannerKeepsOverlongTagWhole(tc)
% categories: contract
    % A label wider than the column loses alignment rather than losing letters --
    % the visible break is the cue to widen WIDTH or shorten the label.
    s = lsqvce.util.verbosity.banner('an extremely long stage label');
    tc.verifyTrue(contains(s, 'an extremely long stage label'));
end

function testVerbosityRejectsBadTag(tc)
% categories: contract
    tc.verifyError(@() lsqvce.util.verbosity.banner(''),  'lsqvce:verbosity:badTag');
    tc.verifyError(@() lsqvce.util.verbosity.banner(42),  'lsqvce:verbosity:badTag');
end

function testVerbosityDescribe(tc)
% categories: contract
    tc.verifyEqual(lsqvce.util.verbosity.describe(0), 'silent');
    tc.verifyEqual(lsqvce.util.verbosity.describe(false), 'silent');
    tc.verifyEqual(lsqvce.util.verbosity.describe(true), 'progress');
    tc.verifyEqual(lsqvce.util.verbosity.describe(2), 'detail');
end

function testVerbosityBannerRendersThroughLog(tc)
% categories: contract
    % END-TO-END on the real output path: a banner written via log.msg must
    % arrive in the log file with its brackets and padding INTACT and with a
    % real newline -- not the two characters backslash-n. This is precisely the
    % bug class that went undetected because no test read the output.
    f = [tempname, '.log'];  fid = fopen(f, 'w');
    c = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.set('FileID', fid, 'ShowOnScreen', false);
    lsqvce.util.log.msg('%sdone: %d group(s)\n', ...
        lsqvce.util.verbosity.banner('Variance components'), 3);
    lsqvce.util.log.reset();
    txt = fileread(f);
    tc.verifyTrue(contains(txt, 'Variance components  done: 3 group(s)'), ...
        'the label must render padded, with its arguments substituted');
    tc.verifyFalse(contains(txt, '\n'), ...
        'a literal backslash-n in the output means the format string was escaped twice');
    tc.verifyTrue(endsWith(txt, newline), 'the line must end with a real newline');
end

function testLogSingleArgExpandsEscapes(tc)
% categories: contract | tags: diagnostics
    % REGRESSION GUARD (2026-07-18). Callers write log.msg('TEXT\n') expecting
    % FPRINTF semantics. render() used to return a lone argument untouched and
    % emit() writes with fprintf(fid,'%s',txt), which expands nothing -- so the
    % two characters backslash-n reached the log verbatim. ~20 call sites are
    % written that way (report, snoop, robust, BatchIndex, Results, ftest,
    % systematic, adjustVCE) and NOT ONE was covered, so it stayed latent.
    f = [tempname, '.log'];  fid = fopen(f, 'w');
    c = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.set('FileID', fid, 'ShowOnScreen', false);
    lsqvce.util.log.msg('  PER-SENSOR SUMMARY\n');
    lsqvce.util.log.reset();
    txt = fileread(f);
    tc.verifyFalse(contains(txt, '\n'), ...
        'a lone format string must have its escapes expanded, like fprintf');
    tc.verifyTrue(endsWith(txt, newline));
    tc.verifyTrue(contains(txt, 'PER-SENSOR SUMMARY'));
end

function testLogSingleArgKeepsEscapedPercent(tc)
% categories: contract
    % The flip side of expanding escapes: a caller written against fprintf spells
    % a literal percent '%%', and it must still arrive as one '%'.
    f = [tempname, '.log'];  fid = fopen(f, 'w');
    c = onCleanup(@() cleanupLog(fid, f));
    lsqvce.util.log.set('FileID', fid, 'ShowOnScreen', false);
    lsqvce.util.log.msg('share 61.2%% of the information\n');
    lsqvce.util.log.reset();
    txt = fileread(f);
    tc.verifyTrue(contains(txt, 'share 61.2% of the information'));
end

%% ================================================= stage-detail layout
function testDurationFormatsAsClock(tc)
% categories: contract
    tc.verifyEqual(lsqvce.util.verbosity.duration(0.519), '00:00:00.519');
    tc.verifyEqual(lsqvce.util.verbosity.duration(1.204), '00:00:01.204');
    tc.verifyEqual(lsqvce.util.verbosity.duration(0),     '00:00:00.000');
    tc.verifyEqual(lsqvce.util.verbosity.duration(5025.006), '01:23:45.006');
end

function testDurationRoundingCarries(tc)
% categories: contract
    % 59.9996 s must not render as ':60.000'. The millisecond rounding has to
    % carry into seconds/minutes/hours or the clock shows an impossible time.
    tc.verifyEqual(lsqvce.util.verbosity.duration(59.9996), '00:01:00.000');
    tc.verifyEqual(lsqvce.util.verbosity.duration(3599.9999), '01:00:00.000');
end

function testDurationHandlesNonFinite(tc)
% categories: robustness
    tc.verifyEqual(lsqvce.util.verbosity.duration(NaN), '--:--:--.---');
    tc.verifyEqual(lsqvce.util.verbosity.duration(Inf), '--:--:--.---');
    % A negative elapsed time (clock skew) clamps rather than printing '-1'.
    tc.verifyEqual(lsqvce.util.verbosity.duration(-3), '00:00:00.000');
end

function testStageDetailRendersTheAgreedLayout(tc)
% categories: contract
    % The layout is a user-facing SPECIFICATION, not an implementation detail.
    tc.verifyEqual(lsqvce.util.verbosity.heading('Compute the residuals'), ...
        sprintf('\nCompute the residuals\n'), ...
        'a heading opens with a blank line and carries no colon');
    tc.verifyEqual(lsqvce.util.verbosity.dayLine(54466), sprintf(' Day 54466\n'));

    t = lsqvce.util.verbosity.typeLine(1, 2, 'posD', 'demo-CD-pair', '', 0.368);
    tc.verifyTrue(contains(t, 'Type {1,2}: "posD" of "demo-CD-pair"'));
    tc.verifyTrue(contains(t, '00:00:00.368'));
end

function testTypeLineCarriesTheSystemIndex(tc)
% categories: contract
    % The first index is the SYSTEM. It was hardcoded to 1, so every system's
    % types printed as {1,k} and system 2's lines claimed to be system 1's.
    a = lsqvce.util.verbosity.typeLine(1, 1, 'posC', 'pair', '', 0.5);
    b = lsqvce.util.verbosity.typeLine(2, 1, 'posE', 'E',    '', 0.5);
    tc.verifyTrue(contains(a, '{1,1}'));
    tc.verifyTrue(contains(b, '{2,1}'), 'the system index must follow the system');
end

function testTypeLineAlignsItsColumns(tc)
% categories: contract
    % Names differ in length; the count and time columns must still line up.
    a = lsqvce.util.verbosity.typeLine(1, 1, 'posC', 'demo-CD-pair', '1400 obs', 0.5);
    b = lsqvce.util.verbosity.typeLine(2, 1, 'rr',   'E',            '900 obs',  1.5);
    tc.verifyEqual(strfind(a, '00:00:'), strfind(b, '00:00:'), ...
        'the time column must sit at one offset regardless of name length');
end

function testStreamLineIsSharedByEveryPerStreamBlock(tc)
% categories: contract
    % Stochastic model, Contribution and Convergence all use this one shape, so
    % the blocks of a pass read as one document instead of three formats.
    a = lsqvce.util.verbosity.streamLine('posC', 'demo-CD-pair', 'AR(12)   white');
    b = lsqvce.util.verbosity.streamLine('rr',   'demo-CD-pair', 'sigma = 1.2044');
    tc.verifyTrue(contains(a, '"posC" of "demo-CD-pair"'));
    tc.verifyEqual(numel(a) - numel('AR(12)   white'), ...
                   numel(b) - numel('sigma = 1.2044'), ...
                   'the trailing text must start at the same column in both');
end

function testFieldBlockIsSetApartByBlankLines(tc)
% categories: contract | tags: diagnostics
    % A system summary is followed by the NEXT system's work, so it needs a gap
    % on both sides or the two run together.
    s = lsqvce.util.verbosity.fieldBlock('System 1 "demo-CD-pair"', ...
            {'observations','50400'; 'local unknowns','8'});
    tc.verifyTrue(startsWith(s, newline));
    tc.verifyTrue(endsWith(s, newline));
    tc.verifyTrue(contains(s, 'observations     50400'));
end

function testEveryPerStreamBlockSharesOneColumn(tc)
% categories: contract
    % Stochastic model, Contribution and Convergence must line up. Convergence
    % used to indent its rows by the 21-character stage-label column while the
    % other two started at 2, so the three tables of one pass stepped in and
    % out. Routing all of them through labelledRow is what fixes that, and this
    % pins it: same start column, same value column.
    a = lsqvce.util.verbosity.streamLine('posC', 'demo-CD-pair', 'AR(12)');
    b = lsqvce.util.verbosity.labelledRow('posC', '41.2%');
    c = lsqvce.util.verbosity.streamLine('rr', 'pair', 'sigma = 1.2044');

    starts = cellfun(@(s) find(s ~= ' ', 1), {a, b, c});
    tc.verifyEqual(starts, repmat(starts(1), 1, 3), ...
        'every per-stream row must begin at the same column');

    tc.verifyEqual(strfind(a, 'AR(12)'), strfind(c, 'sigma'), ...
        'the value column must be at one offset in every block');
end

function testLabelledRowKeepsOverlongLabelWhole(tc)
% categories: contract
    % A label wider than the column pushes the value right rather than being
    % truncated -- losing the name is worse than losing the alignment, and the
    % visible break is the cue to widen STREAMCOL.
    s = lsqvce.util.verbosity.labelledRow( ...
            '"aVeryLongObservationType" of "aVeryLongSystemName"', 'x');
    tc.verifyTrue(contains(s, 'aVeryLongObservationType'));
    tc.verifyTrue(contains(s, 'aVeryLongSystemName'));
    tc.verifyTrue(endsWith(strtrim(s), 'x'));
end


%% ================================================= setup_lsqvce: the Save option (WP-171)
% setup_lsqvce is at the root, outside +lsqvce. These tests never write the real
% pathdef.m: savepath is shadowed by a stub in a temporary folder that counts its
% calls and returns the status it is told to, the session path is restored, and the
% Help browser index folders (helpsearch-v4*) that uninstall deletes are moved aside
% and put back.
function testSetupSaveFalseNeverCallsSavepath(tc)
% categories: contract
    st = setupSandbox(tc, 0);
    root = st.root;
    echoWarnings(evalc('setup_lsqvce("install", Save=false)'));
    echoWarnings(evalc('setup_lsqvce("install", "Save", false)'));
    tc.verifyEqual(stubCalls(), 0, 'Save=false must not call savepath');
    tc.verifyEqual(docsCalls(), 2, 'each install builds the Help browser index once');
    tc.verifyTrue(onPathNow(root) && onPathNow(fullfile(root, 'examples')));
    echoWarnings(evalc('setup_lsqvce("uninstall", Save=false)'));
    tc.verifyEqual(stubCalls(), 0, 'uninstall with Save=false must not call savepath');
    tc.verifyFalse(onPathNow(root) || onPathNow(fullfile(root, 'examples')));
end

function testSetupSaveDefaultCallsSavepathAndWarnsOnFailure(tc)
% categories: contract
% The default is unchanged (Save=true): install and uninstall each call savepath
% once, and a failed savepath (status 1, pathdef.m not writable) is a warning. No
% evalc here: verifyWarning keeps the expected warning out of the gate's inventory,
% a capture would carry it there (echoWarnings re-emits it; measured R2026a).
    st = setupSandbox(tc, 1);
    tc.verifyWarning(@() setup_lsqvce("install"), 'lsqvce:setup:savepath');
    tc.verifyEqual(stubCalls(), 1);
    tc.verifyWarning(@() setup_lsqvce("install", Save=true), 'lsqvce:setup:savepath');
    tc.verifyEqual(stubCalls(), 2);
    tc.verifyWarning(@() setup_lsqvce("uninstall"), 'lsqvce:setup:savepath');
    tc.verifyEqual(stubCalls(), 3);
    tc.verifyFalse(onPathNow(st.root));
end

function testSetupActionIsNotReadAsTheSaveOption(tc)
% categories: robustness
% MATLAB reads a leading text argument that is a prefix of "Save" as the option when a
% value follows. No action word is one: each is taken as the action, and a word that
% is neither an action nor a prefix of Save is refused by name.
    setupSandbox(tc, 0);
    tc.verifyEqual(stubCalls(), 0);
    out = evalc('setup_lsqvce("check", Save=false)');
    echoWarnings(out);
    tc.verifyTrue(contains(out, 'lsqvce.fit resolves'));
    echoWarnings(evalc('setup_lsqvce("install", "Save", true)'));
    tc.verifyEqual(stubCalls(), 1, '"install", "Save", true is the action plus the option');
    tc.verifyError(@() setup_lsqvce("bogus", Save=false), 'lsqvce:setup:badAction');
    tc.verifyError(@() setup_lsqvce("install", Save="maybe"), ...
        'MATLAB:validation:UnableToConvert');
end

function testSetupDocsFalseBuildsNoIndex(tc)
% categories: contract
% WP-202: Docs=false installs without the Help browser index (runTest_lsqvce
% passes it); the default still builds it once.
    st = setupSandbox(tc, 0);
    out = evalc('setup_lsqvce("install", Save=false, Docs=false)');
    echoWarnings(out);
    tc.verifyEqual(docsCalls(), 0, 'Docs=false must not build the index');
    tc.verifySubstring(out, 'Docs=false');
    tc.verifyTrue(onPathNow(st.root) && onPathNow(fullfile(st.root, 'examples')));
    echoWarnings(evalc('setup_lsqvce("install", Save=false)'));
    tc.verifyEqual(docsCalls(), 1, 'the default builds the index');
    tc.verifyEqual(stubCalls(), 0);
end

function testSetupPrintsTheDataInstructionsAndInspectsADataPool(tc)
% categories: contract, robustness
% WP-202 (docs/DATA_POOL.md section 5): the setup downloads nothing and stores no
% data location. It prints, for the one product a template reads, source, files,
% format and folder; with DataPool it says whether the product is there. The
% folder is inspected only: a missing one is refused and not created, a relative
% one is refused, and DATAPOOL is not read.
    setupSandbox(tc, 0);
    envBefore = getenv('DATAPOOL');
    tc.addTeardown(@() setenv('DATAPOOL', envBefore));
    pool = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
    setenv('DATAPOOL', pool);
    out = evalc('setup_lsqvce("check")');
    echoWarnings(out);
    for want = {'[product]', 'isdc-data.gfz.de', 'gracefo_1B_<yyyy-mm-dd>_RL04.ascii', ...
                'gzip-compressed tar archive', fullfile('<data folder>', 'GRACEFO', 'L1B', 'RL04', '<yyyy>'), ...
                'cfg.dataPool'}
        tc.verifySubstring(out, want{1});
    end
    tc.verifyFalse(contains(out, pool), 'DATAPOOL is not read: its folder is not reported');
    out = evalc('setup_lsqvce("check", DataPool=pool)');
    echoWarnings(out);
    tc.verifySubstring(out, '[missing]');
    tc.verifySubstring(out, fullfile(pool, 'GRACEFO', 'L1B', 'RL04', '<yyyy>'));
    tc.verifyFalse(isfolder(fullfile(pool, 'GRACEFO')), 'the product folder is not created');
    year = fullfile(pool, 'GRACEFO', 'L1B', 'RL04', '2023');
    mkdir(year);
    fclose(fopen(fullfile(year, 'gracefo_1B_2023-02-25_RL04.ascii.noLRI.tgz'), 'w'));
    out = evalc('setup_lsqvce("install", Save=false, Docs=false, DataPool=pool)');
    echoWarnings(out);
    tc.verifySubstring(out, '[ok]');
    none = fullfile(pool, 'none');
    tc.verifyError(@() setup_lsqvce("check", DataPool=none), 'lsqvce:setup:poolNotFolder');
    tc.verifyFalse(isfolder(none), 'a missing data folder is not created');
    tc.verifyError(@() setup_lsqvce("check", DataPool="GRACEFO"), 'lsqvce:setup:pathNotAbsolute');
    tc.verifyEqual(stubCalls(), 0, 'nothing was saved');
    tc.verifyFalse(ispref('astrobayer', 'dataPool') && strcmp(getpref('astrobayer', 'dataPool'), pool), ...
                   'no data location is stored');
end

function st = setupSandbox(tc, status)
% A stub savepath first on the path (returning STATUS), the path and the root's
% helpsearch-v4* folders restored on teardown. WP-199 (CI_GUIDE D-27): a stub
% builddocsearchdb too, which counts its calls -- these tests are about the path
% and savepath, and the real index build cost most of their 20 s; the stub's
% count is asserted, so the call itself stays pinned.
    st.root = fileparts(fileparts(mfilename('fullpath')));
    before = path;
    tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
    stubDir = fullfile(tmp, 'stub');
    asideDir = fullfile(tmp, 'aside');
    mkdir(stubDir); mkdir(asideDir);
    fid = fopen(fullfile(stubDir, 'savepath.m'), 'w');
    fprintf(fid, '%s\n', 'function status = savepath(varargin)', ...
        '    s = getappdata(0, ''lsqvceTestSavepath'');', ...
        '    s.calls = s.calls + 1;', ...
        '    setappdata(0, ''lsqvceTestSavepath'', s);', ...
        '    status = s.status;', 'end');
    fclose(fid);
    fid = fopen(fullfile(stubDir, 'builddocsearchdb.m'), 'w');
    fprintf(fid, '%s\n', 'function builddocsearchdb(varargin)', ...
        '    s = getappdata(0, ''lsqvceTestSavepath'');', ...
        '    s.docs = s.docs + 1;', ...
        '    setappdata(0, ''lsqvceTestSavepath'', s);', 'end');
    fclose(fid);
    setappdata(0, 'lsqvceTestSavepath', struct('calls', 0, 'status', status, 'docs', 0));
    d = dir(fullfile(st.root, 'html', 'helpsearch-v4*'));
    moved = {d([d.isdir]).name};
    for k = 1:numel(moved)
        movefile(fullfile(st.root, 'html', moved{k}), fullfile(asideDir, moved{k}));
    end
    % teardown runs last-in first-out: the path first, then the index, then the stub state
    tc.addTeardown(@() rmappdata(0, 'lsqvceTestSavepath'));
    tc.addTeardown(@() restoreIndex(st.root, asideDir, moved));
    tc.addTeardown(@() path(before));
    w = warning('off', 'MATLAB:dispatcher:nameConflict');
    addpath(stubDir, '-begin');
    warning(w);
    tc.assertEqual(fileparts(which('savepath')), stubDir, 'the savepath stub must shadow MATLAB''s');
    tc.assertEqual(fileparts(which('builddocsearchdb')), stubDir, 'the index stub must shadow MATLAB''s');
end

function n = docsCalls()
    n = getappdata(0, 'lsqvceTestSavepath').docs;
end

function restoreIndex(root, asideDir, moved)
    d = dir(fullfile(root, 'html', 'helpsearch-v4*'));
    for k = find([d.isdir])
        rmdir(fullfile(root, 'html', d(k).name), 's');
    end
    for k = 1:numel(moved)
        movefile(fullfile(asideDir, moved{k}), fullfile(root, 'html', moved{k}));
    end
end

function n = stubCalls()
    n = getappdata(0, 'lsqvceTestSavepath').calls;
end

function tf = onPathNow(folder)
    tf = any(strcmpi(strsplit(path, pathsep), folder));
end
