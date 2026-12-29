function tests = test_helpExamples
%TEST_HELPEXAMPLES  Every EXAMPLE in the public help runs, once, in isolation.
%   tests = test_helpExamples
%
%   WHY THIS SUITE EXISTS. The readability review of 7.5.1 (E-022) ran every
%   EXAMPLE section of the public help on R2026a: 46 public units failed and
%   21 ran. They used names nobody defined (task, src, cfg, u), called APIs
%   that had been retired, or were fragments. A help example is the first
%   code a reader copies, and nothing ran it. Owner decision 2026-12-04: a
%   gate test runs every public help EXAMPLE, with exemptions only with a
%   written reason.
%
%   WHAT IT ASSERTS:
%     * every EXAMPLE section that HELPEXAMPLES finds runs without error, in a
%       workspace of its own, in a temporary folder, figures off, with the
%       global RNG reset before it and restored after it;
%     * its warnings reach the gate (ECHOWARNINGS): an example that warns
%       fails gateVerdict's rule 7, as a demo does;
%     * every exemption names an example that exists and gives its reason.
%
%   WHAT IT DOES NOT ASSERT. Nothing about the numbers an example prints;
%   the unit's own tests hold those. This suite is a smoke test.
%
%   See also HELPEXAMPLES, TEST_EXAMPLES, ECHOWARNINGS, RUNTEST_LSQVCE
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- WP-189 (readability review E-022).
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    pathBefore = path;
    tc.addTeardown(@() path(pathBefore));
    here = fileparts(mfilename('fullpath'));
    root = fileparts(here);
    tc.TestData.root = root;
    addpath(root);
    vis = get(groot, 'DefaultFigureVisible');
    set(groot, 'DefaultFigureVisible', 'off');
    tc.addTeardown(@() set(groot, 'DefaultFigureVisible', vis));
    tc.addTeardown(@() close('all', 'force'));
    tc.TestData.ex = helpExamples(root);
end

function testEveryHelpExampleRuns(tc)
% categories: robustness
    % Every failure is collected before any is reported: a run that stops at
    % the first broken example hides the others. The files common to all toolboxes
    % (+internal) write "demoBox" for the toolbox that carries them: lsqvce here.
    ex = tc.TestData.ex;
    skip = exemptions();
    tmp = tempname;  mkdir(tmp);
    here = pwd;
    tc.addTeardown(@() cd(here));
    tc.addTeardown(@() rmdir(tmp, 's'));
    bad = {};
    nRun = 0;
    for k = 1:numel(ex)
        if isKey(skip, ex(k).key), continue, end
        cd(tmp);
        s0 = rng;
        rng(0, 'twister');
        try
            runExample(strrep(ex(k).code, 'demoBox.', 'lsqvce.'));
            nRun = nRun + 1;
        catch ME
            bad{end+1} = sprintf('%s (line %d; %s: %s)', ex(k).key, ex(k).line, ...
                ME.identifier, strrep(ME.message, newline, ' ')); %#ok<AGROW>
        end
        rng(s0);
        close('all', 'force');
        cd(here);
    end
    tc.verifyEmpty(bad, sprintf('help examples that failed to run (%d ran): %s', ...
        nRun, strjoin(bad, ' | ')));
    tc.verifyGreaterThan(nRun, 0, 'no help example ran: the extractor found nothing');
end

function testEveryExemptionNamesAnExampleAndAReason(tc)
% categories: contract
    % An exemption that outlives its example, or one without a reason, is a
    % hole in the gate nobody can see: both fail here.
    skip = exemptions();
    keys = skip.keys;
    have = {tc.TestData.ex.key};
    stale = setdiff(keys, have);
    tc.verifyEmpty(stale, sprintf('exemptions for examples that do not exist: %s', ...
        strjoin(stale, ', ')));
    short = keys(cellfun(@(r) strlength(strtrim(r)) < 20, skip.values(keys)));
    tc.verifyEmpty(short, sprintf('exemptions without a written reason: %s', ...
        strjoin(short, ', ')));
end

function testTheExtractorFindsTheHouseLayout(tc)
% categories: contract
    % The extractor's rule on a planted help block: the title on the header
    % line is not code, the section ends at the next section header, a blank
    % comment line inside the code is kept, and a second EXAMPLE is its own.
    root = tempname;
    mkdir(fullfile(root, '+lsqvce'));
    tc.addTeardown(@() rmdir(root, 's'));
    fid = fopen(fullfile(root, '+lsqvce', 'planted.m'), 'w');
    fprintf(fid, '%s\n', 'function planted', '%PLANTED  A planted help block.', '%', ...
        '%   EXAMPLE 1 -- the first', '%     a = 1;', '%', '%     b = a + 1;', '%', ...
        '%   EXAMPLE 2', '%     c = 3;', '%', '%   See also NOTHING', 'end');
    fclose(fid);
    ex = helpExamples(root);
    tc.verifyEqual({ex.key}, {'+lsqvce/planted.m#1', '+lsqvce/planted.m#2'});
    tc.verifyEqual(ex(1).title, '1 -- the first');
    tc.verifyEqual(ex(1).code, sprintf('a = 1;\n\nb = a + 1;'));
    tc.verifyEqual(ex(2).code, 'c = 3;');
end

%==========================================================================
function m = exemptions()
%EXEMPTIONS  THE table: example key -> the reason it is not run. Each row is
%   a decision, so each carries its reason; testEveryExemptionNamesAnExample-
%   AndAReason refuses a stale key or a missing reason.
    T = { ...
      'setup_lsqvce.m#1', ['it changes the MATLAB path and, by default, saves it ' ...
                           '(savepath): a test must not write pathdef.m']; ...
      '+lsqvce/+util/log.m#2', ['it shows the parfor-safe pattern: parfor cannot run in ' ...
                           'evalc''d text, and run for real it may start a parallel pool']; ...
      '+lsqvce/+internal/optionsEntry.m#1', ['it defines a function, which evaluated text ' ...
                           'cannot; every function with options calls the entry in the tests'] };
    m = containers.Map(T(:, 1), T(:, 2));
end

function runExample(src__)
%RUNEXAMPLE  One example, silently, in a workspace of its own (the example
%   may assign any name, src__ excepted) -- but not deaf: its warnings go to
%   the gate's inventory (WP-145).
    capt__ = evalc(src__);
    echoWarnings(capt__);
end
