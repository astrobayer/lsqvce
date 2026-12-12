function setup_lsqvce(action, opts)
%SETUP_LSQVCE  Install lsqvce (path + Help browser docs), check it, or uninstall it.
%
%   THE ONLY SETUP of this repository, named after it as in every astrobayer
%   toolbox (docs/DATA_POOL.md section 5; WP-202). It downloads nothing, creates
%   no data folder and stores no setting.
%
%   setup_lsqvce                install: add the toolbox to the path, register the
%                               Help browser documentation, save the path, verify
%   setup_lsqvce('install')     the same
%   setup_lsqvce('check')       report what is installed (path entries, doc index,
%                               version, whether `doc lsqvce` and `lsqvce.fit` resolve)
%   setup_lsqvce('uninstall')   remove the toolbox from the path, save the path, remove
%                               the Help browser search database it built
%   setup_lsqvce(action, Save=false)
%                               the same without savepath: the path changes hold for
%                               this MATLAB session only, pathdef.m is not written
%                               (also setup_lsqvce("install", "Save", false))
%   setup_lsqvce(action, Docs=false)
%                               install without building the Help browser index
%   setup_lsqvce(action, DataPool=folder)
%                               install / check: also report whether the product a
%                               template reads is in FOLDER (inspected only)
%
%   WHAT INSTALL DOES (and nothing else), IN THIS ORDER
%     * the checks                    the MATLAB release (R2024a or later) and the
%                                     toolboxes lsqvce needs: none. A toolbox that is
%                                     missing or too old is NEVER fetched or set up
%                                     from here: the setup stops and names the
%                                     repository to clone and the setup to run first.
%                                     Nothing was added, built or saved then.
%     * addpath(root)                 the lsqvce.* packages
%     * addpath(root/examples)        the demos (demo_fit, demo_gravfire, ...)
%     * builddocsearchdb(root)        the Help browser index: `doc lsqvce` opens the
%                                     Manual (html/lsqvce_manual.html); info.xml at the
%                                     root names html/, which holds helptoc.xml; skipped with
%                                     Docs=false
%     * savepath                      so the next MATLAB session has it (a warning, not
%                                     an error, when pathdef.m is not writable);
%                                     skipped with Save=false
%     * the data instructions         the package reads no data. For the one product
%                                     a template reads (GRACE-FO Level-1B, by
%                                     examples/template/kbr_variational.m) it prints where to
%                                     download it, which files, their format and the
%                                     folder below a data folder of your choice;
%                                     with DataPool also whether it is there
%   Not on the path by design: tests (the suites manage their path themselves),
%   examples/template/ (copied into your project, not walked), docs/ and tools/
%   (development records and tools).
%
%   WHAT UNINSTALL DOES
%     rmpath of exactly the two entries install added; savepath (skipped with
%     Save=false); deletes the helpsearch-v4_<locale> database folder
%     builddocsearchdb created under the root. Your
%     own copies of examples/template/gravfire_data.m are yours and stay where they are.
%
%   INPUT   action  char/string  'install' (default) | 'check' | 'uninstall'
%   OPTIONS Save    (1,1) logical  true (default): install and uninstall call savepath,
%                                  so the change outlives the session; false: they do
%                                  not, and pathdef.m is left as it was. 'check' saves
%                                  nothing either way. (A tool that installs lsqvce,
%                                  e.g. toolboxInstaller, passes it by name:
%                                  setup_lsqvce("install", Save=tf).)
%           Docs    (1,1) logical  true (default): install builds the Help browser
%                                  index; false: it does not (runTest_lsqvce passes
%                                  it: a test run needs no index)
%           DataPool (1,1) string  "" (default) or the ABSOLUTE path of an existing
%                                  data folder (docs/DATA_POOL.md): the data lines
%                                  of install and check then say whether
%                                  GRACEFO/L1B/RL04/ holds archives. The folder is
%                                  inspected only: not created, not stored.
%   OUTPUT  none (prints a report)
%   ERRORS  lsqvce:setup:badAction      an unknown action word
%           lsqvce:setup:missingFolder  (install) an expected folder (root,
%                                       examples/) is missing
%           lsqvce:setup:matlabTooOld   (install) this MATLAB is older than R2024a
%           lsqvce:setup:missingDependency  (install) a toolbox lsqvce needs is not
%                                       on the path or below its minimum version
%                                       (lsqvce needs none; the check is every
%                                       astrobayer setup's)
%           lsqvce:setup:pathNotAbsolute  DataPool is a relative path
%           lsqvce:setup:poolNotFolder  DataPool is not an existing folder
%   WARNINGS lsqvce:setup:savepath   Save=true and savepath failed (pathdef.m not
%                                    writable); the current session has the change
%
%   EXAMPLE
%     setup_lsqvce("install", Save=false)   % this session only; pathdef.m untouched
%
%   NOTE  MATLAB reads a leading text argument that is a prefix of "Save" ("s", "sa",
%   "sav", "save") followed by a value as the option, not as the action. No action word
%   is such a prefix, so setup_lsqvce("install", "Save", false) is unambiguous.
%
%   See also LSQVCE.FIT, LSQVCE.OPTIONS, the Manual (doc lsqvce)
%
%   Generated with assistance from Claude (Anthropic), Claude Opus 4.8, 2026-07-11.
%   Rewritten 2026-09-04 (v5.2 docs level) with assistance from Claude (Anthropic),
%   model Claude Fable 5.1: install / check / uninstall as one entry point.
%   Option Save added 2026-11-28 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 (WP-171).
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-013; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-11 (CET, UTC+01:00), WP-202: renamed from the setup's former
%   name; release and dependency check, the options Docs and DataPool, the data
%   instructions (one setup per repository, 9.0.0). With assistance from Claude
%   (Anthropic), model Claude Fable 5.2.
arguments
    action (1,1) string = "install"
    opts.Save (1,1) logical = true
    opts.Docs (1,1) logical = true
    opts.DataPool (1,1) string = ""
end
    root = fileparts(mfilename('fullpath'));
    entries = {root, fullfile(root, 'examples')};
    pool = checkedPool(opts.DataPool);
    switch lower(action)
        case "install"
            if isMATLABReleaseOlderThan("R2024a")
                error('lsqvce:setup:matlabTooOld', ...
                      'lsqvce needs MATLAB R2024a or later; this is R%s.', version('-release'));
            end
            checkDependencies(dependencies());
            for k = 1:numel(entries)
                if ~isfolder(entries{k})
                    error('lsqvce:setup:missingFolder', 'expected folder missing: %s', entries{k});
                end
                addpath(entries{k});
            end
            fprintf('lsqvce: added to the path (root, examples).\n');
            if ~opts.Docs
                fprintf('lsqvce: Help browser index not built (Docs=false).\n');
            elseif isfile(fullfile(root, 'info.xml'))
                try
                    builddocsearchdb(fullfile(root, 'html'));
                    fprintf('lsqvce: Help browser search database built.\n');
                catch ME
                    fprintf(['lsqvce: could not build the doc search DB (%s).\n' ...
                             '        The HTML pages still work: open html/lsqvce_manual.html, ' ...
                             'or use `help lsqvce.fit`.\n'], ME.message);
                end
            end
            if opts.Save && savepath() ~= 0
                warning('lsqvce:setup:savepath', ...
                        'the path could not be saved (pathdef.m not writable); this session has it.');
            end
            if ~opts.Save
                fprintf('lsqvce: path not saved (Save=false); it holds for this MATLAB session.\n');
            end
            setup_lsqvce("check", DataPool=opts.DataPool);
        case "check"
            v = lsqvce.util.toolboxVersion();
            fprintf('\nlsqvce %s at %s\n', v, root);
            for k = 1:numel(entries)
                onPath = any(strcmpi(strsplit(path, pathsep), entries{k}));
                fprintf('  path entry %-52s %s\n', entries{k}, tern(onPath, 'ok', 'MISSING'));
            end
            % package functions do not answer exist('pkg.fn','file'); which() does
            fprintf('  lsqvce.fit resolves                                       %s\n', tern(~isempty(which('lsqvce.fit')), 'ok', 'MISSING'));
            % builddocsearchdb names the folder helpsearch-v4_<locale>
            fprintf('  Help browser index (helpsearch-v4*)                       %s\n', tern(~isempty(dir(fullfile(root, 'html', 'helpsearch-v4*'))), 'ok', 'not built'));
            fprintf('  manual html/lsqvce_manual.html                            %s\n', tern(isfile(fullfile(root, 'html', 'lsqvce_manual.html')), 'ok', 'MISSING'));
            printData(pool);
            fprintf('\n  doc lsqvce                    the Manual (the single authority)\n');
            fprintf('  help lsqvce.fit               command-window help of the one verb\n');
            fprintf('  demo_workflow                 build your own case, step by step\n');
            fprintf('  examples/template/gravfire_data.m      copy into your project to start a GRACE case\n');
            fprintf('  runTest_lsqvce                the tests: tier "fast", or "deep" for all\n');
            fprintf('  setup_lsqvce(''uninstall'')     remove it again\n\n');
        case "uninstall"
            for k = 1:numel(entries)
                if any(strcmpi(strsplit(path, pathsep), entries{k}))
                    rmpath(entries{k});
                end
            end
            d = dir(fullfile(root, 'html', 'helpsearch-v4*'));  % helpsearch-v4_<locale>
            for k = find([d.isdir])
                try, rmdir(fullfile(root, 'html', d(k).name), 's'); catch, end
            end
            if opts.Save && savepath() ~= 0
                warning('lsqvce:setup:savepath', 'the path could not be saved; this session is clean.');
            end
            fprintf('lsqvce: removed from the path and the Help browser index; the folder %s is untouched.\n', root);
        otherwise
            error('lsqvce:setup:badAction', 'action must be ''install'', ''check'' or ''uninstall'' (got ''%s'').', action);
    end
end

function s = tern(c, a, b)
    if c, s = a; else, s = b; end
end

function pool = checkedPool(given)
%CHECKEDPOOL  DataPool as a char path, '' when not given; refused when relative
%   or not an existing folder. Nothing is looked up, created or stored.
    pool = char(given);
    if isempty(pool), return; end
    isAbsolute = ~isempty(regexp(pool, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
    if ~isAbsolute
        error('lsqvce:setup:pathNotAbsolute', ...
              'DataPool must be an absolute path; "%s" is relative.', pool);
    end
    if ~isfolder(pool)
        error('lsqvce:setup:poolNotFolder', ...
              'DataPool "%s" is not an existing folder (the setup creates none).', pool);
    end
end

function printData(pool)
%PRINTDATA  The data instructions: source, files, format and folder of the one
%   product a template reads; with a pool, whether its folder holds archives.
    rel = fullfile('GRACEFO', 'L1B', 'RL04');
    if isempty(pool)
        mark = '[product]';  where = '<data folder>';
    else
        where = pool;
        if isempty(dir(fullfile(pool, rel, '*', 'gracefo_1B_*.tgz')))
            mark = '[missing]';
        else
            mark = '[ok]';
        end
    end
    fprintf('\n  data: the package (+lsqvce) reads and writes no data. One template does:\n');
    fprintf('  %-9s GRACE-FO Level-1B, read by examples/template/kbr_variational.m\n', mark);
    fprintf('      from    https://isdc-data.gfz.de/grace-fo/Level-1B/JPL/INSTRUMENT/RL04/<yyyy>/\n');
    fprintf('              (or gracefoReading.downloadL1b, which you call yourself)\n');
    fprintf('      file    gracefo_1B_<yyyy-mm-dd>_RL04.ascii.<noLRI|LRI|ACX>.tgz\n');
    fprintf('      format  gzip-compressed tar archive, kept as downloaded (not unpacked)\n');
    fprintf('      to      %s\n', fullfile(where, rel, '<yyyy>'));
    fprintf('      use     cfg.dataPool = ''%s'' (an absolute path; nothing looks it up)\n', where);
end

function d = dependencies()
%DEPENDENCIES  The toolboxes lsqvce needs: none. One row per toolbox, the pattern
%   of every astrobayer setup: name, probe (a function whose presence on the path
%   proves the toolbox is set up and which returns its version as "X.Y.Z"), the
%   lowest version that works, the repository and its setup.
    d = struct('name', {}, 'probe', {}, 'minVersion', {}, 'repository', {}, 'setup', {});
end

function checkDependencies(d)
%CHECKDEPENDENCIES  One error naming every toolbox that is missing or too old and
%   what to do about each. Nothing is cloned, added to the path or set up.
    lines = strings(1, 0);
    for k = 1:numel(d)
        if isempty(which(d(k).probe))
            lines(end+1) = sprintf('%s is not on the path', d(k).name); %#ok<AGROW>
        else
            have = string(feval(d(k).probe));
            if ~versionLess(have, d(k).minVersion), continue; end
            lines(end+1) = sprintf('%s is %s, %s or later is needed', ...
                                   d(k).name, have, d(k).minVersion); %#ok<AGROW>
        end
        lines(end+1) = sprintf('    clone %s and run %s there', d(k).repository, d(k).setup); %#ok<AGROW>
    end
    if ~isempty(lines)
        error('lsqvce:setup:missingDependency', ...
              ['lsqvce needs toolboxes that are not set up. This setup fetches and sets up ' ...
               'nothing; do it yourself, then run setup_lsqvce again:\n  %s'], ...
              strjoin(lines, '\n  '));
    end
end

function tf = versionLess(have, need)
%VERSIONLESS  True when version text HAVE ("X.Y.Z") is lower than NEED.
    h = sscanf(char(have), '%d.%d.%d').';  n = sscanf(char(need), '%d.%d.%d').';
    h(end+1:3) = 0;  n(end+1:3) = 0;
    k = find(h ~= n, 1);
    tf = ~isempty(k) && h(k) < n(k);
end
