function lsqvce_setup(action, opts)
%LSQVCE_SETUP  Install lsqvce (path + Help browser docs), check it, or uninstall it.
%
%   lsqvce_setup                install: add the toolbox to the path, register the
%                               Help browser documentation, save the path, verify
%   lsqvce_setup('install')     the same
%   lsqvce_setup('check')       report what is installed (path entries, doc index,
%                               version, whether `doc lsqvce` and `lsqvce.fit` resolve)
%   lsqvce_setup('uninstall')   remove the toolbox from the path, save the path, remove
%                               the Help browser search database it built
%   lsqvce_setup(action, Save=false)
%                               the same without savepath: the path changes hold for
%                               this MATLAB session only, pathdef.m is not written
%                               (also lsqvce_setup("install", "Save", false))
%
%   WHAT INSTALL DOES (and nothing else)
%     * addpath(root)                 the lsqvce.* packages
%     * addpath(root/examples)        the demos (demo_fit, demo_gravfire, ...)
%     * builddocsearchdb(root)        the Help browser index: `doc lsqvce` opens the
%                                     Manual (html/lsqvce_manual.html); info.xml and
%                                     helptoc.xml live in the root
%     * savepath                      so the next MATLAB session has it (a warning, not
%                                     an error, when pathdef.m is not writable);
%                                     skipped with Save=false
%   Not on the path by design: dev/tests (the suites manage their path themselves),
%   template/ (copied into your project, not walked), dev/ (development records).
%
%   WHAT UNINSTALL DOES
%     rmpath of exactly the two entries install added; savepath (skipped with
%     Save=false); deletes the helpsearch-v4_<locale> database folder
%     builddocsearchdb created under the root. Your
%     own copies of template/gravfire_data.m are yours and stay where they are.
%
%   INPUT   action  char/string  'install' (default) | 'check' | 'uninstall'
%   OPTIONS Save    (1,1) logical  true (default): install and uninstall call savepath,
%                                  so the change outlives the session; false: they do
%                                  not, and pathdef.m is left as it was. 'check' saves
%                                  nothing either way. (A tool that installs lsqvce,
%                                  e.g. toolboxInstaller, passes it by name:
%                                  lsqvce_setup("install", Save=tf).)
%   OUTPUT  none (prints a report)
%   ERRORS  lsqvce:setup:badAction      an unknown action word
%           lsqvce:setup:missingFolder  (install) an expected folder (root,
%                                       examples/) is missing
%   WARNINGS lsqvce:setup:savepath   Save=true and savepath failed (pathdef.m not
%                                    writable); the current session has the change
%
%   EXAMPLE
%     lsqvce_setup("install", Save=false)   % this session only; pathdef.m untouched
%
%   NOTE  MATLAB reads a leading text argument that is a prefix of "Save" ("s", "sa",
%   "sav", "save") followed by a value as the option, not as the action. No action word
%   is such a prefix, so lsqvce_setup("install", "Save", false) is unambiguous.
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
arguments
    action (1,1) string = "install"
    opts.Save (1,1) logical = true
end
    root = fileparts(mfilename('fullpath'));
    entries = {root, fullfile(root, 'examples')};
    switch lower(action)
        case "install"
            for k = 1:numel(entries)
                if ~isfolder(entries{k})
                    error('lsqvce:setup:missingFolder', 'expected folder missing: %s', entries{k});
                end
                addpath(entries{k});
            end
            fprintf('lsqvce: added to the path (root, examples).\n');
            if isfile(fullfile(root, 'info.xml'))
                try
                    builddocsearchdb(root);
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
            lsqvce_setup("check");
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
            fprintf('  Help browser index (helpsearch-v4*)                       %s\n', tern(~isempty(dir(fullfile(root, 'helpsearch-v4*'))), 'ok', 'not built'));
            fprintf('  manual html/lsqvce_manual.html                            %s\n', tern(isfile(fullfile(root, 'html', 'lsqvce_manual.html')), 'ok', 'MISSING'));
            fprintf('\n  doc lsqvce                    the Manual (the single authority)\n');
            fprintf('  help lsqvce.fit               command-window help of the one verb\n');
            fprintf('  demo_workflow                 build your own case, step by step\n');
            fprintf('  template/gravfire_data.m      copy into your project to start a GRACE case\n');
            fprintf('  lsqvce_setup(''uninstall'')     remove it again\n\n');
        case "uninstall"
            for k = 1:numel(entries)
                if any(strcmpi(strsplit(path, pathsep), entries{k}))
                    rmpath(entries{k});
                end
            end
            d = dir(fullfile(root, 'helpsearch-v4*'));          % helpsearch-v4_<locale>
            for k = find([d.isdir])
                try, rmdir(fullfile(root, d(k).name), 's'); catch, end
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
