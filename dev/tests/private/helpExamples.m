function ex = helpExamples(root)
%HELPEXAMPLES  Every EXAMPLE block of the public help, as runnable text.
%   ex = helpExamples(root)
%
%   Scans the public units -- every .m file under ROOT/+lsqvce outside a
%   private/ folder, except Contents.m -- and setup_lsqvce.m, and returns one
%   entry per EXAMPLE section of any help block (a class, a function, a
%   method). The rule that finds a section is the house layout of HANDOVER
%   6.2.1: a header line "%   EXAMPLE" (or EXAMPLES, or "EXAMPLE 2 -- title")
%   and below it the code, indented deeper than the header. The section ends
%   at the first non-blank comment line indented no deeper than its header
%   (the next section: See also, ERRORS, ...), or where the comment run ends.
%   Text after the header word on the header line is a title, never code.
%
%   INPUT
%     root  1xK char  the toolbox root (the folder holding +lsqvce).
%
%   OUTPUT
%     ex    1xN struct, one per EXAMPLE section, in file order:
%       .key    char  'relpath#k', k the section's number in its file (1-based);
%                     the key test_helpExamples' exemption table uses
%       .file   char  path relative to root, '/'-separated
%       .line   1x1   the header's line number
%       .title  char  the header line's text after the word EXAMPLE(S)
%       .code   char  the section's code, comment marks and common indent removed
%
%   ERRORS
%     none of its own (a missing root yields an empty result)
%
%   EXAMPLE
%     ex = helpExamples(fileparts(fileparts(pwd)));   % from dev/tests
%     {ex.key}
%
%   See also TEST_HELPEXAMPLES, TEST_EXAMPLES
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- WP-189 (readability review E-022).
    files = dir(fullfile(root, '+lsqvce', '**', '*.m'));
    files = files(~contains({files.folder}, [filesep 'private']) & ~strcmp({files.name}, 'Contents.m'));
    setup = dir(fullfile(root, 'setup_lsqvce.m'));
    files = [setup; files];
    ex = struct('key', {}, 'file', {}, 'line', {}, 'title', {}, 'code', {});
    for f = 1:numel(files)
        full = fullfile(files(f).folder, files(f).name);
        rel  = strrep(extractAfter(full, [root filesep]), filesep, '/');
        L = splitlines(string(fileread(full)));
        k = 0;
        for i = 1:numel(L)
            tok = regexp(L(i), '^(\s*)%(\s+)EXAMPLES?\>(.*)$', 'tokens', 'once');
            if isempty(tok), continue, end
            ind = tok(1);  hdr = strlength(tok(2));
            body = strings(0, 1);
            j = i + 1;
            while j <= numel(L) && startsWith(L(j), ind + "%")
                rest = extractAfter(L(j), strlength(ind) + 1);
                if strlength(strtrim(rest)) > 0
                    lead = strlength(rest) - strlength(strip(rest, 'left'));
                    if lead <= hdr, break, end
                end
                body(end+1, 1) = rest; %#ok<AGROW>
                j = j + 1;
            end
            while ~isempty(body) && strlength(strtrim(body(end))) == 0
                body(end) = [];
            end
            nonBlank = body(strlength(strtrim(body)) > 0);
            if isempty(nonBlank), continue, end
            lead = min(strlength(nonBlank) - strlength(strip(nonBlank, 'left')));
            code = extractAfter(pad(body, max(strlength(body))), lead);
            k = k + 1;
            ex(end+1) = struct('key', sprintf('%s#%d', rel, k), 'file', rel, ...
                'line', i, 'title', char(strtrim(tok(3))), ...
                'code', char(strjoin(strip(code, 'right'), newline))); %#ok<AGROW>
        end
    end
end
