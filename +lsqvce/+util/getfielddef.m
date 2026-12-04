function v = getfielddef(s, f, d)
%LSQVCE.UTIL.GETFIELDDEF  Field value with a default.
%
%   v = LSQVCE.UTIL.GETFIELDDEF(s, f, d) returns s.(f) if s is a struct that has
%   a nonempty field f, and d otherwise.
%
%   Treats an empty field as absent, so 'BatchOverlap',[] means "use the
%   default" rather than "use zero overlap" -- a distinction that matters a lot
%   here, since zero overlap silently destroys accuracy.
%
%   INPUT
%     s  1x1 struct | any  the struct to read; a non-struct yields the default
%     f  1xk  char         field name
%     d  any                the default, returned when s.(f) is absent or empty
%
%   OUTPUT
%     v  any                s.(f) if present and nonempty, otherwise d
%
%   ACCURACY
%     Not applicable: it returns a stored value or the default, unchanged
%     (test_util pins the cases: present, missing, empty, non-struct).
%     WP-139.
%
%   EXAMPLE
%     opt = struct('arOrder', [], 'grid', 2160);
%     p = lsqvce.util.getfielddef(opt, 'arOrder', 30)   % 30: an empty field is absent
%     g = lsqvce.util.getfielddef(opt, 'grid', 1024)    % 2160
%
%   See also LSQVCE.UTIL.MERGESTRUCT, ISFIELD
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-189 (readability review E-022): the EXAMPLE runs as
%   written (a gate test runs it). With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Created 2026-07-19 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Opus 4.8.

    if isstruct(s) && isscalar(s) && isfield(s, f) && ~isempty(s.(f))
        v = s.(f);
    else
        v = d;
    end
end
