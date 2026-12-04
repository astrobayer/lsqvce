function key = rowWeightKey(sysID, obsType, day, arcId)
%LSQVCE.UTIL.ROWWEIGHTKEY  The one key convention for per-arc row weights.
%   key = lsqvce.util.rowWeightKey(sysID, obsType, day, arcId)
%
%   'sysID|obsType|day|arcId' as char, used by lsqvce.engine.adjustRobust
%   (writer) and lsqvce.engine.makeLoader (reader) for the containers.Map of
%   IRLS weight factors (R5 M2 round 2b). One definition, so the two sides
%   can never disagree on formatting: an integer-valued number prints with
%   %d (exact up to 2^53, the format the loader's day cache uses), any other
%   number with %.17g (round-trip exact), a char/string verbatim. The
%   arguments come in the toolbox's one key order (sysID, obsType, day, arcId),
%   as LSQVCE.UTIL.ARCKEY, the GroupBy key functions and outliers' out.mask
%   (8.0.0; before, day came before obsType).
%
%   INPUT   sysID double|char;  obsType char/string;  day 1x1 double;
%           arcId 1x1 double|char
%   OUTPUT  key 1xK char
%   ACCURACY
%           Not applicable: exact string formatting -- integers print with
%           %d, other numbers with %.17g (round-trip exact; R7-06: %g kept
%           six digits and merged day ids). WP-139.
%   ERRORS  none of its own
%   EXAMPLE
%       k1 = lsqvce.util.rowWeightKey(1, 'kbr', 59396, 3)      % '1|kbr|59396|3'
%       k2 = lsqvce.util.rowWeightKey(1, 'kbr', 20260901, 3)   % '1|kbr|20260901|3'
%
%   See also LSQVCE.ENGINE.ADJUSTROBUST, LSQVCE.ENGINE.MAKELOADER
%
%   Created 2026-09-02 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.1 -- R5 Level M2, WP-81 round 2b.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-003; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
    key = sprintf('%s|%s|%s|%s', asText(sysID), char(obsType), asText(day), asText(arcId));
end

function s = asText(v)
    if isnumeric(v) || islogical(v)
        v = double(v);
        if v == round(v) && abs(v) < 2^53
            s = sprintf('%d', v);
        else
            s = sprintf('%.17g', v);
        end
    else
        s = char(v);
    end
end
