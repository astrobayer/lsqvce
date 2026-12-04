function f = makeKeyFcn(g)
%MAKEKEYFCN  Resolve a GroupBy spec into a key function f(sysID,obsType,day,arcId).
%   f = makeKeyFcn(g)
%
%   The ONE key-preset definition (WP-38, fixes F-08; rule 3) behind
%   LSQVCE.ENGINE.REDUNDANCY and LSQVCE.ENGINE.STREAMCONTRIBUTION -- previously two
%   verbatim copies that could drift apart, silently breaking the
%   cross-path group identity the streamed Hutchinson denominators depend
%   on (the 'arc' preset is also the keyed-arc identity of
%   LSQVCE.ENGINE.ADJUSTVCEJOINT, WP-34).
%
%   ARGUMENT ORDER: (sysID, obsType, day, arcId) -- the toolbox's one key
%   order, as LSQVCE.UTIL.ARCKEY, LSQVCE.UTIL.ROWWEIGHTKEY and outliers'
%   out.mask (8.0.0; before, arc came before day here). All four arguments are
%   numeric or char, so a swapped call is not refused: keep the order. sysID is
%   the system identifier (a number or a single char).
%
%   INPUT
%     g   char | 1x1 function_handle   preset name ('arc' | 'obsType' |
%          'system' | 'day') or a custom @(sysID,obsType,day,arcId) -> char
%          handle (passed through unchanged)
%
%   OUTPUT
%     f   1x1 function_handle   @(sysID,obsType,day,arcId) -> group key char
%
%   ERRORS
%     lsqvce:makeKeyFcn:badGroupBy   g is neither a handle nor a known
%                                    preset name.
%
%   EXAMPLE
%     f = makeKeyFcn('arc');
%     key = f(71, 'pos', 12, 3);     % system 71, day 12, arc 3: 's71_pos_d12_a3'
%
%   See also LSQVCE.ENGINE.REDUNDANCY, LSQVCE.ENGINE.STREAMCONTRIBUTION,
%            LSQVCE.ENGINE.ADJUSTVCEJOINT
%
%   Created 2026-08-19 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-003; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    if isa(g, 'function_handle')
        f = g;  return
    end
    switch lower(g)
        case 'arc',     f = @(s,ot,d,a) lsqvce.util.arcKey(s, ot, d, a);   % R7-43: the one arc key
        case 'obstype', f = @(s,ot,d,a) sprintf('%s', string(ot));
        case 'system',  f = @(s,ot,d,a) sprintf('s%s', string(s));
        case 'day',     f = @(s,ot,d,a) sprintf('d%s', string(d));
        otherwise
            error('lsqvce:makeKeyFcn:badGroupBy', ...
                ['GroupBy must be ''arc'', ''obsType'', ''system'', ''day'' ' ...
                 'or a function handle (got ''%s'').'], g);
    end
end
