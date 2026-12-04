function [arc, uo] = loadArc(st, day, obsType, arcId, uo)
%LOADARC  Load one arc through the system's loader, its address on UserOpt.
%   [arc, uo] = loadArc(st, day, obsType, arcId, uo)
%
%   The ONE arc load of the engine's arc sweeps (LSQVCE.ENGINE.RESIDUALS,
%   LSQVCE.ENGINE.REDUNDANCY, LSQVCE.ENGINE.STREAMCONTRIBUTION,
%   LSQVCE.ENGINE.VERDICT): the address is written onto UserOpt (.obsType,
%   .day, .arc, in that order) and the loader is called ONCE with it. The
%   arc is returned as the loader gave it; a data gap (empty, or no .l) is
%   the caller's to test.
%
%   INPUT
%     st     1x1 struct  a kept store (or a copy) with field .dataFcn
%     day    1x1         the day
%     obsType char       the observation type
%     arcId  1x1         the arc id
%     uo     1x1 struct  the UserOpt to stamp the address on
%
%   OUTPUT
%     arc    the loader's answer for (day, obsType, arcId)
%     uo     1x1 struct  UO with .obsType, .day, .arc set (what the loader got)
%
%   EXAMPLE
%     [arc, uo] = loadArc(st, 12, 'pos', 3, st.uo);
%     if isempty(arc) || ~isfield(arc, 'l') || isempty(arc.l), return, end   % a gap
%
%   See also ARCADDRESSES, ARCBATCHWHITEN
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude (Anthropic), model Claude
%   Opus 5.5 -- WP-191 (readability review C-007).

    uo.obsType = obsType;
    uo.day     = day;
    uo.arc     = arcId;
    arc = st.dataFcn(day, obsType, arcId, uo);
end
