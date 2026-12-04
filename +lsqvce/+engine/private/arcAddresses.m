function addr = arcAddresses(st, days, uo)
%ARCADDRESSES  The address (day, obsType, arc) of every arc of one system's days.
%   addr = arcAddresses(st, days, uo)
%
%   The ONE arc enumeration (day -> the loader's meta -> obsTypes -> arcs)
%   behind the arc sweeps of LSQVCE.ENGINE.REDUNDANCY,
%   LSQVCE.ENGINE.STREAMCONTRIBUTION, LSQVCE.ENGINE.VERDICT and
%   LSQVCE.ENGINE.ADJUSTVCEJOINT. It calls the loader's meta ONCE per day, in
%   the order of DAYS, and reads no arc: a sweep that loads arcs between the
%   meta calls passes ONE day per call, so the loader sees the same calls in
%   the same order as an interleaved loop. Arcs are listed in the loops'
%   order: day, then obsType (meta.obsTypes order), then meta.arcs{t}(:).'.
%
%   INPUT
%     st    1x1 struct   a kept store (or a copy) with field .dataFcn, the
%                        loader @(day, obsType, arc, uo)
%     days  1xD double   the days to enumerate (any shape, visited as (:).')
%     uo    1x1 struct   the UserOpt passed to the meta call
%
%   OUTPUT
%     addr  Mx1 struct   one element per arc with fields
%             .day      the day (an element of DAYS)
%             .obsType  char, meta.obsTypes{t}
%             .arc      the arc id, an element of meta.arcs{t}
%
%   EXAMPLE
%     for d = st.dayList(:).'                   % meta interleaved with the loads
%         addr = arcAddresses(st, d, uo);
%         for j = 1:numel(addr)
%             arc = loadArc(st, addr(j).day, addr(j).obsType, addr(j).arc, uo);
%         end
%     end
%
%   See also LOADARC, LSQVCE.ENGINE.REDUNDANCY, LSQVCE.ENGINE.STREAMCONTRIBUTION,
%            LSQVCE.ENGINE.VERDICT, LSQVCE.ENGINE.ADJUSTVCEJOINT
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude (Anthropic), model Claude
%   Opus 5.5 -- WP-191 (readability review C-007).

    days  = days(:).';
    metas = cell(1, numel(days));
    nArc  = 0;
    for di = 1:numel(days)
        metas{di} = st.dataFcn('meta', days(di), [], uo);
        for ot = 1:numel(metas{di}.obsTypes)
            nArc = nArc + numel(metas{di}.arcs{ot});
        end
    end
    % preallocated (WP-37: growing a struct array re-copies it per arc)
    addr = repmat(struct('day', 0, 'obsType', '', 'arc', 0), nArc, 1);
    t = 0;
    for di = 1:numel(days)
        meta = metas{di};
        for ot = 1:numel(meta.obsTypes)
            for a = meta.arcs{ot}(:).'
                t = t + 1;
                addr(t).day     = days(di);
                addr(t).obsType = meta.obsTypes{ot};
                addr(t).arc     = a;
            end
        end
    end
end
