function x = collectResiduals(res, satId, obsType, field)
%LSQVCE.ENGINE.COLLECTRESIDUALS  Stack one residual field over the arcs of a stream.
%   x = lsqvce.engine.collectResiduals(res, satId, obsType)
%   x = lsqvce.engine.collectResiduals(res, satId, obsType, field)
%
%   Walks the collected-residual structure returned by
%   LSQVCE.ENGINE.BLOCKACCUMULATOR/residuals and vertically concatenates one field of
%   every arc that matches obsType (and the system satId, unless satId is empty).
%
%   INPUT
%     res      1x1   struct   Residual structure with res.sys(:).sysID and
%                             res.sys(:).obs(:).{obsType, v, w}. Required.
%     satId    1x1   char|string|numeric|[]   System identifier (the sysID of
%                             res.sys(k).sysID; a satellite in GRACE) to select,
%                             or [] to pool across ALL systems. Required (may be []).
%     obsType  1xk   char|string   Observation type to select, e.g. 'pos'.
%                             Required.
%     field    1xk   char|string   Which per-arc field to stack:
%                             'w' whitened residuals W*v (unit variance) |
%                             'v' raw residuals v = l - A*x - B*y (observed
%                             minus computed, original metric), as
%                             LSQVCE.ENGINE.RESIDUALS defines them (default 'w')
%
%   OUTPUT
%     x        Mx1   double   Concatenation of the selected field over all
%                             matching arcs; [] if nothing matches.
%
%   EXAMPLE
%     cfg = struct('nc', 4, 'nl', 2, 'obsTypes', {{'pos', 'kbr'}}, 'arcsPerDay', 2, ...
%                  'mArc', 100, 'dt', 5, 'seed', 1);          % LSQVCE.ENGINE.SYNTHLOADER's data
%     cfg.x_c = randn(4, 1);  cfg.y = containers.Map([1 2], {randn(2, 1), randn(2, 1)});
%     cfg.cov.pos = struct('type', 'diag', 'sigma', 1);
%     cfg.cov.kbr = struct('type', 'diag', 'sigma', 1);
%     acc = lsqvce.engine.BlockAccumulator(4, 'Verbose', false);   % KeepLocal true by default
%     for s = 1:2                                                  % two systems
%         acc.addSystem(s, 2, @(d, ot, a, uo) lsqvce.engine.synthLoader(cfg, s, d, ot, a, uo), 1:2);
%     end
%     sol = acc.solve();
%     res = acc.residuals(sol);
%     w = lsqvce.engine.collectResiduals(res, 2, 'pos');          % system 2, whitened
%     vAll = lsqvce.engine.collectResiduals(res, [], 'kbr', 'v'); % raw, all systems
%
%   ACCURACY
%     Not applicable: the selected field's values are copied unchanged into
%     one column (a vertical concatenation, no arithmetic); which arcs are
%     taken is pinned by count in test_streamUtils
%     (testCollectResidualsFilters). WP-139.
%
%   ERRORS
%     lsqvce:collectResiduals:badRes  res is not a struct with .sys, or its
%                                   arcs carry no such field
%
%   See also LSQVCE.ENGINE.BLOCKACCUMULATOR, LSQVCE.KERNEL.WHITENESSCORR
%
%   Created 2026-07-15 13:40 (CEST, UTC+02:00) with assistance from
%   Claude (Anthropic), model Claude Opus 4.8.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-189 (readability review E-022): the EXAMPLE runs as
%   written (a gate test runs it). With assistance from Claude (Anthropic), model Claude Opus 5.5.
    narginchk(3, 4);
    if nargin < 4 || isempty(field), field = 'w'; end
    field = char(field);
    if ~isstruct(res) || ~isfield(res, 'sys')
        error('lsqvce:collectResiduals:badRes', ...
              'res must be a struct with a .sys field.');
    end

    x = [];
    for iSys = 1:numel(res.sys)
        if ~isempty(satId) && ~isequal(res.sys(iSys).sysID, satId), continue, end
        arcObs = res.sys(iSys).obs;
        % WP-43 (T-03a): the help text promises badRes for an ABSENT FIELD,
        % but a missing field used to surface as a raw MATLAB:nonExistentField
        % from the dynamic access below. The documented id is the contract;
        % fire it here and name the offending field.
        if ~isempty(arcObs) && ~isfield(arcObs, field)
            error('lsqvce:collectResiduals:badRes', ...
                  'the arcs carry no field ''%s'' (expected ''w'' or ''v'').', ...
                  field);
        end
        for iArc = 1:numel(arcObs)
            if strcmp(arcObs(iArc).obsType, obsType)
                x = [x; arcObs(iArc).(field)(:)];         %#ok<AGROW>
            end
        end
    end
end
