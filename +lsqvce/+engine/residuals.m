function res = residuals(acc, sol, varargin)
%LSQVCE.ENGINE.RESIDUALS  Second pass over the data to compute residuals.
%
%   res = LSQVCE.ENGINE.RESIDUALS(acc, sol, 'Name', value, ...)
%
%   Nothing is retained after accumulation, so residuals require a SECOND
%   SWEEP through the loader. The local parameters are recovered by back-
%   substitution from the stored Schur blocks, then v = l - A*x - B*y is formed
%   arc by arc (sign: observed minus computed, in the loader's original metric;
%   LSQVCE.ENGINE.VERDICT's D.v has the OPPOSITE sign, A*x - l). The loader is
%   called with exactly the same (day, obsType, arc) sequence as during
%   accumulation and MUST return the same data.
%
%   INPUT
%     acc   the LSQVCE.ENGINE.BLOCKACCUMULATOR, constructed with 'KeepLocal', true
%     sol   acc.solve()'s struct (.xLin: GN's linearisation point; .truncation: s0^2's divisor;
%           .sigma0: the A-POSTERIORI sigma0 of the solve, sqrt(sol.s0sq), cross-checked below)
%
%   OPTIONS
%     'Whitened'   true (default)  also return w = W*v (W the arc's whitener,
%                                  W'*W = inv(C); same sign as v), whose sum of
%                                  squares is the quadratic form v'*inv(C)*v
%                                  = v'Pv; false keeps
%                                  e.w out of the series only -- vPv, sigma0
%                                  and rms are the whitened sums either way
%                                  (WP-131)
%     'Collect'    true (default)  return the per-observation residual series.
%                                  Set false for a memory-light sigma0 check.
%     'Verbose'    true (default)
%     'Snoop'      Inf (default)   a finite threshold tests every epoch of every arc for a
%                                  gross error (Baarda's data snooping for a correlated
%                                  law, LSQVCE.KERNEL.EPOCHSNOOP) against the arc's own robust
%                                  scale: .z, .snooped and .scale of the series, one value
%                                  per epoch; the same pass over the data. It needs
%                                  'Collect'. The solution is not changed: the snooped
%                                  epochs are for the caller to exclude in the next fit.
%                                  A prior's pseudo-observations are not tested
%
%   OUTPUT
%     res.sys(k).sysID
%     res.sys(k).y            local parameter estimate
%     res.sys(k).Cyy          its covariance (commons' uncertainty propagated)
%                             -- with THIS pass's s0^2 and the solve's cofactor
%                             when the backend refused a cancellation-destroyed
%                             vPv (sol.s0sq NaN; WP-132)
%     res.sys(k).vPv          v'Pv of this system (= w'*w)
%     res.sys(k).m            number of observations (not the rows of weight 0)
%     res.sys(k).rms          sqrt(vPv/m), in units of sigma0
%     res.sys(k).obs(j)       .obsType .day .arc .t .v .w .nAxis .Cep .excluded (weight 0)
%                             (.v = l - A*x - B*y, original metric, coloured;
%                             .w = W*v, whitened, unit variance, same sign)
%                             (.nAxis, .Cep: the arc's axis count and its
%                             per-epoch error information as the loader
%                             returned them -- the joint estimator's robust
%                             pass descales .v by them, R6 WP-105)
%                             (with 'Snoop': .z the statistic in units of .scale, per epoch,
%                             NaN where not tested; .snooped the epochs beyond the
%                             threshold; [] else)
%                             (.vProbe: the residuals of the probes of
%                             LSQVCE.SOLVELINKEDDAYS, m x P; [] without)
%     res.vPv, res.r, res.s0sq, res.sigma0    recomputed globally (vPv is
%                             v'Pv, r the redundancy, s0sq = v'Pv/r,
%                             sigma0 = sqrt(s0sq) the A-POSTERIORI value) -- WITH
%                             a common prior's pseudo-observations: its
%                             residual |(K x - x0)/sigma|^2 in vPv and its nk
%                             rows in r, as the solve counts them (R7 WP-114,
%                             R7-15; without them every fit with data.priors
%                             warned sigma0Mismatch and blamed the loader)
%     res.prior               [] | .nk .vPv  the common prior's share
%     res.supersedesSol       1x1 logical  true when THESE numbers supersede
%                             sol.vPv/sol.sigma0 (WP-49): either the backend
%                             NaN-poisoned a cancellation-destroyed vPv, or
%                             the two routes disagree beyond 1e-6
%     res.obsType(k)          .obsType .m .vPv .rms
%                             per-obsType QUICK-LOOK: rms = sqrt(vPv/m) in
%                             units of sigma0. Uses m, not the exact
%                             redundancy, so it is biased low by
%                             1 - sqrt(r/m) (negligible when m >> u). Use it
%                             to see "kbr at 1.0, pos at 3.4" before paying
%                             for a full LSQVCE.ENGINE.VCE, not as a variance component.
%
%   WARNINGS
%     lsqvce:residuals:supersedesSol   the accumulated sigma0 is non-finite
%                                      (backend NaN-poisoned it); quote
%                                      res.sigma0/res.vPv instead
%     lsqvce:residuals:sigma0Mismatch  finite but disagreeing routes: the
%                                      loader changed between passes
%
%   ACCURACY
%     res.vPv is the DIRECT sum of squared (whitened) residuals, immune to
%     the l'Pl - n'x cancellation of the accumulated route; the two agree
%     to 1e-10 relative on healthy fixtures (regression-locked,
%     test_precision) and res is the authority when they do not (WP-49).
%
%   THE CONSISTENCY CHECK
%     res.sigma0 must equal sol.sigma0. They are computed by completely
%     different routes -- one from accumulated scalars during the first pass,
%     one from explicit residuals during the second -- so agreement is a strong
%     check that the whole chain is correct. A mismatch is reported as a
%     warning and means one of:
%
%       * the loader is not deterministic (random data selection, a changing
%         option that alters the design matrix between passes)
%       * a cache key in the loader is missing a field that opt varies over
%       * the covariance model was changed between the two calls
%
%     Do not ignore that warning: if the two passes disagree, at least one of
%     them is wrong, and you do not know which.
%
%   READING THE RESIDUALS
%     v  is in the original metric (metres, m/s, ...) and is still COLOURED --
%        plot it to see the physics: unmodelled signal, gaps, manoeuvres.
%     w  is whitened and should be white noise with unit variance. It is the
%        diagnostic that tests the STOCHASTIC model:
%
%          std(w) ~ 1               the noise level is right
%          acf(w) ~ delta           the noise COLOUR is right
%
%        If std(w) is fine but the ACF of w still shows structure, the AR order
%        is too low -- go back to LSQVCE.ENGINE.CHECKPSD and raise it. This is the single
%        most useful plot in the whole toolbox.
%
%   EXAMPLE
%     cfg = struct('nc', 4, 'nl', 2, 'obsTypes', {{'pos', 'kbr'}}, 'arcsPerDay', 2, ...
%                  'mArc', 100, 'dt', 5, 'seed', 1);          % LSQVCE.ENGINE.SYNTHLOADER's data
%     cfg.x_c = randn(4, 1);  cfg.y = containers.Map(1, randn(2, 1));
%     cfg.cov.pos = struct('type', 'diag', 'sigma', 1);
%     cfg.cov.kbr = struct('type', 'diag', 'sigma', 1);
%     acc = lsqvce.engine.BlockAccumulator(4, 'Verbose', false);   % KeepLocal true by default
%     acc.addSystem(1, 2, @(d, ot, a, uo) lsqvce.engine.synthLoader(cfg, 1, d, ot, a, uo), 1:2);
%     sol = acc.solve();
%     res = acc.residuals(sol, 'Verbose', false);
%
%     w = vertcat(res.sys(1).obs.w);
%     lsqvce.util.log.msg('std(w) = %.4f (want 1)\n', std(w));
%
%     wc = w - mean(w);  lags = 0:100;                % base-MATLAB ACF
%     a = arrayfun(@(k) wc(1:end-k).'*wc(1+k:end), lags) / (wc.'*wc);
%     stem(lags, a); yline([-1 1]*1.96/sqrt(numel(w)), 'r--');
%     title('ACF of whitened residuals -- should be white');
%
%   ERRORS
%     lsqvce:residuals:badSol       the solution is not from this accumulator
%     lsqvce:residuals:noStore      nothing was retained; construct the accumulator
%                                   with 'KeepLocal', true
%     lsqvce:residuals:snoopNeedsSeries  'Snoop' together with 'Collect', false
%     lsqvce:residuals:noEpochLaw   'Snoop': an arc's law is no covariance over its epochs (a
%                                   dense whitener, a vector-AR law)
%
%   See also LSQVCE.ENGINE.BLOCKACCUMULATOR, LSQVCE.ENGINE.CHECKPSD
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-002; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-29 (CET, UTC+01:00), WP-210 (Snoop).
%   With assistance from Claude (Anthropic), model Claude Opus 5.6.

arguments
    acc
    sol
end
arguments (Repeating)
    varargin
end
opt = lsqvce.internal.optionsEntry("residuals", string.empty, varargin);
    narginchk(2,inf);

    if ~isstruct(sol) || ~isfield(sol,'x')
        error('lsqvce:residuals:badSol', 'sol must be the struct returned by acc.solve().');
    end

    snoop = opt.Snoop < Inf;
    if snoop && ~opt.Collect
        error('lsqvce:residuals:snoopNeedsSeries', ...
              'Snoop returns its statistic with the residual series: it needs Collect, true.');
    end

    % WP-133 (finding 4): Gauss-Newton rows are increments about sol.xLin (= sol.x):
    % the zero step's residuals (the absolute x as the step: sigma0 623x too large)
    x   = sol.x(:) - lsqvce.util.getfielddef(sol, 'xLin', zeros(size(sol.x(:))));
    linked = lsqvce.util.getfielddef(sol, 'linked', []);     % solveLinkedDays' (WP-212)
    probes = lsqvce.util.getfielddef(linked, 'probe', struct([]));    % its known noise (WP-213)
    ids = acc.systemIDs();
    if isempty(ids)
        error('lsqvce:residuals:noStore', ...
            ['No local blocks were kept. Construct the accumulator with ' ...
             '''KeepLocal'', true.']);
    end

    res = struct('sys', struct([]), 'vPv', 0, 'r', 0, 's0sq', NaN, ...
                 'sigma0', NaN, 'obsType', struct([]));

    vPvTot  = 0;
    mTot    = 0;
    nParTot = numel(x) - numel(probes);        % a probe's column is data, no unknown
    otMap   = containers.Map('KeyType','char','ValueType','any');
    otKeys  = {};

    stageDetail = lsqvce.util.verbosity.detail(opt.Verbose);
    if stageDetail
        % Mirrors the accumulation block: same heading -> day -> line
        % shape, so the SECOND pass over the data reads like the first.
        % Two passes reporting in two different layouts make a log harder
        % to follow than the work actually is.
        lsqvce.util.log.msg('%s', lsqvce.util.verbosity.heading('Compute the residuals'));
    end
    for k = 1:numel(ids)
        st = acc.getStore(ids(k));

        % ---- back-substitution of the local block ------------------------
        if isempty(linked)
            y   = lsqvce.engine.BlockAccumulator.localSolveOf(st, x);   % WP-128: on the factor if kept
            Cyy = acc.localCovariance(ids(k), sol.Cxx, sol.s0sq);   % R7-40: the ONE formula
            yProbe = [];
        else
            [y, Cyy, yProbe] = linkedLocals(linked, ids(k), st.nl, numel(probes));  % WP-212
        end

        S = struct('sysID', ids(k), 'y', y, 'Cyy', Cyy, ...
                   'vPv', 0, 'm', 0, 'rms', NaN, 'obs', struct([]));

        opt.Qll = [];                      % the locals' cofactor, the commons fixed
        if snoop, opt.Qll = acc.localCovariance(ids(k), sparse(acc.nc, acc.nc), 1); end

        uo = st.uo;
        % The readable label travels on UserOpt, published by
        % BlockAccumulator.processSystem, so the SECOND pass over the data
        % labels its lines exactly as the first did. Falls back to the id.
        [sysName, sysIdx] = systemLabel(uo, ids(k), k);
        for d = st.dayList(:).'
            tDay = tic;
            mDay0 = S.m;
            xDay = x;
            if ~isempty(linked)
                xDay(linked.columns) = x(linked.columns) + linked.departure(:, linked.days == d);
            end
            opt.probe = probeOfDay(probes, linked, d, yProbe);
            meta = st.dataFcn('meta', d, [], uo);

            dayType = struct('obsType', {}, 'm', {}, 'seconds', {});
            for ot = 1:numel(meta.obsTypes)
                uo.obsType = meta.obsTypes{ot};
                tType = tic;  mType0 = S.m;

                for a = meta.arcs{ot}(:).'
                    [S, uo, otKeys] = arcPass(st, d, a, uo, xDay, y, S, otMap, otKeys, opt);
                end
                dayType(end+1) = struct('obsType', char(uo.obsType), ...
                                        'm', S.m - mType0, ...
                                        'seconds', toc(tType));   %#ok<AGROW>
            end
            logDay(d, dayType, stageDetail, opt.Verbose, sysIdx, sysName, ids(k), S.m - mDay0, tDay);
        end

        S.rms   = sqrt(S.vPv / max(S.m,1));
        vPvTot  = vPvTot + S.vPv;
        mTot    = mTot   + S.m;
        nParTot = nParTot + lsqvce.engine.BlockAccumulator.localRankOf(st);   % WP-130: the rank

        if isempty(res.sys), res.sys = S; else, res.sys(end+1) = S; end

        if lsqvce.util.verbosity.progress(opt.Verbose)
            % A SUMMARY, and it now says so. It used to open with a bare system
            % id followed by 'm = ... rms(w) = ... |y| = ...', which read like
            % one more per-day line rather than the total for the system.
            lsqvce.util.log.msg('%s', lsqvce.util.verbosity.fieldBlock( ...
                sprintf('Summary for system "%s"', sysName), ...
                {'observations', sprintf('%d', S.m); ...
                 'rms(w)',       sprintf('%.4g', S.rms); ...
                 '|y|',          sprintf('%.4g', norm(y))}));
        end
    end

    res.vPv    = vPvTot;
    % R7 WP-114 (R7-15): the common prior is part of the estimate -- the solve
    % counts its rows in m and its residual in vPv, so this pass does too
    res.prior = [];
    nk = 0;
    if ~isempty(acc.prior)
        res.prior = struct('nk', acc.prior.nk, 'vPv', acc.prior.vPv(x));
        vPvTot = vPvTot + res.prior.vPv;  res.vPv = vPvTot;  nk = acc.prior.nk;
    end
    if ~isempty(linked)                        % the departures' prior: as many rows as unknowns
        vPvTot = vPvTot + linked.priorVPv;  res.vPv = vPvTot;
    end
    % WP-133: + a ridge's defect (the solve counts it); / the joint hard solution's tau
    res.r      = mTot + nk - nParTot + acc.regularisationDefect();
    res.s0sq   = vPvTot / max(res.r, 1) / lsqvce.util.getfielddef(sol, 'truncation', 1);
    res.sigma0 = sqrt(res.s0sq);

    % WP-132 (review low 19): a backend that refused a cancellation-destroyed
    % vPv returns s0sq = NaN and with it Cxx = NaN * Q, so every Cyy above was
    % NaN while THIS pass repairs s0sq. Rescale the solve's own cofactor by it.
    if ~isfinite(sol.s0sq) && isfinite(res.s0sq)
        Cxx = res.s0sq * acc.commonCofactor();
        for k = 1:numel(res.sys)
            res.sys(k).Cyy = acc.localCovariance(res.sys(k).sysID, Cxx, res.s0sq);
        end
    end

    % ---- per-obsType sigma0 QUICK-LOOK -------------------------------------
    % rms = sqrt(vPv/m) uses m, not the exact redundancy r, so it is biased
    % LOW by exactly 1 - sqrt(r/m) -- negligible at high redundancy (measured
    % < 2% at u/m ~ 2e-3, v4verify.py) but real for small groups. It costs
    % nothing and tells you "kbr at 1.02, pos at 3.4" BEFORE you decide to pay
    % for a full LSQVCE.ENGINE.VCE. It is a triage number, not a variance component.
    res.obsType = obsTypeTable(res.obsType, otMap, otKeys);

    logSummary(res, opt.Verbose);

    res = crossCheck(res, sol);
end

%==========================================================================
function [y, Cyy, yProbe] = linkedLocals(linked, sysID, nl, nProbe)
%LINKEDLOCALS  The local parameters (nl x 1) of one system and their covariance from
%   lsqvce.solveLinkedDays, day by day; between two days Cyy holds zeros (not computed).
%   yProbe (nl x nProbe): those of the probes.
    y = zeros(nl, 1);  Cyy = zeros(nl);  yProbe = zeros(nl, nProbe);
    for L = linked.locals(arrayfun(@(q) isequal(q.sysID, sysID), linked.locals))
        y(L.localIdx) = L.y;
        Cyy(L.localIdx, L.localIdx) = L.Cyy;
        if nProbe > 0, yProbe(L.localIdx, :) = L.yProbe; end
    end
end

%==========================================================================
function p = probeOfDay(probes, linked, day, yProbe)
%PROBEOFDAY  The probes' parameters on one day: .x (nc x P) and .y (nl x P); [] without probes.
    p = [];
    if isempty(probes), return, end
    X = [probes.x];
    for q = 1:numel(probes)
        X(linked.columns, q) = X(linked.columns, q) + probes(q).departure(:, linked.days == day);
    end
    p = struct('x', X, 'y', yProbe);
end

%==========================================================================
function [sysName, sysIdx] = systemLabel(uo, sysID, k)
%SYSTEMLABEL  The readable label of system sysID (k-th kept) for the log:
%   uo.systemName if set, else the id; sysIdx the numeric id, else k.
    sysName = char(string(sysID));
    if isfield(uo, 'systemName') && ~isempty(uo.systemName)
        sysName = char(uo.systemName);
    end
    if isnumeric(sysID) && isscalar(sysID)
        sysIdx = double(sysID);
    else
        sysIdx = k;
    end
end

%==========================================================================
function T = obsTypeTable(T, otMap, otKeys)
%OBSTYPETABLE  Append one quick-look row per observation type, in first-seen
%   order otKeys, to T: m, vPv and rms = sqrt(vPv/m) from the map otMap.
%   OUTPUT T the extended struct array (res.obsType).
    for k = 1:numel(otKeys)
        g = otMap(otKeys{k});
        e = struct('obsType', otKeys{k}, 'm', g.m, 'vPv', g.vPv, ...
                   'rms', sqrt(g.vPv / max(g.m, 1)));
        if isempty(T), T = e;
        else,          T(end+1) = e; end       %#ok<AGROW>
    end
end

%==========================================================================
function logSummary(res, verbose)
%LOGSUMMARY  The residual pass's titled summary block (per-obsType rows, v'Pv,
%   the redundancy r, sigma0), printed at progress level.
    if lsqvce.util.verbosity.progress(verbose)
        % A TITLED BLOCK, like every other summary. It used to put the title in
        % the LABEL COLUMN with 'vtv = ...' on the same line, and then indent the
        % per-type rows by that column's width to line up under it -- so the
        % section had no title line of its own and everything sat 21 characters
        % to the right of every other block on screen.
        lsqvce.util.log.msg('%s', lsqvce.util.verbosity.heading('Residuals'));
        for k = 1:numel(res.obsType)
            e = res.obsType(k);
            lsqvce.util.log.msg('%s', lsqvce.util.verbosity.labelledRow(e.obsType, ...
                sprintf('%7d obs   rms(w) = %.4f', e.m, e.rms)));
        end
        % v'Pv spelled out (the label used to read 'vtv', which means nothing to
        % a reader). It is the WEIGHTED sum of squares -- w is the whitened
        % residual, so w'w = v'Pv -- and it is the numerator of sigma0^2.
        lsqvce.util.log.msg('%s', lsqvce.util.verbosity.labelledRow( ...
            'weighted sum of squares v''Pv', sprintf('%.8g', res.vPv)));
        lsqvce.util.log.msg('%s', lsqvce.util.verbosity.labelledRow( ...
            'redundancy r', sprintf('%d', res.r)));
        lsqvce.util.log.msg('%s', lsqvce.util.verbosity.labelledRow( ...
            'sigma0', sprintf('%.8g', res.sigma0)));
    end
end

%==========================================================================
function res = crossCheck(res, sol)
%CROSSCHECK  Cross-check this pass's sigma0 against the accumulation's: sets
%   res.supersedesSol and warns lsqvce:residuals:supersedesSol (the solve's
%   sigma0 is non-finite) or lsqvce:residuals:sigma0Mismatch (beyond 1e-6).
    % WP-49: three outcomes, each named. (1) The accumulated sigma0 is
    % NON-FINITE -- the backend NaN-poisoned a cancellation-destroyed vPv;
    % this pass's number SUPERSEDES it (that is the documented repair path,
    % and the old relative-difference test was BLIND to NaN: |x - NaN| > tol
    % is false). (2) Finite but mismatched beyond 1e-6 -- the loader did not
    % return the same data. (3) Agreement -- nothing to say.
    res.supersedesSol = false;
    if ~isfinite(sol.sigma0)
        res.supersedesSol = true;
        lsqvce.util.log.warn('lsqvce:residuals:supersedesSol', ...
            ['The accumulated sigma0 is %g -- the backend refused a ' ...
             'cancellation-destroyed v''Pv rather than return a wrong ' ...
             'plausible number. THIS pass recomputed it honestly: ' ...
             'sigma0 = %.8g, vPv = %.8g. QUOTE res.sigma0/res.vPv, not ' ...
             'sol.sigma0/sol.vPv. To avoid the problem entirely, use ' ...
             '''Backend'',''qr''.'], sol.sigma0, res.sigma0, res.vPv);
    else
        rel = abs(res.sigma0 - sol.sigma0) / max(sol.sigma0, realmin);
        if rel > 1e-6
            res.supersedesSol = true;
            lsqvce.util.log.warn('lsqvce:residuals:sigma0Mismatch', ...
                ['sigma0 from the residual pass (%.8g) disagrees with the ' ...
                 'accumulation (%.8g), relative difference %.2e. The two are ' ...
                 'computed by independent routes, so a mismatch means the loader ' ...
                 'did NOT return the same data on the second pass. Check for ' ...
                 'non-deterministic data selection, or a cache key that is missing ' ...
                 'a field that opt varies over.'], res.sigma0, sol.sigma0, rel);
        end
    end
end

%==========================================================================
function [S, uo, otKeys] = arcPass(st, d, a, uo, x, y, S, otMap, otKeys, opt)
%ARCPASS  One arc of the residual pass: load it (its address on UO), form its
%   residuals and fold them into the system's sums S, the per-obsType map
%   otMap (a handle, updated in place) and, if opt.Collect, S.obs. A data gap
%   leaves S and otKeys unchanged. OUTPUT the updated S, uo and otKeys.
    [arc, uo] = loadArc(st, d, uo.obsType, a, uo);
    if isempty(arc) || ~isfield(arc,'l') || isempty(arc.l)
        return
    end

    [v, w] = arcResiduals(arc, x, y, uo);
    % WP-133: rows of weight 0 keep their place, not the solve's count
    ex  = lsqvce.util.getfielddef(arc, 'excluded', []);  nEx = nnz(ex);

    S.vPv = S.vPv + w.'*w;
    S.m   = S.m   + numel(v) - nEx;

    if ~otMap.isKey(uo.obsType)
        otMap(uo.obsType) = struct('m', 0, 'vPv', 0);
        otKeys{end+1} = uo.obsType;
    end
    g = otMap(uo.obsType);
    g.m   = g.m + numel(v) - nEx;
    g.vPv = g.vPv + w.'*w;
    otMap(uo.obsType) = g;                     % a containers.Map: the caller's map

    if opt.Collect
        e = struct('obsType', uo.obsType, 'day', d, 'arc', a, ...
                   't', lsqvce.util.getfielddef(arc,'t',[]), ...
                   'nAxis', lsqvce.util.getfielddef(arc, 'nAxis', 1), ...   % R6 WP-105
                   'Cep', lsqvce.util.getfielddef(arc, 'Cep', []), ...
                   'excluded', logical(ex(:)), ...                       % WP-133
                   'v', v, 'w', [], 'z', [], 'snooped', [], 'scale', [], 'vProbe', []);   % WP-210, WP-213
        if ~isempty(opt.probe), e.vProbe = -arc.A * opt.probe.x - arc.B * opt.probe.y; end
        if opt.Whitened, e.w = w; end
        if opt.Snoop < Inf && ~lsqvce.util.priorStream.is(char(string(uo.obsType)))
            [e.z, e.snooped, e.scale] = snoopArc(arc, v, opt.Qll, uo, opt.Snoop);
        end
        if isempty(S.obs), S.obs = e; else, S.obs(end+1) = e; end
    end
end

%==========================================================================
function logDay(d, dayType, stageDetail, verbose, sysIdx, sysName, sysID, mDay, tDay)
%LOGDAY  The residual pass's log of one day of one system: one line per
%   observation type at detail level, else one progress line (mDay
%   residuals, the time since tic tDay).
    if stageDetail
        % One line per observation type, identical in shape to the
        % accumulation block. The previous form collapsed all types into
        % ONE line per day, so a system with three streams appeared to
        % have one -- and it passed the count into the obsType slot, so
        % the line read: type "4200 residual(s)" for "1".
        lsqvce.util.log.msg('%s', lsqvce.util.verbosity.dayLine(d));
        for t = 1:numel(dayType)
            lsqvce.util.log.msg('%s', lsqvce.util.verbosity.typeLine( ...
                sysIdx, t, dayType(t).obsType, sysName, ...
                sprintf('%d obs', dayType(t).m), dayType(t).seconds));
        end
    elseif lsqvce.util.verbosity.progress(verbose)
        lsqvce.util.log.msg('%ssystem %s, day %s : %d residual(s)   %.2f s\n', ...
            lsqvce.util.verbosity.banner('Residuals'), string(sysID), string(d), ...
            mDay, toc(tDay));
    end
end

%==========================================================================
function [v, w] = arcResiduals(arc, x, y, uo)
%ARCRESIDUALS  Residuals of one arc, batched exactly as in accumulation.

    m = size(arc.A,1);
    v = arc.l(:) - arc.A*x - arc.B*y;      % raw residuals, original metric
    w = v;                                 % overwritten below when the arc has a law
    % WP-131: always whitened -- res.vPv / sigma0 / rms are the WEIGHTED sums the
    % solve formed; 'Whitened', false made them the raw ones, then warned
    % sigma0Mismatch and set supersedesSol. The option governs only e.w now.

    hasW = isfield(arc,'Wfcn') && ~isempty(arc.Wfcn);
    hasC = isfield(arc,'Cfcn') && ~isempty(arc.Cfcn);
    hasM = isfield(arc,'W')    && ~isempty(arc.W);

    if ~(hasW || hasC || hasM)
        return                              % unit weights: w = v
    end

    % R6 WP-91 (E-09): the residual is whitened by the ONE iterator
    % arcBatchWhiten (engine-private) -- the same batch bounds, overlap and
    % whole-epoch rounding as accumulation -- on an arc whose design blocks
    % are empty and whose "observation" is v (what the old loop passed to
    % Wfcn as ze, ze, v(idx): byte-identical).
    av = struct('A', zeros(m, 0), 'B', zeros(m, 0), 'l', v);
    for f = {'Wfcn', 'Cfcn', 'W', 'filterMemory', 'nAxis', 'wholeArc'}
        if isfield(arc, f{1}), av.(f{1}) = arc.(f{1}); end
    end
    w = zeros(m,1);
    arcBatchWhiten(av, uo, @keepWhitened);

    function keepWhitened(rows, keep, ~, ~, lb)
        w(rows) = lb(keep);
    end
end
