function out = synthLoader(cfg, sat, day, obsType, arcID, opt)
%LSQVCE.ENGINE.SYNTHLOADER  Synthetic ground-truth loader -- and the loader TEMPLATE.
%
%   Bind it as a closure over cfg and the satellite, so the accumulator sees
%   the four-argument signature it expects:
%
%       loader = @(d,ot,a,uo) lsqvce.engine.synthLoader(cfg, satID, d, ot, a, uo);
%       acc.addSystem(satID, nl, loader, days);
%
%   COPY THIS FILE as the starting point for a real loader. The structure --
%   meta call, single-day cache, arc slicing, covariance closure -- is exactly
%   what a GRACE-FO loader needs; only buildDay changes.
%
%   TWO SUPPORTED WAYS TO USE YOUR COPY (both first-class):
%     (1) RAW CLOSURE (this file's pattern). Bind it as the 4-arg closure above
%         and hand it straight to acc.addSystem, or to LSQVCE.ENGINE.ADJUSTBLOCK's
%         struct-array form (.sysID/.nl/.loader). Simplest; no
%         parametrisation pipe (the engines guard it with isfield, so its
%         absence is safe -- see the Loader contract in LSQVCE.ENGINE.MAKELOADER).
%     (2) WRAPPED by LSQVCE.ENGINE.MAKELOADER. Keep your buildDay, pass it as
%         lsqvce.engine.makeLoader(@(d,ot) myBuildDay(...), 'ObservationTypes',...,
%         'Covariance',..., 'NumLocal',..., 'NumCommon',...)
%         to get a full Loader STRUCT with meta/cache plus the optional
%         'CacheDays', 'Priors', 'Scoped' tables and 'CommonParams'/'LocalParams'/
%         'ProcessingOptions' features. Use this when you want those conveniences.
%   Do NOT hand-roll a wrapper named makeLoader in your own code -- that name
%   is taken by LSQVCE.ENGINE.MAKELOADER; call it or bind a raw closure instead.
%
%   CONFIGURATION (cfg)
%     .nc, .nl        parameter counts
%     .x_c            nc x 1  true common parameters
%     .y              containers.Map: sat -> nl x 1 true local parameters
%     .obsTypes       cellstr, e.g. {'pos','kbr'}
%     .arcsPerDay     arcs per (day, obsType)
%     .mArc           rows per arc
%     .dt             sampling interval [s]
%     .cov.(obsType)  covariance spec (see LSQVCE.ENGINE.COVMODEL)
%     .seed           RNG seed
%     .collinear      make two local columns near-collinear (for tests)
%     .collinearEps   how near: 0 = exactly singular
%
%   THE TWO CALL SIGNATURES
%     meta = loader('meta', day, [], opt)   -> .obsTypes, .arcs
%     arc  = loader(day, obsType, arcID, opt)
%
%   WHY THERE IS A CACHE
%     Real design matrices are built per DAY (one integration of the
%     variational equations), but the accumulator consumes them per ARC. The
%     persistent single-day cache bridges that: buildDay runs once per
%     (day, obsType), and the arcs of that day are then sliced out of it.
%     Because the accumulator visits day -> obsType -> arc in order, all arcs
%     of a day are consumed consecutively and only ONE day is ever resident.
%
%     If even one day of A is too large, drop the cache and make buildDay
%     arc-aware: integrate only over the requested arc's epochs. The meta call
%     must then get the arc boundaries from a lightweight scan of the
%     observation timestamps, without touching the design matrix.
%
%   THE CACHE KEY IS A CORRECTNESS ISSUE
%     The key must hold EVERYTHING that changes what buildDay returns. This
%     template keys on (sat, day, obsType, opt.forceModelTag) AND on the WHOLE
%     configuration, compared by value (a containers.Map by its keys and
%     values, so a map changed in place is seen): two runs that differ only in
%     cfg.mArc, cfg.x_c, cfg.cov or any other field never share a day (WP-144:
%     the key held six named fields, and a run differing in mArc was handed
%     the previous run's 400-row arcs). In YOUR copy, keep that rule: when
%     buildDay reads a file, key on the file name and its modification time;
%     when an option in opt alters A or B (empirical accelerations, say), it
%     belongs in the key, or the second pass in LSQVCE.ENGINE.RESIDUALS silently
%     reuses a stale day and sigma0 does not reproduce. A field missed is
%     wrong data with no error; a field too many only costs a rebuild.
%
%   ARC-WISE LOCAL PARAMETERS
%     If the local parameters are per-arc (arc-wise initial state, say), then
%     nl counts ALL arcs of the system and B is mostly zeros. Return B sparse,
%     or the m x (6*nArc) dense block will dominate memory.
%
%   EXAMPLE
%     cfg = struct('nc',6, 'nl',4, 'obsTypes',{{'pos','kbr'}}, ...
%                  'arcsPerDay',2, 'mArc',400, 'dt',5, 'seed',42, ...
%                  'collinear',false, 'collinearEps',1e-7);
%     cfg.x_c = randn(6,1);
%     cfg.y   = containers.Map(1, randn(4,1));
%     cfg.cov.pos = struct('type','arma','ar',[1 -1.6 0.9 -0.25],'ma',1,'sigma',0.7);
%     cfg.cov.kbr = struct('type','diag','sigma',0.2);
%
%     acc = lsqvce.engine.BlockAccumulator(6, 'Backend','qr');
%     acc.addSystem(1, 4, @(d,ot,a,uo) lsqvce.engine.synthLoader(cfg,1,d,ot,a,uo), 1:3);
%     sol = acc.solve();
%     max(abs(sol.x - cfg.x_c))          % recovers the truth
%
%   INPUT
%     cfg      1x1 struct  the synthetic configuration
%     sat      1x1         which system (satellite) to build for
%     day      1x1         day identifier (days and validity windows: MJD,
%                          GPS time; see LSQVCE.TASKDEFINITION)
%     obsType  1xk  char   which stream
%     arcID    1x1         arc index within the day
%     opt      1x1 struct  runtime options
%
%   OUTPUT
%     out  1x1 struct  one batch: .A .B .l .t and the covariance spec
%
%   ACCURACY
%     A generator: its claims are determinism and the declared noise law.
%     The residual pass re-reads the same day, so sigma0 reproduces to 1e-10
%     relative (test_precision (testResidualPassReproducesSigma0)); with an
%     'arma' pos and a 'diag' kbr stream sigma0 = 1 within 0.05 and the
%     whitened residuals have std 1 within 0.08, lags 1-5 inside 2.5/sqrt(n)
%     (test_precision (testSigma0IsUnbiased, testWhitenedResidualsAreWhite)).
%     The 'psd' generator (an AR(200) fit) is not pinned. WP-139.
%
%   ERRORS
%     lsqvce:synthLoader:badArc          the arc index is out of range
%     lsqvce:synthLoader:noNoiseModel    the configuration declares no noise model
%     lsqvce:synthLoader:robustFactors   opt.rowWeights / epochWeights carry factors
%                                        for the arc: the template applies none
%                                        (makeLoader does)
%
%   See also LSQVCE.ENGINE.BLOCKACCUMULATOR, LSQVCE.ENGINE.COVMODEL
%
%   Updated 2026-10-17 (CEST, UTC+02:00), WP-144 (A2): the one-day cache is
%   keyed on the whole configuration by value, and the help states the rule
%   for a copy. With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: the H1 line names the unit
%   in full, lsqvce.engine.synthLoader, as HANDOVER 6.2.1 asks (it read the
%   bare name). With assistance from Claude (Anthropic), model Claude Opus
%   5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-14 (CEST, UTC+02:00), WP-135 (review 3, lane 4): robust
%   factors for an arc are refused (lsqvce:synthLoader:robustFactors) -- the
%   template ignored them while the driver reported them applied. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-09-09 (CEST, UTC+02:00), R6 WP-102 (v6): the internal day
%   is cut into arc CELLS (the v6 day contract; the raw closure's arc slice
%   is a cell pick). With assistance from Claude (Anthropic), model Claude
%   Fable 5.1.
%   Updated 2026-08-31 (CEST, UTC+02:00), R4 G-06 (Level L1): the covariance
%   override is resolved by the package-private APPLYCOVOVERRIDE, so the
%   per-satellite shape LSQVCE.ENGINE.ADJUSTVCEJOINT emits is honoured by this template
%   (it used to read only the flat shape and silently dropped every variance
%   component under adjustVCE). With assistance from Claude (Anthropic),
%   model Claude Fable 5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-40 r2: the 'psd' GENERATION
%   path floors cm.S before psd2acv (the one raw-S call in the toolbox).
%   With assistance from Claude (Anthropic), model Claude Fable 5.
%   Generated with assistance from Claude (Anthropic), model Claude
%   Opus 4.8.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+engine (R4 decision R4-D1,
%   WP-64a): the ENGINE tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, E-001, E-019, Low):
%   every call is qualified (lsqvce.engine.); makeLoader's current option names;
%   the retired plot hooks are no longer named; day refers to TaskDefinition;
%   INPUT names sat as the signature does. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.

    persistent CACHE
    if isempty(CACHE), CACHE = struct('key', '', 'cfg', [], 'D', []); end

    %--------------------------------------------------------------- meta call
    if (ischar(day) || isstring(day)) && strcmp(day, 'meta')
        out.obsTypes = cfg.obsTypes;
        out.arcs     = cell(1, numel(cfg.obsTypes));
        for k = 1:numel(cfg.obsTypes)
            out.arcs{k} = 1:cfg.arcsPerDay;
        end
        return
    end

    %---------------------------------------------------------------- arc call
    % Everything that can change A, B or l belongs in the key (the help's
    % rule): the day's coordinates, the model tag, and the WHOLE configuration
    % by value. WP-144 (A2): the key named six fields of cfg and missed x_c, y,
    % cov, mArc, arcsPerDay, dt and the collinear settings -- reproduced, a run
    % with mArc 2 after one with mArc 400 received 400-row arcs.
    tag  = lsqvce.util.getfielddef(opt, 'forceModelTag', '');
    key  = sprintf('%d|%d|%s|%s', sat, day, obsType, tag);
    snap = cfgSnapshot(cfg);

    if ~strcmp(CACHE.key, key) || ~isequal(CACHE.cfg, snap)
        CACHE.D   = buildDay(cfg, sat, day, obsType);
        CACHE.key = key;                        % the previous day is released here
        CACHE.cfg = snap;
    end
    D = CACHE.D;

    if arcID < 1 || arcID > numel(D.A)
        error('lsqvce:synthLoader:badArc', ...
              'Arc %d does not exist (day %d has %d arcs).', ...
              arcID, day, numel(D.A));
    end

    % WP-135 (review 3, lane 4): the template applies no robust factors --
    % makeLoader does (epochWeights as a nugget before the law, rowWeights
    % after it). A factor meant for this arc was ignored while the driver
    % reported it applied; it is refused instead.
    rk = lsqvce.util.rowWeightKey(lsqvce.util.getfielddef(opt, 'sysID', sat), day, obsType, arcID);
    for f = {'rowWeights', 'epochWeights'}
        if isfield(opt, f{1}) && ~isempty(opt.(f{1})) && isKey(opt.(f{1}), rk)
            error('lsqvce:synthLoader:robustFactors', ...
                  ['opt.%s carries factors for arc %s, which the template does not apply. ' ...
                   'Wrap your buildDay with lsqvce.engine.makeLoader for a robust pass.'], f{1}, rk);
        end
    end

    out.A = D.A{arcID};                         % v6: the cells are the arcs
    out.B = D.B{arcID};
    out.l = D.l{arcID};
    out.t = D.t{arcID};

    % Runtime override of the covariance model, if the caller asked for one.
    % R4 G-06: resolved by the ONE package-private merge, so the per-satellite
    % shape LSQVCE.ENGINE.ADJUSTVCEJOINT emits (opt.covOverride.bySys.(satKey).(obsType))
    % reaches a template-derived loader exactly as it reaches a makeLoader
    % batch. The flat shape opt.covOverride.(obsType) keeps working.
    cm = cfg.cov.(obsType);
    if isfield(opt,'covOverride')
        cm = applyCovOverride(cm, opt.covOverride, obsType, opt, day, arcID);   % R7-13: + the per-arc factor
    end

    [out.Cfcn, out.Wfcn, info] = lsqvce.engine.covModel(cm, out.t, opt);
    out.filterMemory = info.filterMemory;       % the accumulator reads this
    if lsqvce.util.getfielddef(info, 'wholeArc', false)
        out.wholeArc = true;                    % a dense law is whitened whole (WP-125)
        out.filterMemory = numel(out.l);
    end
end

%==========================================================================
function snap = cfgSnapshot(cfg)
%CFGSNAPSHOT  The configuration BY VALUE, for the cache key (WP-144, A2).
%   A containers.Map is a handle: a stored copy of cfg would share it, and a
%   map changed in place would compare equal to its own old state. Each Map
%   field is replaced by its keys and values, so isequal compares contents.
%   INPUT   cfg   1x1 struct  the synthetic configuration
%   OUTPUT  snap  1x1 struct  cfg with every containers.Map field as
%                             struct('keys', {keys}, 'values', {values})
    snap = cfg;
    for f = fieldnames(cfg).'
        v = cfg.(f{1});
        if isa(v, 'containers.Map')
            snap.(f{1}) = struct('keys', {v.keys}, 'values', {v.values});
        end
    end
end

%==========================================================================
function D = buildDay(cfg, sat, day, obsType)
%BUILDDAY  Build one day of design matrix and observations.
%   In a real loader this is where the orbit integration, partial derivatives
%   and observation modelling happen. Everything else in this file is plumbing
%   that carries over unchanged.

    M  = cfg.arcsPerDay * cfg.mArc;

    % Deterministic per-(sat, day, obsType) stream: the loader MUST return the
    % same data on the second pass, or LSQVCE.ENGINE.RESIDUALS cannot reproduce sigma0.
    sd = mod(cfg.seed + 1000*sat + 7*day + 31*sum(double(obsType)), 2^31 - 1);
    rs = RandStream('mt19937ar', 'Seed', sd);

    D.t = (0:M-1).' * cfg.dt;
    D.A = randn(rs, M, cfg.nc);
    D.B = randn(rs, M, cfg.nl);

    % Obs types carry different information about the common parameters.
    switch obsType
        case 'kbr'
            k = 1:min(3, cfg.nc);
            D.A(:,k) = 0.1 * D.A(:,k);
    end

    % Optional near-collinear local columns -> ill-conditioned local block.
    if isfield(cfg,'collinear') && cfg.collinear && cfg.nl >= 2
        D.B(:,end) = D.B(:,end-1) + cfg.collinearEps * randn(rs, M, 1);
    end

    e   = synthNoise(rs, cfg.cov.(obsType), M, cfg.dt);
    y   = cfg.y(sat);
    l   = D.A*cfg.x_c + D.B*y + e;

    % v6 (R6 WP-102): THE CELLS ARE THE ARCS -- cut the day's M rows into
    % arcsPerDay cells of mArc rows each
    A = D.A;  B = D.B;  t = D.t;
    D = struct('A', {cell(1, cfg.arcsPerDay)}, 'B', {cell(1, cfg.arcsPerDay)}, ...
               'l', {cell(1, cfg.arcsPerDay)}, 't', {cell(1, cfg.arcsPerDay)});
    for a = 1:cfg.arcsPerDay
        r = (a-1)*cfg.mArc + (1:cfg.mArc);
        D.A{a} = A(r, :);  D.B{a} = B(r, :);  D.l{a} = l(r);  D.t{a} = t(r);
    end
end

%==========================================================================
function e = synthNoise(rs, cm, M, dt)
%SYNTHNOISE  Draw noise with exactly the covariance the model claims.
%   The burn-in matters: without it the first samples are not stationary and
%   sigma0 comes out slightly below 1, which looks like a bug in the estimator
%   when it is really a bug in the data generator.

    nBurn = 2000;

    switch lower(cm.type)
    case 'diag'
        s = cm.sigma;
        if isscalar(s)
            e = s * randn(rs, M, 1);
        else
            e = s(:) .* randn(rs, M, 1);
        end

    case 'arma'
        a = cm.ar(:).';
        b = lsqvce.util.getfielddef(cm, 'ma', 1);
        w = cm.sigma * randn(rs, M + nBurn, 1);
        e = filter(b, a, w);                    % COLOURING filter: b/a
        e = e(nBurn+1:end);

    case 'psd'
        % Fit a long AR to the PSD and drive it -- exact for AR-type spectra,
        % and a close approximation otherwise.
        % WP-40 r2 (latent-bug fix found while chasing F-15): this is the
        % ONE psd2acv call fed RAW cm.S -- a fed-back or estimated PSD with
        % negative ordinates crashed the GENERATION path while the modelling
        % path (covModel.psdModel) floors. Same floor here.
        Sgen = cm.S(:);
        Sgen(~isfinite(Sgen) | Sgen < 0) = 0;
        Sgen = max(Sgen, 1e-10 * max(Sgen));
        [a, s2] = lsqvce.kernel.levinsonDurbin(lsqvce.kernel.psd2acv(cm.f, Sgen, dt, 201), 200);
        w = sqrt(s2) * randn(rs, M + nBurn, 1);
        e = filter(1, a, w);                    % COLOURING filter: 1/a
        e = e(nBurn+1:end);

    otherwise
        error('lsqvce:synthLoader:noNoiseModel', ...
              'synthLoader cannot generate noise for covariance type ''%s''.', ...
              cm.type);
    end
end
