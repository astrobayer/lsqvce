function red = redundancy(acc, sol, opt)
%LSQVCE.ENGINE.REDUNDANCY  Per-group and per-observation redundancy, exactly.
%
%   red = LSQVCE.ENGINE.REDUNDANCY(acc, sol, 'Name', value, ...)
%
%   A second pass over the data that computes, for every observation,
%
%       h_i = a_i' inv(N) a_i        leverage
%       r_i = 1 - h_i                partial redundancy
%
%   and aggregates r_i into groups. This is the machinery behind LSQVCE.ENGINE.VCE and
%   LSQVCE.ENGINE.OUTLIERS -- both are just different uses of the same numbers, so they
%   share one data pass.
%
%   INPUT
%     acc      1x1 lsqvce.engine.BlockAccumulator   after solve
%     sol      1x1 struct                            its solution (x, Cxx, s0sq)
%     (sol.sigma0 is not read here; red.group(k).sigma0 below is a PER-GROUP
%     a-posteriori value, not the solve's sigma0.)
%     Name, Value                                    the OPTIONS below
%
%   OPTIONS
%   (WP-39 stage (b): canonical UpperCamelCase names below; legacy
%   casings still match -- MATLAB NV semantics -- and enum VALUES are
%   case-sensitive lowercase.)
%     'GroupBy'    'arc' (default) | 'obsType' | 'system' | 'day' | function handle
%                  @(sysID, obsType, arc, day) -> group key (numeric or string)
%     'MinRedundancy'  per-GROUP threshold on r_g (not the per-observation r_i
%                  of LSQVCE.ENGINE.OUTLIERS): r_g below this marks a group small: red.smallGroups lists
%                  it always, and with Verbose on lsqvce:redundancy:smallGroup
%                  warns (default 50; WP-134: the help promised a warning that
%                  only Verbose gave, and every internal caller runs quiet)
%     'Collect'    also return the per-observation h and r (default true)
%     'Verbose'    default true
%     'Parallel'   'serial' | 'parfor' | 'spmd'. Default: the accumulator's
%                  'Parallel' option. The pass is parallel OVER ARCS: the
%                  block cofactor (one commons factor, the local blocks) is
%                  built once and broadcast,
%                  then each arc-task runs independently and the partial sums
%                  are reduced in task order (proven exact in
%                  validation/v4verify.py). This is THE pass to parallelise:
%                  at global SH d/o 90 it is ~4 h serial per Helmert
%                  iteration; with 16 workers plausibly 30-40 min. 'spmd'
%                  reduces on the workers (multi-node) and forces
%                  'Collect', false.
%     'TraceMethod' 'exact' (default) | 'hutchinson'. 'exact' computes the
%                  redundancies from the per-arc leverage below (exact,
%                  O(nc^2)/arc). 'hutchinson' ALSO runs the streamed Monte-Carlo
%                  trace estimator of Ellmer (2018, 6.5.6) via
%                  LSQVCE.ENGINE.STREAMCONTRIBUTION and returns it in red.traceEstimate. EXPERIMENTAL and OPT-IN: the
%                  exact per-group r_g remain authoritative (the estimator gives
%                  a per-group scalar only, not the per-observation r_i the
%                  snooping and the sum(r)=m-u identity need). Intended as an
%                  accelerator/cross-check at very large nc; read the accuracy
%                  caveat in LSQVCE.ENGINE.BLOCKCOFACTOR.
%     'Probes'     1x1  number of Hutchinson probes Z, a COUNT (default 100;
%                  LSQVCE.ENGINE.TRACEESTIMATE's 'Probes' is a probe BLOCK instead).
%     'TraceSeed'  1x1  RNG seed for reproducible probes (default []).
%
%   OUTPUT
%     red.group(k).key       group identifier
%     red.group(k).m         observations in the group
%     red.group(k).r         redundancy r_g = sum(r_i)
%     red.group(k).vtv       v'Pv of the group ('vtv' is the code's name for v'Pv)
%     red.group(k).tcc       common trace tr(inv(N) N_g^cc), the same quantity
%                            as STREAMCONTRIBUTION's .trace: the group's share
%                            of the common solution (sums to nc over the data,
%                            less what a common prior absorbs, tr(N^-1 K'K))
%     red.group(k).s0sq      vtv / r = v'Pv / r_g -- the variance component of this group
%     red.group(k).sigma0    sqrt(s0sq), the group's a-posteriori sigma0
%     red.obs(j)             one record per ARC, if Collect: .sysID .obsType
%                            .day .arc .key, and column vectors over its rows
%                            .h, .r (per-observation) and .v, the WHITENED
%                            residual W*(l - A*x - B*y) (sign: observed minus
%                            computed, like LSQVCE.ENGINE.RESIDUALS)
%     red.rTotal             sum over all groups
%     red.priorRedundancy    r_K of a common prior's nk rows (0 without one)
%     red.check              |sum(r_g) + r_K - (m + nk - u)|, must be ~0
%     red.smallGroups        1 x K cell  the keys of the groups with r_g <
%                            MinRedundancy (WP-134)
%     red.traceEstimate      present only with 'TraceMethod','hutchinson': a
%                            struct (.value / .expected / .se / .relSE, 1 x G;
%                            .relErr, .probes, .seedUsed, .note; .relSE is
%                            STREAMCONTRIBUTION's .relse, .seedUsed its
%                            .seedUsed) -- the streamed
%                            Hutchinson estimate of every group's tr(N^-1 N_g)
%                            (LSQVCE.ENGINE.STREAMCONTRIBUTION) against the exact
%                            .tcc: what the probes cost on THIS adjustment's
%                            conditioning (WP-134; it estimated tr(I) = nc, which
%                            Rademacher probes return exactly, so it checked
%                            nothing but chol's rounding)
%
%   THE GLOBAL CHECK
%     sum(r_i) over ALL observations must equal m - u exactly. This is the
%     strongest available test that the block-arrow inverse algebra is right,
%     and it is verified on every call. A nonzero red.check means something is
%     structurally wrong -- do not trust the variance components.
%
%   COST -- KNOW THIS BEFORE YOU RUN IT
%     One pass costs O(nc^3/3) + O(m*nc^2/2), i.e. about the SAME as one
%     accumulation pass. Measured, at 25 GFLOP/s:
%
%       regional mascon    nc=300    m=2e6      ~4 s
%       regional (large)   nc=2000   m=2e6      ~3 min
%       global SH d/o 60   nc=3721   m=1e7      ~45 min
%       global SH d/o 90   nc=8281   m=1e7      ~4 h
%       global SH d/o 120  nc=14641  m=1e7      ~12 h
%
%     So VCE roughly DOUBLES the cost per Helmert iteration, and you need 2-4
%     iterations. That is the honest price of exact per-arc redundancy. It is
%     not reducible by a stochastic estimator -- that was tried and gives
%     20-50% error on realistically conditioned normals (see LSQVCE.ENGINE.BLOCKCOFACTOR).
%
%   CHOOSING THE GROUP
%     'arc' is the default and the physically meaningful unit: an arc is a
%     contiguous data span whose noise level genuinely can differ from its
%     neighbours. Do NOT group by batch -- a batch is an artefact of BatchSize,
%     chosen for computational reasons, and grouping by it makes your variance
%     components depend on a tuning parameter.
%
%     If arcs are short, r_g gets small and the variance component gets noisy:
%     its relative precision is sqrt(2/r_g). At r_g = 50 that is 20%. Pool to
%     'obsType' or 'day' in that case; the warning fires automatically.
%
%   EXAMPLE
%     sol = acc.solve();
%     red = lsqvce.engine.redundancy(acc, sol, 'GroupBy', 'arc');
%     disp(red.check)                             % must be ~1e-9
%
%     for k = 1:numel(red.group)
%         g = red.group(k);
%         lsqvce.util.log.msg('%-16s r=%8.1f  sigma=%.4f\n', string(g.key), g.r, g.sigma0);
%     end
%
%   ACCURACY
%     The exact path (default): per-group r and vtv equal an independent
%     brute-force pass over the rebuilt normals to 1e-9 relative and
%     sum(r_i) = m - u to 1e-8 (test_parallel
%     (testRedundancyMatchesIndependentBruteForce)); red.check < 1e-8 at
%     cond(B) = 1.3e8 (test_reliability
%     (testCofactorOfAnIllConditionedLocalBlockIsExact)). s0sq is a
%     statistical estimate, relative precision sqrt(2/r_g); 'hutchinson'
%     adds a probe estimate (LSQVCE.ENGINE.STREAMCONTRIBUTION). WP-139.
%
%   ERRORS
%     lsqvce:makeKeyFcn:badGroupBy  the grouping key is not a known name or
%                   handle (WP-38: the one shared key resolver)
%     lsqvce:redundancy:noStore     nothing was retained; construct the
%                   accumulator with 'KeepLocal', true
%
%   IDENTIFIERS ALSO RAISED (R5 M1, documented = raised; audit check 20)
%     lsqvce:redundancy:hutchFailed              [warning] the Hutchinson cross-check threw; exact r_g unaffected
%     lsqvce:redundancy:hutchinsonExperimental   [warning] 'TraceMethod','hutchinson' is EXPERIMENTAL
%     lsqvce:redundancy:identityViolated         [warning] sum(r_i) + r_prior differs from m + nk - u
%     lsqvce:redundancy:smallGroup               [warning] some group has r_g < MinRedundancy (Verbose only)
%     lsqvce:redundancy:spmdNoCollect            [warning] 'spmd' returns no per-observation h/r/v; Collect forced
%
%   See also LSQVCE.ENGINE.BLOCKCOFACTOR, LSQVCE.ENGINE.VCE, LSQVCE.ENGINE.OUTLIERS, LSQVCE.ENGINE.RESIDUALS
%
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-134 (review 3 lows): the
%   'hutchinson' check compares the streamed per-group traces with the exact
%   ones (it estimated tr(I)); red.smallGroups reports the small groups
%   without Verbose. With assistance from Claude (Anthropic), model Claude
%   Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-133: rows of weight 0
%   (arc.excluded) carry no redundancy and no count; the identity adds the
%   ridge's defect of a regularised local block. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-130: the identity's u counts a
%   rank-deficient local block by its rank (BlockAccumulator.localRankOf). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-12 (CEST, UTC+02:00), WP-125: group(k).tcc, the common trace
%   tr(inv(N) N_g^cc) of the group. With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.
%   Updated 2026-10-11 (CEST, UTC+02:00), R7 WP-114 (R7-15): the identity counts a common
%   prior (red.priorRedundancy). With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-11 (CEST, UTC+02:00), R7 WP-86 part 3 (R7-24): the
%   leverage comes from lsqvce.engine.BlockCofactor -- one commons factor
%   broadcast, not one per system (leverage / leverageBlocks retired). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-39 stage (b) (F-07): typed
%   `arguments` signature, canonical UpperCamelCase option names (legacy
%   casings keep matching; enum VALUES case-sensitive lowercase). With
%   assistance from Claude (Anthropic), model Claude Fable 5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-38 (fixes F-08): the key
%   presets and the batch-and-whiten skeleton live in the ONE private
%   makeKeyFcn / arcBatchWhiten (byte-identical numerics; the GroupBy
%   error id is now lsqvce:makeKeyFcn:badGroupBy). With assistance from
%   Claude (Anthropic), model Claude Fable 5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-37: the arc-task enumeration
%   caches the meta calls and PREALLOCATES the task array (the old
%   tasks(end+1) growth copied O(nTask^2)). With assistance from Claude
%   (Anthropic), model Claude Fable 5.
%   Generated with assistance from Claude (Anthropic), model Claude
%   Opus 4.8.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+engine (R4 decision R4-D1,
%   WP-64a): the ENGINE tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-001, A-002,
%   A-004, A-018, D-001, D-002, E-015, E-019, E-025): per-group sigma0, v'Pv, the
%   sign of v, MinRedundancy's scope, the Hutchinson path and the remedy stated;
%   the IDENTIFIERS lines are plain causes. With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.
arguments
    acc
    sol
    opt.GroupBy = 'arc'
    opt.MinRedundancy (1,1) double {mustBePositive} = 50
    opt.Collect (1,1) logical = true
    opt.Verbose (1,1) logical = true
    opt.Parallel (1,1) string {mustBeMember(opt.Parallel, ["","serial","parfor","spmd"])} = ""
    opt.TraceMethod (1,1) string {mustBeMember(opt.TraceMethod, ["exact","hutchinson"])} = "exact"
    opt.Probes (1,1) double {mustBeInteger, mustBePositive} = 100
    opt.TraceSeed double {mustBeScalarOrEmpty} = []
end

    narginchk(2,inf);

    % WP-39 stage (b): typed `arguments` signature (canonical UpperCamel;
    % NAME matching case-insensitive per MATLAB semantics; enum VALUES
    % case-sensitive lowercase). Lowercase mapping keeps the body untouched.
    o = struct('groupBy', opt.GroupBy, 'minRedundancy', opt.MinRedundancy, ...
               'collect', opt.Collect, 'verbose', opt.Verbose, ...
               'parallel', char(opt.Parallel), ...
               'traceMethod', char(opt.TraceMethod), 'probes', opt.Probes, ...
               'traceSeed', opt.TraceSeed);

    useHutch = strcmpi(o.traceMethod, 'hutchinson');
    if useHutch
        % The exact per-arc path yields per-OBSERVATION r_i (needed for snooping,
        % the sum(r_i)=m-u identity, and the (w,r) diagnostics); the Hutchinson
        % estimator a per-GROUP trace only, so it runs as an opt-in cross-check
        % beside the exact r_g, which remain authoritative (red.traceEstimate).
        lsqvce.util.log.warn('lsqvce:redundancy:hutchinsonExperimental', ...
            ['''TraceMethod'',''hutchinson'' is EXPERIMENTAL: the exact per-arc ' ...
             'redundancies are still computed and remain authoritative; the ' ...
             'streamed Hutchinson estimate of every group''s common trace is returned ' ...
             'in red.traceEstimate against the exact one. See ' ...
             'LSQVCE.ENGINE.STREAMCONTRIBUTION and the accuracy note in ' ...
             'LSQVCE.ENGINE.BLOCKCOFACTOR.']);
    end

    % the execution mode: explicit option > accumulator option > serial
    mode = lower(o.parallel);
    if isempty(mode)
        mode = lower(lsqvce.util.getfielddef(acc.opt, 'Parallel', 'serial'));
    end
    thr = lsqvce.util.getfielddef(acc.opt, 'ParallelThreshold', 8);

    if strcmp(mode, 'spmd') && o.collect
        lsqvce.util.log.warn('lsqvce:redundancy:spmdNoCollect', ...
            ['''spmd'' reduces on the workers, so per-observation h/r/v are ' ...
             'not shipped back. Forcing ''Collect'', false. Use ''parfor'' ' ...
             'if you need the per-observation series.']);
        o.collect = false;
    end

    keyFcn = makeKeyFcn(o.groupBy);

    x   = sol.x(:);
    ids = acc.systemIDs();
    if isempty(ids)
        error('lsqvce:redundancy:noStore', ...
              'Construct the accumulator with ''KeepLocal'', true.');
    end

    % ---- phase 1: the broadcast state (serial, cheap) ---------------------
    % The cofactor is the ONLY O(nc^3)/O(nl^3) work: ONE commons factor and
    % each system's local blocks (lsqvce.engine.BlockCofactor, WP-86 part 3 --
    % before, every system carried its own copy of the nc x nc factor and the
    % nc x nl products, nSys x 0.7 GB at a GRAVFIRE month). Broadcast to every
    % task; the accumulator itself is NEVER captured by a task: only Q, these
    % plain arrays and the loader.
    Q       = lsqvce.engine.BlockCofactor.fromAccumulator(acc);
    nSys    = numel(ids);
    stores  = cell(nSys, 1);
    ys      = cell(nSys, 1);
    nParTot = numel(x);
    for k = 1:nSys
        st        = acc.getStore(ids(k));
        ys{k}     = lsqvce.engine.BlockAccumulator.localSolveOf(st, x);   % WP-128
        stores{k} = struct('sysID', st.sysID, 'dataFcn', st.dataFcn, ...
                           'uo', st.uo, 'dayList', st.dayList);
        nParTot   = nParTot + lsqvce.engine.BlockAccumulator.localRankOf(st);   % WP-130: the rank
    end

    % ---- phase 2: enumerate the independent arc-tasks (meta calls only) ---
    % WP-37 (hot-loop toll): the meta calls are made ONCE and cached, the
    % task count is summed, and the struct array is PREALLOCATED -- the
    % previous tasks(end+1) growth re-copied the whole array per arc
    % (O(nTask^2) copies on big campaigns).
    metas = cell(nSys, 1);
    nTask = 0;
    for k = 1:nSys
        st = stores{k};
        days = st.dayList(:).';
        mk = cell(numel(days), 1);
        for di = 1:numel(days)
            mk{di} = st.dataFcn('meta', days(di), [], st.uo);
            for ot = 1:numel(mk{di}.obsTypes)
                nTask = nTask + numel(mk{di}.arcs{ot});
            end
        end
        metas{k} = mk;
    end
    tasks = repmat(struct('k',0,'day',0,'obsType','','arc',0), nTask, 1);
    t = 0;
    for k = 1:nSys
        st = stores{k};
        days = st.dayList(:).';
        for di = 1:numel(days)
            meta = metas{k}{di};
            for ot = 1:numel(meta.obsTypes)
                for a = meta.arcs{ot}(:).'
                    t = t + 1;
                    tasks(t) = struct('k', k, 'day', days(di), ...
                        'obsType', meta.obsTypes{ot}, 'arc', a);
                end
            end
        end
    end

    % ---- phase 3: the data pass, one task per arc --------------------------
    % Each task loads its arc, whitens it, and returns the per-arc sums
    % (m, sum r, v'v, sum h) plus, if Collect, the per-observation series.
    % validation/v4verify.py proves partial sums over any partition of these
    % tasks reconstruct the serial result -- the schedule is free.
    taskFcn = @(j) arcTask(tasks(j), stores{tasks(j).k}, Q, tasks(j).k, ...
                           ys{tasks(j).k}, x, keyFcn, o.collect);

    switch mode
        case 'spmd'
            [P, info] = lsqvce.engine.mapreduce(nTask, taskFcn, 'Mode', 'spmd', ...
                            'Threshold', thr, 'Verbose', o.verbose, ...
                            'Reduce',  @foldTask, 'Init', emptyPartial(), ...
                            'Combine', @combinePartials);
            if iscell(P)                     % fell back to a collecting mode
                Q = emptyPartial();
                for j = 1:numel(P), Q = foldTask(Q, P{j}); end
                P = Q;
            end
        otherwise
            [raw, info] = lsqvce.engine.mapreduce(nTask, taskFcn, 'Mode', mode, ...
                              'Threshold', thr, 'Verbose', o.verbose);
            P = emptyPartial();
            for j = 1:nTask                  % ordered: identical to serial
                P = foldTask(P, raw{j});
            end
    end

    if lsqvce.util.verbosity.progress(o.verbose) && ~strcmp(info.mode, 'serial')
        lsqvce.util.log.msg('%s%d arc-tasks on %d workers (%s)\n', lsqvce.util.verbosity.banner('Redundancy'), ...
                nTask, info.nWorkers, info.mode);
    end

    % ---- assemble ---------------------------------------------------------
    mTot    = P.mTot;
    obsList = struct([]);
    if o.collect && ~isempty(P.obs)
        obsList = [P.obs{:}];
    end

    G = struct([]);
    for k = 1:numel(P.keys)
        e = struct('key', P.keyVals{k}, 'm', P.m(k), 'r', P.r(k), ...
                   'vtv', P.vtv(k), 'tcc', P.tcc(k));
        e.s0sq   = e.vtv / max(e.r, realmin);
        e.sigma0 = sqrt(e.s0sq);
        if isempty(G), G = e; else, G(end+1) = e; end            %#ok<AGROW>
    end

    red = struct('group', G, 'obs', obsList, ...
                 'rTotal', sum([G.r]), 'm', mTot, 'u', nParTot);

    % ---- optional Hutchinson trace estimator (Ellmer 2018 6.5.6) ----------
    % Opt-in, EXPERIMENTAL: the streamed per-group estimate of t_g =
    % tr(N^-1 N_g) (LSQVCE.ENGINE.STREAMCONTRIBUTION, the one Hutchinson path)
    % against the exact leverage traces .tcc of THIS pass -- what the probe
    % count and this adjustment's conditioning cost. WP-134 (review 3 low): the
    % check used to estimate tr(U^-T N U^-1) = tr(I) = nc, which Rademacher
    % probes return exactly (z'z = nc) whatever the probe count or the
    % conditioning; it checked chol's rounding only. The exact r_g stand.
    if useHutch
        try
            sc = lsqvce.engine.streamContribution(acc, sol, 'GroupBy', o.groupBy, ...
                     'Groups', {G.key}, 'Probes', o.probes, 'Seed', o.traceSeed, 'WantDiag', false);
            est = [sc.group.trace];  ex = [G.tcc];
            red.traceEstimate = struct('value', est, 'expected', ex, ...
                'relErr', norm(est - ex) / max(norm(ex), realmin), 'se', [sc.group.se], ...
                'relSE', [sc.group.relSE], 'probes', o.probes, 'seedUsed', sc.seedUsed, ...
                'note', 'streamed Hutchinson tr(N^-1 N_g) per group against the exact .tcc');
            if lsqvce.util.verbosity.progress(o.verbose)
                lsqvce.util.log.msg('%sHutchinson check: per-group traces relErr %.2e (Z = %d)\n', ...
                    lsqvce.util.verbosity.banner('Redundancy'), red.traceEstimate.relErr, o.probes);
            end
        catch ME
            lsqvce.util.log.warn('lsqvce:redundancy:hutchFailed', ...
                'Hutchinson trace check failed (%s); exact r_g are unaffected.', ...
                ME.identifier);
            red.traceEstimate = struct('value', NaN, 'expected', [G.tcc], ...
                'relErr', NaN, 'se', NaN, 'relSE', NaN, 'probes', o.probes, 'seedUsed', [], ...
                'note', 'estimator failed; see warning');
        end
    end

    % ---- the global identity: sum(r_i) + r_K = m + nk - u (R7 WP-114, R7-15:
    % a common prior's rows and their redundancy r_K, on the solve's factor) --
    nk = 0;  red.priorRedundancy = 0;
    if ~isempty(acc.prior), nk = acc.prior.nk;  red.priorRedundancy = acc.prior.redundancy(acc.commonFactor().'); end
    rExp      = mTot + nk - nParTot + acc.regularisationDefect();   % WP-133: a ridge's defect
    red.check = abs(red.rTotal + red.priorRedundancy - rExp);
    relChk    = red.check / max(rExp, 1);

    if lsqvce.util.verbosity.progress(o.verbose)
        lsqvce.util.log.msg('%sgroups = %d   sum(r) = %.4f   r_prior = %.4f   m+nk-u = %d   check = %.2e\n', ...
                lsqvce.util.verbosity.banner('Redundancy'), numel(G), red.rTotal, red.priorRedundancy, rExp, red.check); end

    if relChk > 1e-6
        lsqvce.util.log.warn('lsqvce:redundancy:identityViolated', ...
            ['sum(r_i) + r_prior = %.6f but m + nk - u = %d (relative error %.2e). The redundancy identity ' ...
             'MUST hold exactly. Do not trust the variance components. Likely causes: the loader returned ' ...
             'different data on this pass, or the stored Schur blocks are stale.'], ...
             red.rTotal + red.priorRedundancy, rExp, relChk);
    end

    % ---- small-group warning ---------------------------------------------
    small = find([G.r] < o.minRedundancy);
    red.smallGroups = {G(small).key};               % WP-134: reported always, warned with Verbose
    if ~isempty(small) && o.verbose
        lsqvce.util.log.warn('lsqvce:redundancy:smallGroup', ...
            ['%d group(s) have redundancy below %g. The variance component of ' ...
             'a group has relative precision sqrt(2/r_g), so at r_g = %.0f that ' ...
             'is %.0f%%. Consider pooling: ''GroupBy'', ''obsType'' or ''day''.'], ...
             numel(small), o.minRedundancy, min([G(small).r]), ...
             100*sqrt(2/max(min([G(small).r]),1)));
    end
end

%==========================================================================
function t = arcTask(tk, st, Q, s, y, x, keyFcn, collect)
%ARCTASK  One independent unit of the redundancy pass: load, whiten, sum.
    uo = st.uo;
    uo.obsType = tk.obsType;
    uo.day     = tk.day;
    uo.arc     = tk.arc;

    arc = st.dataFcn(tk.day, tk.obsType, tk.arc, uo);
    if isempty(arc) || ~isfield(arc,'l') || isempty(arc.l)
        t = [];                                    % data gap
        return
    end

    [h, v, hc] = arcLeverageAndResidual(arc, x, y, uo, Q, s);
    r = 1 - h;
    % WP-133: a row of weight 0 (arc.excluded) is not an observation -- no
    % redundancy, no count (its h is ~0, so r = 1 - h counted it as a whole
    % observation and the identity against the solve's dof failed)
    ex = logical(lsqvce.util.getfielddef(arc, 'excluded', false(numel(v), 1)));
    r(ex) = 0;

    key = keyFcn(st.sysID, tk.obsType, tk.arc, tk.day);
    t = struct('ckey', char(string(key)), 'key', key, 'm', numel(v) - nnz(ex), ...
               'r', sum(r), 'vtv', v.'*v, 'h', sum(h), 'tcc', sum(hc), 'rec', []);
    if collect
        t.rec = struct('sysID', st.sysID, 'obsType', tk.obsType, ...
                       'day', tk.day, 'arc', tk.arc, 'h', h, 'r', r, ...
                       'v', v, 'key', key);
    end
end

%==========================================================================
function P = emptyPartial()
%EMPTYPARTIAL  The identity element for the group-redundancy fold: an empty
%   partial-accumulation struct that foldTask/reducePartials build up.
%   OUTPUT P  1x1 struct with fields
%            .keys    1x0 cell    group keys seen so far
%            .keyVals 1x0 cell    aligned group key values
%            .m       0x1 double  per-group observation counts
%            .r       0x1 double  per-group summed redundancy
%            .vtv     0x1 double  per-group weighted residual sum of squares
%            .tcc     0x1 double  per-group common trace tr(inv(N) N_g^cc)
%            .hTot    1x1 double  total leverage accumulated (0)
%            .mTot    1x1 double  total observations accumulated (0)
%            .obs     1x0 cell    per-observation records (when stored)
    P = struct('keys', {{}}, 'keyVals', {{}}, 'm', [], 'r', [], 'vtv', [], 'tcc', [], ...
               'hTot', 0, 'mTot', 0, 'obs', {{}});
end

function P = foldTask(P, t)
%FOLDTASK  Fold one task result into a partial. Applied in TASK ORDER for
%   serial and parfor, and per worker (ascending) for spmd.
    if isempty(t), return, end
    [tf, k] = ismember(t.ckey, P.keys);
    if ~tf
        P.keys{end+1}    = t.ckey;
        P.keyVals{end+1} = t.key;
        P.m(end+1) = 0;  P.r(end+1) = 0;  P.vtv(end+1) = 0;  P.tcc(end+1) = 0;
        k = numel(P.keys);
    end
    P.m(k)   = P.m(k)   + t.m;
    P.r(k)   = P.r(k)   + t.r;
    P.vtv(k) = P.vtv(k) + t.vtv;
    P.tcc(k) = P.tcc(k) + t.tcc;
    P.hTot   = P.hTot + t.h;
    P.mTot   = P.mTot + t.m;
    if ~isempty(t.rec)
        P.obs{end+1} = t.rec;
    end
end

function P = combinePartials(P, Q)
%COMBINEPARTIALS  Associative merge of two partials (the spmd combiner).
    for k = 1:numel(Q.keys)
        [tf, j] = ismember(Q.keys{k}, P.keys);
        if ~tf
            P.keys{end+1}    = Q.keys{k};
            P.keyVals{end+1} = Q.keyVals{k};
            P.m(end+1) = 0;  P.r(end+1) = 0;  P.vtv(end+1) = 0;  P.tcc(end+1) = 0;
            j = numel(P.keys);
        end
        P.m(j)   = P.m(j)   + Q.m(k);
        P.r(j)   = P.r(j)   + Q.r(k);
        P.vtv(j) = P.vtv(j) + Q.vtv(k);
        P.tcc(j) = P.tcc(j) + Q.tcc(k);
    end
    P.hTot = P.hTot + Q.hTot;
    P.mTot = P.mTot + Q.mTot;
    P.obs  = [P.obs, Q.obs];
end

%==========================================================================

%==========================================================================
function [h, v, hc] = arcLeverageAndResidual(arc, x, y, uo, Q, s)
%ARCLEVERAGEANDRESIDUAL  Whiten one arc, then get h and v, batched.
%   WP-38 (fixes F-08): the batch/overlap/whitening skeleton lives in the
%   ONE private arcBatchWhiten; this callback keeps the numeric payload
%   and the exact accumulation order (byte-identical outputs).

    m = size(arc.A, 1);
    h = zeros(m, 1);
    v = zeros(m, 1);
    hc = zeros(m, 1);
    arcBatchWhiten(arc, uo, @perBatch);

    function perBatch(rows, keep, Ab, Bb, lb)
        % the block cofactor's leverage of system s's rows; h in [0,1] up to
        % rounding (the sum(r) = m - u identity below is the integrity check)
        [hb, hcb] = Q.leverage(s, Ab, Bb);
        hb = min(max(hb, 0), 1);
        vb = lb - Ab*x - Bb*y;
        h(rows) = hb(keep);
        hc(rows) = hcb(keep);
        v(rows) = vb(keep);
    end
end
