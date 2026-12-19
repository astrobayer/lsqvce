function tests = test_contribution
%TEST_CONTRIBUTION  Unit tests for the streaming contribution primitive, the
%   lsqvce.engine.contribution wrapper, and the hutchinson trace wiring in lsqvce.engine.vce.
%
%   Covers the two defining invariants (sum_g tr(N^-1 N_g^cc) = nc and
%   sum_g diag(N^-1 N_g^cc) = ones(nc,1)), agreement of the streamed trace with a
%   high-probe reference, the Level-1/Level-2 outputs of lsqvce.engine.contribution, and
%   that 'TraceMethod','hutchinson' in lsqvce.engine.vce divides by the streamed
%   redundancy r_g = n_g - local_g - tr(N^-1 N_g^cc) (WP-32, fixes F-01)
%   while leaving vPv exact.
%
%   Fixture: the seeded synthetic multi-system / multi-obsType problem also used
%   by test_reliability (three systems, obsTypes pos/kbr), built through
%   synthLoader so the arcs are deterministic across passes.
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-001, A-018, A-002; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-134 (third review): one probe has no se, seedUsed replays; the hutchinson check is
%   per group; vce:badAccFcn is reachable.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-131: Level 2 against Level 1
%   grouped by obsType (the exact local term and the streamed trace). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-40 (F-10): the freezeR
%   freeze-and-warn test. With assistance from Claude (Anthropic), model
%   Claude Fable 5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-36: stream global-RNG
%   invariance + the vce seedUsed replay test (final pass == loop
%   probes). With assistance from Claude (Anthropic), model Claude Fable 5.
%   Updated 2026-08-18 (CEST, UTC+02:00), WP-32: hutchinson wiring prose
%   corrected + two new tests (streamed-redundancy parity/partition; the
%   F-01 regression that FAILS on the pre-fix code). With assistance from
%   Claude (Anthropic), model Claude Fable 5.
%   Created 2026-07-17 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
%   model Claude Opus 4.8.
    tests = functiontests(localfunctions);
end

%% ===================================================== fixtures
function setupOnce(tc)
    tc.TestData.cfg = makeCfg();
end

function [acc, sol, cfg] = solvedProblem(tc)
    cfg = tc.TestData.cfg;
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'KeepLocal', true, 'Verbose', false);
    for s = cfg.sats
        acc.addSystem(s, cfg.nl, binder(cfg, s), 1:2);
    end
    sol = acc.solve();
end

%% ===================================================== primitive invariants
function test_stream_trace_sum_equals_nc(tc)
% categories: precision
    % sum_g tr(N^-1 N_g^cc) = nc EXACTLY (up to probe noise), because the
    % symmetric per-group decomposition partitions N. Holds for any grouping.
    [acc, sol, cfg] = solvedProblem(tc);
    sc = lsqvce.engine.streamContribution(acc, sol, ...
                                   'NumProbes', 400, 'TraceSeed', 1, 'WantDiag', false);
    verifyEqual(tc, sc.nc, cfg.nc);
    % tol: Monte-Carlo probe scatter ~ 1/sqrt(Probes) on this fixture; 4/sqrt(Z)-style bar (HANDOVER 6.1.2), not containment
    verifyEqual(tc, sc.traceSum, cfg.nc, 'AbsTol', 0.05*cfg.nc, ...
        'sum of group traces must approximate nc');
end

function test_stream_diag_sums_to_ones(tc)
% categories: contract, precision
    % sum_g diag(N^-1 N_g^cc) = ones(nc,1) EXACTLY on the shared probe block,
    % because the same probes are used for every group and sum_g N_g^cc = N.
    [acc, sol, cfg] = solvedProblem(tc);
    sc = lsqvce.engine.streamContribution(acc, sol, ...
                                   'NumProbes', 300, 'TraceSeed', 7, 'WantDiag', true);
    D = zeros(cfg.nc, 1);
    for k = 1:numel(sc.group)
        verifySize(tc, sc.group(k).diag, [cfg.nc, 1]);
        D = D + sc.group(k).diag;
    end
    % identical probes for all groups => the per-coefficient sum is EXACTLY 1
    % (the Hutchinson noise cancels in the group sum), so a tight tol is safe.
    % tol: probe noise CANCELS in the group sum (identical probes); residual is fp accumulation over nc terms, 1e-8 leaves wide headroom
    verifyEqual(tc, D, ones(cfg.nc,1), 'AbsTol', 1e-8, ...
        'per-coefficient diagonals must sum to one across groups');
end

function test_stream_trace_matches_reference(tc)
% categories: precision
    % The streamed per-group trace estimates the common-block redundancy. Check
    % each group is close to a high-probe reference streamed trace.
    [acc, sol, ~] = solvedProblem(tc);
    ref = lsqvce.engine.streamContribution(acc, sol, ...
                                    'NumProbes', 4000, 'TraceSeed', 11, 'WantDiag', false);
    est = lsqvce.engine.streamContribution(acc, sol, ...
                                    'NumProbes', 400, 'TraceSeed', 12, 'WantDiag', false);
    rk = cellstr(string({ref.group.key}));
    ek = cellstr(string({est.group.key}));
    [tf, loc] = ismember(ek, rk);
    verifyTrue(tc, all(tf), 'groups must match between runs');
    for k = 1:numel(est.group)
        tol = max(6*max(est.group(k).se,1e-6), 0.05*abs(ref.group(loc(k)).trace));
        % tol: Monte-Carlo probe noise, sigma ~ 1/sqrt(Probes); bar per HANDOVER 6.1.2 (4/sqrt(Z)-style, not containment)
        verifyEqual(tc, est.group(k).trace, ref.group(loc(k)).trace, 'AbsTol', tol);
    end
end

function test_stream_seed_reproducible(tc)
% categories: precision | tags: provenance
    % Same seed => identical probes => identical estimates.
    [acc, sol, ~] = solvedProblem(tc);
    a = lsqvce.engine.streamContribution(acc, sol, 'GroupBy','system', 'NumProbes',100, 'TraceSeed',3);
    b = lsqvce.engine.streamContribution(acc, sol, 'GroupBy','system', 'NumProbes',100, 'TraceSeed',3);
    % tol: 0 -- an EXACT identity claim (same stored value, no arithmetic)
    verifyEqual(tc, [a.group.trace], [b.group.trace], 'AbsTol', 0, ...
        'a fixed seed must be bit-reproducible');
end

function test_stream_requires_keeplocal(tc)
% categories: contract
    % Without KeepLocal the per-system Schur handles are gone -> clear error.
    cfg = tc.TestData.cfg;
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'KeepLocal', false, 'Verbose', false);
    acc.addSystem(1, cfg.nl, binder(cfg,1), 1);
    sol = acc.solve();
    verifyError(tc, @() lsqvce.engine.streamContribution(acc, sol, 'GroupBy','system'), ...
        'lsqvce:streamContribution:noStore');
end

%% ===================================================== contribution() wrapper
function test_contribution_level1_shares_sum_to_one(tc)
% categories: precision, robustness
    [acc, sol, ~] = solvedProblem(tc);
    con = lsqvce.engine.contribution(acc, sol, 'Level', 1);
    verifyEqual(tc, con.level, 1);
    shares = [con.group.share];
    % tol: normalisation identity (a sum divided by itself); house exact-identity bound
    verifyEqual(tc, sum(shares), 1, 'AbsTol', 1e-10, ...
        'Level-1 shares must sum to 1');
    verifyTrue(tc, all(shares >= 0 & shares <= 1), 'shares in [0,1]');
    % WP-125: the share is the common trace t_g, not the redundancy r_g
    t = [con.group.t];
    % tol: exact-path identity (same numbers recombined); house round-trip bound 1e-12/1e-10 (HANDOVER 6.1.2)
    verifyEqual(tc, shares, t ./ sum(t), 'AbsTol', 1e-12);
    % Level 1 leaves the diagonal empty
    verifyEmpty(tc, con.group(1).diag);
end

function test_contribution_level1_trace_is_exact(tc)
% categories: precision, reference
    % WP-125: sum_g t_g = tr(N^-1 N) = nc EXACTLY (no prior in this fixture),
    % and every t_g agrees with the streamed Hutchinson trace of the same
    % group (a different route, LSQVCE.ENGINE.STREAMCONTRIBUTION).
    [acc, sol, cfg] = solvedProblem(tc);
    con = lsqvce.engine.contribution(acc, sol, 'Level', 1);
    t = [con.group.t];
    % tol: exact identity summed over all rows; rounding of nc triangular solves, 1e-9 relative
    verifyEqual(tc, sum(t), cfg.nc, 'RelTol', 1e-9, 'the common traces partition nc');
    ref = lsqvce.engine.streamContribution(acc, sol, ...
                                    'NumProbes', 4000, 'TraceSeed', 11, 'WantDiag', false);
    [tf, loc] = ismember(cellstr(string({con.group.key})), cellstr(string({ref.group.key})));
    verifyTrue(tc, all(tf), 'the same groups');
    for k = 1:numel(t)
        % tol: Monte-Carlo probe noise of the reference, 6 se or 5 %, as in test_stream_trace_matches_reference
        tol = max(6*max(ref.group(loc(k)).se, 1e-6), 0.05*abs(t(k)));
        verifyEqual(tc, ref.group(loc(k)).trace, t(k), 'AbsTol', tol);
    end
end

function test_contribution_level2_diagonal(tc)
% categories: contract, precision, robustness
    [acc, sol, cfg] = solvedProblem(tc);
    con = lsqvce.engine.contribution(acc, sol, 'Level', 2, ...
                              'NumProbes', 300, 'TraceSeed', 5);
    verifyEqual(tc, con.level, 2);
    verifyEqual(tc, con.nc, cfg.nc);
    D = zeros(cfg.nc, 1);
    for k = 1:numel(con.group)
        verifySize(tc, con.group(k).diag, [cfg.nc,1]);
        verifyTrue(tc, isfinite(con.group(k).relSE));
        D = D + con.group(k).diag;
    end
    % tol: probe noise CANCELS in the group sum (identical probes); residual is fp accumulation over nc terms, 1e-8 leaves wide headroom
    verifyEqual(tc, D, ones(cfg.nc,1), 'AbsTol', 1e-8, ...
        'Level-2 diagonals must sum to one across groups');
    % tol: normalisation identity (a sum divided by itself); house exact-identity bound
    verifyEqual(tc, sum([con.group.share]), 1, 'AbsTol', 1e-10);
end

function test_contribution_level2_is_level1_split_by_obsType(tc)
% categories: precision, reference, metamorphic
    % WP-131: Level 2 streamed the symmetric half-Schur split of N, Level 1
    % the leverage split Z_g'Z_g; they agree only when a group is a whole
    % system. Grouped by obsType (pos and kbr share each system's locals) a
    % group's Level-2 diagonal did not sum to its Level-1 share and could be
    % negative (tests/oracles/wp131_level2_split_mirror.py: 0.64 vs 0.48).
    % Now both use the leverage split: the exact local term is the local
    % leverage tr(Qll Mll_g), so n_g - localAbsorbed - t_g IS the exact r_g
    % (deterministic: no probe enters), and the streamed trace estimates t_g.
    [acc, sol] = solvedProblem(tc);
    c1 = lsqvce.engine.contribution(acc, sol, 'GroupBy', 'obsType', 'Level', 1);
    sc = lsqvce.engine.streamContribution(acc, sol, 'GroupBy', 'obsType', 'NumProbes', 2000, 'TraceSeed', 13);
    [tf, loc] = ismember(cellstr(string({c1.group.key})), cellstr(string({sc.group.key})));
    tc.assertTrue(all(tf) && numel(tf) == 2, 'pos and kbr, both ways');
    for k = 1:numel(c1.group)
        g = sc.group(loc(k));
        % tol: 1e-8 relative to n_g -- an exact identity (sum h = sum z'Sxx z +
        % sum b'Qll b) up to the rounding of the two exact routes
        tc.verifyEqual(g.n - g.localAbsorbed - c1.group(k).t, c1.group(k).r, ...
            'AbsTol', 1e-8 * g.n, sprintf('%s: n - local - t_g = r_g exactly', c1.group(k).key));
        % tol: Monte-Carlo probe noise, 6 se or 5 % (as test_contribution_level1_trace_is_exact)
        tc.verifyEqual(g.trace, c1.group(k).t, 'AbsTol', max(6 * g.se, 0.05 * abs(c1.group(k).t)), ...
            sprintf('%s: the streamed trace estimates the Level-1 share', c1.group(k).key));
    end
end

%% ===================================================== vce hutchinson wiring
function test_vce_hutchinson_matches_exact_sigma(tc)
% categories: precision, robustness
    muteWarn(tc, 'lsqvce:redundancy:hutchinsonExperimental');   % R7-30: the experimental trace path is chosen on purpose
    % The §1.1 wiring estimates the REDUNDANCY r_g = n_g - local_g -
    % tr(N^-1 N_g^cc) matrix-free (WP-32; only the cc-trace is stochastic);
    % vPv stays exact. The load-bearing property is that the streamed r_g
    % approximates the exact r_g AT THE SAME WEIGHTS -- which then makes the
    % two loops track each other. Assert that directly (robust to how many
    % outer iterations this synthetic problem needs), plus an end-sigma check.
    cfg = tc.TestData.cfg;
    accFcn = @(sig) buildAcc(cfg, sig);
    groups = {'pos','kbr'};
    % R7-30: no blanket warning('off','all') -- it blinded gate rule 7 here

    % (1) core property: at unit weights, the streamed per-group traces are
    % positive and partition nc (sum = nc), which is exactly what the vce
    % substitution relies on. (The exact per-arc r_g remains authoritative and
    % is exercised by the other suites; here we prove the streamed substitute.)
    accU = buildAcc(cfg, []);
    solU = accU.solve();
    scU  = lsqvce.engine.streamContribution(accU, solU, 'GroupBy','obsType', ...
                             'Groups', groups, 'NumProbes', 2000, 'TraceSeed', 21, ...
                             'WantDiag', false);
    sk = cellstr(string({scU.group.key}));
    for k = 1:numel(groups)
        [~, is] = ismember(char(string(groups{k})), sk);
        rhu = scU.group(is).trace;          % streamed COMMON-block trace
        verifyTrue(tc, isfinite(rhu) && rhu > 0, 'streamed trace must be > 0');
    end
    % tol: Monte-Carlo probe scatter ~ 1/sqrt(Probes) on this fixture; 4/sqrt(Z)-style bar (HANDOVER 6.1.2), not containment
    verifyEqual(tc, scU.traceSum, cfg.nc, 'AbsTol', 0.03*cfg.nc, ...
        'streamed traces must partition nc');

    % (2) end-to-end: run both loops with generous iterations; where BOTH
    % converge, their sigmas must be close (stochastic trace => modest tol).
    vcE = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',groups, ...
                     'MaxIter',20, 'Tol',1e-3, 'Verbose',false, ...
                     'TraceMethod','exact');
    vcH = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',groups, ...
                     'MaxIter',20, 'Tol',1e-3, 'Verbose',false, ...
                     'TraceMethod','hutchinson', 'NumProbes',1500, 'TraceSeed',9);
    verifyEqual(tc, vcH.groups, vcE.groups);
    if vcE.converged && vcH.converged
        rel = abs(vcH.sigma - vcE.sigma) ./ max(abs(vcE.sigma), 1e-6);
        verifyTrue(tc, all(rel < 0.20), ...
            sprintf('converged hutchinson sigmas within 20%% of exact (max rel %.3f)', ...
            max(rel)));
    else
        % Not converged in this synthetic case is acceptable -- the wiring is
        % already proven by (1). Just assert both produced finite sigmas.
        verifyTrue(tc, all(isfinite(vcE.sigma)) && all(isfinite(vcH.sigma)), ...
            'both paths must produce finite sigmas');
    end
end

%% ===================================== WP-32: streamed redundancy (F-01 fix)
function test_streamed_redundancy_partitions_and_matches_exact(tc)
% categories: precision
    % Spec tests (1)+(2) of WP-32 on the standing block-arrow fixture, with
    % obsType groups that CUT ACROSS every system (the general sub-system
    % split). (a) Parity: per group the streamed r must sit within 3x its own
    % Monte-Carlo se of the exact leverage-sum redundancy. (b) Partitions:
    % the EXACT pieces must partition exactly -- sum_g n_g = m (row count),
    % sum_g localAbsorbed_g = sum_s nl_s (block identity: whole systems),
    % sum_g trace_g ~ nc -- hence sum_g r_g ~ m - u.
    cfg = tc.TestData.cfg;
    % R7-30: no blanket warning('off','all') -- it blinded gate rule 7 here
    acc = buildAcc(cfg, []);
    sol = acc.solve();
    groups = {'pos','kbr'};
    sc = lsqvce.engine.streamContribution(acc, sol, 'GroupBy','obsType', ...
             'Groups', groups, 'NumProbes', 2000, 'TraceSeed', 21, 'WantDiag', false);
    red = lsqvce.engine.redundancy(acc, sol, 'GroupBy','obsType', ...
             'Collect', false, 'Verbose', false);

    sk = cellstr(string({sc.group.key}));
    rk = cellstr(string({red.group.key}));
    for k = 1:numel(groups)
        [~, is] = ismember(char(string(groups{k})), sk);
        [~, ir] = ismember(char(string(groups{k})), rk);
        tol = 3*sc.group(is).rSE + 1e-6*sc.group(is).n;
        % tol: 3-sigma (resp. 6/sqrt(Z)) of the estimator's own MC standard error -- self-scaling statistical bar
        verifyEqual(tc, sc.group(is).r, red.group(ir).r, 'AbsTol', tol, ...
            sprintf('group %s: streamed r within 3x MC se of exact r', ...
                    groups{k}));
    end

    nSys = numel(cfg.sats);
    u    = cfg.nc + nSys*cfg.nl;
    m    = sum([sc.group.n]);
    % tol: exact local dof partition to sum_s nl_s -- fp accumulation over
    % the groups only; 1e-6 headroom
    verifyEqual(tc, sum([sc.group.localAbsorbed]), nSys*cfg.nl, ...
        'AbsTol', 1e-6, 'exact local dof must partition to sum_s nl_s');
    rTol = 3*sqrt(sum([sc.group.rSE].^2));
    % tol: 3-sigma of the combined per-group MC standard errors (self-scaling)
    verifyEqual(tc, sum([sc.group.r]), m - u, 'AbsTol', rTol, ...
        'streamed redundancies must sum to m - u');
end

function test_vce_hutchinson_regression_F01(tc)
% categories: precision | tags: diagnostics
    muteWarn(tc, 'lsqvce:redundancy:hutchinsonExperimental');   % R7-30: the experimental trace path is chosen on purpose
    % Spec test (3) + the v10review.py T2 port: this test FAILS on the
    % pre-WP-32 code, where 'hutchinson' divided by tr(N^-1 N_g^cc). There
    % (T2a/b/c, measured): sum_g denominator ~ nc = 6 instead of m-u
    % (hundreds), and sigma inflated 8.4x / diverged to 1e23. On the fixed
    % code both loops estimate the SAME quantity, so they must both converge
    % and agree -- NO escape hatch.
    cfg = tc.TestData.cfg;
    accFcn = @(sig) buildAcc(cfg, sig);
    groups = {'pos','kbr'};
    % R7-30: no blanket warning('off','all') -- it blinded gate rule 7 here

    vcE = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',groups, ...
                     'MaxIter',20, 'Tol',1e-3, 'Verbose',false, ...
                     'TraceMethod','exact');
    vcH = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',groups, ...
                     'MaxIter',20, 'Tol',1e-3, 'Verbose',false, ...
                     'TraceMethod','hutchinson', 'NumProbes',1500, 'TraceSeed',9);

    verifyTrue(tc, vcE.converged, 'exact loop must converge on the fixture');
    verifyTrue(tc, vcH.converged, ...
        'hutchinson loop must converge (F-01: the old denominator diverged)');
    % T2a port: BOTH paths report the redundancy, so vc.r sums agree (~m-u);
    % the old code summed to ~nc = 6 here and fails this by orders of magnitude.
    % tol: Monte-Carlo probe scatter ~ 1/sqrt(Probes) on this fixture; 4/sqrt(Z)-style bar (HANDOVER 6.1.2), not containment
    verifyEqual(tc, sum(vcH.r)/sum(vcE.r), 1, 'AbsTol', 0.20, ...
        'hutchinson vc.r must sum to ~m-u like the exact path');
    % T2b/c port: the sigmas agree; in particular NO >5x inflation.
    rel = abs(vcH.sigma - vcE.sigma) ./ max(abs(vcE.sigma), 1e-6);
    verifyTrue(tc, all(rel < 0.20), ...
        sprintf('hutchinson sigma within 20%% of exact (max rel %.3f)', max(rel)));
    verifyTrue(tc, all(vcH.sigma ./ vcE.sigma < 5), ...
        'the F-01 inflation (>5x) must be gone');
end

%% ================================ WP-36: one probe generator, honest RNG (F-06)
function test_stream_default_seed_global_rng_untouched(tc)
% categories: robustness | tags: provenance
    % streamContribution's half of the F-06 invariance lever (the other
    % consumers are covered in test_traceEstimate): an EMPTY TraceSeed must leave
    % the global RNG state bit-identical. Fails on the pre-fix code (probes
    % came from the global stream while the comment claimed otherwise).
    cfg = tc.TestData.cfg;
    % R7-30: no blanket warning('off','all') -- it blinded gate rule 7 here
    acc = buildAcc(cfg, []);
    sol = acc.solve();
    seedFor(tc, 31337);   % R7-45: restored after the test
    before = rng;
    lsqvce.engine.streamContribution(acc, sol, 'GroupBy','obsType', ...
        'Groups', {'pos','kbr'}, 'NumProbes', 64, 'WantDiag', false);
    after = rng;
    verifyEqual(tc, after.State, before.State, ...
        'an empty TraceSeed must never touch the global stream');
end

%% ============================ WP-39 stage (b): typed-signature enforcement
function test_stageB_signatures_contribution_family(tc)
% categories: contract
    % WP-39 stage (b) (F-07): enum VALUES are the fails-on-old levers --
    % the a1-2 lesson says assert the SPECIFIC validator id
    % (MATLAB:validators:mustBeMember), which the old inputParser code
    % could not produce (it threw InputParser:ArgumentFailedValidation).
    dummy = @(s) s;
    ok = false;
    try
        lsqvce.engine.vce(dummy, 'TraceMethod', 'Exact');
    catch e
        ok = strcmp(e.identifier, 'lsqvce:options:notAllowed');
    end
    verifyTrue(tc, ok, 'vce TraceMethod ''Exact'' must fail mustBeMember');
    ok = false;
    try
        lsqvce.engine.streamContribution([], [], 'NumProbes', 0);
    catch e
        ok = startsWith(e.identifier, ["MATLAB:validators:" "lsqvce:options:"]);
    end
    verifyTrue(tc, ok, 'streamContribution Probes = 0 must fail the signature');
    ok = false;
    try
        lsqvce.engine.contribution([], [], 'Level', 3);
    catch e
        ok = strcmp(e.identifier, 'lsqvce:options:notAllowed');
    end
    verifyTrue(tc, ok, 'contribution Level = 3 must fail mustBeMember');
    ok = false;
    try
        lsqvce.engine.sharedProbe(eye(3), 'Distribution', 'Rademacher');
    catch e
        ok = strcmp(e.identifier, 'lsqvce:options:notAllowed');
    end
    verifyTrue(tc, ok, 'sharedProbe Distribution ''Rademacher'' must fail');
end

function test_vce_freezeR_freezes_and_warns(tc)
% categories: robustness
    % WP-40 (fixes F-10; fails on the old code, which had no 'freezeR' and
    % SILENTLY floored r_g to 1): with freezeR = Inf every group is below
    % the estimability threshold -- sigma must stay at its start BITWISE
    % (frozen, upd = 1) and the low-redundancy warning must fire once.
    cfg = tc.TestData.cfg;
    accFcn = @(sig) buildAcc(cfg, sig);
    muteWarn(tc, 'lsqvce:vce:lowRedundancy');   % provoked on purpose; lastwarn still records it
    fired = false;
    ws = warning('query', 'lsqvce:vce:lowRedundancy'); %#ok<NASGU>
    lastwarn('', '');
    vc = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',{'pos','kbr'}, ...
                    'MaxIter', 3, 'Verbose', false, 'FreezeR', Inf);
    [~, wid] = lastwarn;
    fired = strcmp(wid, 'lsqvce:vce:lowRedundancy');
    verifyTrue(tc, fired, 'the low-redundancy warning must fire');
    verifyEqual(tc, vc.sigma, ones(size(vc.sigma)), ...
        'all groups frozen: sigma must stay at the start values bitwise');
end

function test_vce_hutchinson_final_reuses_loop_probes(tc)
% categories: robustness
    muteWarn(tc, 'lsqvce:redundancy:hutchinsonExperimental');   % R7-30: the experimental trace path is chosen on purpose
    % WP-36 in vce: an EMPTY TraceSeed is pinned once up front, exposed as
    % vc.seedUsed, and a replay with that seed reproduces vc.r and
    % sigma BIT-IDENTICALLY -- the "final pass probes with the loop's Z"
    % guarantee made observable. Fails on the pre-fix code (no
    % seed field; the final pass drew fresh global-stream probes).
    cfg = tc.TestData.cfg;
    accFcn = @(sig) buildAcc(cfg, sig);
    groups = {'pos','kbr'};
    % R7-30: no blanket warning('off','all') -- it blinded gate rule 7 here
    vc1 = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',groups, ...
                     'MaxIter',6, 'Tol',1e-3, 'Verbose',false, ...
                     'TraceMethod','hutchinson', 'NumProbes',300);
    verifyTrue(tc, isscalar(vc1.seedUsed), ...
        'the pinned probe seed must be exposed');
    vc2 = lsqvce.engine.vce(accFcn, 'GroupBy','obsType', 'Groups',groups, ...
                     'MaxIter',6, 'Tol',1e-3, 'Verbose',false, ...
                     'TraceMethod','hutchinson', 'NumProbes',300, ...
                     'TraceSeed', vc1.seedUsed);
    verifyEqual(tc, vc2.r,     vc1.r,     'replay must reproduce vc.r bitwise');
    verifyEqual(tc, vc2.sigma, vc1.sigma, 'replay must reproduce sigma bitwise');
end

%% ===================================================== local fixtures
function acc = buildAcc(cfg, sig)
    % Build a solved-ready accumulator; sig is VCE's per-group VARIANCE component
    % (starts at 1). It reweights each obsType stream through opt.covOverride, the
    % channel synthLoader merges onto cfg.cov -- the SAME mechanism adjustVCE uses.
    % The covariance SCALE is sqrt(variance), so the sigma override is
    % baseSigma * sqrt(sig_g). [] -> unit weights (the group-discovery pass).
    uo = struct();
    if ~isempty(sig)
        ov = struct();
        gk = cfg.obsTypes;                       % groups = obsTypes, in order
        for g = 1:numel(gk)
            ot   = gk{g};
            base = cfg.cov.(ot).sigma;
            sg   = sig(min(g, numel(sig)));
            ov.(ot) = struct('sigma', base * sqrt(max(sg, eps)));
        end
        uo.covOverride = ov;
    end
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'KeepLocal', true, 'Verbose', false, ...
                                  'UserOpt', uo);
    for s = cfg.sats
        acc.addSystem(s, cfg.nl, binder(cfg, s), 1:2);
    end
end

function cfg = makeCfg()
    rs = RandStream('mt19937ar','Seed',42);
    cfg.nc   = 6;
    cfg.nl   = 4;
    cfg.sats = [1 2 3];
    cfg.x_c  = randn(rs, cfg.nc, 1);
    cfg.y    = containers.Map('KeyType','double','ValueType','any');
    for s = cfg.sats, cfg.y(s) = randn(rs, cfg.nl, 1); end
    cfg.obsTypes     = {'pos','kbr'};
    cfg.arcsPerDay   = 2;
    cfg.mArc         = 400;
    cfg.dt           = 5;
    cfg.seed         = 42;
    cfg.collinear    = false;
    cfg.collinearEps = 1e-7;
    cfg.cov.pos = struct('type','arma','ar',[1 -1.6 0.9 -0.25],'ma',1,'sigma',0.7);
    cfg.cov.kbr = struct('type','diag','sigma',0.2);
end

function f = binder(cfg, s)
    f = @(d,ot,a,uo) lsqvce.engine.synthLoader(cfg, s, d, ot, a, uo);
end

%% ============================================== the Results access point
function test_results_contribution_matches_direct_call(tc)
% categories: precision
    % R.contribution(...) must be exactly lsqvce.engine.contribution(R.acc, R.sol, ...).
    % It exists because Level 2 is NOT run automatically at convergence -- it
    % costs an extra streamed sweep -- so the user has to ask for it, and asking
    % should not require reaching into R.acc/R.sol by hand (1.2). Mirrors the
    % existing R.residuals(...) accessor.
    cfg = tc.TestData.cfg;
    R   = lsqvce.engine.adjustBlock(specsFor(cfg), 1:2);

    direct = lsqvce.engine.contribution(R.acc, R.sol);
    viaR   = R.contribution('GroupBy', 'system');

    verifyEqual(tc, {viaR.group.key}, {direct.group.key});
    % tol: delegation identity (one call forwarded); values must be the SAME numbers, house round-trip bound
    verifyEqual(tc, [viaR.group.r], [direct.group.r], 'AbsTol', 1e-12);
    verifyEqual(tc, viaR.level, 1, 'Level 1 must stay the default: it is free');
end

function test_results_contribution_forwards_level2(tc)
% categories: contract
    % The Name/Value pairs must reach lsqvce.engine.contribution unchanged, or the
    % accessor would quietly cap the caller at Level 1.
    cfg = tc.TestData.cfg;
    R   = lsqvce.engine.adjustBlock(specsFor(cfg), 1:2);
    con = R.contribution('Level', 2, ...
                         'NumProbes', 200, 'TraceSeed', 7);
    verifyEqual(tc, con.level, 2);
    verifyEqual(tc, con.nc, cfg.nc);
    verifySize(tc, con.group(1).diag, [cfg.nc, 1]);
end

function specs = specsFor(cfg)
%SPECSFOR  The cfg's satellites as an adjustBlock spec array.
%   Each spec declares nc, so lsqvce.engine.resolveNc can derive the common-parameter
%   count from the systems themselves (no leading nc argument since 2026-07-18).
    specs = struct('sysID', {}, 'nl', {}, 'nc', {}, 'loader', {});
    for s = cfg.sats
        specs(end+1) = struct('sysID', s, 'nl', cfg.nl, 'nc', cfg.nc, ...
                              'loader', binder(cfg, s)); %#ok<AGROW>
    end
end

%% ===================================================== WP-134 (third review)
function test_stream_one_probe_has_no_se_and_the_seed_replays(tc)
% categories: contract, robustness | tags: provenance
    % WP-134 (review 3 lows): with one probe std() of a scalar is 0, so .se and
    % .relSE read 0 -- the Monte-Carlo estimate reported as exact; NaN now.
    % And an unseeded run returns the seed it drew (.seedUsed): passing it
    % back replays the probes bitwise.
    [acc, sol] = solvedProblem(tc);
    s1 = lsqvce.engine.streamContribution(acc, sol, 'NumProbes', 1, 'TraceSeed', 3, 'WantDiag', false);
    verifyTrue(tc, all(isnan([s1.group.se])) && all(isnan([s1.group.relSE])), 'one draw has no spread');
    verifyEqual(tc, s1.seedUsed, 3);
    a = lsqvce.engine.streamContribution(acc, sol, 'NumProbes', 20, 'WantDiag', false);
    verifyNotEmpty(tc, a.seedUsed);
    b = lsqvce.engine.streamContribution(acc, sol, 'NumProbes', 20, 'TraceSeed', a.seedUsed, 'WantDiag', false);
    % tol: 0 -- the same seed, the same probes, the same arithmetic
    verifyEqual(tc, [b.group.trace], [a.group.trace], 'AbsTol', 0, 'the returned seed replays the run');
end

function test_redundancy_hutchinson_checks_the_group_traces(tc)
% categories: contract, reference
    % WP-134 (review 3 low): the 'hutchinson' check estimated
    % tr(U^-T N U^-1) = tr(I) = nc, which Rademacher probes return EXACTLY
    % (z'z = nc) whatever the probe count -- it checked nothing but chol's
    % rounding. It is the streamed per-group trace against the exact one now:
    % the numbers streamContribution gives with the same seed, against
    % red.group.trace. The small groups are reported without Verbose.
    [acc, sol] = solvedProblem(tc);
    muteWarn(tc, 'lsqvce:redundancy:hutchinsonExperimental');
    red = lsqvce.engine.redundancy(acc, sol, 'GroupBy', 'obsType', 'TraceMethod', 'hutchinson', ...
              'NumProbes', 200, 'TraceSeed', 7, 'Verbose', false);
    te = red.traceEstimate;
    verifyEqual(tc, te.expected, [red.group.trace]);
    sc = lsqvce.engine.streamContribution(acc, sol, 'GroupBy', 'obsType', 'Groups', {red.group.key}, ...
              'NumProbes', 200, 'TraceSeed', 7, 'WantDiag', false);
    % tol: 0 -- the one Hutchinson path, the same seed
    verifyEqual(tc, te.value, [sc.group.trace], 'AbsTol', 0);
    verifyEqual(tc, te.seedUsed, 7);
    % tol: 1e-12 relative -- the documented norm ratio of the two vectors above
    verifyEqual(tc, te.relErr, norm(te.value - te.expected) / norm(te.expected), 'RelTol', 1e-12);
    verifyTrue(tc, iscell(red.smallGroups));
end

function test_vce_rejects_a_non_handle(tc)
% categories: contract
    % WP-134 (review 3 low): lsqvce:vce:badAccFcn was documented but never
    % reachable -- the arguments block typed accFcn and refused first, with a
    % MATLAB identifier. accFcn is untyped there now, so the documented
    % identifier is the one a caller sees.
    verifyError(tc, @() lsqvce.engine.vce(42), 'lsqvce:vce:badAccFcn');
end
