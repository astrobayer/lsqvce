function R = adjustNonlinear(u, batchFcn, nBatch, x0, opt)
%LSQVCE.ENGINE.ADJUSTNONLINEAR  Gauss-Newton with Levenberg damping on the block path.
%   R = LSQVCE.ENGINE.ADJUSTNONLINEAR(u, batchFcn, nBatch, x0, 'Name', value, ...)
%
%   Re-linearisation as a POLICY over the one accumulator (R5 M2, WP-81
%   round 2c'; finding H-02): the batched source [A, w, p] = batchFcn(k, x)
%   (Jacobian and reduced observation l - f(x) at the current x) is read as
%   a local-free streaming system (LSQVCE.ENGINE.BATCHSYSTEM with a State
%   map holding x); every pass accumulates at the current x, solves for the
%   step, and the NEXT pass's accumulation at x + dx is also the step's
%   evaluation (its F decides acceptance), so nothing is read twice.
%
%   THE STEP (R7 WP-113). One least-squares solve on the accumulation at x
%   with two kinds of pseudo-observations on the COMMON block (xp below is
%   the PRIOR's target, Prior.x0 of LSQVCE.ENGINE.COMMONPRIOR -- not the
%   start point x0 of this function):
%     the prior, shifted to x:   K dx ~ xp - K x            (R7-04)
%     Marquardt damping:         sqrt(lam d_j) dx_j ~ 0,  d = diag(J'PJ)  (R7-14)
%   Until 6.9 the prior entered as K dx ~ xp -- a prior on the INCREMENT,
%   whose fixed point is not the declared optimum (b reported +0.60 against
%   the regularised +0.30 on the decay fixture) -- and the damping was the
%   accumulator's Reg "lm", which acts on a LOCAL block; a batch source has
%   none, so the damping was a no-op and a rejected step was re-solved
%   unchanged until MaxIter (review R7, dom_lsq F2 / F3).
%
%   STEP CONTROL. F(x) = l'Pl(x) + |(K x - xp)/sigma|^2, the DECLARED objective.
%   A step that raises F is rejected -- from the first pass on -- and lam
%   grows tenfold (0 -> 1e-3; above 1e12 -> diverged), the shorter step
%   re-solved on the SAME accumulation -- so does a trial point where the
%   model returns non-finite rows (F = Inf there, WP-133); an accepted step
%   shrinks lam tenfold
%   (below 1e-12 -> 0, pure Gauss-Newton). A stop is a CANDIDATE when the
%   step taken meets max|dx_j/sigma_j| < TolX, or the relative change of F is
%   below TolF; sigma_j is the formal error in the units of the DECLARED
%   weights (the cofactor: an a-posteriori sigma0 vanishes with the residuals
%   of a zero-residual fit, where no step would ever meet it). The candidate
%   is confirmed by the UNDAMPED step left at x: for TolX it must meet TolX
%   too, and in either case it is taken only if F does not rise -- otherwise
%   the loop goes on (WP-186, review of 7.5.0 N-002: Osborne 1 with unit
%   weights at Tolerance 1e-2 stopped "converged" at F 1.90 F*, 3 sd off, its
%   final step rejected; now maxPasses within 10 passes and converged at
%   the optimum, 5e-4 sd, given 60 -- test_fit
%   testGaussNewtonConvergedMeansAtTheOptimum). A converged run returns x
%   plus that final step; an unconverged one returns the best ACCEPTED point
%   x (never a rejected one). The covariance is that of the undamped
%   linearised problem at x. Weights that overstate the noise make TolX
%   looser by 1/sigma0; the final step's descent check is what keeps that
%   honest.
%
%   THE NOISE FLOOR (WP-166, 'NoiseFloor' true). A model whose F(x) carries
%   noise -- an orbit integrated across kinks nobody declares, a table read
%   without smoothing -- makes every short step a coin flip: a step rejected
%   at rising damping is solved again shorter, until a step damped to nothing
%   meets TolX and the run reads "converged" (measured on an exponential fit
%   whose model carries 1e-6 of noise: 12 rejections, then TolX met by a step
%   of 4e-5 sigma). With 'NoiseFloor' each rejected step's PREDICTED gain
%   (the linearised objective at x: 2 n'dx - dx'N dx from the accumulation,
%   plus the prior's exact change) is compared with the OBSERVED one,
%   F(x) - F(x + dx). With an exact Jacobian and a smooth F the two agree
%   as the step shrinks; two consecutive rejections whose predicted gain is
%   below |observed - predicted| say that F cannot resolve the step, and the
%   run stops there. It returns the best accepted x; the floor is reported
%   in R.noise (floorF: the last |observed - predicted|; floorSigma:
%   max|dx/sigma| of the UNDAMPED step at x, what was left unresolved). When
%   floorSigma < TolX the run met TolX by that step's own measure: stopReason
%   "converged", no warning (WP-167; R.noise.reason says it was found at the
%   floor -- measured on orbitIntegration's fit tests: 1.5e-5 to 5.8e-4 sigma
%   against TolX 1e-3, where WP-166 called each a "noiseFloor" and warned).
%   Otherwise stopReason is "noiseFloor" with the warning
%   lsqvce:adjustNonlinear:noiseFloor, and converged is true only when
%   floorSigma < 1: the unresolved
%   step lies inside one formal sigma of the estimate (a wrong Jacobian
%   leaves a larger one, and the run then reads unconverged). No evaluation
%   is added: the prediction comes from the accumulation the step was
%   solved on. A CONFIRMING step that is rejected is put to the same test at
%   once (WP-197): it is undamped and meets TolX, so when F cannot resolve it
%   the run stops there, "converged" with R.noise.reason as above, at the
%   accepted x -- where iterating on evaluated that point again (lam == 0)
%   and one damped step more before the same verdict (orbitIntegration's day
%   fit, an orbit integration per evaluation: 7 -> 5 in its first solve).
%   Mirror (mirrors/wp113/gauss_newton.py): the
%   exponential fit from [10 -5] / [0.1 1] and Rosenbrock from five starts
%   reach the optimum (|x - x*| <= 3e-9, 5e-16); the prior fixture lands on
%   the declared optimum to 1e-7.
%
%   OBSERVATION GROUPS (WP-170, issue #225). With 'Groups' (G names) the
%   source is [J, w, p, g] = batchFcn(k, x), g (m x 1) each row's group index.
%   A joint fit of unlike observations -- positions at 2 cm and range-rates
%   at 1e-7 m/s -- has a-priori sigmas that need not agree with each other;
%   'EstimateGroups' estimates one variance factor f_g per group, so that
%   group g's covariance is f_g times the declared one (weights p / f_g):
%       f_g <- f_g * v_g'P_g v_g / r_g     (simplified Helmert, as LSQVCE.ENGINE.VCE)
%   with r_g the group's exact redundancy (LSQVCE.ENGINE.REDUNDANCY, batch k
%   one arc per group). One update per pass, each from the CONVERGED
%   Gauss-Newton point at the current factors, then Gauss-Newton again from
%   that point at the new ones: F changes with the weights, so the step
%   control compares F only within one weighting. The run stops when every
%   factor changed by less than 'GroupTol'; the returned x is the solve at
%   the final factors. A group with r_g < 1 keeps its factor (warned). The
%   groups are reported in R.noise.groups with or without EstimateGroups.
%
%   INPUT
%     u         1x1 double          unknowns
%     batchFcn  1x1 function_handle [A, w(, p)] = batchFcn(k, x): batch k at x --
%                                   A m x u the Jacobian, w m x 1 the reduced
%                                   observation l - f(x), p (optional) the
%                                   weights, m x 1 or an m x m SPD matrix
%                                   (default ones; LSQVCE.ENGINE.BATCHSYSTEM)
%     nBatch    1x1 double          batches
%     x0        u x 1 double        the STARTING point (not the prior's target)
%   NAME-VALUE
%     'MaxIter' 20; 'TolX' 1e-8; 'TolF' 1e-10; 'Lambda0' 1e-6 (0 = start
%     undamped; a rejected step still turns the damping on. The damping
%     falls tenfold per accepted step and is 0 only after seven; on a
%     problem with weakly determined directions -- priors on most unknowns,
%     diag(J'PJ) far above the small eigenvalues -- even 1e-7 .. 1e-12
%     holds the steps back until then: orbitIntegration's day fit took 12
%     evaluations from 1e-6 and 7 from 0, to the same estimate (5e-6
%     sigma). Start from 0 when the start is near and every evaluation is
%     dear); 'NoiseFloor'
%     false (true: stop at the measured noise floor of F, WP-166);
%     'Backend' "qr" (default) | "normal"; 'Parallel' "serial" (default) |
%     "parfor" | "spmd", 'DistributeDays' false, 'ParallelThreshold' 8;
%     'Verbose' false; 'Provenance' struct (fit's resolved Options);
%     'Prior' [] | lsqvce.engine.CommonPrior on the common block; 'Diagnostics'
%     {} (Name-Value pairs for lsqvce.engine.verdict.diagnose); 'OnPass' [] | @(ctx)
%     the per-pass hook (lsqvce.util.onPass) with 'OnPassContext' struct();
%     'Groups' 1 x G string (default none: batchFcn returns three outputs);
%     'EstimateGroups' false; 'GroupMaxIter' 10 (factor updates);
%     'GroupTol' 1e-2 (max |f_new / f_old - 1|) -- WP-170
%   OUTPUT
%     R  1x1 lsqvce.Results  stopReason "converged" | "maxPasses" | "diverged" |
%        "noiseFloor" | "userStop"; history(k):
%        .pass .vPv (F(x), the prior included) .dxRel .lambda .accepted;
%        R.noise = struct('x0', x0 (the starting point), 'reason', 'kind', 'floorF',
%        'floorSigma')
%        (floorF, floorSigma NaN unless the run stopped at the floor; reason
%        'noiseFloor; TolX met by the undamped step' when that step met TolX);
%        with 'Groups' also R.noise.groups, a struct of G x 1 fields at the
%        returned point: name, factor (f_g; 1 unless estimated), sigmaScale
%        sqrt(f_g) (the declared sigma times it is the group's), m, r (the
%        redundancy contribution), vPv (v_g'P_g v_g under the final weights),
%        ratio vPv ./ r (~1 once the factors settled), held (r_g < 1); and
%        estimated, converged, history (one row of factors per update, the
%        first all ones), passes (Gauss-Newton passes done before each
%        solve). Unsettled factors: converged false, stopReason "maxPasses"
%
%   ERRORS
%     lsqvce:adjustNonlinear:badX0       x0 is not u x 1
%     lsqvce:adjustNonlinear:nonFinite   the model returned non-finite residuals
%                                        at x0 (at a trial point it is a
%                                        rejected step, WP-133)
%   WARNINGS
%     lsqvce:adjustNonlinear:diverged    damping reached 1e12 without a downhill step
%     lsqvce:adjustNonlinear:maxIter     MaxIter reached (stopReason "maxPasses")
%     lsqvce:adjustNonlinear:noiseFloor  stopped at the noise floor of F above TolX
%                                        (NoiseFloor true)
%     lsqvce:adjustNonlinear:groupMaxIter  the group factors did not settle in
%                                        GroupMaxIter updates (WP-170)
%     lsqvce:adjustNonlinear:groupNotEstimable  a group's redundancy is below 1:
%                                        its factor is held (WP-170)
%   The batch adapter's lsqvce:batchSystem:badGroups / groupCoupling come
%   from LSQVCE.ENGINE.BATCHSYSTEM (a bad g, a weight matrix across groups).
%
%   ACCURACY  the Gauss-Newton fixed point of the dense reference in test_fit (x to 1e-8 on
%   the exponential-decay fixture); with a prior, the optimum of the declared
%   objective (test_fit, R7 WP-113). The group factors: the Helmert fixed
%   point of a dense reference to the loop's GroupTol (test_fit, WP-170);
%   their own sampling error is sqrt(2 / r_g) relative in f_g.
%
%   EXAMPLE
%     % exponential decay y = x1 exp(-x2 t), sigma 0.01; truth x = [2; 0.3]
%     t  = (0:0.5:10).';  y = 2 * exp(-0.3 * t) + 0.01 * randn(size(t));
%     f  = @(x) x(1) * exp(-x(2) * t);                   % the model
%     J  = @(x) [exp(-x(2) * t), -x(1) * t .* exp(-x(2) * t)];   % its Jacobian
%     bf = @(k, x) deal(J(x), y - f(x), 1e4 * ones(size(t)));   % [J, l - f(x), weights]
%     R  = lsqvce.engine.adjustNonlinear(2, bf, 1, [1.5; 0.2]);
%     R.x                                                % close to [2; 0.3]
%
%   See also LSQVCE.ENGINE.BATCHSYSTEM,
%            LSQVCE.ENGINE.ADJUSTBLOCK, LSQVCE.FIT
%
%   Created 2026-09-02 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.1 -- R5 Level M2, WP-81 round 2c'.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-002; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-09 (CET, UTC+01:00), WP-197 (a rejected confirming step at the noise floor; Lambda0's help).
%   With assistance from Claude (Anthropic), model Claude Fable 5.2.

arguments
    u (1,1) double {mustBeInteger, mustBePositive}
    batchFcn
    nBatch (1,1) double {mustBeInteger, mustBePositive}
    x0 double
    opt.MaxIter (1,1) double {mustBeInteger, mustBePositive} = 20
    opt.TolX (1,1) double {mustBePositive} = 1e-8
    opt.TolF (1,1) double {mustBePositive} = 1e-10
    opt.Lambda0 (1,1) double {mustBeNonnegative} = 1e-6
    opt.NoiseFloor (1,1) logical = false   % WP-166: stop at the measured floor of F
    opt.Backend (1,1) string {mustBeMember(opt.Backend, ["normal","qr"])} = "qr"
    opt.Parallel (1,1) string {mustBeMember(opt.Parallel, ["serial","parfor","spmd"])} = "serial"
    opt.DistributeDays (1,1) logical = false
    opt.ParallelThreshold (1,1) double {mustBeInteger, mustBeNonnegative} = 8
    opt.Verbose (1,1) logical = false
    opt.Prior = []                       % R5 M5 5b: CommonPrior on the common block, or []
    opt.Diagnostics cell = {}          % R5 M5 5b': Name-Value pairs for lsqvce.engine.verdict.diagnose
    opt.OnPass = []                    % R5 M5 5c': per-pass inspection hook (lsqvce.util.onPass)
    opt.OnPassContext struct = struct()
    opt.Provenance struct = struct()
    opt.Groups (1,:) string = strings(1, 0)   % WP-170: observation-group names; batchFcn -> [J, w, p, g]
    opt.EstimateGroups (1,1) logical = false  % WP-170: estimate one variance factor per group
    opt.GroupMaxIter (1,1) double {mustBeInteger, mustBePositive} = 10
    opt.GroupTol (1,1) double {mustBePositive} = 1e-2
end
    x0 = x0(:);
    if numel(x0) ~= u
        error('lsqvce:adjustNonlinear:badX0', 'x0 must have %d entries; it has %d.', u, numel(x0));
    end
    G = numel(opt.Groups);                          % WP-170: observation groups
    state = containers.Map('KeyType', 'char', 'ValueType', 'any');
    state('x') = x0;
    if G > 0, state('factors') = ones(G, 1); end
    L = lsqvce.engine.batchSystem(u, batchFcn, nBatch, 'State', state, 'Name', 'nonlinear', ...
                                  'NumGroups', G);
    days = 1:nBatch;

    hist = struct('pass', {}, 'vPv', {}, 'dxRel', {}, 'lambda', {}, 'accepted', {});
    if opt.Verbose
        lsqvce.util.log.msg('Gauss-Newton on the block path: u = %d, %d batch(es)\n', u, nBatch);
        lsqvce.util.log.msg('  %4s %16s %14s %12s\n', 'pass', 'F(x)', 'max|dx/sig|', 'lambda');
    end
    [x, F, hist, gn] = gaussNewton(L, days, x0, state, opt, hist);
    grp = [];
    if G > 0 && opt.EstimateGroups
        [x, F, hist, gn, grp] = groupFactorLoop(L, days, x, F, state, opt, hist, gn);
    end
    converged = gn.converged;  reason = gn.reason;  userStop = gn.userStop;
    floorF = gn.floorF;  floorSigma = gn.floorSigma;
    if ~isempty(grp) && ~grp.converged
        converged = false;                     % the factors, not the step, are unsettled
        reason = [reason '; group factors unsettled'];
    end

    prov = opt.Provenance;
    if isempty(fieldnames(prov)), prov = rmfield(rmfield(rmfield(rmfield(rmfield(opt, 'Provenance'), 'Prior'), 'Diagnostics'), 'OnPass'), 'OnPassContext'); end
    % R7-14 / WP-127: a converged run takes the final undamped step when it
    % does not raise F; an UNconverged one returns the best ACCEPTED point x.
    % WP-130: whichever point xR is returned, sigma0, Cxx and the diagnostics
    % are evaluated AT xR -- the linearisation at xR with a ZERO step, vPv =
    % F(xR). Before, sol = dsol carried vPv of the linear PREDICTION at x + dx
    % even when that step was rejected (sigma0 0.19 against sqrt(F/r) = 0.77
    % on a logistic plateau: formal errors 4x too small), and D.x was the
    % increment, so the report's x column and the ellipse centre read ~0.
    % WP-186 (N-002): a converged run took its final undamped step in the
    % loop (where a rise sends the loop on), so x is the point to return
    acc = finalAcc(L, days, x, state, opt);  xR = x;  FR = F;
    state('x') = xR;                          % the diagnostics replay the batches at xR
    dsol = acc.solve();                       % the linearisation at xR (prior shifted to xR)
    sol  = atZeroStep(dsol, xR, FR);
    sol.xLin = xR;   % WP-133 (review 3 finding 4): acc's rows are increments about xR
    [D, dsol2, batchFcn, nB] = lsqvce.engine.verdict.fromAccumulator(acc, ...
        atZeroStep(dsol, zeros(size(dsol.x)), FR), opt.Diagnostics{:});
    D.x(1:u) = xR;                            % the estimate, not the (zero) increment
    R = lsqvce.Results(sol, D, acc, dsol2, batchFcn, nB, [], lsqvce.engine.runMeta(struct(), prov));
    sr = "";
    if userStop, sr = "userStop"; elseif strcmp(reason, 'diverged'), sr = "diverged"; end   % WP-130
    if strcmp(reason, 'noiseFloor'), sr = "noiseFloor"; end   % WP-166; below TolX: "converged" (WP-167)
    noise = struct('x0', x0, 'reason', reason, 'kind', 'nonlinear', ...
                   'floorF', floorF, 'floorSigma', floorSigma);
    if G > 0
        % WP-170: the groups AT the returned point -- their residual mass and
        % redundancy under the final weights (vPv / r ~ 1 once the factors settled)
        noise.groups = groupTable(opt.Groups, groupStats(acc, dsol, G), grp, state('factors'));
    end
    R.setIterative(hist, noise, converged, sr);
end

function [x, F, hist, gn, grp] = groupFactorLoop(L, days, x, F, state, opt, hist, gn)
%GROUPFACTORLOOP  WP-170: one variance factor per observation group on the
%   nonlinear problem (Helmert, simplified: sigma_g^2 = v_g'P_g v_g / r_g).
%   Each pass takes the converged Gauss-Newton point at the current factors,
%   runs the exact redundancy pass there (LSQVCE.ENGINE.REDUNDANCY, one arc per
%   group and batch), updates f_g <- f_g * vPv_g / r_g and runs Gauss-Newton
%   again from x at the new factors -- so the LAST run is the solve at the
%   final factors, and the returned x is the optimum under the weights
%   reported. Stops when every factor changed by less than GroupTol; a group
%   with r_g < 1 keeps its factor (lsqvce:adjustNonlinear:groupNotEstimable).
    G = numel(opt.Groups);  f = state('factors');
    grp = struct('converged', false, 'passes', numel(hist), 'history', f.', 'held', false(G, 1));
    for v = 1:opt.GroupMaxIter
        if ~gn.converged || gn.userStop
            return                             % no settled point to estimate from
        end
        acc = finalAcc(L, days, x, state, opt);
        st = groupStats(acc, acc.solve(), G);
        ok = st.r >= 1;
        fNew = f;  fNew(ok) = f(ok) .* st.vPv(ok) ./ st.r(ok);
        if any(~ok)
            grp.held = grp.held | ~ok;
            lsqvce.util.log.warnOnce('lsqvce:adjustNonlinear:groupNotEstimable', ...
                ['%d observation group(s) (%s) have a redundancy below 1: their variance ' ...
                 'factor is not estimable and keeps its value.'], nnz(~ok), ...
                 strjoin(cellstr(opt.Groups(~ok)), ', '));
        end
        change = max(abs(fNew ./ f - 1));
        f = fNew;  state('factors') = f;
        grp.history(end+1, :) = f.';
        if opt.Verbose
            lsqvce.util.log.msg('  group factors, pass %d: %s (max change %.2e)\n', v, ...
                                mat2str(f.', 4), change);
        end
        [x, F, hist, gn] = gaussNewton(L, days, x, state, opt, hist);   % the solve at f
        grp.passes(end+1) = numel(hist);
        if change < opt.GroupTol
            grp.converged = gn.converged;
            return
        end
    end
    lsqvce.util.log.warn('lsqvce:adjustNonlinear:groupMaxIter', ...
        ['The observation-group factors did not settle in %d pass(es) (last change %.3e, ' ...
         'target %.3e); the estimate is the solve at the last factors.'], ...
         opt.GroupMaxIter, change, opt.GroupTol);
end

function st = groupStats(acc, sol, G)
%GROUPSTATS  WP-170: per group, the observations m, the redundancy r and the
%   residual mass vPv of the linearised problem on acc (rows weighted by the
%   current factors), from the exact redundancy pass with the arc id as the
%   group key. A group no batch carries has m = r = vPv = 0.
    red = lsqvce.engine.redundancy(acc, sol, 'GroupBy', @(~, ~, ~, arc) arc, ...
                                   'Collect', false, 'Verbose', false);
    st = struct('m', zeros(G, 1), 'r', zeros(G, 1), 'vPv', zeros(G, 1));
    for k = 1:numel(red.group)
        g = red.group(k).key;
        st.m(g) = red.group(k).m;  st.r(g) = red.group(k).r;  st.vPv(g) = red.group(k).vPv;
    end
end

function T = groupTable(names, st, grp, f)
%GROUPTABLE  WP-170: R.noise.groups -- one field per quantity, G x 1 each.
    T = struct('name', names(:), 'factor', f(:), 'sigmaScale', sqrt(f(:)), ...
               'm', st.m, 'r', st.r, 'vPv', st.vPv, 'ratio', st.vPv ./ st.r);
    T.estimated = ~isempty(grp);
    T.converged = false;  T.history = f(:).';  T.passes = [];  T.held = false(numel(f), 1);
    if ~isempty(grp)
        T.converged = grp.converged;  T.history = grp.history;
        T.passes = grp.passes;  T.held = grp.held;
    end
end

function [x, F, hist, gn] = gaussNewton(L, days, x, state, opt, hist)
%GAUSSNEWTON  One damped Gauss-Newton run from x at the current weights (the
%   loop of R7 WP-113 / WP-166 / WP-167, moved here unchanged by WP-170 so the
%   group-factor loop can run it again at new factors). hist is extended; the
%   passes are numbered on from what it holds. gn: converged, reason,
%   userStop, floorF, floorSigma.
    lam = opt.Lambda0;  converged = false;  reason = 'maxIter';  userStop = false;
    floorHits = 0;  floorF = NaN;  floorSigma = NaN;           % WP-166
    p0 = numel(hist);                      % WP-170: passes before this run (group loop)

    % R7 WP-113: one accumulation per point x (the evaluation of F and the
    % linearisation at once); the STEP is a solve on that accumulation with the
    % prior shifted to the current x and the damping on the common block, so
    % a rejected step is re-solved at the same x without re-reading the data.
    [acc, F, d] = trialAccumulate(L, days, x, state, opt);
    if ~isfinite(F)
        error('lsqvce:adjustNonlinear:nonFinite', ...
              ['The model returned non-finite residuals at the starting point x0 -- ' ...
               'no step can be measured from there; start where the model is defined.']);
    end
    sol = stepSolve(acc, x, lam, d, opt);
    for it = p0 + (1:opt.MaxIter)
        dx   = sol.x(:);
        xNew = x + dx;
        % WP-133 (review 3): a trial point where the model overflows (exp of a
        % far step, say) is a REJECTED step, F = Inf -- not an abort; the
        % damping exists for exactly that (2 of 40 starts of an exponential
        % decay stopped with arcNotFinite)
        [accNew, FNew, dNew] = trialAccumulate(L, days, xNew, state, opt);  % evaluation AND next linearisation
        if ~(FNew <= F)                                       % R7-14: checked from pass 1; NaN / Inf rejected
            if lam == 0, lam = 1e-3; else, lam = lam * 10; end   % rejected: do not move
            hist(end+1) = struct('pass', it, 'vPv', FNew, 'dxRel', NaN, 'lambda', lam, 'accepted', false); %#ok<AGROW>
            if opt.Verbose, lsqvce.util.log.msg('  %4d %16.8e %14s %12.1e   step rejected\n', it, FNew, '-', lam); end
            if opt.NoiseFloor && isfinite(FNew)
                % WP-166: is the step below what F resolves? (a non-finite trial
                % point is the model's domain, not noise, and resets nothing)
                gainP = predictedGain(acc, x, dx, opt);
                gainO = F - FNew;
                if gainP > 0 && gainP < abs(gainO - gainP)
                    floorHits = floorHits + 1;  floorF = abs(gainO - gainP);
                else
                    floorHits = 0;
                end
                if floorHits >= 2
                    [floorSigma, converged, reason] = noiseFloorCheck(acc, x, d, floorF, opt);
                    break
                end
            end
            if lam > 1e12
                reason = 'diverged';
                lsqvce.util.log.warn('lsqvce:adjustNonlinear:diverged', ...
                    ['Levenberg damping reached %.1e without finding a downhill step. ' ...
                     'Either the starting point is far from the solution, the Jacobian ' ...
                     'is wrong (check it against a finite difference), or the model is ' ...
                     'not locally identifiable at this x.'], lam);
                break
            end
            sol = stepSolve(acc, x, lam, d, opt);             % same x, more damping: a SHORTER step
            continue
        end
        dxRel = stepSigmas(dx, sol, x);                   % the step in formal-error units
        Fold = F;
        x = xNew;  acc = accNew;  F = FNew;  d = dNew;  floorHits = 0;
        lam = lam / 10;  if lam < 1e-12, lam = 0; end
        sol = stepSolve(acc, x, lam, d, opt);                 % the next step
        hist(end+1) = struct('pass', it, 'vPv', F, 'dxRel', dxRel, 'lambda', lam, 'accepted', true); %#ok<AGROW>
        if opt.Verbose, lsqvce.util.log.msg('  %4d %16.8e %14.3e %12.1e\n', it, F, dxRel, lam); end
        relF = abs(F - Fold) / max(abs(F), realmin);
        ctx = struct('driver', 'adjustNonlinear', 'pass', it, 'x', x, 'Cxx', sol.Cxx, ...
                     'sigma0', sol.sigma0, 's0sq', sol.s0sq, 'vPv', F, 'dxRel', dxRel, ...
                     'lambda', lam, 'acc', acc);
        userStop = ~lsqvce.util.onPass(opt.OnPass, opt.OnPassContext, ctx);
        % WP-186 (review of 7.5.0, N-002): a damped step meeting TolX said
        % "converged" with the undamped step that was then rejected (Osborne 1
        % at Tolerance 1e-2: F 1.90 F*, 3 sd off, converged). A stop is now a
        % CANDIDATE: the undamped step left at x must meet TolX too, and it is
        % taken only if F does not rise; otherwise the loop goes on
        cand = '';
        if dxRel < opt.TolX, cand = 'tolX'; elseif it > p0 + 1 && relF < opt.TolF, cand = 'tolF'; end
        if ~isempty(cand)
            s0 = sol;  if lam > 0, s0 = stepSolve(acc, x, 0, d, opt); end
            if ~strcmp(cand, 'tolX') || stepSigmas(s0.x(:), s0, x) < opt.TolX
                xF = x + s0.x(:);
                [~, FF] = trialAccumulate(L, days, xF, state, opt);
                % tol: a rise below 1e-10 relative is the rounding of F's sum
                % over the rows (~n eps up to n ~ 1e6), not ascent
                if isfinite(FF) && FF <= F * (1 + 1e-10)
                    x = xF;  F = FF;
                    converged = true;  reason = cand;  break
                end
                % WP-197: the rejected confirming step is judged by the floor test
                % at once. It is the undamped step and meets TolX (that made the
                % stop a candidate); when F cannot resolve it either -- its
                % predicted gain below |observed - predicted|, WP-166's measure --
                % the run is where WP-167 ends it: converged by TolX at the noise
                % floor. Iterating on re-evaluated this very point when lam == 0
                % and one damped step more, both rejected, before the same verdict
                % at the same x (orbitIntegration's day fit: 3 of 7 integrations)
                if opt.NoiseFloor && strcmp(cand, 'tolX') && isfinite(FF)
                    gainP = predictedGain(acc, x, s0.x(:), opt);
                    gainO = F - FF;
                    if gainP > 0 && gainP < abs(gainO - gainP)
                        floorF = abs(gainO - gainP);
                        floorSigma = stepSigmas(s0.x(:), s0, x);
                        converged = true;
                        reason = 'noiseFloor; TolX met by the undamped step';
                        if opt.Verbose
                            lsqvce.util.log.msg('  %4s %16.8e   final step below the noise floor: converged\n', '', FF);
                        end
                        break
                    end
                end
                if opt.Verbose, lsqvce.util.log.msg('  %4s %16.8e   final step rejected: iterating on\n', '', FF); end
            end
            if lam > 0, sol = stepSolve(acc, x, lam, d, opt); end   % acc's prior back to lam
        end
        if userStop, reason = 'userStop';  break, end
    end
    atFloor = startsWith(reason, 'noiseFloor');
    if ~converged && ~strcmp(reason, 'diverged') && ~userStop && ~atFloor
        lastRel = NaN;  ok = [hist(p0+1:end).accepted];  hp = hist(p0+1:end);
        if any(ok), lastRel = hp(find(ok, 1, 'last')).dxRel; end
        lsqvce.util.log.warn('lsqvce:adjustNonlinear:maxIter', ...
            ['Reached MaxIter = %d without meeting the tolerance (last max|dx/sigma| = %.3e, ' ...
             'target %.3e). The diagnostics describe an UNCONVERGED solution.'], ...
             opt.MaxIter, lastRel, opt.TolX);
    end

    gn = struct('converged', converged, 'reason', reason, 'userStop', userStop, ...
                'floorF', floorF, 'floorSigma', floorSigma);
end

function [floorSigma, converged, reason] = noiseFloorCheck(acc, x, d, floorF, opt)
%NOISEFLOORCHECK  The noise-floor stop of GAUSSNEWTON (WP-166 / WP-167), taken after two
%   unresolved steps in a row: floorSigma is the undamped step left at x in formal sigmas,
%   converged whether it lies inside one sigma, reason the stop reason; warns
%   lsqvce:adjustNonlinear:noiseFloor unless the step meets TolX. The caller stops the loop.
    s0 = stepSolve(acc, x, 0, d, opt);         % the undamped step left at x
    sig0 = sqrt(max(real(diag(s0.Cxx)), 0)) / max(s0.sigma0, realmin);
    floorSigma = max(abs(s0.x(:)) ./ sig0);
    converged = floorSigma < 1;
    if floorSigma < opt.TolX
        % WP-167: the undamped step left meets TolX -- the run IS
        % converged by TolX's own measure, found at a rejection
        % instead of at an acceptance; nothing to warn about
        reason = 'noiseFloor; TolX met by the undamped step';
        return
    end
    reason = 'noiseFloor';
    verdict = ['UNCONVERGED: a step that large unresolved means F is ' ...
        'that noisy or the Jacobian is wrong (check it against a finite ' ...
        'difference)'];
    if converged, verdict = 'converged: the step left lies inside one formal sigma'; end
    lsqvce.util.log.warn('lsqvce:adjustNonlinear:noiseFloor', ...
        ['Stopped at the noise floor of F: two steps in a row were predicted ' ...
         'to lower F by less than their observed change differs from the ' ...
         'prediction (%.3e). The undamped step left at the best accepted x is ' ...
         '%.3e sigma (TolX %.3e); %s.'], floorF, floorSigma, opt.TolX, verdict);
end

function r = stepSigmas(dx, sol, x)
%STEPSIGMAS  max |dx_j / sigma_j|, sigma the formal error of the solve in the
%   units of the DECLARED weights (sqrt(diag(Cxx)) / sigma0: the cofactor);
%   with sigma0 NaN (no redundancy) a relative step max|dx| / max(max|x|, 1).
    sigX = sqrt(max(real(diag(sol.Cxx)), 0)) / max(sol.sigma0, realmin);
    if all(isfinite(sigX)) && all(sigX > 0)
        r = max(abs(dx) ./ sigX);
    else
        r = max(abs(dx)) / max(max(abs(x)), 1);
    end
end

function [acc, F, d] = trialAccumulate(L, days, x, state, opt)
%TRIALACCUMULATE  accumulate at x, a non-finite model there reported as F =
%   Inf (WP-133): validateArc refuses non-finite rows by name
%   (lsqvce:BlockAccumulator:arcNotFinite); any other error is the user's and propagates.
    try
        [acc, F, d] = accumulate(L, days, x, state, opt);
    catch e
        if ~strcmp(e.identifier, 'lsqvce:BlockAccumulator:arcNotFinite'), rethrow(e), end
        acc = [];  F = Inf;  d = [];
    end
end

function g = predictedGain(acc, x, dx, opt)
%PREDICTEDGAIN  WP-166: the decrease of the LINEARISED objective a step dx
%   promises from x -- the data's 2 n'dx - dx'N dx from the accumulation at x
%   (N = A'PA, n = A'Pl, l the reduced observation there) plus the prior's
%   change, exact because the prior is linear in x. The damping rows are not
%   part of the objective and do not enter.
    [N, n] = acc.sys.commonBlocks();
    g = 2 * (n(:).' * dx) - dx.' * N * dx;
    if ~isempty(opt.Prior), g = g + opt.Prior.vPv(x) - opt.Prior.vPv(x + dx); end
end

function s = atZeroStep(dsol, x, F)
%ATZEROSTEP  The solution AT the linearisation point (WP-130): x given, the
%   residual mass the declared objective F there, s0^2 = F / r, and Cxx the
%   solve's cofactor rescaled to that s0^2 (the cofactor of the linearisation
%   at x is what the solve formed; only its scale was the prediction's).
    s = dsol;  s.x = x;  s.vPv = F;
    s.s0sq = F / max(dsol.r, 1);  s.sigma0 = sqrt(s.s0sq);
    if isfield(dsol, 'Cxx') && isfinite(dsol.s0sq) && dsol.s0sq > 0
        s.Cxx = dsol.Cxx * (s.s0sq / dsol.s0sq);
    end
end

function F = objectiveOf(acc, x, opt)
%OBJECTIVEOF  F(x) = l'Pl(x) + |(K x - x0)/s|^2 from an accumulation at x.
    [~, ~, F] = acc.sys.commonBlocks();
    if ~isempty(opt.Prior), F = F + opt.Prior.vPv(x); end
end

function acc = finalAcc(L, days, x, state, opt)
%FINALACC  The undamped accumulation at x (KeepLocal, for the diagnostics),
%   the prior shifted to x (R7-04).
    state('x') = x;
    acc = lsqvce.engine.BlockAccumulator(L.nc, 'Backend', char(opt.Backend), ...
              'KeepLocal', true, 'Verbose', false, 'Parallel', char(opt.Parallel), ...
              'DistributeDays', opt.DistributeDays, 'ParallelThreshold', opt.ParallelThreshold);
    acc.addSystem(L.sysID, L.nl, L.closure, days);
    acc.setPrior(stepPrior(opt.Prior, x, 0, []));
end

function [acc, F, d] = accumulate(L, days, x, state, opt)
%ACCUMULATE  One accumulation at x: the linearisation for the next step and
%   the evaluation of the DECLARED objective F(x) = l'Pl(x) + |(K x - x0)/s|^2
%   (the data's whitened residual mass plus the prior's -- R7-04: the prior
%   is part of what is minimised, so it is part of the descent check), and
%   d = diag(J'PJ), Marquardt's scaling of the damping.
    state('x') = x;
    acc = lsqvce.engine.BlockAccumulator(L.nc, 'Backend', char(opt.Backend), 'KeepLocal', false, ...
              'Verbose', false, 'Parallel', char(opt.Parallel), 'DistributeDays', opt.DistributeDays, ...
              'ParallelThreshold', opt.ParallelThreshold);
    acc.addSystem(L.sysID, L.nl, L.closure, days);
    N = acc.sys.commonBlocks();
    F = objectiveOf(acc, x, opt);                 % l'Pl at x (data) + the prior's
    d = diag(N);
end

function sol = stepSolve(acc, x, lam, d, opt)
%STEPSOLVE  The Gauss-Newton step at x on the accumulation acc: the prior as
%   K dx ~ x0 - K x (R7-04 -- on the increment the prior's TARGET must move
%   with x) and, for lam > 0, Marquardt damping of the COMMON block as the
%   pseudo-observations sqrt(lam d_j) dx_j ~ 0 (R7-14 -- the accumulator's
%   'Reg' "lm" acts on a LOCAL block, and a batch source has none).
    acc.setPrior(stepPrior(opt.Prior, x, lam, d));
    sol = acc.solve();
end

function P = stepPrior(pri, x, lam, d)
%STEPPRIOR  The CommonPrior of one step: the declared prior shifted to x,
%   plus the damping rows at the same sigma (so their weight is lam d). [] when
%   there is neither.
    nc = numel(x);
    K = zeros(0, nc);  t = zeros(0, 1);  s = 1;  g = zeros(0, 1);
    if ~isempty(pri)
        K = pri.K;  t = pri.x0 - pri.K * x;  s = pri.sigma;  g = pri.group;
    end
    if lam > 0
        dd = max(d(:), eps * max([d(:); realmin]));   % a parameter J does not see is damped too
        K = [K; s * sqrt(lam) * diag(sqrt(dd))];
        t = [t; zeros(nc, 1)];
        g = [g; (max([g; 0]) + 1) * ones(nc, 1)];     % the damping is a group of its own (WP-119)
    end
    P = [];
    if ~isempty(K), P = lsqvce.engine.CommonPrior(K, t, s, g); end
end
