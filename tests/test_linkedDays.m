function tests = test_linkedDays
%TEST_LINKEDDAYS  Unit tests of lsqvce.solveLinkedDays and R.linkedResiduals (WP-212; probes: WP-213).
%
%   The reference is the same model solved another way: the departures are not
%   unknowns but part of the observations' covariance, V = s^2 I + Z S Z' (S the
%   process's covariance), and the parameters follow from the dense generalised
%   least squares, the departures from their conditional expectation. It shares
%   no step with the filter: no elimination, no information form, no recursion.
%
%   Created 2026-12-29 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.6 -- WP-212.
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    tc.TestData.days = [1 2 3 5 8];                       % two gaps
    tc.TestData.R = lsqvce.fit(linkedTask(tc.TestData.days), Verbose=false);
    tc.TestData.C = tc.TestData.R.contributions();
end

function testEqualsTheDenseGeneralisedLeastSquares(tc)
% categories: reference, precision
    % columns in another order than the parameters', one correlation time per
    % column (one of them 0), days without data in a gap and at the end
    J = [4 2];  sigma = [0.7; 0.3];  tau = [4; 0];  days = [1 2 3 4 5 8 9];
    L = lsqvce.solveLinkedDays(tc.TestData.C, J, sigma, tau, 'Days', days);
    D = denseSolution(tc.TestData.days, days, J, sigma, tau);
    % tol: 1e-9 relative; both routes solve systems of condition < 1e4 in double
    tol = {'RelTol', 1e-9, 'AbsTol', 1e-11};
    tc.verifyEqual(L.x, D.x, tol{:});
    tc.verifyEqual(L.Cxx, D.Cxx, tol{:});
    tc.verifyEqual(L.departure, D.departure, tol{:});
    tc.verifyEqual(L.departureStd, D.departureStd, tol{:});
    tc.verifyEqual(L.valueStd, D.valueStd, tol{:});
    tc.verifyEqual(L.mean, D.mean, tol{:});
    tc.verifyEqual(L.Cmean, D.Cmean, tol{:});
    tc.verifyEqual(L.vPv, D.vPv, tol{:});
    tc.verifyEqual(L.r, D.r);
    tc.verifyEqual(L.sigma0, sqrt(D.vPv / D.r), tol{:});
    [~, order] = sort([L.locals.day]);
    tc.verifyEqual([L.locals(order).y], D.y, tol{:});
    Cyy = arrayfun(@(q) diag(q.Cyy), L.locals(order), 'UniformOutput', false);
    tc.verifyEqual([Cyy{:}], D.Cyy, tol{:});
end

function testLikelihoodComparesProcesses(tc)
% categories: reference
    % the constant of the data falls out of the difference between two processes
    process = {[2 4], 0.3, 4; [2 4], 0.6, 20; 2, 0.1, 0};
    [own, dense] = deal(zeros(3, 1));
    for i = 1:3
        own(i) = lsqvce.solveLinkedDays(tc.TestData.C, process{i, :}).logLikelihood;
        nd = numel(process{i, 1});
        dense(i) = denseSolution(tc.TestData.days, tc.TestData.days, process{i, 1}, ...
            process{i, 2} * ones(nd, 1), process{i, 3} * ones(nd, 1)).logLikelihood;
    end
    % tol: 1e-8 relative of differences of order 10 to 100 between values of order 100
    tc.verifyEqual(diff(own), diff(dense), 'RelTol', 1e-8);
end

function testTheLimitsAreKnownFits(tc)
% categories: metamorphic, contract
    C = tc.TestData.C;
    % sigma -> 0: no departure, the plain combination of the days
    L = lsqvce.solveLinkedDays(C, [2 4], 1e-7, 5);
    S = lsqvce.solveContributions(C, ones(1, numel(C.days)));
    % tol: the departures' share is sigma^2 = 1e-14 against information of order 1e3
    tc.verifyEqual(L.x, S.x, 'RelTol', 1e-9);
    tc.verifyEqual(L.sigma0, S.sigma0, 'RelTol', 1e-9);
    % no correlation: a fit with one parameter per day and column under the same prior
    L = lsqvce.solveLinkedDays(C, [2 4], 0.4, 0);
    R = lsqvce.fit(linkedTask(tc.TestData.days, 0.4), Verbose=false);
    % tol: 1e-8 relative, the bound of solveContributions against fit (WP-158)
    tc.verifyEqual(L.x, R.x, 'RelTol', 1e-8);
    tc.verifyEqual(L.Cxx, R.sol.Cxx, 'RelTol', 1e-7, 'AbsTol', 1e-12);
    tc.verifyEqual(L.sigma0, R.sigma0, 'RelTol', 1e-8);
    res = R.residuals(Verbose=false);
    % tol: 1e-8 relative, as above
    tc.verifyEqual([L.departure(:, 2); L.departure(:, 4)], ...
        [res.sys.y(7:8); res.sys.y(15:16)], 'RelTol', 1e-8);
end

function testResidualsTakeEveryDaysOwnParameters(tc)
% categories: reference, contract
    J = [2 4];
    L = lsqvce.solveLinkedDays(tc.TestData.C, J, 0.5, 6);
    lastwarn('');
    res = tc.TestData.R.linkedResiduals(L, Verbose=false);
    [~, id] = lastwarn;
    tc.verifyEmpty(id, 'the residual pass agrees with the solution');
    % tol: 1e-9 relative, the pass's own agreement bound is 1e-6
    tc.verifyEqual(res.sigma0, L.sigma0, 'RelTol', 1e-9);
    tc.verifyEqual(res.vPv, L.vPv, 'RelTol', 1e-9);
    for e = res.sys.obs
        k = find(L.days == e.day);
        [A, B, l] = dayData(e.day);
        x = L.x;  x(J) = x(J) + L.departure(:, k);
        % tol: rounding of residuals of order 1
        tc.verifyEqual(e.v, l - A * x - B * L.locals([L.locals.day] == e.day).y, 'AbsTol', 1e-11);
    end
    % a finite Snoop runs in the same pass
    res = tc.TestData.R.linkedResiduals(L, Verbose=false, Snoop=6);
    tc.verifySize(res.sys.obs(1).z, [numel(res.sys.obs(1).v) 1]);
end

function testAProbeIsTheSolutionOfItsOwnData(tc)
% categories: reference, contract
    % two probes as common parameters: the data's solution is that of the run without them,
    % and each probe's that of a run whose observations are the probe (its prior value zero)
    J = [4 2];  days = tc.TestData.days;  span = {'Days', [days 9]};
    noise = @(day, q) randn(RandStream('twister', 'Seed', 1000 * q + day), 40, 1);
    R = lsqvce.fit(linkedTask(days, [], @(day) [noise(day, 1), noise(day, 2)]), Verbose=false);
    L = lsqvce.solveLinkedDays(R.contributions(), J, 0.5, 6, 'Probe', [6 7], span{:});
    plain = lsqvce.solveLinkedDays(tc.TestData.C, J, 0.5, 6, span{:});
    % tol: 1e-9 relative, the bound of the dense comparison
    tol = {'RelTol', 1e-9, 'AbsTol', 1e-11};
    tc.verifyEqual(L.x, [plain.x; 0; 0], tol{:});
    tc.verifyEqual(L.Cmean, blkdiag(plain.Cmean, zeros(2)), tol{:});
    tc.verifyEqual(L.departure, plain.departure, tol{:});
    tc.verifyEqual([L.r L.sigma0], [plain.r plain.sigma0], tol{:});
    tc.verifyEqual(L.logLikelihood, plain.logLikelihood, tol{:});
    lastwarn('');
    res = R.linkedResiduals(L, Verbose=false);
    [~, id] = lastwarn;
    tc.verifyEmpty(id, 'the residual pass agrees with the solution');
    % tol: 1e-9 relative, the pass's own agreement bound is 1e-6
    tc.verifyEqual(res.sigma0, plain.sigma0, 'RelTol', 1e-9);
    for q = 1:2
        own = lsqvce.fit(linkedTask(days, [], [], @(day) noise(day, q)), Verbose=false);
        Lq = lsqvce.solveLinkedDays(own.contributions(), J, 0.5, 6, span{:});
        tc.verifyEqual(L.probe(q).x(1:5), Lq.x, tol{:});
        tc.verifyEqual(L.probe(q).departure, Lq.departure, tol{:});
        v = own.linkedResiduals(Lq, Verbose=false);
        for j = 1:numel(days)
            % tol: rounding of residuals of order 1
            tc.verifyEqual(res.sys.obs(j).vProbe(:, q), v.sys.obs(j).v, 'AbsTol', 1e-10);
        end
    end
    tc.verifyEmpty(own.linkedResiduals(Lq, Verbose=false).sys.obs(1).vProbe);
    f = @(p) lsqvce.solveLinkedDays(R.contributions(), J, 0.5, 6, 'Probe', p);
    for bad = {8, [6 6], 4, 5, [1 3 5 6 7]}           % none, twice, varies, has a prior
        tc.verifyError(@() f(bad{1}), 'lsqvce:solveLinkedDays:badProbe');
    end
end

function testRefusals(tc)
% categories: contract, robustness
    C = tc.TestData.C;  R = tc.TestData.R;
    f = @lsqvce.solveLinkedDays;
    tc.verifyError(@() f(rmfield(C, 'items'), 2, 1, 1), 'lsqvce:solveLinkedDays:badContributions');
    tc.verifyError(@() f(C, [2 2], 1, 1), 'lsqvce:solveLinkedDays:badColumns');
    tc.verifyError(@() f(C, 6, 1, 1), 'lsqvce:solveLinkedDays:badColumns');
    tc.verifyError(@() f(C, 2, 0, 1), 'lsqvce:solveLinkedDays:badProcess');
    tc.verifyError(@() f(C, 2, 1, Inf), 'lsqvce:solveLinkedDays:badProcess');
    tc.verifyError(@() f(C, [2 4], [1 1 1], 1), 'lsqvce:solveLinkedDays:badProcess');
    tc.verifyError(@() f(C, 2, 1, 1, 'Days', 1:3), 'lsqvce:solveLinkedDays:badDays');
    normal = C;  normal.backend = 'normal';
    tc.verifyError(@() f(normal, 2, 1, 1), 'lsqvce:solveLinkedDays:needsFactor');
    blind = C;                                             % nothing observes parameter 1
    for i = 1:numel(blind.items)
        rows = blind.items(i).red.Rows;  rows(:, 1) = 0;
        blind.items(i).red = lsqvce.engine.ReducedContribution.fromRows(blind.items(i).red.r, rows);
    end
    blind.prior = [];
    tc.verifyError(@() f(blind, 2, 1, 1), 'lsqvce:solveLinkedDays:rankDeficient');
    L = f(C, 2, 1, 1);
    tc.verifyError(@() R.linkedResiduals(rmfield(L, 'days')), 'lsqvce:Results:notLinked');
    L.x(end) = [];
    tc.verifyError(@() R.linkedResiduals(L), 'lsqvce:Results:notLinked');
end

%% ===================================================== fixtures
function [A, B, l] = dayData(day)
%DAYDATA  One day: 40 observations of 5 common parameters and 2 of its own.
    s = RandStream('twister', 'Seed', 40 + day);
    t = linspace(-1, 1, 40).';
    A = [randn(s, 40, 3), t.^2, t.^3];
    B = [ones(40, 1), t];
    x = [1; -2; 0.5; 3; 0.2] + [0; 0.4; 0; -0.6; 0] * sin(day);
    l = A * x + B * [day; -1] + 0.2 * randn(s, 40, 1);
end

function task = linkedTask(days, dailySigma, probe, own)
%LINKEDTASK  The days as a task; with dailySigma two parameters more per day, under that prior;
%   with probe(day) (40 x P) as many common parameters more; own(day) replaces the observations.
    task = lsqvce.TaskDefinition(Days=days);
    probes = nargin > 2 && ~isempty(probe);
    replaced = nargin > 3;
    task.addCommon("p" + (1:5));
    if probes, task.addCommon("probe" + (1:size(probe(1), 2))); end
    task.addPrior("p5", On="^p5$", Value=0, Sigma=2);
    sys = task.addSystem("gauge");
    sys.addLocal(["bias" "drift"], Scope="day");
    daily = nargin > 1 && ~isempty(dailySigma);
    if daily
        sys.addLocal(["d2" "d4"], Scope="day");
        sys.addPrior("daily", On="^d[24]$", Value=0, Sigma=dailySigma);
    end
    sys.addStream("y", Build=@build, Noise=lsqvce.Noise.white(0.2));

    function out = build(day, ctx)
        [A, B, l] = dayData(day);
        if probes, A = [A, probe(day)]; end
        if replaced, l = own(day); end
        partials = {["bias" "drift"], B};
        if daily, partials(2, :) = {["d2" "d4"], A(:, [2 4])}; end
        out = ctx.newDay().addArc(A, l, (1:numel(l)).', Local=partials);
    end
end

function D = denseSolution(obsDays, days, J, sigma, tau)
%DENSESOLUTION  The model by generalised least squares, the departures in the covariance.
    s = 0.2;  nx = 5;  nd = numel(J);  nD = numel(obsDays);  nM = numel(days);
    [X, Z, y] = deal([]);
    for i = 1:nD
        [A, B, l] = dayData(obsDays(i));
        Xi = zeros(numel(l), nx + 2 * nD);  Xi(:, 1:nx) = A;  Xi(:, nx + 2*i + (-1:0)) = B;
        Zi = zeros(numel(l), nd * nM);  Zi(:, nd * (find(days == obsDays(i)) - 1) + (1:nd)) = A(:, J);
        X = [X; Xi];  Z = [Z; Zi];  y = [y; l]; %#ok<AGROW>
    end
    S = zeros(nd * nM);
    for a = 1:nd
        dt = abs(days(:) - days(:).');
        c = double(dt == 0);
        if tau(a) > 0, c = exp(-dt / tau(a)); end
        S(a:nd:end, a:nd:end) = sigma(a)^2 * c;
    end
    V = s^2 * eye(numel(y)) + Z * S * Z.';
    X(end+1, 5) = 1;  y(end+1) = 0;  Z(end+1, :) = 0;  V = blkdiag(V, 4);   % the prior on p5
    F = chol(V, 'lower');
    Xw = F \ X;  yw = F \ y;  Zw = F \ Z;
    Q = inv(Xw.' * Xw);
    b = Xw \ yw;
    e = yw - Xw * b;
    D.vPv = e.' * e;  D.r = numel(y) - size(X, 2);
    s0sq = D.vPv / D.r;
    d = S * (Zw.' * e);
    K = S * (Zw.' * Xw);                                   % d-error against b-error: -K Q
    Qdd = S - S * (Zw.' * Zw) * S + K * Q * K.';
    Qdx = -K * Q;
    D.x = b(1:nx);  D.Cxx = s0sq * Q(1:nx, 1:nx);
    D.departure = reshape(d, nd, nM);
    D.departureStd = reshape(sqrt(s0sq * diag(Qdd)), nd, nM);
    own = 2 * diag(Qdx(:, repmat(J(:).', 1, nM))) + repmat(diag(Q(J, J)), nM, 1);
    D.valueStd = reshape(sqrt(s0sq * (diag(Qdd) + own)), nd, nM);
    E = zeros(nx, nd);  E(J, :) = eye(nd);
    W = kron(ones(1, nM) / nM, E);                         % the mean departure from d
    D.mean = D.x + W * d;
    Cx = Qdx(:, 1:nx);
    D.Cmean = s0sq * (Q(1:nx, 1:nx) + W * Cx + (W * Cx).' + W * Qdd * W.');
    D.y = reshape(b(nx+1:end), 2, nD);
    D.Cyy = s0sq * reshape(diag(Q(nx+1:end, nx+1:end)), 2, nD);
    D.logLikelihood = -(D.vPv + 2 * sum(log(diag(F))) - log(det(Q))) / 2;
end
