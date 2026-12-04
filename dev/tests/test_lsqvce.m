function tests = test_lsqvce
%TEST_LSQVCE  Unit tests for the lsqvce toolbox.
%
%   Run with:  results = runtests('tests/test_lsqvce.m')
%
%   Every numerical tolerance here was established by cross-validating an
%   independent implementation of the same algorithms against dense textbook
%   formulae and against Monte-Carlo sampling theory. They are not guesses.
%
%   Updated 2026-10-14 (CEST, UTC+02:00), WP-135 (third review, lane 1): the
%   critical values in the far tail (alpha 1e-17; tau's bound sqrt(r) is
%   attained in floating point at 1e-300, so <=). With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Generated with assistance from Claude (Anthropic), Claude Opus 4.8,
%   2026-07-11.

tests = functiontests(localfunctions);
end

%% ===================================================== fixtures
function setupOnce(tc)
    seedFor(tc, 42);   % R7-45: was a bare rng(42) that leaked to later suites
    tc.TestData.mk = @makeProblem;
end

function [A, l, p, xt] = makeProblem(n, u, seed, outliers)
    if nargin < 4, outliers = []; end
    rs = RandStream('mt19937ar', 'Seed', seed);
    A  = randn(rs, n, u);
    xt = randn(rs, u, 1);
    sg = 0.5 + rand(rs, n, 1);
    p  = 1 ./ sg.^2;
    l  = A * xt + sg .* randn(rs, n, 1);
    for k = 1:size(outliers, 1)
        i = outliers(k, 1);  m = outliers(k, 2);
        l(i) = l(i) + m * sg(i);
    end
end

function B = chop(A, l, p, nb)
    n = numel(l);
    e = round(linspace(0, n, nb + 1));
    B = cell(nb, 1);
    for k = 1:nb
        idx = (e(k)+1):e(k+1);
        B{k} = {A(idx,:), l(idx), p(idx)};
    end
end

function f = srcOf(B)
    f = @(k) deal(B{k}{1}, B{k}{2}, B{k}{3});
end

function [u, src, gsrc, nb] = vcSmall()
% A small, well-conditioned 2-group varComp problem shared by the TraceMethod
% parity tests: enough redundancy that the machinery check and the exact
% components are both meaningful, small enough to stay fast.
    rs = RandStream('mt19937ar', 'Seed', 23);
    u = 5;  ng = 400;  n = 2*ng;  nb = 8;
    A = randn(rs, n, u);  xt = randn(rs, u, 1);
    g = [ones(ng,1); 2*ones(ng,1)];
    p = ones(n, 1);
    l = A*xt + randn(rs, n, 1);
    B  = chop(A, l, p, nb);
    gB = chop(A, g, p, nb);
    src  = srcOf(B);
    gsrc = @(k) gB{k}{2};
end

%% ================================================ stat kernel
function test_normCrit_textbook(tc)
% categories: precision, reference
    % The classic Baarda threshold.
    % tol: closed-form literature value; kernel's own accuracy claim (help text) bounds the error, tol adds headroom
    verifyEqual(tc, lsqvce.kernel.stat.normCrit(0.001), 3.29053, 'AbsTol', 1e-4);
end

function test_delta0_textbook(tc)
% categories: precision, reference
    % The classic MDB non-centrality, alpha=0.001 beta=0.20.
    % tol: closed-form literature value; kernel's own accuracy claim (help text) bounds the error, tol adds headroom
    verifyEqual(tc, lsqvce.kernel.stat.delta0(0.001, 0.20), 4.1321, 'AbsTol', 1e-3);
end

function test_chi2Inv_roundtrip(tc)
% categories: precision
    % The only meaningful accuracy test of a quantile is that plugging it back
    % into the CDF returns the probability you asked for.
    for r = [1 2 5 10 100 1e4 1e6]
        for p = [1e-6 0.005 0.5 0.995 1-1e-6]
            x = lsqvce.kernel.stat.chi2Inv(p, r);
            back = lsqvce.kernel.stat.chi2Cdf(x, r);
            % tol: quantile/CDF round-trip through base-MATLAB special functions; their relative error is ~1e-14, bound leaves headroom
            verifyEqual(tc, back, p, 'RelTol', 1e-8, ...
                sprintf('chi2Inv round-trip failed at r=%g p=%g', r, p));
        end
    end
end

function test_stat_contract_rejections(tc)
% categories: contract
% WP-43 (audit check 16): the stat kernel documents three rejection ids
% (badProb, badDof, sizeMismatch) and none was exercised directly. Rejected
% calls run before the body -- microseconds each. The badProb message must
% name the calling quantile (the "offending field" promise of the contract).
    % try/catch capture (WP-39 pattern): verifyError's output-argument form
    % errored on the function-based TestCase in CI (round-1 red) -- assert
    % the id AND the caller-naming message through the caught exception.
    caught = MException.empty;
    try
        lsqvce.kernel.stat.chi2Inv(1.5, 5);
    catch e
        caught = e;
    end
    tc.verifyNotEmpty(caught, 'p outside (0,1) must be rejected');
    tc.verifyEqual(caught.identifier, 'lsqvce:stat:badProb');
    tc.verifySubstring(caught.message, 'chi2Inv');    % message names the caller
    tc.verifyError(@() lsqvce.kernel.stat.chi2Inv(NaN, 5),   'lsqvce:stat:badProb');
    tc.verifyError(@() lsqvce.kernel.stat.chi2Inv(0.5, 0),   'lsqvce:stat:badDof');
    tc.verifyError(@() lsqvce.kernel.stat.tInv(0.9, -1),     'lsqvce:stat:badDof');
    tc.verifyError(@() lsqvce.kernel.stat.chi2Inv([0.1 0.5], [1;2;3]), ...
                   'lsqvce:stat:sizeMismatch');
end

function test_chi2Inv_singular_density(tc)
% categories: precision, robustness
    % r = 1 makes the chi2 density diverge at the origin. A Newton iteration
    % in x stalls here; the log-space iteration must not.
    x = lsqvce.kernel.stat.chi2Inv(1e-6, 1);
    % tol: quantile/CDF round-trip through base-MATLAB special functions; their relative error is ~1e-14, bound leaves headroom
    verifyEqual(tc, lsqvce.kernel.stat.chi2Cdf(x, 1), 1e-6, 'RelTol', 1e-9);
end

function test_chi2Inv_far_lower_tail(tc)
% categories: precision, robustness
    % WP-132 (review low 30): below p ~ 1e-40 the damped Newton from
    % Wilson-Hilferty's fallback seed ran out of its 100 steps and stopped
    % wherever it was (r = 1, p = 1e-60: 9e31 times too large;
    % dev/validation/wp132_chi2inv_mirror.py). Round trip down to 1e-300.
    for r = [0.5 1 2 10 100 1e3 1e4]
        for p = [1e-45 1e-60 1e-100 1e-200 1e-300]
            x = lsqvce.kernel.stat.chi2Inv(p, r);
            if x < realmin, continue, end      % below realmin: the case below
            % tol: quantile/CDF round-trip through gammainc, whose relative error
            % in the series regime is ~1e-14; the bound leaves headroom
            verifyEqual(tc, lsqvce.kernel.stat.chi2Cdf(x, r), p, 'RelTol', 1e-8, ...
                sprintf('chi2Inv round-trip failed at r=%g p=%g', r, p));
        end
    end
    % a quantile below realmin is the series' leading term, pi/2 p^2 at r = 1
    % (1.6e-400 here): it underflows to 0, never a finite wrong number
    verifyEqual(tc, lsqvce.kernel.stat.chi2Inv(1e-200, 1), 0);
    % and the closed form where it is representable: r = 2 is exponential,
    % x = -2 log(1 - p) = 2p (1 + p/2 + ...)
    % tol: the closed form 2p is exact to O(p) relative; 1e-12 bounds the solver
    verifyEqual(tc, lsqvce.kernel.stat.chi2Inv(1e-150, 2), 2e-150, 'RelTol', 1e-12);
end

function test_tau_is_bounded_by_sqrt_r(tc)
% categories: reference
    % Pope's tau cannot exceed sqrt(r). This is the formal statement that a
    % weak network cannot detect its own blunders, and the toolbox relies on
    % it to warn that snooping has become vacuous.
    for r = [3 5 10 30]
        tcv = lsqvce.kernel.stat.tauCrit(1e-8, r);
        verifyLessThan(tc, tcv, sqrt(r) + 1e-9);
    end
end

function test_tau_tends_to_normal(tc)
% categories: precision
    % tol: tau -> normal is an ASYMPTOTIC limit at r = 1e7, not an identity;
    % the O(1/r) remainder sets the 1e-3 bar
    verifyEqual(tc, lsqvce.kernel.stat.tauCrit(0.001, 1e7), ...
                    lsqvce.kernel.stat.normCrit(0.001), 'AbsTol', 1e-3);
end

function test_madCrit_is_student_t_on_half_the_redundancy(tc)
% categories: precision, reference, contract
    % WP-128: a MAD-scaled residual is not Pope's tau (63x the nominal
    % family-wise false alarms at n = 30); madCrit is Student t with nu = r/2,
    % calibrated to the nominal level (dev/validation/wp128_mad_crit_mirror.py;
    % user decision 2026-10-13). Reference values: scipy.stats.t.ppf(1 - a/2, r/2).
    % tol: 1e-9 -- tInv inverts betaincinv to ~1e-12; scipy agrees to rounding
    verifyEqual(tc, lsqvce.kernel.stat.madCrit(1e-3, 100), 3.496012881811176, 'AbsTol', 1e-9);
    verifyEqual(tc, lsqvce.kernel.stat.madCrit(2e-5, 42), 5.468561135266299, 'AbsTol', 1e-9);
    % it is NOT bounded by sqrt(r) like tau, and lies above the normal value
    verifyGreaterThan(tc, lsqvce.kernel.stat.madCrit(2e-5, 42), lsqvce.kernel.stat.tauCrit(2e-5, 42));
    verifyGreaterThan(tc, lsqvce.kernel.stat.madCrit(2e-5, 42), lsqvce.kernel.stat.normCrit(2e-5));
    verifyEqual(tc, lsqvce.kernel.stat.madCrit(1e-3, 1), Inf, 'no redundancy: nothing is testable');
end

function test_critical_values_hold_in_the_far_tail(tc)
% categories: precision, reference, robustness
    % WP-135 (review 3, lane 1): the critical values are formed from the upper
    % tail. 1 - alpha/2 rounds to 1 below alpha ~ 1.1e-16 (a Bonferroni
    % alpha / n at n ~ 1e13, or Alpha = 1e-8 at n = 1e8): normCrit and madCrit
    % came back Inf, Pope's tau NaN (Inf / Inf) -- the test switched itself off.
    % Reference values: scipy.stats (norm.isf, t.isf; tau = sqrt(r) /
    % sqrt(1 + (r-1)/t^2)) at alpha = 1e-17.
    % tol: 1e-9 relative -- erfcinv / betaincinv invert to ~1e-12 in the far
    % tail; scipy agrees to rounding
    a = 1e-17;
    verifyEqual(tc, lsqvce.kernel.stat.normCrit(a), 8.573944076720883, 'RelTol', 1e-9);
    verifyEqual(tc, lsqvce.kernel.stat.tCrit(a, 29), 18.704488771359433, 'RelTol', 1e-9);   % tol: as above
    verifyEqual(tc, lsqvce.kernel.stat.tauCrit(a, 30), 5.26342326817721, 'RelTol', 1e-9);  % tol: as above
    verifyEqual(tc, lsqvce.kernel.stat.madCrit(a, 30), 47.18282507188198, 'RelTol', 1e-9); % tol: as above
    % tol: delta0's bisection stops at 1e-12 absolute
    verifyEqual(tc, lsqvce.kernel.stat.delta0(a, 0.20), 9.415565310293797, 'AbsTol', 1e-9);
    % the bound, finite: at 1e-300, (r-1)/t^2 ~ 1e-150 and tau rounds to sqrt(5)
    tauFar = lsqvce.kernel.stat.tauCrit(1e-300, 5);
    verifyTrue(tc, isfinite(tauFar));
    verifyLessThanOrEqual(tc, tauFar, sqrt(5));
    % the textbook value is unchanged by the upper-tail form
    % tol: two exact forms of the same quantile, rounding only
    verifyEqual(tc, lsqvce.kernel.stat.normCrit(1e-3), 3.2905267314918945, 'RelTol', 1e-14);
end

function test_tCrit_holds_at_large_dof(tc)
% categories: precision, reference
    % WP-180 (numerics review of 7.5.0, N-009): the beta form
    % betaincinv(alpha, nu/2, 1/2) lost 1 - x to cancellation and was itself
    % inaccurate for large nu: 1.5e-2 relative at nu = 3e7 .. 1e12, 0.22 at
    % alpha 1e-17 -- Pope's tau inherited it. From nu = 1e4 on, tCrit is the
    % Cornish-Fisher expansion in the normal critical value (four terms).
    % Reference: 50-digit mpmath roots of I_x(nu/2, 1/2) = alpha
    % (dev/validation/wp180_tcrit_mirror.py).
    T = [1e-3  1e4   3.2914999659416046741
         1e-10 1e4   6.4738805419911057602
         1e-3  3e7   3.2905270558162792662
         1e-10 3e7   6.466953394943419337
         1e-3  1e9   3.2905267412216254768
         0.05  1e9   1.9599639869123254449
         1e-17 1e9   8.5739442364374237759
         1e-3  1e12  3.290526731501624518];
    for i = 1:size(T, 1)
        % tol: 1e-13 relative -- the expansion is exact to 3.3e-14 at nu 1e4,
        % 3e-16 from 1e5 (mirror); erfcinv adds rounding
        verifyEqual(tc, lsqvce.kernel.stat.tCrit(T(i, 1), T(i, 2)), T(i, 3), 'RelTol', 1e-13, ...
            sprintf('tCrit(%g, %g)', T(i, 1), T(i, 2)));
    end
    % below the switch the beta form: nu = 9999 against the same reference
    % tol: 1e-9 relative -- the claim (verdict ACCURACY); betaincinv measured
    % 6e-11 at nu 1e6 in the review, better below
    verifyEqual(tc, lsqvce.kernel.stat.tCrit(1e-3, 9999), 3.2915000633009318498, 'RelTol', 1e-9);
    % tInv is tCrit with a sign
    % tol: 1e-13 -- as above
    verifyEqual(tc, lsqvce.kernel.stat.tInv(1 - 5e-4, 1e9), 3.2905267412216254768, 'RelTol', 1e-13);
    verifyEqual(tc, lsqvce.kernel.stat.tInv(5e-4, 1e9), -3.2905267412216254768, 'RelTol', 1e-13);
    % Pope's tau at r = 1e9 + 1 tends to the same value (it was 1.5e-2 off)
    % tol: 1e-8 -- tau = t sqrt(r/(r - 1 + t^2)) differs from t by t^2/(2r)
    verifyEqual(tc, lsqvce.kernel.stat.tauCrit(1e-3, 1e9 + 1), 3.2905267412216254768, 'RelTol', 1e-8);
end

function test_delta0_under_student_t(tc)
% categories: precision, reference, metamorphic
    % WP-180 (numerics review of 7.5.0, N-011): under Test "mad" the threshold
    % is Student t (nu = r/2), and delta0 must be the non-centrality at which
    % THAT test has power 1 - beta. The normal value (4.99 at n 30, u 10)
    % made the "80 %" MDB a 15 % one. Reference: the mirror's integral,
    % checked against 2e6 Monte Carlo draws to 0.7 se
    % (dev/validation/wp180_tcrit_mirror.py).
    % tol: 1e-7 absolute -- integral RelTol 1e-10 over a power slope ~0.3
    verifyEqual(tc, lsqvce.kernel.stat.delta0(1e-3/30, 0.20, 10), 8.468213551484805, 'AbsTol', 1e-7);
    verifyEqual(tc, lsqvce.kernel.stat.delta0(0.05, 0.20, 3), 4.255898686515593, 'AbsTol', 1e-7);   % tol: as above
    verifyEqual(tc, lsqvce.kernel.stat.delta0(1e-3, 0.20, 100), 4.2473921865753255, 'AbsTol', 1e-7); % tol: as above
    % tol: 1e-6 relative -- nu = 1: the MDB is 200x the normal one
    verifyEqual(tc, lsqvce.kernel.stat.delta0(1e-3, 0.20, 1), 815.8614014438331, 'RelTol', 1e-6);
    % metamorphic: nu -> Inf is the normal law; nu omitted is nu = Inf
    % tol: 1e-8 relative -- the gap at nu = 1e9 is 2.7e-9 (mirror)
    verifyEqual(tc, lsqvce.kernel.stat.delta0(1e-3, 0.20, 1e9), lsqvce.kernel.stat.delta0(1e-3, 0.20), 'RelTol', 1e-8);
    verifyEqual(tc, lsqvce.kernel.stat.delta0(1e-3, 0.20, Inf), lsqvce.kernel.stat.delta0(1e-3, 0.20));
    % and it lies above the normal value at every finite nu
    for nu = [2 10 1e3 1e5]
        verifyGreaterThan(tc, lsqvce.kernel.stat.delta0(1e-3, 0.20, nu), lsqvce.kernel.stat.delta0(1e-3, 0.20));
    end
    ok = false;
    try
        lsqvce.kernel.stat.delta0(1e-3, 0.20, 0);
    catch e
        ok = strcmp(e.identifier, 'lsqvce:stat:badDof');
    end
    verifyTrue(tc, ok, 'nu <= 0 is refused');
end

function test_fCrit_and_fInv_on_the_squared_cauchy(tc)
% categories: precision, reference
    % WP-180 (numerics review of 7.5.0, N-014): fInv clamped xb at 1 - eps and
    % formed 1 - xb by subtraction; F(1,1) at 1 - 1e-9 came back 99 % off.
    % fCrit takes the upper tail itself (verdict.ftest's critical value), and
    % fInv forms 1 - xb as its own inverse. Oracle: F(1,1) is a squared
    % Cauchy, P(F > x) = 1 - (2/pi) atan(sqrt(x)), so the upper-tail critical
    % value is cot(pi alpha / 2)^2 and the quantile tan(pi p / 2)^2.
    for a = [1e-3 1e-5 1e-7 1e-9 1e-12 1e-15]
        % tol: 1e-10 relative -- betaincinv in the far tail; cot is exact to rounding
        verifyEqual(tc, lsqvce.kernel.stat.fCrit(a, 1, 1), cot(pi*a/2)^2, 'RelTol', 1e-10, ...
            sprintf('fCrit(%g, 1, 1)', a));
    end
    for p = [0.1 0.5 0.9 1 - 2^-30]
        % the oracle as cot(pi (1 - p) / 2)^2 above the median: 1 - p is exact
        % there (Sterbenz), while tan(pi p / 2) at 1 - 2^-30 sits 1.5e-9 from
        % its pole and the rounding of pi p / 2 alone costs 1.2e-8
        ref = tan(pi*p/2)^2;  if p > 0.5, ref = cot(pi*(1 - p)/2)^2; end
        % tol: 1e-10 relative -- as above; 1 - 2^-30 is exact, so the argument costs nothing
        verifyEqual(tc, lsqvce.kernel.stat.fInv(p, 1, 1), ref, 'RelTol', 1e-10, ...
            sprintf('fInv(%g, 1, 1)', p));
    end
    % the two are one quantile where 1 - alpha is exact
    % tol: 1e-12 relative -- two routes through betaincinv
    verifyEqual(tc, lsqvce.kernel.stat.fCrit(0.25, 3, 40), lsqvce.kernel.stat.fInv(0.75, 3, 40), 'RelTol', 1e-12);
    verifyEqual(tc, lsqvce.kernel.stat.fCrit(0.5, 7, 2), lsqvce.kernel.stat.fInv(0.5, 7, 2), 'RelTol', 1e-12);  % tol: as above
end

%% ================================================ accumulator
function test_redundancy_sum_identity(tc)
% categories: precision
    % sum(r_i) == n - u, exactly. This identity is the toolbox's own integrity
    % check and must hold to machine precision.
    [A, l, p] = tc.TestData.mk(400, 5, 21);
    B = chop(A, l, p, 11);
    [~, D] = flatAdjust(5, srcOf(B), 11, 'verbose', false);
    % tol: exact-path identity (same numbers recombined); house round-trip bound 1e-12/1e-10 (HANDOVER 6.1.2)
    verifyEqual(tc, D.sumR, D.r, 'RelTol', 1e-10);
end

function test_redundancy_in_unit_interval(tc)
% categories: contract
    [A, l, p] = tc.TestData.mk(300, 6, 33);
    B = chop(A, l, p, 7);
    [~, D] = flatAdjust(6, srcOf(B), 7, 'verbose', false);
    verifyGreaterThanOrEqual(tc, min(D.rNum), 0);
    verifyLessThanOrEqual(tc, max(D.rNum), 1);
end

function test_outliers_are_found(tc)
% categories: contract
    [A, l, p] = tc.TestData.mk(800, 6, 77, [17 9; 400 -8; 700 7]);
    B = chop(A, l, p, 10);
    [~, D] = flatAdjust(6, srcOf(B), 10, 'verbose', false, ...
                            'bonferroni', false);
    verifyTrue(tc, all(ismember([17 400 700], D.flagIdx)), ...
        'planted outliers were not all flagged');
end

function test_uncontrolled_observation_no_nan(tc)
% categories: precision, robustness | tags: diagnostics
    % A parameter seen by exactly one observation makes that observation
    % completely uncontrolled: r_i = 0 and w_i = 0/0. The code must clamp
    % rather than emit NaN, and must REPORT the observation as untestable.
    rs = RandStream('mt19937ar','Seed',13);
    n = 60; u = 6;
    A = randn(rs,n,u);
    A(:,6) = 0;  A(7,6) = 1;            % param 6 <- obs 7 alone
    l = randn(rs,n,1);  p = ones(n,1);
    B = chop(A, l, p, 4);
    [~, D] = flatAdjust(u, srcOf(B), 4, 'verbose', false);

    verifyTrue(tc, all(isfinite(D.w)),    'w contains NaN/Inf');
    verifyTrue(tc, all(isfinite(D.rNum)), 'r contains NaN/Inf');
    verifyGreaterThanOrEqual(tc, min(D.rNum), 0);
    verifyLessThan(tc, D.rNum(7), 1e-8);
    verifyGreaterThanOrEqual(tc, D.nUncontrolled, 1);
    verifyTrue(tc, isinf(D.mdb(7)), 'MDB of an uncontrolled obs must be Inf');
    % and the identity still holds
    % tol: redundancy partition identity sum(r_i)=n-u; fp accumulation over n terms, house bound with headroom
    verifyEqual(tc, D.sumR, D.r, 'RelTol', 1e-10);
end

function test_external_reliability_is_exact(tc)
% categories: precision, reference
    % Inject exactly the MDB into the worst observation and check that the
    % parameter really moves by the predicted number of sigmas. This validates
    % the headline reliability claim against brute force.
    rs = RandStream('mt19937ar','Seed',7);
    n = 120; u = 5;
    A = randn(rs,n,u);  l = randn(rs,n,1);  p = ones(n,1);
    B = chop(A, l, p, 3);
    [~, D] = flatAdjust(u, srcOf(B), 3, 'verbose', false);

    i = D.extMaxIdx;  j = D.extMaxPar;
    x1 = (A'*A) \ (A'*l);
    l2 = l;  l2(i) = l2(i) + D.mdb(i);
    x2 = (A'*A) \ (A'*l2);
    realised = abs(x2(j) - x1(j)) / D.sigX(j);

    % tol: independent dense solve of the same system; difference ~ cond*eps, house bounds add headroom (HANDOVER 6.1.2)
    verifyEqual(tc, realised, D.extMax, 'RelTol', 1e-7, ...
        'predicted external reliability does not match brute-force injection');
end

function test_variance_factor_unbiased(tc)
% categories: precision
    % Under a correct model E[s0^2] = sigma0^2 and sd = sqrt(2/r).
    M = 120;  n = 200;  u = 6;
    rat = zeros(M,1);
    for m = 1:M
        [A, l, p] = tc.TestData.mk(n, u, 1000 + m);
        B = chop(A, l, p, 5);
        [~, D] = flatAdjust(u, srcOf(B), 5, 'verbose', false);
        rat(m) = D.varRatio;
    end
    % tol: statistical identity on a finite sample; scatter ~ 1/sqrt(dof) of the fixture, bar sized 4/sqrt(Z)-style (HANDOVER 6.1.2)
    verifyEqual(tc, mean(rat), 1, 'AbsTol', 0.03);
    verifyEqual(tc, std(rat), sqrt(2/(n-u)), 'RelTol', 0.25);
end

function test_bonferroni_suppresses_false_alarms(tc)
% categories: contract
    % With n = 2000 and alpha = 1e-3 uncorrected, ~2 good observations are
    % flagged per realisation by chance. Bonferroni must remove essentially
    % all of them.
    nRaw = 0;  nBonf = 0;  M = 40;
    for m = 1:M
        [A, l, p] = tc.TestData.mk(2000, 6, 5000 + m);
        B = chop(A, l, p, 8);
        [~, Dr] = flatAdjust(6, srcOf(B), 8, 'verbose', false, ...
                                 'bonferroni', false);
        [~, Db] = flatAdjust(6, srcOf(B), 8, 'verbose', false, ...
                                 'bonferroni', true);
        nRaw  = nRaw  + Dr.nFlag;
        nBonf = nBonf + Db.nFlag;
    end
    verifyGreaterThan(tc, nRaw, 0.3 * 0.001 * 2000 * M);
    verifyLessThan(tc, nBonf, 0.2 * nRaw);
end

function test_report_verdict_clean(tc)
% categories: contract | tags: diagnostics
    [A, l, p] = tc.TestData.mk(500, 5, 91);
    B = chop(A, l, p, 6);
    [~, ~, V] = flatAdjust(5, srcOf(B), 6, 'verbose', false);
    verifyTrue(tc, V.integrityOK);
    verifyTrue(tc, any(strcmp(V.verdict, ...
        {'PASS', 'PASS WITH WARNINGS'})), ...
        sprintf('clean data gave verdict "%s"', V.verdict));
end

function test_report_flags_uncontrolled(tc)
% categories: contract | tags: diagnostics
    rs = RandStream('mt19937ar','Seed',31);
    n = 80; u = 5;
    A = randn(rs,n,u);
    A(:,5) = 0;  A(3,5) = 1;
    l = randn(rs,n,1);  p = ones(n,1);
    B = chop(A, l, p, 4);
    [~, ~, V] = flatAdjust(u, srcOf(B), 4, 'verbose', false);
    codes = cellfun(@(f) f.code, V.findings, 'UniformOutput', false);
    verifyTrue(tc, ismember('REL_UNCONTROLLED', codes), ...
        'an uncontrolled observation was not reported');
end
