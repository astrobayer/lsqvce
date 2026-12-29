function tests = test_precision
%TEST_PRECISION  Numerical accuracy and exactness of the lsq toolbox.
%
%   Every test here asserts a NUMBER, not just "it ran". The tolerances are
%   the specification: if one of these loosens, something regressed.
%
%   Run:  results = runtests('tests/test_precision');  disp(table(results))
%
%   See also TEST_RELIABILITY, TEST_SPEED, TEST_LSQACCUM
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-005, A-002, A-018, D-004; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-18 (CEST, UTC+02:00), WP-156: the robust w statistic's
%   kernel -- lawInverse, wSnoop (deletion removes exactly w^2), the truncation
%   deficit and its per-lag consistency. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: testDecorrFactorIsExact's
%   cond is 345, not ~20; the MA whitener's mirror figure is its worst case,
%   2.6e-13; testCheckPSDVerdicts is a precision test. With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-134 (third review): armaACV of a near-unit root is the same law for any n.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-131: armaACV of a sparse AR
%   polynomial. With assistance from Claude (Anthropic), model Claude Opus 5.5.
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    tc.TestData.cfg = makeCfg();
end

%% ================================================== whitening exactness
function testWhitenerIsExactInverseSquareRoot(tc)
% categories: contract
% THE central claim of the toolbox: the FIR whitening filter F satisfies
% F'*F = inv(C) EXACTLY, not approximately. Everything else rests on this.
    a = [1 -1.6 0.9 -0.25];  s = 0.7;
    for n = [20 60 300]
        r  = s^2 * lsqvce.kernel.armaACV(a, 1, n);
        C  = toeplitz(r);
        Ci = C \ eye(n);

        z = zeros(n, 0);
        [~, ~, F] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, eye(n), true);

        relErr = norm(F.'*F - Ci) / norm(Ci);
        tc.verifyLessThan(relErr, 1e-12, ...
            sprintf('n=%d: F''F deviates from inv(C) by %.2e', n, relErr));
    end
end

function testWhitenerIsTheCholeskyFactorItself(tc)
% categories: precision
% The FIR filter is not merely SOME square root of inv(C) -- it IS the Cholesky
% inverse factor. Both are lower triangular, and the triangular square root is
% unique up to sign, so they must coincide row for row.
%
% The steady-state rows are the AR coefficients reversed and divided by sigma;
% the leading p rows are the exact stationary startup block.
    a = [1 -1.6 0.9 -0.25];  s = 0.7;  n = 200;
    r = s^2 * lsqvce.kernel.armaACV(a, 1, n);

    W = lsqvce.kernel.decorrFactor(toeplitz(r));          % dense Cholesky inverse
    z = zeros(n, 0);
    [~, ~, F] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, eye(n), true);

    % tol: both sides are Cholesky factors of the same Toeplitz C (cond ~1e3);
    % eps*cond*|W| ~ 1e-12; 1e-9 adds 3 decades of headroom
    tc.verifyEqual(F, W, 'AbsTol', 1e-9, ...
        'the FIR filter must reproduce chol(C)^-1 exactly');

    % and therefore the normal equations are identical too
    rs = RandStream('mt19937ar','Seed',7);
    X  = randn(rs, n, 6);
    l  = randn(rs, n, 1);
    [~, ~, Xf] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, X, true);
    [~, ~, lf] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, l, true);

    % tol: quadratic forms of the same whitener, eps-level; 1e-11 = 1e4*eps
    tc.verifyEqual(Xf.'*Xf, (W*X).'*(W*X), 'RelTol', 1e-11);
    tc.verifyEqual(Xf.'*lf, (W*X).'*(W*l), 'RelTol', 1e-11);  % tol: same source
end

function testArmaWithMaWhitenerIsTheCholeskyFactor(tc)
% categories: precision, robustness
% WP-127: with an MA part the whitener A(z)/B(z) is recursive, and its state
% must start from the EXACT innovations -- replacing the leading p rows alone
% left rows p+1.. off chol(C)^-1 (whitened variance 10.7 at row 2 for
% b = [1 0.8]). Through covModel, the route lsqvce.fit takes: the filter law
% against the dense Cholesky inverse of its own Cfcn, on an arc longer than
% the exact startup (K = p + the decay of 1/B(z), 325 rows here) and on one
% shorter (all rows exact). Mirror: tests/oracles/wp127_arma_whiten_mirror.py,
% at most 2.6e-13 relative over these three cases (WP-140: 1.7e-13 is case 1).
    cases = {[1 -0.9], [1 0.8], 1.3, 600;  [1 -1.6 0.9 -0.25], [1 0.5 0.3], 0.5, 400; ...
             [1 -0.5], [1 0.4], 0.7, 20};
    for k = 1:size(cases, 1)
        [a, b, s, n] = cases{k, :};
        cm = struct('type', 'arma', 'ar', a, 'ma', b, 'sigma', s);
        [Cfcn, Wfcn] = lsqvce.engine.covModel(cm, (0:n-1).', struct());
        z = zeros(n, 0);
        [~, ~, F] = Wfcn(1:n, z, z, eye(n), struct());
        W = lsqvce.kernel.decorrFactor(Cfcn(1:n, struct()));
        % tol: both are Cholesky inverse factors of the same Toeplitz C (cond
        % up to ~1e4 here); the mirror measures at most 2.6e-13 relative, 1e-9
        % leaves three decades for the platform's rounding
        tc.verifyLessThan(norm(F - W, 'fro') / norm(W, 'fro'), 1e-9, ...
            sprintf('ARMA(%d,%d), n = %d: the filter is chol(C)^-1', numel(a)-1, numel(b)-1, n));
    end
end
function testArmaAcvOfASparseArPolynomial(tc)
% categories: precision, reference
% WP-131: armaACV stopped the impulse response when ONE sample was below eps
% max|h|; for a sparse AR polynomial h is exactly 0 at every other sample long
% before it has decayed, so a = [1 0 0.998] stopped at 512 samples: r(0) 160.5
% instead of 250.25 (tests/oracles/wp131_kernel_mirror.py). Reference, the
% AR(2) with a1 = 0: r(0) = 1/(1 - phi^2), r(1) = 0, r(2) = -phi r(0).
    phi = 0.998;
    r = lsqvce.kernel.armaACV([1 0 phi], 1, 3);
    % tol: 1e-10 relative -- the FFT autocorrelation of an impulse response
    % truncated where its energy is below eps^2 of the total
    tc.verifyEqual(r, [1; 0; -phi] / (1 - phi^2), 'RelTol', 1e-10, 'AbsTol', 1e-9);
    % the seasonal form: x_t = phi4 x_{t-4} + e_t, r(0) = 1/(1 - phi4^2), r(4) = phi4 r(0)
    p4 = 0.995;  r4 = lsqvce.kernel.armaACV([1 0 0 0 -p4], 1, 5);
    % tol: as above
    tc.verifyEqual(r4([1 5]), [1; p4] / (1 - p4^2), 'RelTol', 1e-10);
end

function testSteadyStateRowsAreTheARCoefficients(tc)
% categories: precision
% Explicit structural check: away from the startup block, row k of the whitener
% is [a(p+1) ... a(1)]/sigma placed at columns k-p..k. If this ever breaks, the
% filter argument order has been swapped (numerator/denominator).
    a = [1 -1.6 0.9 -0.25];  s = 0.7;  n = 20;  p = 3;
    r = s^2 * lsqvce.kernel.armaACV(a, 1, n);

    z = zeros(n, 0);
    [~, ~, F] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, eye(n), true);

    expected = fliplr(a) / s;                    % [a3 a2 a1 1]/s
    for k = (p+1):n
        % tol: steady-state rows are the AR stencil EXACTLY; 1e-12 = house
        % factorisation round-trip bound (HANDOVER 6.1.2)
        tc.verifyEqual(F(k, k-p:k), expected, 'AbsTol', 1e-12, ...
            sprintf('row %d is not the AR whitening stencil', k));
    end
end

function testArmaAcvNearTheUnitRootMeetsItsClaim(tc)
% categories: precision, reference
% WP-185 (review of 7.5.0, N-013, probe C_armaACVAR1): the help claimed r(0)
% to "a few eps" up to |root| 0.99998; measured 63 eps at 0.999 and 2757 eps
% (6.1e-13) at 0.99997. It states those now. Reference, AR(1): r(0) =
% 1/((1 - phi)(1 + phi)), 1 - phi exact (Sterbenz).
    for row = [0.999 1e-13; 0.99997 2e-12].'
        phi = row(1);
        r = lsqvce.kernel.armaACV([1 -phi], 1, 1);
        % tol: the stated claim, 1e-13 to 0.999 and 2e-12 beyond (measured
        % 1.4e-14 and 6.1e-13 in the review's run)
        tc.verifyEqual(r, 1 / ((1 - phi) * (1 + phi)), 'RelTol', row(2), sprintf('phi %g', phi));
    end
end

function testPsd2acvSmallArgumentSeriesMeetsItsClaim(tc)
% categories: precision, reference
% WP-185 (review of 7.5.0, L-005): on a fine grid every segment's x = 2 pi
% tau h is below 1e-2 at short lags, where (sin x - x cos x)/x^2 is its
% series x/3 - x^3/30; dropping the cubic term moved r by 1.4e-10 of r(0)
% unnoticed. Reference: hatACV's closed form of the same piecewise-linear
% law (one-sided ordinates 2 S), which shares no formula with psd2acv.
    L = 1001;  f = linspace(0, 0.5, L);  S = 1 ./ (1 + (f / 0.01).^2) + 0.01;  n = 8;
    r = lsqvce.kernel.psd2acv(f, 2 * S, 1, n);
    rh = lsqvce.kernel.hatACV(L, n) * S.';
    % tol: 1e-12 of r(0) -- the mirror 3.4e-16; the claim 1e-11; the dropped
    % cubic 1.4e-10
    tc.verifyLessThan(max(abs(r - rh)) / rh(1), 1e-12, 'the small-x series is exact');
end

function testHatAcvEnvelopeHasNoCancellation(tc)
% categories: precision, reference
% WP-185 (review of 7.5.0, N-015, probe A5): the envelope (1 - cos(w d)) /
% (d w^2) cancelled as d shrinks -- lag 1 at L 20000 4.1e-9 relative. It is
% 2 sin^2(w d / 2) now. Reference, the series: at lag 1, y = 2 pi d,
% K(1, 1) = 2 d (1/2 - y^2/24 + y^4/720) to O(y^6) ~ 1e-25.
    L = 20000;  d = 1 / (2 * (L - 1));  y = 2 * pi * d;
    K = lsqvce.kernel.hatACV(L, 2);
    % tol: 1e-14 relative -- a few eps of one sin and one division
    tc.verifyEqual(K(2, 1), 2 * d * (1/2 - y^2/24 + y^4/720), 'RelTol', 1e-14);
end

function testDecorrFactorIsExact(tc)
% categories: precision
    r = lsqvce.kernel.armaACV([1 -0.9], 1, 120);
    C = toeplitz(r);
    W = lsqvce.kernel.decorrFactor(C);
    % tol: exact identity through a solve with cond(C) = 345 for AR(1) phi=0.9, n=120
    % (limit ((1+phi)/(1-phi))^2 = 361; WP-140: the comment said ~20);
    % house exact-identity bound 1e-10 rel (HANDOVER 6.1.2)
    tc.verifyEqual(W.'*W, C \ eye(120), 'RelTol', 1e-10, 'AbsTol', 1e-9);
    tc.verifyEqual(W*C*W.', eye(120), 'AbsTol', 1e-9);   % tol: same source
end

function testDecorrFactorRescuePathIsUsable(tc)
% categories: contract, precision
% An indefinite covariance must still yield a factor with W*C*W' ~ I. Flooring
% at eps (the old bug) gives cond ~ 1/eps and W*C*W' off by ~1e-1.
    rs = RandStream('mt19937ar','Seed',3);
    n  = 40;
    Q  = randn(rs, n, n);
    C  = Q*Q.';
    [V, d] = eig((C+C.')/2, 'vector');
    d(1:3) = -1e-9;                             % force indefiniteness
    C = V*diag(d)*V.';
    C = (C+C.')/2;

    W = tc.verifyWarning(@() lsqvce.kernel.decorrFactor(C), 'lsqvce:decorrFactor:notPDFloored');

    % reconstruct the floored covariance and check W is its inverse factor
    [V2, d2] = eig((C+C.')/2, 'vector');
    d2 = max(real(d2), 1e-10*max(real(d2)));
    Cf = real(V2)*diag(d2)*real(V2).';
    % tol: the floored covariance is reconstructed through an eig at the
    % 1e-10 eigenvalue floor; 1e-6 = floor * cond headroom, measured stable
    tc.verifyEqual(W*Cf*W.', eye(n), 'AbsTol', 1e-6);
end

%% ================================================== signal processing
function testLevinsonExactOnKnownAR(tc)
% categories: precision
    a0 = [1 -1.6 0.9 -0.25];  s0 = 0.7;
    r  = s0^2 * lsqvce.kernel.armaACV(a0, 1, 8);
    [a, s2] = lsqvce.kernel.levinsonDurbin(r, 3);
    % tol: Levinson on the EXACT ACV of the generator is algebraically exact;
    % 1e-11 = 1e4*eps for the recursion's error growth over p=3 steps
    tc.verifyEqual(a, a0, 'AbsTol', 1e-11);
    tc.verifyEqual(sqrt(s2), s0, 'RelTol', 1e-11);   % tol: same source
end

function testLevinsonReflectionCoefficients(tc)
% categories: precision
% |kappa| < 1 for every order iff the autocovariance is positive definite.
    r = lsqvce.kernel.armaACV([1 -1.6 0.9 -0.25], 1, 21);
    [~, ~, refl] = lsqvce.kernel.levinsonDurbin(r, 20);
    tc.verifyLessThan(max(abs(refl)), 1);
end

function testARMAACVAgainstClosedForm(tc)
% categories: precision
    phi = 0.9;  th = 0.5;
    r  = lsqvce.kernel.armaACV([1 -phi], [1 th], 4);
    r0 = (1 + 2*phi*th + th^2)/(1 - phi^2);
    r1 = phi*r0 + th;
    % tol: closed-form ARMA(1,1) ACV (textbook); FFT truncation of the
    % impulse response is cut at eps relative -- 1e-9 is documented in the
    % armaACV example (help text claims < 1e-8)
    tc.verifyEqual(r(1), r0, 'RelTol', 1e-9);
    tc.verifyEqual(r(2), r1, 'RelTol', 1e-9);   % tol: same source
    tc.verifyEqual(r(3), phi*r1, 'RelTol', 1e-9);   % tol: same; r_k = phi*r_{k-1}, k > q
end

function testPSD2ACVSatisfiesParsevalAtZeroLag(tc)
% categories: precision
% r(0) = trapz(f, S) exactly -- an identity, not an approximation.
    dt = 5;
    f  = linspace(0, 0.5/dt, 8192).';
    H  = 1 ./ (exp(-1i*2*pi*f*dt*(0:3)) * [1 -1.6 0.9 -0.25].');
    S  = 0.7^2 * dt * 2 * abs(H).^2;

    r = lsqvce.kernel.psd2acv(f, S, dt, 4);
    % tol: r(0) = trapz(f,S) is the quadrature IDENTITY (same sum, same order);
    % 1e-12 = house factorisation round-trip bound
    tc.verifyEqual(r(1), trapz(f, S), 'RelTol', 1e-12);
end

function testPSDToACVRoundTrip(tc)
% categories: precision, reference
% PSD of a known AR -> ACV must match the analytic ACV of that AR.
    dt = 5;  a = [1 -1.6 0.9 -0.25];  s = 0.7;
    f  = linspace(0, 0.5/dt, 8192).';
    H  = 1 ./ (exp(-1i*2*pi*f*dt*(0:3)) * a(:));
    S  = s^2 * dt * 2 * abs(H).^2;

    r_num = lsqvce.kernel.psd2acv(f, S, dt, 64);
    r_ana = s^2 * lsqvce.kernel.armaACV(a, 1, 64);
    tc.verifyLessThan(norm(r_num - r_ana)/norm(r_ana), 2e-3);
end

function testPSD2ACVHasNoLagPeriod(tc)
% categories: precision, reference
% R7-01 (WP-111 part 2): a COARSE law (60 bins, the joint estimator's Grid)
% must give its own ACV at every lag of a long arc. Trapezoidal quadrature
% of S cos on nf points is periodic in the lag with period 2(nf-1): on the
% uniform grid covModel used to resample to, r(m-1) came back as r(1) (even
% m) or r(0) (odd m) -- a circulant covariance (Toeplitz cond 3.3e8, measured
% on the runner). The exact integral of the piecewise-linear S has no period.
    L = 60;  phi = 0.5;  dt = 5;
    fN = (0:L-1).' / (2 * (L - 1));
    S  = 2 * dt ./ abs(1 - phi * exp(-2i * pi * fN)).^2;      % one-sided, physical
    f  = fN / dt;
    for m = [255 256 2111]
        r = lsqvce.kernel.psd2acv(f, S, dt, m);
        % tol: the AR(1) correlation at lag m-1 >= 254 is 0.5^254 ~ 0; what the
        % linear interpolant adds is O(1e-8) (measured 1e-8 .. 2e-8); a
        % circulant gives 0.5 or 1
        tc.verifyLessThan(abs(r(m) / r(1)), 1e-6, sprintf('no wrap at m = %d', m));
        % tol: the interpolant of a 60-bin AR(1) law reproduces lag 1 to 1e-3
        tc.verifyEqual(r(2) / r(1), phi, 'AbsTol', 1e-3, sprintf('lag 1 at m = %d', m));
        % tol: cond of the exact law's Toeplitz is ~9 at every size (AR(1) 0.5)
        tc.verifyLessThan(cond(toeplitz(r)), 20, sprintf('well conditioned at m = %d', m));
    end
    % tol: the identity r(0) = trapz(f, S) still holds (the same linear interpolant)
    tc.verifyEqual(r(1), trapz(f, S), 'RelTol', 1e-12);
end

function testCovModelToeplitzLawIsNotCirculant(tc)
% categories: contract, precision
% R7-01 at the seam: covModel 'psd' 'toeplitz' no longer resamples the law
% onto floor(m/2)+1 points; its covariance is psd2acv's exact ACV, so an odd
% arc is not a circulant (the shipped 6.6.1 gave corr(1, m) = 1.000).
    L = 60;  phi = 0.5;  dt = 5;  m = 255;
    fN = (0:L-1).' / (2 * (L - 1));
    cm = struct('type', 'psd', 'fNorm', fN, 'S', 2 ./ abs(1 - phi * exp(-2i * pi * fN)).^2);
    Cfcn = lsqvce.engine.covModel(cm, (0:m-1).' * dt, struct('psdMode', 'toeplitz'));
    C = Cfcn(1:m, struct());
    % tol: as testPSD2ACVHasNoLagPeriod -- ~1e-8 interpolant, a circulant gives 1
    tc.verifyLessThan(abs(C(m, 1) / C(1, 1)), 1e-6, 'epoch 1 and epoch m are not neighbours');
    % tol: cond ~9 for the exact AR(1) 0.5 law, 3.3e8 for the circulant
    tc.verifyLessThan(cond(C), 20);
end

function testCheckPSDVerdicts(tc)
% categories: contract, precision | tags: diagnostics
    dt = 5;  a = [1 -1.6 0.9 -0.25];
    f  = linspace(0, 0.5/dt, 4096).';
    H  = 1 ./ (exp(-1i*2*pi*f*dt*(0:3)) * a(:));
    cm = struct('type','psd', 'f',f, 'S', 0.7^2*dt*2*abs(H).^2);

    chk = lsqvce.engine.checkPSD(cm, dt, struct('arOrder',20), false);
    tc.verifyEqual(chk.verdict, 'good');
    tc.verifyTrue(chk.stable);
    % tol: checkPSD's own 'good' bound (acvRelErr < 1e-3); an AR(20) contains the AR(3) that
    % generated the spectrum, so the refit must land inside it (WP-140: a precision test)
    tc.verifyLessThan(chk.acvRelErr, 1e-3);

    % AR(1) is far too low an order for an AR(3) spectrum
    chkBad = tc.verifyWarning(@() lsqvce.engine.checkPSD(cm, dt, struct('arOrder',1), false), ...
                              'lsqvce:checkPSD:badFit');
    tc.verifyEqual(chkBad.verdict, 'bad');
end

%% ================================================== estimation exactness
function testPreeliminationEqualsJointSolve(tc)
% categories: contract
% Pre-elimination is algebraically exact: the reduced solution must equal the
% monolithic joint solve for [x_c; y_1; ...; y_S] to machine precision.
    cfg  = tc.TestData.cfg;
    days = 1:2;

    sol = runAcc(cfg, days, 'Backend','qr', 'Verbose',false);
    [Af, lf] = assembleFull(cfg, days);
    xf = Af \ lf;

    relErr = norm(sol.x - xf(1:cfg.nc)) / norm(xf(1:cfg.nc));
    tc.verifyLessThan(relErr, 1e-9, ...
        sprintf('Schur complement is not exact: %.2e', relErr));
end

function testBackSubstitutionExact(tc)
% categories: precision
    cfg  = tc.TestData.cfg;
    days = 1:2;

    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', 'Verbose',false);
    for s = cfg.sats, acc.addSystem(s, cfg.nl, binder(cfg,s), days); end
    sol = acc.solve();

    [Af, lf] = assembleFull(cfg, days);
    xf = Af \ lf;

    for k = 1:numel(cfg.sats)
        y    = acc.backSubstitute(cfg.sats(k), sol.x);
        yref = xf(cfg.nc + (k-1)*cfg.nl + (1:cfg.nl));
        tc.verifyEqual(y, yref, 'RelTol', 1e-8);   % tol: dense-vs-batched same algebra; 1e-8 = whitened-path house bound
    end
end

function testLocalCovarianceEqualsTheJointSolve(tc)
% categories: reference, precision
% R7-40: the local block of the monolithic joint covariance s0^2 (A'A)^-1 is
% what localCovariance(sysID, Cxx, s0sq) must return -- with the SOLVE's s0sq.
% It used the store's s0sq_hint (l'l / dof with the commons unsolved), which
% put the verbose locals line ~300x too high (R7 mirror m6_schur_cyy.py).
    cfg  = tc.TestData.cfg;
    days = 1:2;
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', 'Verbose',false);
    for s = cfg.sats, acc.addSystem(s, cfg.nl, binder(cfg,s), days); end
    sol = acc.solve();
    [Af, lf] = assembleFull(cfg, days);
    xf  = Af \ lf;
    s0f = sum((lf - Af*xf).^2) / (size(Af,1) - size(Af,2));
    Cf  = s0f * inv(Af.' * Af);                          %#ok<MINV> the reference, dense on purpose
    for k = 1:numel(cfg.sats)
        iy  = cfg.nc + (k-1)*cfg.nl + (1:cfg.nl);
        Cyy = acc.localCovariance(cfg.sats(k), sol.Cxx, sol.s0sq);
        % tol: dense-vs-batched same algebra; 1e-8 = the whitened-path house bound
        tc.verifyEqual(Cyy, Cf(iy, iy), 'RelTol', 1e-8, ...
            'the local block of the joint covariance, with the solve''s s0^2');
    end
end

function testBatchOverlapGivesMachinePrecision(tc)
% categories: vectorisation
% With overlap = filter memory, batching is EXACT -- not merely accurate.
% With overlap = 0 the filter transient leaks in and costs ~12 orders.
    cfg  = tc.TestData.cfg;
    days = 1:2;

    ref = runAcc(cfg, days, 'Backend','qr','BatchSize',1e9,'Verbose',false);
    ok  = runAcc(cfg, days, 'Backend','qr','BatchSize',100, ...
                 'BatchOverlap',3, 'Verbose',false);
    bad = runAcc(cfg, days, 'Backend','qr','BatchSize',100, ...
                 'BatchOverlap',0, 'Verbose',false);

    eOK  = norm(ok.x  - ref.x)/norm(ref.x);
    eBAD = norm(bad.x - ref.x)/norm(ref.x);

    tc.verifyLessThan(eOK, 1e-12, ...
        sprintf('overlap=p should be exact, got %.2e', eOK));
    tc.verifyGreaterThan(eBAD/eOK, 1e6, ...
        'zero overlap should be catastrophically worse');
end

function testBatchSizeInvariance(tc)
% categories: precision, robustness, vectorisation
% The answer must not depend on how the arc was chopped up.
    cfg = tc.TestData.cfg;
    xRef = [];
    for bs = [37 100 400 1e9]
        s = runAcc(cfg, 1:2, 'Backend','qr', 'BatchSize',bs, ...
                   'BatchOverlap',3, 'Verbose',false);
        if isempty(xRef)
            xRef = s.x;
        else
            % tol: exact-identity claim (overlap makes batching exact);
            % house exact-identity bound 1e-10 rel (HANDOVER 6.1.2)
            tc.verifyEqual(s.x, xRef, 'RelTol', 1e-10, ...
                sprintf('BatchSize = %g changed the answer', bs));
        end
    end
end

function testPSDARMatchesDenseToeplitz(tc)
% categories: precision, vectorisation
% The AR filter path and the dense Cholesky path must give the same normals.
    cfg = tc.TestData.cfg;
    dt  = cfg.dt;  a = [1 -1.6 0.9 -0.25];
    f   = linspace(0, 0.5/dt, 4096).';
    H   = 1 ./ (exp(-1i*2*pi*f*dt*(0:3)) * a(:));
    cfg.cov.pos = struct('type','psd', 'f',f, 'S', 0.7^2*dt*2*abs(H).^2);

    sAR = runAcc(cfg, 1:2, 'Backend','qr','BatchSize',400,'BatchOverlap',20, ...
                 'UserOpt', struct('psdMode','ar','arOrder',20), 'Verbose',false);
    sTP = runAcc(cfg, 1:2, 'Backend','qr','BatchSize',400,'BatchOverlap',20, ...
                 'UserOpt', struct('psdMode','toeplitz'), 'Verbose',false);

    % tol: AR(20) fit vs exact Toeplitz are DIFFERENT models of one PSD;
    % 1e-6 is the measured model-agreement level (v10review.py), not eps
    tc.verifyEqual(sAR.x, sTP.x, 'RelTol', 1e-6);
end

function testWhitenModeCholMatchesFilter(tc)
% categories: precision, vectorisation
% Forcing the dense path must reproduce the filter path.
    cfg = tc.TestData.cfg;
    sF = runAcc(cfg, 1:2, 'Backend','qr','BatchSize',400,'BatchOverlap',10, ...
                'UserOpt', struct('whitenMode','filter'), 'Verbose',false);
    sC = runAcc(cfg, 1:2, 'Backend','qr','BatchSize',400,'BatchOverlap',10, ...
                'UserOpt', struct('whitenMode','chol'), 'Verbose',false);
    % tol: filter vs chol whitening agree at the whitened-path level;
    % 1e-6 measured across seeds (v10review.py), boundary rows differ
    tc.verifyEqual(sF.x, sC.x, 'RelTol', 1e-6);
end

%% ================================================== conditioning
function testQRBeatsNormalOnIllConditioned(tc)
% categories: robustness
% The whole justification for the QR backend: cond(A) versus cond(A)^2.
%
% Measured on the BACKEND IN ISOLATION; the accumulator path is pinned by
% testAccumulatorQRStaysSquareRoot (R7 WP-112). The masking this test used to
% blame on regularisation was structural (review R7-03): until 6.7 the
% accumulator squared the factor before the Schur step.
    muteWarn(tc, 'lsqvce:NormalEqSystem:cancellation');   % tight-fit / ill-conditioned provoker (WP-49 unified id)
    rs = RandStream('mt19937ar','Seed',5);
    m  = 800;   n = 8;

    for k = [4 6 8]                                  % cond(A) = 1e4, 1e6, 1e8
        [U,~] = qr(randn(rs, m, n), 0);
        [V,~] = qr(randn(rs, n, n), 0);
        A = U * diag(logspace(0, -k, n)) * V.';

        xt = randn(rs, n, 1);
        l  = A*xt + 1e-10*randn(rs, m, 1);
        xr = A \ l;                                   % LAPACK reference (QR based)

        accN = lsqvce.engine.NormalEqSystem(n);   accN.add(A, l);
        accQ = lsqvce.engine.QRSystem(n);         accQ.add(A, l);

        xN = accN.solve();
        xQ = accQ.solve();

        eN = norm(xN - xr)/norm(xr);
        eQ = norm(xQ - xr)/norm(xr);

        tc.verifyLessThan(eQ, eN, ...
            sprintf('cond = 1e%d: QR (%.2e) must beat normal (%.2e)', k, eQ, eN));
        tc.verifyLessThan(eQ, 1e-8, ...
            sprintf('cond = 1e%d: QR error %.2e is too large', k, eQ));
    end
end

function testAccumulatorQRStaysSquareRoot(tc)
% categories: precision, robustness
% R7 WP-112 (review R7-03): the ACCUMULATOR path of the QR backend, not the
% backend in isolation. Commons of cond(A) = 1e7 .. 1e9, with and without
% local parameters, one system through BlockAccumulator: x_c must equal the
% dense [A B] \ l to a tiny fraction of its formal sd, and no full-rank
% problem may be refused. Until 6.7 the locals were Schur-eliminated in
% normal form and merge took chol of the reduced N: median 2-3 formal sd off
% at cond 1e7-1e9, and 4-11 of 20 full-rank problems refused at 1e8.5-1e9
% (mirror mirrors/wp112/square_root_accumulator.py; the square-root path
% measured <= 1.6e-4 sd, mostly 1e-8).
    m = 800;  nc = 8;
    for k = [7 8.5 9]
        for nl = [0 3]
            rs = RandStream('mt19937ar', 'Seed', round(10*k) + nl);
            for seed = 1:4
                [U, ~] = qr(randn(rs, m, nc), 0);  [V, ~] = qr(randn(rs, nc, nc), 0);
                A = U * diag(logspace(0, -k, nc)) * V.';
                B = randn(rs, m, nl);
                l = [A B] * randn(rs, nc + nl, 1) + 1e-4 * randn(rs, m, 1);
                [Q, Rd] = qr([A B], 0);
                xr = Rd \ (Q.' * l);
                v  = l - [A B] * xr;
                Ri = Rd \ eye(nc + nl);
                sd = sqrt(v.' * v / (m - nc - nl)) * sqrt(sum(Ri.^2, 2));
                sol = oneSystemAcc(A, B, l);
                err = max(abs(sol.x - xr(1:nc)) ./ sd(1:nc));
                tc.verifyLessThan(err, 1e-3, sprintf(['cond 1e%g, nl = %d, seed %d: x_c is %.2e ' ...
                    'formal sd off the dense solve'], k, nl, seed, err));
            end
        end
    end
end

function testFreeNetworkRefusalIsDeterministic(tc)
% categories: contract, robustness
% R7 WP-112 (review R7-16): the rank decision is QRSystem.RankTol on the
% pivots, not LAPACK's chol. Random connected levelling networks: WITHOUT a
% datum every one is refused (lsqvce:QRSystem:singularR), WITH one fixed height
% every one is solved. The review measured the shipped path at 61 % refused /
% 39 % solved with an arbitrary datum (sd ~1e7) on 2000 such networks; the
% mirror's square-root path refuses 2000 / 2000 and solves 2000 / 2000.
    rs = RandStream('mt19937ar', 'Seed', 112);
    for trial = 1:40
        u = randi(rs, [4 11]);
        pairs = [(1:u).', [2:u, 1].'];
        for c = 1:randi(rs, [1 u-1])
            pairs(end+1, :) = randperm(rs, u, 2);   %#ok<AGROW>
        end
        A = zeros(size(pairs, 1), u);
        for r = 1:size(pairs, 1), A(r, pairs(r, 1)) = -1;  A(r, pairs(r, 2)) = 1; end
        A = A * (0.5 + 2.5 * rand(rs));
        l = A * (10 * randn(rs, u, 1)) + 0.01 * randn(rs, size(A, 1), 1);
        id = '';
        try
            lsqvce.engine.fitDeclaration(struct('A', A, 'l', l), Verbose=false);
        catch err
            id = err.identifier;
        end
        tc.verifyEqual(id, 'lsqvce:QRSystem:singularR', sprintf('free network %d (u = %d) must be refused', trial, u));
        Ad = [A; [1, zeros(1, u-1)]];  ld = [l; 0];
        R = lsqvce.engine.fitDeclaration(struct('A', Ad, 'l', ld), Verbose=false);
        tc.verifyTrue(all(isfinite(R.x)), sprintf('network %d with a datum must be solved', trial));
    end
end

function testQRRefusesFewerRowsThanParameters(tc)
% categories: contract
% The other refusal of QRSystem.solve: the factor holds fewer rows than
% parameters (3 observations, 5 unknowns) -- rankDeficient, before any pivot
% test. Pinned on its own since R7 WP-112: the demo_priors case that used to
% fire it now keeps all rows and is refused by the pivot test (singularR).
    rs = RandStream('mt19937ar', 'Seed', 1112);
    q = lsqvce.engine.QRSystem(5);
    q.add(randn(rs, 3, 5), randn(rs, 3, 1));
    tc.verifyError(@() q.solve(), 'lsqvce:QRSystem:rankDeficient');
end

function testNormalEquationsLoseTheAnswerAtHighCondition(tc)
% categories: contract
% The failure mode the QR backend exists to prevent. At cond(A) = 1e8 the normal
% matrix has cond(A)^2 = 1e16 > 1/eps: the information is destroyed by forming
% A'*A and NO solver can recover it afterwards.
    muteWarn(tc, 'lsqvce:NormalEqSystem:cancellation');   % tight-fit / ill-conditioned provoker (WP-49 unified id)
    rs = RandStream('mt19937ar','Seed',11);
    m  = 800;   n = 8;

    [U,~] = qr(randn(rs, m, n), 0);
    [V,~] = qr(randn(rs, n, n), 0);
    A = U * diag(logspace(0, -8, n)) * V.';
    l = A*randn(rs, n, 1) + 1e-10*randn(rs, m, 1);
    xr = A \ l;

    accN = lsqvce.engine.NormalEqSystem(n);   accN.add(A, l);
    accQ = lsqvce.engine.QRSystem(n);         accQ.add(A, l);

    eN = norm(accN.solve() - xr)/norm(xr);
    eQ = norm(accQ.solve() - xr)/norm(xr);

    tc.verifyGreaterThan(eN, 1e-3, 'the normal equations should fail badly here');
    tc.verifyLessThan(eQ, 1e-7,   'QR should still be accurate here');
    tc.verifyGreaterThan(eN/eQ, 1e4);
end

function testRegularisationMasksBackendChoice(tc)
% categories: precision, robustness
% Worth knowing, and easy to misread: once the local block is singular enough
% that TSVD engages, BOTH backends give the same answer -- the regularisation,
% not the factorisation, sets the accuracy. Do not conclude from a full-pipeline
% test that the backend does not matter; test the backend in isolation.
    muteWarn(tc, 'lsqvce:NormalEqSystem:cancellation');   % tight-fit / ill-conditioned provoker (WP-49 unified id)
    cfg = tc.TestData.cfg;
    cfg.collinear = true;   cfg.collinearEps = 1e-9;

    sN = runAcc(cfg, 1:2, 'Backend','normal', 'Reg','tsvd', 'Verbose',false);
    sQ = runAcc(cfg, 1:2, 'Backend','qr',     'Reg','tsvd', 'Verbose',false);

    % tol: TSVD-regularised backends at collinearEps 1e-9; agreement is set
    % by the truncation, 1e-6 measured stable across seeds
    tc.verifyEqual(sQ.x, sN.x, 'RelTol', 1e-6, ...
        'with TSVD engaged the two backends should agree');
end

function testBackendsAgreeWhenWellConditioned(tc)
% categories: precision
    cfg = tc.TestData.cfg;
    sN = runAcc(cfg, 1:3, 'Backend','normal', 'Verbose',false);
    sQ = runAcc(cfg, 1:3, 'Backend','qr',     'Verbose',false);
    % tol: well-conditioned problem, QR vs normal lose ~cond(A)^2*eps ~ 1e-10;
    % 1e-8/1e-7 add headroom for the release-to-release LAPACK drift
    tc.verifyEqual(sQ.x,      sN.x,      'RelTol', 1e-8);
    tc.verifyEqual(sQ.sigma0, sN.sigma0, 'RelTol', 1e-7);   % tol: same source
end

%% ================================================== statistical fidelity
function testSigma0IsUnbiased(tc)
% categories: precision
% With a correctly specified covariance, sigma0 -> 1. This is the end-to-end
% check that the whitening, the batching and the ltl bookkeeping all agree.
    cfg = tc.TestData.cfg;
    sol = runAcc(cfg, 1:6, 'Backend','qr', 'Verbose',false);
    % tol: sigma0^2 ~ chi2_r/r with r ~ 2e4 => sd(sigma0) ~ 1/sqrt(2r) ~ 5e-3;
    % 0.05 = 10 sigma, a bright-line unbiasedness check, not containment
    tc.verifyEqual(sol.sigma0, 1, 'AbsTol', 0.05);
end

function testResidualPassReproducesSigma0(tc)
% categories: precision
% Two independent routes to sigma0 must agree to machine precision.
    cfg = tc.TestData.cfg;
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', 'Verbose',false);
    for s = cfg.sats, acc.addSystem(s, cfg.nl, binder(cfg,s), 1:3); end
    sol = acc.solve();
    res = acc.residuals(sol, 'Verbose', false);
    % tol: the residual pass recomputes the SAME quadratic form; house
    % exact-identity bound 1e-10 rel (HANDOVER 6.1.2)
    tc.verifyEqual(res.sigma0, sol.sigma0, 'RelTol', 1e-10);
end

function testWhitenedResidualsAreWhite(tc)
% categories: precision
% The stochastic model is right iff the whitened residuals are white with unit
% variance. This tests the noise COLOUR, not just its level.
    cfg = tc.TestData.cfg;
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', 'Verbose',false);
    for s = cfg.sats, acc.addSystem(s, cfg.nl, binder(cfg,s), 1:6); end
    sol = acc.solve();
    res = acc.residuals(sol, 'Verbose', false);

    w = vertcat(res.sys(1).obs.w);
    n = numel(w);

    % tol: sd(std) ~ 1/sqrt(2m) over the pooled residuals; 0.08 ~ 4/sqrt(Z)
    % Monte-Carlo bar (HANDOVER 6.1.2), a 2.93-sigma test, not containment
    tc.verifyEqual(std(w), 1, 'AbsTol', 0.08);

    % lag-1..5 autocorrelation inside the 95% band of white noise
    band = 2.5/sqrt(n);
    for k = 1:5
        rho = (w(1:end-k).'*w(k+1:end)) / (w.'*w);
        tc.verifyLessThan(abs(rho), band, ...
            sprintf('lag-%d autocorrelation %.4f exceeds %.4f', k, rho, band));
    end
end

function testCovarianceIsPositiveDefinite(tc)
% categories: precision
    cfg = tc.TestData.cfg;
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', 'Verbose',false);
    for s = cfg.sats, acc.addSystem(s, cfg.nl, binder(cfg,s), 1:3); end
    sol = acc.solve();

    % tol: symmetry is enforced by construction; 1e-14 ~ 100*eps guards the
    % accumulation order only
    tc.verifyEqual(sol.Cxx, sol.Cxx.', 'AbsTol', 1e-14);
    tc.verifyGreaterThan(min(eig(sol.Cxx)), 0);

    Cyy = acc.localCovariance(cfg.sats(1), sol.Cxx, sol.s0sq);
    tc.verifyEqual(Cyy, Cyy.', 'AbsTol', 1e-14);   % tol: same source
    tc.verifyGreaterThan(min(eig(Cyy)), 0);
end

function testFormalErrorsMatchEmpiricalScatter(tc)
% categories: precision, robustness, vectorisation
% The strongest statistical test: repeat the estimation over many noise
% realisations and check that the empirical scatter of x matches the formal
% sigma from Cxx. This validates the covariance propagation end to end.
    nRep = 60;                                  % 40 was too few for a max-of-6 test
    cfg  = tc.TestData.cfg;
    cfg.mArc = 200;   cfg.arcsPerDay = 2;

    X  = zeros(cfg.nc, nRep);
    sF = zeros(cfg.nc, nRep);
    for k = 1:nRep
        c = cfg;  c.seed = 1000 + k;             % new noise realisation
        s = runAcc(c, 1:2, 'Backend','qr', 'Verbose',false);
        X(:,k)  = s.x - cfg.x_c;                 % error w.r.t. truth
        sF(:,k) = sqrt(diag(s.Cxx));
    end

    empirical = std(X, 0, 2);
    formal    = mean(sF, 2);
    ratio     = empirical ./ formal;

    % The MEAN ratio is the stable, meaningful check -- it must be ~1, which is
    % the actual claim (formal errors are calibrated). The MAX over the 6
    % parameters has a fat tail with finite nRep (the worst of 6 sample-std
    % ratios), so it gets a looser bound. Sample scatter of each std is
    % 1/sqrt(2*(nRep-1)) ~ 9% at nRep = 60.
    % tol: formal-vs-empirical scatter ratio over Z repeats; 0.10 ~ 4/sqrt(Z)
    % Monte-Carlo bar (HANDOVER 6.1.2)
    tc.verifyEqual(mean(ratio), 1, 'AbsTol', 0.10, ...
        'formal errors are not calibrated on average');
    tc.verifyLessThan(max(abs(ratio - 1)), 0.35, ...
        sprintf('formal/empirical sigma ratio spans [%.2f, %.2f]', ...
                min(ratio), max(ratio)));
end

%% ================================================== helpers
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

function sol = oneSystemAcc(A, B, l)
%ONESYSTEMACC  One system, one day, one white arc through BlockAccumulator
%   (Backend "qr"): the accumulator path R7 WP-112 is about.
    nc = size(A, 2);  nl = size(B, 2);
    build = @(d, ot) struct('A', {{A}}, 'B', {{B}}, 'l', {{l}}, 't', {{(1:numel(l)).'}});
    L = lsqvce.engine.makeLoader(build, 'ObservationTypes', {'x'}, ...
            'Covariance', struct('x', struct('type', 'diag', 'sigma', 1)), ...
            'NumLocal', nl, 'NumCommon', nc);
    acc = lsqvce.engine.BlockAccumulator(nc, 'Backend', 'qr', 'Verbose', false);
    acc.addSystem(1, nl, L.closure, 1);
    sol = acc.solve();
end

function sol = runAcc(cfg, days, varargin)
    acc = lsqvce.engine.BlockAccumulator(cfg.nc, varargin{:});
    for s = cfg.sats
        acc.addSystem(s, cfg.nl, binder(cfg,s), days);
    end
    sol = acc.solve();
end

function [Af, lf] = assembleFull(cfg, days)
%ASSEMBLEFULL  Explicit whitened design matrix for [x_c; y_1; ...; y_S].
%   Reference implementation, used only by the tests. This is what the
%   accumulator must reproduce without ever building it.
    ns = numel(cfg.sats);
    Af = [];  lf = [];
    uo = struct('BatchSize', 1e9);

    for k = 1:ns
        f = binder(cfg, cfg.sats(k));
        for d = days(:).'
            meta = f('meta', d, [], uo);
            for ot = 1:numel(meta.obsTypes)
                for a = meta.arcs{ot}
                    arc = f(d, meta.obsTypes{ot}, a, uo);
                    m = size(arc.A,1);
                    if isfield(arc,'Wfcn') && ~isempty(arc.Wfcn)
                        [Aw,Bw,lw] = arc.Wfcn(1:m, arc.A, arc.B, arc.l, uo);
                    else
                        W = lsqvce.kernel.decorrFactor(arc.Cfcn(1:m, uo));
                        Aw = W*arc.A;  Bw = W*arc.B;  lw = W*arc.l;
                    end
                    blk = zeros(m, cfg.nc + ns*cfg.nl);
                    blk(:, 1:cfg.nc) = Aw;
                    blk(:, cfg.nc + (k-1)*cfg.nl + (1:cfg.nl)) = Bw;
                    Af = [Af; blk];   %#ok<AGROW>
                    lf = [lf; lw];    %#ok<AGROW>
                end
            end
        end
    end
end

%% ===================================================== vectorisation
function testArmaWhitenBatchedEqualsColumnAtATime(tc)
% categories: vectorisation
% WP-43: the single cheapest reference test in a vectorised language, and the
% one most often assumed -- whitening an n x k block in ONE call must equal
% whitening the k columns one at a time. Both paths run filter() per column
% and the same triangular startup solve, so the expectation is BITWISE for
% the filter part; asserted at 10*eps relative only to stay robust to
% multi-RHS BLAS kernels in the startup solve, which may order the flops
% differently per column.                                    % tol: 10*eps
    a = [1 -1.6 0.9 -0.25];   s = 0.7;   n = 300;   k = 7;
    r = s^2 * lsqvce.kernel.armaACV(a, 1, n);
    z = zeros(n, 0);
    rs = RandStream('mt19937ar', 'Seed', 11);
    X  = randn(rs, n, k);

    [~, ~, Xw] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, X, true);

    Xcol = zeros(n, k);
    for j = 1:k
        [~, ~, Xcol(:, j)] = lsqvce.kernel.armaWhiten(a, 1, s, r, z, z, X(:, j), true);
    end

    % tol: 10*eps -- see the header of this test
    tc.verifyEqual(Xw, Xcol, 'RelTol', 10*eps, ...
        'batched whitening must equal column-at-a-time whitening');
end

%% ================================================== WP-49: honest vPv
function testNormalBackendPoisonedVtvIsNaN(tc)
% categories: contract, robustness | tags: diagnostics
% WP-49: a cancellation-destroyed vPv must leave the normal backend as NaN,
% never as a plausible-looking number (the flat path's measured argument:
% 89% wrong at sigma = 1e-6, factor 1e6 at 1e-9). The tight-fit recipe
% drives l'Pl / vPv far past the 8-digit guard deterministically; x itself
% is NOT poisoned and must still match the LAPACK reference.
    rs = RandStream('mt19937ar', 'Seed', 4901);
    m = 600;  n = 6;
    A  = randn(rs, m, n) + 20;                 % large offset -> huge l'Pl
    xt = randn(rs, n, 1);
    l  = A*xt + 1e-9*randn(rs, m, 1);          % ~zero residual

    accN = lsqvce.engine.NormalEqSystem(n);  accN.add(A, l);
    tc.verifyWarning(@() accN.solve(), 'lsqvce:NormalEqSystem:cancellation');

    muteWarn(tc, 'lsqvce:NormalEqSystem:cancellation');  % second call below re-fires
    [x, Cxx, s0sq, dof, vPv] = accN.solve();
    tc.verifyTrue(isnan(vPv)  && isnan(s0sq), ...
        'a poisoned vPv/s0sq must be NaN, not a number');
    tc.verifyTrue(all(isnan(Cxx(:))), ...
        'a covariance scaled by a destroyed variance factor is unknown');
    tc.verifyGreaterThan(dof, 0);
    % tol: x is solved BEFORE the vPv subtraction and is unaffected; benign
    % conditioning here, so backslash-reference agreement at 1e-8
    tc.verifyEqual(x, A \ l, 'RelTol', 1e-8);
end

function testResidualPassSupersedesPoisonedSigma0(tc)
% categories: contract, robustness | tags: diagnostics, provenance
% WP-49, the promise end to end on the BLOCK path: normal backend +
% tight fit -> sol.sigma0 = NaN (refused, not wrong); the residual pass
% recomputes it honestly, says so with its own identifier, flags
% res.supersedesSol, and its number agrees with the QR backend's stable
% route. The QR run on the same data is the second, independent route.
    cfg = tc.TestData.cfg;
    % signal/noise chosen so the NORMAL route is destroyed (l'Pl/vPv ~ 1e11,
    % far past the 8-digit guard) while QR's dynamic range (~3e5) stays well
    % inside double precision -- QR must remain the valid second route. The
    % first probe at 3e4/1e-5 broke QR TOO (sigma0 = 0; observation recorded
    % in 10.11); this is the measured sweet spot.
    cfg.x_c = 30 * (1:cfg.nc).';
    cfg.cov.pos.sigma = 1e-4;
    cfg.cov.kbr.sigma = 1e-4;

    accN = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','normal', ...
                                   'KeepLocal',true, 'Verbose',false);
    for s = cfg.sats
        accN.addSystem(s, cfg.nl, binder(cfg,s), 1:2);
    end
    solN = verifyWarning(tc, @() accN.solve(), 'lsqvce:NormalEqSystem:cancellation');
    tc.verifyTrue(isnan(solN.sigma0), ...
        'the block sol must carry the refused NaN, not a wrong number');

    res = verifyWarning(tc, @() accN.residuals(solN, 'Verbose', false), ...
                        'lsqvce:residuals:supersedesSol');
    tc.verifyTrue(res.supersedesSol);
    tc.verifyTrue(isfinite(res.sigma0) && res.sigma0 > 0);

    accQ = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', ...
                                   'KeepLocal',true, 'Verbose',false);
    addAllSystems(accQ, cfg, 1:2);
    solQ = accQ.solve();
    % tol: MEASURED 8.0e-5 here (3.2e-3 on a harder 1-sat probe), 2026-08-20:
    % the pass inherits the normal-path x-hat (2nd-order penalty); well
    % below sigma0's sampling scatter 1/sqrt(2*dof) ~ 1.4e-2
    tc.verifyEqual(res.sigma0, solQ.sigma0, 'RelTol', 1e-3, ...
        'the superseding number must match the stable backend');
    % WP-132 (review low 19): the local covariances carry the repaired s0^2 --
    % they were all NaN (Cxx = NaN * Q) while res.s0sq was repaired
    for k = 1:numel(res.sys)
        Cyy = res.sys(k).Cyy;
        tc.verifyTrue(all(isfinite(Cyy(:))), 'Cyy must carry the repaired s0^2');
        CyyQ = accQ.localCovariance(res.sys(k).sysID, solQ.Cxx, solQ.s0sq);
        % tol: s0^2 differs by twice sigma0's 1e-3 bound above; the two cofactors
        % (chol of N against the QR factor) agree to cond*eps, far below it
        tc.verifyLessThan(norm(Cyy - CyyQ, 'fro'), 3e-3 * norm(CyyQ, 'fro'), ...
            'the repaired Cyy must match the stable backend''s');
    end
end

function testSchurCancellationIsGuarded(tc)
% categories: precision, robustness | tags: diagnostics
% WP-151 (review 12.84, S2). The Schur step forms the reduced l'Pl as
% l'Pl - nl' inv(Nll) nl, and the normal backend's guard compared the final
% v'Pv only with that REDUCED mass. When the locals absorb a large signal the
% subtraction happens there: v'Pv -7.8 % at 1e7 sigma, +1000 % at 1e8, no
% warning (QR exact). The reduced contribution now carries the unreduced
% mass, the guard refuses (NaN, lsqvce:NormalEqSystem:cancellation) and the
% residual pass supersedes it with the honest value.
    rs = RandStream('mt19937ar', 'Seed', 11);
    m = 2000;  t = linspace(0, 2e4, m).';
    A = randn(rs, m, 4) + 0.5;  e = randn(rs, m, 1);
    B = [ones(m, 1), t / 2e4];
    l = A * [1; -2; 0.5; 3] + B * [1e7; 3e6] + e;      % the locals absorb 1e7 sigma
    r = l - [A B] * ([A B] \ l);  vPvTrue = r.' * r;
    build = @(d, ot) struct('A', {{A}}, 'B', {{B}}, 'l', {{l}}, 't', {{t}});
    L = lsqvce.engine.makeLoader(build, 'ObservationTypes', {'x'}, ...
            'Covariance', struct('x', struct('type', 'diag', 'sigma', 1)), 'NumLocal', 2, 'NumCommon', 4);
    accN = lsqvce.engine.BlockAccumulator(4, 'Backend', 'normal', 'KeepLocal', true, 'Verbose', false);
    accN.addSystem(1, 2, L.closure, 1);
    solN = tc.verifyWarning(@() accN.solve(), 'lsqvce:NormalEqSystem:cancellation');
    tc.verifyTrue(isnan(solN.vPv), 'refused, not 7.8 % off');
    res = tc.verifyWarning(@() accN.residuals(solN, 'Verbose', false), 'lsqvce:residuals:supersedesSol');
    % tol: 1e-6 relative -- the residual pass sums the residuals themselves
    % (measured 1.8e-11)
    tc.verifyEqual(res.vPv, vPvTrue, 'RelTol', 1e-6, 'the superseding v''Pv is the true one');
    accQ = lsqvce.engine.BlockAccumulator(4, 'Backend', 'qr', 'Verbose', false);
    accQ.addSystem(1, 2, L.closure, 1);
    solQ = tc.verifyWarningFree(@() accQ.solve(), 'QR loses nothing here');
    % tol: 1e-6 relative -- QR's residual row (measured 8e-11)
    tc.verifyEqual(solQ.vPv, vPvTrue, 'RelTol', 1e-6);
end

%% ================================================== WP-183: guards and rank decisions, unit-free
function testNormalGuardSeesTheConditioning(tc)
% categories: precision, robustness | tags: diagnostics
% WP-183 (numerics review of 7.5.0, N-003): vPv = l'Pl - n'x on the normal
% backend; n'x carries Cholesky's error eps || |R| |x| ||^2, amplified by
% cond(N) when the signal lies in N's weak directions. At cond(A) 3e6 vPv
% was 18.6 % off (sigma0 1.0735 against 0.9856) and l'Pl showed nothing:
% the guard counted digits against l'Pl alone. The oracle is the QR
% residual sum.
    rs = RandStream('mt19937ar', 'Seed', 5);  m = 2000;  n = 6;
    [U, ~] = qr(randn(rs, m, n), 0);  [V, ~] = qr(randn(rs, n, n));
    for kap = [1e2 3e6 1e7]
        sv = logspace(0, -log10(kap), n);  A = U * diag(sv) * V.';
        l = A * (V(:, end) * 1e3 / sv(end)) + randn(rs, m, 1);
        vref = sum((l - A * (A \ l)).^2);
        L = lsqvce.engine.batchSystem(n, @(k) deal(A, l), 1);
        acc = lsqvce.engine.BlockAccumulator(n, 'Backend', 'normal', 'Verbose', false);
        acc.addSystem(L.sysID, 0, L.closure, 1);
        if kap == 1e2
            so = tc.verifyWarningFree(@() acc.solve(), 'a benign condition is not refused');
            % tol: 1e-6 relative -- the guard's promise for a value it lets through
            tc.verifyEqual(so.vPv, vref, 'RelTol', 1e-6);
        else
            so = tc.verifyWarning(@() acc.solve(), 'lsqvce:NormalEqSystem:cancellation');
            tc.verifyTrue(isnan(so.vPv), sprintf('cond(A) %.0e: refused, not a plausible wrong vPv', kap));
        end
    end
end

function testQrRidgeFoldGuardSeesTheLocalMass(tc)
% categories: precision, robustness | tags: diagnostics
% WP-183 (N-004): a regularised local block is folded in normal form, rho^2 =
% ltl_red - |rhs|^2, and ltl_red = l'l - z'z was itself formed by
% subtraction upstream. The guard measured the digits against ltl_red: a
% local signal of S sigma under a ridge cost 8.6e-5 of vPv at S = 1e6, 4 %
% at 1e7, 77 % at 1e8, unguarded. Against the l'Pl before the elimination
% (8 digits, the normal backend's rule) S >= 1e6 is refused; S = 1e3 passes
% to 1e-6. The oracle is the residual sum of the back-substituted locals.
    m = 2000;  rs = RandStream('mt19937ar', 'Seed', 7);
    A = randn(rs, m, 4) + 0.5;  e = randn(rs, m, 1);
    t = linspace(0, 1, m).';  B = [ones(m, 1) t];
    for S = [1e3 1e6 1e7 1e8]
        l = A * [1; -2; 0.5; 3] + B * [S; S/3] + e;
        L = lsqvce.engine.batchSystem(4, @(k) deal([A B], l), 1, 'LocalColumns', 5:6);
        acc = lsqvce.engine.BlockAccumulator(4, 'Backend', 'qr', 'Reg', 'tikhonov', ...
                                             'RegLambda', 1e-3 / S^2, 'Verbose', false);
        run = @() addThenSolve(acc, L);
        if S == 1e3
            s = tc.verifyWarningFree(run, 'a modest local signal is not refused');
            y = acc.backSubstitute(L.sysID, s.x);  v = l - A * s.x - B * y;
            % tol: 1e-6 relative -- the guard's promise for a value it lets through
            tc.verifyEqual(s.vPv, v.' * v, 'RelTol', 1e-6);
        else
            s = tc.verifyWarning(run, 'lsqvce:QRSystem:cancellation');
            tc.verifyTrue(isnan(s.vPv), sprintf('S %.0e: refused, not a plausible wrong vPv', S));
        end
    end
end

function s = addThenSolve(acc, L)
%ADDTHENSOLVE  One system added, then solved (the fold warns while merging).
    acc.addSystem(L.sysID, 2, L.closure, 1);
    s = acc.solve();
end

function testQrRankDecisionIsUnitFree(tc)
% categories: precision, reference, robustness
% WP-183 (N-005, R-002): QR's rank decisions were on RAW pivots, so units
% decided them. Commons [1 t t^2 t^3], t in seconds over one day (pivot
% ratio < 2.2e-13), were refused as "not determined by the data" -- the
% normal backend solved them to 8e-12 sd; and dayContributions refused
% locals [1 t^2] at t = 2e7 s that the fit itself solved. The pivots are
% relative to their column's norm now (WP-151's test for the locals). The
% oracle is the column-equilibrated dense least squares.
    t = (0:10:86390).';  m = numel(t);  A = [ones(m, 1) t t.^2 t.^3];
    rs = RandStream('mt19937ar', 'Seed', 3);  l = A * [1; 1e-4; 1e-9; 1e-14] + randn(rs, m, 1);
    c = sqrt(sum(A.^2));  ref = ((A ./ c) \ l) ./ c.';
    muteWarn(tc, 'lsqvce:NormalEqSystem:cancellation');   % the normal backend may refuse vPv here; x is what is read
    for be = ["qr", "normal"]
        L = lsqvce.engine.batchSystem(4, @(k) deal(A, l), 1);
        acc = lsqvce.engine.BlockAccumulator(4, 'Backend', be, 'Verbose', false);
        acc.addSystem(L.sysID, 0, L.closure, 1);
        s = acc.solve();
        % tol: 1e-6 formal sd -- both against the equilibrated solve (measured
        % 8e-12 on the normal backend)
        tc.verifyLessThan(max(abs(s.x - ref) ./ sqrt(diag(s.Cxx))), 1e-6, sprintf('%s: the commons are solved', be));
    end
    m = 2000;  rs = RandStream('mt19937ar', 'Seed', 11);  A = randn(rs, m, 4) + 0.5;  e = randn(rs, m, 1);
    for tmax = [2e4 2e7]
        t = linspace(0, tmax, m).';  B = [ones(m, 1) t.^2];
        l = A * [1; -2; 0.5; 3] + B * [3; 4 / tmax^2] + e;
        L = lsqvce.engine.batchSystem(4, @(k) deal([A B], l), 1, 'LocalColumns', 5:6);
        acc = lsqvce.engine.BlockAccumulator(4, 'Backend', 'qr', 'Verbose', false);
        acc.addSystem(L.sysID, 2, L.closure, 1);
        s = acc.solve();
        M = [A B];  c = sqrt(sum(M.^2));  ref = ((M ./ c) \ l) ./ c.';
        % tol: 1e-6 formal sd, as above
        tc.verifyLessThan(max(abs(s.x - ref(1:4)) ./ sqrt(diag(s.Cxx))), 1e-6, sprintf('t %g: the fit solves', tmax));
        tc.verifyWarningFree(@() acc.dayContributions(), sprintf('t %g: its days are not refused', tmax));
    end
    % a common column the locals absorb whole (a common offset under one local
    % offset per day: a datum) is rounding noise after the elimination, and
    % against its own reduced norm its pivot read O(1) -- solved, not refused
    % (demo_priors). Each pivot is measured against the column as ADDED.
    rs = RandStream('mt19937ar', 'Seed', 17);  T = rand(rs, 50, 3);  Y = randn(rs, 50, 3);
    L = lsqvce.engine.batchSystem(2, @(k) deal([0.37 * ones(50, 1), 1.3 * T(:, k), ones(50, 1)], Y(:, k)), 3, ...
                                  'LocalColumns', 3);
    acc = lsqvce.engine.BlockAccumulator(2, 'Backend', 'qr', 'Verbose', false);
    acc.addSystem(L.sysID, 1, L.closure, 1:3);
    tc.verifyError(@() acc.solve(), 'lsqvce:QRSystem:singularR', 'the absorbed common column is refused');
end

function testQrRotationGuardFiresAtItsThreshold(tc)
% categories: contract, robustness | tags: diagnostics
% WP-183 (L-003): the QR solve's rotation guard (vPv refused once the
% quadratic mass exceeds it by 24 digits) was reached by no test -- disabling
% it went unseen. A signal 1e13 x the noise puts the mass ~27 digits above
% vPv: refused; 1e9 x (~19 digits) passes, as the rotation route is exact far
% beyond the normal backend's 8.
    m = 2000;  rs = RandStream('mt19937ar', 'Seed', 13);
    A = randn(rs, m, 4) + 0.5;  e = randn(rs, m, 1);
    for S = [1e9 1e13]
        l = A * (S * [1; -2; 0.5; 3]) + e;
        L = lsqvce.engine.batchSystem(4, @(k) deal(A, l), 1);
        acc = lsqvce.engine.BlockAccumulator(4, 'Backend', 'qr', 'Verbose', false);
        acc.addSystem(L.sysID, 0, L.closure, 1);
        if S == 1e9
            s = tc.verifyWarningFree(@() acc.solve());
            tc.verifyTrue(isfinite(s.vPv) && s.vPv > 0, '19 digits: the rotation route keeps vPv');
        else
            s = tc.verifyWarning(@() acc.solve(), 'lsqvce:QRSystem:cancellation');
            tc.verifyTrue(isnan(s.vPv), '27 digits: refused');
        end
    end
end

%% ================================================== WP-50: honest vPv, QR
function testQrMergeFoldKeepsTheResidualMass(tc)
% categories: contract, robustness | tags: diagnostics
% WP-50 asked the block-QR path to REFUSE (NaN) when the normal-form fold of a
% pre-eliminated contribution destroyed the residual mass (rho2 = ltl_red -
% |rhs|^2; at the WP-49 deep-regime probe it had produced sigma0 = EXACTLY 0).
% R7 WP-112 (R7-03) removed the subtraction: the contribution is merged as
% square-root rows, the residual row rides along, so at the SAME regime the
% accumulated sigma0 is now honest -- no warning at the fold, finite, ~1, and
% equal to the residual pass's.
    cfg = tc.TestData.cfg;
    cfg.x_c = 3e4 * (1:cfg.nc).';              % the exact observed regime
    cfg.cov.pos.sigma = 1e-5;
    cfg.cov.kbr.sigma = 1e-5;

    accQ = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', ...
                                   'KeepLocal',true, 'Verbose',false);
    tc.verifyWarningFree(@() addAllSystems(accQ, cfg, 1:2));
    solQ = tc.verifyWarningFree(@() accQ.solve());
    % tol: the declared law is exact, so sigma0 ~ 1 with sampling scatter
    % 1/sqrt(2*dof) ~ 1.4e-2 -- band 5 sigma (the WP-49 residual pass measured 1.0072)
    tc.verifyEqual(solQ.sigma0, 1, 'AbsTol', 0.07, ...
        'the square-root fold keeps the residual mass: an honest sigma0');
    % the residual pass recomputes l - A x - B y at a 1e9 dynamic range and may
    % differ from the square root past its 1e-6 consistency bar
    muteWarn(tc, 'lsqvce:residuals:sigma0Mismatch');
    res = accQ.residuals(solQ, 'Verbose', false);
    % tol: 1e-3 relative, below sigma0's sampling scatter 1/sqrt(2*dof) ~ 1.4e-2
    tc.verifyEqual(res.sigma0, solQ.sigma0, 'RelTol', 1e-3);
end
function testQrHealthyPathUnchangedByTheGuards(tc)
% categories: contract
% Regression lock for WP-50: on a healthy fixture the guards must be
% invisible -- finite vPv, sigma0 agreeing with the residual pass at the
% established 1e-10, and NO cancellation warning (asserted warning-free
% so a guard that misfires on healthy data cannot land silently).
    cfg = tc.TestData.cfg;
    accQ = lsqvce.engine.BlockAccumulator(cfg.nc, 'Backend','qr', ...
                                   'KeepLocal',true, 'Verbose',false);
    for s = cfg.sats
        accQ.addSystem(s, cfg.nl, binder(cfg,s), 1:2);
    end
    solQ = tc.verifyWarningFree(@() accQ.solve());
    tc.verifyTrue(isfinite(solQ.sigma0) && solQ.sigma0 > 0);
    res = accQ.residuals(solQ, 'Verbose', false);
    tc.verifyFalse(res.supersedesSol);
    % tol: the established healthy-route agreement (regression-locked)
    tc.verifyEqual(res.sigma0, solQ.sigma0, 'RelTol', 1e-10);
end

function addAllSystems(acc, cfg, days)
%ADDALLSYSTEMS  Plain-loop addSystem over cfg.sats (WP-50): arrayfun over a
%   void method errors on output collection, which broke the r1 warning
%   assertion and leaked the id into the inventory.
    for s = cfg.sats
        acc.addSystem(s, cfg.nl, binder(cfg, s), days);
    end
end

function testArmaAcvOfANearUnitRootIsTheSameLawForAnyN(tc)
% categories: precision, reference, robustness
% WP-134 (review 3 low): the impulse response started at max(4n, 512) and
% doubled at most 7 times, so for n <= 128 it stopped at 65 536 samples, not
% the 2^20 the cap promised: an AR(1) at 0.99995 gave r(0) 1.4e-3 low at
% n = 2 and right at n = 1000 -- one law, two covariances
% (tests/oracles/wp134_kernel_mirror.py). The length follows the decay
% alone now. Reference: the AR(1), r(k) = phi^k / (1 - phi^2).
    phi = 0.99995;
    r2 = lsqvce.kernel.armaACV([1 -phi], 1, 2);
    % tol: 1e-10 relative -- the response decays to eps^2 of its energy within
    % the cap (mirror: 1.4e-13), the rest is FFT rounding on r(0) = 1e4
    tc.verifyEqual(r2, [1; phi] / (1 - phi^2), 'RelTol', 1e-10);
    r1000 = lsqvce.kernel.armaACV([1 -phi], 1, 1000);
    % tol: 1e-12 relative -- the same response (it no longer depends on n)
    tc.verifyEqual(r1000(1:2), r2, 'RelTol', 1e-12);
    % beyond the cap (|root| 0.99999) the response is truncated at 2^20
    % samples, r(0) low by phi^(2^21) = 7.6e-10 relative -- and it is said
    muteWarn(tc, 'lsqvce:armaACV:truncated');
    lsqvce.util.log.inventory('reset');
    p5 = 0.99999;
    r5 = lsqvce.kernel.armaACV([1 -p5], 1, 2);
    tc.verifyTrue(any(strcmp(lsqvce.util.log.inventory(), 'lsqvce:armaACV:truncated')));
    % tol: 1e-8 relative -- the reported truncation, p5^(2^21) = 7.6e-10
    tc.verifyEqual(r5(1), 1 / (1 - p5^2), 'RelTol', 1e-8);
    lsqvce.util.log.inventory('reset');
end

%% ================================================== WP-156: the robust w statistic
function testLawInverseMatchesDenseInverse(tc)
% categories: precision, reference
% lsqvce.kernel.lawInverse inverts a Toeplitz law through Levinson-Durbin and
% the Trench recursion (O(N^2)); it must equal the dense inverse.
    for phi = [0.95 0.995]
        Sig = toeplitz(phi .^ (0:499));
        P = lsqvce.kernel.lawInverse(Sig);
        Pd = inv(Sig);
        % tol: 1e-11 relative -- measured 6e-14 at phi 0.95 and 1.5e-12 at
        % 0.995 (cond 1.6e5): the recursion's error grows with the condition
        tc.verifyEqual(norm(P - Pd, 'fro') / norm(Pd, 'fro'), 0, 'AbsTol', 1e-11, sprintf('phi %.3f', phi));
        tc.verifyEqual(P, P.', 'the inverse is symmetric');
    end
    % a PSD law: a band-limited spectrum through psd2acv
    f = linspace(0, 0.1, 257).';  S = 1 ./ (1 + (f / 0.01).^2);
    r = lsqvce.kernel.psd2acv(f, S, 5, 300);
    Sig = toeplitz(r);
    % tol: 1e-10 -- the same recursion on a smoother law
    tc.verifyEqual(norm(lsqvce.kernel.lawInverse(Sig) * Sig - eye(300), 'fro'), 0, 'AbsTol', 1e-10);
end

function testLawInverseTakesTheDensePathOffToeplitz(tc)
% categories: precision
% A law that is not Toeplitz (a per-row variance after N/2) and a diagonal law
% leave the structured path; each must still be the exact inverse.
    Sig = toeplitz(0.9 .^ (0:199));
    s = [ones(100, 1); 2 * ones(100, 1)];
    Sig2 = Sig .* sqrt(s * s.');
    % tol: 1e-12 relative -- the Cholesky path on cond ~4e2
    tc.verifyEqual(norm(lsqvce.kernel.lawInverse(Sig2) - inv(Sig2), 'fro') / norm(inv(Sig2), 'fro'), 0, 'AbsTol', 1e-12);
    D = diag(1 + (1:50).' / 10);
    tc.verifyEqual(lsqvce.kernel.lawInverse(D), diag(1 ./ diag(D)), 'AbsTol', 1e-15, 'a diagonal law: 1 / variance');
    tc.verifyError(@() lsqvce.kernel.lawInverse(-eye(3)), 'lsqvce:lawInverse:notPD');
    tc.verifyError(@() lsqvce.kernel.lawInverse(ones(2, 3)), 'lsqvce:lawInverse:notSquare');
end

function testDeletionRemovesExactlyWSquared(tc)
% categories: precision, contract, reference
% THE identity design F rests on (HANDOVER 12.91): deleting an epoch from an
% adjustment under a correlated law -- local parameters re-estimated --
% removes exactly Baarda's w^2 = (R v)_i^2 / R_ii from v'Pv.
    m = 128;  Sig = toeplitz(0.9 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    rs = RandStream('mt19937ar', 'Seed', 3);
    B = [ones(m, 1), (1:m).' / m];
    e = chol(Sig, 'lower') * randn(rs, m, 1) + B * [2; 1];
    e(57) = e(57) + 1.5;                           % 1.5 marginal sigma: a 4-5 sigma w
    z = lsqvce.kernel.wSnoop(P, e, {B}, false(m, 1), Inf, 1);
    om = @(K) omegaOf(Sig(K, K), B(K, :), e(K));
    for i = [1 57 128]
        K = setdiff(1:m, i);
        % tol: 1e-10 relative -- two exact solves differenced
        tc.verifyEqual(om(1:m) - om(K), z(i)^2, 'RelTol', 1e-10, sprintf('epoch %d', i));
    end
    % a two-axis arc: the epoch statistic is the sum of its axes' w^2, and
    % deleting the epoch removes exactly that
    e2 = [e, chol(Sig, 'lower') * randn(rs, m, 1)];
    [~, q] = lsqvce.kernel.wSnoop(P, e2, {B, B}, false(m, 2), Inf, 1);
    K = setdiff(1:m, 57);
    gone = om(1:m) - om(K) + omegaOf(Sig, B, e2(:, 2)) - omegaOf(Sig(K, K), B(K, :), e2(K, 2));
    tc.verifyEqual(gone, q(57), 'RelTol', 1e-10, 'two axes: the epoch removes the sum of its w^2');   % tol: as above
end

function om = omegaOf(S, B, e)
%OMEGAOF  The weighted residual sum of squares of the GLS fit of B to e under S.
    W = chol(S);  Bb = W.' \ B;  eb = W.' \ e;
    v = eb - Bb * (Bb \ eb);
    om = v.' * v;
end

function testSnoopingFindsSmallBlundersOnARedStream(tc)
% categories: robustness, precision
% At phi 0.98 a 2-sigma blunder is a ~14-sigma w; the raw residual sees 2
% sigma. Snooping must find every planted blunder and, on the clean epochs,
% reject about the Gaussian 0.27 % beyond 3.
    m = 256;  Sig = toeplitz(0.98 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);  L = chol(Sig, 'lower');
    rs = RandStream('mt19937ar', 'Seed', 5);  B = ones(m, 1);
    nHit = 0;  nPl = 0;  nFa = 0;  nClean = 0;
    for a = 1:40
        e = L * randn(rs, m, 1);
        pl = randperm(rs, m, 5).';
        e(pl) = e(pl) + 2 * sign(randn(rs, 5, 1));
        [~, ~, del] = lsqvce.kernel.wSnoop(P, e, {B}, false(m, 1), 3, 1);
        nHit = nHit + nnz(del(pl));  nPl = nPl + 5;
        cl = true(m, 1);  cl(pl) = false;
        nFa = nFa + nnz(del & cl);  nClean = nClean + nnz(cl);
    end
    tc.verifyEqual(nHit, nPl, 'every 2-sigma blunder at phi 0.98 is snooped');
    % tol: 0.27 % of the 10040 clean epochs is 27; four Poisson sd either side
    tc.verifyLessThanOrEqual(abs(nFa - 0.0027 * nClean), 4 * sqrt(0.0027 * nClean), ...
        sprintf('clean epochs rejected: %d of %d', nFa, nClean));
end

function testWSnoopMatchesTheDenseOracleWithExclusions(tc)
% categories: precision, reference, robustness
% WP-184 (L-001): wSnoop's exclusion paths -- a row excluded on one axis (a
% unit column projected out of that axis alone), a row excluded on every
% axis (out of the law), a snooped epoch (projected out of both) -- were
% reached by no test, and two injected faults went unseen. The oracle
% deletes those rows from the dense system and forms each axis's w = (R e)_i
% / sqrt(R_ii) directly; the epoch statistic as the kernel's (one live axis:
% w; two: the chi2_2 tail mapped to a normal deviate).
    m = 96;  Sig = toeplitz(0.8 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    t = (1:m).' / m;  X = {[ones(m, 1), t], [ones(m, 1), t]};
    rs = RandStream('mt19937ar', 'Seed', 17);
    E = chol(Sig, 'lower') * randn(rs, m, 2);  E(40, :) = E(40, :) + 12;
    excl = false(m, 2);  excl(10, 1) = true;  excl(70, :) = true;
    [z, ~, del] = lsqvce.kernel.wSnoop(P, E, X, excl, 5, 1);
    tc.verifyTrue(del(40), 'the 12-sigma epoch is snooped');
    tc.verifyTrue(isinf(z(40)) && isnan(z(70)), 'snooped: +-Inf; excluded on every axis: NaN');
    W = nan(m, 2);
    for k = 1:2
        K = ~excl(:, k) & ~del;
        PK = inv(Sig(K, K));  Xk = X{k}(K, :);  G = PK * Xk;
        R = PK - G * ((Xk.' * G) \ G.');
        W(K, k) = (R * E(K, k)) ./ sqrt(diag(R));
    end
    zo = nan(m, 1);
    for i = find(~del & ~all(excl, 2)).'
        w = W(i, ~excl(i, :));
        if isscalar(w)
            zo(i) = w;
        else
            sg = sign(sum(w));  if sg == 0, sg = 1; end
            zo(i) = sg * min(sqrt(2) * erfcinv(exp(-sum(w.^2) / 2)), 40);
        end
    end
    ok = isfinite(zo);
    % tol: 1e-9 -- dense inverses of an 95-epoch AR(1) law against the kernel's
    % projections; the claim is 1e-10 relative on v'Pv
    tc.verifyEqual(z(ok), zo(ok), 'AbsTol', 1e-9, 'every live epoch''s statistic is the dense one');
    tc.verifyEqual(z(10), W(10, 2), 'AbsTol', 1e-9, 'a row excluded on one axis is judged on the other alone');   % tol: as above
end

function testWSnoopAndTheDeficitAreUnitFree(tc)
% categories: precision, reference, metamorphic
% WP-184 (N-006, N-007): both kernels project the arc's parameters out
% through an eigenvalue cut of Z' P Z, relative to its largest eigenvalue;
% with locals [1 t t^2] in seconds of day the cut dropped the snooped
% epoch's own unit column -- its neighbour's w read -10.65 against -1.07,
% and truncationDeficit's du moved 3.8e-5 against the equilibrated design.
% Jacobi-scaled first, the cut reads angles. Oracle: the reduced GLS with
% the snooped epoch deleted (equilibrated QR); the deficit is invariant to
% column scaling.
    m = 256;  phi = 0.9;  j = 100;
    Sig = toeplitz(phi .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);  Lc = chol(Sig, 'lower');
    for t0 = [0 43200]
        t = t0 + 5 * (0:m-1).';  X = [ones(m, 1), t, t.^2];
        rs = RandStream('mt19937ar', 'Seed', 1);
        e = Lc * randn(rs, m, 1);  e(j) = e(j) + 6;
        Xw = Lc \ X;  sc = vecnorm(Xw);  b = ((Xw ./ sc) \ (Lc \ e)) ./ sc.';  v = e - X * b;
        z = lsqvce.kernel.wSnoop(P, v, {X}, false(m, 1), 12, 1);
        K = setdiff(1:m, j);  Mi = chol(Sig(K, K), 'lower') \ eye(m - 1);
        Xk = Mi * X(K, :);  [Q, ~] = qr(Xk ./ vecnorm(Xk), 0);  R = Mi.' * (Mi - Q * (Q.' * Mi));
        wo = (R * v(K)) ./ sqrt(diag(R));
        tc.verifyTrue(isinf(z(j)), sprintf('t0 %g: the 6-sigma epoch is snooped', t0));
        % tol: 1e-6 -- the review's bar; mirror: 2e-14 at t0 = 0, 9e-9 at 43200 (raw cut: 9.4)
        tc.verifyLessThan(max(abs(z(K) - wo)), 1e-6, sprintf('t0 %g: every w is the oracle''s', t0));
    end
    t = 43200 + 5 * (0:m-1).';  X = [ones(m, 1), t, t.^2];  Xs = X ./ vecnorm(X);
    del = false(m, 1);  del(100) = true;
    [du, dt] = lsqvce.kernel.truncationDeficit(P, {X}, false(m, 1), del, 0.9733, 10);
    [du0, dt0] = lsqvce.kernel.truncationDeficit(P, {Xs}, false(m, 1), del, 0.9733, 10);
    % tol: 1e-8 relative -- the scaled cut on a design of cond ~1e4 (was 3.8e-5)
    tc.verifyLessThan(max(abs(du - du0)) / max(abs(du0)), 1e-8, 'du does not depend on the units');
    tc.verifyEqual(dt, dt0, 'RelTol', 1e-8, 'nor dt');   % tol: as above
end

function testTruncationDeficitMatchesDenseForm(tc)
% categories: precision, reference
% lsqvce.kernel.truncationDeficit forms the lag sums of (1 - tau) R D^-1 R in
% s's convention through FFT blocks; it must equal the dense matrix's.
    m = 128;  Sig = toeplitz(0.9 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    B = [ones(m, 1), (1:m).' / m];
    del = false(m, 1);  del([20 77]) = true;  tb = 1 - 0.9733;
    ex = false(m, 1);  ex(100) = true;
    [du, dt] = lsqvce.kernel.truncationDeficit(P, {B}, ex, del, tb, m);
    K = ~del & ~ex;
    PK = zeros(m);  PK(K, K) = inv(Sig(K, K));
    G = PK * B;  R = PK - G * ((B.' * PK * B) \ G.');
    M = R(:, K) * (R(K, :) ./ diag(R(K, K)));
    ud = arrayfun(@(n) sum(diag(M, -n)), 0:m-1).';
    ud = tb * [ud(1); 2 * ud(2:end)];
    % tol: 1e-12 relative -- FFT lag sums against the dense diagonals
    tc.verifyEqual(norm(du - ud) / norm(ud), 0, 'AbsTol', 1e-12);
    % tol: 1e-10 -- trace(R D^-1 R Sigma) is the kept count, as R Sigma R = R
    tc.verifyEqual(dt, tb * trace(M * Sig), 'RelTol', 1e-10);
    tc.verifyEqual(dt, tb * nnz(K), 'RelTol', 1e-10);
end

function testDeficitMakesEveryLagConsistent(tc)
% categories: precision, robustness
% Design F's consistency claim at the kernel level: snooped AR(1) arcs
% (phi 0.9, the law known) -- the per-lag Omega of the kept system has the
% expectation s_n - du_n, not tau s_n. Lag 1 is where a uniform tau misses
% (the kept epochs are truncated in their w directions, whose overlap
% doubles the deficit at lag 1: -3.2 % measured).
    m = 128;  phi = 0.9;  nArc = 4000;
    Sig = toeplitz(phi .^ (0:m-1));  L = chol(Sig, 'lower');  P = lsqvce.kernel.lawInverse(Sig);
    B = [ones(m, 1), ((1:m).' - (m+1)/2) / m];
    k = 3;  tau = 1 - 2*k*exp(-k^2/2) / sqrt(2*pi) / erf(k / sqrt(2));
    rs = RandStream('mt19937ar', 'Seed', 11);
    OM = zeros(nArc, 2);  SS = OM;  DU = OM;
    for a = 1:nArc
        e = L * randn(rs, m, 1);
        [~, ~, del] = lsqvce.kernel.wSnoop(P, e, {B}, false(m, 1), k, 1);
        K = ~del;  PK = zeros(m);  PK(K, K) = inv(Sig(K, K));
        G = PK * B;  R = PK - G * ((B.' * PK * B) \ G.');
        et = R * e;
        OM(a, :) = [et.' * et, 2 * (et(2:end).' * et(1:end-1))];
        SS(a, :) = [trace(R), 2 * sum(diag(R, -1))];
        du = lsqvce.kernel.truncationDeficit(P, {B}, false(m, 1), del, 1 - tau, 2);
        DU(a, :) = du.';
    end
    rel = @(x, n) mean(x) / mean(SS(:, n));
    % tol: 0.009 / 0.013 -- four Monte Carlo standard errors at lags 0 / 1
    % (0.0021 / 0.0032 at 4000 arcs; measured +0.001 / -0.006 at 1500)
    tc.verifyEqual(rel(OM(:, 1) - (SS(:, 1) - DU(:, 1)), 1), 0, 'AbsTol', 0.009, 'lag 0: E[Omega] = s - du');
    tc.verifyEqual(rel(OM(:, 2) - (SS(:, 2) - DU(:, 2)), 2), 0, 'AbsTol', 0.013, 'lag 1: E[Omega] = s - du');
    tc.verifyLessThan(rel(OM(:, 2) - tau * SS(:, 2), 2), -0.013, ...
        'a uniform tau misses lag 1 (the reason for the per-lag deficit)');
end

function testRobustKernelIsScaleEquivariant(tc)
% categories: metamorphic
% A level is a scale, never a statistic: Sig -> c Sig gives inv(Sig) / c
% (lawInverse); residuals x c with the stream's scale x c leave every w-based
% statistic and the snooped set unchanged (wSnoop); the deficit is linear in
% 1 - tau and blind to the level (truncationDeficit).
    m = 96;  Sig = toeplitz(0.8 .^ (0:m-1));  c = 7.3;
    P = lsqvce.kernel.lawInverse(Sig);
    % tol: 1e-12 relative in norm -- one recursion on a scaled first column (the
    % tridiagonal inverse's zeros are rounding, so not entry by entry)
    Pc = lsqvce.kernel.lawInverse(c * Sig);
    tc.verifyEqual(norm(Pc - P / c, 'fro') / norm(P / c, 'fro'), 0, 'AbsTol', 1e-12);
    rs = RandStream('mt19937ar', 'Seed', 9);
    e = chol(Sig, 'lower') * randn(rs, m, 2);  e(40, 1) = e(40, 1) + 4;
    B = {ones(m, 1), ones(m, 1)};
    [z1, ~, d1] = lsqvce.kernel.wSnoop(P, e, B, false(m, 2), 3, 1);
    [z2, ~, d2] = lsqvce.kernel.wSnoop(P, c * e, B, false(m, 2), 3, c);
    tc.verifyEqual(d2, d1, 'the snooped set does not depend on the level');
    ok = isfinite(z1);
    tc.verifyEqual(z2(ok), z1(ok), 'AbsTol', 1e-10, 'the statistic in units of the scale');   % tol: rounding of a rescale
    del = false(m, 1);  del(40) = true;
    du1 = lsqvce.kernel.truncationDeficit(P, B, false(m, 2), del, 0.02, 5);
    du2 = lsqvce.kernel.truncationDeficit(P, B, false(m, 2), del, 0.04, 5);
    tc.verifyEqual(du2, 2 * du1, 'RelTol', 1e-12, 'linear in 1 - tau');   % tol: one product
end

function testRobustKernelRefusesMismatchedSizes(tc)
% categories: contract
% wSnoop and truncationDeficit take the arc's inverse law and per-axis pieces;
% pieces that do not match it are refused, never broadcast.
    P = eye(8);
    tc.verifyError(@() lsqvce.kernel.wSnoop(P, zeros(7, 1), {zeros(7, 0)}, false(7, 1), 3, 1), 'lsqvce:wSnoop:badSize');
    tc.verifyError(@() lsqvce.kernel.wSnoop(P, zeros(8, 2), {zeros(8, 0)}, false(8, 2), 3, 1), 'lsqvce:wSnoop:badSize');
    tc.verifyError(@() lsqvce.kernel.truncationDeficit(P, {zeros(8, 0)}, false(8, 1), false(7, 1), 0.03, 4), ...
        'lsqvce:truncationDeficit:badSize');
end

%% ================================================== WP-182: Huber's winsorisation under noise
function testWinsorDeficitMakesEveryLagConsistent(tc)
% categories: precision, robustness, reference
% lsqvce.kernel.winsorDeficit's consistency claim (numerics review of 7.5.0,
% N-001): Huber-winsorised arcs, the law known, white and AR(1) phi 0.9 --
% the per-lag Omega of the winsorised residual R (e + D) has the expectation
% s_n - du_n at lags 0..2, and the whole law's pair t - dt. ~18 % of a clean
% sample is clipped at c = 1.345, so this is the statistic of every arc.
% The mirror (tests/oracles/wp182_winsor_mirror.py) measured the exact form
% within 1 se on five laws and on two axes with exclusions (the
% winsorisation runs on the whitened residual since the WP-182 review round).
    m = 64;  nArc = 3000;  c = 1.345;
    B = [ones(m, 1), ((1:m).' - (m+1)/2) / m];
    for phi = [0 0.9]
        Sig = toeplitz(phi .^ (0:m-1));  L = chol(Sig, 'lower');  P = lsqvce.kernel.lawInverse(Sig);
        G = P * B;  R = P - G * ((B.' * P * B) \ G.');
        s = [trace(R); 2 * sum(diag(R, -1)); 2 * sum(diag(R, -2))];
        [~, du, dt] = lsqvce.kernel.winsorDeficit(P, zeros(m, 1), {B}, false(m, 1), c, 1, 3);
        rs = RandStream('mt19937ar', 'Seed', 23);
        OM = zeros(nArc, 3);  Q = zeros(nArc, 1);
        for a = 1:nArc
            e = L * randn(rs, m, 1);
            D = lsqvce.kernel.winsorDeficit(P, e, {B}, false(m, 1), c, 1, 3);
            et = R * (e + D);
            OM(a, :) = [et.' * et, 2 * (et(2:end).' * et(1:end-1)), 2 * (et(3:end).' * et(1:end-2))];
            Q(a) = et.' * Sig * et;
        end
        se = std(OM) / sqrt(nArc) / s(1);
        dev = (mean(OM) - (s - du).') / s(1);
        % tol: four Monte Carlo standard errors per lag (~0.002 / 0.004 / 0.004
        % of s_0 at 3000 arcs; the mirror: within 1 se)
        tc.verifyLessThan(abs(dev), 4 * se, sprintf(['phi %.1f: E[Omega_n] = s_n - du_n at lags 0..2 ' ...
            '(off by %s of s_0, se %s)'], phi, mat2str(dev, 2), mat2str(se, 2)));
        tL = trace(R * Sig) - dt;
        % tol: four standard errors of the mean of q
        tc.verifyEqual(mean(Q) / tL - 1, 0, 'AbsTol', 4 * std(Q) / sqrt(nArc) / tL, ...
            sprintf('phi %.1f: E[q] = t - dt, the whole law''s pair', phi));
    end
end

function testWinsorDeficitClipsOneEpochExactly(tc)
% categories: precision, reference
% One blunder on a white arc (C = I: the innovations are Baarda's w), the
% rest well inside c: the shift moves that epoch's w to exactly c (the
% residual moves along R e_i alone) and
% v'Pv by psi^2 - w^2; every other epoch is untouched. Excluded rows keep a
% zero shift and leave the law exactly (a row excluded on every axis).
    m = 48;  B = ones(m, 1);  P = eye(m);
    rs = RandStream('mt19937ar', 'Seed', 7);
    e = 0.2 * randn(rs, m, 1);  e(17) = e(17) + 30;
    D = lsqvce.kernel.winsorDeficit(P, e, {B}, false(m, 1), 1.345, 1, 3);
    R = P - B * B.' / m;  dR = sqrt(diag(R));
    w0 = (R * e) ./ dR;  w1 = (R * (e + D)) ./ dR;
    tc.verifyEqual(find(D ~= 0), 17, 'only the blunder is shifted');
    % tol: 1e-12 -- one division and one product
    tc.verifyEqual(w1(17), 1.345, 'AbsTol', 1e-12, 'its w lands on c');
    tc.verifyEqual(w1([1:16 18:m]), w0([1:16 18:m]) - (w0(17) - 1.345) * R([1:16 18:m], 17) ./ dR([1:16 18:m]) / dR(17), ...
        'AbsTol', 1e-12, 'the others move along R e_17 only');   % tol: as above
    q0 = e.' * R * e;  q1 = (e + D).' * R * (e + D);
    % tol: 1e-10 relative -- a quadratic form of a 30-sigma blunder
    tc.verifyEqual(q1 - q0, 1.345^2 - w0(17)^2, 'RelTol', 1e-10, 'v''Pv changes by psi^2 - w^2');
    ex = false(m, 2);  ex(5, :) = true;  ex(9, 1) = true;
    E = [e, 0.2 * randn(rs, m, 1)];  E(5, :) = 1e3;  E(9, 1) = -1e3;
    [D2, du2] = lsqvce.kernel.winsorDeficit(P, E, {B, B}, ex, 1.345, 1, 3);
    tc.verifyEqual(D2(5, :), [0 0], 'a row excluded on every axis is never shifted');
    tc.verifyEqual(D2(9, 1), 0, 'nor a row excluded on its axis');
    tc.verifyTrue(all(isfinite(du2)), 'the exclusions leave a finite deficit');
end

function testWinsorDeficitClipsARedArc(tc)
% categories: robustness, precision
% WP-182 review round: on a red arc the shift must clip in the space whose
% coordinates are independent. Six blunders of 10 sigma on AR(1) phi 0.9:
% after the shift every standardised innovation u = (C e)_i / sqrt(W_ii)
% and every Baarda w stay near c. The first form shifted each epoch on its
% own w, whose neighbours correlate -0.5, and left max |w| at 10 .. 22 c
% (mirror, 200 arcs).
    m = 256;  c = 1.345;  phi = 0.9;
    Sig = toeplitz(phi .^ (0:m-1));  L = chol(Sig, 'lower');  P = lsqvce.kernel.lawInverse(Sig);
    B = [ones(m, 1), ((0:m-1).' - (m-1)/2) / m];
    G = P * B;  R = P - G * ((B.' * P * B) \ G.');  R = (R + R.') / 2;
    Cu = chol((P + P.') / 2);  W = Cu.' \ R / Cu;  dW = sqrt(diag(W));  dR = sqrt(diag(R));
    rs = RandStream('mt19937ar', 'Seed', 11);
    mx = zeros(20, 3);
    for a = 1:20
        e = L * randn(rs, m, 1);
        idx = randperm(rs, m, 6);  e(idx) = e(idx) + 10 * sign(randn(rs, 6, 1));
        D = lsqvce.kernel.winsorDeficit(P, e, {B}, false(m, 1), c, 1, 2);
        en = e + D;
        mx(a, :) = [max(abs(R * e) ./ dR), max(abs(Cu.' \ (R * en)) ./ dW), max(abs(R * en) ./ dR)] / c;
    end
    tc.assertGreaterThan(min(mx(:, 1)), 5, 'the fixture bites: the blunders stand out in w');
    % tol: 1.5 c -- the mirror's worst of 200 arcs is 1.38 c for u and 1.42 c
    % for w (the design's leverage moves clipped innovations a little)
    tc.verifyLessThan(max(mx(:, 2)), 1.5, sprintf('every innovation is clipped (worst %.3f c)', max(mx(:, 2))));
    tc.verifyLessThan(max(mx(:, 3)), 1.5, sprintf('and so is every w (worst %.3f c)', max(mx(:, 3))));
end

function testWinsorDeficitIsScaleEquivariant(tc)
% categories: metamorphic
% A level is a scale, never a statistic: residuals x k with the scale x k
% give the shift x k and the same deficit (it depends on the law alone).
    m = 64;  Sig = toeplitz(0.8 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    rs = RandStream('mt19937ar', 'Seed', 5);
    e = chol(Sig, 'lower') * randn(rs, m, 1);  e(30) = e(30) + 8;
    X = {[ones(m, 1), (1:m).' / m]};  k = 7.3;
    [D1, du1, dt1] = lsqvce.kernel.winsorDeficit(P, e, X, false(m, 1), 1.345, 1, 4);
    [D2, du2, dt2] = lsqvce.kernel.winsorDeficit(P, k * e, X, false(m, 1), 1.345, k, 4);
    % tol: 1e-12 relative -- a rescale's rounding
    tc.verifyEqual(D2, k * D1, 'RelTol', 1e-12);
    tc.verifyEqual(du2, du1, 'RelTol', 1e-12);   % tol: the same arithmetic
    tc.verifyEqual(dt2, dt1, 'RelTol', 1e-12);   % tol: the same arithmetic
end

function testWinsorDeficitIsUnitFree(tc)
% categories: metamorphic, precision
% The projector comes from a pivoted QR of the whitened, Jacobi-scaled
% design (the N-006 analogue): locals [1 t t^2] with t in seconds of day
% give the shift and the deficit of the equilibrated design.
    m = 128;  Sig = toeplitz(0.9 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    rs = RandStream('mt19937ar', 'Seed', 5);
    e = chol(Sig, 'lower') * randn(rs, m, 1);  e(50) = e(50) + 8;
    t = 43200 + 5 * (0:m-1).';  X = [ones(m, 1), t, t.^2];  Xs = X ./ vecnorm(X);
    [D1, du1, dt1] = lsqvce.kernel.winsorDeficit(P, e, {X}, false(m, 1), 1.345, 1, 4);
    [D0, du0, dt0] = lsqvce.kernel.winsorDeficit(P, e, {Xs}, false(m, 1), 1.345, 1, 4);
    % tol: 1e-7 of the largest shift -- mirror 1.8e-12 (QR of the whitened
    % design; C^-T R C^-1 gave 8.3e-7, the unscaled eig cut 1.4e-4)
    tc.verifyLessThan(max(abs(D1 - D0)) / max(abs(D0)), 1e-7, 'the shift does not see units');
    tc.verifyEqual(du1, du0, 'RelTol', 1e-6, 'nor du');   % tol: R as above, through h
    tc.verifyEqual(dt1, dt0, 'RelTol', 1e-6, 'nor dt');   % tol: as above
end

function testWinsorDeficitRefusesWhatItCannotUse(tc)
% categories: contract
% Pieces that do not match the law, and a tuning constant or scale that is
% not a positive finite scalar, are refused by name.
    P = eye(8);
    tc.verifyError(@() lsqvce.kernel.winsorDeficit(P, zeros(7, 1), {zeros(7, 0)}, false(7, 1), 1.345, 1, 3), ...
        'lsqvce:winsorDeficit:badSize');
    tc.verifyError(@() lsqvce.kernel.winsorDeficit(P, zeros(8, 2), {zeros(8, 0)}, false(8, 2), 1.345, 1, 3), ...
        'lsqvce:winsorDeficit:badSize');
    tc.verifyError(@() lsqvce.kernel.winsorDeficit(P, zeros(8, 1), {zeros(8, 0)}, false(8, 1), 0, 1, 3), ...
        'lsqvce:winsorDeficit:badTuning');
    tc.verifyError(@() lsqvce.kernel.winsorDeficit(P, zeros(8, 1), {zeros(8, 0)}, false(8, 1), 1.345, Inf, 3), ...
        'lsqvce:winsorDeficit:badTuning');
end

%% ================================================== WP-155: speed without loss of precision
function testDenseLawWhitensBySolvingNotByInverting(tc)
% categories: precision, reference
% WP-155 (review 12.84 P1): a dense law is whitened by forward substitutions
% with its Cholesky factor, no explicit inverse; the result must be the old
% one (decorrFactor's L^-1 times the batch) to rounding, and the dense
% Toeplitz form must be toeplitz(r) bit for bit.
    n = 300;  t = 5 * (0:n-1).';
    f = linspace(0, 0.1, 61).';  S = 1 ./ (1 + (f / 0.004).^2);
    rs = RandStream('mt19937ar', 'Seed', 21);
    A = randn(rs, n, 4);  B = randn(rs, n, 2);  l = randn(rs, n, 1);
    laws = {struct('type', 'psd', 'f', f, 'S', S), struct('psdMode', 'toeplitz'); ...
            struct('type', 'acf', 'acf', @(dt, o) exp(-abs(dt) / 40), 'sigma', [ones(150, 1); 2 * ones(150, 1)]), struct()};
    for k = 1:size(laws, 1)
        [Cfcn, Wfcn] = lsqvce.engine.covModel(laws{k, 1}, t, laws{k, 2});
        C = Cfcn(1:n, struct());
        W = lsqvce.kernel.decorrFactor(C);
        if isempty(Wfcn)
            [Aw, Bw, lw] = denseThroughLoader(C, A, B, l);   % the dense step, through a unit Cep
        else
            [Aw, Bw, lw] = Wfcn(1:n, A, B, l, struct());
        end
        % tol: 1e-12 relative -- one Cholesky factor, applied by solve against
        % applied by its explicit inverse (measured 1.3e-15 at n = 2048)
        tc.verifyEqual(norm([Aw Bw lw] - W * [A B l], 'fro') / norm(W * [A B l], 'fro'), 0, 'AbsTol', 1e-12, ...
            sprintf('law %d: solve = inverse', k));
    end
    [Cfcn, ~] = lsqvce.engine.covModel(laws{1, 1}, t, laws{1, 2});
    r = Cfcn(1:n, struct());  r = r(:, 1);
    tc.verifyTrue(isequal(Cfcn(1:n, struct()), toeplitz(r)), 'the dense psd law is toeplitz(r), bit for bit');
    cmA = struct('type', 'arma', 'ar', [1 -0.9], 'ma', 1, 'sigma', 1.3);
    [CfA, ~] = lsqvce.engine.covModel(cmA, t, struct());
    CA = CfA(1:n, struct());
    tc.verifyTrue(isequal(CA, toeplitz(CA(:, 1))), 'the arma law''s dense form is toeplitz, bit for bit');
end

function [A, B, l] = denseThroughLoader(C, A, B, l)
%DENSETHROUGHLOADER  A law without a filter form is whitened by the batch
%   iterator's dense step; covModel's composition reaches the same helper.
%   Here: through a unit Cep, which composes the law's dense whitener.
    n = size(C, 1);
    cm = struct('type', 'custom', 'fcn', @(tt, o) C, 'Cep', ones(n, 1));
    [~, Wfcn] = lsqvce.engine.covModel(cm, (0:n-1).', struct());
    [A, B, l] = Wfcn(1:n, A, B, l, struct());
end

function testLagSumsOfTheInverseLawByFftAtEveryLag(tc)
% categories: precision, reference
% WP-155: redundancyLags' Toeplitz path forms Sigma^-1's sub-diagonal sums by
% FFT for every lag at once (it looped over the lags); against the dense
% Rbar at every lag of a 300-epoch AR(1) arc, phi 0.95.
    N = 300;  Sig = toeplitz(0.95 .^ (0:N-1));  W = chol(Sig);
    rs = RandStream('mt19937ar', 'Seed', 23);
    A = randn(rs, N, 3);  Abar = W.' \ A;
    U = chol(Abar.' * Abar);
    sp = lsqvce.engine.sharedProbe(U, 'NumProbes', 40, 'TraceSeed', 3);
    r = lsqvce.kernel.redundancyLags(Abar, W, sp.UiZ, [], N, 'WantRbar', true);
    d = arrayfun(@(n) sum(diag(r.Rbar, -n)), (0:N-1).');
    d = [d(1); 2 * d(2:end)];
    % tol: 1e-10 of the trace -- FFT correlations against dense diagonals
    % (measured 7e-15 at phi 0.95, 3e-13 at 0.995, N 2048)
    tc.verifyEqual(max(abs(r.s - d)) / abs(d(1)), 0, 'AbsTol', 1e-10);
end

function testSnoopingByProjectionIsTheReducedSystem(tc)
% categories: precision, reference
% WP-155: wSnoop projects the snooped epochs out with the parameters instead of
% updating the inverse law; after snooping, every kept epoch's w must be the
% w of the reduced adjustment (the snooped rows removed, the law restricted).
    m = 160;  Sig = toeplitz(0.85 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    rs = RandStream('mt19937ar', 'Seed', 25);
    B = [ones(m, 1), (1:m).' / m];
    e = chol(Sig, 'lower') * randn(rs, m, 1);  e([30 31 90]) = e([30 31 90]) + [4; -3; 5];
    [z, ~, del] = lsqvce.kernel.wSnoop(P, e, {B}, false(m, 1), 3, 1);
    tc.verifyGreaterThanOrEqual(nnz(del), 2, 'the planted blunders are snooped');
    K = ~del;  SK = Sig(K, K);  BK = B(K, :);  PK = inv(SK);
    R = PK - PK * BK * ((BK.' * PK * BK) \ (BK.' * PK));
    wK = (R * e(K)) ./ sqrt(diag(R));
    % tol: 1e-10 relative -- the projection against the explicit reduced system
    tc.verifyEqual(z(K), wK, 'RelTol', 1e-10, 'AbsTol', 1e-12);
end
% WP-210: the snooping of a SOLVED arc against adjustments solved without the
% epochs: two correlated axes that share local parameters, one row excluded,
% information on the parameters from elsewhere (N0).
function testEpochSnoopEqualsTheAdjustmentWithoutTheEpochs(tc)
% categories: precision, reference
    [m, d, n] = deal(90, 2, 5);
    rs = RandStream('mt19937ar', 'Seed', 11);
    Sig = toeplitz(0.8 .^ (0:m-1));  P = lsqvce.kernel.lawInverse(Sig);
    B = randn(rs, m * d, n);  B(:, 2) = 1e4 * B(:, 2);      % the units differ
    E = chol(Sig, 'lower') * randn(rs, m, d);
    E(30, :) = E(30, :) + [9 -7];  E(31, 1) = E(31, 1) + 5;
    l = reshape(E.', [], 1);
    ex = false(m, d);  ex(12, 1) = true;
    exRow = reshape(ex.', [], 1);
    B(exRow, :) = 0;  l(exRow) = 0;
    N0 = diag([3 0 0 1 0]);
    full = kron(Sig, eye(d));                               % epoch-major
    [y, Q] = solveOn(find(~exRow));
    v = reshape(l - B * y, d, m).';
    [z, del, s] = lsqvce.kernel.epochSnoop(P, v, B, Q, ex, 4);
    tc.verifyEqual(find(del).', [30 31]);
    [yK, QK] = solveOn(find(~exRow & ~reshape(repmat(del.', d, 1), [], 1)));
    K = find(~exRow & ~reshape(repmat(del.', d, 1), [], 1));
    W = inv(full(K, K));
    g = W * (l(K) - B(K, :) * yK);
    R = W - W * B(K, :) * QK * B(K, :).' * W;
    w = nan(m * d, 1);  w(K) = g ./ sqrt(diag(R));
    w = reshape(w, d, m).' / s;
    one = sum(isfinite(w), 2) == 1;                         % the epoch with one axis
    tc.verifyEqual(find(one).', 12);
    tc.verifyEqual(z(12), w(12, 2), 'RelTol', 1e-9);        % tol: two exact solves
    k = find(~del & ~one);
    want = sqrt(2) * erfcinv(gammainc(sum(w(k, :).^2, 2) / 2, 1, 'upper'));
    tc.verifyEqual(abs(z(k)), want, 'RelTol', 1e-9);        % tol: as above
    function [y, Q] = solveOn(K)
        W = inv(full(K, K));
        Q = inv(N0 + B(K, :).' * W * B(K, :));
        y = Q * (B(K, :).' * W * l(K));
    end
end
function testEpochSnoopUsesTheArcsOwnScale(tc)
% categories: metamorphic, robustness, contract
% The statistic does not know the declared level: a law ten times too large (a
% stream weighted down on purpose) gives the same z and the same epochs, also with a
% fifth of the epochs disturbed; an epoch that alone determines a parameter is not judged.
    m = 400;  rs = RandStream('mt19937ar', 'Seed', 5);
    v = randn(rs, m, 3);  bad = 5:5:m;
    v(bad, :) = v(bad, :) + 30;
    [z1, d1, s1] = lsqvce.kernel.epochSnoop(eye(m), v, zeros(3 * m, 0), [], false(m, 3), 6);
    [z2, d2, s2] = lsqvce.kernel.epochSnoop(eye(m) / 100, v, zeros(3 * m, 0), [], false(m, 3), 6);
    tc.verifyEqual(find(d1).', bad);
    tc.verifyEqual(d2, d1);
    tc.verifyEqual(z2, z1, 'RelTol', 1e-12);                % tol: rounding of the factor
    tc.verifyEqual(s2, s1 / 10, 'RelTol', 1e-12);           % tol: as above
    B = zeros(m, 1);  B(7) = 1;
    z = lsqvce.kernel.epochSnoop(eye(m), v(:, 1), B, 1, false(m, 1), Inf);
    tc.verifyTrue(isnan(z(7)) && nnz(isnan(z)) == 1);
    [z, del, s] = lsqvce.kernel.epochSnoop(eye(4), ones(4, 1), zeros(4, 0), [], true(4, 1), 3);
    tc.verifyTrue(all(isnan(z)) && ~any(del) && isnan(s));
    tc.verifyError(@() lsqvce.kernel.epochSnoop(eye(4), ones(3, 1), zeros(3, 0), [], false(3, 1), 3), ...
        'lsqvce:epochSnoop:badSize');
end
