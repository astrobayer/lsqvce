function [D, du, dt] = winsorDeficit(P, E, X, excl, c, scale, nL)
%LSQVCE.KERNEL.WINSORDEFICIT  Huber's winsorisation of an arc, and the redundancy it costs, lag by lag.
%
%   [D, du, dt] = LSQVCE.KERNEL.WINSORDEFICIT(P, E, X, excl, c, scale, nL)
%
%   The robust noise estimator under Huber's influence (WP-182). Huber
%   rejects nothing, so the deletion machinery of the redescending
%   influences (LSQVCE.KERNEL.WSNOOP, LSQVCE.KERNEL.TRUNCATIONDEFICIT) leaves
%   every blunder in the component update, and the level came out 13 x the
%   clean one (numerics review of 7.5.0, N-001). Here every epoch whose
%   Baarda w (w_i = (R e)_i / sqrt(R_ii), R = P - P X (X' P X)^-1 X' P) lies
%   beyond c in units of the scale is WINSORISED: D, added to the residual,
%   moves its w to psi(w) = sign(w) min(|w|, c) -- a pseudo-observation
%   (Huber 1981, sec. 7.8). Shifting observation i by D_i moves the
%   residual along R e_i only, so its contribution to v'Pv becomes psi^2
%   (bounded: a blunder adds at most c^2 instead of w^2).
%
%   THE DEFICIT. For Gaussian data the winsorised etilde = R (e + D) has
%       E[etilde etilde'] = R + R D^-1/2 (2 (k1 - 1) I + H) D^-1/2 R,
%   D = diag(R), k1 = E[psi'] = 2 Phi(c) - 1, H_ij = E[g(u_i) g(u_j)] for
%   g = psi - id and the correlation rho_ij = R_ij / sqrt(R_ii R_jj) of the
%   w's (H_ii = 1 - 2 k1 + k2, k2 = E[psi^2]): Stein's lemma gives the
%   cross term, H the square. du is minus the lag sums of the second term
%   in LSQVCE.KERNEL.REDUNDANCYLAGS' convention (lag 0, then twice each
%   sub-diagonal sum), dt minus its trace against the law,
%   (1 - k2) n - sum_{i ~= j} H_ij rho_ij (R T R = R). Subtracting them from
%   the redundancy makes every lag -- the law, its level and sigma0 --
%   consistent for ANY law, exactly in expectation for Gaussian data (Huber
%   clips ~18 % of a clean sample at c = 1.345, so the first-order form,
%   H diagonal, is not enough: 4 % off at lag 0 on AR(1) phi 0.9, measured).
%   h(rho) = E[g(u_i) g(u_j)] is tabulated on 801 points of [-1, 1] from
%   the clipped-normal mean and interpolated (pchip). The arc is d
%   single-axis series sharing the temporal law; every axis is winsorised
%   on its own w and the deficits add.
%
%   INPUT
%     P      m x m   inverse temporal law (LSQVCE.KERNEL.LAWINVERSE)
%     E      m x d   residual per axis (the arc's rows, descaled)
%     X      1 x d   cell, X{k} m x n_k: the parameters of axis k estimated
%                    with this law (the arc's local design, descaled)
%     excl   m x d   logical, rows excluded from the data
%     c      1x1     Huber's tuning constant (> 0), in units of the scale
%     scale  1x1     the scale of w (> 0): the stream's MAD, w units
%     nL     1x1     lags wanted (<= m)
%
%   OUTPUT
%     D    m x d   the shift per row; 0 on every row within c and excluded
%     du   nL x 1  the deficit of s, summed over the axes
%     dt   1x1     the deficit of the whole law's trace
%
%   COST. Per axis O(m^3): the dense R D^-1/2 H D^-1/2 R (the sweep factors
%   the arc's law at the same order); h on the m^2 correlations by
%   interpolation.
%
%   EXAMPLE
%     Sig = toeplitz(0.9 .^ (0:127));  P = lsqvce.kernel.lawInverse(Sig);
%     e = chol(Sig, 'lower') * randn(128, 1);  e(50) = e(50) + 20;   % a blunder
%     [D, du] = lsqvce.kernel.winsorDeficit(P, e, {ones(128, 1)}, ...
%                                           false(128, 1), 1.345, 1, 128);
%
%   ACCURACY
%     One winsorised epoch moves its w to +-c to 1e-12 and v'Pv by
%     psi^2 - w^2 to 1e-10 relative; the expected Omega of 4000 AR(1) arcs
%     (phi 0.9) and white arcs equals s - du within four Monte Carlo
%     standard errors at lags 0..2 (test_precision
%     testWinsorDeficitMakesEveryLagConsistent; the mirror,
%     dev/validation/wp182_winsor_mirror.py: within 1 se for white, AR(1)
%     phi 0.5 .. 0.98 and an AR(2), where the first-order form misses lag 0
%     by up to 12 %). h is interpolated to ~1e-6 absolute (pchip on 801
%     points, mirrored against direct quadrature). The eigenvalue cut of
%     the local projection runs on the Jacobi-scaled normal matrix: locals
%     in raw units (t in s of day) give the equilibrated D to 5e-10
%     relative (testWinsorDeficitIsUnitFree; unscaled 1.4e-4).
%
%   ERRORS
%     lsqvce:winsorDeficit:badSize    E, X or excl do not match P
%     lsqvce:winsorDeficit:badTuning  c or scale is not a positive finite scalar
%
%   See also LSQVCE.KERNEL.TRUNCATIONDEFICIT, LSQVCE.KERNEL.WSNOOP,
%            LSQVCE.KERNEL.ROBUSTWEIGHTS, LSQVCE.KERNEL.REDUNDANCYLAGS
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- WP-182 (numerics review of 7.5.0,
%   N-001).

    [m, d] = size(E);
    if ~isequal(size(P), [m m]) || ~isequal(size(excl), [m d]) || numel(X) ~= d
        error('lsqvce:winsorDeficit:badSize', ...
              'P must be %d x %d, excl %d x %d and X hold %d designs (got P %d x %d, excl %d x %d, %d designs).', ...
              m, m, m, d, d, size(P, 1), size(P, 2), size(excl, 1), size(excl, 2), numel(X));
    end
    if ~(isscalar(c) && isfinite(c) && c > 0 && isscalar(scale) && isfinite(scale) && scale > 0)
        error('lsqvce:winsorDeficit:badTuning', ...
              'c and scale must be positive finite scalars (got c = %g, scale = %g).', c(1), scale(1));
    end
    D = zeros(m, d);  du = zeros(nL, 1);  dt = 0;
    excl = logical(excl);
    gone = all(excl, 2);
    PD = P;
    g = find(gone);
    if ~isempty(g)                                   % the excluded epochs out of the law, exactly
        Pg = P(:, g);
        PD = P - Pg * (P(g, g) \ Pg.');
        PD(:, g) = 0;  PD(g, :) = 0;
    end
    k1 = erf(c / sqrt(2));                                      % E[psi']
    k2 = k1 - 2 * c * nPdf(c) + 2 * c^2 * erfc(c / sqrt(2)) / 2;   % E[psi^2]
    [rhoGrid, hGrid] = hTable(c, k1, k2);           % cached per c: once per run, not per arc
    for k = 1:d
        part = find(excl(:, k) & ~gone);
        Xk = [full(sparse(part, 1:numel(part), 1, m, numel(part))), X{k}];
        Xk(gone, :) = 0;
        Xk = Xk(:, any(Xk ~= 0, 1));
        R = PD;
        if ~isempty(Xk)
            G = PD * Xk;
            N = (Xk.' * G + G.' * Xk) / 2;
            dn = diag(N);  dc = ones(size(dn));  dc(dn > 0) = 1 ./ sqrt(dn(dn > 0));
            Ns = N .* dc .* dc.';                           % Jacobi-scaled: the cut sees no units
            [U, S] = eig((Ns + Ns.') / 2);
            s = diag(S);
            keep = s > 1e3 * eps * max([s; 0]);
            T = (G .* dc.') * (U(:, keep) ./ sqrt(s(keep)).');
            R = R - T * T.';
        end
        R = (R + R.') / 2;
        live = find(~gone & ~excl(:, k) & diag(R) > 0);
        if isempty(live), continue, end
        dR = sqrt(diag(R(live, live)));
        u = (R(live, :) * E(:, k)) ./ dR / scale;               % w in units of the scale
        D(live, k) = (min(max(u, -c), c) - u) * scale ./ dR;    % to psi(w), one epoch at a time
        Z = R(:, live) ./ dR.';                                 % R D^-1/2
        rho = (R(live, live) ./ dR) ./ dR.';
        H = reshape(interp1(rhoGrid, hGrid, min(max(rho(:), -1), 1), 'pchip'), size(rho));
        H(1:numel(live) + 1:end) = 1 - 2 * k1 + k2;
        K = H;  K(1:numel(live) + 1:end) = K(1:numel(live) + 1:end) + 2 * (k1 - 1);
        M = Z * K * Z.';
        lag = zeros(nL, 1);
        for n = 0:nL - 1
            lag(n + 1) = sum(diag(M, -n));
        end
        du = du - [lag(1); 2 * lag(2:end)];
        off = H .* rho;  off(1:numel(live) + 1:end) = 0;
        dt = dt + (1 - k2) * numel(live) - sum(off(:));
    end
end

function [rho, h] = hTable(c, k1, k2)
%HTABLE  h(rho) = E[g(X) g(Y)], g = psi_c - id, (X, Y) standard bivariate
%   normal with correlation rho, on 801 cosine-spaced points of [-1, 1].
%   g vanishes on [-c, c] and is odd, so h(rho) = 2 int_c^Inf g(x)
%   (E[psi_c(Y) | x] - rho x) phi(x) dx, the conditional mean of the clipped
%   normal N(rho x, 1 - rho^2) in closed form; h(+-1) = +-(1 - 2 k1 + k2).
%   The table depends on c alone and is kept for the last c (the sweep calls
%   once per arc and pass with the run's one c).
    persistent cLast rhoLast hLast
    if isequal(cLast, c), rho = rhoLast;  h = hLast;  return, end
    rho = cos(linspace(pi, 0, 801));
    h = zeros(size(rho));
    in = 2:numel(rho) - 1;
    r = rho(in);  sd = sqrt(1 - r.^2);
    f = @(x) (c - x) .* (clipMean(r * x, sd, c) - r * x) .* nPdf(x);
    h(in) = 2 * integral(f, c, c + 40, 'ArrayValued', true, 'AbsTol', 1e-14, 'RelTol', 1e-12);
    h(1) = -(1 - 2 * k1 + k2);  h(end) = 1 - 2 * k1 + k2;
    cLast = c;  rhoLast = rho;  hLast = h;
end

function y = clipMean(mu, sd, c)
%CLIPMEAN  E[min(max(Y, -c), c)], Y ~ N(mu, sd^2), elementwise.
    a = (-c - mu) ./ sd;  b = (c - mu) ./ sd;
    Pa = erfc(-a / sqrt(2)) / 2;  Qb = erfc(b / sqrt(2)) / 2;   % Phi(a), 1 - Phi(b)
    y = c * Qb - c * Pa + mu .* (1 - Qb - Pa) + sd .* (nPdf(a) - nPdf(b));
end

function p = nPdf(x)
%NPDF  The standard normal density.
    p = exp(-x.^2 / 2) / sqrt(2 * pi);
end
