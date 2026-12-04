function [D, du, dt] = winsorDeficit(P, E, X, excl, c, scale, nL)
%LSQVCE.KERNEL.WINSORDEFICIT  Huber's winsorisation of an arc, and the redundancy it costs, lag by lag.
%
%   [D, du, dt] = LSQVCE.KERNEL.WINSORDEFICIT(P, E, X, excl, c, scale, nL)
%     argument groups: the law (P) | the arc's residuals, designs and mask
%     (E, X, excl) | Huber's clip (c, scale) | the lag count (nL)
%
%   The robust noise estimator under Huber's influence (WP-182). Huber
%   rejects nothing, so the deletion machinery of the redescending
%   influences (LSQVCE.KERNEL.WSNOOP, LSQVCE.KERNEL.TRUNCATIONDEFICIT) leaves
%   every blunder in the component update, and the level came out 13 x the
%   clean one (numerics review of 7.5.0, N-001). Here the arc's residual is
%   WHITENED, z = C e with P = C'C (C the Cholesky factor of the law
%   inverse on the epochs that remain), and every innovation whose
%   standardised value u_i = z_i / sqrt(W_ii) lies beyond c in units of the
%   scale is WINSORISED: W = C^-T R C^-1 (R = P - P X (X' P X)^-1 X' P) is
%   the projector of the whitened residual, delta_i = (psi(u_i) - u_i)
%   scale / sqrt(W_ii), psi(u) = sign(u) min(|u|, c), and D = C^-1 delta is
%   the pseudo-observation shift of the arc's rows (Huber 1981, sec. 7.8).
%   The innovations of a correct law are independent, so clipping one moves
%   no other (to the leverage of the design); Baarda's w = R e / sqrt(R_ii)
%   are not -- R's neighbours correlate -0.5 at AR(1) phi 0.9 -- and a
%   shift epoch by epoch on w left max |w| at 10 .. 22 c after six
%   blunders, and the level of a red stream x 7.5 under 2 % of them (WP-182
%   review round, dev/validation/wp182_winsor_mirror.py). Under a white law
%   C = I and z = R e: the two are the same.
%
%   THE DEFICIT. For Gaussian data the winsorised etilde = R (e + D) has
%       E[etilde etilde'] = R + Z (2 (k1 - 1) I + H) Z',
%   Z = R C^-1 D_W^-1/2, D_W = diag(W), k1 = E[psi'] = 2 Phi(c) - 1, H_ij =
%   E[g(u_i) g(u_j)] for g = psi - id and the correlation rho_ij = W_ij /
%   sqrt(W_ii W_jj) of the u's (H_ii = 1 - 2 k1 + k2, k2 = E[psi^2]):
%   Stein's lemma gives the cross term, H the square. du is minus the lag
%   sums of the second term in LSQVCE.KERNEL.REDUNDANCYLAGS' convention
%   (lag 0, then twice each sub-diagonal sum), dt minus its trace against
%   the law, (1 - k2) n - sum_{i ~= j} H_ij rho_ij (W is a projector).
%   Subtracting them from the redundancy makes every lag -- the law, its
%   level and sigma0 -- consistent for ANY law, exactly in expectation for
%   Gaussian data. Huber clips ~18 % of a clean sample at c = 1.345; the
%   innovations correlate only through the design's projector, so H's
%   off-diagonal terms are small (the first-order form, H diagonal, is
%   within 2 se in the mirror) -- they are kept. h(rho) = E[g(u_i)
%   g(u_j)] is tabulated on 801 points of [-1, 1] from the clipped-normal
%   mean and interpolated (pchip). The arc is d single-axis series sharing
%   the temporal law; every axis is winsorised on its own innovations and
%   the deficits add.
%
%   INPUT
%     P      m x m   inverse temporal law (LSQVCE.KERNEL.LAWINVERSE)
%     E      m x d   residual per axis (the arc's rows, descaled)
%     X      1 x d   cell, X{k} m x n_k: the parameters of axis k estimated
%                    with this law (the arc's local design, descaled)
%     excl   m x d   logical, rows excluded from the data
%     c      1x1     Huber's tuning constant (> 0), in units of the scale
%     scale  1x1     the scale (> 0): the stream's MAD of w, which the
%                    standardised innovations share in law
%     nL     1x1     number of lags wanted, a COUNT (lags 0..nL-1), <= m
%
%   OUTPUT
%     D    m x d   the shift per row; 0 on a row excluded on every axis
%                    (under a white law also on every row within c)
%     du   nL x 1  the deficit of s, summed over the axes
%     dt   1x1     the deficit of the whole law's trace: a TRACE deficit
%                    (dimensionless), not a sampling interval
%
%   COST. O(m^3) once per arc (C and C^-1) and per axis (W and the dense
%   Z K Z'; the sweep factors the arc's law at the same order); h on the
%   m^2 correlations by interpolation.
%
%   EXAMPLE
%     Sig = toeplitz(0.9 .^ (0:127));  P = lsqvce.kernel.lawInverse(Sig);
%     e = chol(Sig, 'lower') * randn(128, 1);  e(50) = e(50) + 20;   % a blunder
%     [D, du] = lsqvce.kernel.winsorDeficit(P, e, {ones(128, 1)}, ...
%                                           false(128, 1), 1.345, 1, 128);
%
%   ACCURACY
%     One winsorised epoch of a white arc moves its u to +-c to 1e-12 and
%     v'Pv by psi^2 - u^2 to 1e-10 relative. After six blunders of 10
%     sigma on an AR(1) arc (phi 0.9, 256 epochs, offset and trend) every
%     |u| is within 1.38 c (median 1.03 c: the design's leverage moves the
%     clipped innovations a little) and every |w| within 1.42 c over 200
%     arcs of the mirror; the shift epoch by epoch on w left 9.9 .. 22 c
%     (testWinsorDeficitClipsARedArc: 20 arcs, both within 1.5 c). The
%     expected Omega of 3000 AR(1) arcs (phi 0.9) and white arcs equals
%     s - du within four Monte Carlo standard errors at lags 0..2
%     (test_precision testWinsorDeficitMakesEveryLagConsistent; the
%     mirror, dev/validation/wp182_winsor_mirror.py: within 1 se for white,
%     AR(1) phi 0.5 .. 0.98, an AR(2), and two axes with exclusions). h is
%     interpolated to ~1e-6 absolute (pchip on 801 points, mirrored against
%     direct quadrature). The projector is W = I - Q Q' from a column-
%     pivoted QR of the whitened, Jacobi-scaled design C X (rank cut at
%     sqrt(1e3 eps) of the largest pivot, the 1e3-eps cut on the normal
%     matrix): no R is formed, which C^-T R C^-1 would amplify by cond(C)^2
%     (8.3e-7 relative, measured). Locals in raw units (t in s of day) give
%     the equilibrated D to 1.8e-12 relative in the mirror
%     (testWinsorDeficitIsUnitFree).
%
%   ERRORS
%     lsqvce:winsorDeficit:badSize    E, X or excl do not match P
%     lsqvce:winsorDeficit:badTuning  c or scale is not a positive finite scalar
%
%   See also LSQVCE.KERNEL.TRUNCATIONDEFICIT, LSQVCE.KERNEL.WSNOOP,
%            LSQVCE.KERNEL.ROBUSTWEIGHTS, LSQVCE.KERNEL.REDUNDANCYLAGS
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-182 review round: the
%   winsorisation runs on the whitened residual (C e, P = C'C), whose
%   innovations are independent; the shift on Baarda's w did not clip a
%   red stream's blunders. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- WP-182 (numerics review of 7.5.0,
%   N-001).
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-014, A-015, D-014):
%   the call form names its argument groups; dt is a trace deficit; nL is a
%   count of lags. With assistance from Claude (Anthropic), model Claude Opus
%   5.5.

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
    ng = find(~gone);
    if isempty(ng), return, end
    Cu = chol(full(PD(ng, ng) + PD(ng, ng).') / 2);    % PD = Cu' Cu on the epochs that remain
    k1 = erf(c / sqrt(2));                                      % E[psi']
    k2 = k1 - 2 * c * nPdf(c) + 2 * c^2 * erfc(c / sqrt(2)) / 2;   % E[psi^2]
    [rhoGrid, hGrid] = hTable(c, k1, k2);           % cached per c: once per run, not per arc
    for k = 1:d
        part = find(excl(:, k) & ~gone);
        Xk = [full(sparse(part, 1:numel(part), 1, m, numel(part))), X{k}];
        Xk(gone, :) = 0;
        Xk = Xk(:, any(Xk ~= 0, 1));
        W = eye(numel(ng));                             % the projector of the whitened residual
        if ~isempty(Xk)
            Cx = Cu * full(Xk(ng, :));                  % the whitened design: W = I - Q Q'
            cs = vecnorm(Cx);  cs(cs == 0) = 1;         % Jacobi-scaled: the cut sees no units
            [Qf, Rq, ~] = qr(Cx ./ cs, 0);              % column-pivoted, economy
            rd = abs(diag(Rq));
            r = nnz(rd > sqrt(1e3 * eps) * max([rd; 0]));   % the 1e3-eps cut on the normal matrix
            W = W - Qf(:, 1:r) * Qf(:, 1:r).';
        end
        W = (W + W.') / 2;
        live = find(diag(W) > 1e3 * eps);
        if isempty(live), continue, end
        dW = sqrt(diag(W(live, live)));
        z = W * (Cu * E(ng, k));                                % W C e = C e for a residual
        u = z(live) ./ dW / scale;                              % in units of the scale
        delta = zeros(numel(ng), 1);
        delta(live) = (min(max(u, -c), c) - u) * scale ./ dW;   % to psi(u), one innovation at a time
        D(ng, k) = Cu \ delta;
        Z = zeros(m, numel(live));
        Z(ng, :) = Cu.' * (W(:, live) ./ dW.');                 % R C^-1 D_W^-1/2 = C' W D_W^-1/2
        rho = (W(live, live) ./ dW) ./ dW.';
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
