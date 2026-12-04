function [du, dt] = truncationDeficit(P, X, excl, del, tauBar, nL)
%LSQVCE.KERNEL.TRUNCATIONDEFICIT  The redundancy a robust sample loses to its truncation, lag by lag.
%
%   [du, dt] = LSQVCE.KERNEL.TRUNCATIONDEFICIT(P, X, excl, del, tauBar, nL)
%     argument groups: the law (P) | the arc's designs and masks (X, excl,
%     del) | the truncation (tauBar) | the lag count (nL)
%
%   The robust noise estimator deletes the epochs it rejects, and the epochs
%   it KEEPS are a Gaussian sample truncated at the rejection point in their
%   own w direction (LSQVCE.KERNEL.WSNOOP). For a kept epoch j that direction
%   is R e_j / sqrt(R_jj), so the expected outer product of etilde = P e (what
%   the per-lag Omega reads) loses
%       (1 - tau) R D^-1 R,     D = diag(R) over the kept epochs,
%   where R = P_k - P_k X (X' P_k X)^+ X' P_k is the residual matrix of one
%   axis (REDUNDANCYLAGS' Rbar), P_k the law's inverse P with the deleted and
%   excluded epochs eliminated, and T = inv(P) is the temporal law itself.
%   and the estimator's expectation of Omega_n is s_n - du_n instead of s_n.
%   This returns du in LSQVCE.KERNEL.REDUNDANCYLAGS' convention for s (lag 0,
%   then twice each sub-diagonal sum) and dt, the deficit of the whole law's
%   Helmert pair, trace(R D^-1 R T) = the kept count (R T R = R for this R).
%   Subtracting them from the redundancy makes every lag -- the law's shape,
%   its level and sigma0 -- consistent to first order in the rejection rate
%   for any law at a rejection point k >= 3 (WP-156, design F; the claim
%   restricted by WP-184: on AR(1) phi 0.9 the level read +1.1 % at k = 2.5
%   and +4.2 % at k = 2 -- the first-order term no longer suffices there,
%   and the joint estimator warns, lsqvce:adjustVCEjoint:tightRejection;
%   IGG3's and bisquare's defaults are 3 and 4.685): a uniform division by tau is exact for the
%   total only, and over-corrected a red stream's marginal variance by up to
%   1 / tau - 1 = 2.7 % (HANDOVER 12.91). The arc is d single-axis series
%   sharing the temporal law (the separable model); du and dt are summed
%   over the axes.
%
%   INPUT
%     P       m x m   inverse temporal law (LSQVCE.KERNEL.LAWINVERSE)
%     X       1 x d   cell, X{k} m x n_k: the parameters of axis k estimated
%                     with this law (the arc's local design, descaled)
%     excl    m x d   logical, rows excluded from the data
%     del     m x 1   logical, the epochs the robust pass rejected (deleted)
%     tauBar  1x1     1 - tau, tau the truncation factor of one axis at the
%                     rejection point (0: no deficit)
%     nL      1x1     number of lags wanted, a COUNT (lags 0..nL-1), <= m
%
%   OUTPUT
%     du   nL x 1  the deficit of s, summed over the axes
%     dt   1x1     the deficit of the whole law's trace, tauBar x kept rows:
%                    a TRACE deficit (a count of rows), not a sampling
%                    interval
%
%   COST. O(m^2) to form R per axis and O(m^2 log m) for the lag sums (one
%   FFT per column, in blocks of 512 columns).
%
%   EXAMPLE
%     Sig = toeplitz(0.9 .^ (0:127));  P = lsqvce.kernel.lawInverse(Sig);
%     du = lsqvce.kernel.truncationDeficit(P, {ones(128, 1)}, false(128, 1), ...
%                                          false(128, 1), 1 - 0.9733, 128);
%
%   ACCURACY
%     Exact linear algebra on P: du equals the lag sums of the dense (1 -
%     tau) R D^-1 R to 1e-12 and dt the kept count to 1e-10 (test_precision
%     (testTruncationDeficitMatchesDenseForm)); with it the per-lag Omega of
%     4000 snooped AR(1) arcs, phi 0.9, matches s - du at lags 0 and 1 within
%     four Monte Carlo standard errors, where tau s misses lag 1 by 3 %
%     (testDeficitMakesEveryLagConsistent). In the full loop (20 seeds,
%     paired against Robust "none"): a red stream's variance -0.10 % at phi
%     0.9 where the uniform division read +2.4 % (HANDOVER 12.91). Invariant
%     to the design's units to 1e-8 (WP-184; was 3.8e-5 with locals in
%     seconds of day: testWSnoopAndTheDeficitAreUnitFree).
%
%   ERRORS
%     lsqvce:truncationDeficit:badSize   X, excl or del do not match P
%
%   See also LSQVCE.KERNEL.WSNOOP, LSQVCE.KERNEL.LAWINVERSE,
%            LSQVCE.KERNEL.REDUNDANCYLAGS
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-184 (numerics review of 7.5.0,
%   N-007, N-008): Z' P Z Jacobi-scaled before its eigenvalue cut (unit-free);
%   the consistency claim restricted to a rejection point >= 3. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Created 2026-10-18 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- WP-156 round 2, design F.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-014, A-015, D-014, E-027):
%   the call form names its argument groups; R and T are defined; dt is a trace
%   deficit; nL is a count of lags. With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.

    m = size(P, 1);
    d = size(excl, 2);
    if ~isequal(size(P), [m m]) || size(excl, 1) ~= m || numel(del) ~= m || numel(X) ~= d
        error('lsqvce:truncationDeficit:badSize', ...
              'P must be square and excl / del / X match its %d rows (got excl %d x %d, del %d, %d designs).', ...
              m, size(excl, 1), d, numel(del), numel(X));
    end
    du = zeros(nL, 1);  dt = 0;
    if tauBar == 0, return, end
    excl = logical(excl);  del = logical(del(:));
    gone = all(excl, 2) | del;
    PD = P;
    for j = find(gone).'
        pj = PD(:, j);
        if pj(j) > 0, PD = PD - (pj * pj.') / pj(j); end
        PD(:, j) = 0;  PD(j, :) = 0;
    end
    for k = 1:d
        part = find(excl(:, k) & ~gone);
        Xk = [full(sparse(part, 1:numel(part), 1, m, numel(part))), X{k}];
        Xk(gone, :) = 0;
        Xk = Xk(:, any(Xk ~= 0, 1));
        R = PD;
        if ~isempty(Xk)
            G = PD * Xk;
            N = (Xk.' * G + G.' * Xk) / 2;
            % WP-184 (N-007): Jacobi-scaled before the eigenvalue cut, as in
            % wSnoop -- unscaled, du moved 3.8e-5 between a design in seconds
            % of day and its equilibrated twin
            dn = diag(N);  dc = ones(numel(dn), 1);  ok = dn > 0;  dc(ok) = 1 ./ sqrt(dn(ok));
            Ns = N .* dc .* dc.';
            [U, S] = eig((Ns + Ns.') / 2);
            s = diag(S);
            keep = s > 1e3 * eps * max([s; 0]);
            T = (G .* dc.') * (U(:, keep) ./ sqrt(s(keep)).');
            R = R - T * T.';
        end
        kept = find(~gone & ~excl(:, k) & diag(R) > 0);
        u = zeros(nL, 1);
        sq = sqrt(diag(R));
        for c0 = 1:512:numel(kept)
            cc = kept(c0:min(c0 + 511, numel(kept)));
            u = u + columnLagSums(R(:, cc) ./ sq(cc).', nL);
        end
        du = du + tauBar * [u(1); 2 * u(2:end)];
        dt = dt + tauBar * numel(kept);
    end
end
