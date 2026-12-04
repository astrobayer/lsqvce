function [Wp, ok] = startupWhitener(r, nS)
%STARTUPWHITENER  The exact stationary startup whitener chol(toeplitz(r(1:nS)), 'lower')^-1.
%   [Wp, ok] = startupWhitener(r, nS) factors the nS x nS Toeplitz matrix of the
%   leading nS autocovariance lags and returns the inverse of its lower Cholesky
%   factor, which whitens the first nS rows of a stationary series exactly. The
%   caller checks numel(r) >= nS and raises its own warning when ok is false.
%   Shared by LSQVCE.KERNEL.ARMAWHITEN and LSQVCE.KERNEL.SEPARABLEWHITEN (one
%   implementation of the stationary startup).
%   INPUT
%     r   L-vector double  autocovariance r(0), r(1), ... (L >= nS)
%     nS  1x1 double       size of the startup block
%   OUTPUT
%     Wp  nS x nS double   Lc \ eye(nS), Lc = chol(toeplitz(r(1:nS)), 'lower');
%                          [] when ok is false
%     ok  1x1 logical      true when toeplitz(r(1:nS)) is positive definite
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude (Anthropic), model Claude
%   Opus 5.5 -- WP-191 (readability review C-009).
    G = toeplitz(r(1:nS));
    [Lc, fail] = chol(G, 'lower');
    ok = fail == 0;
    if ok
        Wp = Lc \ eye(nS);
    else
        Wp = [];
    end
end
