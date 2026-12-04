function G = varACV(Avar, Sigma, maxLag)
%LSQVCE.KERNEL.VARACV  Cross-autocovariance of a stationary VAR(p) process.
%
%   G = LSQVCE.KERNEL.VARACV(Avar, Sigma, maxLag)
%
%   For  z_t = sum_{k=1}^p A_k z_{t-k} + e_t,  C{e} = Sigma, returns
%   Gamma(j) = E[z_t z_{t-j}'] for j = 0..maxLag as a d x d x (maxLag+1)
%   array (A_k = Avar(:,:,k), the VAR coefficient matrices).
%
%   METHOD
%     Companion (state-space) form X_t = F X_{t-1} + G e_t; the stationary
%     state covariance solves the discrete Lyapunov equation
%         Gx = F Gx F' + Q
%     by vectorisation -- a (p*d)^2 linear solve, trivial for the d = 3,
%     p <= 6 cases this exists for. Gamma(0..p-1) are read off Gx; higher
%     lags follow the Yule-Walker recursion Gamma(j) = sum A_k Gamma(j-k).
%
%   VERIFIED (dev/validation/v6verify.py)
%     * Gamma(0) - sum A_k Gamma(k)' = Sigma and the recursion hold to 1e-11.
%     * Matches the empirical ACV of a 4e5-sample simulation to a few percent.
%
%   INPUT
%     Avar    d x d x p   the VAR coefficient matrices A_1..A_p
%                         (Avar(:,:,k) = A_k); p = 0 (d x d x 0) is white
%                         noise: Gamma(0) = Sigma, zero beyond
%     Sigma   d x d       innovation covariance (symmetric positive definite)
%     maxLag  scalar      the highest lag, not a count: the output has
%                         maxLag+1 lags, 0..maxLag
%
%   STATIONARITY IS CHECKED
%     The companion spectral radius must be < 1, or there is no stationary
%     covariance to compute.
%
%   OUTPUT
%     G  d x d x (maxLag+1)  Gamma(0..maxLag), the cross-autocovariance sequence
%
%   ACCURACY
%     Closed form: the Yule-Walker identities on the returned sequence.
%     Gamma(0) - sum A_k Gamma(k)' = Sigma to 1e-10 relative and Gamma(j) =
%     sum A_k Gamma(j-k) to 1e-10 of norm(Gamma(0)) for a VAR(2), d = 3
%     (test_parallel (testVarACVYuleWalker)); a VAR(0) returns Sigma and zero
%     lags exactly (test_signalCore (testCovModelTakesAVar1)). The Python
%     mirror dev/validation/v6verify.py holds both to 1e-11. WP-139.
%
%   EXAMPLE
%     A1 = [0.4 0.1; -0.2 0.5];  Sigma = [1 0.3; 0.3 0.73];   % VAR(1), d = 2
%     G = lsqvce.kernel.varACV(A1, Sigma, 5);   % Gamma(0..5), 2 x 2 x 6
%     norm(G(:,:,1) - A1*G(:,:,2).' - Sigma)    % ~ 1e-16: Yule-Walker at lag 0
%
%   ERRORS
%     lsqvce:varACV:badA           the coefficient array is not d x d x p
%     lsqvce:varACV:notStationary  the VAR process is not stationary, so no
%                                  stationary cross-ACV exists
%
%   See also LSQVCE.KERNEL.WHITTLE, LSQVCE.KERNEL.VARWHITEN, LSQVCE.KERNEL.ARMAACV
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-190 (readability review, internal renames A-015).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    narginchk(3,3);
    [d, d2, p] = size(Avar);
    if d ~= d2
        error('lsqvce:varACV:badA', 'Avar must be d x d x p (got %d x %d x %d).', d, d2, p);
    end
    validateattributes(Sigma, {'numeric'}, {'size',[d d]}, 'lsqvce.kernel.varACV', 'Sigma', 2);
    validateattributes(maxLag, {'numeric'}, {'scalar','integer','nonnegative'}, ...
                       'lsqvce.kernel.varACV', 'maxLag', 3);
    Sigma = (Sigma + Sigma.')/2;
    if p == 0                                   % VAR(0): white, no companion
        G = zeros(d, d, maxLag+1);  G(:,:,1) = Sigma;
        return
    end

    % ---- companion form -----------------------------------------------
    n = p*d;
    F = zeros(n);
    F(1:d, :) = reshape(Avar, d, n);
    if p > 1
        F(d+1:end, 1:end-d) = eye((p-1)*d);
    end

    rho = max(abs(eig(F)));
    if rho >= 1
        error('lsqvce:varACV:notStationary', ...
              ['The VAR is not stationary: companion spectral radius %.4f ' ...
               '>= 1. No stationary covariance exists.'], rho);
    end

    % ---- discrete Lyapunov by vectorisation ----------------------------
    Q = zeros(n);  Q(1:d, 1:d) = Sigma;
    Gx = reshape((eye(n^2) - kron(F, F)) \ Q(:), n, n);
    Gx = (Gx + Gx.')/2;

    % ---- read off lags 0..p-1, recurse beyond --------------------------
    G = zeros(d, d, maxLag+1);
    for j = 0:min(p-1, maxLag)
        G(:,:,j+1) = Gx(1:d, j*d + (1:d));
    end
    G(:,:,1) = (G(:,:,1) + G(:,:,1).')/2;
    for j = max(p,1):maxLag
        S = zeros(d);
        for k = 1:p
            S = S + Avar(:,:,k) * G(:,:,j-k+1);
        end
        G(:,:,j+1) = S;
    end
end
