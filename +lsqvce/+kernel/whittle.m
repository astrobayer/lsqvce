function [A, Sigma, info] = whittle(G, p)
%LSQVCE.KERNEL.WHITTLE  Multichannel Levinson-Durbin: cross-ACV -> VAR(p).
%
%   [A, Sigma] = LSQVCE.KERNEL.WHITTLE(G, p)
%
%   Fits  z_t = sum_{k=1}^p A_k z_{t-k} + e_t,  C{e} = Sigma  to the given
%   cross-autocovariance sequence by the Whittle recursion -- the exact
%   multichannel generalisation of LSQVCE.KERNEL.LEVINSONDURBIN. On the EXACT ACV of a
%   VAR(p) it returns the generating coefficients to ~1e-9, and fitting a
%   higher order makes the extra matrices vanish (dev/validation/v6verify.py
%   tests 3-4) -- the same order-sufficiency signature as the scalar
%   Levinson-Durbin recursion.
%
%   INPUT
%     G   d x d x (>= p+1)   Gamma(0..), Gamma(j) = E[z_t z_{t-j}']
%     p   scalar             VAR order
%
%   OUTPUT
%     A       d x d x p      forward coefficient matrices
%     Sigma   d x d          forward innovation covariance
%     info    struct         .Sigmab backward innovation covariance
%                            .trace  trace(Sigma) per order 0..p (the
%                                    multichannel analogue of the scalar
%                                    prediction-variance curve)
%
%   ASYMMETRY IS REAL
%     Unlike the scalar case, Gamma(j)' ~= Gamma(j) in general, so forward
%     and backward coefficient sets differ and BOTH are carried through the
%     recursion. Feeding a symmetrised ACV of a genuinely cross-correlated
%     process silently destroys the lead/lag information -- exactly the part
%     that made a VAR necessary.
%
%   ACCURACY
%     Reference: the generating VAR. On the exact cross-ACV of a VAR(2),
%     d = 3 (LSQVCE.KERNEL.VARACV) the A_k come back to 1e-8 of norm(A_1) and
%     Sigma to 1e-9 relative, and an order-4 fit leaves norm(A_3) + norm(A_4)
%     below 1e-7 of norm(A_1) (test_parallel (testWhittleRecoversGenerator)).
%     The Python mirror dev/validation/v6verify.py (tests 3-4) asserts 1e-9
%     on A, 1e-10 on Sigma and 1e-8 on the extra matrices. WP-139.
%
%   EXAMPLE
%     A1 = [0.4 0.1; -0.2 0.5];  Sigma = [1 0.3; 0.3 0.73];   % VAR(1), d = 2
%     G = lsqvce.kernel.varACV(A1, Sigma, 4);   % its exact cross-ACV
%     [Ah, Sh] = lsqvce.kernel.whittle(G, 1);
%     norm(Ah - A1), norm(Sh - Sigma)           % ~ 1e-15: the generator comes back
%
%   ERRORS
%     lsqvce:whittle:badG    the cross-ACV G is not d x d x (>= p+1)
%     lsqvce:whittle:notPD   the fitted innovation covariance is not positive
%                            definite
%
%   See also LSQVCE.KERNEL.VARACV, LSQVCE.KERNEL.VARWHITEN, LSQVCE.KERNEL.LEVINSONDURBIN
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-189 (readability review E-022): the EXAMPLE runs as
%   written (a gate test runs it). With assistance from Claude (Anthropic), model Claude Opus 5.5.

    narginchk(2,2);
    d = size(G,1);
    if size(G,2) ~= d || size(G,3) < p+1
        error('lsqvce:whittle:badG', ...
              'G must be d x d x (>= p+1); got %d x %d x %d for p = %d.', ...
              size(G,1), size(G,2), size(G,3), p);
    end

    A  = zeros(d, d, 0);
    B  = zeros(d, d, 0);
    Sf = (G(:,:,1) + G(:,:,1).')/2;
    Sb = Sf;
    tr = zeros(1, p+1);  tr(1) = trace(Sf);

    for n = 0:p-1
        D = G(:,:,n+2);
        for k = 1:n
            D = D - A(:,:,k) * G(:,:,n-k+2);
        end
        Kf = D / Sb;                       % D * inv(Sb)
        Kb = D.' / Sf;

        SfOld = Sf;
        An = zeros(d, d, n+1);  Bn = zeros(d, d, n+1);
        An(:,:,n+1) = Kf;       Bn(:,:,n+1) = Kb;
        for k = 1:n
            An(:,:,k) = A(:,:,k) - Kf * B(:,:,n-k+1);
            Bn(:,:,k) = B(:,:,k) - Kb * A(:,:,n-k+1);
        end
        Sf = Sf - Kf * Sb    * Kf.';
        Sb = Sb - Kb * SfOld * Kb.';
        Sf = (Sf + Sf.')/2;  Sb = (Sb + Sb.')/2;
        A = An;  B = Bn;
        tr(n+2) = trace(Sf);

        [~, cf] = chol(Sf);
        if any(~isfinite(Sf(:))) || cf > 0
            error('lsqvce:whittle:notPD', ...
                ['The forward innovation covariance lost positive ' ...
                 'definiteness at order %d. The ACV sequence is not a valid ' ...
                 'covariance (estimation noise, or the biased/unbiased ' ...
                 'normalisation was mixed).'], n+1);
        end
    end

    Sigma = Sf;
    if nargout > 2
        info = struct('Sigmab', Sb, 'trace', tr);
    end
end
