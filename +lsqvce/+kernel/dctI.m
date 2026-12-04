function [y, X] = dctI(x, opt)
%LSQVCE.KERNEL.DCTI  Type-I discrete cosine transform (covariance <-> PSD pairing).
%
%   y      = LSQVCE.KERNEL.DCTI(x)
%   y      = LSQVCE.KERNEL.DCTI(x, 'Name', value, ...)
%   [y, X] = LSQVCE.KERNEL.DCTI(...)
%
%   The discrete transform Ellmer (2018, eqs. 6.5.12-6.5.14) uses to pair the
%   discretised autocovariance function C^n_xx with the power spectral density
%   S^j_xx of a wide-sense-stationary noise process:  S = X C  and  C = X^-1 S.
%   For the ORTHONORMAL normalisation (the default) X is self-inverse (X^-1 = X),
%   so the same call inverts itself.
%
%   GRID AND SCALE OF THE SPECTRAL SIDE
%     Entry j (j = 0..N-1) of the spectral side belongs to the frequency
%         f_j = j / (2(N-1))  cycles per sample  =  j / (2(N-1) dt)  Hz,
%     dt the lag spacing of C: one-sided, from 0 to the Nyquist frequency
%     1/(2 dt) (cos(m n pi/(N-1)) = cos(2 pi f_m tau_n), tau_n = n dt). Its
%     SCALE is relative: y is not in unit^2/Hz as LSQVCE.KERNEL.PSD2ACV's S
%     is -- beyond a constant factor, the endpoint weights k (below) weight
%     C_0 and C_{N-1} differently from a trapezoid of the cosine integral.
%     Use y for the shape across bins (ratios), PSD2ACV for an absolute
%     autocovariance from a PSD.
%
%   THE MATRIX (Rao & Yip 1990; Ellmer eq. 6.5.12)
%     X_mn = sqrt(2/(N-1)) * k_m k_n cos( m n pi / (N-1) ),   m,n in [0,N),
%   with the endpoint weights k_i selected by 'Norm':
%     'ortho'  (default)  k_0 = k_{N-1} = 1/sqrt(2), else 1  -> X orthonormal,
%                         self-inverse (X X = I). Numerically sound; standard
%                         type-I DCT (== scipy dct type=1, norm='ortho').
%     'ellmer'            k_0 = 1/sqrt(2), else 1 (the thesis as literally
%                         written). NOT orthonormal but well-conditioned
%                         (cond ~ 1.5); inverse is via 'Inverse',true (uses X^-1).
%                         Use for bit-exact ITSG-Grace2016 reproduction. The two
%                         normalisations differ only in the Nyquist-bin scaling
%                         (a sqrt(2) factor on the highest-frequency amplitude).
%
%   INPUT
%     x    N x K double   K columns of length-N sequences to transform (each
%                         column independently). N >= 2. A row vector is treated
%                         as one column. For the covariance->PSD direction pass
%                         the autocovariance C^n_xx (n = 0..N-1) as x.
%
%   OPTIONS (Name/Value)
%     'Norm'     char     'ortho' (default) | 'ellmer'  (see above)
%     'Inverse'  logical  false (default) forward S = X C; true applies the
%                         inverse C = X^-1 S. For 'ortho' the inverse equals the
%                         forward (X is self-inverse) so this is a no-op flag
%                         there; for 'ellmer' it forms and applies X^-1.
%
%   OUTPUT
%     y    N x K double   the transform of each column of x (forward: entry j
%                         at f_j above, relative scale)
%     X    N x N double   the transform matrix actually applied (X for forward,
%                         X^-1 for inverse). Handy to reuse across many columns
%                         or to cache; forming it is O(N^2).
%
%   INVARIANTS (tested)
%     'ortho':  X = X.',  X*X = I  (self-inverse, symmetric)
%     round-trip: dctI(dctI(x)) = x for 'ortho'; and for 'ellmer'
%                 dctI(dctI(x,'Norm','ellmer'),'Norm','ellmer','Inverse',true)=x
%
%   EXAMPLE
%     C = [1.0 0.5 0.2 0.05 0.0].';        % an autocovariance sequence
%     S = lsqvce.kernel.dctI(C);                  % its type-I DCT (PSD shape, relative scale)
%     C2 = lsqvce.kernel.dctI(S);                 % ortho is self-inverse -> C2 == C
%     max(abs(C - C2))                     % ~ 1e-15
%
%   ACCURACY
%     'ortho': X = X' to 1e-12 and X X = I to 1e-10 at six N from 2 to 33,
%     the round trip to 1e-10 (test_ellmer (test_dctI_ortho_is_self_inverse,
%     test_dctI_ortho_round_trip)) and to 1e-12 at N = 64 (test_metamorphic
%     (testSpectralRoundTripIsTheIdentity)); 'ellmer' round-trips to 1e-10
%     at cond(X) < 5 (test_dctI_ellmer_norm_invertible). Convention: HANDOVER
%     6.1.4, the Ellmer (2018) row; the R2 Python mirror v10review.py (T5,
%     run by CI): 'ortho' X X = I to 3.2e-15 at N = 33 and 'ellmer' cond
%     1.478, round trip 2.9e-15 (atol 1e-12, rtol 0 since WP-140). WP-139.
%
%   ERRORS
%     lsqvce:dctI:tooShort          x has fewer than N = 2 rows
%
%   See also LSQVCE.KERNEL.PSD2ACV, LSQVCE.KERNEL.TOEPLITZCOFACTOR, LSQVCE.ENGINE.COVCOMPONENT
%
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: the mirror figures of the
%   accuracy statement are measured with rtol 0 (v10review T5 had bounded the
%   diagonal of X X = I at ~1e-5 only). With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-39 stage (c) c1 (F-07):
%   typed `arguments` signature, canonical UpperCamelCase option names
%   (legacy casings keep matching -- MATLAB NV semantics; enum VALUES
%   case-sensitive lowercase). With assistance from Claude (Anthropic),
%   model Claude Fable 5.
%   Created 2026-07-18 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
%   model Claude Opus 4.8.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+kernel (R4 decision R4-D1,
%   WP-64a): the KERNEL tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, E-005):
%   the spectral side's grid f_j = j/(2(N-1)) cycles per sample is stated, and
%   that its scale is relative, not PSD2ACV's unit^2/Hz. With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.

    % WP-39 stage (c) c1: typed `arguments` signature (canonical
    % UpperCamelCase; legacy casings keep matching -- MATLAB NV
    % semantics; enum VALUES case-sensitive lowercase).
arguments
    x
    opt.Norm (1,1) string {mustBeMember(opt.Norm, ["ortho","ellmer"])} = "ortho"
    opt.Inverse (1,1) logical = false
end

    o = struct('Norm', char(opt.Norm), 'Inverse', logical(opt.Inverse));
    inv = logical(o.Inverse);

    wasRow = isrow(x);
    if wasRow, x = x(:); end
    N = size(x, 1);
    if N < 2
        error('lsqvce:dctI:tooShort', ...
              'The transform needs at least N = 2 samples (got %d).', N);
    end

    X = dctIMatrix(N, o.Norm);
    if inv
        if strcmpi(o.Norm, 'ortho')
            A = X;                       % orthonormal: X^-1 = X
        else
            A = invWellCond(X);          % ellmer: explicit inverse
        end
    else
        A = X;
    end

    y = A * x;
    if wasRow, y = y.'; end
    if nargout > 1, X = A; end
end

%==========================================================================
function X = dctIMatrix(N, nrm)
%DCTIMATRIX  The N x N type-I DCT matrix with the chosen endpoint weighting.
    m = (0:N-1).';
    n = (0:N-1);
    k = ones(N, 1);
    k(1) = 1/sqrt(2);                    % index 0
    if strcmpi(nrm, 'ortho')
        k(N) = 1/sqrt(2);               % index N-1 too -> orthonormal
    end
    X = sqrt(2/(N-1)) * (k * k.') .* cos(m * n * pi / (N-1));
    X = (X + X.')/2;                     % enforce exact symmetry (rounding)
end

%==========================================================================
function Xi = invWellCond(X)
%INVWELLCOND  Inverse of the (non-orthonormal but well-conditioned) ellmer X.
%   X is cond ~ 1.5, so a direct solve is safe; use \ against the identity.
    Xi = X \ eye(size(X, 1));
end
