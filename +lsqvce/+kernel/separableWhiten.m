function [Aw, Bw, lw] = separableWhiten(a, s, r, sigEpoch, d, A, B, l, isFirstBatch)
%LSQVCE.KERNEL.SEPARABLEWHITEN  Whiten multi-axis observations with a separable covariance.
%
%   [Aw,Bw,lw] = LSQVCE.KERNEL.SEPARABLEWHITEN(a, s, r, sigEpoch, d, A, B, l, isFirstBatch)
%     argument groups: the temporal law (a, s, r) | the epoch scaling
%     (sigEpoch, d) | the data (A, B, l) | the batch state (isFirstBatch)
%
%   THE MODEL
%       C = D * (R_t kron I_d) * D'
%
%   D        per-epoch scaling, block diagonal: the sigmas (diagonal), or the
%            lower Cholesky factor of a full d x d covariance per epoch
%   R_t      temporal correlation, the SAME for every axis
%   kron I_d NO cross-axis correlation
%
%   This is the realistic case for 3-D kinematic positions: you have an epochwise
%   covariance from the PPP solution, and a PSD describing the temporal colour.
%
%   THE WHITENER FACTORISES
%       W = (F_t kron I_d) * D^-1
%
%   so the operation is:
%     1. DE-SCALE each epoch by its Cholesky factor  (D^-1)
%     2. FILTER each axis independently down epochs  (F_t, the scalar AR filter)
%
%   ORDER MATTERS: de-scale FIRST, then filter. The reverse is wrong unless the
%   per-epoch sigma is constant.
%
%   COST
%     O(nEpoch*d^3) for the de-scale + O(m*p) for the filter. Multi-axis is
%     therefore NO MORE EXPENSIVE per row than the scalar case -- the d^3 term is
%     trivial (27 flops per epoch for d = 3). That is the payoff of separability.
%
%   ROW ORDERING -- EPOCH-MAJOR, NOT AXIS-MAJOR
%       [x1 y1 z1 x2 y2 z2 ...]     correct
%       [x1 x2 ... y1 y2 ... ]      WRONG
%   The block-Toeplitz structure is contiguous only in epoch-major order, and the
%   filter reshape below depends on it. m must be a whole multiple of d, and a
%   batch must never split an epoch (LSQVCE.ENGINE.BLOCKACCUMULATOR rounds BatchSize down to a
%   multiple of d).
%
%   USE THE FULL d x d IF YOU HAVE IT
%     A kinematic PPP solution gives you a full 3x3 per-epoch covariance: the
%     vertical is 2-3x worse than horizontal AND correlated with it. Passing only
%     a diagonal sigma throws that away and mis-weights everything. The diagonal
%     form is supported, but it is the special case, not the default you should
%     want. LSQVCE.KERNEL.CROSSCORR will tell you if you got this wrong: it reports
%     'cross-axis-zero-lag'.
%
%   WHEN SEPARABILITY FAILS
%     If the axes are cross-correlated IN TIME (axis i at epoch k with axis j at
%     epoch k-tau), this model is wrong and you need a vector-AR. LSQVCE.KERNEL.CROSSCORR
%     detects that case and reports 'needs-var'. Do not assume; test.
%
%   EXAMPLE
%     % 3-D positions, 5 s sampling, full per-epoch covariance from PPP
%     d   = 3;
%     Cep = ppp.covariance;                     % nEpoch x 3 x 3
%     [a, s2] = lsqvce.kernel.levinsonDurbin(lsqvce.kernel.psd2acv(f, S, dt, p+1), p);
%     r   = lsqvce.kernel.psd2acv(f, S, dt, max(p,2));
%
%     [Aw,Bw,lw] = lsqvce.kernel.separableWhiten(a, sqrt(s2), r, Cep, d, A, B, l, true);
%
%   INPUT
%     a            1x(p+1) double  temporal AR polynomial [1 a1 ... ap], shared
%                                  by all axes
%     s            1x1     double  innovation std of the temporal law
%     r            L-vector double temporal ACV for the stationary startup,
%                                  L >= p, already scaled by s^2
%     sigEpoch     nEp x d | nEp x d x d  the per-epoch scaling D, in one of
%                                  two units by its SHAPE: nEp x d holds
%                                  STANDARD DEVIATIONS [unit], a sigma per
%                                  axis (D = diag of them); nEp x d x d holds
%                                  COVARIANCES [unit^2], a full one per epoch
%                                  (D = its lower Cholesky factor)
%     d            1x1     double  axes per epoch
%     A            m x nc  double  common design rows (EPOCH-MAJOR)
%     B            m x nl  double  local design rows  (may be [] or sparse; sparse in, sparse out)
%     l            m x 1   double  observations
%     isFirstBatch 1x1     logical true for the arc's first batch: apply the
%                                  stationary startup
%
%   OUTPUT
%     Aw, Bw, lw   the same arrays, whitened: solving with them is equivalent
%                  to a GLS solve against C = D (R_t kron I_d) D'
%
%   ACCURACY
%     Reference: the dense decorrelation (LSQVCE.KERNEL.DECORRFACTOR) of the
%     full covariance C = D (R_t kron I_d) D'. A'A, A'l and B'B agree to 1e-8
%     relative for a diagonal D (test_vceMath
%     (testSeparableWhitenEqualsDenseCholesky)), A'A to 1e-8 for a full 3 x 3
%     per-epoch covariance (testSeparableWithFullEpochCovariance); sparse
%     blocks reproduce the dense-input result to 1e-12 of its largest entry
%     (testKernelWhitenersAcceptSparseBlocks). WP-139.
%
%   ERRORS
%     lsqvce:separable:notWholeEpochs  m is not a multiple of d, i.e. the
%                  batch does not contain whole epochs. Rows MUST be epoch-major
%                  and the arc must set nAxis = d.
%     lsqvce:separable:badSigma        s is not finite and positive, or a
%                  diagonal sigEpoch holds a value that is not
%     lsqvce:separable:badSigmaShape   sigEpoch is neither nEp x d nor
%                  nEp x d x d
%     lsqvce:separable:sigmaLength     sigEpoch's epoch count is not m/d
%     lsqvce:separable:epochNotPD      a full per-epoch covariance is not
%                  positive definite
%     lsqvce:separable:acvTooShort     r has fewer than min(p, nEpoch) lags
%                  for the stationary startup
%     lsqvce:separable:startupNotPD    (warning) toeplitz of the startup lags
%                  is not positive definite: the zero-state filter is kept
%
%   See also LSQVCE.KERNEL.CROSSCORR, LSQVCE.KERNEL.ARMAWHITEN, LSQVCE.ENGINE.COVMODEL
%
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: one input block: there were
%   two, and the first one's details now sit in the second. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Generated with assistance from Claude (Anthropic), model Claude
%   Opus 4.8.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+kernel (R4 decision R4-D1,
%   WP-64a): the KERNEL tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%
%   Sparse blocks: 2026-10-12 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- WP-123.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, D-014, E-025, E-027, E-028):
%   the call form names its argument groups; the model is D (R_t kron I_d) D';
%   sigEpoch's two shapes say their units (std or covariance); every id has its
%   plain cause under ERRORS. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.

    narginchk(9,9);
    % WP-123: sparse blocks (makeLoader allows a sparse B) run the dense
    % whitener on their non-zero columns -- N-D reshape and filter refuse
    % sparse input. The dense path below is unchanged.
    if issparse(A) || issparse(B) || issparse(l)
        dense = @(A, B, l) lsqvce.kernel.separableWhiten(a, s, r, sigEpoch, d, A, B, l, isFirstBatch);
        [Aw, Bw, lw] = activeColumns(dense, A, B, l);
        return
    end

    a = a(:).';
    r = r(:);
    p = numel(a) - 1;
    m = size(l,1);
    d = double(d);

    if mod(m, d) ~= 0
        error('lsqvce:separable:notWholeEpochs', ...
            ['The block has %d rows, which is not a multiple of d = %d. Rows must ' ...
             'be epoch-major and a batch must not split an epoch.'], m, d);
    end
    nE = m / d;

    if s <= 0 || ~isfinite(s)
        error('lsqvce:separable:badSigma', 'Innovation std s = %g must be positive.', s);
    end

    % ---- 1. de-scale each epoch -------------------------------------------
    Ad = descale(A, sigEpoch, nE, d);
    Bd = descale(B, sigEpoch, nE, d);
    ld = descale(l, sigEpoch, nE, d);

    % ---- 2. filter each axis independently, down epochs -------------------
    Aw = tfilt(Ad, a, s, r, nE, d, p, isFirstBatch);
    Bw = tfilt(Bd, a, s, r, nE, d, p, isFirstBatch);
    lw = tfilt(ld, a, s, r, nE, d, p, isFirstBatch);
end

%==========================================================================
function X = descale(X, sigEpoch, nE, d)
%DESCALE  Apply D^-1: divide each epoch by its (Cholesky of the) covariance.
    if isempty(X), return, end
    nCol = size(X,2);

    if ismatrix(sigEpoch) && size(sigEpoch,2) == d
        % --- diagonal case: sigEpoch is nEpoch x d -------------------------
        if size(sigEpoch,1) ~= nE
            error('lsqvce:separable:sigmaLength', ...
                  'sigEpoch has %d epochs but the block has %d.', ...
                  size(sigEpoch,1), nE);
        end
        sc = reshape(sigEpoch.', nE*d, 1);         % epoch-major
        if any(sc <= 0) || any(~isfinite(sc))
            error('lsqvce:separable:badSigma', 'sigEpoch must be finite and positive.');
        end
        X = X ./ sc;

    elseif ndims(sigEpoch) == 3 && size(sigEpoch,2) == d && size(sigEpoch,3) == d
        % --- full d x d per epoch ------------------------------------------
        if size(sigEpoch,1) ~= nE
            error('lsqvce:separable:sigmaLength', ...
                  'sigEpoch has %d epochs but the block has %d.', ...
                  size(sigEpoch,1), nE);
        end
        Xr = reshape(X, d, nE, nCol);              % axis, epoch, col
        for k = 1:nE
            Ck = squeeze(sigEpoch(k,:,:));
            Ck = (Ck + Ck.')/2;
            [Lk, fail] = chol(Ck, 'lower');
            if fail > 0
                error('lsqvce:separable:epochNotPD', ...
                    ['The %d x %d covariance of epoch %d is not positive ' ...
                     'definite.'], d, d, k);
            end
            Xr(:,k,:) = Lk \ squeeze(Xr(:,k,:));
        end
        X = reshape(Xr, nE*d, nCol);

    else
        error('lsqvce:separable:badSigmaShape', ...
            ['sigEpoch must be nEpoch x %d (diagonal) or nEpoch x %d x %d ' ...
             '(full per-epoch covariance).'], d, d, d);
    end
end

%==========================================================================
function Y = tfilt(X, a, s, r, nE, d, p, isFirstBatch)
%TFILT  Apply the scalar temporal filter independently down each axis.
%   Rows are epoch-major (row = (epoch-1)*d + axis). To filter each axis (and
%   each design column) independently DOWN epochs, we must put epochs on
%   dimension 1 with every (axis,col) pair as its own column. A plain
%   reshape(X, d*nCol, nE).' interleaves columns for nCol > 1 -- it groups the
%   first d*nCol linear elements, which spans only ONE epoch's worth of the
%   first few columns, so consecutive "rows" of the reshape mix design columns
%   and the filter convolves across the wrong series. Reshape to
%   (d, nEpoch, nCol) then permute epochs to the front instead.
    if isempty(X), Y = X; return, end
    nCol = size(X,2);

    Xr = reshape(X, d, nE, nCol);                  % axis, epoch, col
    Xr = permute(Xr, [2 1 3]);                      % epoch, axis, col
    Xr = reshape(Xr, nE, d*nCol);                   % nEpoch x (d*nCol), one series/col
    Yr = filter(a, 1, Xr, [], 1) / s;

    if p > 0 && isFirstBatch
        nS = min(p, nE);
        if numel(r) < nS
            error('lsqvce:separable:acvTooShort', ...
                  'The autocovariance has %d lags but the startup needs %d.', ...
                  numel(r), nS);
        end
        G = toeplitz(r(1:nS));
        [Lc, fail] = chol(G, 'lower');
        if fail == 0
            Wp = Lc \ eye(nS);
            Yr(1:nS,:) = Wp * Xr(1:nS,:);
        else
            lsqvce.util.log.warn('lsqvce:separable:startupNotPD', ...
                'The stationary startup block is not PD; keeping the transient.');
        end
    end

    Yr = reshape(Yr, nE, d, nCol);                  % epoch, axis, col
    Yr = permute(Yr, [2 1 3]);                      % axis, epoch, col
    Y  = reshape(Yr, nE*d, nCol);                   % back to epoch-major rows
end
