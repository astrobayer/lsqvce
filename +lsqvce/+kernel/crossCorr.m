function c = crossCorr(w, d, opt)
%LSQVCE.KERNEL.CROSSCORR  Cross-axis / temporal correlation of the whitened residuals.
%
%   c = LSQVCE.KERNEL.CROSSCORR(w, d, 'Name', value, ...)
%
%   THE DIAGNOSTIC THAT TELLS YOU WHETHER YOUR SEPARABLE MODEL IS SAFE.
%
%   Under a CORRECT separable covariance the whitened residuals are white in
%   time AND across axes, so R(0) = I and R(tau>0) = 0. Departures from that
%   diagnose exactly WHICH part of the model is wrong -- and the four cases call
%   for four different fixes, which is why a single "is it white" test is not
%   enough.
%
%   INPUT
%     w    m x 1     the WHITENED residuals w = F*v (F the stream's whitener,
%                    F'*F = inv(C); res.sys(k).obs.w of LSQVCE.ENGINE.RESIDUALS),
%                    not Baarda's w nor a robust standardised residual.
%                    EPOCH-MAJOR: [x1 y1 z1 x2 y2 z2 ...]; whole epochs (m a
%                    multiple of d), at least two
%     d    scalar    number of axes (3 for a 3-D position)
%
%   OPTIONS
%     'MaxLag'  the HIGHEST lag in epochs, not a count (default 20; capped at
%               nEpoch - 2): R holds lags 0..MaxLag
%     'Alpha'   level of the band c.band (default 0.05 -> 1.96/sqrt(nEpoch -
%               tau)). The verdict flags a value above 3 x c.band at its lag,
%               so Alpha scales the threshold, but the verdict's false-alarm
%               rate is not Alpha
%     'Plot'    default false
%
%   OUTPUT
%     c.R        (MaxLag+1) x d x d   empirical cross-covariance R(tau)
%     c.Rcorr    (MaxLag+1) x d x d   the same as a correlation,
%                R(tau)_ij / sqrt(R(0)_ii R(0)_jj) -- what the verdict tests
%     c.band     (MaxLag+1) x 1  significance band per lag of c.Rcorr,
%                z(1 - alpha/2) / sqrt(nEpoch - tau): lag tau is a mean of
%                nEpoch - tau products
%     c.verdict  'ok' | 'cross-axis-zero-lag' | 'ar-order-low' | 'needs-var'
%     c.advice   what to do about it
%
%   READING THE VERDICT
%     'ok'
%         R(0) = I, R(tau>0) = 0. The separable model is adequate. Done.
%
%     'cross-axis-zero-lag'   R(0) has significant OFF-diagonals
%         The axes are correlated AT THE SAME EPOCH. Your per-epoch covariance
%         is wrong -- almost always because you supplied a diagonal sigma when
%         your kinematic PPP actually gives you the full 3x3 (the vertical is
%         2-3x worse than horizontal AND correlated with it). Fix D, not the
%         temporal model. This is the most common failure and the easiest fix.
%
%     'ar-order-low'          R(tau>0) has a nonzero DIAGONAL
%         Leftover TEMPORAL correlation within each axis. Raise the AR order
%         (or estimate the law: Estimate = "noise").
%
%     'needs-var'             R(tau>0) has significant OFF-diagonals
%         Genuine cross-axis TEMPORAL correlation: axis i at epoch k correlates
%         with axis j at epoch k-tau. Separability FAILS. You need a vector-AR
%         (VAR) model with matrix coefficients: fit it with LSQVCE.KERNEL.WHITTLE
%         and whiten with LSQVCE.KERNEL.VARWHITEN (the covariance model's 'var'
%         law). This test tells you empirically whether you need it, rather
%         than assuming either way.
%
%   RUN THIS BEFORE TRUSTING VCE OR OUTLIER DETECTION
%     Both assume the weighting is right. If R(0) is far from I, both are biased.
%
%   ACCURACY
%     c.R is a plain mean of lag products and c.Rcorr its normalisation by
%     the lag-0 standard deviations: no approximation of their own. The
%     verdict is statistical, its band z(1 - alpha/2)/sqrt(nEpoch - tau)
%     that of white residuals at lag tau (WP-185, review of 7.5.0 R-001: one
%     band z/sqrt(nEpoch) for every lag judged the long lags of a short
%     series on a few products -- white noise, d = 3, read non-ok in 52 % of
%     20-epoch series; per lag 0 of 200, test_vceMath
%     testCrossCorrWhiteShortSeriesIsOK). On series of 4000-6000 epochs white noise
%     reads 'ok' at sigma 1 and 2 and each of the three departures is named
%     (test_vceMath (testCrossCorrWhiteIsOK, testCrossCorrVerdictIsScaleFree,
%     testCrossCorrDetectsCrossAxis, testCrossCorrDetectsARTooLow,
%     testCrossCorrDetectsNeedsVAR)). WP-139.
%
%   EXAMPLE
%     res = acc.residuals(sol);
%     w   = vertcat(res.sys(1).obs.w);
%     c   = lsqvce.kernel.crossCorr(w, 3, 'Plot', true);
%
%     lsqvce.util.log.msg('%s: %s\n', c.verdict, c.advice);
%     disp(squeeze(c.Rcorr(1,:,:)))      % R(0) as a correlation -- ~ the identity
%
%   ERRORS
%     lsqvce:crossCorr:badLength   numel(w) is not a whole number of epochs
%                                  of d axes, or fewer than two epochs (WP-134:
%                                  a partial epoch was dropped silently, and
%                                  one epoch raised an unnamed index error)
%     lsqvce:crossCorr:shortSeries (warning) fewer than 10*MaxLag epochs:
%                                  the long-lag estimates are noisy
%
%   See also LSQVCE.ENGINE.RESIDUALS, LSQVCE.ENGINE.COVMODEL
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-185 (numerics review of 7.5.0,
%   R-001): the band is per lag, z/sqrt(nEpoch - tau); c.band is a column.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: the 2026-08-19 stamp that
%   sat between the example and the error list moved after See also. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-134: a partial epoch or fewer
%   than two epochs is refused by name (lsqvce:crossCorr:badLength). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-131: the verdict tests the
%   correlation (c.Rcorr) against the band, not the covariance -- it no longer
%   depends on the residuals' variance. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-10 (CEST, UTC+02:00), R7 WP-118 part 1 (R7-34): the
%   deleted SELECTARORDER references removed. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-39 stage (b) b2 (F-07):
%   typed `arguments` signature, canonical UpperCamelCase option names
%   (legacy casings keep matching -- MATLAB NV semantics; enum VALUES
%   case-sensitive lowercase). With assistance from Claude (Anthropic),
%   model Claude Fable 5.
%   Generated with assistance from Claude (Anthropic), model Claude
%   Opus 4.8.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+kernel (R4 decision R4-D1,
%   WP-64a): the KERNEL tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-003, A-015, D-006, E-019, E-025, E-027):
%   w is defined as the whitened residual F*v; options spelled MaxLag, Alpha,
%   Plot, MaxLag stated as the highest lag; the verdict's 3 x band margin is
%   stated; a VAR is fitted by WHITTLE and VARWHITEN, not 'not implemented';
%   shortSeries has its cause. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.

arguments
    w
    d
    opt.MaxLag (1,1) double {mustBeInteger, mustBePositive} = 20
    opt.Alpha (1,1) double {mustBePositive, mustBeLessThan(opt.Alpha,1)} = 0.05
    opt.Plot (1,1) logical = false
end

    narginchk(2,inf);

    % WP-39 stage (b) b2: typed `arguments` signature (canonical
    % UpperCamelCase; legacy casings keep matching -- MATLAB NV
    % semantics; enum VALUES case-sensitive lowercase).
    o = struct('maxLag', opt.MaxLag, 'alpha', opt.Alpha, 'plot', opt.Plot);

    validateattributes(w, {'double'}, {'vector','finite','nonempty'}, mfilename, 'w', 1);
    validateattributes(d, {'numeric'}, {'scalar','integer','positive'}, mfilename, 'd', 2);

    w  = w(:);
    d  = double(d);
    nE = floor(numel(w)/d);
    if mod(numel(w), d) ~= 0 || nE < 2
        error('lsqvce:crossCorr:badLength', ...
              ['w has %d values: %d whole epochs of %d axes are needed (rows epoch-major), ' ...
               'and at least two of them.'], numel(w), nE, d);
    end
    if nE < 10*o.maxLag
        lsqvce.util.log.warn('lsqvce:crossCorr:shortSeries', ...
            ['Only %d epochs for a max lag of %d. The cross-covariance estimates ' ...
             'will be noisy.'], nE, o.maxLag);
    end

    W = reshape(w(1:nE*d), d, nE).';           % nEpoch x d, epoch-major

    mx = min(o.maxLag, nE-2);
    R  = zeros(mx+1, d, d);
    for tau = 0:mx
        R(tau+1,:,:) = (W(1:nE-tau,:).' * W(1+tau:end,:)) / (nE - tau);
    end

    zcrit = norminvApprox(1 - o.alpha/2);
    band  = zcrit ./ sqrt(nE - (0:mx).');      % R-001: lag tau averages nE - tau products

    % WP-131: the band z/sqrt(nE) is that of a CORRELATION; the verdict tested
    % the covariance R, so its false-alarm rate and power scaled with the
    % residuals' variance (white noise at sigma 2 failed every time, a real
    % AR(1) leftover at sigma 0.5 was never seen; dev/validation/wp131_kernel_mirror.py).
    % The verdict reads Rn = R(tau)_ij / sqrt(R0_ii R0_jj); c.R stays the covariance.
    sd = sqrt(max(diag(reshape(R(1,:,:), d, d)), realmin));
    Rn = R ./ reshape(sd * sd.', [1 d d]);

    R0     = reshape(Rn(1,:,:), d, d);
    cross0 = max(max(abs(R0 - diag(diag(R0)))));

    diagT  = 0;  crossT = 0;  diagZ = 0;  crossZ = 0;   % Z: in units of the lag's band
    for t = 2:mx+1
        Rt     = reshape(Rn(t,:,:), d, d);
        dg = max(abs(diag(Rt)));  cr = max(max(abs(Rt - diag(diag(Rt)))));
        diagT  = max(diagT, dg);   diagZ  = max(diagZ, dg / band(t));
        crossT = max(crossT, cr);  crossZ = max(crossZ, cr / band(t));
    end

    % ---- verdict, in priority order --------------------------------------
    verdict = 'ok';
    advice  = 'the separable model is adequate';

    if cross0 > 3*band(1)
        verdict = 'cross-axis-zero-lag';
        advice  = ['the axes are correlated at the same epoch -- supply the ' ...
                   'full d x d per-epoch covariance instead of a diagonal sigma'];
    elseif crossZ > 3
        verdict = 'needs-var';
        advice  = ['genuine cross-axis temporal correlation -- separability ' ...
                   'fails, a vector-AR (VAR) model is required'];
    elseif diagZ > 3
        verdict = 'ar-order-low';
        advice  = 'leftover temporal correlation -- raise the AR order';
    end

    c = struct('R', R, 'Rcorr', Rn, 'band', band, 'verdict', verdict, 'advice', advice, ...
               'cross0', cross0, 'diagT', diagT, 'crossT', crossT, ...
               'nEpoch', nE, 'd', d);

    if ~strcmp(verdict, 'ok')
        wid = sprintf('lsqvce:crossCorr:%s', strrep(verdict,'-','_'));
        lsqvce.util.log.warn(wid, '%s', advice);
    end

    if o.plot
        figure('Name', sprintf('crossCorr: %s', verdict));
        for i = 1:d
            for j = 1:d
                subplot(d, d, (i-1)*d + j);
                stem(0:mx, squeeze(Rn(:,i,j)), '.'); hold on
                plot(0:mx, band, 'r--', 0:mx, -band, 'r--');
                grid on;  ylim([-1 1]*max(0.3, 1.2*max(abs(squeeze(Rn(:,i,j))))));
                title(sprintf('R_{%d%d}', i, j));
                if i == d, xlabel('lag [epochs]'); end
            end
        end
        sgtitle(sprintf('%s -- %s', verdict, advice));
    end
end

%==========================================================================
function z = norminvApprox(p)
%NORMINVAPPROX  Inverse normal CDF, no Statistics Toolbox needed.
    z = sqrt(2) * erfinv(2*p - 1);
end
