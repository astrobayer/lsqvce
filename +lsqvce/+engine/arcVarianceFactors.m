function out = arcVarianceFactors(Q, T, sigma2, opt)
%LSQVCE.ENGINE.ARCVARIANCEFACTORS  Relative per-arc variance factors within a group.
%
%   out = LSQVCE.ENGINE.ARCVARIANCEFACTORS(Q, T, sigma2)
%   out = LSQVCE.ENGINE.ARCVARIANCEFACTORS(Q, T, sigma2, 'Name', value, ...)
%
%   Estimates Ellmer's (2018) arc-wise variance factors: the RELATIVE weight of
%   each short arc with respect to the other arcs of the SAME observation type
%   (eqs. 6.5.27-6.5.30). Where the PSD amplitudes are found by estimating one
%   frequency across all arcs, the arc factors are the mirror image -- the
%   CUMULATIVE amplitude over all frequencies for one arc:
%
%       alpha2_m = sum_i Q(i, m) / sum_i T(i, m)                      (6.5.27)
%       gamma2_m = alpha2_m * sigma2_m                                (6.5.28)
%       gammaBar = mean over arcs of gamma_m                          (6.5.29)
%       sigma2hat_m = gamma2_m / gammaBar^2                           (6.5.30)
%
%   WHY THE gamma DETOUR (eq. 6.5.28 discussion) -- do not "simplify" this
%     The estimate is NOT simply sigma2hat_m = alpha2_m * sigma2_m. The overall
%     magnitude of the covariance matrix has ALREADY been adjusted by the
%     per-frequency PSD amplitudes (LSQVCE.ENGINE.PSDVCE), so taking alpha2_m * sigma2_m
%     directly would count the same variance component TWICE. The intermediate
%     gamma2_m is therefore normalised by the mean over arcs, leaving the arc
%     factors carrying only the RELATIVE arc-to-arc weighting while the
%     covariance function carries the absolute magnitude and structure.
%
%   THE MEAN: ROBUST BY DEFAULT
%     'robust' (default, what GROOPS does, eq. 6.5.57): the mean of the CENTRAL
%       HALF of the sorted gamma_m,  gammaBar = (2/M) * sum_{m=M/4}^{3M/4} gamma_m,
%       ignoring outliers at either tail. Recommended: a handful of bad arcs
%       (attitude-hold periods, manoeuvres) otherwise drag the normalisation.
%     'plain' (eq. 6.5.29): the arithmetic mean of all gamma_m. This is the only
%       variant for which mean(gamma_m/gammaBar) == 1 EXACTLY, i.e. the mean of
%       the arc factors sqrt(sigma2hat_m) is exactly 1. The robust variant gives
%       up that exact property in exchange for outlier resistance -- with planted
%       outliers the plain mean was 1.69 against a robust 1.24 and a median 1.24.
%
%   INPUT
%     Q        K x M double     per-arc numerators, one COLUMN per arc; the
%                               joint estimator passes ONE row, the arc's whole
%                               law V (its covariance) as the component:
%                               Q = etilde' V etilde and T = trace(Rbar V)
%                               (LSQVCE.KERNEL.REDUNDANCYLAGS .omegaLaw / .sLaw,
%                               WP-132; r' Omega / r' s before, which assumed V
%                               Toeplitz) -- the exact Helmert factor of the arc.
%                               (V is called T in redundancyLags' help; here T
%                               is the denominator input below.)
%     T        K x M double     the matching denominators -- a redundancy,
%                               which a probe estimate can make <= 0 on a short
%                               arc with local parameters: such an arc is HELD
%                               (alpha2 = 1, .held; WP-134)
%     sigma2   M x 1 double     the CURRENT arc variance factors sigma2_m that
%                               were used in the weighting (eq. 6.5.28 needs them),
%                               on whatever scale the caller weights with: the
%                               joint estimator passes ABSOLUTE factors (its law
%                               is a shape). The OUTPUT .sigma2 is RELATIVE
%                               (divided by gammaBar^2); gamma2 is the absolute
%                               one.
%
%   OPTIONS (Name/Value)
%     'MeanType'  char    'robust' (default) | 'plain'   (see above)
%     'TrimFrac'  1x1     fraction trimmed from EACH tail for 'robust'
%                         (default 0.25, i.e. Ellmer's central half)
%     'ClampEps'  1x1     floor for the NORMALISED arc factors (> 0, default
%                         1e-8; sigma2hat is already divided by gammaBar^2, so
%                         healthy factors are O(1)): any sigma2hat_m below it --
%                         negative gamma2 from a negative alpha2, or a
%                         degenerate ratio -- is clamped to ClampEps, warned
%                         about with the arc indices (id
%                         lsqvce:arcVarianceFactors:clamped) and flagged in
%                         .clamped. A negative variance factor must never leave
%                         this function: it weights a covariance downstream.
%
%   OUTPUT
%     out   1x1 struct
%       .sigma2   M x 1   the updated RELATIVE arc variance factors sigma2hat_m
%       .alpha2   M x 1   the raw cumulative factors alpha2_m (eq. 6.5.27)
%       .gamma2   M x 1   the intermediate gamma2_m (eq. 6.5.28)
%       .gammaBar 1x1     the normalising mean actually used
%       .clamped  M x 1 logical  true where sigma2hat_m fell below ClampEps
%                         (a degenerate alpha2) and was clamped to it (WP-35,
%                         fixes F-05); all-false on healthy input
%       .held     M x 1 logical  true where the denominator was not positive
%                         (no redundancy to estimate from): alpha2 = 1, the arc
%                         keeps sigma2_m (WP-134; before, a negative probe
%                         redundancy gave alpha2 < 0, the clamp floored the
%                         VARIANCE at 1e-8 and the arc got 1e8 times the weight)
%       NOTE  the joint estimator reads the ABSOLUTE factors gamma2_m (R7-09,
%             WP-116: .sigma2 * gammaBar^2) -- its law is a shape, so the level
%             lives in the factors; the relative form above is Ellmer's
%       .meanType char    which mean was applied
%       .pooled   1x1     the POOLED Helmert factor of the group as ONE
%                         component, sum_m(alpha2_m-numerator * sigma2_m) /
%                         sum_m(denominator) = sum_m q_m sigma2_m / sum_m t_m
%                         over the arcs with a finite, positive denominator
%                         (NaN when there is none). It is the level of a
%                         stream without arc factors (LSQVCE.ENGINE.ADJUSTVCEJOINT,
%                         WP-125/126): long arcs weigh by their redundancy,
%                         where mean(gamma2) weighs every arc alike
%
%   EXAMPLE
%     a = lsqvce.engine.arcVarianceFactors(qa, ta, sig2);   % qa = r.omegaLaw, ta = r.sLaw
%     sig2 = a.sigma2;                 % feed back into the next iteration
%     mean(sqrt(a.sigma2))             % == 1 exactly only for 'plain'
%
%   ACCURACY
%     Exact algebra; the statistics live in Q and T (T may be a probe
%     estimate). .sigma2 equals the closed form of eqs. 6.5.28-6.5.30 (HANDOVER
%     6.1.4 row "Ellmer (2018) doctoral thesis") to 4 eps relative, CI-measured
%     2.6e-16 (test_ellmer (test_arcVarianceFactors_noop_on_healthy)); a
%     per-arc scale of Q and T moves alpha2 by under 1e-12 relative (test_ellmer
%     (test_arcVarianceFactors_alpha2_is_blind_to_the_arcs_own_factor)); .pooled
%     is 2060/2030 to 4 eps (test_ellmer
%     (test_arcVarianceFactors_pooled_level_weighs_by_redundancy)). WP-139.
%
%   ERRORS
%     lsqvce:arcVarianceFactors:arcMismatch  Q or T does not have one column per
%                                   element of sigma2
%
%   WARNINGS
%     lsqvce:arcVarianceFactors:badMean   the normalising mean gammaBar is not
%                                         finite and positive: the factors are
%                                         returned unchanged this pass
%     lsqvce:arcVarianceFactors:held      arcs without a redundancy above rounding
%                                         (sqrt(eps) of the group's largest; WP-152)
%                                         keep their factor this pass (WP-134) --
%                                         once per run
%     lsqvce:arcVarianceFactors:clamped   a normalised factor fell below ClampEps
%                                         and was clamped to it (once per run)
%
%   See also LSQVCE.ENGINE.PSDVCE, LSQVCE.KERNEL.REDUNDANCYLAGS, LSQVCE.ENGINE.ADJUSTVCEJOINT
%
%   Updated 2026-10-18 (CEST, UTC+02:00), WP-152 (review 12.84): an arc is
%   held when its denominator is not above rounding, sqrt(eps) of the group's
%   largest -- a zero redundancy that rounding made positive was clamped to
%   ClampEps (1e8 times the weight). With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: one options block: ClampEps
%   had a second one after the example, which had lost its last line to it.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-134 (third review, finding 20):
%   an arc whose denominator (its probe-estimated redundancy) is not positive
%   is held (alpha2 = 1, .held, warned once) -- a negative one passed and the
%   clamp gave the arc 1e8 times the weight; the help names the closed-form
%   pair and the absolute factors the joint estimator reads. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-12 (CEST, UTC+02:00), WP-126: output .pooled, the group's
%   pooled Helmert factor (the joint estimator's stream level). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-11 (CEST, UTC+02:00), R7 WP-111 part 3: no DCT -- the
%   factor is the column-sum ratio of what the caller passes (the joint
%   estimator: the arc's whole covariance as one component); 'Norm' retired.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-39 stage (b) b2 (F-07):
%   typed `arguments` signature, canonical UpperCamelCase option names
%   (legacy casings keep matching -- MATLAB NV semantics; enum VALUES
%   case-sensitive lowercase). With assistance from Claude (Anthropic),
%   model Claude Fable 5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-35 (fixes F-05): negative /
%   degenerate sigma2hat_m are clamped at ClampEps (documented above), the
%   arcs are warned about, and .clamped reports the mask; healthy inputs
%   are byte-identical. With assistance from Claude (Anthropic), model
%   Claude Fable 5.
%   Created 2026-07-18 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
%   model Claude Opus 4.8.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+engine (R4 decision R4-D1,
%   WP-64a): the ENGINE tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-020,
%   B-002, E-025, E-027): distinct symbols for the law and T, relative vs
%   absolute sigma2; the example names redundancyLags fields; ERRORS and
%   WARNINGS plain. With assistance from Claude (Anthropic), model Claude Opus
%   5.5.

    % WP-39 stage (b) b2: typed `arguments` signature (canonical
    % UpperCamelCase; legacy casings keep matching -- MATLAB NV
    % semantics; enum VALUES case-sensitive lowercase).
arguments
    Q
    T
    sigma2
    opt.MeanType (1,1) string {mustBeMember(opt.MeanType, ["robust","plain"])} = "robust"
    opt.TrimFrac (1,1) double {mustBeGreaterThanOrEqual(opt.TrimFrac,0), mustBeLessThan(opt.TrimFrac,0.5)} = 0.25
    opt.ClampEps (1,1) double {mustBePositive} = 1e-8
end

    o = struct('MeanType', char(opt.MeanType), 'TrimFrac', opt.TrimFrac, 'ClampEps', opt.ClampEps);

    sigma2 = sigma2(:);
    M      = numel(sigma2);
    if size(Q,2) ~= M || size(T,2) ~= M
        error('lsqvce:arcVarianceFactors:arcMismatch', ...
             ['Q has %d and T has %d columns, but sigma2 lists %d arcs; ' ...
              'one COLUMN per arc is required.'], size(Q,2), size(T,2), M);
    end

    % ---- the arc's cumulative factor                              (6.5.27) --
    num     = sum(Q, 1).';                       % M x 1
    den     = sum(T, 1).';                       % M x 1

    alpha2      = ones(M,1);
    % WP-134 (third review, finding 20): the denominator is a redundancy; a
    % probe estimate of it can be <= 0 on a short arc with locals (15-81 % of
    % runs at a mean per-arc redundancy 0.33-0.5). There is nothing to estimate
    % from: the arc is HELD (alpha2 = 1), as psdVCE holds such a bin.
    % WP-152 (review 12.84): "positive" means above rounding -- sqrt(eps) of
    % the group's largest denominator. An arc with as many locals as rows has a
    % redundancy of ZERO, which rounding makes +-1e-17: a positive one passed,
    % 0 / 0+ was clamped to ClampEps, and the arc took 1e8 times the weight
    % (measured: 9.8e-9 under IGG3, held at 1 when the sign came out negative)
    fin         = isfinite(num) & isfinite(den);
    ok          = fin & den > sqrt(eps) * max([0; abs(den(fin))]);
    held        = ~ok;
    alpha2(ok)  = num(ok) ./ den(ok);
    alpha2(~isfinite(alpha2)) = 1;
    noRed = fin & ~ok;
    if any(noRed)
        lsqvce.util.log.warnOnce('lsqvce:arcVarianceFactors:held', ...
            ['%d of %d arcs have no redundancy above rounding (short arcs with local ' ...
             'parameters, or too few probes): their factors are held this pass.'], ...
            nnz(noRed), M);
    end

    % ---- gamma detour, then normalise                       (6.5.28-6.5.30) --
    gamma2 = alpha2 .* sigma2;
    okP    = ok & isfinite(sigma2);
    pooled = NaN;                                % WP-126: one component over the group
    if any(okP), pooled = sum(num(okP) .* sigma2(okP)) / sum(den(okP)); end
    gamma  = sqrt(abs(gamma2));                  % magnitudes for the mean
    gammaBar = meanOf(gamma, o.MeanType, o.TrimFrac);
    if ~(isfinite(gammaBar) && gammaBar > 0)
        lsqvce.util.log.warn('lsqvce:arcVarianceFactors:badMean', ...
           ['The normalising mean of the arc factors is %g, which cannot scale ' ...
            'anything. Leaving the arc factors unchanged this pass.'], gammaBar);
        out = struct('sigma2', sigma2, 'alpha2', alpha2, 'gamma2', gamma2, ...
                     'gammaBar', gammaBar, 'meanType', lower(o.MeanType), ...
                     'clamped', false(size(sigma2)), 'pooled', pooled, 'held', held);
        return
    end
    sigma2Hat = gamma2 / gammaBar^2;

    % ---- clamp (WP-35, fixes F-05) ---------------------------------------
    %   gamma2 = alpha2 .* sigma2 can be NEGATIVE (a negative alpha2 on a
    %   pathological arc), and a negative variance factor must never leave
    %   this function: downstream it weights a covariance. Floor at
    %   ClampEps -- an epsilon on the NORMALISED scale (sigma2Hat is already
    %   divided by gammaBar^2, so healthy factors are O(1)) -- warn with the
    %   arc indices and the count, and report the mask. On healthy inputs
    %   the mask is all-false and sigma2Hat is untouched (the no-op
    %   regression test pins that).
    clamped = sigma2Hat < o.ClampEps;
    if any(clamped)
        idx = find(clamped);
        show = idx(1:min(10, numel(idx)));
        lsqvce.util.log.warnOnce('lsqvce:arcVarianceFactors:clamped', ...
           ['%d of %d arc variance factors were < ClampEps = %g (negative ' ...
            'or degenerate alpha2) and were clamped to it. Arc indices: ' ...
            '%s%s. Inspect those arcs -- a persistent clamp usually means ' ...
            'a data problem, not a weighting one.'], ...
            numel(idx), numel(sigma2Hat), o.ClampEps, ...
            mat2str(show(:).'), ternary(numel(idx) > 10, ' ...', ''));
        sigma2Hat(clamped) = o.ClampEps;
    end

    out = struct('sigma2', sigma2Hat, 'alpha2', alpha2, 'gamma2', gamma2, ...
                 'gammaBar', gammaBar, 'meanType', lower(o.MeanType), ...
                 'clamped', clamped, 'pooled', pooled, 'held', held);
end

function s = ternary(cond, a, b)
%TERNARY  Inline conditional for the warning text.
    if cond, s = a; else, s = b; end
end

%==========================================================================
function gb = meanOf(gamma, meanType, trimFrac)
%MEANOF  Plain arithmetic mean, or Ellmer's robust central-half mean (6.5.57).
    if strcmpi(meanType, 'plain')
        gb = mean(gamma);
        return
    end
    M = numel(gamma);
    g = sort(gamma(:));
    lo = floor(M*trimFrac) + 1;
    hi = M - floor(M*trimFrac);
    if hi < lo                      % too few arcs to trim: fall back
        gb = mean(gamma);
    else
        gb = mean(g(lo:hi));
    end
end
