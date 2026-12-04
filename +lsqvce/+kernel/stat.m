classdef stat
%LSQVCE.KERNEL.STAT  Statistical kernel for lsqvce -- base MATLAB only.
%
%   Deliberately free of the Statistics and Machine Learning Toolbox. Every
%   quantile / cdf needed by the diagnostics is implemented from erf, gammainc
%   and betainc, all of which ship with base MATLAB.
%
%   Static methods
%     normCdf(z)            standard normal CDF
%     normInv(p)            standard normal quantile
%     chi2Cdf(x,r)          chi-square CDF
%     chi2Inv(p,r)          chi-square quantile (regularised-gamma inversion,
%                           Wilson-Hilferty seeded, Newton-polished)
%     tInv(p,nu)            Student-t quantile
%     tauCrit(alpha,r)      two-sided Pope tau critical value
%     madCrit(alpha,r)      two-sided critical value of a residual scaled by
%                           a MAD (Student t, nu = r/2; WP-128)
%     tCrit(alpha,nu)       two-sided Student-t critical value (upper tail)
%     normCrit(alpha)       two-sided normal critical value
%     delta0(alpha,beta)    MDB non-centrality parameter (normal statistic)
%     delta0(alpha,beta,nu) the same for a Student-t statistic (WP-181)
%     fInv(p,d1,d2)         F quantile
%     fCrit(alpha,d1,d2)    upper-tail F critical value, P(F > x) = alpha
%
%   All functions are elementwise where it makes sense and validate inputs.
%   The two-sided critical values (normCrit, tCrit, tauCrit, madCrit) are
%   formed from the upper tail, so they stay finite and exact for any alpha in
%   (0, 1] -- a Bonferroni alpha / n below 1e-16 included (WP-135).
%
%   EXAMPLE
%       lsqvce.kernel.stat.normCrit(1e-3)          % 3.2905  Baarda's threshold
%       lsqvce.kernel.stat.delta0(1e-3, 0.20)      % 4.1321  MDB non-centrality
%       lsqvce.kernel.stat.chi2Inv(0.95, 10)       % 18.3070
%       lsqvce.kernel.stat.tauCrit(1e-3, 100)      % Pope's tau, r = 100
%
%       % Pope's tau is BOUNDED by sqrt(r). That is the formal statement that
%       % a weak network cannot detect its own blunders:
%       lsqvce.kernel.stat.tauCrit(1e-8, 5) < sqrt(5)      % always true
%
%   ERRORS
%     lsqvce:stat:badProb           the probability is outside (0,1)
%     lsqvce:stat:badDof            a degrees-of-freedom argument is not positive
%     lsqvce:stat:sizeMismatch      the arguments do not broadcast
%
%   See also LSQVCE.ENGINE.VERDICT.DIAGNOSE.
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-181 (numerics review of 7.5.0,
%   N-009, N-011, N-014): tCrit from the Cornish-Fisher expansion for
%   nu >= 1e4 (the beta form was 1.5e-2 off at nu = 3e7), tInv through
%   tCrit; delta0 for a Student-t statistic; fInv forms 1 - xb as its own
%   inverse; fCrit, the upper-tail F critical value. With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-140: the H1 line names the unit
%   in full, lsqvce.kernel.stat, as HANDOVER 6.2.1 asks (it read the bare
%   name). With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-14 (CEST, UTC+02:00), WP-135 (review 3, lane 1): the
%   critical values come from the upper tail (normCrit = -Phi^-1(alpha/2), the
%   new tCrit); 1 - alpha/2 rounded to 1 below alpha ~ 1.1e-16 and Pope's tau
%   came back NaN, Baarda's Inf -- the test switched itself off. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-132: chi2Inv converges in the
%   far lower tail (a small-x seed, Newton on log F, a bracket). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-128: madCrit, the critical value
%   of a MAD-scaled residual. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.
%   Updated 2026-10-11 (CEST, UTC+02:00), R7 WP-86 part 4: moved from the
%   ENGINE to the KERNEL tier (the distributions; the tests live
%   in lsqvce.engine.verdict). With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.
%   Generated with assistance from Claude (Anthropic), Claude Opus 4.8,
%   2026-07-11.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+engine (R4 decision R4-D1,
%   WP-64a): the ENGINE tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, E-019):
%   tauInv, which no method defines, is no longer listed; tauCrit is Pope's tau.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

methods (Static)

%% ---------------------------------------------------------------- normal
function p = normCdf(z)
%NORMCDF  Standard-normal CDF Phi(z) = P(Z <= z), via erfc (no toolbox).
%   INPUT   z  any-size double   standardised values
%   OUTPUT  p  same size as z    Phi(z) in [0,1]
    p = 0.5 * erfc(-z ./ sqrt(2));
end

function z = normInv(p)
%NORMINV  Standard-normal inverse CDF (quantile), Phi^-1(p), via erfcinv.
%   INPUT   p  any-size double   probabilities in [0,1] (checked)
%   OUTPUT  z  same size as p    the z with Phi(z) = p
    lsqvce.kernel.stat.mustBeProb(p, 'normInv');
    z = -sqrt(2) .* erfcinv(2 .* p);
end

function k = normCrit(alpha)
    % Two-sided critical value: P(|Z| > k) = alpha. WP-135: from the upper
    % tail, -Phi^-1(alpha/2) -- 1 - alpha/2 rounds to 1 below alpha ~ 1.1e-16
    % and gave Inf (alpha 1e-16: Inf against the exact 8.29).
    k = -lsqvce.kernel.stat.normInv(alpha / 2);
end

%% ------------------------------------------------------------ chi-square
function p = chi2Cdf(x, r)
    % Regularised lower incomplete gamma. gammainc is base MATLAB.
    x = max(x, 0);
    p = gammainc(x ./ 2, r ./ 2, 'lower');
end

function x = chi2Inv(p, r)
    %CHI2INV  Chi-square quantile without the Statistics Toolbox.
    %
    %   Wilson-Hilferty seed (or, in the far lower tail, the root of the
    %   series' leading term), polished by safeguarded Newton on F(x) = p --
    %   on log F(x) = log p below the median (WP-132).
    %
    %   The iteration is performed in y = log(x), NOT in x. This is not a
    %   stylistic choice. The chi-square density behaves like x^(r/2 - 1) near
    %   the origin, so for r < 2 it DIVERGES as x -> 0: Newton in x then has an
    %   exploding derivative and stalls, leaving a relative error of ~4e-8 at
    %   (r=1, p=1e-6). Substituting y = log(x) gives
    %
    %       dF/dy = x * pdf(x)  ~  x^(r/2)  ->  0
    %
    %   which is smooth and bounded, and the iteration converges to machine
    %   precision for every r > 0 including the singular cases. The step is
    %   damped to |dy| <= 2 (a factor of e^2 per iteration) so a bad seed
    %   cannot fly off to overflow, and bracketed so it cannot oscillate.
    %
    %   ACCURACY (verified against an independent implementation):
    %     r <= 1e7   : |F(x_returned) - p| / p  <  1e-11   (machine precision),
    %                  for every p in (0,1) down to realmin (WP-132: it
    %                  stopped unconverged below p ~ 1e-40 before); a
    %                  quantile below realmin comes back as the series'
    %                  leading term, a subnormal or 0
    %     r  > 1e7   : ~1e-6 relative, limited by gammainc itself, not by this
    %                  solver: at r = 1e9 the CDF is so steep that a one-ulp
    %                  change in x moves F by ~1e-11. The returned quantile
    %                  still agrees with a reference implementation to 2e-15
    %                  relative, and the chi-square acceptance band at that
    %                  redundancy is ~2e-5 wide, so the error is irrelevant.

    lsqvce.kernel.stat.mustBeProb(p, 'chi2Inv');
    if any(r(:) <= 0)
        error('lsqvce:stat:badDof', 'chi2Inv: degrees of freedom must be > 0.');
    end
    [p, r] = lsqvce.kernel.stat.expand(p, r);

    x = zeros(size(p));

    % Exact endpoints -- Newton cannot help and would divide by zero.
    lo = (p <= 0);  hi = (p >= 1);
    x(lo) = 0;  x(hi) = Inf;
    act = ~(lo | hi);
    if ~any(act(:)), return; end

    pa = p(act);  ra = r(act);  a = ra ./ 2;

    % --- seeds (WP-132, review low 30). Wilson-Hilferty for the bulk; for the
    % far lower tail the root of the series' leading term,
    %     F(x) <= (x/2)^a / Gamma(a+1)      (equality as x -> 0),
    % whichever lands closer in log F. From WH's fallback seed the damped
    % iteration needed > 100 steps below p ~ 1e-40 (r = 1) and stopped
    % wherever it was: r = 1, p = 1e-60 came back 9e31 times too large
    % (dev/validation/wp132_chi2inv_mirror.py).
    z  = lsqvce.kernel.stat.normInv(pa);
    x0 = ra .* (1 - 2 ./ (9 .* ra) + z .* sqrt(2 ./ (9 .* ra))).^3;
    y  = log(2) + (log(pa) + gammaln(a + 1)) ./ a;      % the small-x root
    wh = x0 > 0 & isfinite(x0);
    yW = log(x0(wh));
    mW = abs(log(gammainc(exp(yW) ./ 2, a(wh), 'lower')) - log(pa(wh)));
    mS = abs(log(gammainc(exp(y(wh)) ./ 2, a(wh), 'lower')) - log(pa(wh)));
    yWh = y(wh);  yWh(mW <= mS) = yW(mW <= mS);  y(wh) = yWh;

    % A quantile below realmin: the leading term IS the answer (relative
    % error O(x)), returned as a subnormal or 0; the iteration cannot resolve it.
    tiny = log(2) + (log(pa) + gammaln(a + 1)) ./ a < log(realmin);

    % --- damped, bracketed Newton in log-space. In the lower tail on log F:
    % log F(e^y) is concave (the log-gamma density is log-concave), so its
    % Newton iterates approach the root monotonically once left of it. The
    % bracket [yLo, yHi] catches a step that leaves it (bisection there).
    lowTail = pa < 0.5;
    yLo = -Inf(size(y));  yHi = Inf(size(y));
    for it = 1:100
        xc = exp(y);
        Fc = gammainc(xc ./ 2, a, 'lower');
        below = Fc < pa;
        yLo(below) = y(below);  yHi(~below) = y(~below);

        % dF/dy = x * pdf(x). Both factors are formed in logs so that neither
        % the x^(r/2-1) nor the exp(-x/2) term can under/overflow at large r.
        logpdf = (a - 1) .* log(xc) - xc ./ 2 - gammaln(a) - a .* log(2);
        dFdy = exp(logpdf + log(xc));

        step = (Fc - pa) ./ dFdy;
        step(lowTail) = (log(Fc(lowTail)) - log(pa(lowTail))) .* Fc(lowTail) ./ dFdy(lowTail);
        step(lowTail & Fc == 0) = -2;       % F underflowed: move right
        step(~isfinite(step)) = 0;          % derivative underflow: freeze
        step = max(min(step, 2), -2);       % damp: at most e^2 per iteration
        step(tiny) = 0;

        yn = y - step;
        out = ~tiny & isfinite(yLo) & isfinite(yHi) & ~(yn > yLo & yn < yHi);
        yn(out) = (yLo(out) + yHi(out)) ./ 2;
        if all(abs(yn - y) <= 1e-15 .* max(abs(y), 1))
            y = yn;  break;
        end
        y = yn;
    end

    x(act) = exp(y);
end

%% -------------------------------------------------------------- Student t
function t = tInv(p, nu)
    %TINV  Student-t quantile: the two-sided critical value of the tail mass,
    %   with the sign of p - 1/2 (WP-181).
    %
    %   For p >= 1/2 the upper-tail mass q = 2*(1-p) (exact in floating point
    %   by Sterbenz) gives t = tCrit(q, nu); symmetry handles p < 1/2. One
    %   route for both: tCrit holds the large-nu form.

    lsqvce.kernel.stat.mustBeProb(p, 'tInv');
    if any(nu(:) <= 0)
        error('lsqvce:stat:badDof', 'tInv: degrees of freedom must be > 0.');
    end
    [p, nu] = lsqvce.kernel.stat.expand(p, nu);

    t = zeros(size(p));
    t(p == 0) = -Inf;
    t(p == 1) =  Inf;
    act = (p > 0) & (p < 1);
    if ~any(act(:)), return; end

    pa = p(act);  na = nu(act);
    up = pa >= 0.5;
    q  = pa;
    q(up)  = 2 .* (1 - pa(up));      % upper tail mass, in (0,1]
    q(~up) = 2 .* pa(~up);

    tt = lsqvce.kernel.stat.tCrit(q, na);
    tt(~up) = -tt(~up);
    t(act)  = tt;
end

function t = tCrit(alpha, nu)
    %TCRIT  Two-sided Student-t critical value, P(|T| > t) = alpha, from the
    %   upper tail (WP-135): P(|T| > t) = I_x(nu/2, 1/2), x = nu/(nu + t^2),
    %   so x = betaincinv(alpha, nu/2, 1/2) -- no 1 - alpha/2, which rounds to
    %   1 below alpha ~ 1.1e-16 (tInv then returned Inf, and Pope's tau NaN).
    %
    %   From nu >= 1e4 on (WP-181) the Cornish-Fisher expansion in the normal
    %   critical value z = normCrit(alpha) (Abramowitz & Stegun 26.7.5, four
    %   terms) replaces the beta form: x -> 1 there, 1 - x cancels, and
    %   betaincinv(alpha, nu/2, 1/2) itself is inaccurate (review of 7.5.0,
    %   N-009: 1.5e-2 relative at nu = 3e7 and 1e9). The expansion agrees with
    %   50-digit values to 3e-16 relative for nu >= 1e5 and alpha in
    %   [1e-30, 0.5], and to 3.3e-14 at nu = 1e4, alpha = 1e-30
    %   (dev/validation/wp181_tcrit_mirror.py); the beta form holds the
    %   claimed 1e-9 below.
    lsqvce.kernel.stat.mustBeProb(alpha, 'tCrit');
    if any(nu(:) <= 0)
        error('lsqvce:stat:badDof', 'tCrit: degrees of freedom must be > 0.');
    end
    [alpha, nu] = lsqvce.kernel.stat.expand(alpha, nu);
    t = zeros(size(alpha));
    big = nu >= 1e4;
    if any(big(:))
        z  = lsqvce.kernel.stat.normCrit(alpha(big));
        v  = nu(big);
        g1 = (z.^3 + z) / 4;
        g2 = (5*z.^5 + 16*z.^3 + 3*z) / 96;
        g3 = (3*z.^7 + 19*z.^5 + 17*z.^3 - 15*z) / 384;
        g4 = (79*z.^9 + 776*z.^7 + 1482*z.^5 - 1920*z.^3 - 945*z) / 92160;
        t(big) = z + (g1 + (g2 + (g3 + g4 ./ v) ./ v) ./ v) ./ v;
    end
    if any(~big(:))
        xb = betaincinv(alpha(~big), nu(~big) ./ 2, 0.5);
        xb = min(max(xb, realmin), 1);   % keep the sqrt real
        t(~big) = sqrt(nu(~big) .* (1 - xb) ./ xb);
    end
end

%% ------------------------------------------------------------- Pope's tau
function tc = tauCrit(alpha, r)
    %TAUCRIT  Two-sided critical value of Pope's tau distribution.
    %
    %   Used when sigma0 is ESTIMATED from the adjustment (the usual case).
    %   Relation to Student-t with r-1 degrees of freedom:
    %
    %       tau_r = t_{r-1} * sqrt(r) / sqrt(r - 1 + t_{r-1}^2)
    %
    %   Note tau is bounded above by sqrt(r): with low redundancy no residual
    %   can ever look extreme, which is exactly the statement that a weak
    %   network cannot detect its own blunders.

    [alpha, r] = lsqvce.kernel.stat.expand(alpha, r);
    tc = nan(size(r));

    tc(r <= 1) = Inf;                % no redundancy -> nothing is testable
    act = (r > 1);
    if ~any(act(:)), return; end

    ra = r(act);  aa = alpha(act);
    t  = lsqvce.kernel.stat.tCrit(aa, ra - 1);
    % t sqrt(r) / sqrt(r - 1 + t^2), written so that t^2 cannot overflow
    % (WP-135: a tiny alpha gave Inf / Inf = NaN; the bound sqrt(r) is the limit)
    tc(act) = sqrt(ra) ./ sqrt(1 + (ra - 1) ./ t.^2);
end

function k = madCrit(alpha, r)
    %MADCRIT  Two-sided critical value of a residual standardised by a MAD
    %   scale (WP-128): Student t with nu = r/2. Pope's tau holds only when the
    %   scale CONTAINS the tested residual (that is what bounds it by sqrt(r));
    %   a robust scale is all but independent of it and carries its own
    %   sampling noise, so the statistic has heavier tails than the normal.
    %   CALIBRATED (user decision 2026-10-13) on null fits,
    %   dev/validation/wp128_mad_crit_mirror.py, alpha 1e-3 Bonferroni:
    %   family-wise false alarms at n = 30 / 50 / 200 --
    %       tau        0.063 / 0.031 / 0.0053   (the old value, 63x nominal)
    %       normal     0.023 / 0.013 / 0.0037
    %       t(r/2)     0.0005 / 0.0006 / 0.0012 (at the nominal level)
    %       t(0.367 r) 0.0001 / 0.0001 / 0.0008 (the MAD's asymptotic
    %                  efficiency: 10x conservative on short networks)
    %   The price of a valid level is power on short contaminated networks
    %   (10 % at 25 sigma, >= n-1 of n blunders found: n = 50 0.60 against
    %   tau's 0.93); from n ~ 200 it is 1.00 for every value.
    [alpha, r] = lsqvce.kernel.stat.expand(alpha, r);
    k = inf(size(r));
    act = r > 1;
    if any(act(:)), k(act) = lsqvce.kernel.stat.tCrit(alpha(act), r(act) / 2); end
end

%% ------------------------------------------------------------------- MDB
function d = delta0(alpha, beta, nu)
    %DELTA0  Non-centrality parameter for the minimal detectable bias.
    %
    %   d = delta0(alpha, beta)      normal statistic (Baarda), k = normCrit
    %   d = delta0(alpha, beta, nu)  Student-t statistic with nu degrees of
    %                                freedom, k = tCrit(alpha, nu) (WP-181)
    %
    %   Solves, for delta:
    %       power = P(|Z + delta| > k S) = 1 - beta,
    %   S = 1 (normal) or S^2 = chi2_nu / nu independent of Z (the scale of a
    %   t statistic; the power is the noncentral t's). The lower-tail term is
    %   negligible for the alphas in use but kept, so the identity is exact.
    %   Solved by bisection: monotone in delta, so this cannot fail.
    %
    %   Why nu: under Test "mad" the critical value is Student t with
    %   nu = r/2 (madCrit, WP-128). A delta0 from the normal law then
    %   understates the MDB (review of 7.5.0, N-011: n 30, u 10 gave 4.99
    %   where the t power needs 8.47, so the "80 %" MDB was found 15 % of the
    %   time). The power is the integral over y = log(S^2) of the normal
    %   power, self-normalised (tPower), checked against
    %   Monte Carlo (2e6 draws) to 1.2 se for nu = 1 .. 1e6
    %   (dev/validation/wp181_tcrit_mirror.py).
    %
    %   delta0(0.001, 0.20)            = 4.1321  (the textbook 4.13)
    %   delta0(1e-3/30, 0.20, 10)      = 8.4682

    if nargin < 3, nu = Inf; end
    [alpha, beta, nu] = lsqvce.kernel.stat.expand(alpha, beta, nu);
    lsqvce.kernel.stat.mustBeProb(alpha, 'delta0');
    lsqvce.kernel.stat.mustBeProb(beta,  'delta0');
    if any(nu(:) <= 0)
        error('lsqvce:stat:badDof', 'delta0: degrees of freedom must be > 0.');
    end

    d = zeros(size(alpha));
    for i = 1:numel(alpha)
        want = 1 - beta(i);
        if isinf(nu(i))
            k   = lsqvce.kernel.stat.normCrit(alpha(i));
            pow = @(dd) 1 - lsqvce.kernel.stat.normCdf(k - dd) ...
                          + lsqvce.kernel.stat.normCdf(-k - dd) - want;
        else
            k   = lsqvce.kernel.stat.tCrit(alpha(i), nu(i));
            pow = @(dd) lsqvce.kernel.stat.tPower(dd, k, nu(i)) - want;
        end

        loB = 0;  hiB = 1;
        while pow(hiB) < 0 && hiB < 1e6
            hiB = hiB * 2;
        end
        for it = 1:200
            mid = (loB + hiB) / 2;
            if pow(mid) < 0, loB = mid; else, hiB = mid; end
            if hiB - loB < 1e-12, break; end
        end
        d(i) = (loB + hiB) / 2;
    end
end

function p = tPower(dd, k, nu)
%TPOWER  P(|Z + dd| > k S), Z standard normal, S^2 = chi2_nu / nu (WP-181).
%   The power of the two-sided t test at non-centrality dd, integrated over
%   y = log(S^2): the density of y is exp((nu/2) (y - expm1(y))) up to a
%   constant, which cancels in the ratio -- smooth, peak 1 at y = 0, no
%   endpoint singularity for small nu. Limits: beyond them the density is
%   below exp(-69) = 1e-30 of its peak (y - expm1(y) <= -y^2/(2e) on
%   [-1, 0] and <= y + 1 below; expm1(y) - y >= y^2/2 above 0).
%   INPUT   dd, k, nu  1x1 double   non-centrality, critical value, dof
%   OUTPUT  p          1x1 double   the power, in [0, 1]
    g = @(y) exp((nu/2) .* (y - expm1(y)));
    h = @(y) g(y) .* (lsqvce.kernel.stat.normCdf(dd - k .* exp(y/2)) ...
                    + lsqvce.kernel.stat.normCdf(-k .* exp(y/2) - dd));
    a = sqrt(276 / nu);
    if 1.7 * a <= 1, lo = -1.7 * a; else, lo = -(1 + 138 / nu); end
    hi = a;
    I = @(fun) integral(fun, lo, 0, 'AbsTol', 0, 'RelTol', 1e-10) ...
             + integral(fun, 0, hi, 'AbsTol', 0, 'RelTol', 1e-10);
    p = I(h) / I(g);
end

%% --------------------------------------------------------------------- F
function x = fInv(p, d1, d2)
    %FINV  F quantile, P(F <= x) = p, via the inverse incomplete beta.
    %   x = (d2/d1) xb / (1 - xb), I_xb(d1/2, d2/2) = p. WP-181: 1 - xb is
    %   computed as its own inverse, betaincinv(p, d2/2, d1/2, 'upper')
    %   (I_x(a,b) = 1 - I_{1-x}(b,a)), wherever xb > 1/2; it used to be
    %   formed by subtraction and clamped at eps (F(1,1) at 1 - 1e-9 was 99 %
    %   off, review of 7.5.0, N-014). A critical value from a small upper
    %   tail is fCrit's: 1 - alpha already rounds.
    lsqvce.kernel.stat.mustBeProb(p, 'fInv');
    [p, d1, d2] = lsqvce.kernel.stat.expand(p, d1, d2);
    xb = lsqvce.kernel.stat.betaInv(p, d1 ./ 2, d2 ./ 2, false);
    xc = 1 - xb;
    hi = xb > 0.5;
    if any(hi(:))
        xc(hi) = lsqvce.kernel.stat.betaInv(p(hi), d2(hi) ./ 2, d1(hi) ./ 2, true);
    end
    x = (d2 ./ d1) .* xb ./ xc;
end

function x = fCrit(alpha, d1, d2)
    %FCRIT  Upper-tail F critical value, P(F > x) = alpha (WP-181).
    %   P(F > x) = I_y(d2/2, d1/2), y = d2/(d2 + d1 x), so y comes from the
    %   tail mass itself and x = (d2/d1) (1 - y) / y -- no 1 - alpha, which
    %   rounds (fInv(1 - 1e-9, 1, 1) was 99 % off before WP-181; it is the
    %   argument, not the inversion, that cannot be repaired there). 1 - y
    %   is its own inverse wherever y > 1/2, as in fInv. Oracle: F(1,1) is
    %   a squared Cauchy, x = cot(pi alpha / 2)^2.
    lsqvce.kernel.stat.mustBeProb(alpha, 'fCrit');
    [alpha, d1, d2] = lsqvce.kernel.stat.expand(alpha, d1, d2);
    y  = lsqvce.kernel.stat.betaInv(alpha, d2 ./ 2, d1 ./ 2, false);
    yc = 1 - y;
    hi = y > 0.5;
    if any(hi(:))
        yc(hi) = lsqvce.kernel.stat.betaInv(alpha(hi), d1(hi) ./ 2, d2(hi) ./ 2, true);
    end
    x = (d2 ./ d1) .* yc ./ y;
end

%% ----------------------------------------------------------------- checks
function mustBeProb(p, who)
%MUSTBEPROB  Validate that p is a real, finite probability array in [0,1].
%   Errors ('lsqvce:stat:badProb') otherwise.
%   INPUT
%     p    any-size double   the value(s) to check
%     who  1xk char          caller name, used in the error message
%   OUTPUT  none (throws on failure)
    if ~isnumeric(p) || ~isreal(p) || any(~isfinite(p(:)))
        error('lsqvce:stat:badProb', ...
              '%s: probability must be real and finite.', who);
    end
    if any(p(:) < 0) || any(p(:) > 1)
        error('lsqvce:stat:badProb', ...
              '%s: probability must lie in [0,1] (got %g).', who, ...
              p(find(p < 0 | p > 1, 1)));
    end
end

function varargout = expand(varargin)
    % Scalar-expand a set of arrays to a common size, erroring on mismatch.
    sz = [1 1];
    for i = 1:nargin
        s = size(varargin{i});
        if ~isequal(s, [1 1])
            if isequal(sz, [1 1])
                sz = s;
            elseif ~isequal(sz, s)
                error('lsqvce:stat:sizeMismatch', ...
                      'Arguments must be scalars or share a common size.');
            end
        end
    end
    varargout = cell(1, nargin);
    for i = 1:nargin
        if isequal(size(varargin{i}), [1 1])
            varargout{i} = repmat(varargin{i}, sz);
        else
            varargout{i} = varargin{i};
        end
    end
end

end

methods (Static, Access = private)
function x = betaInv(p, a, b, upper)
    %BETAINV  The inverse regularised incomplete beta, I_x(a,b) = p (UPPER:
    %   1 - I_x(a,b) = p), from betaincinv and two Newton steps on betainc
    %   (WP-181): the quantiles' accuracy is then betainc's, which holds its
    %   relative digits in both tails, and does not rest on the tolerance at
    %   which betaincinv stops. Every step compares a tail with a target
    %   <= 1/2 -- above the median the other tail against 1 - p, which is
    %   exact there (Sterbenz): F ~ p ~ 1 would cancel to eps / (1 - p). A
    %   step that leaves (0, 1) or is not finite is not taken.
    if upper, x = betaincinv(p, a, b, 'upper'); else, x = betaincinv(p, a, b); end
    big = p > 0.5;
    t = p;  t(big) = 1 - p(big);                      % the target, <= 1/2
    u = xor(upper, big);                              % the tail compared with it
    sg = 1 - 2 * u;                                   % d/dx of that tail, in units of the density
    for it = 1:2
        F = betainc(x, a, b);
        if any(u(:)), Fu = betainc(x, a, b, 'upper');  F(u) = Fu(u); end
        dens = exp((a - 1) .* log(x) + (b - 1) .* log1p(-x) - betaln(a, b));
        xn = x - (F - t) ./ (sg .* dens);
        ok = isfinite(xn) & xn > 0 & xn < 1;
        x(ok) = xn(ok);
    end
end
end
end
