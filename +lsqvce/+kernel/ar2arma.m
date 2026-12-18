function [a, b, s2] = ar2arma(aHi, s2Hi, q, varargin)
%LSQVCE.KERNEL.AR2ARMA  Reduce a high-order AR to a compact ARMA(p,q) (Durbin's method).
%
%   [a, b, s2] = LSQVCE.KERNEL.AR2ARMA(aHi, s2Hi, q)
%   [a, b, s2] = LSQVCE.KERNEL.AR2ARMA(aHi, s2Hi, q, ArmaP=p, ArmaN=n)
%
%   WHEN TO USE THIS
%     Only when the PSD has sharp spectral LINES that a pure AR would need a
%     very high order to represent -- for GRACE-FO that means the 1/rev and
%     2/rev harmonics in KBR or accelerometer residuals. A narrow spectral peak
%     is a near-unit-root pole pair; AR needs p ~ 100+ to place it accurately,
%     while ARMA can place it with a handful of coefficients.
%
%     For a smooth coloured floor with no lines, do NOT use this: a plain AR
%     of moderate order is simpler, always stationary, and just as accurate.
%
%   INPUT
%     aHi   1 x (P+1)  high-order AR polynomial (P >> p), from LSQVCE.KERNEL.LEVINSONDURBIN;
%                      a leading coefficient c ~= 1 is normalised on entry
%                      (aHi / c with innovation variance s2Hi / c^2 -- the
%                      same process; WP-134)
%     s2Hi  scalar     its innovation variance
%     q     scalar     desired MA order, >= 1
%
%   NAME-VALUE OPTIONS
%     ArmaP  scalar  desired AR order p, a positive integer (default 10)
%     ArmaN  scalar  impulse-response length used in the fit, a positive
%                    integer (default 4096)
%
%   OUTPUT
%     a, b  the ARMA(p,q) polynomials, both normalised to a(1) = b(1) = 1
%     s2    innovation variance (carried over from the AR fit)
%
%   METHOD
%     Durbin's two-stage procedure. The long AR is a nonparametric handle on
%     the spectrum; its impulse response h = 1/A_hi(z) is then fitted by a
%     compact rational form B(z)/A(z) using a Hankel least-squares solve.
%
%   STABILITY IS NOT GUARANTEED
%     The Hankel fit can produce a non-stationary AR part, or a non-invertible
%     MA part (a root of B(z) on or outside the unit circle, which makes the
%     whitener A(z)/B(z) unstable). Both are detected here and the function
%     falls back to the input AR with a warning rather than returning a model
%     whose autocovariance does not exist or that cannot whiten. If you see
%     either warning, lower ArmaP or q, or simply use the pure AR. An
%     over-parameterised fit (ArmaP above the true order) is where the MA part
%     goes non-invertible.
%
%   ALWAYS VERIFY
%     ARMA reduction is the least robust step in this toolbox. Check it:
%         [a,b,s2] = lsqvce.kernel.ar2arma(aHi, s2Hi, q, ArmaP=p);
%         r_arma   = s2 * lsqvce.kernel.armaACV(a, b, 512);
%         r_psd    = lsqvce.kernel.psd2acv(f, S, dt, 512);
%         relErr   = norm(r_arma - r_psd) / norm(r_psd);   % want < 1e-3
%     If relErr is worse than the plain AR it replaced, keep the AR.
%
%   EXAMPLE
%     % a spectral line: ARMA(2,1) with a pole pair at radius 0.94
%     aTrue = real(poly(0.94*exp([1i -1i]*2*pi*0.12)));  bTrue = [1 0.5];
%     r = lsqvce.kernel.armaACV(aTrue, bTrue, 256);       % its exact ACV
%     [aHi, s2] = lsqvce.kernel.levinsonDurbin(r, 60);    % AR(60)
%     [a, b, s2] = lsqvce.kernel.ar2arma(aHi, s2, 1, ArmaP=2, ArmaN=4096);
%     numel(a)-1, numel(b)-1        % 2, 1  instead of 60
%     norm(b - bTrue)               % ~ 1e-14
%
%   ACCURACY
%     Reference: the generating model. A resonant ARMA(2,1) (poles at radius
%     0.94) taken to its exact ACV and an AR(60) comes back as the true a and
%     b to 1e-9 absolute, its ACV to 1e-9 relative, with no fallback
%     (test_signalCore (testAr2armaRoundTrip)); the Python mirror
%     tests/oracles/wp126_ar2arma_mirror.py measures 8e-16 on a and 2e-14 on
%     b and the ACV (HANDOVER 12.58). (2 aHi, 4 s2Hi) returns the same model
%     bitwise (testAr2armaNormalisesTheLeadingCoefficient). WP-139.
%
%   ERRORS
%     lsqvce:ar2arma:tooShort    ArmaN is too short to fit the requested
%                                ARMA(p,q); at least 4*(p+q+1) is needed
%     lsqvce:ar2arma:degenerate  aHi(1) = 0, or the Hankel system of the
%                                reduction is underdetermined
%     The three warnings below each return the input AR (a = aHi, b = 1):
%     lsqvce:ar2arma:degenerateMA    (warning) the filtered impulse response
%                                    starts at ~0: no MA part can be fitted
%     lsqvce:ar2arma:unstable        (warning) the reduced AR part has a root
%                                    of roots(a) on or outside the unit circle
%     lsqvce:ar2arma:nonInvertibleMA (warning) the fitted MA part has a root
%                                    of roots(b) on or outside the unit circle
%
%   See also LSQVCE.KERNEL.LEVINSONDURBIN, LSQVCE.KERNEL.ARMAACV, LSQVCE.ENGINE.CHECKPSD
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-013; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

arguments
    aHi
    s2Hi
    q
end
arguments (Repeating)
    varargin
end
[opt, dataPairs] = lsqvce.internal.optionsEntry("ar2arma", ["ArmaP" "ArmaN"], varargin);
data = dataArguments(dataPairs{:});
    aHi = aHi(:).';
    validateattributes(aHi,  {'double'}, {'row','finite','nonempty'}, mfilename, 'aHi', 1);
    validateattributes(s2Hi, {'double'}, {'scalar','finite','positive'}, mfilename, 's2Hi', 2);
    validateattributes(q,    {'numeric'}, {'scalar','integer','positive'}, mfilename, 'q', 3);
    if aHi(1) == 0
        error('lsqvce:ar2arma:degenerate', 'aHi(1) must be nonzero (the AR polynomial''s leading term).');
    end
    s2Hi = s2Hi / aHi(1)^2;  aHi = aHi / aHi(1);   % WP-134: the same process, normalised

    p = data.ArmaP;
    n = data.ArmaN;

    validateattributes(p, {'numeric'}, {'scalar','integer','positive'}, mfilename, 'ArmaP');
    validateattributes(n, {'numeric'}, {'scalar','integer','positive'}, mfilename, 'ArmaN');

    p = double(p);  q = double(q);  n = double(n);

    if n < 4*(p+q+1)
        error('lsqvce:ar2arma:tooShort', ...
            ['ArmaN = %d is too short to fit ARMA(%d,%d). Use at least %d.'], ...
             n, p, q, 4*(p+q+1));
    end

    % --- stage 1: impulse response of the long AR --------------------------
    h = filter(1, aHi, [1; zeros(n-1,1)]);

    % --- stage 2: Hankel least squares for the AR part ---------------------
    H  = hankel(h(q+1:end-p), h(end-p:end));
    if size(H,1) < p
        error('lsqvce:ar2arma:degenerate', ...
              'The Hankel system is underdetermined (%d rows, %d unknowns).', ...
              size(H,1), p);
    end
    % Row i of H is h(q+i .. q+i+p). For n > q the ARMA impulse response obeys
    % h(n) + a_1 h(n-1) + ... + a_p h(n-p) = 0: the LAST column is the target
    % and a_k multiplies column p+1-k. WP-126: the fit used to regress the
    % FIRST column on the later ones -- the recursion run backwards, whose
    % roots are the reciprocals of the true ones (0.94 -> 1.064), so the
    % stationarity guard below fired on almost every input and the 'arma'
    % route silently returned the long AR.
    aa = -fliplr(H(:,1:end-1)) \ H(:,end);
    a  = [1; aa(:)].';

    % --- MA part from the filtered impulse response ------------------------
    hb = filter(a, 1, h);
    if abs(hb(1)) < eps
        lsqvce.util.log.warn('lsqvce:ar2arma:degenerateMA', ...
                'The MA fit is degenerate; falling back to the AR model.');
        a = aHi;  b = 1;  s2 = s2Hi;
        return
    end
    b  = [1; hb(2:q+1)].';
    b  = b / b(1);
    s2 = s2Hi;

    % --- stationarity guard -------------------------------------------------
    rts = roots(a);
    if ~isempty(rts) && max(abs(rts)) >= 1
        lsqvce.util.log.warn('lsqvce:ar2arma:unstable', ...
            ['The ARMA reduction produced a non-stationary AR part (max |root| ' ...
             '= %.6f). Falling back to the input AR(%d). Lower ArmaP or q, or ' ...
             'just use the pure AR.'], max(abs(rts)), numel(aHi)-1);
        a = aHi;  b = 1;  s2 = s2Hi;
        return
    end

    % --- invertibility guard (WP-126) -----------------------------------------
    % The whitener is A(z)/B(z): a root of B(z) on or outside the unit circle
    % makes 1/B(z) unstable (LSQVCE.ENGINE.COVMODEL refuses such a law). The
    % MA part is a fit, not a declaration, so the reduction falls back to the
    % input AR -- as for the AR part above -- instead of failing the run.
    rtb = roots(b);
    if ~isempty(rtb) && max(abs(rtb)) >= 1
        lsqvce.util.log.warn('lsqvce:ar2arma:nonInvertibleMA', ...
            ['The ARMA reduction produced a non-invertible MA part (max |root| ' ...
             '= %.6f). Falling back to the input AR(%d). Lower q or ArmaP, or ' ...
             'just use the pure AR.'], max(abs(rtb)), numel(aHi)-1);
        a = aHi;  b = 1;  s2 = s2Hi;
    end
end

function data = dataArguments(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.ArmaP = 10
    data.ArmaN = 4096
end
end
