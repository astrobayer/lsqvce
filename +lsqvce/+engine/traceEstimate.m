function [t, info] = traceEstimate(M, varargin)
%LSQVCE.ENGINE.TRACEESTIMATE  Stochastic (Hutchinson) trace estimator, Ellmer 2018 6.5.6.
%
%   t = LSQVCE.ENGINE.TRACEESTIMATE(M)
%   t = LSQVCE.ENGINE.TRACEESTIMATE(M, 'Name', value, ...)
%   [t, info] = LSQVCE.ENGINE.TRACEESTIMATE(...)
%
%   Estimates trace(M) WITHOUT forming or touching all of M, by probing it with
%   random vectors. This is the estimator specified in Ellmer (2018, TU Graz,
%   section 6.5.6, eqs. 6.5.39-6.5.43) for the redundancy trace tr(N^-1 N_g) in
%   GRACE variance-component estimation, where forming N^-1 explicitly is
%   prohibitive. No library code calls it today: the toolbox's streamed
%   Hutchinson path (LSQVCE.ENGINE.STREAMCONTRIBUTION, behind REDUNDANCY's and
%   VCE's 'TraceMethod','hutchinson') has its own loop; this function is the
%   stand-alone, tested form of the same estimator for a matrix or an operator.
%
%   THE ESTIMATOR (Hutchinson 1990; Ellmer 2018 eqs. 6.5.39-6.5.43)
%     For a P x P matrix X and Z random probe vectors z (entries +1/-1, each
%     with probability 1/2 -- RADEMACHER, eq. 6.5.40),
%
%        trace(X) ~ (1/Z) sum_{z=1..Z} z' X z                        (6.5.39)
%
%     which, stacking the probes as columns of a P x Z matrix and normalising
%     Zbar = Z / sqrt(Z), is the "evil maths trick" of eqs. 6.5.41-6.5.43:
%
%        trace(X) ~ trace( Zbar' X Zbar ).                           (6.5.43)
%
%     The diagonal of Zbar'*X*Zbar carries the per-probe quadratic forms; the
%     off-diagonal cross terms z_i' X z_j (i /= j) are the estimator's noise and
%     vanish in expectation because E[z_i z_j'] = delta_ij I for independent
%     Rademacher probes. The estimator is UNBIASED: E[t] = trace(M) exactly, for
%     any Z >= 1; Z only controls the variance (~ 1/Z).
%
%   MATRIX-FREE FORM (the reason this exists)
%     Ellmer never forms X = U^-T N_g U^-1. He forms Ubar = U^-1 Zbar ONCE (U is
%     the global normal-matrix Cholesky, shared by every arc), then each trace is
%     trace(Zbar' U^-T N_g U^-1 Zbar) = trace(Ubar' N_g Ubar) = sum(sum(Ubar .*
%     (N_g Ubar))). Pass M as a FUNCTION HANDLE @(Zbar)->M*Zbar to exploit this:
%     the estimator then only needs the action of M on the P x Z probe block, not
%     M itself. Supplying the shared Ubar via 'ProbeBlock' is what makes the whole
%     redundancy sweep O(Z) solves instead of O(P^3).
%
%   INPUT
%     M   P x P double  (symmetric or not), OR
%         function_handle  @(Z) -> M*Z, the ACTION of M on a P x Z probe block
%                          (matrix-free). If a handle, give P via 'Size'.
%
%   OPTIONS (Name/Value)
%     'ProbeBlock' P x Z double a FIXED probe BLOCK to use (already the RAW +1/-1
%                               Rademacher matrix, NOT normalised -- normalisation
%                               is applied here). The probe COUNT is 'NumProbes',
%                               as everywhere in the toolbox. Overrides
%                               'NumProbes' and 'TraceSeed'; P
%                               is its row count ('Size', if given, and an
%                               explicit M's size must agree). This is how a caller reuses one probe
%                               set (or a pre-solved U^-1*Zbar) across many traces.
%     'NumProbes' 1x1 int       Z, number of probes (default 100, Ellmer's value).
%     'Size'      1x1 int       P, required when M is a function handle and no
%                               'ProbeBlock' is given. Optional otherwise; if
%                               given it must equal P (an explicit M's size,
%                               or the 'ProbeBlock' row count) -- a check.
%     'TraceSeed' 1x1 int|[]    RNG seed for reproducible probes (default []: one
%                               draw from the package-private session stream).
%                               Either way the global RNG state is untouched
%                               (WP-36; WP-134: the help still said "the global
%                               stream").
%     'Distribution' char       'rademacher' (default) | 'gaussian'. Ellmer uses
%                               rademacher; gaussian is offered for comparison.
%
%   OUTPUT
%     t    1x1 double   the trace estimate (unbiased).
%     info 1x1 struct
%          .t          the estimate (same as t)
%          .se         Monte-Carlo standard error of t, sqrt(var(q)/Z), where
%                      q_z = z'Mz are the per-probe quadratic forms. Use this to
%                      judge convergence: the true trace lies within ~2*se of t
%                      with ~95% confidence. NaN if Z < 2.
%          .relSE      se / |t|  (relative standard error), NaN if t == 0
%                      (the same name REDUNDANCY and STREAMCONTRIBUTION use).
%          .perProbe   1 x Z     the per-probe quadratic forms z'Mz (UN-normalised
%                                by Z), i.e. the summands of eq. 6.5.39.
%          .Z          the number of probes actually used.
%          .P          the matrix dimension.
%          .distribution  the probe distribution used.
%
%   COST
%     Explicit M:      one P x Z matrix product, O(P^2 Z).
%     Matrix-free M:   Z applications of the operator; the whole point is that
%                      the operator (e.g. a triangular solve reusing a shared
%                      factor) is far cheaper than forming M.
%
%   ACCURACY, AND WHEN NOT TO TRUST IT
%     The relative error scales like sqrt(Var/Z), and Var depends on the matrix:
%     for a near-rank-one operator (||M||_F / trace(M) ~ 1) the single-probe
%     variance is large and Z=100 can leave tens of percent of error. The
%     toolbox's EXACT leverage path (LSQVCE.ENGINE.BLOCKCOFACTOR / LSQVCE.ENGINE.REDUNDANCY) was
%     kept as the default for exactly this reason -- see the note in
%     LSQVCE.ENGINE.BLOCKCOFACTOR. Ellmer's construction probes the BETTER-conditioned
%     operator U^-T N_g U^-1 (redundancies in [0,1]) and averages over many arcs
%     and iterations, which is why Z=100 suffices there. Check .relSE before
%     trusting a single estimate, and prefer the exact path when P is small
%     enough that it is affordable.
%
%   EXAMPLE 1 -- explicit matrix, check against the exact trace
%     A  = randn(500); M = A'*A;
%     te = lsqvce.engine.traceEstimate(M, 'NumProbes', 200, 'TraceSeed', 1);
%     fprintf('exact %.3f  est %.3f\n', trace(M), te);
%
%   EXAMPLE 2 -- matrix-free, reuse a shared factor (Ellmer eq. 6.5.48)
%     nGroup = 3;  Ng = cell(1, nGroup);    % one normal matrix per group
%     for g = 1:nGroup, Ag = randn(50, 20); Ng{g} = Ag'*Ag; end
%     N    = Ng{1} + Ng{2} + Ng{3};          % N = sum_g N_g
%     t    = zeros(1, nGroup);
%     U    = chol(N);                       % N = U'*U, computed once
%     raw  = sign(randn(size(N,1), 100));   % raw Rademacher probes
%     Ubar = U \ raw;                        % ONE triangular solve = U^-1*raw,
%                                            % shared across ALL groups
%     for g = 1:nGroup                      % tr(N^-1 N_g) = tr(Ubar' N_g Ubar),
%         t(g) = lsqvce.engine.traceEstimate(@(Z) Ng{g}*Z, 'ProbeBlock', Ubar, 'Size', size(N,1));
%     end
%     % (U^-1 U^-T = N^-1, so tr(U^-T N_g U^-1) = tr(N^-1 N_g). The estimator
%     %  normalises the supplied probes by 1/sqrt(Z) internally.) sum(t) ~ 20 = tr(I).
%
%   REFERENCES
%     Hutchinson, M.F. (1990). A stochastic estimator of the trace of the
%       influence matrix for Laplacian smoothing splines. Communications in
%       Statistics - Simulation and Computation, 19(2), 433-450.
%     Ellmer, M. (2018). Contributions to GRACE Gravity Field Recovery.
%       Doctoral thesis, TU Graz. doi:10.3217/978-3-85125-646-8 (section 6.5.6).
%
%   ERRORS
%     lsqvce:traceEstimate:badOperator  the handle returned a block not of the
%                                       probe block's size
%     lsqvce:traceEstimate:needSize     M is a handle and neither 'Size' nor
%                                       'ProbeBlock' gives P
%     lsqvce:traceEstimate:notSquare    the explicit matrix M is not square
%     lsqvce:traceEstimate:sizeMismatch 'Size' disagrees with P (the 'ProbeBlock'
%                                       row count, else an explicit M's size), or
%                                       an explicit M disagrees with 'ProbeBlock'
%
%   See also LSQVCE.ENGINE.REDUNDANCY, LSQVCE.ENGINE.VCE, LSQVCE.ENGINE.BLOCKCOFACTOR, LSQVCE.KERNEL.DECORRFACTOR
%
%   Created 2026-07-16 (CEST, UTC+02:00) with assistance from
%   Claude (Anthropic), model Claude Opus 4.8.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-193 (a Size contradicting an explicit M is refused).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

arguments
    M
end
arguments (Repeating)
    varargin
end
[opt, dataPairs] = lsqvce.internal.optionsEntry("traceEstimate", ["ProbeBlock"], varargin);
data = dataArguments(dataPairs{:});
opt.ProbeBlock = data.ProbeBlock;   % data beside the choices (never stamped)
    narginchk(1, inf);

    dist = lower(char(opt.Distribution));

    isHandle = isa(M, 'function_handle');
    if ~isHandle
        validateattributes(M, {'numeric'}, {'2d'}, mfilename, 'M', 1);
        if size(M,1) ~= size(M,2)
            error('lsqvce:traceEstimate:notSquare', ...
                  'M must be square (got %d x %d).', size(M,1), size(M,2));
        end
    end

    % ---- determine P (matrix dimension) ----------------------------------
    if ~isempty(opt.ProbeBlock)
        P = size(opt.ProbeBlock, 1);
    elseif ~isHandle
        P = size(M, 1);
    elseif ~isempty(opt.Size)
        P = opt.Size;
    else
        error('lsqvce:traceEstimate:needSize', ...
              ['When M is a function handle and no ''ProbeBlock'' is supplied, ' ...
               'give the matrix dimension via ''Size''.']);
    end
    % WP-193: an explicit M's Size was ignored unchecked (Size 3 on a 5 x 5 M
    % returned trace of the 5 x 5) -- every source of P must agree.
    if ~isHandle && size(M, 1) ~= P
        error('lsqvce:traceEstimate:sizeMismatch', ...
              'M is %d x %d but the ''ProbeBlock'' has %d rows.', size(M, 1), size(M, 2), P);
    end
    if ~isempty(opt.Size) && opt.Size ~= P
        error('lsqvce:traceEstimate:sizeMismatch', ...
              '''Size'' (%g) disagrees with the matrix dimension P = %d (%s).', ...
              opt.Size, P, sourceOfP(opt.ProbeBlock));
    end

    % ---- build (or accept) the RAW probe block, then normalise -----------
    %   Ellmer eq. 6.5.40: entries +1/-1, prob 1/2 (Rademacher).
    %   eq. 6.5.43: Zbar = Z / sqrt(Z) so that trace(Zbar' X Zbar) estimates
    %   trace(X) directly (the 1/Z of eq. 6.5.39 is folded into Zbar).
    if ~isempty(opt.ProbeBlock)
        rawZ = opt.ProbeBlock;
        Z    = size(rawZ, 2);
    else
        Z = opt.NumProbes;
        % WP-36 (fixes F-06): the ONE generator. Before the fix, an empty
        % seed drew from -- and ADVANCED -- the global stream (the comment
        % claimed otherwise), and this function used the 2*randi-1
        % Rademacher recipe while the other callers used sign(randn): a
        % SEEDED trace therefore reproduces here but its realisation
        % differs from pre-WP-36 values (documented; the estimator is
        % unbiased under either recipe).
        rawZ = probeMatrix(P, Z, dist, opt.TraceSeed);
    end
    Zbar = rawZ / sqrt(Z);

    % ---- apply the operator: Y = M * Zbar --------------------------------
    if isHandle
        Y = M(Zbar);
        if ~isequal(size(Y), size(Zbar))
            error('lsqvce:traceEstimate:badOperator', ...
                  ['The operator returned a %s block; expected %d x %d ' ...
                   '(= size of the probe block).'], ...
                   mat2str(size(Y)), size(Zbar,1), size(Zbar,2));
        end
    else
        Y = M * Zbar;
    end

    % ---- the estimate: trace(Zbar' M Zbar) = sum of the per-probe forms ---
    %   perProbeBar(z) = Zbar(:,z)' * Y(:,z);  their SUM is trace(Zbar'*M*Zbar).
    perProbeBar = sum(Zbar .* Y, 1);      % 1 x Z, each already divided by Z
    t = sum(perProbeBar);

    % Un-normalised per-probe quadratic forms q_z = z' M z (eq. 6.5.39 summands),
    % recovered as perProbeBar * Z. Their sample scatter gives the MC error.
    perProbe = perProbeBar * Z;

    if nargout > 1
        info = struct();
        info.t        = t;
        info.perProbe = perProbe;
        info.Z        = Z;
        info.P        = P;
        info.distribution = dist;
        if Z >= 2
            % t = mean(perProbe); se of the mean = std(perProbe)/sqrt(Z).
            info.se = std(perProbe) / sqrt(Z);
        else
            info.se = NaN;
        end
        if t ~= 0
            info.relSE = info.se / abs(t);
        else
            info.relSE = NaN;
        end
    end
end

%==========================================================================
function s = sourceOfP(probeBlock)
%SOURCEOFP  Where P came from, for the sizeMismatch message (WP-193).
    if isempty(probeBlock), s = 'the size of M'; else, s = 'the ''ProbeBlock'' row count'; end
end

function data = dataArguments(data)
% The data this function takes by name: what is no option (options standard, section 2);
% arrays that grow with the data are data (they are never stamped).
arguments
    data.ProbeBlock double = []
end
end
