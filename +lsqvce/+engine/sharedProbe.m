function out = sharedProbe(U, varargin)
%LSQVCE.ENGINE.SHAREDPROBE  The once-per-iteration shared probe block UiZ = U^-1*Zbar.
%
%   out = LSQVCE.ENGINE.SHAREDPROBE(U)
%   out = LSQVCE.ENGINE.SHAREDPROBE(U, 'Name', value, ...)
%
%   Builds the single most-reused object in Ellmer's (2018) stochastic-model
%   estimation: the triangular solve U^-1 * Zbar of a Rademacher probe block
%   against the factored normal matrix N = U'*U.
%
%   WHY THIS IS ITS OWN FUNCTION (Ellmer p. 69, eq. 6.5.48)
%     U comes from the ACCUMULATED normal equations, so it is IDENTICAL for every
%     short arc in the iteration. Ellmer's central optimisation is to solve
%     U^-1 Zbar ONCE and reuse it for all arcs, all lags, and (eq. 6.5.61) the
%     geophysical redundancy too. Recomputing it per arc would dominate the cost.
%     Build it once at the top of each outer iteration and pass it down.
%
%   NORMALISATION
%     Zbar = Zraw / sqrt(Z) with Zraw the P x Z RAW +1/-1 Rademacher matrix and
%     Z its column count, the probe count (eq. 6.5.43; Ellmer writes the matrix
%     as Z too), the same convention as LSQVCE.ENGINE.TRACEESTIMATE, so that
%     trace(X) ~ trace(Zbar' X Zbar) is unbiased.
%
%   INPUT
%     U    P x P double   upper-triangular factor of the normal matrix, N = U'*U
%                         (e.g. chol(N), or the QR triangular factor R of the
%                         whitened [A l], which IS this U -- see the note below).
%
%   OPTIONS (Name/Value)
%   (WP-39 stage (b): canonical UpperCamelCase names below; legacy
%   casings still match -- MATLAB NV semantics -- and enum VALUES are
%   case-sensitive lowercase.)
%     'NumProbes' 1x1 int      Z, number of probes (default 100, Ellmer's value)
%     'TraceSeed' 1x1 int|[]   RNG seed for reproducible probes (default []).
%                              Empty: a seed is drawn ONCE from the package's
%                              private session stream (probeMatrix contract,
%                              WP-36). Either way a private RandStream is used
%                              and the global RNG is
%                              never disturbed.
%     'ProbeBlock' P x Z double a FIXED raw +1/-1 probe BLOCK Zraw to use
%                              instead of drawing one (normalisation is applied
%                              here); Z is its column count. The probe COUNT is
%                              'NumProbes', as everywhere in the toolbox.
%                              Overrides 'NumProbes'/'TraceSeed'.
%     'Distribution' char      'rademacher' (default) | 'gaussian'
%
%   OUTPUT
%     out   1x1 struct
%       .UiZ     P x Z double   U^-1 * Zbar, the shared block to pass around
%       .Zbar    P x Z double   the normalised probe block itself
%       .numProbes 1x1          Z, the probe COUNT actually used (not a block)
%       .P       1x1            parameter count
%
%   QR NOTE
%     With the QR backend the triangular factor R of the whitened [A l] already
%     satisfies N = R'*R, so R IS Ellmer's U -- pass it directly and skip forming
%     and re-factoring N. That is strictly better conditioned than chol(A'A).
%
%   EXAMPLE
%     P = 5;  Abar = {randn(80, P), randn(80, P), randn(80, P)};   % three white arcs
%     U   = chol(Abar{1}'*Abar{1} + Abar{2}'*Abar{2} + Abar{3}'*Abar{3});   % N = U'*U
%     sp  = lsqvce.engine.sharedProbe(U, 'NumProbes', 100, 'TraceSeed', 42);    % ONCE per iteration
%     s0  = zeros(1, 3);
%     for k = 1:3                                                % reuse sp.UiZ on every arc
%         r = lsqvce.kernel.redundancyLags(Abar{k}, eye(80), sp.UiZ, [], 10);   % W = chol(I)
%         s0(k) = r.s(1);                                        % the arc's redundancy
%     end
%     % sum(s0) ~ 3*80 - P, up to the probe noise
%
%   ACCURACY
%     Exact construction: every Rademacher entry of Zbar is +-1/sqrt(Z) to
%     1e-12 and UiZ solves U * UiZ = Zbar to 1e-10 (test_ellmer
%     (test_sharedProbe_rademacher_normalisation,
%     test_sharedProbe_shapes_and_solve)); a fixed seed reproduces it bitwise.
%     The traces built on it are Monte-Carlo estimates, scatter ~ 1/sqrt(Z):
%     at Z = 20000 the probed redundancy matrix is within 0.05 of the exact one
%     (test_ellmer (test_redundancyLags_Rbar_converges_to_exact)). WP-139.
%
%   ERRORS
%     lsqvce:sharedProbe:notSquare      U is not square
%     lsqvce:sharedProbe:badProbeBlock  the 'ProbeBlock' row count is not P
%                                       (U's size)
%
%   See also LSQVCE.KERNEL.REDUNDANCYLAGS, LSQVCE.ENGINE.TRACEESTIMATE,
%            LSQVCE.ENGINE.STREAMCONTRIBUTION
%
%   Created 2026-07-18 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
%   model Claude Opus 4.8.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-001, A-018, D-004; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
arguments
    U (:,:) double
end
arguments (Repeating)
    varargin
end
[opt, dataPairs] = lsqvce.internal.optionsEntry("sharedProbe", ["ProbeBlock"], varargin);
data = dataArguments(dataPairs{:});
opt.ProbeBlock = data.ProbeBlock;   % data beside the choices (never stamped)
    o = struct('numProbes', opt.NumProbes, 'seed', opt.TraceSeed, ...
               'probeBlock', opt.ProbeBlock, 'distribution', char(opt.Distribution));

    P = size(U, 1);
    if size(U, 2) ~= P
        error('lsqvce:sharedProbe:notSquare', ...
              'U must be square (got %d x %d).', P, size(U, 2));
    end

    if ~isempty(o.probeBlock)
        raw = o.probeBlock;
        if size(raw, 1) ~= P
            error('lsqvce:sharedProbe:badProbeBlock', ...
                  'The supplied probe block has %d rows but U is %d x %d.', ...
                  size(raw, 1), P, P);
        end
        Z = size(raw, 2);
    else
        Z = o.numProbes;
        % WP-36 (fixes F-06): the ONE generator; empty seed = a private
        % session-stream draw, the global RNG is never touched.
        raw = probeMatrix(P, Z, o.distribution, o.seed);
    end

    Zbar = raw / sqrt(Z);                    % eq. 6.5.43 normalisation
    UiZ  = U \ Zbar;                         % the shared triangular solve

    out = struct('UiZ', UiZ, 'Zbar', Zbar, 'numProbes', Z, 'P', P);
end

function data = dataArguments(data)
% The data this function takes by name: what is no option (options standard, section 2);
% arrays that grow with the data are data (they are never stamped).
arguments
    data.ProbeBlock double = []
end
end
