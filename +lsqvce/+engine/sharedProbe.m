function out = sharedProbe(U, opt)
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
%     'Seed'      1x1 int|[]   RNG seed for reproducible probes (default []).
%                              Empty: a seed is drawn ONCE from the package's
%                              private session stream (probeMatrix contract,
%                              WP-36). Either way a private RandStream is used
%                              and the global RNG is
%                              never disturbed.
%     'Probes'    P x Z double a FIXED raw +1/-1 probe BLOCK Zraw to use instead
%                              of drawing one (normalisation is applied here);
%                              Z is its column count. NOTE: here 'Probes' is a
%                              P-by-Z MATRIX and the count is 'NumProbes'; in
%                              REDUNDANCY, VCE and STREAMCONTRIBUTION 'Probes' is
%                              the count Z. Overrides 'NumProbes'/'Seed'.
%     'Distribution' char      'rademacher' (default) | 'gaussian'
%
%   OUTPUT
%     out   1x1 struct
%       .UiZ     P x Z double   U^-1 * Zbar, the shared block to pass around
%       .Zbar    P x Z double   the normalised probe block itself
%       .probes  1x1            Z, the probe COUNT actually used (not a block)
%       .P       1x1            parameter count
%
%   QR NOTE
%     With the QR backend the triangular factor R of the whitened [A l] already
%     satisfies N = R'*R, so R IS Ellmer's U -- pass it directly and skip forming
%     and re-factoring N. That is strictly better conditioned than chol(A'A).
%
%   EXAMPLE
%     sp  = lsqvce.engine.sharedProbe(U, 'NumProbes', 100, 'Seed', 42);
%     for each arc
%         r = lsqvce.kernel.redundancyLags(Abar, W, sp.UiZ, ebar, 60);   % reuse sp.UiZ
%     end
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
%     lsqvce:sharedProbe:notSquare  U is not square
%     lsqvce:sharedProbe:badProbes  the 'Probes' block's row count is not P
%                                   (U's size)
%
%   See also LSQVCE.KERNEL.REDUNDANCYLAGS, LSQVCE.ENGINE.TRACEESTIMATE,
%            LSQVCE.ENGINE.STREAMCONTRIBUTION
%
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, every number traced to the test that pins it. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-39 stage (b) (F-07): typed
%   `arguments` signature, canonical UpperCamelCase option names (legacy
%   casings keep matching; enum VALUES case-sensitive lowercase). With
%   assistance from Claude (Anthropic), model Claude Fable 5.
%   Created 2026-07-18 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
%   model Claude Opus 4.8.
%   Updated 2026-08-19 (CEST, UTC+02:00), WP-36 (fixes F-06): probes come
%   from the ONE private generator probeMatrix (empty seed = private
%   session-stream draw, global RNG untouched; seeded realisations
%   unchanged). With assistance from Claude (Anthropic), model Claude
%   Fable 5.
%   Moved 2026-09-01 (CEST, UTC+02:00) into +lsqvce/+engine (R4 decision R4-D1,
%   WP-64a): the ENGINE tier leaves the USER surface; every qualified
%   reference was rewritten mechanically by docs_src/refactor_tiers.py.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-020, D-001,
%   E-017): the raw matrix Zraw and the count Z told apart, 'Probes' stated as a
%   P-by-Z probe BLOCK, badProbes' and notSquare's causes from the code. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
arguments
    U (:,:) double
    opt.NumProbes (1,1) double {mustBeInteger, mustBePositive} = 100
    opt.Seed double {mustBeScalarOrEmpty} = []
    opt.Probes double = []
    opt.Distribution (1,1) string {mustBeMember(opt.Distribution, ["rademacher","gaussian"])} = "rademacher"
end

    % WP-39 stage (b): typed `arguments` signature (canonical UpperCamel:
    % NumProbes, Seed, Probes, Distribution -- legacy lowercase keeps
    % matching, MATLAB NV semantics; enum VALUES case-sensitive lowercase).
    o = struct('numProbes', opt.NumProbes, 'seed', opt.Seed, ...
               'probes', opt.Probes, 'distribution', char(opt.Distribution));

    P = size(U, 1);
    if size(U, 2) ~= P
        error('lsqvce:sharedProbe:notSquare', ...
              'U must be square (got %d x %d).', P, size(U, 2));
    end

    if ~isempty(o.probes)
        raw = o.probes;
        if size(raw, 1) ~= P
            error('lsqvce:sharedProbe:badProbes', ...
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

    out = struct('UiZ', UiZ, 'Zbar', Zbar, 'probes', Z, 'P', P);
end

