classdef ReducedContribution
%LSQVCE.ENGINE.REDUCEDCONTRIBUTION  One system's contribution after pre-elimination.
%
%   The Schur complement of a system, ready to be merged into the global
%   accumulator. Immutable by design: once a system has been reduced, its
%   contribution is fixed.
%
%   PROPERTIES
%     N     nc x nc  Ncc - Nlc'*inv(Nll)*Nlc      reduced normal matrix
%     n     nc x 1   rhsC - Nlc'*inv(Nll)*rhsL    reduced right-hand side
%     ltl   scalar   l'l - rhsL'*inv(Nll)*rhsL    reduced residual mass
%                    (rhsC = A'Pl and rhsL = B'Pl are right-hand-side VECTORS;
%                    nc and nl are the common and local counts)
%     r     scalar   m - nl                       redundancy contributed: observations
%                                                  minus locals
%     ltlMass scalar l'l BEFORE the reduction (WP-151, S2): the mass the
%                    reduced ltl was subtracted from -- what a cancellation
%                    guard downstream must compare the final v'Pv with. The
%                    Schur step's l'l - rhsL' inv(Nll) rhsL loses the digits when
%                    the locals absorb a large signal, and ltl alone cannot
%                    show it (v'Pv -7.8 % at 1e7 sigma, +1000 % at 1e8, no
%                    warning). Defaults to ltl (a contribution not reduced)
%     Rows  k x (nc+1) | []  the SAME contribution as square-root rows
%                    [R22 r2; 0 rho] (LSQVCE.ENGINE.QRSYSTEM.reducedRows):
%                    Rows'Rows = [N n; n' ltl]. Given, QRSystem.merge stacks
%                    them and never touches N (R7 WP-112, R7-03); N, n, ltl
%                    are then derived from them, for the normal backend and
%                    the diagnostics.
%     colMass nc x 1 | []  each common column's sum of squares BEFORE the
%                    reduction (WP-183): the scale of QRSystem's rank
%                    decision. A common column the locals absorb whole (a
%                    datum) is rounding noise after the reduction, and its
%                    pivot measured against that noise reads O(1). [] when the
%                    producer does not know it (QRSystem then uses the rows'
%                    own mass)
%
%   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION(N, n, ltl, r)
%   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION(N, n, ltl, r, [], ltlMass)
%   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION([], [], [], r, Rows)
%   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION(..., Rows, ltlMass, colMass)
%   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION.FROMNORMALS(N, n, ltl, r, ltlMass, colMass)
%   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION.FROMROWS(r, Rows, ltlMass, colMass)
%       the two forms by name, without [] placeholders (ltlMass, colMass optional)
%
%   ltl IS NOT OPTIONAL
%     It carries the residual sum of squares of the pre-eliminated system. Both
%     backends must inject it: LSQVCE.ENGINE.NORMALEQSYSTEM adds it to its scalar
%     accumulator, LSQVCE.ENGINE.QRSYSTEM appends sqrt(ltl - ||rhs||^2) as an extra
%     pseudo-observation row. Drop it and sigma0 collapses toward zero while
%     the parameters still look fine.
%
%   ACCURACY
%     A container: it stores what its producer reduced, and from Rows forms
%     N = Rc'Rc, n = Rc'rv, ltl = rv'rv (N symmetrised), products of the
%     factor with no subtraction. No precision test pins it alone; end to end
%     the reduced x_c equals the monolithic joint solve to 1e-9 relative
%     (test_precision (testPreeliminationEqualsJointSolve)), and the carried
%     ltl keeps sigma0 at 1 within 0.07 (test_precision
%     (testQrMergeFoldKeepsTheResidualMass)). Both run the QR backend without
%     regularisation, which builds this from Rows
%     (LSQVCE.ENGINE.BLOCKACCUMULATOR, preeliminate; traced in WP-140); the
%     normal backend's (N, n, ltl) form matches it to 1e-8 relative in x and
%     1e-7 in sigma0 (test_precision (testBackendsAgreeWhenWellConditioned)).
%     WP-139, WP-140.
%
%   ERRORS
%     lsqvce:ReducedContribution:notSquare     the contribution block is not square
%     lsqvce:ReducedContribution:sizeMismatch  it disagrees with the common block
%
%   See also LSQVCE.ENGINE.BLOCKACCUMULATOR, LSQVCE.ENGINE.QRSYSTEM, LSQVCE.ENGINE.NORMALEQSYSTEM
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-002, D-004; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties (SetAccess = immutable)
        N       % reduced normal matrix
        n       % reduced right-hand side
        ltl     % reduced residual mass
        r       % redundancy contributed (observations minus locals)
        Rows = []  % the square-root form, or [] (R7 WP-112)
        ltlMass    % l'l before the reduction (WP-151): the cancellation guard's scale
        colMass = []  % each common column's sum of squares before the reduction (WP-183),
                      % the QR rank decision's scale; [] = unknown
    end

    methods
        function o = ReducedContribution(N, n, ltl, r, Rows, ltlMass, colMass)
            narginchk(4,7);
            if nargin >= 5 && ~isempty(Rows)
                o.Rows = Rows;
                Rc  = Rows(:, 1:end-1);  rv = Rows(:, end);
                N   = Rc.' * Rc;  N = (N + N.')/2;
                n   = Rc.' * rv;
                ltl = rv.' * rv;
            end
            if size(N,1) ~= size(N,2)
                error('lsqvce:ReducedContribution:notSquare', 'N must be square.');
            end
            if numel(n) ~= size(N,1)
                error('lsqvce:ReducedContribution:sizeMismatch', ...
                      'N is %dx%d but n has %d elements.', size(N,1), size(N,2), numel(n));
            end
            o.N   = N;
            o.n   = n(:);
            o.ltl = ltl;
            o.r = r;
            o.ltlMass = ltl;
            if nargin >= 6 && ~isempty(ltlMass), o.ltlMass = max(ltlMass, ltl); end
            if nargin >= 7, o.colMass = colMass(:); end
        end
    end

    methods (Static)
        function c = fromNormals(N, n, ltl, r, ltlMass, colMass)
        %FROMNORMALS  A contribution in normal form (N, n, ltl), no Rows.
        %   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION.FROMNORMALS(N, n, ltl, r)
        %   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION.FROMNORMALS(..., ltlMass, colMass)
        %   ltlMass [] = ltl; colMass omitted = []. The constructor with Rows = [].
            if nargin < 5, ltlMass = []; end
            if nargin < 6
                c = lsqvce.engine.ReducedContribution(N, n, ltl, r, [], ltlMass);
            else
                c = lsqvce.engine.ReducedContribution(N, n, ltl, r, [], ltlMass, colMass);
            end
        end

        function c = fromRows(r, Rows, ltlMass, colMass)
        %FROMROWS  A contribution as square-root rows [Rc rv]; N, n, ltl derived.
        %   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION.FROMROWS(r, Rows)
        %   c = LSQVCE.ENGINE.REDUCEDCONTRIBUTION.FROMROWS(r, Rows, ltlMass, colMass)
        %   ltlMass [] = the derived ltl; colMass omitted = []. The constructor
        %   with N, n, ltl = [].
            if nargin < 3, ltlMass = []; end
            if nargin < 4
                c = lsqvce.engine.ReducedContribution([], [], [], r, Rows, ltlMass);
            else
                c = lsqvce.engine.ReducedContribution([], [], [], r, Rows, ltlMass, colMass);
            end
        end
    end
end
