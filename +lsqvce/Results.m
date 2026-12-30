classdef Results < handle
%LSQVCE.RESULTS  The outcome of a recovery: solution, diagnostics, provenance.
%   R = lsqvce.Results(sol, D, acc, diagSol, batchFcn, nBatch, systems)
%   R = lsqvce.Results(sol, D, acc, diagSol, batchFcn, nBatch, systems, meta)
%
%   Returned by every driver LSQVCE.FIT dispatches to -- LSQVCE.ENGINE.ADJUSTBLOCK,
%   ADJUSTVCEJOINT, ADJUSTROBUST, ADJUSTNONLINEAR. It gathers
%   everything a user needs to read and judge an adjustment in one object, and
%   keeps the lower layers reachable for experts. You rarely construct it
%   yourself; you receive it from lsqvce.fit and call R.report().
%
%   PROPERTIES (read-only)
%     x          nc x 1   double   Common-parameter estimate (the field).
%     sigma0     1x1      double   A-posteriori standard deviation of unit
%                                  weight, sqrt(sol.s0sq) (global; a std, not
%                                  a variance).
%     stopReason 1x1      string   Why the loop stopped: "single" |
%                                  "converged" | "maxPasses" | "userStop" |
%                                  "diverged" (Gauss-Newton) | "noiseFloor"
%                                  (Gauss-Newton or IRLS stopped at the
%                                  floor its arithmetic resolves; R.noise
%                                  .floorSigma). Convergence
%                                  failure is a RESULT: the last pass is
%                                  returned with its covariance and one warning.
%     converged  1x1      logical  Did the pipeline converge? (true for a single
%                                  solve; set by the iterative engines.)
%     diag       1x1      struct   Per-observation diagnostics (LSQVCE.ENGINE.VERDICT.DIAGNOSE):
%                                  redundancy, leverage, w-tests, MDB, ...
%     history    struct           Per-iteration record, in one of TWO shapes:
%                                  empty for a single solve;
%                                  1x1 under Estimate "noise"
%                                  (LSQVCE.ENGINE.ADJUSTVCEJOINT): one row per
%                                  pass inside each field -- .maxDev .levelDev
%                                  .binRatio .xStep (nPass x 1), .S (nPass x bins),
%                                  .sigma .white .whitePval (nPass x streams,
%                                  columns in the order of .streams), .skips,
%                                  .nIter, and under Robust the per-pass
%                                  .robustScale (one column per stream) .nDown
%                                  .nZero;
%                                  1 x nPass, one element per pass, for the
%                                  stand-alone IRLS (LSQVCE.ENGINE.ADJUSTROBUST:
%                                  .pass .scale .dx .nDown .nZero, and .factor
%                                  .keys on the last pass) and for Gauss-Newton
%                                  (LSQVCE.ENGINE.ADJUSTNONLINEAR: .pass .vPv
%                                  .dxRel .lambda .accepted, rejected steps
%                                  included).
%     noise      1x1      struct   Fitted noise models per stream (empty until
%                                  the variance-component loop populates it):
%                                  .stream (keys) .model{k} (.sigma the level,
%                                  .C the law's ACV) .S (the law: the bin
%                                  spectrum, LSQVCE.KERNEL.HATACV) .Sgroups /
%                                  .Cgroups (one per pool group)
%                                  .priors .priorHistory, .checks (the
%                                  model checks after convergence), and
%                                  .robust (.influence, .scale per stream,
%                                  .streams, .factor ONE PER EPOCH in sweep
%                                  order, .keys, .truncation, .frozen; empty
%                                  fields under "none"). The stand-alone IRLS
%                                  (Robust without Estimate "noise") fills
%                                  .influence .scale .floorSigma at the TOP
%                                  level instead (R.noise.influence, not
%                                  R.noise.robust.influence).
%     sol        1x1      struct   Raw output of acc.solve() (.x, .sigma0, ...).
%     acc        1x1      lsqvce.engine.BlockAccumulator   The accumulator (drop here
%                                  to re-solve, inspect blocks, get residuals).
%     source     1x1      struct   Bridged solution from LSQVCE.ENGINE.VERDICT.SOURCE.
%     batchFcn   1x1      function_handle   Re-reader used by LSQVCE.ENGINE.VERDICT.DIAGNOSE.
%     nBatch     1x1      double   Batch count from the bridge.
%     systems    1xM      struct   The resolved system specs (sysID/nl/dayList).
%     meta       1x1      struct   Run provenance. Field list is
%                                  ADD-ONLY across versions, never renamed:
%                                  .toolboxVersion 1xK char  from Contents.m,
%                                                  the ONE version source
%                                  .matlabRelease  1xK char  version('-release')
%                                  .createdUTC     1xK char  ISO 8601, trailing Z
%                                  .seeds          1x1 struct every RNG seed the
%                                                  run resolved (struct() when
%                                                  none; a resolved-but-unset
%                                                  seed is stored as [])
%                                  .options        1x1 struct the RESOLVED
%                                                  options the run actually used
%                                  .warnings       every warning identifier
%                                                  the run raised
%                                  A bare construction (7 arguments) gets a
%                                  meta with empty seeds/options -- the field
%                                  is never missing.
%
%   METHODS
%     V = R.report(Name,Value,...)   Print/return the level-0..4 verdict
%                                    (LSQVCE.REPORT); options pass straight through.
%     r = R.redundancy()             Total redundancy sum(r_i) = n - u.
%     res = R.residuals(Name,Value)  Raw and whitened residuals by a second data
%                                    pass (options and fields: R.residuals help).
%     C = R.contributions()          Every (system, day)'s reduced contribution under
%                                    the run's final weights, for
%                                    LSQVCE.SOLVECONTRIBUTIONS (a bootstrap over days)
%                                    and LSQVCE.SOLVELINKEDDAYS.
%     res = R.linkedResiduals(L)     The residuals of LSQVCE.SOLVELINKEDDAYS' solution L.
%     con = R.contribution(...)      Per-group information share.
%     T = R.convergence(Name,Value)  Per-ITERATION trajectory: when the loop
%                                    settled (needs .history).
%     F = R.compare(Rred)            Nested-model F test against a reduced fit.
%     S = R.systematic(Name,Value)   Unmodelled signal in the residuals: Ljung-Box,
%                                    runs, binned means.
%     [D, REJ, sol] = R.snoop(...)   Iterative data snooping; R is not changed.
%     T = R.reliability()            Per-observation r, w, MDB and (w, r) quadrant.
%     E = R.ellipse(i, j, ...)       Confidence ellipse of the parameter pair (i, j).
%     fh = R.plot(kind)              "residuals" | "contribution" | "psd" | "convergence"
%                                    (one figure per question, nothing exported).
%   STREAM KEYS. A stream is named "<system key>|<stream name>": the system
%   key is x<Id> for a numeric Id, the character itself for a character Id,
%   x<k> for the k-th system without Id (LSQVCE.TASKDEFINITION, addSystem Id);
%   the stream name is the addStream name. R.plot("residuals", Stream=)
%   matches the key EXACTLY; R.convergence(Stream=) and R.plot("convergence",
%   Stream=) keep every key that CONTAINS the text. A Stream that matches no
%   key is refused (lsqvce:Results:unknownStream), never widened to every
%   stream.
%     T = R.toTable(task)            One table of every parameter of a lsqvce.TaskDefinition:
%                                    System, Name, Scope, Day, Arc, Estimate, Std (WP-161)
%     T = R.summary()                Per-STREAM final state: sigma, AR order,
%                                    whiteness (needs .history).
%     T = R.coefficients(Alpha=a)    The estimates as a table with formal
%                                    errors and (1-a) confidence bounds
%                                    (default a = 0.05).
%     disp(R)                        One-screen summary.
%
%   THE TWO ITERATION READERS ARE COMPLEMENTARY. convergence() reduces across
%   STREAMS (one row per pass); summary() reduces across PASSES (one row per
%   stream). A converged loop can still hide a single stream that never
%   whitened -- the per-pass view reports the worst p-value without naming it.
%
%   EXAMPLE
%     A = [ones(60, 1), (1:60).' / 60];  l = A * [2; 0.5] + 0.1 * randn(60, 1);
%     R = lsqvce.fit(lsqvce.TaskDefinition.fromMatrices(A, l, Weights=100 * ones(60, 1)));
%     R.report();                            % the verdict, levels 0-4
%     if ~R.converged, warning('my:fit:notConverged', 'stopped: %s', R.stopReason); end
%     x = R.x;   s0 = R.sigma0;              % s0 near 1: the weights 1 / 0.1^2 fit the noise
%
%   ERRORS
%     lsqvce:Results:noVPv          compare() on a Results without a finite v'Pv
%     lsqvce:Results:noHistory      convergence() / summary() / plot("convergence")
%                                   on a Results without the noise loop's
%                                   per-stream history: a single solve, or a
%                                   stand-alone Robust / Nonlinear run (their
%                                   passes are R.history, one record each --
%                                   WP-135); use Estimate = "noise"
%     lsqvce:Results:noCovariance   coefficients() on a Results whose sol
%                                   carries no Cxx
%     lsqvce:Results:noTests        report()/systematic()/snoop()/reliability()/ellipse() on a
%                                   fit with Diagnostics.Test "none"
%     lsqvce:Results:noAccumulator  residuals()/contribution() on a Results
%                                   built without an accumulator (by hand;
%                                   every task kind of lsqvce.fit carries one)
%     lsqvce:Results:noPerObservation reliability() on a fit whose diagnostics
%                                   kept no per-observation vectors
%     lsqvce:Results:badPlotKind    plot() with an unknown kind
%     lsqvce:Results:unknownStream  a Stream that matches no stream key:
%                                   convergence() / plot("convergence") (no key
%                                   contains it, WP-193), plot("residuals") (no
%                                   key equals it, WP-196)
%     lsqvce:Results:tableMismatch  toTable() with a declaration that is not
%                                   the one this Results came from
%     lsqvce:Results:compareEstimatedWeights  compare() on fits whose weights
%                                   were estimated (one fixed weighting needed)
%     lsqvce:Results:contributionsNonlinear   contributions() of a
%                                   Gauss-Newton run
%     lsqvce:Results:contributionsInconsistent contributions() whose days'
%                                   redundancies do not add up to the run's
%     lsqvce:Results:notLinked      linkedResiduals() of a struct that is not
%                                   lsqvce.solveLinkedDays' for this run
%
%   ACCURACY
%     Results adds no numerics: x and sigma0 are the engine's (sigma0 is the
%     A-POSTERIORI std of unit weight; sol.Cxx the covariance scaled by it --
%     the streaming contract every producer must establish; a v'Pv the
%     backend refused as cancelled is the verdict's residual pass,
%     LSQVCE.ENGINE.VERDICT.SUPERSEDE),
%     report() is lsqvce.report on .diag, coefficients() is arithmetic on x
%     and diag(Cxx) with the two-sided Student-t critical value on sol.r
%     (lsqvce.kernel.stat.tCrit; the normal z only without a positive
%     sol.r), t(0.975, 5) to 1e-12 relative (R.coefficients help).
%
%   See also LSQVCE.FIT, LSQVCE.ENGINE.ADJUSTBLOCK, LSQVCE.ENGINE.ADJUSTVCEJOINT, LSQVCE.REPORT,
%            LSQVCE.ENGINE.VERDICT, LSQVCE.ENGINE.BLOCKACCUMULATOR
%
%   Created 2026-07-16 12:20 (CEST, UTC+02:00) with assistance from
%   Claude (Anthropic), model Claude Opus 4.8.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-196 (a residuals Stream that matches no key is unknownStream).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-21 (UTC), WP-209 (compare: FileID / ShowOnScreen, ci-admin R8; 10.1.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties (SetAccess = immutable)
        x
        sigma0
        sol
        diag
        acc
        source
        batchFcn
        nBatch
        systems
        meta       % WP-44: run provenance (see the PROPERTIES help block)
    end
    properties (SetAccess = private)
        converged  = true;     % single solve is, by definition, done
        stopReason = "single"; % R5 M1: WHY the loop stopped -- "single" (one
                               % solve, nothing iterated), "converged" (every
                               % criterion met), "maxPasses" (budget exhausted;
                               % the last pass is returned WITH a warning),
                               % "userStop" (Options.OnPass returned false, R5 M5),
                               % "diverged" (Gauss-Newton found no downhill step, WP-130)
                               % "noiseFloor" (Gauss-Newton, WP-166, or IRLS, WP-174:
                               % stopped at the floor of its own arithmetic)
        history    = struct([]);
        noise      = struct([]);
    end

    methods
        function obj = Results(sol, D, acc, diagSol, batchFcn, nBatch, systems, meta)
        %RESULTS  Construct a Results wrapper around a solve + diagnostics (see header).
            narginchk(7, 8);
            if nargin < 8
                % A bare construction still carries provenance -- composed by
                % the ONE builder with empty seeds/options (WP-44 robustness
                % promise: never a missing meta, never a missing field).
                meta = lsqvce.engine.runMeta(struct(), struct());
            end
            % WP-149: a refused v'Pv (s0sq, sigma0, Cxx NaN) is replaced by
            % the verdict's residual pass, for every producer at once
            sol          = lsqvce.engine.verdict.supersede(sol, D, acc);
            obj.sol      = sol;
            obj.x        = sol.x(:);
            obj.sigma0   = sol.sigma0;
            obj.diag     = D;
            obj.acc      = acc;
            obj.source   = diagSol;
            obj.batchFcn = batchFcn;
            obj.nBatch   = nBatch;
            obj.systems  = systems;
            obj.meta     = meta;
        end

        function V = report(obj, varargin)
        %REPORT  Judge the adjustment in words (LSQVCE.REPORT), levels 0-4.
        %   Forwards the run provenance so the printed level-0 block carries
        %   the one provenance line (WP-44), and the LOOP STATE so level 1 can
        %   say whether the stochastic model settled (R6 WP-99: every number
        %   from level 1 down rests on those weights). A single solve reports
        %   stopReason "single" and report() then says nothing about it. User
        %   options pass through and a user-supplied 'Provenance' / 'Iteration'
        %   would win (last-match NV semantics). A robust run also forwards its
        %   influence (Iteration.influence), so the verdict says the sigma0 and
        %   covariance are those of the reweighted problem (R7-18; updated
        %   2026-10-10 with assistance from Claude (Anthropic), model Claude
        %   Opus 5.5).
            nPass = 1;                       % a single solve is one pass
            loop = 'noise';                  % the noise loop (adjustVCEjoint)
            h = obj.history;
            if ~isempty(h) && isfield(h, 'nIter')
                nPass = h.nIter;
            elseif ~isempty(h)
                % WP-125: the stand-alone IRLS and Gauss-Newton keep ONE record
                % per pass (a struct array) and no nIter -- count the records,
                % and name the loop that actually iterated. WP-138: by a code;
                % the report owns the wording (it branched on these labels)
                nPass = numel(h);
                if isfield(h, 'pass'), nPass = max([h.pass]); end   % GN records rejected steps too
                if isfield(h, 'lambda') || isfield(h, 'vPv')
                    loop = 'gaussNewton';
                else
                    loop = 'irls';
                end
            end
            it = struct('converged', obj.converged, 'stopReason', obj.stopReason, ...
                        'nIter', nPass, 'influence', '', 'loop', loop);
            % R7-18: a robust fit says so -- adjustRobust records the influence
            % in R.noise.influence, the joint loop's robust pass in R.noise.robust
            if isstruct(obj.noise) && isfield(obj.noise, 'influence')
                it.influence = char(obj.noise.influence);
            elseif isstruct(obj.noise) && isfield(obj.noise, 'robust') && ...
                    isstruct(obj.noise.robust) && isfield(obj.noise.robust, 'influence') && ...
                    ~strcmp(char(obj.noise.robust.influence), 'none')    % WP-131: the joint loop
                it.influence = char(obj.noise.robust.influence);          % records "none" too
            end
            obj.requireTests('report');
            V = lsqvce.report(obj.diag, 'Provenance', obj.meta, 'Iteration', it, ...
                              varargin{:});
        end

        function r = redundancy(obj)
        %REDUNDANCY  Total redundancy sum(r_i) = n - u, from the diagnostics.
            if isfield(obj.diag, 'r'),        r = sum(obj.diag.r(:));
            elseif isfield(obj.diag, 'redundancy'), r = sum(obj.diag.redundancy(:));
            else, r = NaN;
            end
        end

        function fh = plot(obj, kind, varargin)
        %PLOT  One figure per question, from the Results alone (R5 M5 5c).
        %   fh = R.plot("residuals")     whitened residual per stream vs time
        %   fh = R.plot("contribution")  information share per stream
        %   fh = R.plot("psd")           the estimated spectral shape(s), and the
        %                                per-stream level (Estimate "noise" only)
        %   fh = R.plot("convergence")   the pass record (shape change, whiteness)
        %   fh = R.plot(kind, Stream=key, Visible=false)
        %   Replaces the v4 plot hooks (plotPostSolve / plotPostModel,
        %   ShowSeconds / ExportDir): nothing is exported by the toolbox --
        %   the figure handle is returned; saveas / exportgraphics are yours.
        %
        %   INPUT   kind 1x1 string as above;  Stream '' | '<system key>|<stream name>'
        %           (STREAM KEYS in the class help): "residuals" matches it
        %           EXACTLY, "convergence" keeps the keys that CONTAIN it (as
        %           R.convergence); the other kinds ignore it;  Visible logical
        %           (default true)
        %   OUTPUT  fh 1x1 matlab.ui.Figure
        %   ERRORS  lsqvce:Results:badPlotKind   an unknown kind
        %           lsqvce:Results:unknownStream a Stream that matches no stream key
        %                                        (as above), raised before the figure
        %                                        opens
        %           lsqvce:Results:noHistory     "psd"/"convergence" on a single solve
        %           lsqvce:Results:noAccumulator "residuals"/"contribution" on a Results
        %                                        without an accumulator
        %
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-196 (residuals Stream: unknownStream, no figure).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
        arguments
            obj
            kind (1,1) string
        end
        arguments (Repeating)
            varargin
        end
        opt = lsqvce.internal.optionsEntry("Results_plot", string.empty, varargin);
            switch lower(char(kind))
                case 'residuals'
                    res = obj.residuals('Verbose', false);
                    panels = {};
                    for k = 1:numel(res.sys)
                        S = res.sys(k);
                        for j = 1:numel(S.obs)
                            key = lsqvce.util.streamKey(S.sysID, S.obs(j).obsType);
                            panels{end+1} = struct('key', key, 't', S.obs(j).t(:), 'w', S.obs(j).w(:)); %#ok<AGROW>
                        end
                    end
                    streamKeys = unique(cellfun(@(p) p.key, panels, 'UniformOutput', false), 'stable');
                    % WP-196: an unmatched Stream is refused BEFORE the figure
                    % opens (it raised badPlotKind and left the figure behind)
                    if strlength(opt.Stream) > 0
                        if ~any(strcmp(streamKeys, char(opt.Stream)))
                            error('lsqvce:Results:unknownStream', ...
                                  'Stream="%s" matches no stream key exactly; the keys are: %s.', ...
                                  opt.Stream, strjoin(streamKeys, ', '));
                        end
                        streamKeys = {char(opt.Stream)};
                    end
                    fh = figure('Visible', opt.Visible, 'Name', 'lsqvce: whitened residuals');
                    n = 0;
                    for k = 1:numel(streamKeys)
                        ax = subplot(numel(streamKeys), 1, k, 'Parent', fh);
                        sel = panels(strcmp(cellfun(@(p) p.key, panels, 'UniformOutput', false), streamKeys{k}));
                        hold(ax, 'on');
                        for j = 1:numel(sel), plot(ax, sel{j}.t, sel{j}.w, '.', 'MarkerSize', 3); end
                        hold(ax, 'off');  grid(ax, 'on');
                        ylabel(ax, 'w (whitened)');  title(ax, streamKeys{k}, 'Interpreter', 'none');
                        n = n + 1;
                    end
                    if n > 0, xlabel(ax, 't'); end
                case 'contribution'
                    con = obj.contribution();
                    fh = figure('Visible', opt.Visible, 'Name', 'lsqvce: contribution');
                    names = arrayfun(@(g) char(string(g.key)), con.group, 'UniformOutput', false);
                    ax = axes('Parent', fh);
                    bar(ax, [con.group.share]);
                    set(ax, 'XTick', 1:numel(names), 'XTickLabel', names, 'TickLabelInterpreter', 'none');
                    ylabel(ax, 'information share');  ylim(ax, [0 1]);  grid(ax, 'on');
                    title(ax, 'share of the common parameters per stream');
                case 'psd'
                    h = obj.requireHistory('plot("psd")');
                    fh = figure('Visible', opt.Visible, 'Name', 'lsqvce: estimated spectra');
                    ax = axes('Parent', fh);
                    if isfield(obj.noise, 'Sgroups') && ~isempty(obj.noise.Sgroups) && obj.noise.Sgroups.Count > 0
                        ks = obj.noise.Sgroups.keys;
                        % WP-144 (A3): under hold on, semilogy keeps the axes'
                        % scale -- the per-group spectra came out on a LINEAR axis
                        set(ax, 'YScale', 'log');
                        hold(ax, 'on');
                        for k = 1:numel(ks)
                            S = obj.noise.Sgroups(ks{k});  L = numel(S);     % the bins themselves (WP-111)
                            semilogy(ax, (0:L-1).' / (2*(L-1)), max(S, realmin), 'DisplayName', ks{k});
                        end
                        hold(ax, 'off');  legend(ax, 'Interpreter', 'none');
                    elseif isfield(h, 'S') && ~isempty(h.S)
                        semilogy(ax, linspace(0, 0.5, size(h.S, 2)), max(h.S(end, :), realmin));
                    else
                        error('lsqvce:Results:noHistory', 'No estimated spectrum on this Results.');
                    end
                    xlabel(ax, 'normalised frequency (cycles / sample)');  ylabel(ax, 'S (shape)');
                    grid(ax, 'on');  title(ax, 'estimated spectral shape per pool group');
                case 'convergence'
                    h = obj.requireHistory('plot("convergence")');
                    fh = lsqvce.Results.plotConvergence(h, char(opt.Stream));
                    set(fh, 'Visible', opt.Visible);
                otherwise
                    error('lsqvce:Results:badPlotKind', ...
                          'plot kind must be "residuals", "contribution", "psd" or "convergence" (got "%s").', kind);
            end
        end

        function res = residuals(obj, varargin)
        %RESIDUALS  Raw and whitened residuals of this fit, by a second data pass.
        %   res = R.residuals()
        %   res = R.residuals(Whitened=false, Collect=false, Verbose=false)
        %   Forwards to the accumulator (R.acc.residuals, LSQVCE.ENGINE.RESIDUALS)
        %   with this fit's solution; the loader is replayed, so Build must
        %   return the same data as during the fit.
        %
        %   OPTIONS
        %     Whitened  logical (true)   also return w, the whitened residual
        %                                (false drops w from the series only)
        %     Collect   logical (true)   return the per-observation series
        %                                (false: the sums only, memory-light)
        %     Verbose   logical (true)   progress messages
        %     Snoop     double (Inf)     a finite threshold (robust sigmas) tests
        %                                every epoch for a gross error, on the
        %                                arc's own robust scale (LSQVCE.KERNEL.EPOCHSNOOP):
        %                                .z, .snooped and .scale of the series.
        %                                Exclude the snooped epochs in the next fit
        %   OUTPUT  res 1x1 struct
        %     .sys(k)       one per system: .sysID (the system Id), .y and .Cyy
        %                   (local estimates and their covariance), .vPv (v'Pv
        %                   of the system), .m (observations, rows of weight 0
        %                   not counted), .rms (sqrt(vPv/m), in units of
        %                   sigma0), .obs(j)
        %     .sys(k).obs(j) one per arc: .obsType (the stream name) .day .arc
        %                   .t .v (l - A x - B y, raw, coloured) .w (whitened,
        %                   unit variance, same sign) .nAxis .Cep .excluded
        %     .vPv .r .s0sq .sigma0   recomputed globally (sigma0 the
        %                   a-posteriori value), common prior included
        %     .prior        [] | .nk .vPv, the common prior's share
        %     .supersedesSol  logical, these sums replace sol's (WP-49)
        %     .obsType(k)   per stream name: .obsType .m .vPv .rms (quick look)
        %   ERRORS  lsqvce:Results:noAccumulator   a Results without an accumulator
        %
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-002; 8.0.0).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
            obj.requireAccumulator('residuals');
            res = obj.acc.residuals(obj.sol, varargin{:});
        end

        function res = linkedResiduals(obj, linked, varargin)
        %LINKEDRESIDUALS  The residuals of a solution with linked days (WP-212).
        %   res = R.linkedResiduals(L)
        %   res = R.linkedResiduals(L, Whitened=false, Collect=false, Verbose=false, Snoop=6)
        %   L = lsqvce.solveLinkedDays(R.contributions(), ...). As R.residuals, with
        %   every day's own common parameters, L.x plus the day's departure; .sys(k).y
        %   and .Cyy are L.locals' (zeros in .Cyy between two days), .vPv holds the
        %   departures' prior (L.priorVPv). With probes in L (option 'Probe') every
        %   .sys(k).obs(j).vProbe holds their residuals, one column per probe (WP-213).
        %   INPUT   L  1x1 struct   lsqvce.solveLinkedDays' output for this run
        %   OPTIONS and OUTPUT  R.residuals'
        %   ERRORS  lsqvce:Results:noAccumulator      no accumulator on this Results
        %           lsqvce:Results:notLinked          L is not that function's output, or of
        %                                             another run's size or days
        %   Created 2026-12-29 (CET, UTC+01:00), WP-212. With assistance from Claude
        %   (Anthropic), model Claude Opus 5.6.
            obj.requireAccumulator('linkedResiduals');
            need = {'x', 'Cxx', 's0sq', 'columns', 'days', 'departure', 'priorVPv', 'locals'};
            if ~isstruct(linked) || ~isscalar(linked) || ~all(isfield(linked, need)) || ...
                    numel(linked.x) ~= numel(obj.x) || ~all(ismember(obj.acc.allDays(), linked.days))
                error('lsqvce:Results:notLinked', ...
                      ['linkedResiduals takes the output of lsqvce.solveLinkedDays for the ' ...
                       'contributions of this run (its %d common parameters and its days).'], numel(obj.x));
            end
            s = struct('x', linked.x, 'Cxx', linked.Cxx, 's0sq', linked.s0sq, ...
                       'sigma0', linked.sigma0, 'linked', linked, ...
                       'truncation', lsqvce.util.getfielddef(obj.sol, 'truncation', 1));
            res = obj.acc.residuals(s, varargin{:});
        end

        function C = contributions(obj)
        %CONTRIBUTIONS  Every (system, day)'s reduced contribution under this
        %   run's final weights (WP-158, issue #183) -- the input of
        %   LSQVCE.SOLVECONTRIBUTIONS, which solves any weighted combination of
        %   the days (a bootstrap over days) without re-reading the data.
        %   C = R.contributions()
        %   Streams every day once more through the stored loaders (one data
        %   pass), each day into its own partial system, and eliminates the
        %   day's own local parameters (on the factor on the QR backend).
        %   OUTPUT  C struct: .days (1 x D, the distinct days), .items (one per
        %           system and day), .nc, .backend, .prior, and .weights
        %           (.estimate, .robust, .fixed = true) and .truncation (a robust
        %           run's tau, 1 otherwise): the weights the days
        %           carry are this run's FINAL ones -- a noise run's estimated
        %           variance components and a robust run's hard weights --
        %           kept fixed in every combination
        %   ERRORS  lsqvce:Results:noAccumulator                    no accumulator on this Results
        %           lsqvce:Results:contributionsNonlinear           a Gauss-Newton run (its rows
        %                                                           are linearised about x)
        %           lsqvce:Results:contributionsInconsistent redundancies of the days do not
        %                                                           add up to the run's
        %           lsqvce:BlockAccumulator:localsCoupleDays        a local parameter spans two days
        %           lsqvce:BlockAccumulator:regularisedLocals       a local block was regularised
        %           lsqvce:BlockAccumulator:dayLocalsRankDeficient  a day leaves its locals undetermined
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-002, D-004; 8.0.0).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
            obj.requireAccumulator('contributions');
            if ~isempty(lsqvce.util.getfielddef(obj.sol, 'xLin', []))
                error('lsqvce:Results:contributionsNonlinear', ...
                      ['R.contributions() needs a linear run: a Gauss-Newton run''s rows are ' ...
                       'linearised about its x, and a combination of days would move it.']);
            end
            C = obj.acc.dayContributions();
            % a robust run's hard sigma0 is divided by the truncation of its kept
            % epochs; every combination of days is the same truncated sample
            C.truncation = lsqvce.util.getfielddef(obj.sol, 'truncation', 1);
            nk = 0;  if ~isempty(C.prior), nk = C.prior.nk; end
            rC = sum(arrayfun(@(it) it.red.r, C.items)) + nk - C.nc;
            if abs(rC - obj.sol.r) > 0.5
                error('lsqvce:Results:contributionsInconsistent', ...
                      ['The days'' contributions carry %g degrees of freedom, the run %g: the ' ...
                       'run removed rows its loader did not mark (a robust rejection under a ' ...
                       '''var'' law), and a combination of days could not count them.'], rC, obj.sol.r);
            end
            o = lsqvce.util.getfielddef(obj.meta, 'options', struct());
            C.weights = struct('estimate', string(lsqvce.util.getfielddef(o, 'Estimate', "none")), ...
                               'robust', string(lsqvce.util.getfielddef(o, 'Robust', "none")), 'fixed', true);
        end

        function T = toTable(obj, task)
        %TOTABLE  The estimates of every parameter of the task, as one table (WP-161).
        %   T = R.toTable(task)   ONE MATLAB table, a row per instantiated parameter:
        %                         System ("" for commons), Name, Scope, Day, Arc (NaN
        %                         where the scope has none), Estimate, Std
        %   INPUT   task  1x1 lsqvce.TaskDefinition   the task this Results came from
        %   OUTPUT  T     n x 7 table, n = nc + the nl of every system, in the
        %                 toolbox's column order (A, then each system's B)
        %   ERRORS  lsqvce:Results:structDeclaration   a struct was passed (since
        %                 7.0.0; the engine tier's write-back into the struct's
        %                 tables is the hidden R.declarationTables(data))
        %           lsqvce:Results:noAccumulator / tableMismatch   as declarationTables
        arguments
            obj
            task (1,1) {mustBeA(task, ["struct", "lsqvce.TaskDefinition"])}
        end
            if isstruct(task)
                error('lsqvce:Results:structDeclaration', ...
                      ['R.toTable takes the lsqvce.TaskDefinition the Results came from since ' ...
                       '7.0.0, not a data struct (CHANGELOG.md, "Migrating a declaration ' ...
                       'from v6 to v7").']);
            end
            T = obj.taskTable(task);
        end

        function F = compare(obj, Rred, varargin)
        %COMPARE  Is the extra parameter earning its place? (nested-model F test)
        %   F = R.compare(Rred)            R = the FULL model, Rred = the REDUCED (nested) one
        %   F = R.compare(Rred, Alpha=0.01, Verbose=false)
        %   R5 M7 7c: lsqvce.engine.verdict.ftest re-homed onto the Results -- the two
        %   fits must share observations and weights, the reduced one a SUBSET
        %   of the parameters; the test is F = [(vPv_red - vPv_full)/(u_full -
        %   u_red)] / s0sq_full ~ F(du, r_full) under "the extra parameters are
        %   zero", u counting the eliminated locals too (R7-19: R.diag.u). Both Results must carry a honest v'Pv (NaN-honest folds refuse
        %   with lsqvce:Results:noVPv). The residual-sum PREMISE (same rows) is
        %   checked by the engine when both Results have diagnostics.
        %   INPUT   Rred 1x1 lsqvce.Results; Alpha (0.05); Verbose (false);
        %           FileID ([]: lsqvce.util.log's), ShowOnScreen ([]: lsqvce.util.log's)
        %           - where the messages go for this call (ci-admin R8, 10.1.0)
        %   OUTPUT  F    1x1 struct  the engine's record (.F .p .df1 .df2 .significant
        %                            .alpha .valid) -- see LSQVCE.ENGINE.VERDICT.FTEST
        %   ONE FIXED WEIGHTING (WP-150): the test is valid only when both fits used
        %   the same declared weights. After Estimate "noise" each model's v'Pv is
        %   normalised to its own redundancy, so F = 1 whatever the data (measured:
        %   F = 1.000, p 0.32, for an extra term the declared weights test at F =
        %   2705); a robust influence re-weights each model differently. Such
        %   Results are refused: declare the noise model the full fit estimated
        %   (estimate "none"), refit both models, and compare those.
        %   ERRORS  lsqvce:Results:noVPv    a v'Pv is NaN or missing
        %           lsqvce:Results:compareEstimatedWeights  a fit's weights were
        %                                   estimated (Estimate "noise" or Robust)
        %           lsqvce:ftest:*          the engine's own refusals (not nested, ...)
        arguments
            obj
            Rred (1,1) lsqvce.Results
        end
        arguments (Repeating)
            varargin
        end
        opt = lsqvce.internal.optionsEntry("Results_compare", string.empty, varargin);
        logScope = lsqvce.util.log.scope(opt.FileID, opt.ShowOnScreen); %#ok<NASGU> R8 (10.1.0)
            for Rk = {obj, Rred}
                how = estimatedWeights(Rk{1});
                if ~isempty(how)
                    error('lsqvce:Results:compareEstimatedWeights', ...
                          ['compare() tests nested models under ONE fixed weighting, but a fit''s ' ...
                           'weights were estimated (%s): each model''s v''Pv is then normalised to its ' ...
                           'own redundancy and F is 1 whatever the data. Declare the noise model the ' ...
                           'full fit estimated (estimate "none"), refit both models, and compare those.'], how);
                end
            end
            sF = solOf(obj);  sR = solOf(Rred);
            F = lsqvce.engine.verdict.ftest(sF, sR, 'Alpha', opt.Alpha, 'Verbose', opt.Verbose);

            function how = estimatedWeights(Rk)
                % WP-150 (F1): the run's resolved options say how its weights came about
                o = lsqvce.util.getfielddef(Rk.meta, 'options', struct());
                how = '';
                if ~strcmpi(string(lsqvce.util.getfielddef(o, 'Estimate', "none")), "none")
                    how = sprintf('Estimate "%s"', string(o.Estimate));
                elseif ~strcmpi(string(lsqvce.util.getfielddef(o, 'Robust', "none")), "none")
                    how = sprintf('Robust "%s"', string(o.Robust));
                end
            end

            function s = solOf(Rk)
                if isempty(Rk.sol) || ~isfield(Rk.sol, 'vPv') || ~isfinite(Rk.sol.vPv)
                    error('lsqvce:Results:noVPv', ...
                          'compare() needs a finite v''Pv on both Results (this one is NaN or missing).');
                end
                % R7-19: the parameter count is the FULL one -- commons AND the
                % eliminated locals (diag.u; numel(Rk.x) is the commons only).
                % With the commons alone df2 was too large, s0^2 of the full
                % model too small, and F too large: 7.4 % false positives at 5 %.
                % WP-135 (review 3, lane 1): the rank and the redundancy are the
                % solve's (D.rank, D.r) -- a rank-deficient local block made
                % df2 = n - u too small, s0^2 too large and F too small
                u = Rk.diag.u;  n = Rk.diag.n;
                rk = lsqvce.util.getfielddef(Rk.diag, 'rank', u);
                s = struct('vPv', Rk.sol.vPv, 'n', n, 'u', u, 'rank', rk, ...
                           'r', lsqvce.util.getfielddef(Rk.diag, 'r', n - rk));
            end
        end

        function S = systematic(obj, varargin)
        %SYSTEMATIC  Is there unmodelled signal in the residuals? Ljung-Box,
        %   runs and binned-mean tests on the normalised residuals of this fit
        %   (LSQVCE.ENGINE.VERDICT.SYSTEMATIC on R.diag; Name-Value pairs --
        %   Covariates, NBins, Lags, Alpha, Verbose -- pass straight through).
        %   OUTPUT  S  1x1 struct  the three tests and the verdict string
            obj.requireTests('systematic');
            S = lsqvce.engine.verdict.systematic(obj.diag, varargin{:});
        end

        function [D, REJ, sol] = snoop(obj, varargin)
        %SNOOP  Iterative data snooping on this fit: reject the worst flagged
        %   observation, update the solution by a rank-one downdate, re-test,
        %   repeat; a clean re-solve over the survivors at the end (default).
        %   R itself is NOT changed. Name-Value pairs (Test, Alpha,
        %   Bonferroni, MaxReject, MaxRejectFrac, RMinReject, Reaccumulate,
        %   Force, Verbose) pass to LSQVCE.ENGINE.VERDICT.SNOOP; Alpha,
        %   Bonferroni and Test default to R.diag's (WP-131, user decision:
        %   the observation R.diag flags is the one R.snoop tests), "baarda"
        %   read as "pope".
        %   OUTPUT  D    1x1 struct  the diagnostics after rejection (.rejectedIdx)
        %           REJ  1x1 struct  the rejection record (.idx .w .r .refused ...)
        %           sol  1x1 struct  the solution after rejection (.x .Q .s0sq ...)
        %   A GAUSS-NEWTON fit (WP-150, F5): its rows are increments about R.x, so
        %   the engine returns increments; sol.x and D.x are the ESTIMATES
        %   (R.x + increment). The rejection is one linear step about R.x, not a
        %   re-converged nonlinear solution -- refit without the rejected rows
        %   for that.
            obj.requireTests('snoop');
            dflt = {};
            if isstruct(obj.diag) && isfield(obj.diag, 'alpha')
                t = "pope";  if strcmp(lsqvce.util.getfielddef(obj.diag, 'test', ''), 'mad'), t = "mad"; end
                dflt = {'Alpha', obj.diag.alpha, 'Bonferroni', logical(obj.diag.bonferroni), 'Test', t};
                given = lower(string(varargin(1:2:end)));
                keep = ~ismember(lower(string(dflt(1:2:end))), given);
                dflt = reshape(dflt, 2, []);  dflt = reshape(dflt(:, keep), 1, []);
            end
            [sol, D, REJ] = lsqvce.engine.verdict.snoop(obj.source, obj.diag, obj.batchFcn, dflt{:}, varargin{:});
            xLin = lsqvce.util.getfielddef(obj.sol, 'xLin', []);
            if ~isempty(xLin)
                % WP-150 (F5): reproduced, sol.x = D.x = [0.021 0.028] for a fit at
                % R.x = [2.985 0.676] -- the increment, returned as the estimate
                u = numel(xLin);
                sol.x(1:u) = sol.x(1:u) + xLin(:);
                D.x(1:u)   = D.x(1:u) + xLin(:);
            end
        end

        function T = reliability(obj)
        %RELIABILITY  Per-observation reliability of this fit as a table, one
        %   row per observation in sweep order: obs (the index), v (whitened
        %   residual), r (redundancy number), w (the test statistic), mdb
        %   (minimal detectable bias in the frame of v: whitened, so in units of
        %   the observation's own sigma -- multiply by it for the observation's
        %   units; Inf where the network does not control it; WP-163) and
        %   quadrant -- "cleanOutlier"
        %   (|w| > kCrit, r >= rWeak), "ambiguous" (|w| > kCrit, r < rWeak),
        %   "verified" (|w| <= kCrit, r >= rWeak), "untested" (r < rWeak),
        %   "datum" for the rows of a prior that only fixes the datum (r = 0 by
        %   construction; not tested, not counted -- WP-127), and "rejected"
        %   for a row of weight 0 -- a robust rejection, a zero data weight:
        %   kept for its index, not an observation (WP-133).
        %   Needs the per-observation diagnostics (Diagnostics.Store = "all",
        %   the default).
        %   ERRORS  lsqvce:Results:noPerObservation  R.diag keeps no per-
        %           observation vectors (Store "flagged" or "none")
            obj.requireTests('reliability');
            D = obj.diag;
            if ~all(isfield(D, {'v', 'rNum', 'w', 'mdb'}))
                error('lsqvce:Results:noPerObservation', ...
                      ['reliability() needs the per-observation diagnostics; this fit ' ...
                       'kept none (Diagnostics.Store = "%s"). Re-run with Store = "all".'], ...
                      char(string(lsqvce.util.getfielddef(D, 'store', 'flagged'))));
            end
            r = D.rNum(:);  w = D.w(:);
            hiW = abs(w) > D.kCrit & r > D.rMin;
            loR = r < D.rWeak;
            q = repmat("verified", numel(r), 1);
            q(hiW & ~loR) = "cleanOutlier";
            q(hiW &  loR) = "ambiguous";
            q(~hiW & loR) = "untested";
            q(lsqvce.util.getfielddef(D, 'datumRows', zeros(0, 1))) = "datum";   % WP-127
            q(lsqvce.util.getfielddef(D, 'excludedIdx', zeros(0, 1))) = "rejected";   % WP-133
            T = table((1:numel(r)).', D.v(:), r, w, D.mdb(:), q, ...
                      'VariableNames', {'obs', 'v', 'r', 'w', 'mdb', 'quadrant'});
        end

        function E = ellipse(obj, i, j, varargin)
        %ELLIPSE  Confidence ellipse of the parameter pair (i, j) of this fit
        %   (LSQVCE.ENGINE.VERDICT.ELLIPSE on R.diag; Name-Value pairs -- Conf,
        %   Scale, NPts -- pass straight through).
        %   OUTPUT  E  1x1 struct  semi-axes, orientation, the outline .xy
            obj.requireTests('ellipse');
            E = lsqvce.engine.verdict.ellipse(obj.diag, [i j], varargin{:});
        end

        function con = contribution(obj, varargin)
        %CONTRIBUTION  Per-group information share of this solution.
        %   con = R.contribution()                 Level 1: the scalar share
        %   con = R.contribution('Level', 2)       + diag(N^-1 N_g^cc) per parameter
        %   con = R.contribution(Name, Value, ...) see LSQVCE.ENGINE.CONTRIBUTION
        %
        %   WHY THIS EXISTS. Both levels cost a sweep over the data (Level 1
        %   the exact one of the redundancy pass, Level 2 one more with
        %   Hutchinson probes), so neither runs automatically at convergence.
        %   This method is how you ask for them, without having to reach into
        %   R.acc and R.sol yourself.
        %
        %   INPUT   varargin  Name/Value pairs passed through to
        %                     LSQVCE.ENGINE.CONTRIBUTION ('NumProbes',
        %                     'TraceSeed', ...). 'GroupBy' defaults there.
        %   OUTPUT  con  1x1 struct  .group(k).key/.r/.share/.diag/.relSE, .nc
        %
        %   EXAMPLE
        %     % the Build: one expression (addArc returns the day's DayData)
        %     tOf   = @(day) 86400 * day + 30 * (0:239).';
        %     gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
        %     noise = @(day) 0.1 * randn(RandStream('twister', 'Seed', day), 240, 1);   % same rows every read
        %     obs   = @(day) gauge(tOf(day)) * [0.8; -0.3] + noise(day);
        %     lineDay = @(day, ctx) ctx.newDay().addArc(gauge(tOf(day)), obs(day), tOf(day));
        %     task = lsqvce.TaskDefinition(Days=1:4);
        %     task.addCommon(["cosAmp" "sinAmp"]);
        %     task.addSystem("gauge").addStream("y", Build=lineDay, Noise=lsqvce.Noise.white(0.1));
        %     R   = lsqvce.fit(task, Estimate="noise");
        %     con = R.contribution('Level', 2);
        %     bar(con.group(1).diag);      % per-coefficient share of group 1 (one system: all ~1)
        %
        %   See also LSQVCE.ENGINE.CONTRIBUTION, LSQVCE.ENGINE.STREAMCONTRIBUTION
        %
        %   Created 2026-07-18 (CEST, UTC+02:00) with assistance from Claude
        %   (Anthropic), model Claude Opus 4.8.
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-001, A-018; 8.0.0).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
            obj.requireAccumulator('contribution');
            con = lsqvce.engine.contribution(obj.acc, obj.sol, varargin{:});
        end

        % ---- iteration diagnostics: two complementary views of R.history ----
        % convergence() reduces ACROSS STREAMS to one row per pass -- "when did
        % it settle". summary() reduces ACROSS PASSES to one row per stream --
        % "what did each stream end up as". Both read only R.history, which is
        % why they live here and not on the builder: a finished Results must be
        % readable without the object that produced it.

        function [T, varargout] = convergence(obj, varargin)
        %CONVERGENCE  Tabulate (and optionally plot) why the loop stopped.
        %   T = R.convergence() returns a per-iteration table of the
        %   variance-factor and stochastic-model trajectory recorded in
        %   R.history, so you can SEE which stream never whitened and which
        %   variance component oscillated -- the two reasons the loop fails to
        %   converge.
        %
        %   T = R.convergence('Plot', true) also draws two stacked panels:
        %   max|sigma - 1| per pass (the stream levels) and the
        %   per-stream Ljung-Box whiteness p-value per pass (the whiteness
        %   criterion), with the fixed Ljung-Box level 0.05 marked. Returns
        %   [T, fh] with the figure handle.
        %
        %   NAME-VALUE
        %     'Plot'   1x1 logical  draw the panels (default false).
        %     'Stream' char/string  restrict the PLOTTED streams (the whiteness
        %                           panel; the table always covers every stream)
        %                           to those whose key CONTAINS this text
        %                           (default '': all) -- unlike R.plot's exact
        %                           match (STREAM KEYS in the class help;
        %                           R.plot("convergence") matches like this
        %                           one). A text contained in no key is refused,
        %                           with or without Plot.
        %
        %   OUTPUT
        %     T   table  one row per iteration, with columns:
        %                pass, maxSigmaOffset (max over streams of |sigma - 1|:
        %                how far the stream levels sit from their declaration --
        %                a reading, not the stop rule), nWhite (streams declared
        %                white), minWhitePval (worst stream this pass), converged
        %                (logical, only the last row can be true), maxDev (the
        %                change of the law's shape, max |alpha^2 / abar - 1| over
        %                the spectral bins, WP-152 -- a reading),
        %                levelDev (max relative change of an arc's variance
        %                factor; the stop rule compares it with Tolerance),
        %                binRatio (the bins' stop quantity: the largest change
        %                of a bin over Tolerance max(1, sqrt(200/r)), r its
        %                redundancy -- at the default a tenth of its standard
        %                error where that is larger; <= 1 means every bin settled --
        %                WP-147) and xStep (the solution's largest change since
        %                the pass before, in its own standard errors; NaN on
        %                pass 1). The loop converged when binRatio <= 1 and
        %                levelDev <= Tolerance.
        %
        %   ERRORS
        %     lsqvce:Results:noHistory   this Results carries no iteration
        %                                history (it came from a single solve).
        %     lsqvce:Results:unknownStream  a Stream contained in no stream key
        %                                (the message lists the keys).
        %
        %   EXAMPLE
        %     % the Build: one expression (addArc returns the day's DayData)
        %     tOf   = @(day) 86400 * day + 30 * (0:239).';
        %     gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
        %     noise = @(day) 0.1 * randn(RandStream('twister', 'Seed', day), 240, 1);   % same rows every read
        %     obs   = @(day) gauge(tOf(day)) * [0.8; -0.3] + noise(day);
        %     lineDay = @(day, ctx) ctx.newDay().addArc(gauge(tOf(day)), obs(day), tOf(day));
        %     task = lsqvce.TaskDefinition(Days=1:4);
        %     task.addCommon(["cosAmp" "sinAmp"]);
        %     task.addSystem("gauge").addStream("y", Build=lineDay, Noise=lsqvce.Noise.white(0.1));
        %     R = lsqvce.fit(task, Estimate="noise");
        %     T = R.convergence('Plot', true);   % table + diagnostic figure
        %     % a stream stuck at minWhitePval < 0.05 for every pass needs a
        %     % finer spectral grid (Options.NoiseEstimation.Grid) or more passes; an
        %     % oscillating maxSigmaOffset means too little redundancy per
        %     % pool group -- coarsen Options.Pool ("obsType" or "all").
        %
        %   See also LSQVCE.RESULTS/summary, LSQVCE.ENGINE.ADJUSTVCEJOINT
        %
        %   Created 2026-07-19 (CEST, UTC+02:00) with assistance from Claude
        %   (Anthropic), model Claude Opus 4.8. Moved here from
        %   LSQVCE.ENGINE.ADJUSTVCEJOINT: it is a POST-RUN READER of R.history and needed
        %   the builder object only to draw one threshold line.
        %
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-193 (an unmatched Stream is refused, not widened).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
            % WP-39 c2: typed `arguments` signature (canonical Plot/Stream).
        arguments
            obj
        end
        arguments (Repeating)
            varargin
        end
        opt = lsqvce.internal.optionsEntry("Results_convergence", string.empty, varargin);
            o = struct('plot', opt.Plot, 'stream', char(opt.Stream));

            h = obj.requireHistory('convergence');
            lsqvce.Results.streamsContaining(h.streams, o.stream);   % WP-193: a typo refused, Plot or not
            nPass = size(h.sigma, 1);

            % per-pass variance-factor offset and whiteness summaries
            maxOff = max(abs(h.sigma - 1), [], 2);            % nPass x 1
            if isfield(h, 'white') && ~isempty(h.white)
                nWhite = sum(h.white ~= 0, 2);
            else
                nWhite = nan(nPass, 1);
            end
            if isfield(h, 'whitePval') && ~isempty(h.whitePval)
                minP = min(h.whitePval, [], 2, 'omitnan');
            else
                minP = nan(nPass, 1);
            end
            % WP-135 (review 3, lane 4): R.converged is the one authority -- the
            % history carries no .converged, and the column was false on every
            % row of a converged run
            conv = false(nPass, 1);  conv(end) = logical(obj.converged);

            T = table((1:nPass).', maxOff(:), nWhite(:), minP(:), conv(:), ...
                      perPass(h, 'maxDev', nPass), perPass(h, 'levelDev', nPass), ...
                      perPass(h, 'binRatio', nPass), perPass(h, 'xStep', nPass), ...
                'VariableNames', {'pass','maxSigmaOffset','nWhite', ...
                                  'minWhitePval','converged','maxDev','levelDev', ...
                                  'binRatio','xStep'});

            if o.plot
                fh = lsqvce.Results.plotConvergence(h, char(o.stream));
                if nargout > 1, varargout{1} = fh; end
            elseif nargout > 1
                varargout{1} = gobjects(0);
            end
        end

        function T = summary(obj)
        %SUMMARY  What each stream ended up as, one row per stream.
        %   T = R.summary() reads the FINAL iteration of R.history and reports,
        %   per stream, the variance factor it settled on, the temporal model it
        %   fitted, and whether its residuals came out white.
        %
        %   THIS IS THE COMPLEMENT OF R.CONVERGENCE, not a duplicate of it.
        %   convergence() gives one row per PASS, reduced across streams (when
        %   did the loop settle); summary() gives one row per STREAM, reduced
        %   across passes (what did each stream become). A loop that converges
        %   can still hide one stream that never whitened, and the per-pass view
        %   reports only the WORST p-value without naming its owner.
        %
        %   OUTPUT
        %     T   table  one row per stream, with columns:
        %                stream   string   '<system key>|<stream name>' (STREAM
        %                                  KEYS in the class help)
        %                sigma    double   final level: sqrt of the stream's mean
        %                                  arc variance factor (want ~1; WP-135:
        %                                  it said "variance factor")
        %                arOrder  double   fitted AR order (0 = white); NaN for
        %                                  the joint estimator, whose law is a
        %                                  spectrum (R.noise.Sgroups)
        %                white    logical  residuals declared white
        %                pValue   double   final Ljung-Box p (NaN if not recorded)
        %
        %   ERRORS
        %     lsqvce:Results:noHistory   this Results carries no iteration
        %                                history (it came from a single solve).
        %
        %   EXAMPLE
        %     % the Build: one expression (addArc returns the day's DayData)
        %     tOf   = @(day) 86400 * day + 30 * (0:239).';
        %     gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
        %     noise = @(day) 0.1 * randn(RandStream('twister', 'Seed', day), 240, 1);   % same rows every read
        %     obs   = @(day) gauge(tOf(day)) * [0.8; -0.3] + noise(day);
        %     lineDay = @(day, ctx) ctx.newDay().addArc(gauge(tOf(day)), obs(day), tOf(day));
        %     task = lsqvce.TaskDefinition(Days=1:4);
        %     task.addCommon(["cosAmp" "sinAmp"]);
        %     task.addSystem("gauge").addStream("y", Build=lineDay, Noise=lsqvce.Noise.white(0.1));
        %     R = lsqvce.fit(task, Estimate="noise");
        %     T = R.summary();
        %     T(~T.white, :)            % the streams that never whitened
        %     T(abs(T.sigma-1) > 0.1, :)  % the streams still badly weighted
        %
        %   See also LSQVCE.RESULTS/convergence, LSQVCE.FIT
        %
        %   Created 2026-07-19 (CEST, UTC+02:00) with assistance from Claude
        %   (Anthropic), model Claude Opus 4.8.
        %
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-189 (readability review E-022): the EXAMPLE runs as
        %   written (a gate test runs it). With assistance from Claude (Anthropic), model Claude Opus 5.5.
            h = obj.requireHistory('summary');
            streams = string(h.streams(:));
            nS = numel(streams);

            sigma   = finalRow(h, 'sigma',     nS);
            arOrder = finalRow(h, 'arOrder',   nS);
            pValue  = finalRow(h, 'whitePval', nS);
            wRaw    = finalRow(h, 'white',     nS);
            white   = ~isnan(wRaw) & wRaw ~= 0;

            T = table(streams, sigma(:), arOrder(:), white(:), pValue(:), ...
                'VariableNames', {'stream','sigma','arOrder','white','pValue'});
        end

        function T = coefficients(obj, varargin)
        %COEFFICIENTS  Estimates with formal errors and confidence bounds, as a table.
        %   T = R.coefficients()            95 % bounds
        %   T = R.coefficients(Alpha=0.01)  99 % bounds
        %
        %   The fitlm pair Coefficients (table) + coefCI (matrix) folded into ONE
        %   method (rule: one way to do each thing). The bounds are
        %   x +- k * se with se = sqrt(diag(Cxx)) -- Cxx already carries the
        %   a-posteriori sigma0^2 -- and k the two-sided Student-t critical
        %   value on the solve's redundancy sol.r, lsqvce.kernel.stat.tCrit
        %   (no Statistics Toolbox). WP-181 (numerics review of 7.5.0, N-010):
        %   it was the normal z on the premise "redundancy in the thousands",
        %   which nothing checked -- at r = 5 the "95 %" bounds covered 89 %.
        %   A Results without sol.r (or r <= 0) keeps the normal z.
        %
        %   INPUT
        %     Alpha   1x1 double  two-sided significance level, 0 < Alpha < 1
        %                         (default 0.05)
        %   OUTPUT
        %     T   table, nc rows  index (double) | estimate | se | lower | upper
        %
        %   ACCURACY
        %     k = t(0.975, 5) = 2.570581835636316 to 1e-12 relative (scipy;
        %     test_fit testCoefficientsUseStudentT), tCrit's claim at every
        %     redundancy; the table is arithmetic on x and diag(Cxx), no further
        %     approximation.
        %
        %   ERRORS
        %     lsqvce:Results:noCovariance   sol carries no Cxx
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-002; 8.0.0).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
        arguments
            obj
        end
        arguments (Repeating)
            varargin
        end
        opt = lsqvce.internal.optionsEntry("Results_coefficients", string.empty, varargin);
            if ~isstruct(obj.sol) || ~isfield(obj.sol, 'Cxx') || isempty(obj.sol.Cxx)
                error('lsqvce:Results:noCovariance', ...
                    'This Results carries no covariance (sol.Cxx); coefficients() needs one.');
            end
            se = sqrt(max(diag(obj.sol.Cxx), 0));
            se = se(:);
            r = lsqvce.util.getfielddef(obj.sol, 'r', Inf);
            if isempty(r) || ~(r > 0), r = Inf; end
            if isfinite(r)
                k = lsqvce.kernel.stat.tCrit(opt.Alpha, r);
            else
                k = lsqvce.kernel.stat.normCrit(opt.Alpha);
            end
            x  = obj.x(:);
            T  = table((1:numel(x)).', x, se, x - k*se, x + k*se, ...
                       'VariableNames', {'index', 'estimate', 'se', 'lower', 'upper'});
        end

        function disp(obj)
        %DISP  One-line custom display of the Results object.
            u = numel(obj.x);
            lsqvce.util.log.msg('  lsqvce.Results\n');
            lsqvce.util.log.msg('    common parameters : %d\n', u);
            lsqvce.util.log.msg('    systems           : %d\n', numel(obj.systems));
            lsqvce.util.log.msg('    sigma0            : %.4f%s\n', obj.sigma0, ...
                    tern(abs(obj.sigma0-1) < 0.05, '   (~1, good)', ''));
            r = obj.redundancy();
            if ~isnan(r), lsqvce.util.log.msg('    redundancy        : %.1f\n', r); end
            lsqvce.util.log.msg('    converged         : %s\n', tern(obj.converged, 'yes', 'no'));
            lsqvce.util.log.msg('    -> R.report()  for the level-0..4 verdict; R.coefficients() for x +- bounds; R.acc for the accumulator\n');
        end
    end

    methods (Hidden)
        function setIterative(obj, history, noise, converged, reason)
        %SETITERATIVE  Populate iteration fields (used by the iterative engines).
        %   Hidden, not private (WP-192, D-008): the engine FUNCTIONS adjustRobust,
        %   adjustNonlinear and fitDeclaration call it, and a function cannot be
        %   granted access.
        %   stopReason is DERIVED (R5 M1): converged -> "converged"; not
        %   converged with a history -> "maxPasses"; no history -> "single" --
        %   unless the driver NAMES it (R5 M5 5c': "userStop" when the OnPass
        %   hook returned false).
            obj.history   = history;
            obj.noise     = noise;
            obj.converged = converged;
            if nargin > 4 && strlength(string(reason)) > 0
                obj.stopReason = string(reason);
            elseif converged
                obj.stopReason = "converged";
            elseif ~isempty(history)
                obj.stopReason = "maxPasses";
            else
                obj.stopReason = "single";
            end
        end

        function [C, L, map] = declarationTables(obj, data, opt)
        %DECLARATIONTABLES  Write the estimates back into a compiled declaration's tables.
        %   ENGINE TIER (WP-162; it was R.toTable(data) up to 6.35.1, R5-D8 round 4).
        %   [C, L, map] = R.declarationTables(data)
        %   [C, L, map] = R.declarationTables(data, Estimate=9, Std=10)
        %   The EXPANDED tables -- one row per instantiated parameter, in the
        %   toolbox's column order -- with the estimate and its standard
        %   deviation written into the columns named (defaults 9 and 10 of the
        %   15-column table: your columns 8 and 9 after the scope token). Every
        %   other column is copied from the template row. A 'day'/'arc' row
        %   appears once per instance; map says which.
        %   INPUT   data  the declaration this Results came from (its tables are
        %                 re-expanded with lsqvce.engine.declaration -- same plans)
        %           Estimate, Std   1-based columns to write (padded if the table
        %                 is narrower)
        %   OUTPUT  C    nc x W cell   the common table, one row per column of A
        %           L    1xK cell of (nl_k x W) cells, one per system, block order
        %                (per day: arc blocks, day block; then the system block)
        %           map  struct: .common (nc x 1 struct: row, day), .local{k}
        %                (nl_k x 1 struct: row, day, arc) -- the instance of each line
        %   ERRORS  lsqvce:Results:noAccumulator   no accumulator on this Results
        %           lsqvce:Results:tableMismatch    the declaration's nc is not this Results' u
        %           lsqvce:fit:*                    the declaration does not validate
        arguments
            obj
            data (1,1) struct
            opt.Estimate (1,1) double {mustBeInteger, mustBePositive} = 9
            opt.Std (1,1) double {mustBeInteger, mustBePositive} = 10
        end
            if isempty(obj.acc)
                error('lsqvce:Results:noAccumulator', ...
                      'toTable needs a Results with an accumulator (every lsqvce.fit result has one).');
            end
            [spec, systems] = lsqvce.engine.declaration(data);
            cp = spec.commonPlan;  T = spec.commonParams;
            if cp.nc ~= numel(obj.x)
                error('lsqvce:Results:tableMismatch', ...
                      ['The declaration expands to %d common parameters but this Results has %d: ' ...
                       'toTable needs the declaration the Results came from.'], cp.nc, numel(obj.x));
            end
            sx = sqrt(max(real(diag(obj.sol.Cxx)), 0));
            W = max([size(T, 2), opt.Estimate, opt.Std]);
            C = cell(cp.nc, W);  mc = struct('row', cell(cp.nc, 1), 'day', cell(cp.nc, 1));
            for j = 1:cp.commonCount
                r = cp.rows.common(j);
                C(j, 1:size(T, 2)) = T(r, :);  C{j, opt.Estimate} = obj.x(j);  C{j, opt.Std} = sx(j);
                mc(j).row = r;  mc(j).day = [];
            end
            for i = 1:numel(cp.days)
                if cp.dayCount(i) == 0, continue, end
                rows = cp.rows.day;
                if isfield(cp, 'dayRowsOf'), rows = cp.dayRowsOf{i}; end
                for q = 1:cp.dayCount(i)
                    j = cp.dayOffset(i) + q;  r = rows(q);
                    C(j, 1:size(T, 2)) = T(r, :);  C{j, opt.Estimate} = obj.x(j);  C{j, opt.Std} = sx(j);
                    mc(j).row = r;  mc(j).day = cp.days(i);
                end
            end
            res = obj.residuals('Verbose', false);          % the local solutions y, Cyy
            K = numel(systems);  L = cell(1, K);  ml = cell(1, K);
            for k = 1:K
                Lk = systems{k};  plan = Lk.plan;
                Tl = lsqvce.util.getfielddef(data.systems(k), 'localParams', {});   % WP-131: optional
                if isempty(Tl), L{k} = cell(0, W);  ml{k} = struct('row', {}, 'day', {}, 'arc', {});  continue, end
                s = res.sys(k);                                 % the accumulator's system order = data.systems order
                [L{k}, ml{k}] = localTable(plan, Tl, s, opt);
            end
            map = struct('common', mc, 'local', {ml});
        end
    end

    methods (Access = private)
        function requireTests(obj, caller)
        %REQUIRETESTS  Refuse when the fit ran without its per-observation tests.
        %   Created 2026-12-29 (CET, UTC+01:00), WP-210. With assistance from Claude
        %   (Anthropic), model Claude Opus 5.6.
            if isstruct(obj.diag) && strcmp(lsqvce.util.getfielddef(obj.diag, 'test', ''), 'none')
                error('lsqvce:Results:noTests', ...
                    ['%s() judges the per-observation tests, and this fit ran without them ' ...
                     '(Diagnostics.Test = "none"). Fit again with another Test.'], caller);
            end
        end

        function requireAccumulator(obj, caller)
        %REQUIREACCUMULATOR  Refuse cleanly when this Results has no accumulator
        %   (one built by hand; every task kind of LSQVCE.FIT carries one since
        %   R4 WP-56b): the second data pass and the information shares need it;
        %   the per-observation residuals are also in .diag.v.
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-011):
        %   which Results lack an accumulator. With assistance from Claude
        %   (Anthropic), model Claude Opus 5.5.
            if isempty(obj.acc)
                error('lsqvce:Results:noAccumulator', ...
                    ['%s() needs the accumulator R.acc, which this Results does not ' ...
                     'carry (every lsqvce.fit result has one) -- read R.diag.v instead.'], caller);
            end
        end

        function T = taskTable(obj, task)
        %TASKTABLE  R.toTable(task): one MATLAB table over commons and every system's
        %   locals, read off the cell tables the declaration expands to (WP-161).
            [C, L, map] = obj.declarationTables(task.declaration(), Estimate=5, Std=6);
            lay = task.layout();
            n = size(C, 1) + sum(cellfun(@(c) size(c, 1), L));
            [sysName, name, scope] = deal(strings(n, 1));
            [day, arc, est, sd] = deal(nan(n, 1));
            for j = 1:size(C, 1)
                name(j) = string(C{j, 2});  scope(j) = string(C{j, 1});
                if ~isempty(map.common(j).day), day(j) = map.common(j).day; end
                est(j) = C{j, 5};  sd(j) = C{j, 6};
            end
            i = size(C, 1);
            for k = 1:numel(L)
                for j = 1:size(L{k}, 1)
                    i = i + 1;
                    sysName(i) = lay.systems(k).name;
                    name(i) = string(L{k}{j, 2});  scope(i) = string(L{k}{j, 1});
                    m = map.local{k}(j);
                    if ~isempty(m.day), day(i) = m.day; end
                    if ~isempty(m.arc), arc(i) = m.arc; end
                    est(i) = L{k}{j, 5};  sd(i) = L{k}{j, 6};
                end
            end
            T = table(sysName, name, scope, day, arc, est, sd, 'VariableNames', ...
                      {'System', 'Name', 'Scope', 'Day', 'Arc', 'Estimate', 'Std'});
        end

        function h = requireHistory(obj, caller)
        %REQUIREHISTORY  Return R.history, or explain clearly why there is none.
        %   A Results from a SINGLE solve legitimately has no iteration history,
        %   so this is a normal condition to hit, not a corruption -- the message
        %   says which engine populates it rather than reporting a missing field.
        %
        %   INPUT
        %     caller  1xk  char    the method name, for the message
        %   OUTPUT
        %     h       1x1  struct  the iteration history
        %   ERRORS
        %     lsqvce:Results:noHistory
            h = obj.history;
            if isempty(h) || ~isfield(h, 'sigma') || isempty(h.sigma)
                % WP-135 (review 3, lane 4): say which -- a stand-alone IRLS or
                % Gauss-Newton run DID iterate (it was told "a single solve")
                why = 'a single solve does not iterate';
                if ~isempty(h)
                    why = ['this run''s passes are R.history, one record per pass, ' ...
                           'with no per-stream levels'];
                end
                error('lsqvce:Results:noHistory', ...
                    ['R.%s reads the noise loop''s per-stream history, and this Results ' ...
                     'has none (%s). Use the Results of a run with Estimate = "noise".'], ...
                     caller, why);
            end
        end
    end

    methods (Access = private, Static)
        function fh = plotConvergence(h, streamFilter)
        %PLOTCONVERGENCE  Two stacked panels: the stream levels (max|sigma - 1|
        %   per pass, a reading) and the whiteness criterion (per-stream
        %   Ljung-Box p-value per pass, with the fixed level 0.05 marked).
        %
        %   INPUT
        %     h             1x1  struct  the iteration history
        %     streamFilter  1xk  char    show only streams whose key contains
        %                                this ('' = all; no match is refused,
        %                                lsqvce:Results:unknownStream -- WP-193)
        %   OUTPUT
        %     fh            1x1  figure handle
        %
        %   Updated 2026-12-04 (CET, UTC+01:00), WP-193 (no match refused, not widened to all).
        %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
            nPass = size(h.sigma, 1);
            passes = 1:nPass;

            % choose streams to show (WP-193: a filter matching none was
            % silently widened to every stream -- a typo drew all of them)
            streams = h.streams;
            keep = lsqvce.Results.streamsContaining(streams, streamFilter);

            fh = figure('Name', 'lsqvce convergence');
            ax1 = subplot(2, 1, 1, 'Parent', fh);
            semilogy(ax1, passes, max(abs(h.sigma - 1), [], 2), '-o', ...
                     'LineWidth', 1.2);
            grid(ax1, 'on');
            xlabel(ax1, 'iteration');
            ylabel(ax1, 'max|\sigma_g - 1|');      % WP-135: what is plotted (it read sigma^2)
            title(ax1, 'Stream levels (a reading; the stop rule is binRatio / levelDev)');

            ax2 = subplot(2, 1, 2, 'Parent', fh);
            hold(ax2, 'on');
            if isfield(h, 'whitePval') && ~isempty(h.whitePval)
                P = h.whitePval(:, keep);
                lbl = streams(keep);
                for k = 1:size(P, 2)
                    plot(ax2, passes, P(:, k), '-o', 'LineWidth', 1.2, ...
                         'DisplayName', lbl{k});
                end
                % R7-34: the threshold is the joint estimator's fixed Ljung-Box
                % level (adjustVCEjoint>whitenessRow, alpha 0.05). The former
                % reader of hist.whiteAlpha drew nothing: no producer wrote it
                % since the separable driver was retired.
                yline(ax2, 0.05, '--', 'alpha = 0.05', 'Color', [0.2 0.5 0.2]);
                legend(ax2, 'Interpreter', 'none', 'Location', 'best');
            else
                text(0.5, 0.5, 'no whitePval recorded', 'Parent', ax2, ...
                     'HorizontalAlignment', 'center', 'Units', 'normalized');
            end
            grid(ax2, 'on');  hold(ax2, 'off');
            xlabel(ax2, 'iteration');
            ylabel(ax2, 'Ljung-Box p-value');
            title(ax2, 'Stochastic model (streams whiten when p > 0.05)');
        end

        function keep = streamsContaining(streams, streamFilter)
        %STREAMSCONTAINING  The streams whose key contains streamFilter, or refuse.
        %   keep = streamsContaining(streams, streamFilter): streams 1xn cellstr
        %   (R.history.streams), streamFilter 1xk char ('' = all). keep 1xn
        %   logical. A non-empty filter contained in no key raises
        %   lsqvce:Results:unknownStream naming the keys (WP-193: it fell back to
        %   every stream, a silent wrong answer for a typo).
        %
        %   Created 2026-12-04 (CET, UTC+01:00), WP-193. With assistance from Claude
        %   (Anthropic), model Claude Opus 5.5.
            keep = true(1, numel(streams));
            if isempty(streamFilter), return, end
            keep = contains(streams, streamFilter);
            if ~any(keep)
                error('lsqvce:Results:unknownStream', ...
                      'Stream="%s" is contained in no stream key; the keys are: %s.', ...
                      streamFilter, strjoin(streams, ', '));
            end
        end
    end
end

function [Lt, m] = localTable(plan, Tl, s, opt)
%LOCALTABLE  One system's expanded local table for Results.declarationTables.
%   plan the system's local plan, Tl its localParams template, s its entry of
%   R.residuals (.y, .Cyy), opt the Estimate/Std columns. Returns Lt (nl x Wl
%   cell, the template rows with estimate and std written) and m (nl x 1 struct:
%   row, day, arc -- the instance of each line).
    y = s.y(:);  sy = sqrt(max(real(diag(s.Cyy)), 0));
    Wl = max([size(Tl, 2), opt.Estimate, opt.Std]);
    Lt = cell(plan.nl, Wl);  m = struct('row', cell(plan.nl, 1), 'day', cell(plan.nl, 1), 'arc', cell(plan.nl, 1));
    for i = 1:numel(plan.days)
        d = plan.days(i);
        arcRows = plan.rows.arc;  dayRows = plan.rows.day;
        if isfield(plan, 'arcRowsOf'), arcRows = plan.arcRowsOf{i};  dayRows = plan.dayRowsOf{i}; end
        for a = 1:numel(plan.arcId{i})
            for q = 1:numel(arcRows)
                j = plan.offset{i}(a) + q;  r = arcRows(q);
                Lt(j, 1:size(Tl, 2)) = Tl(r, :);  Lt{j, opt.Estimate} = y(j);  Lt{j, opt.Std} = sy(j);
                m(j).row = r;  m(j).day = d;  m(j).arc = plan.arcId{i}(a);
            end
        end
        for q = 1:plan.dayCount(i)
            j = plan.dayOffset(i) + q;  r = dayRows(q);
            Lt(j, 1:size(Tl, 2)) = Tl(r, :);  Lt{j, opt.Estimate} = y(j);  Lt{j, opt.Std} = sy(j);
            m(j).row = r;  m(j).day = d;  m(j).arc = [];
        end
    end
    for q = 1:plan.sysCount
        j = plan.sysOffset + q;  r = plan.rows.system(q);
        Lt(j, 1:size(Tl, 2)) = Tl(r, :);  Lt{j, opt.Estimate} = y(j);  Lt{j, opt.Std} = sy(j);
        m(j).row = r;  m(j).day = [];  m(j).arc = [];
    end
end

function v = finalRow(h, field, nS)
%FINALROW  The LAST row of a per-pass history field, as a 1xnS double.
%   Returns NaN(1,nS) when the field is absent, empty, or the wrong width, so a
%   partially-recorded history yields a readable table instead of an error --
%   summary() is a diagnostic, and refusing to print because one optional field
%   is missing would defeat it.
%
%   INPUT
%     h      1x1  struct  the iteration history
%     field  1xk  char    field name (nPass x nStream)
%     nS     1x1  double  expected stream count
%   OUTPUT
%     v      1xnS double  the final pass's values (NaN where unavailable)
    v = nan(1, nS);
    if ~isfield(h, field) || isempty(h.(field)), return; end
    M = h.(field);
    if size(M, 2) ~= nS, return; end
    v = double(M(end, :));
end

function v = perPass(h, field, nPass)
%PERPASS  A per-pass scalar history field as an nPass x 1 column, NaN-padded.
%   WP-125: convergence() reports the quantities of the stop rule (since
%   WP-147 binRatio and levelDev; maxDev and xStep as readings). A history
%   that lacks one, or records fewer passes, yields NaN
%   rows instead of an error -- convergence() is a diagnostic.
%
%   INPUT
%     h      1x1  struct  the iteration history
%     field  1xk  char    field name (nPass x 1)
%     nPass  1x1  double  the number of passes
%   OUTPUT
%     v      nPass x 1 double
    v = nan(nPass, 1);
    if ~isfield(h, field) || isempty(h.(field)), return; end
    x = double(h.(field)(:));
    k = min(numel(x), nPass);
    v(1:k) = x(1:k);
end

function s = tern(c, a, b)
%TERN  Inline conditional: a if c else b.
    if c, s = a; else, s = b; end
end
