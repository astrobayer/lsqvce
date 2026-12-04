classdef Options
%LSQVCE.OPTIONS  The one settings object for LSQVCE.FIT: 12 knobs and 5 groups.
%
%   opts = lsqvce.Options()                       every default
%   opts = lsqvce.Options(Name, Value, ...)       override some (names spelled exactly:
%                                                 case-sensitive here, unlike fit)
%   opts.Name = Value                             change one later (a typed knob and a
%                                                 group field name are checked at once;
%                                                 Verbose, OnPass, Noise.Grid and
%                                                 Noise.Whitener when fit runs)
%   R = lsqvce.fit(task, Name, Value, ...)        the same names, straight on fit
%
%   WHAT TO ESTIMATE, HOW TO RUN. Everything ABOUT A STREAM (its law, whether
%   its law / level / arc factors are estimated) is declared on the stream
%   (sys.addStream(name, Noise=..., Estimate=..., ArcFactors=...));
%   this object holds only RUN policy: 12 knobs plus five typed groups.
%
%   TOP LEVEL
%     Estimate   "none" | "noise"   "none": one GLS solve under the declared
%                                   laws. "noise": the joint (Ellmer) variance
%                                   component estimator on every stream whose
%                                   spec allows it (estimate ~= "none"), with
%                                   the policy below
%     Pool       "stream" | "obsType" | "all"   which streams SHARE one estimated
%                                   spectral shape (every stream keeps its own
%                                   level regardless); default "stream" (WP-157,
%                                   it was "all"): MEASURED in the review's
%                                   closed loop, pooling identical spectra gained
%                                   nothing in x (eff 1.00-1.08 pooled, 0.90-1.08
%                                   per stream), pooling different ones failed
%                                   (eff 37 / 132, levels 2-3 x off); pool streams
%                                   of one physics deliberately with "obsType":
%                                   streams with the same addStream name (across
%                                   systems) share one shape; "stream": every
%                                   stream its own; "all": one shape for all
%     ArcFactors logical            per-arc variance factors on (Ellmer 6.5.4),
%                                   default true; false = one level per stream.
%                                   The factor is the arc's ABSOLUTE Helmert
%                                   factor and weights the solve, so sigma0
%                                   settles near 1. TO READ AN ARC'S STANDARD
%                                   DEVIATION back, use all three terms:
%                                     declared sigma * sqrt(factor) * R.sigma0
%     Robust     "none" | "huber" | "igg3" | "bisquare"   IRLS on the same
%                                   loop, on every task except a nonlinear one
%                                   (fromBatches with X0 refuses it,
%                                   lsqvce:fit:notYet; details in RobustOpts).
%                                   With Estimate "noise" the robust pass runs
%                                   INSIDE the joint loop: one residual sweep
%                                   per pass, the factors in every arc's
%                                   whitener on the next pass; MaxPasses is the
%                                   budget, RobustOpts.Tuning the constants
%                                   (RobustOpts.MaxIter / Tol belong to the
%                                   stand-alone IRLS only)
%     MaxPasses  double  10         the pass budget of the variance-component
%                                   loop and of Gauss-Newton. IRLS has its OWN
%                                   budget, RobustOpts.MaxIter
%     Tolerance  double  1e-2       the variance-component loop stops when
%                                   every arc factor changed by less than it,
%                                   and every spectral bin by less than it
%                                   times max(1, sqrt(200/r)), r the bin's
%                                   redundancy: at the default a tenth of the
%                                   bin's own standard error sqrt(2/r) where
%                                   that is larger (WP-147: bins the data
%                                   barely determine need no finer step than
%                                   their estimate has; R.history.binRatio).
%                                   On a nonlinear batched task with Groups
%                                   both are also the group-factor loop's:
%                                   updates, and max factor change (WP-170)
%     Backend    "qr" | "normal"    square-root vs normal equations
%     Probes     double  100        Hutchinson probes for the per-lag
%                                   redundancies; an integer >= 1 (Ellmer's
%                                   value is 100). The joint estimator has no
%                                   exact route, so 0 is refused
%     Seed       [] | double        RNG seed for the probes (recorded)
%     CacheDays  double  1          built days kept resident per system; Inf =
%                                   the whole calendar (one build per run). A
%                                   system's Prepare result is the current
%                                   day's only, whatever CacheDays
%     Verbose    logical | integer 0..2   screen messages: 0 / false silent,
%                                   1 / true progress. 2 is accepted (the range
%                                   of LSQVCE.UTIL.VERBOSITY) but fit passes
%                                   logical(Verbose) to every driver, so 2
%                                   behaves as 1: the DETAIL level is not
%                                   reachable through fit
%     OnPass     [] | @(ctx)        YOUR inspection hook, called at the end of
%                                   EVERY pass of every iterative run (the
%                                   variance-component loop, IRLS, Gauss-Newton)
%                                   with ONE ctx struct: .driver .pass .x .Cxx
%                                   .sigma0 .s0sq, the loop state (noise: .S
%                                   .Sgroups .C .Cgroups
%                                   .sigma2 .arcKeys .streams .sigma .white
%                                   .whitePval .maxDev .binRatio .xStep
%                                   .skips; IRLS: .factor
%                                   .keys .scale .dx; Gauss-Newton: .vPv .dxRel
%                                   .lambda), .acc (the LIVE accumulator: call
%                                   lsqvce.engine.residuals(ctx.acc, ...) or any
%                                   engine function inside the hook), .data (the
%                                   compiled declaration, task.declaration()) and
%                                   .processingOptions (every system's Settings,
%                                   as given to addSystem).
%                                   Plot, drawnow, save wherever you like; return
%                                   nothing to continue, false to stop after this
%                                   pass (stopReason "userStop"). A throwing hook
%                                   is NOT swallowed (lsqvce:callUser:threw with
%                                   your error as cause)
%
%   GROUPS (structs; set fields one at a time or give a whole struct)
%     Noise        Grid 60             spectral bins of the estimated law, 0 ..
%                                      Nyquist (an integer >= 2); exact at every
%                                      lag for any Grid
%                  Whitener "toeplitz"|"ar"|"arma"  how a PSD law whitens:
%                                                   the estimated law and every
%                                                   declared 'psd' law; under
%                                                   Estimate "noise" a filter
%                                                   speeds up the SOLVE only (the
%                                                   sweep forms each arc's law
%                                                   densely, up to the law's
%                                                   MaxDenseArc), and
%                                                   "ar" approximates the
%                                                   estimated shape (WP-134)
%                  Smooth 1                         moving average on the PSD,
%                                                   half-width in bins (WP-154:
%                                                   the default is 1, it was 0)
%                                                   -- MEASURED in the review's
%                                                   closed loop (256-epoch arcs,
%                                                   AR(1) 0.5..0.99, 10 seeds):
%                                                   x's variance 1.02-1.11 x the
%                                                   oracle's (0: 1.10-1.23), the
%                                                   formal sigma 1.00-1.06 x
%                                                   (0: 1.16-1.27), the levels
%                                                   as unbiased, half the passes;
%                                                   2048-epoch arcs unchanged.
%                                                   Fewer bins instead (16 / 32)
%                                                   biased the level low at high
%                                                   phi (-12 % / -5 % at 0.98)
%                  FreezeRedundancy 1               components below it hold
%                  SkipThreshold 0.2                skip RATE of ONE stream's arcs
%                                                   that refuses the pass
%     RobustOpts   Tuning [], MaxIter 30, Tol 1e-8,   (Stall: IRLS circling below
%                  Stall 1e-3                      Stall sigma for 3 passes stops
%                                                  "converged", stopReason
%                                                  "noiseFloor"; 0 = off, WP-174)
%     Diagnostics  the per-observation tests after the fit (LSQVCE.ENGINE.VERDICT.DIAGNOSE):
%                  Alpha 1e-3        significance of each test
%                  Bonferroni true   correct Alpha for the number of tests
%                  Beta 0.2          type-II error of the minimal detectable bias
%                  RMin 0.01         redundancy number below which a row is
%                                    uncontrolled (no test reported)
%                  RWeak 0.1         redundancy number below which a row is
%                                    weakly controlled (flagged)
%                  Test "auto"|"pope"|"baarda"|"mad"   the outlier statistic;
%                                    "auto" = "pope" (estimated sigma0),
%                                    "baarda" assumes sigma0 known, "mad" a
%                                    robust scale
%                  RobustCheck true  also form the MAD scale and the
%                                    contamination gauge
%                  Store "all"|"flagged"|"none"   which rows R keeps per-row
%                                    results for ("flagged": the tripped rows
%                                    and the NWorst worst)
%                  NWorst 1000       rows kept under Store "flagged"
%     Parallel     Mode "serial"|"parfor"|"spmd", DistributeDays false, Threshold 8
%     GaussNewton  nonlinear tasks only (fromBatches with X0); MaxPasses / Tolerance
%                  are the budget and the step tolerance (max |dx_j / sigma_j|):
%                  TolF 1e-10        a stop candidate when the relative change of
%                                    the objective F is below it
%                  Lambda0 1e-6      the starting damping (0 = start undamped)
%                  NoiseFloor false  true stops at the measured floor of F,
%                                    stopReason "noiseFloor"
%                                    (lsqvce.engine.adjustNonlinear, WP-166)
%
%   REGULARISATION is not an option: it is DECLARED on the task, as
%   pseudo-observations on named parameters -- task.addPrior on the common
%   parameters (L in the columns of A) and sys.addPrior on a system's locals
%   (L in the columns of B), each with On or L, Value, Sigma, From, Estimate.
%
%   METHODS
%     engineArgs(target)   the Name-Value list a driver takes (validated)
%     toStruct()           every public property as a struct (provenance)
%     disp()               grouped display, engine defaults marked *
%
%   ACCURACY
%     Not applicable: a settings object -- typed knobs, their validation at
%     assignment and the forwarding of their values to the engine
%     (engineArgs); it forms no floating-point result. WP-139.
%
%   ERRORS
%     MATLAB:validators:*          a typed property receives a value outside
%                                  its type / set / range (at assignment)
%     (the next four at construction, or when fit runs after opts.Name = Value)
%     lsqvce:Options:badGrid       Noise.Grid is not an integer >= 2
%     lsqvce:Options:badVerbose    Verbose is neither logical nor an integer 0..2
%     lsqvce:Options:badOnPass     OnPass is neither [] nor a function handle
%     lsqvce:Options:badWhitener   Noise.Whitener is not "toeplitz" | "ar" | "arma"
%                                  (any case)
%     lsqvce:Options:badGroupField a group struct carries an unknown field
%     lsqvce:Options:badTarget     engineArgs target is unknown
%
%   EXAMPLE
%     opts = lsqvce.Options(Estimate="noise", Pool="obsType");
%     opts.Noise.Grid = 2160;  opts.Parallel.Mode = "parfor";
%     R = lsqvce.fit(task, opts);
%     % Robust ~= "none" together with Estimate = "noise" runs the robust pass
%     % inside the joint loop:
%     opts.Robust = "huber";
%
%   See also LSQVCE.FIT, LSQVCE.RESULTS, the API reference, RELEASE_NOTES.md
%
%   Updated 2026-11-30 (CET, UTC+01:00), WP-174: RobustOpts.Stall (default
%   1e-3), the noise-floor stop of the stand-alone IRLS. With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-11-27 (CET, UTC+01:00), WP-170 (issue #225): MaxPasses and
%   Tolerance also govern the group-factor loop of a nonlinear batched task.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-11-03 (CET, UTC+01:00), WP-162: the examples fit a
%   lsqvce.TaskDefinition (lsqvce.fit takes no struct since 7.0.0). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-18 (CEST, UTC+02:00), WP-157: Pool defaults to "stream" (it
%   was "all", which put streams of different physics in one law -- measured:
%   no gain from pooling identical spectra, eff 37-132 for different ones).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-29 (CET, UTC+01:00), WP-159: the OnPass ctx lists .s0sq,
%   .S and .Sgroups, which the noise loop has always passed. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-18 (CEST, UTC+02:00), WP-154 (review 12.84, M1): Noise.Smooth
%   defaults to 1 (it was 0): measured better in x, formal errors and passes,
%   the levels as unbiased; a Grid tied to the arc length was measured too and
%   biased the level low at high phi. With assistance from Claude (Anthropic),
%   model Claude Opus 5.5.
%   Updated 2026-10-16 (CEST, UTC+02:00), WP-147: Tolerance states the
%   bins' stop rule; the noise ctx carries binRatio and xStep. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-16 (CEST, UTC+02:00), WP-142: CacheDays says that a
%   system's prepareDay result is the current day's only. With assistance
%   from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-15 (CEST, UTC+02:00), WP-139: the help states its
%   accuracy, "Not applicable" with its reason. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-14 (CEST, UTC+02:00), WP-135 (review 3, lane 4):
%   Noise.Whitener is validated (lsqvce:Options:badWhitener, any case) -- it
%   was forwarded raw and an upper-case value died mid-run under Estimate
%   "noise". With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-134: Noise.Whitener's cost under
%   Estimate "noise" and SkipThreshold per stream stated. With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-12 (CEST, UTC+02:00), WP-125: Noise.Whitener also governs
%   declared psd laws (engineArgs passes PsdMode to adjustBlock and
%   adjustRobust). With assistance from Claude (Anthropic), model Claude Opus
%   5.5.
%   Updated 2026-10-11 (CEST, UTC+02:00), R7 WP-111 part 3: Noise.Grid is the
%   number of spectral bins of the positive-component law; the law is exact at
%   every lag of every arc whatever the Grid. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-10 (CEST, UTC+02:00), R7 WP-118 part 2: Noise.MeanType
%   retired (user decision 2026-10-10): since 6.1.6 the arc factors are
%   absolute and gamma-bar no longer scaled them; setting it is refused as
%   an unknown group field. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.
%   Updated 2026-10-10 (CEST, UTC+02:00), R7 WP-118 part 1 (R7-34): the
%   EXAMPLE no longer says Robust with Estimate = "noise" is refused (it
%   runs since 6.1). With assistance from Claude (Anthropic), model Claude
%   Opus 5.5.
%   Updated 2026-10-10 (CEST, UTC+02:00), R7 WP-116 part 2 (R7-13): the arc
%   factors are absolute and weight the solve; MeanType's remaining role
%   (the clamp floor's scale) stated. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-09-09 (CEST, UTC+02:00), R6 WP-105: Robust is forwarded to
%   the joint estimator as its 'Influence' (with RobustOpts.Tuning). With
%   assistance from Claude (Anthropic), model Claude Fable 5.1.
%   Updated 2026-09-09 (CEST, UTC+02:00), R6 WP-104: the two remaining
%   "auto" claims about Noise.Grid corrected -- WP-101 retired the value in
%   the code and in the Manual but left it standing on THIS page, which is
%   what `doc lsqvce.Options` opens. With assistance from Claude (Anthropic),
%   model Claude Fable 5.1.
%   Updated 2026-09-08 (CEST, UTC+02:00), R6 WP-100: ArcFactors says how to
%   read an arc's sigma back -- all three terms, sigma0 included. With
%   assistance from Claude (Anthropic), model Claude Opus 5.
%   Updated 2026-09-08 (CEST, UTC+02:00), R6 WP-98: ArcFactors says what is
%   identifiable (the ratio) now that F-01 is fixed. With assistance from
%   Claude (Anthropic), model Claude Opus 5.
%   Created 2026-09-03 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.1 -- R5 Level M5, WP-87 (v5 interface).
%
%   Updated 2026-10-12 (CEST, UTC+02:00), WP-124: development history taken
%   out of the help text (it lives in RELEASE_NOTES.md and dev/HANDOVER.md);
%   references point at the API reference. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-187 (readability review, A-008, A-011,
%   E-021, E-027, D-011, low items): Pool, Robust's scope, Verbose's range, when the knobs
%   are checked and the Diagnostics / GaussNewton fields stated in user-tier names.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties
        Estimate   (1,1) string {mustBeMember(Estimate, ["none","noise"])} = "none"
        Pool       (1,1) string {mustBeMember(Pool, ["all","obsType","stream"])} = "stream"   % WP-157
        ArcFactors (1,1) logical = true
        Robust     (1,1) string {mustBeMember(Robust, ["none","huber","igg3","bisquare"])} = "none"
        MaxPasses  (1,1) double {mustBeInteger, mustBePositive} = 10
        Tolerance  (1,1) double {mustBePositive} = 1e-2
        Backend    (1,1) string {mustBeMember(Backend, ["qr","normal"])} = "qr"
        Probes     (1,1) double {mustBeInteger, mustBePositive} = 100
        Seed       double = []
        CacheDays  (1,1) double {mustBePositive} = 1
        Verbose    = false
        OnPass     = []

        Noise       (1,1) struct = lsqvce.Options.noiseDefaults()
        RobustOpts  (1,1) struct = struct('Tuning', [], 'MaxIter', 30, 'Tol', 1e-8, 'Stall', 1e-3)
        Diagnostics (1,1) struct = lsqvce.Options.diagnosticsDefaults()
        Parallel    (1,1) struct = struct('Mode', "serial", 'DistributeDays', false, 'Threshold', 8)
        GaussNewton (1,1) struct = lsqvce.Options.gaussNewtonDefaults()

    end

    methods
        function obj = Options(varargin)
            for k = 1:2:numel(varargin)
                name = char(string(varargin{k}));
                obj.(name) = varargin{k+1};
            end
            obj.validate();
        end

        % group setters MERGE a partial struct onto the defaults, so
        % Options(Noise=struct('Grid', 2160)) and opts.Noise.Grid = 2160 both work
        function obj = set.Noise(obj, s),       obj.Noise       = lsqvce.Options.mergeGroup(lsqvce.Options.noiseDefaults(), s, 'Noise'); end
        function obj = set.RobustOpts(obj, s),  obj.RobustOpts  = lsqvce.Options.mergeGroup(struct('Tuning', [], 'MaxIter', 30, 'Tol', 1e-8, 'Stall', 1e-3), s, 'RobustOpts'); end
        function obj = set.Diagnostics(obj, s), obj.Diagnostics = lsqvce.Options.mergeGroup(lsqvce.Options.diagnosticsDefaults(), s, 'Diagnostics'); end
        function obj = set.Parallel(obj, s),    obj.Parallel    = lsqvce.Options.mergeGroup(struct('Mode', "serial", 'DistributeDays', false, 'Threshold', 8), s, 'Parallel'); end
        function obj = set.GaussNewton(obj, s), obj.GaussNewton = lsqvce.Options.mergeGroup(lsqvce.Options.gaussNewtonDefaults(), s, 'GaussNewton'); end

        function validate(obj)
            % R6 WP-101: "auto" is refused HERE, at assignment. It used to be
            % whitelisted and forwarded verbatim as 'NumLags', where the engine
            % declares a double and the run died mid-way with a
            % MATLAB:validators error the identifier catalogue cannot explain.
            % Nothing in the toolbox ever computed a longest arc for it.
            g = obj.Noise.Grid;
            if ~(isnumeric(g) && isscalar(g) && isfinite(g) && g >= 2 && g == round(g))
                error('lsqvce:Options:badGrid', ...
                    ['Noise.Grid must be an integer >= 2 (got %s). "auto" was ' ...
                     'documented until v5.3 and never implemented; give the ' ...
                     'number of spectral bins you want (60 is the default).'], mat2str(g));
            end
            v = obj.Verbose;
            % R6 WP-95: the range is the one lsqvce.util.verbosity has enforced
            % since 2026-07-19 (level 3 merged into 2). Options accepted 3 and
            % the refusal then came from a driver, by another id, mid-run.
            if isnumeric(v) && ~(isscalar(v) && isfinite(v) && v >= 0 && v <= 2 && v == round(v))
                error('lsqvce:Options:badVerbose', ...
                    'Verbose must be logical or an integer level 0..2 (got %g).', v);
            end
            if ~isempty(obj.OnPass) && ~isa(obj.OnPass, 'function_handle')
                error('lsqvce:Options:badOnPass', 'OnPass must be [] or a function handle @(ctx).');
            end
            % WP-135: checked here, case-insensitively, like Estimate / Robust.
            % It was forwarded raw: "AR" worked under Estimate "none" and died
            % mid-run (MATLAB:validators) under "noise"; "foo" ran until an
            % engine refused it.
            w = obj.Noise.Whitener;
            if ~((ischar(w) || (isstring(w) && isscalar(w))) && ...
                    any(strcmpi(char(w), {'toeplitz', 'ar', 'arma'})))
                error('lsqvce:Options:badWhitener', ...
                    'Noise.Whitener must be "toeplitz", "ar" or "arma" (got %s).', ...
                    lsqvce.Options.fmt(w));
            end
            groups = {'Noise', 'RobustOpts', 'Diagnostics', 'Parallel', 'GaussNewton'};
            d = lsqvce.Options.groupDefaults();
            for k = 1:numel(groups)
                extra = setdiff(fieldnames(obj.(groups{k})), fieldnames(d.(groups{k})));
                if ~isempty(extra)
                    error('lsqvce:Options:badGroupField', ...
                        '%s has no field ''%s'' (fields: %s).', groups{k}, extra{1}, ...
                        strjoin(fieldnames(d.(groups{k})).', ', '));
                end
            end
        end

        function args = engineArgs(obj, target)
            obj.validate();
            target = char(string(target));
            P = obj.Parallel;  N = obj.Noise;
            par = {'Parallel', string(P.Mode), 'DistributeDays', logical(P.DistributeDays), ...
                   'ParallelThreshold', P.Threshold};
            switch target
                case 'adjustBlock'
                    args.nv = [{'Backend', obj.Backend, 'PsdMode', lower(string(N.Whitener))}, par, ...
                               {'Verbose', logical(obj.Verbose), 'Diagnostics', obj.diagnoseNV()}];
                case 'adjustNonlinear'
                    args.nv = [{'MaxIter', obj.MaxPasses, 'TolX', obj.Tolerance, ...
                               'TolF', obj.GaussNewton.TolF, 'Lambda0', obj.GaussNewton.Lambda0, ...
                               'NoiseFloor', logical(obj.GaussNewton.NoiseFloor), ...
                               'Backend', obj.Backend}, par, {'Verbose', logical(obj.Verbose), 'Diagnostics', obj.diagnoseNV(), ...
                               'OnPass', obj.OnPass}];
                case 'adjustRobust'
                    args.nv = [{'Backend', obj.Backend, 'PsdMode', lower(string(N.Whitener)), ...
                               'Influence', obj.Robust, ...
                               'Tuning', obj.RobustOpts.Tuning, 'MaxIter', obj.RobustOpts.MaxIter, ...
                               'Tol', obj.RobustOpts.Tol, 'Stall', obj.RobustOpts.Stall}, par, {'Verbose', logical(obj.Verbose), 'Diagnostics', obj.diagnoseNV(), ...
                               'OnPass', obj.OnPass}];
                case 'adjustVCEjoint'
                    args.nv = {'NumLags', N.Grid, 'MaxIter', obj.MaxPasses, ...
                               'Tol', obj.Tolerance, 'Probes', obj.Probes, 'Seed', obj.Seed, ...
                               'SkipThreshold', N.SkipThreshold, 'Pool', obj.Pool, ...
                               'Verbose', logical(obj.Verbose), ...
                               'Smooth', N.Smooth, 'FreezeRedundancy', N.FreezeRedundancy, ...   % R7-22
                               'Influence', obj.Robust, 'Tuning', obj.RobustOpts.Tuning, ...   % R6 WP-105
                               'OnPass', obj.OnPass};
                case 'diagnose'
                    args.nv = obj.diagnoseNV();
                otherwise
                    error('lsqvce:Options:badTarget', ...
                        ['engineArgs target must be one of adjustBlock, adjustVCEjoint, ' ...
                         'adjustRobust, adjustNonlinear, diagnose (got ''%s'').'], target);
            end
        end

        function s = toStruct(obj)
            mc = metaclass(obj);
            s  = struct();
            for k = 1:numel(mc.PropertyList)
                pr = mc.PropertyList(k);
                if strcmp(pr.GetAccess, 'public') && ~pr.Constant && ~pr.Hidden
                    s.(pr.Name) = obj.(pr.Name);
                end
            end
        end

        function disp(obj)
            groups = lsqvce.Options.groupTable();
            d = lsqvce.Options();                       % defaults for the marker
            fprintf('  lsqvce.Options  (* = default)\n');
            for g = 1:size(groups, 1)
                fprintf('\n  %s\n', groups{g, 1});
                names = groups{g, 2};
                for k = 1:numel(names)
                    n = names{k};
                    v = obj.(n);
                    if isequal(v, d.(n)), mark = '*'; else, mark = ' '; end
                    fprintf('   %s %-12s %s\n', mark, n, lsqvce.Options.fmt(v));
                end
            end
            fprintf('\n');
        end
    end

    methods (Access = private)
        function nv = diagnoseNV(obj)
            D = obj.Diagnostics;
            nv = {'Alpha', D.Alpha, 'Bonferroni', logical(D.Bonferroni), 'Beta', D.Beta, ...
                  'RMin', D.RMin, 'RWeak', D.RWeak, 'Test', string(D.Test), ...
                  'RobustCheck', logical(D.RobustCheck), 'Store', string(D.Store), ...
                  'NWorst', D.NWorst};
        end
    end

    methods (Static)
        function s = noiseDefaults()
            s = struct('Grid', 60, 'Whitener', "toeplitz", ...
                       'Smooth', 1, 'FreezeRedundancy', 1, 'SkipThreshold', 0.2);   % WP-154: Smooth 1
        end
        function s = diagnosticsDefaults()
            s = struct('Alpha', 1e-3, 'Bonferroni', true, 'Beta', 0.2, 'RMin', 0.01, ...
                       'RWeak', 0.1, 'Test', "auto", 'RobustCheck', true, ...
                       'Store', "all", 'NWorst', 1000);
        end
        function g = mergeGroup(d, s, name)
        %MERGEGROUP  Partial struct s onto defaults d; unknown fields refused.
            if ~isstruct(s) || ~isscalar(s)
                error('lsqvce:Options:badGroupField', '%s must be a scalar struct.', name);
            end
            g = d;
            f = fieldnames(s);
            for k = 1:numel(f)
                if ~isfield(d, f{k})
                    error('lsqvce:Options:badGroupField', ...
                        '%s has no field ''%s'' (fields: %s).', name, f{k}, strjoin(fieldnames(d).', ', '));
                end
                g.(f{k}) = s.(f{k});
            end
        end
        function d = gaussNewtonDefaults()
        %GAUSSNEWTONDEFAULTS  The GaussNewton group's defaults, one authority (WP-166).
            d = struct('TolF', 1e-10, 'Lambda0', 1e-6, 'NoiseFloor', false);
        end
        function d = groupDefaults()
            d = struct('Noise', lsqvce.Options.noiseDefaults(), ...
                       'RobustOpts', struct('Tuning', [], 'MaxIter', 30, 'Tol', 1e-8, 'Stall', 1e-3), ...
                       'Diagnostics', lsqvce.Options.diagnosticsDefaults(), ...
                       'Parallel', struct('Mode', "serial", 'DistributeDays', false, 'Threshold', 8), ...
                       'GaussNewton', lsqvce.Options.gaussNewtonDefaults());
        end
    end

    methods (Static, Access = private)
        function t = groupTable()
            t = {'What to estimate',   {'Estimate', 'Pool', 'ArcFactors', 'Robust'}; ...
                 'The loop',           {'MaxPasses', 'Tolerance', 'Probes', 'Seed'}; ...
                 'Run control',        {'Backend', 'CacheDays', 'Verbose', 'OnPass'}; ...
                 'Groups',             {'Noise', 'RobustOpts', 'Diagnostics', 'Parallel', 'GaussNewton'}};
        end
        function s = fmt(v)
            if isa(v, 'function_handle')
                s = func2str(v);
                if s(1) ~= '@', s = ['@' s]; end
            elseif isstring(v) || ischar(v)
                s = ['"' char(v) '"'];
            elseif isstruct(v)
                f = fieldnames(v);
                parts = cell(1, numel(f));
                for k = 1:numel(f)
                    parts{k} = sprintf('%s=%s', f{k}, lsqvce.Options.fmt(v.(f{k})));
                end
                s = ['struct(' strjoin(parts, ', ') ')'];
            elseif islogical(v)
                if v, s = 'true'; else, s = 'false'; end
            elseif isempty(v)
                s = '[]';
            elseif isnumeric(v) && isscalar(v)
                s = num2str(v);
            else
                s = mat2str(v);
            end
        end
    end
end
