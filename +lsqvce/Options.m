classdef Options
%LSQVCE.OPTIONS  The one settings object for LSQVCE.FIT: 12 knobs and 5 groups.
%
%   opts = lsqvce.Options()                       every default
%   opts = lsqvce.Options(Name, Value, ...)       override some (names in any case, as
%                                                 on fit; an unknown name or an unpaired
%                                                 argument is refused by MATLAB)
%   opts.Name = Value                             change one later (a typed knob and a
%                                                 group field name are checked at once;
%                                                 Verbose, OnPass, NoiseEstimation.Grid
%                                                 and NoiseEstimation.Whitener when
%                                                 fit runs)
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
%                                   (RobustOpts.MaxPasses / .Tolerance belong to
%                                   the stand-alone IRLS only)
%     MaxPasses  double  10         the pass budget of the variance-component
%                                   loop and of Gauss-Newton. IRLS has its OWN
%                                   budget, RobustOpts.MaxPasses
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
%     NumProbes  double  100        Hutchinson probes for the per-lag
%                                   redundancies; an integer >= 1 (Ellmer's
%                                   value is 100). The joint estimator has no
%                                   exact route, so 0 is refused
%     TraceSeed  [] | double        RNG seed for the probes (recorded)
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
%     FileID     [] | double        file identifier from fopen the run's messages go
%                                   to (-1: none); [] keeps lsqvce.util.log's
%                                   (ci-admin R8, 10.1.0)
%     ShowOnScreen [] | logical     print the run's messages on screen; [] keeps
%                                   lsqvce.util.log's (R8, 10.1.0)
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
%     NoiseEstimation  how the noise is estimated (Estimate "noise") and how a
%                  PSD law whitens -- not a law itself: a stream's law is its
%                  Noise= (LSQVCE.NOISE)
%                  Grid 60             spectral bins of the estimated law, 0 ..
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
%     RobustOpts   Tuning [], MaxPasses 30 (IRLS passes), Tolerance 1e-8 (step, in
%                  formal sigma),                  (Stall: IRLS circling below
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
%                  Test "auto"|"pope"|"baarda"|"mad"|"none"   the outlier statistic;
%                                    "none" leaves the whole pass out (R.report,
%                                    R.systematic, R.snoop, R.reliability and
%                                    R.ellipse then refuse),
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
%                  Lambda0 1e-6      the starting damping (0 = start undamped:
%                                    the damping falls tenfold per accepted
%                                    step, and with weakly determined
%                                    unknowns it holds the steps back until
%                                    it is 0, seven steps on; a rejected
%                                    step turns it on again either way)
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
%     lsqvce:Options:badGrid       NoiseEstimation.Grid is not an integer >= 2
%     lsqvce:Options:badVerbose    Verbose is neither logical nor an integer 0..2
%     lsqvce:Options:badOnPass     OnPass is neither [] nor a function handle
%     lsqvce:Options:badWhitener   NoiseEstimation.Whitener is not "toeplitz" | "ar" | "arma"
%                                  (any case)
%     lsqvce:Options:badGroupField a group struct carries an unknown field
%     lsqvce:Options:badTarget     engineArgs target is unknown
%
%   EXAMPLE
%     opts = lsqvce.Options(Estimate="noise", Pool="obsType");
%     opts.NoiseEstimation.Grid = 2160;  opts.Parallel.Mode = "parfor";
%     % Robust ~= "none" together with Estimate = "noise" runs the robust pass
%     % inside the joint loop:
%     opts.Robust = "huber";
%     disp(opts)                   % the run policy, engine defaults marked *
%     % R = lsqvce.fit(task, opts) then runs a task (LSQVCE.TASKDEFINITION) under it
%
%   See also LSQVCE.FIT, LSQVCE.RESULTS, the API reference, CHANGELOG.md
%
%   Created 2026-09-03 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.1 -- R5 Level M5, WP-87 (v5 interface).
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-001, A-018, A-009, A-010; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-12-09 (CET, UTC+01:00), WP-197 (a rejected confirming step at the noise floor; Lambda0's help).
%   With assistance from Claude (Anthropic), model Claude Fable 5.2.
%   Updated 2026-12-21 (UTC), WP-209 (messages through the carried logbook, ci-admin R8; 10.1.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties
        Estimate   (1,1) string {mustBeMember(Estimate, ["none","noise"])} = "none"
        Pool       (1,1) string {mustBeMember(Pool, ["all","obsType","stream"])} = "stream"   % WP-157
        ArcFactors (1,1) logical = true
        Robust     (1,1) string {mustBeMember(Robust, ["none","huber","igg3","bisquare"])} = "none"
        MaxPasses  (1,1) double {mustBeInteger, mustBePositive} = 10
        Tolerance  (1,1) double {mustBePositive} = 1e-2
        Backend    (1,1) string {mustBeMember(Backend, ["qr","normal"])} = "qr"
        NumProbes  (1,1) double {mustBeInteger, mustBePositive} = 100
        TraceSeed  double = []
        CacheDays  (1,1) double {mustBePositive} = 1
        Verbose    = false
        FileID     = []                % R8 (10.1.0): [] = lsqvce.util.log's file identifier
        ShowOnScreen = []              % R8 (10.1.0): [] = lsqvce.util.log's screen flag
        OnPass     = []

        NoiseEstimation (1,1) struct = lsqvce.Options.noiseEstimationDefaults()   % WP-192 (A-010)
        RobustOpts  (1,1) struct = lsqvce.Options.robustOptsDefaults()
        Diagnostics (1,1) struct = lsqvce.Options.diagnosticsDefaults()
        Parallel    (1,1) struct = lsqvce.Options.parallelDefaults()
        GaussNewton (1,1) struct = lsqvce.Options.gaussNewtonDefaults()

    end

    methods
        function obj = Options(varargin)
            % The options standard: the values come through the common options
            % engine (target "Options" of lsqvce.optionSet: pairs, a struct, or
            % both; names exact); OnPass is data (a function handle).
            [o, dataPairs] = lsqvce.internal.optionsEntry("Options", "OnPass", varargin);
            for f = string(fieldnames(rmfield(o, "meta")))'
                obj.(f) = lsqvce.Options.withoutMeta(o.(f));
            end
            for k = 1:2:numel(dataPairs)
                obj.(dataPairs{k}) = dataPairs{k + 1};
            end
            obj.validate();
        end

        % group setters MERGE a partial struct onto the defaults, so
        % Options(NoiseEstimation=struct('Grid', 2160)) and opts.NoiseEstimation.Grid = 2160 both work
        function obj = set.NoiseEstimation(obj, s), obj.NoiseEstimation = lsqvce.Options.mergeGroup(lsqvce.Options.noiseEstimationDefaults(), s, 'NoiseEstimation'); end
        function obj = set.RobustOpts(obj, s),  obj.RobustOpts  = lsqvce.Options.mergeGroup(lsqvce.Options.robustOptsDefaults(), s, 'RobustOpts'); end
        function obj = set.Diagnostics(obj, s), obj.Diagnostics = lsqvce.Options.mergeGroup(lsqvce.Options.diagnosticsDefaults(), s, 'Diagnostics'); end
        function obj = set.Parallel(obj, s),    obj.Parallel    = lsqvce.Options.mergeGroup(lsqvce.Options.parallelDefaults(), s, 'Parallel'); end
        function obj = set.GaussNewton(obj, s), obj.GaussNewton = lsqvce.Options.mergeGroup(lsqvce.Options.gaussNewtonDefaults(), s, 'GaussNewton'); end

        function validate(obj)
            % R6 WP-101: "auto" is refused HERE, at assignment. It used to be
            % whitelisted and forwarded verbatim as 'NumLags', where the engine
            % declares a double and the run died mid-way with a
            % MATLAB:validators error the identifier catalogue cannot explain.
            % Nothing in the toolbox ever computed a longest arc for it.
            g = obj.NoiseEstimation.Grid;
            if ~(isnumeric(g) && isscalar(g) && isfinite(g) && g >= 2 && g == round(g))
                error('lsqvce:Options:badGrid', ...
                    ['NoiseEstimation.Grid must be an integer >= 2 (got %s). "auto" was ' ...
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
            w = obj.NoiseEstimation.Whitener;
            if ~((ischar(w) || (isstring(w) && isscalar(w))) && ...
                    any(strcmpi(char(w), {'toeplitz', 'ar', 'arma'})))
                error('lsqvce:Options:badWhitener', ...
                    'NoiseEstimation.Whitener must be "toeplitz", "ar" or "arma" (got %s).', ...
                    lsqvce.Options.fmt(w));
            end
            groups = {'NoiseEstimation', 'RobustOpts', 'Diagnostics', 'Parallel', 'GaussNewton'};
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
            P = obj.Parallel;  N = obj.NoiseEstimation;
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
                               'Tuning', obj.RobustOpts.Tuning, 'MaxIter', obj.RobustOpts.MaxPasses, ...
                               'Tol', obj.RobustOpts.Tolerance, 'Stall', obj.RobustOpts.Stall}, par, {'Verbose', logical(obj.Verbose), 'Diagnostics', obj.diagnoseNV(), ...
                               'OnPass', obj.OnPass}];
                case 'adjustVCEjoint'
                    args.nv = {'NumLags', N.Grid, 'MaxIter', obj.MaxPasses, ...
                               'Tol', obj.Tolerance, 'NumProbes', obj.NumProbes, 'TraceSeed', obj.TraceSeed, ...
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
                    fprintf('   %s %-15s %s\n', mark, n, lsqvce.Options.fmt(v));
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
        function obj = over(obj, args)
        %OVER  The options a call CHOSE, laid over OBJ (lsqvce.fit's pairs over an object).
        %   A group given in part overrides the fields it names and keeps OBJ's others
        %   (WP-131). What the engine took from defaults (o.meta.assumed) is not chosen.
            [o, dataPairs] = lsqvce.internal.optionsEntry("Options", "OnPass", args);
            assumed = string(o.meta.assumed);
            for f = string(fieldnames(rmfield(o, "meta")))'
                if isstruct(o.(f))
                    s = obj.(f);
                    for g = string(fieldnames(lsqvce.Options.withoutMeta(o.(f))))'
                        if ~any(assumed == f + "." + g) && ~any(assumed == f)
                            s.(g) = o.(f).(g);
                        end
                    end
                    obj.(f) = s;
                elseif ~any(assumed == f)
                    obj.(f) = o.(f);
                end
            end
            for k = 1:2:numel(dataPairs)
                obj.(dataPairs{k}) = dataPairs{k + 1};
            end
            obj.validate();
        end
        function s = withoutMeta(s)
        %WITHOUTMETA  A group struct without the engine's stamp (the groups refuse unknown fields).
            if isstruct(s) && isfield(s, "meta")
                s = rmfield(s, "meta");
            end
        end
        function s = noiseEstimationDefaults()
        %NOISEESTIMATIONDEFAULTS  The NoiseEstimation group's defaults: the schema's (one authority).
            s = lsqvce.Options.groupFromSchema("NoiseEstimation");
        end
        function s = diagnosticsDefaults()
            s = lsqvce.Options.groupFromSchema("Diagnostics");
        end
        function s = groupFromSchema(name)
        %GROUPFROMSCHEMA  One group's defaults, read from the target "Options" (the schema is the authority).
        %   The completed defaults are kept for the session: every Options object and every
        %   *Defaults call read them, and running the engine each time cost most of the fast
        %   tier (6215 engine runs in test_lsqvce alone). "clear functions" or "clear classes"
        %   empties the store.
            persistent defaults
            if isempty(defaults)
                defaults = lsqvce.optionSet("Options");
            end
            s = lsqvce.Options.withoutMeta(defaults.(name));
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
        function s = robustOptsDefaults()
        %ROBUSTOPTSDEFAULTS  The RobustOpts group's defaults, one authority (WP-191).
            s = lsqvce.Options.groupFromSchema("RobustOpts");
        end
        function s = parallelDefaults()
        %PARALLELDEFAULTS  The Parallel group's defaults, one authority (WP-191).
            s = lsqvce.Options.groupFromSchema("Parallel");
        end
        function d = gaussNewtonDefaults()
        %GAUSSNEWTONDEFAULTS  The GaussNewton group's defaults, one authority (WP-166).
            d = lsqvce.Options.groupFromSchema("GaussNewton");
        end
        function d = groupDefaults()
            d = struct('NoiseEstimation', lsqvce.Options.noiseEstimationDefaults(), ...
                       'RobustOpts', lsqvce.Options.robustOptsDefaults(), ...
                       'Diagnostics', lsqvce.Options.diagnosticsDefaults(), ...
                       'Parallel', lsqvce.Options.parallelDefaults(), ...
                       'GaussNewton', lsqvce.Options.gaussNewtonDefaults());
        end
    end

    methods (Static, Access = private)
        function t = groupTable()
            t = {'What to estimate',   {'Estimate', 'Pool', 'ArcFactors', 'Robust'}; ...
                 'The loop',           {'MaxPasses', 'Tolerance', 'NumProbes', 'TraceSeed'}; ...
                 'Run control',        {'Backend', 'CacheDays', 'Verbose', 'FileID', 'ShowOnScreen', 'OnPass'}; ...
                 'Groups',             {'NoiseEstimation', 'RobustOpts', 'Diagnostics', 'Parallel', 'GaussNewton'}};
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
