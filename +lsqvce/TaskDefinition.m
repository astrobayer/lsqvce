classdef TaskDefinition < handle
%LSQVCE.TASKDEFINITION  Declare a least-squares task: parameters, systems, streams, priors.
%
%   task = lsqvce.TaskDefinition(Days=days)
%   task = lsqvce.TaskDefinition(Days=days, Name=label)
%   task = lsqvce.TaskDefinition.fromMatrices(A, l)
%   task = lsqvce.TaskDefinition.fromMatrices(A, l, Weights=p)
%   task = lsqvce.TaskDefinition.fromBatches(@batchFcn, NumBatches=K, NumUnknowns=u)
%   task = lsqvce.TaskDefinition.fromBatches(@batchFcn, NumBatches=K, X0=x0)
%
%   A TaskDefinition is a handle object you fill with flat add-calls. Every
%   call checks its arguments at once and names the one at fault (a system's
%   Arcs when the first stream that reads them is added); what spans systems
%   or streams -- unique Ids of one kind, a schedule on every stream or none --
%   is checked when the task compiles. Nothing is read until
%   LSQVCE.FIT(task, ...) runs. disp(task) prints what was declared: parameter
%   templates per scope, systems, streams and priors.
%
%   WHERE THE DAILY WORK GOES. A system's Prepare function (addSystem) runs
%   once per system and day, before its streams; each stream's Build function
%   (addStream) runs once per stream and day and returns that day's arcs.
%   Both are called as  f(day, ctx)  with a LSQVCE.DAYCONTEXT.
%
%   The task compiles to the declaration struct of the engines
%   (task.declaration()); the estimate, the noise model and every diagnostic
%   are the engines' own -- this class does no arithmetic.
%
%   METHODS
%     addCommon(task, names, Name=Value)    common parameters (every system sees them)
%       Scope  "common" (default) | "day"   constant over the run, or one per calendar day
%       Valid  [start end] fractional MJD (GPS time) | [] (default: always)   when a "day"
%              row exists: on day d when start < d + 1 and end > d (see TIME below)
%       Info   table, one row per name      your own columns, readable in ctx.Common
%     sys = addSystem(task, name, Name=Value)   an observing system (LSQVCE.SYSTEMDEFINITION)
%       Prepare  @(day, ctx) -> anything    once per system and day; result = ctx.Prepared
%       Settings struct                     paths, models, thresholds; ctx.Settings
%       Days     integer row vector         the system's calendar (default: the task's;
%                                           see TIME below)
%       Arcs     count | id vector | @(day, stream) -> ids   the arc schedule; needed by
%                                           Scope="arc" locals (default: none, the arcs
%                                           are what Build returns)
%       Id       number | single character  an identifier (give every system one, or none);
%                                           it names the system in R's stream keys
%                                           "<sys>|<stream>": x<Id> for a number, the
%                                           character itself; without Id, x<k> for the
%                                           k-th system
%     addPrior(task, name, Name=Value)      a prior group on the common parameters
%       On       regular expression on parameter names (give On or L)
%       L        q x nc operator in the columns task.layout() announces
%       Value    a-priori value, scalar or q x 1 (default 0)
%       Sigma    one standard deviation for the group, absolute, in the unit of the
%                parameters (required; not the relative Sigma of DayData.addArc)
%       Estimate "none" (default) | "scale"   estimate the group's sigma
%       From     pass at which the group becomes active (default 1)
%     lay = layout(task)                    the columns of A and B, with names, before fit
%                                           runs (help lsqvce.TaskDefinition.layout)
%     data = declaration(task)              the engine-tier declaration struct
%   STATIC CONSTRUCTORS (in-memory tasks, no Days; both take addPrior with L only)
%     fromMatrices(A, l, Weights=p)         A m x u, l m x 1, p m x 1 weights (1./sigma.^2)
%     fromBatches(@batchFcn, NumBatches=K, NumUnknowns=u)   [A, l, p] = batchFcn(k)
%     fromBatches(@batchFcn, NumBatches=K, X0=x0)          [J, w, p] = batchFcn(k, x)
%     fromBatches(@batchFcn, NumBatches=K, X0=x0, Groups=names)   [J, w, p, g] = batchFcn(k, x)
%       Groups  1 x G string   observation groups of the nonlinear form (WP-170):
%                              g (m x 1) is each row's index into names.
%                              lsqvce.fit(task, Estimate="noise") estimates one
%                              variance factor per group; R.noise.groups reports
%                              the factors with their redundancies (both
%                              Estimate values)
%
%   TIME  (the one statement; every other help refers here)
%     Days   integer MJD in GPS time; day d covers [d, d+1) (fractional MJD, GPS
%            time, in Valid). Any distinct integers work when no Valid window is
%            used -- the EXAMPLE's Days=1:3 is such a case.
%     t      seconds on any origin (DayData.addArc); only lags enter the noise
%            law; psd/arma laws assume uniform sampling within an arc.
%
%   INPUT
%     Days  1 x D double   integer day identifiers, each once (MJD, GPS time; see TIME)
%     Name  1x1 string     a label for the run (default "")
%   OUTPUT
%     task  1x1 lsqvce.TaskDefinition   the declaration, empty until filled
%
%   ACCURACY
%     Not applicable: bookkeeping -- names, scopes and handles turned into the
%     engines' declaration; no floating-point result. A fit of a
%     TaskDefinition equals the fit of the hand-written declaration BITWISE
%     (test_taskDefinition, testCompiledTaskFitsBitwiseLikeTheStruct).
%
%   ERRORS  (raised by the call that makes the mistake, before any data is read)
%     lsqvce:TaskDefinition:duplicateName    a name is used twice: commons, the
%                                            locals of a system, a local named like
%                                            a common, systems, streams, priors
%     lsqvce:SystemDefinition:badName        a stream name that is not a valid
%                                            MATLAB identifier (it becomes a field)
%     lsqvce:TaskDefinition:badValid         Valid is not [] or [start end] with
%                                            start <= end
%     lsqvce:TaskDefinition:infoRows         Info has not one row per name
%     lsqvce:TaskDefinition:badHandle        Prepare or Build is not a function
%                                            handle taking (day, ctx)
%     lsqvce:TaskDefinition:missingArgument  a required Name-Value argument is
%                                            missing (Sigma, NumBatches)
%     lsqvce:SystemDefinition:missingArgument
%                                            addStream without Build or Noise
%     lsqvce:TaskDefinition:priorTarget      a prior gives both On and L, or neither
%     lsqvce:TaskDefinition:wrongKind        addCommon / addSystem / a prior with On
%                                            on an in-memory task
%     lsqvce:TaskDefinition:badGroups        Groups without X0, or names that are
%                                            empty or repeated (fromBatches)
%     lsqvce:SystemDefinition:badArcs        an Arcs that is no count, no vector of
%                                            distinct positive integer ids and no
%                                            function handle (raised by the addStream
%                                            that reads it); a system mixes scheduled
%                                            and unscheduled streams
%     lsqvce:SystemDefinition:badId          a system's Id is neither a finite real
%                                            number nor a single character
%     lsqvce:TaskDefinition:incomplete       declaration() of a task without a
%                                            common parameter or a system
%     lsqvce:SystemDefinition:incomplete     declaration() of a task with a system
%                                            without a stream or a calendar
%     MATLAB:validators:*                    a Name-Value value of the wrong kind
%                                            (Scope, Estimate, Days, ...)
%
%   EXAMPLE
%     % the Build: one expression (addArc returns the day's DayData); it returns the
%     % same rows for the same day on every read (its noise is seeded by the day)
%     tOf = @(day) (0:99).' + 100 * day;
%     obs = @(day) 2 + 3e-3 * tOf(day) + 0.1 * randn(RandStream('twister', 'Seed', day), 100, 1);
%     buildLine = @(day, ctx) ctx.newDay().addArc([ones(100, 1), tOf(day) / 1e3], obs(day), tOf(day));
%     task = lsqvce.TaskDefinition(Days=1:3);
%     task.addCommon(["a" "b"]);
%     sys = task.addSystem("line");
%     sys.addStream("y", Build=buildLine, Noise=lsqvce.Noise.white(0.1));
%     R = lsqvce.fit(task);
%
%   See also LSQVCE.SYSTEMDEFINITION, LSQVCE.NOISE, LSQVCE.DAYCONTEXT, LSQVCE.DAYDATA,
%            LSQVCE.FIT, LSQVCE.OPTIONS
%
%   Created 2026-11-02 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- level v7, WP-160.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-023, D-004; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties (SetAccess = private)
        Kind (1,1) string = "streaming"   % "streaming" (the constructor) | "matrices"
                                          % (fromMatrices) | "batched" (fromBatches)
        Days double = []                  % the default calendar (1 x D)
        Name (1,1) string = ""            % the run label
    end

    properties (Access = private)
        Commons = struct('Name', {}, 'Scope', {}, 'Valid', {}, 'Info', {})
        Systems = {}                      % 1 x M cell of lsqvce.SystemDefinition
        Priors = struct('Name', {}, 'On', {}, 'L', {}, 'Value', {}, 'Sigma', {}, ...
                        'Estimate', {}, 'From', {})
        InMemory = struct()               % the matrices / batched declaration
    end

    methods
        function obj = TaskDefinition(varargin)
            arguments (Repeating)
                varargin
            end
            opts = lsqvce.internal.optionsEntry("TaskDefinition", string.empty, varargin);
            if ~isempty(opts.Days), obj.Days = reshape(opts.Days, 1, []); end
            obj.Name = opts.Name;
        end

        function addCommon(obj, names, varargin)
            arguments
                obj (1,1) lsqvce.TaskDefinition
                names {mustBeText, mustBeNonzeroLengthText}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "TaskDefinition_addCommon", "Info", varargin);
            data = dataArguments_TaskDefinition_addCommon(dataPairs{:});
            obj.requireKind("streaming", 'addCommon');
            names = lsqvce.TaskDefinition.nameList(names);
            lsqvce.TaskDefinition.checkNew(names, string({obj.Commons.Name}), 'common parameter');
            valid = lsqvce.TaskDefinition.checkValid(opts.Valid);
            info = lsqvce.TaskDefinition.infoRows(data.Info, numel(names));
            for k = 1:numel(names)
                obj.Commons(end + 1) = struct('Name', names(k), 'Scope', opts.Scope, ...
                                              'Valid', valid, 'Info', info{k});
            end
        end

        function sys = addSystem(obj, name, varargin)
            arguments
                obj (1,1) lsqvce.TaskDefinition
                name (1,1) string {mustBeNonzeroLengthText}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "TaskDefinition_addSystem", ["Prepare" "Settings" "Arcs" "Id"], varargin);
            data = dataArguments_TaskDefinition_addSystem(dataPairs{:});
            for dataName = string(fieldnames(data))'
                opts.(dataName) = data.(dataName);
            end
            obj.requireKind("streaming", 'addSystem');
            have = string(cellfun(@(s) s.Name, obj.Systems, 'UniformOutput', false));
            lsqvce.TaskDefinition.checkNew(name, have, 'system');
            if ~isempty(opts.Prepare)
                lsqvce.TaskDefinition.checkHandle(opts.Prepare, 'Prepare');
            end
            sys = lsqvce.SystemDefinition(name, opts);
            obj.Systems{end + 1} = sys;
        end

        function addPrior(obj, name, varargin)
            arguments
                obj (1,1) lsqvce.TaskDefinition
                name (1,1) string {mustBeNonzeroLengthText}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "TaskDefinition_addPrior", ["L" "Value"], varargin);
            data = dataArguments_TaskDefinition_addPrior(dataPairs{:});
            opts.L = data.L;   % data beside the choices (never stamped)
            opts.Value = data.Value;   % data beside the choices (never stamped)
            if opts.On ~= "" && obj.Kind ~= "streaming"
                error('lsqvce:TaskDefinition:wrongKind', ...
                      ['addPrior(..., On=...) matches parameter names; an in-memory task has ' ...
                       'none -- give the operator L instead.']);
            end
            obj.Priors(end + 1) = lsqvce.TaskDefinition.priorEntry(name, opts, string({obj.Priors.Name}));
        end

        function lay = layout(obj)
            % LAYOUT  The column layout fit will use -- so you can declare priors in it.
            %   lay = task.layout()
            %
            %   The toolbox derives from the task (scopes, calendar, arc schedules,
            %   validity) which column of A and of every system's B belongs to which
            %   instantiated parameter. layout announces that layout BEFORE fit runs, so
            %   that a prior operator L (task.addPrior(..., L=...) in the columns of A,
            %   sys.addPrior(..., L=...) in the columns of B) can be written in it --
            %   the only knowledge your regularisation and the toolbox share. It reads
            %   the same plans fit builds (LSQVCE.ENGINE.LAYOUTDECLARATION on the
            %   compiled declaration) and no data.
            %
            %   OUTPUT  lay   1x1 struct
            %     .nc            1x1        columns of A
            %     .common        nc x 1 struct (.name .row .day)   the name, the template
            %                               row (its position in addCommon order) and (for
            %                               "day" commons) the day of every column of A
            %     .systems(k)    1x1 struct per system, in addSystem order:
            %        .name       string     the system's name
            %        .nl         1x1        columns of B
            %        .local      nl x 1 struct (.name .row .day .arc)   the same for every
            %                               column of B
            %        .col        @(row, day, arc) -> column     lookup: the column of
            %                               template row `row` on `day` (and `arc` for
            %                               "arc" locals; [] otherwise); 0 when that
            %                               instance does not exist
            %     .colCommon     @(row, day) -> column          the same for A ([] day
            %                               for "common" templates)
            %   Days and validity windows: MJD, GPS time (TIME in help lsqvce.TaskDefinition).
            %
            %   EXAMPLE  (the mean of a "day" common over the calendar is zero)
            %     task = lsqvce.TaskDefinition(Days=1:3);
            %     task.addCommon("trend");
            %     task.addCommon("offset", Scope="day");          % one column per day
            %     sys = task.addSystem("gauge");
            %     sys.addStream("y", Build=@(day, ctx) ctx.newDay(), Noise=lsqvce.Noise.white(0.1));
            %     % (layout reads no data, so a Build that adds no arc serves here)
            %     lay = task.layout();
            %     c   = find([lay.common.name] == "offset");
            %     L   = zeros(1, lay.nc);  L(c) = 1 / numel(c);
            %     task.addPrior("offsetMean", L=L, Sigma=1e-3);
            %
            %   ERRORS
            %     lsqvce:TaskDefinition:wrongKind     an in-memory task (fromMatrices,
            %                                         fromBatches) has no layout to announce
            %     lsqvce:TaskDefinition:incomplete    the task does not compile yet (no
            %                                         common parameter, no system)
            %     lsqvce:SystemDefinition:incomplete  a system without a stream or a calendar
            %
            %   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface A-023, D-004; 8.0.0):
            %   the help of the removed function lsqvce.layout, which called this method.
            %   With assistance from Claude (Anthropic), model Claude Opus 5.5.
            obj.requireKind("streaming", 'layout');
            lay = lsqvce.engine.layoutDeclaration(obj.declaration());
            names = string({obj.Commons.Name});
            for j = 1:numel(lay.common)
                lay.common(j).name = names(lay.common(j).row);
            end
            for k = 1:numel(lay.systems)
                lay.systems(k).name = obj.Systems{k}.Name;
                lnames = obj.Systems{k}.localNames();
                for c = 1:numel(lay.systems(k).local)
                    lay.systems(k).local(c).name = lnames(lay.systems(k).local(c).row);
                end
            end
        end

        function data = declaration(obj)
            % DECLARATION  The engine-tier declaration struct this task compiles to.
            switch obj.Kind
                case "matrices"
                    data = obj.InMemory;
                case "batched"
                    data = obj.InMemory;
                otherwise
                    data = obj.streamingDeclaration();
            end
            if ~isempty(obj.Priors)
                data.priors = lsqvce.TaskDefinition.compilePriors(obj.Priors);
            end
        end

        function disp(obj)
            if obj.Kind ~= "streaming"
                fprintf('  lsqvce.TaskDefinition %s (%s), %d prior group(s)\n', ...
                        lsqvce.TaskDefinition.quoted(obj.Name), obj.Kind, numel(obj.Priors));
                return
            end
            sc = string({obj.Commons.Scope});
            fprintf('  lsqvce.TaskDefinition %s, %d calendar day(s)\n', ...
                    lsqvce.TaskDefinition.quoted(obj.Name), numel(obj.Days));
            fprintf('    common parameters: %d template(s) (common %d, day %d)\n', ...
                    numel(sc), sum(sc == "common"), sum(sc == "day"));
            for k = 1:numel(obj.Systems)
                fprintf('    %s\n', obj.Systems{k}.summary());
            end
            for j = 1:numel(obj.Priors)
                fprintf('    prior %s\n', lsqvce.TaskDefinition.priorSummary(obj.Priors(j)));
            end
        end
    end

    methods (Static)
        function task = fromMatrices(A, l, varargin)
            arguments
                A (:,:) {mustBeNumeric}
                l (:,1) {mustBeNumeric}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "TaskDefinition_fromMatrices", ["Weights"], varargin);
            data = dataArguments_TaskDefinition_fromMatrices(dataPairs{:});
            opts.Weights = data.Weights;   % data beside the choices (never stamped)
            task = lsqvce.TaskDefinition();
            task.Kind = "matrices";
            task.InMemory = struct('A', A, 'l', l);
            if ~isempty(opts.Weights), task.InMemory.p = opts.Weights; end
        end

        function task = fromBatches(batchFcn, varargin)
            arguments
                batchFcn (1,1) function_handle
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "TaskDefinition_fromBatches", ["X0"], varargin);
            data = dataArguments_TaskDefinition_fromBatches(dataPairs{:});
            opts.X0 = data.X0;   % data beside the choices (never stamped)
            if isempty(opts.NumBatches)
                error('lsqvce:TaskDefinition:missingArgument', ...
                      'fromBatches needs NumBatches=K, the number of batches batchFcn serves.');
            end
            if ~isempty(opts.Groups)
                % WP-170: observation groups, named once; batchFcn's 4th output indexes them
                if isempty(opts.X0)
                    error('lsqvce:TaskDefinition:badGroups', ...
                          ['Groups belong to the nonlinear form: give X0 (the linear form has ' ...
                           'no group factors).']);
                end
                if any(strlength(opts.Groups) == 0) || numel(unique(opts.Groups)) < numel(opts.Groups)
                    error('lsqvce:TaskDefinition:badGroups', ...
                          'Groups must be distinct, non-empty names (got %s).', ...
                          strjoin('"' + opts.Groups + '"', ', '));
                end
            end
            task = lsqvce.TaskDefinition();
            task.Kind = "batched";
            task.InMemory = struct('batchFcn', batchFcn, 'numBatches', opts.NumBatches);
            if ~isempty(opts.NumUnknowns), task.InMemory.numUnknowns = opts.NumUnknowns; end
            if ~isempty(opts.X0), task.InMemory.x0 = opts.X0; end
            if ~isempty(opts.Groups), task.InMemory.groups = opts.Groups; end
        end
    end

    methods (Static, Hidden)
        function names = nameList(names)
            % NAMELIST  Text input -> 1 x n string row.
            names = reshape(string(names), 1, []);
        end

        function checkNew(names, have, what)
            % CHECKNEW  Refuse a name used twice (within NAMES or against HAVE).
            names = reshape(string(names), 1, []);
            [u, ~, j] = unique(names);
            dup = u(accumarray(j(:), 1) > 1);
            if isempty(dup), dup = intersect(names, have); end
            if ~isempty(dup)
                error('lsqvce:TaskDefinition:duplicateName', ...
                      'The %s name "%s" is used twice -- every name is unique.', what, dup(1));
            end
        end

        function v = checkValid(v)
            % CHECKVALID  [] or [start end] with start <= end (fractional MJD).
            if isempty(v)
                v = [];
                return
            end
            if numel(v) ~= 2 || v(1) > v(2)
                error('lsqvce:TaskDefinition:badValid', ...
                      'Valid must be [] (always) or [start end] in fractional MJD with start <= end.');
            end
            v = reshape(v, 1, 2);
        end

        function rows = infoRows(T, n)
            % INFOROWS  One struct per name from the Info table (empty structs without one).
            rows = repmat({struct()}, 1, n);
            if isempty(T) && width(T) == 0, return, end
            if height(T) ~= n
                error('lsqvce:TaskDefinition:infoRows', ...
                      'Info must have one row per name (%d), not %d.', n, height(T));
            end
            for k = 1:n, rows{k} = table2struct(T(k, :)); end
        end

        function checkHandle(h, what)
            % CHECKHANDLE  A function handle that can take (day, ctx).
            if ~isa(h, 'function_handle') || ~isscalar(h)
                error('lsqvce:TaskDefinition:badHandle', ...
                      '%s must be a function handle @(day, ctx), not a %s.', what, class(h));
            end
            try
                n = nargin(h);
            catch ME %#ok<NASGU> -- PROCEED: a handle not on the path yet is checked by fit,
                return                     % which refuses it under lsqvce:makeLoader:buildDay
            end
            if n >= 0 && n < 2
                error('lsqvce:TaskDefinition:badHandle', ...
                      '%s must take two arguments, (day, ctx); %s takes %d.', what, func2str(h), n);
            end
        end

        function e = priorEntry(name, opts, have)
            % PRIORENTRY  One prior group, validated (shared by the task and its systems).
            lsqvce.TaskDefinition.checkNew(name, have, 'prior');
            if (opts.On ~= "") == ~isempty(opts.L)
                error('lsqvce:TaskDefinition:priorTarget', ...
                      'Prior "%s": give either On (a name pattern) or L (an operator), not both or neither.', ...
                      name);
            end
            if isempty(opts.Sigma)
                error('lsqvce:TaskDefinition:missingArgument', ...
                      'Prior "%s" needs Sigma=s, one standard deviation for the group.', name);
            end
            e = struct('Name', name, 'On', opts.On, 'L', opts.L, 'Value', opts.Value, ...
                       'Sigma', opts.Sigma, 'Estimate', opts.Estimate, 'From', opts.From);
        end

        function P = compilePriors(G)
            % COMPILEPRIORS  Prior entries -> the engines' prior struct array.
            P = struct('group', {}, 'L', {}, 'x0', {}, 'sigma', {}, 'from', {}, ...
                       'name', {}, 'estimate', {});
            for j = 1:numel(G)
                grp = [];
                if G(j).On ~= "", grp = char(G(j).On); end
                P(j) = struct('group', grp, 'L', G(j).L, 'x0', G(j).Value, 'sigma', G(j).Sigma, ...
                              'from', G(j).From, 'name', char(G(j).Name), ...
                              'estimate', G(j).Estimate);
            end
        end

        function s = priorSummary(g)
            % PRIORSUMMARY  One line per prior group for disp.
            if g.On ~= ""
                what = sprintf('On %s', g.On);
            else
                what = sprintf('L %d x %d', size(g.L, 1), size(g.L, 2));
            end
            s = sprintf('%s: %s, sigma %g, estimate %s, from pass %d', ...
                        g.Name, what, g.Sigma, g.Estimate, g.From);
        end

        function s = quoted(name)
            % QUOTED  "name" or (unnamed).
            if name == "", s = '(unnamed)'; else, s = sprintf('"%s"', name); end
        end
    end

    methods (Access = private)
        function requireKind(obj, kind, what)
            if obj.Kind ~= kind
                error('lsqvce:TaskDefinition:wrongKind', ...
                      '%s is for a streaming task; this task was made by from%s.', what, ...
                      lsqvce.TaskDefinition.kindWord(obj.Kind));
            end
        end

        function data = streamingDeclaration(obj)
            % STREAMINGDECLARATION  The streaming declaration: commonParams, days, systems, paramColumns.
            if isempty(obj.Commons) || isempty(obj.Systems)
                error('lsqvce:TaskDefinition:incomplete', ...
                      'A task needs at least one addCommon and one addSystem before it can be fitted.');
            end
            cnames = string({obj.Commons.Name});
            useValid = ~all(cellfun(@isempty, {obj.Commons.Valid}));
            for k = 1:numel(obj.Systems)
                useValid = useValid || obj.Systems{k}.usesValidity();
            end
            data = struct();
            data.commonParams = lsqvce.TaskDefinition.templateTable(obj.Commons, useValid);
            if ~isempty(obj.Days), data.days = obj.Days; end
            S = cell(1, numel(obj.Systems));
            for k = 1:numel(obj.Systems)
                S{k} = obj.Systems{k}.compile(obj.Commons, useValid, ~isempty(obj.Days));
            end
            data.systems = [S{:}];
            if useValid, data.paramColumns = struct('name', 2, 'start', 3, 'end', 4); end
            % a local named like a common would make ctx.cols and the priors ambiguous
            for k = 1:numel(obj.Systems)
                clash = intersect(obj.Systems{k}.localNames(), cnames);
                if ~isempty(clash)
                    error('lsqvce:TaskDefinition:duplicateName', ...
                          'System "%s" has a local parameter "%s", which is also a common parameter.', ...
                          obj.Systems{k}.Name, clash(1));
                end
            end
        end
    end

    methods (Static, Hidden)
        function T = templateTable(entries, useValid)
            % TEMPLATETABLE  {scope, name[, start, end]} rows of the engines' template table.
            n = numel(entries);
            T = cell(n, 2 + 2 * useValid);
            for r = 1:n
                T{r, 1} = char(entries(r).Scope);
                T{r, 2} = char(entries(r).Name);
                if useValid
                    v = entries(r).Valid;
                    if isempty(v), T{r, 3} = []; T{r, 4} = []; else, T{r, 3} = v(1); T{r, 4} = v(2); end
                end
            end
        end

        function w = kindWord(kind)
            if kind == "matrices", w = 'Matrices'; else, w = 'Batches'; end
        end
    end
end

function data = dataArguments_TaskDefinition_addCommon(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Info table = table()
end
end

function data = dataArguments_TaskDefinition_addSystem(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Prepare = []
    data.Settings (1,1) struct = struct()
    data.Arcs = []
    data.Id = []
end
end

function data = dataArguments_TaskDefinition_addPrior(data)
% The data this function takes by name: what is no option (options standard, section 2);
% arrays that grow with the data are data (they are never stamped).
arguments
    data.L double = []
    data.Value double = 0
end
end

function data = dataArguments_TaskDefinition_fromBatches(data)
% The data this function takes by name: what is no option (options standard, section 2);
% arrays that grow with the data are data (they are never stamped).
arguments
    data.X0 (:,1) double = []
end
end

function data = dataArguments_TaskDefinition_fromMatrices(data)
% The data this function takes by name: what is no option (options standard, section 2);
% arrays that grow with the data are data (they are never stamped).
arguments
    data.Weights (:,1) double = []
end
end
