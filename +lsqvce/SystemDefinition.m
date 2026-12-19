classdef SystemDefinition < handle
%LSQVCE.SYSTEMDEFINITION  One observing system of a task: local parameters, streams, priors.
%
%   sys = task.addSystem(name, Name=Value)        made by LSQVCE.TASKDEFINITION only
%   sys.addLocal(names, Name=Value)
%   sys.addStream(name, Build=@build, Noise=noise, Name=Value)
%   sys.addPrior(name, Name=Value)
%
%   A system is one satellite, one receiver, or a pair whose observation
%   depends on the local parameters of both (a range-rate between two
%   spacecraft is ONE system). Systems share only the common parameters;
%   each has its own locals, streams, calendar and priors.
%
%   WHERE THE DAILY WORK GOES. The system's Prepare (given to addSystem) runs
%   once per day, before the first stream of the day; each stream's Build
%   (given to addStream) runs once per day and returns the stream's arcs:
%       P   = prepare(day, ctx)       % its result reaches every Build as ctx.Prepared
%       out = build(day, ctx)         % out = ctx.newDay(); out.addArc(...)
%   (LSQVCE.DAYCONTEXT, LSQVCE.DAYDATA). With Options.CacheDays = 1 a day is
%   built twice per pass (accumulation, residual sweep); CacheDays = Inf builds
%   it once per run. Both functions must return the same result for the same day.
%
%   METHODS
%     addLocal(sys, names, Name=Value)      local parameters, eliminated arc by arc
%       Scope  "arc" (default) | "day" | "system"   constant over one arc, one day of
%                                           the system, or the whole run; "arc" needs
%                                           an Arcs schedule on the system or stream
%       Valid  [start end] fractional MJD | [] (default: always)   when the row exists
%              (Days and validity windows: MJD, GPS time; see LSQVCE.TASKDEFINITION)
%       Info   table, one row per name      your own columns, readable in ctx.Local
%     addStream(sys, name, Name=Value)      an observation stream (one observation type);
%                                           name is the stream name in R's stream keys
%                                           "<system Id>|<name>" and in Options.Pool
%       Build      @(day, ctx) -> LSQVCE.DAYDATA   required; once per stream and day
%       Noise      LSQVCE.NOISE              required; the temporal law and its level
%       Estimate   "law" | "scale" | "none"  what Options.Estimate="noise" may change: the
%                                           shape and level (default "law"; "scale"
%                                           for a per-row sigma), the level only, or
%                                           nothing
%       ArcFactors logical                   one variance factor per arc (default:
%                                           Options.ArcFactors)
%       Axes       integer >= 1              axes per epoch, rows epoch-major (default 1)
%       Arcs       as addSystem's Arcs       this stream's own schedule (default: the
%                                           system's)
%     addPrior(sys, name, Name=Value)       a prior group on this system's locals
%       On, L, Value, Sigma, Estimate, From  as LSQVCE.TASKDEFINITION/ADDPRIOR, with L
%                                           q x nl in the columns task.layout() announces
%
%   INPUT   (addSystem's, stored read-only)
%     Name      1x1 string     the system's name, unique in the task
%     Prepare   function_handle | []   @(day, ctx)
%     Settings  1x1 struct     your values; ctx.Settings in Prepare and Build
%     Days      1 x D double   the system's calendar ([] = the task's); MJD, GPS time
%                              (see LSQVCE.TASKDEFINITION)
%     Arcs      [] | double | function_handle   the arc schedule
%     Id        [] | number | char   the system's identifier; names the system in R's
%                                    stream keys (see LSQVCE.TASKDEFINITION)
%   OUTPUT
%     sys       1x1 lsqvce.SystemDefinition   a handle: add-calls change the task
%
%   ACCURACY
%     Not applicable: bookkeeping (names, scopes, handles); no floating-point
%     result. Its compiled system is pinned bitwise against the hand-written
%     one in test_taskDefinition.
%
%   ERRORS
%     lsqvce:SystemDefinition:badName          a stream name that is not a MATLAB identifier
%     lsqvce:SystemDefinition:missingArgument  addStream without Build or Noise
%     lsqvce:SystemDefinition:badArcs          addStream: the stream's Arcs, or the system's
%                                              it inherits, is no count, no vector of
%                                              distinct positive integer ids and no
%                                              function handle; (at declaration) some
%                                              streams have a schedule and others none
%     lsqvce:SystemDefinition:badId            addSystem: Id is neither a finite real number
%                                              nor a single character
%     lsqvce:SystemDefinition:incomplete       (at declaration) a system without a stream,
%                                              or without a calendar
%     raised by the checks this class shares with LSQVCE.TASKDEFINITION:
%     lsqvce:TaskDefinition:duplicateName      a local, stream or prior name used twice
%     lsqvce:TaskDefinition:badValid           Valid is not [] or [start end], start <= end
%     lsqvce:TaskDefinition:infoRows           Info has not one row per name
%     lsqvce:TaskDefinition:badHandle          Build is not a function handle of (day, ctx)
%     lsqvce:TaskDefinition:missingArgument    a prior without Sigma
%     lsqvce:TaskDefinition:priorTarget        a prior gives both On and L, or neither
%     MATLAB:validators:*                      Scope, Estimate, Axes of the wrong kind
%
%   EXAMPLE
%     task = lsqvce.TaskDefinition(Days=59396:59426);
%     task.addCommon(compose("C%d_%d", [2 2 2].', [0 1 2].'));
%     grace = task.addSystem("GRACE-FO", Prepare=@prepareGrace, Arcs=4);
%     grace.addLocal(["x0" "y0" "z0" "vx0" "vy0" "vz0"], Scope="arc");
%     grace.addLocal("accScale", Scope="day");
%     grace.addPrior("accScale", On="^accScale", Value=1, Sigma=0.02, Estimate="scale");
%     grace.addStream("kbr", Build=@buildKbr, Noise=lsqvce.Noise.white(1e-7));
%
%   See also LSQVCE.TASKDEFINITION, LSQVCE.NOISE, LSQVCE.DAYCONTEXT, LSQVCE.DAYDATA
%
%   Created 2026-11-02 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- level v7, WP-160.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-004; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties (SetAccess = private)
        Name (1,1) string = ""
        Prepare = []
        Settings (1,1) struct = struct()
        Days double = []
        Arcs = []
        Id = []
    end

    properties (Access = private)
        Locals = struct('Name', {}, 'Scope', {}, 'Valid', {}, 'Info', {})
        Streams = struct('Name', {}, 'Build', {}, 'Noise', {}, 'Estimate', {}, ...
                         'ArcFactors', {}, 'Axes', {}, 'Arcs', {})
        Priors = struct('Name', {}, 'On', {}, 'L', {}, 'Value', {}, 'Sigma', {}, ...
                        'Estimate', {}, 'From', {})
    end

    methods (Access = {?lsqvce.TaskDefinition})
        function obj = SystemDefinition(name, opts)
            lsqvce.SystemDefinition.checkId(opts.Id, name);     % WP-191 (D-012): fit's rule, at addSystem
            obj.Name = name;
            obj.Prepare = opts.Prepare;
            obj.Settings = opts.Settings;
            obj.Days = [];
            if ~isempty(opts.Days), obj.Days = reshape(opts.Days, 1, []); end
            obj.Arcs = opts.Arcs;
            obj.Id = opts.Id;
        end
    end

    methods
        function addLocal(obj, names, varargin)
            arguments
                obj (1,1) lsqvce.SystemDefinition
                names {mustBeText, mustBeNonzeroLengthText}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "SystemDefinition_addLocal", "Info", varargin);
            data = dataArguments_SystemDefinition_addLocal(dataPairs{:});
            names = lsqvce.TaskDefinition.nameList(names);
            lsqvce.TaskDefinition.checkNew(names, obj.localNames(), 'local parameter');
            valid = lsqvce.TaskDefinition.checkValid(opts.Valid);
            info = lsqvce.TaskDefinition.infoRows(data.Info, numel(names));
            for k = 1:numel(names)
                obj.Locals(end + 1) = struct('Name', names(k), 'Scope', opts.Scope, ...
                                             'Valid', valid, 'Info', info{k});
            end
        end

        function addStream(obj, name, varargin)
            arguments
                obj (1,1) lsqvce.SystemDefinition
                name (1,1) string {mustBeNonzeroLengthText}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "SystemDefinition_addStream", ["Build" "Noise" "Arcs"], varargin);
            data = dataArguments_SystemDefinition_addStream(dataPairs{:});
            if ~isvarname(name)
                error('lsqvce:SystemDefinition:badName', ...
                      ['Stream name "%s" must be a valid MATLAB identifier (letters, digits, ' ...
                       'underscores, starting with a letter).'], name);
            end
            lsqvce.TaskDefinition.checkNew(name, string({obj.Streams.Name}), 'stream');
            if isempty(data.Build) || isempty(data.Noise)
                error('lsqvce:SystemDefinition:missingArgument', ...
                      'addStream("%s", ...) needs Build=@build and Noise=lsqvce.Noise.<law>(...).', name);
            end
            lsqvce.TaskDefinition.checkHandle(data.Build, 'Build');
            % WP-191 (D-012): the schedule this stream will be read with, by fit's rule --
            % its own, or the system's when it has none (a system struct is the engine's
            % per-stream form and is left to fit)
            if ~isempty(data.Arcs)
                lsqvce.SystemDefinition.checkArcs(data.Arcs, sprintf('Stream "%s": Arcs', name));
            elseif ~isempty(obj.Arcs) && ~isstruct(obj.Arcs)
                lsqvce.SystemDefinition.checkArcs(obj.Arcs, ...
                    sprintf('System "%s": Arcs (the schedule of stream "%s")', obj.Name, name));
            end
            obj.Streams(end + 1) = struct('Name', name, 'Build', data.Build, 'Noise', data.Noise, ...
                                          'Estimate', opts.Estimate, 'ArcFactors', opts.ArcFactors, ...
                                          'Axes', opts.Axes, 'Arcs', {data.Arcs});
        end

        function addPrior(obj, name, varargin)
            arguments
                obj (1,1) lsqvce.SystemDefinition
                name (1,1) string {mustBeNonzeroLengthText}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "SystemDefinition_addPrior", ["L" "Value"], varargin);
            data = dataArguments_SystemDefinition_addPrior(dataPairs{:});
            opts.L = data.L;   % data beside the choices (never stamped)
            opts.Value = data.Value;   % data beside the choices (never stamped)
            obj.Priors(end + 1) = lsqvce.TaskDefinition.priorEntry(name, opts, string({obj.Priors.Name}));
        end
    end

    methods (Access = {?lsqvce.TaskDefinition})
        function n = localNames(obj)
            n = string({obj.Locals.Name});
        end

        function tf = usesValidity(obj)
            tf = ~all(cellfun(@isempty, {obj.Locals.Valid}));
        end

        function s = summary(obj)
            sc = string({obj.Locals.Scope});
            prep = 'no Prepare';
            if ~isempty(obj.Prepare), prep = ['Prepare ' func2str(obj.Prepare)]; end
            s = sprintf('system "%s": locals %d (arc %d, day %d, system %d); streams %s; %s; %d prior(s)', ...
                        obj.Name, numel(sc), sum(sc == "arc"), sum(sc == "day"), sum(sc == "system"), ...
                        strjoin(string({obj.Streams.Name}), ', '), prep, numel(obj.Priors));
        end

        function s = compile(obj, commons, useValid, taskHasDays)
            % COMPILE  The engines' system struct; Build and Prepare behind generated handles.
            if isempty(obj.Streams)
                error('lsqvce:SystemDefinition:incomplete', ...
                      'System "%s" has no stream: add one with addStream.', obj.Name);
            end
            if isempty(obj.Days) && ~taskHasDays
                error('lsqvce:SystemDefinition:incomplete', ...
                      'System "%s" has no calendar: give the task Days=..., or the system Days=....', obj.Name);
            end
            own = ~cellfun(@isempty, {obj.Streams.Arcs});
            sched = own | ~isempty(obj.Arcs);
            if any(sched) && ~all(sched)
                error('lsqvce:SystemDefinition:badArcs', ...
                      ['System "%s": give every stream an arc schedule (Arcs on the system or the ' ...
                       'stream), or none.'], obj.Name);
            end
            arcs = obj.Arcs;
            if any(own)
                arcs = struct();
                for j = 1:numel(obj.Streams)
                    a = obj.Streams(j).Arcs;
                    if isempty(a), a = obj.Arcs; end
                    arcs.(char(obj.Streams(j).Name)) = a;
                end
            end
            cov = struct();
            spec = struct('System', obj.Name, 'HasPrepare', ~isempty(obj.Prepare), ...
                          'CommonNames', string({commons.Name}), 'CommonScopes', string({commons.Scope}), ...
                          'CommonInfo', {{commons.Info}}, 'LocalNames', obj.localNames(), ...
                          'LocalScopes', string({obj.Locals.Scope}), 'LocalInfo', {{obj.Locals.Info}}, ...
                          'Prepare', {obj.Prepare}, 'SystemArcs', {obj.Arcs}, ...
                          'Streams', struct('Name', {}, 'Build', {}, ...
                          'Axes', {}, 'Arcs', {}));
            for j = 1:numel(obj.Streams)
                st = obj.Streams(j);
                c = st.Noise.spec();
                if ~isempty(st.Estimate), c.estimate = st.Estimate; end
                if ~isempty(st.ArcFactors), c.arcFactors = st.ArcFactors; end
                cov.(char(st.Name)) = c;
                a = st.Arcs;
                if isempty(a), a = obj.Arcs; end
                spec.Streams(j) = struct('Name', st.Name, 'Build', st.Build, 'Axes', st.Axes, 'Arcs', {a});
            end
            prep = [];
            if ~isempty(obj.Prepare)
                prep = @(day, common, local, procOpt, info) ...
                    lsqvce.DayContext.runPrepare(spec, day, procOpt, info);
            end
            loc = [];
            if ~isempty(obj.Locals), loc = lsqvce.TaskDefinition.templateTable(obj.Locals, useValid); end
            s = struct('buildDay', @(day, obsType, common, local, procOpt, info) ...
                           lsqvce.DayContext.runBuild(spec, day, obsType, procOpt, info), ...
                       'covariance', cov, 'localParams', {loc}, 'arcs', {arcs}, ...
                       'days', obj.Days, 'id', obj.Id, 'name', char(obj.Name), ...
                       'processingOptions', obj.Settings, ...
                       'priors', lsqvce.TaskDefinition.compilePriors(obj.Priors), ...
                       'prepareDay', {prep});
        end
    end

    methods (Static, Access = private)
        function checkId(id, name)
            % CHECKID  [] or an id fit accepts: a finite real numeric scalar or one character
            %   (lsqvce.engine.declaration's rule, lsqvce:fit:badId; WP-191, D-012).
            if isempty(id), return, end
            if ~((isnumeric(id) && isscalar(id) && isreal(id) && isfinite(id)) || ...
                 (ischar(id) && isscalar(id)) || ...
                 (isstring(id) && isscalar(id) && strlength(id) == 1))
                error('lsqvce:SystemDefinition:badId', ...
                      'System "%s": Id must be a finite real number or a single character (got a %s of size %s).', ...
                      name, class(id), mat2str(size(id)));
            end
        end

        function checkArcs(arcs, what)
            % CHECKARCS  A non-empty schedule fit can read: a function handle, a count (a
            %   numeric scalar), or a vector of distinct positive integer arc ids
            %   (lsqvce.engine.makeLoader's rule, lsqvce:makeLoader:badArcs and, for text,
            %   lsqvce:fit:badArcs; WP-191, D-012). WHAT names the argument in the message.
            if isa(arcs, 'function_handle') || (isnumeric(arcs) && isscalar(arcs)), return, end
            ok = isnumeric(arcs);
            if ok
                v = arcs(:).';
                ok = all(isfinite(v)) && all(v >= 1) && all(v == round(v)) && numel(unique(v)) == numel(v);
            end
            if ~ok
                error('lsqvce:SystemDefinition:badArcs', ...
                      ['%s must be a count, a vector of distinct positive integer arc ids, or a ' ...
                       'function handle @(day, stream) (got a %s of size %s).'], ...
                      what, class(arcs), mat2str(size(arcs)));
            end
        end
    end
end

function data = dataArguments_SystemDefinition_addLocal(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Info table = table()
end
end

function data = dataArguments_SystemDefinition_addStream(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Build = []
    data.Noise lsqvce.Noise {mustBeScalarOrEmpty} = lsqvce.Noise.empty
    data.Arcs = []
end
end

function data = dataArguments_SystemDefinition_addPrior(data)
% The data this function takes by name: what is no option (options standard, section 2);
% arrays that grow with the data are data (they are never stamped).
arguments
    data.L double = []
    data.Value double = 0
end
end
