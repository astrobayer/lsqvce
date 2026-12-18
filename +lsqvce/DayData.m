classdef DayData < handle
%LSQVCE.DAYDATA  The arcs one Build returns for one stream and one day.
%
%   out = ctx.newDay()                              made by LSQVCE.DAYCONTEXT only
%   out.addArc(A, l, t)                             one arc, no local parameters
%   out.addArc(A, l, t, Local={names, P; ...})      local partials by name
%   out.addArc(A, l, t, B=B)                        local partials as one m x nl matrix
%   out.addArc(..., Sigma=s, Excluded=e, Arc=id)
%   out = out.addArc(...)                           the same DayData back, so a Build can
%                                                   be one expression (see EXAMPLE)
%
%   Build adds the arcs of its day one by one and returns OUT. Every row is
%   RAW: observed minus computed, never whitened or scaled by a weight -- the
%   toolbox whitens each arc from the stream's LSQVCE.NOISE and its per-epoch
%   Sigma, and eliminates the local parameters arc by arc. An arc may be
%   empty (0 rows): a data gap.
%
%   LOCAL PARTIALS, ONE OF TWO WAYS PER ARC
%     Local={names, P}   P m x numel(names); several rows {names1, P1; names2, P2}.
%                        The scope of each name decides its column: this arc's
%                        block (Scope="arc"), this day's (Scope="day") or the
%                        system's (Scope="system"). The usual way.
%     B=B                m x ctx.NumLocal (may be sparse), every column taken from
%                        ctx.cols(names, Arc=id) -- for partials that already form
%                        one matrix. Never computes an offset by hand.
%   Neither: the arc sees no local parameter (B is all zero).
%
%   ARC SCHEDULE. Without a declared schedule (no Arcs on the system or
%   stream) the arcs are those added, in order. With one, the arcs are
%   ctx.ArcIds: addArc fills them in order, Arc=id places an arc out of
%   order, and a scheduled id never added is a data gap.
%
%   INPUT (addArc)
%     A         m x nc double      design of the common parameters, nc = ctx.NumCommon,
%                                  columns in addCommon order (Scope="day" commons at
%                                  ctx.cols(names))
%     l         m x 1 double       observed minus computed
%     t         m x 1 double       epoch of each row in SECONDS, any origin (only lags
%                                  enter the noise law; Days and t: see
%                                  LSQVCE.TASKDEFINITION)
%   NAME-VALUE (addArc)
%     Local     n x 2 cell         {names, partials} rows (default: none)
%     B         m x nl double      the local design as one matrix (default: none)
%     Sigma     e x 1 | e x d | e x d x d double   the per-epoch accuracy, a
%                                  dimensionless scale relative to the law's sigma:
%                                  standard deviations per epoch or per axis, or a
%                                  relative covariance when e x d x d (e = m / d
%                                  epochs) (default: none, D = I)
%     Excluded  m x 1 logical      rows of weight 0, kept for their index; YOU set
%                                  them to zero in A, B and l (fit refuses a marked
%                                  row that is not zero, lsqvce:makeLoader:badDay)
%                                  (default: none)
%     Arc       scheduled arc id   place this arc (default: the next scheduled one)
%   OUTPUT
%     out       1x1 lsqvce.DayData   a handle: addArc adds to it, and returns it
%                                    when asked for an output
%
%   ACCURACY
%     Not applicable: it places given numbers into the engines' arc cells
%     without arithmetic. Local= and the equivalent B= give the bitwise same
%     fit (test_taskDefinition).
%
%   ERRORS  (raised while the day is read; fit passes them unchanged)
%     lsqvce:DayData:localAndB        one arc gives both Local and B
%     lsqvce:DayData:badLocal         Local is not an n x 2 cell of {names, P} with P
%                                     m x numel(names), or names a column twice
%     lsqvce:DayData:badArc           Arc without a schedule, an id the day does not
%                                     schedule, an arc added twice, or more arcs than
%                                     scheduled
%     lsqvce:DayContext:unknownName   a Local name that is not a local parameter of the
%                                     system on this day
%     lsqvce:DayContext:arcRequired   an arc-scoped Local without a scheduled arc
%     lsqvce:makeLoader:*             the engines' checks of the day (row counts,
%                                     Sigma shapes), with day and stream named
%
%   EXAMPLE
%     % the Build: one expression (addArc returns the day's DayData), two arcs a day
%     gauge = @(t) [cos(2 * pi * t / 3600), sin(2 * pi * t / 3600)];
%     tOf   = @(a) 3600 * a + 30 * (0:119).';
%     bad   = @(a) (1:120).' == 7 & a == 2;                  % one flagged epoch on arc 2
%     keep  = @(M, a) M .* ~bad(a);                          % a flagged row is zeroed by you
%     obs   = @(day, a) gauge(tOf(a)) * [0.8; -0.3] + 0.5 * a ...
%                       + 0.1 * randn(RandStream('twister', 'Seed', 10 * day + a), 120, 1);
%     P     = [ones(120, 1), 30 * (0:119).' / 3600];         % bias and drift partials
%     arc   = @(out, day, a) out.addArc(keep(gauge(tOf(a)), a), keep(obs(day, a), a), tOf(a), ...
%                 Local={'bias', keep(P(:, 1), a); 'drift', keep(P(:, 2), a)}, Excluded=bad(a));
%     buildArcs = @(day, ctx) arc(arc(ctx.newDay(), day, 1), day, 2);
%     task = lsqvce.TaskDefinition(Days=1:2);
%     task.addCommon(["cosAmp" "sinAmp"]);
%     sys = task.addSystem("gauge", Arcs=2);
%     sys.addLocal(["bias" "drift"], Scope="arc");
%     sys.addStream("y", Build=buildArcs, Noise=lsqvce.Noise.white(0.1));
%     R = lsqvce.fit(task);
%
%   See also LSQVCE.DAYCONTEXT, LSQVCE.SYSTEMDEFINITION, LSQVCE.NOISE
%
%   Created 2026-11-02 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.5 -- level v7, WP-160.
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-004; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

    properties (SetAccess = private)
        Day double = []
        Stream (1,1) string = ""
        System (1,1) string = ""
    end

    properties (Access = private)
        Ctx                       % the lsqvce.DayContext of this call
        Arcs = struct('Pos', {}, 'A', {}, 'B', {}, 'l', {}, 't', {}, 'Sigma', {}, 'Excluded', {})
        Next = 1                  % the next scheduled position
    end

    methods (Access = {?lsqvce.DayContext})
        function obj = DayData(ctx)
            obj.Ctx = ctx;
            obj.Day = ctx.Day;
            obj.Stream = ctx.Stream;
            obj.System = ctx.System;
        end
    end

    methods
        function varargout = addArc(obj, A, l, t, varargin)
            arguments
                obj (1,1) lsqvce.DayData
                A (:,:) {mustBeNumeric}
                l (:,1) {mustBeNumeric}
                t (:,1) {mustBeNumeric}
            end
            arguments (Repeating)
                varargin
            end
            [opts, dataPairs] = lsqvce.internal.optionsEntry( ...
                "DayData_addArc", ["Local" "B" "Sigma" "Excluded"], varargin);
            data = dataArguments_DayData_addArc(dataPairs{:});
            if ~isempty(data.Local) && ~isempty(data.B)
                error('lsqvce:DayData:localAndB', ...
                      ['Stream "%s", day %s: an arc gives its local partials either by name ' ...
                       '(Local=) or as a matrix (B=), not both.'], obj.Stream, string(obj.Day));
            end
            pos = obj.position(opts.Arc);
            ids = obj.Ctx.ArcIds;
            arcId = [];
            if ~isempty(ids), arcId = ids(pos); end
            m = size(A, 1);
            if ~isempty(data.B)
                B = data.B;
            elseif ~isempty(data.Local)
                B = obj.placeLocal(data.Local, m, arcId);
            elseif obj.Ctx.NumLocal == 0
                B = zeros(m, 0);
            else
                B = sparse(m, obj.Ctx.NumLocal);
            end
            obj.Arcs(end + 1) = struct('Pos', pos, 'A', A, 'B', B, 'l', l, 't', t, ...
                                       'Sigma', data.Sigma, 'Excluded', data.Excluded);
            % WP-189: the DayData back on request, so a Build can be one expression,
            % @(day, ctx) ctx.newDay().addArc(...); a statement call returns nothing.
            if nargout > 0, varargout{1} = obj; end
        end
    end

    methods (Hidden)
        function tf = belongsTo(obj, ctx)
            % BELONGSTO  True for the DayData of this context's day and stream.
            tf = isequal(obj.Day, ctx.Day) && obj.Stream == ctx.Stream && obj.System == ctx.System;
        end

        function D = toEngineDay(obj)
            % TOENGINEDAY  The engines' day: 1 x nArc cells A, B, l, t (+ Cep, excluded, nAxis).
            ids = obj.Ctx.ArcIds;
            n = numel(obj.Arcs);
            if ~isempty(ids), n = numel(ids); end
            [A, B, l, t, C, E] = deal(cell(1, n));
            for k = 1:numel(obj.Arcs)
                a = obj.Arcs(k);
                A{a.Pos} = a.A;  B{a.Pos} = a.B;  l{a.Pos} = a.l;  t{a.Pos} = a.t;
                C{a.Pos} = a.Sigma;  E{a.Pos} = a.Excluded;
            end
            D = struct('A', {A}, 'B', {B}, 'l', {l}, 't', {t});
            if ~all(cellfun(@isempty, C)), D.Cep = C; end
            if ~all(cellfun(@isempty, E)), D.excluded = E; end
            ax = obj.Ctx.streamAxes();
            if ax > 1, D.nAxis = ax; end
        end
    end

    methods (Access = private)
        function pos = position(obj, arc)
            ids = obj.Ctx.ArcIds;
            used = [obj.Arcs.Pos];
            if isempty(ids)
                if ~isempty(arc)
                    error('lsqvce:DayData:badArc', ...
                          ['Stream "%s", day %s: Arc=%g needs an arc schedule (Arcs on the system or ' ...
                           'stream); without one the arcs are those added, in order.'], ...
                          obj.Stream, string(obj.Day), arc);
                end
                pos = numel(obj.Arcs) + 1;
                return
            end
            if isempty(arc)
                pos = obj.Next;
            else
                pos = find(ids == arc, 1);
                if isempty(pos)
                    error('lsqvce:DayData:badArc', ...
                          'Stream "%s", day %s: arc %g is not scheduled (scheduled: %s).', ...
                          obj.Stream, string(obj.Day), arc, mat2str(ids));
                end
            end
            if pos > numel(ids) || any(used == pos)
                error('lsqvce:DayData:badArc', ...
                      ['Stream "%s", day %s: the day schedules the arcs %s; an arc was added twice ' ...
                       'or after the last one.'], obj.Stream, string(obj.Day), mat2str(ids));
            end
            obj.Next = pos + 1;
        end

        function B = placeLocal(obj, spec, m, arcId)
            if size(spec, 2) ~= 2
                error('lsqvce:DayData:badLocal', ...
                      'Local must be an n x 2 cell {names, partials; ...} (stream "%s").', obj.Stream);
            end
            B = sparse(m, obj.Ctx.NumLocal);
            seen = zeros(1, 0);
            for r = 1:size(spec, 1)
                names = spec{r, 1};
                P = spec{r, 2};
                if ~(ischar(names) || isstring(names) || iscellstr(names)) || ~isnumeric(P)
                    error('lsqvce:DayData:badLocal', ...
                          'Local row %d must be {names, partials} with text names and numeric partials.', r);
                end
                names = reshape(string(names), 1, []);
                if size(P, 1) ~= m || size(P, 2) ~= numel(names)
                    error('lsqvce:DayData:badLocal', ...
                          'Local row %d: the partials must be %d x %d (rows x names), not %s.', ...
                          r, m, numel(names), mat2str(size(P)));
                end
                c = obj.Ctx.localColumns(names, arcId);
                if any(ismember(c, seen)) || numel(unique(c)) < numel(c)
                    error('lsqvce:DayData:badLocal', ...
                          'Local names one parameter twice in one arc (stream "%s").', obj.Stream);
                end
                seen = [seen, c]; %#ok<AGROW> a handful of rows
                B(:, c) = P;
            end
        end
    end
end

function data = dataArguments_DayData_addArc(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Local cell = {}
    data.B {mustBeNumeric} = []
    data.Sigma {mustBeNumeric} = []
    data.Excluded {mustBeNumericOrLogical} = []
end
end
