function L = batchSystem(u, batchFcn, nBatch, opt)
%LSQVCE.ENGINE.BATCHSYSTEM  A batch source as ONE streaming system (local-free by default).
%   L = lsqvce.engine.batchSystem(u, batchFcn, nBatch)
%   L = lsqvce.engine.batchSystem(u, batchFcn, nBatch, 'State', xState, ...)
%
%   THE adapter that lets the in-memory and batched fit kinds ride the block
%   path (R5 M2, WP-81 rounds 2a/2c'; finding H-02: a batch problem is a
%   streaming problem with nl = 0): batch k becomes day k, one arc per day,
%   no local block, rows PRE-WHITENED by sqrt(p) so the declared law is
%   diag(1). Returns the Loader object lsqvce.engine.makeLoader builds for it,
%   ready for adjustBlock / adjustRobust / adjustNonlinear.
%
%   Linear source:      [A, l]    = batchFcn(k)   or   [A, l, p] = batchFcn(k)
%   Nonlinear source:   [A, w, p] = batchFcn(k, x)  -- when 'State' is given,
%   the day builder reads the CURRENT x from xState('x') at every call, so a
%   Gauss-Newton driver re-linearises by writing xState('x') and re-reading.
%   Grouped source:     [A, w, p, g] = batchFcn(k, x)  with 'NumGroups' G > 0
%   (WP-170): g (m x 1) names each row's observation group, 1..G. Batch k is
%   then day k with G arcs, arc g holding the rows of group g (an empty cell
%   where the batch has none), so a per-arc pass -- the redundancy pass of
%   LSQVCE.ENGINE.ADJUSTNONLINEAR's group factors -- sees the groups. The rows
%   of group g are divided by sqrt(f(g)), f = xState('factors') (G x 1, the
%   groups' variance factors; all ones while the key is absent).
%
%   INPUT
%     u         1x1 double          number of unknowns (columns of A)
%     batchFcn  1x1 function_handle the batch source (called through
%                                   lsqvce.util.callUser; count learned once)
%     nBatch    1x1 double          number of batches (>= 1)
%   NAME-VALUE
%     'State'   containers.Map | []  when non-empty, batchFcn(k, State('x'))
%     'Name'    char               the system's label (default 'batch')
%     'LocalColumns'  1 x nl double  columns of the source's rows that are this
%                                  system's LOCAL parameters (default [], none):
%                                  the rows are then full width, A = rows(:, 1:u)
%                                  and B = rows(:, LocalColumns) -- how snoop's
%                                  clean re-solve rebuilds a block-arrow system
%                                  from its batches (WP-86 part 3)
%     'SystemId'      1x1          the system's identifier (default 1)
%     'NumGroups'     1x1 double   observation groups G (default 0: none, one
%                                  arc per batch). G > 0 needs 'State' and a
%                                  batchFcn with four outputs (WP-170)
%   OUTPUT
%     L  1x1 struct   the Loader (see LSQVCE.ENGINE.MAKELOADER)
%
%   ERRORS
%     lsqvce:batchSystem:badSource   batchFcn is not a function handle
%     lsqvce:batchSystem:badMatrix   a batch returned A/l of inconsistent size
%     lsqvce:batchSystem:weightMatrix a batch returned a weight argument that is
%                                    neither m x 1 nor an m x m SPD matrix, or
%                                    m x 1 weights that are negative or not finite
%     lsqvce:batchSystem:badGroups   (NumGroups > 0) g is not m x 1 integers in
%                                    1..G, or 'State' is missing
%     lsqvce:batchSystem:groupCoupling (NumGroups > 0) an m x m weight matrix
%                                    couples rows of different groups: a variance
%                                    factor per group needs P block-diagonal by group
%     + whatever batchFcn throws, as lsqvce:callUser:threw with the cause
%
%   ACCURACY  exact: pre-whitening by sqrt(p) is the diagonal-P GLS identity;
%   the per-observation residual the block path reports is the whitened one,
%   sqrt(p) .* v. With groups, the Cholesky factor of a P that is
%   block-diagonal by group has no entry between groups (no fill-in across
%   disconnected blocks: exact zeros), so the split into arcs after whitening
%   is exact too.
%   A row of weight p = 0 keeps its index but is NOT an observation (WP-133):
%   it leaves the degrees of freedom and the verdict calls it 'rejected'.
%
%   EXAMPLE
%     L = lsqvce.engine.batchSystem(3, @(k) deal(A, l, p), 1);
%     R = lsqvce.engine.adjustBlock({L}, 1);
%
%   See also LSQVCE.FIT, LSQVCE.ENGINE.MAKELOADER, LSQVCE.ENGINE.ADJUSTNONLINEAR
%
%   Updated 2026-11-27 (CET, UTC+01:00), WP-170 (issue #225): 'NumGroups' --
%   observation groups as arcs, a variance factor per group from
%   xState('factors'). With assistance from Claude (Anthropic), model Claude
%   Opus 5.5.
%   Updated 2026-10-13 (CEST, UTC+02:00), WP-133: m x 1 weights must be >= 0
%   and finite; a zero weight marks its row excluded (out of the dof). With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-11 (CEST, UTC+02:00), R7 WP-86 part 3 (R7-24):
%   'LocalColumns' / 'SystemId': a batch source of full-width rows can stand
%   for a system WITH locals (snoop's block re-solve). With assistance from
%   Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-09-09 (CEST, UTC+02:00), R6 WP-102 (v6): the batch day
%   returns its one arc as one cell (the v6 day contract). With assistance
%   from Claude (Anthropic), model Claude Fable 5.1.
%   Created 2026-09-02 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.1 -- R5 Level M2, WP-81 round 2c'
%   (moved out of lsqvce.fit so the engine drivers can build the same system).

arguments
    u (1,1) double {mustBeInteger, mustBePositive}
    batchFcn
    nBatch (1,1) double {mustBeInteger, mustBePositive}
    opt.State = []
    opt.Name (1,:) char = 'batch'
    opt.LocalColumns (1,:) double {mustBeInteger, mustBePositive} = zeros(1, 0)
    opt.SystemId = 1
    opt.NumGroups (1,1) double {mustBeInteger, mustBeNonnegative} = 0
end
    if ~isa(batchFcn, 'function_handle')
        error('lsqvce:batchSystem:badSource', 'batchFcn must be a function handle.');
    end
    if opt.NumGroups > 0 && isempty(opt.State)
        error('lsqvce:batchSystem:badGroups', ...
              'observation groups (NumGroups %d) need the nonlinear source: give ''State''.', ...
              opt.NumGroups);
    end
    % nc / cols carried here: the non-scoped loader passes no info struct
    po = struct('batchFcn', batchFcn, 'state', opt.State, 'nc', u, 'cols', opt.LocalColumns, ...
                'nGroups', opt.NumGroups);
    arcs = @(day, obsType) 1;                         % one arc per batch
    if opt.NumGroups > 0, arcs = opt.NumGroups; end   % WP-170: arc g = group g
    % R5 M5 5b': a RE-LINEARISING source (State given) must never be served
    % from the loader's day cache -- the cache would return the day built at
    % the previous x, and Gauss-Newton would take one step and then see the
    % same numbers for ever (found by the trilateration oracle: "converged"
    % to the wrong point). Linear sources keep the cache.
    L = lsqvce.engine.makeLoader(@batchDay, 'Cache', isempty(opt.State), ...
            'ObservationTypes', {'obs'}, ...
            'Covariance', struct('obs', struct('type', 'diag', 'sigma', 1)), ...
            'Arcs', arcs, ...
            'NumCommon', u, 'NumLocal', numel(opt.LocalColumns), 'Days', 1:nBatch, ...
            'SystemId', opt.SystemId, 'Name', opt.Name, 'ProcessingOptions', po);
end

function D = batchDay(day, ~, ~, ~, po, ~)
%BATCHDAY  One batch as one day with unit-weight rows (its locals, if any,
%   sliced from the full-width rows).
    g = [];
    if isempty(po.state)
        [~, A, l, p] = lsqvce.util.callUser(po.batchFcn, 2, 3, 'batchFcn(k)', day);
    elseif po.nGroups == 0
        x = po.state('x');
        [~, A, l, p] = lsqvce.util.callUser(po.batchFcn, 2, 3, 'batchFcn(k, x)', day, x);
    else
        x = po.state('x');
        [~, A, l, p, g] = lsqvce.util.callUser(po.batchFcn, 4, 4, 'batchFcn(k, x)', day, x);
    end
    l = l(:);  m = numel(l);  ex = {};
    width = max([po.nc, po.cols]);                % full-width rows when locals are sliced
    badWidth = size(A, 2) < width || (isempty(po.cols) && size(A, 2) ~= width);
    if ~isnumeric(A) || size(A, 1) ~= m || badWidth
        error('lsqvce:batchSystem:badMatrix', ...
              'batch %d returned A %s and l %d x 1; expected A %d x %d.', ...
              day, mat2str(size(A)), m, m, width);
    end
    if ~isempty(p)
        if isvector(p) && numel(p) == m
            % WP-133 (review 3 finding 17): a negative weight made the rows
            % complex (the QR and normal backends then disagreed: |p| against
            % p); a zero weight deletes the row but kept it in the count --
            % sigma0 0.753 for 0.949 with 10 of 30 rows at weight 0
            if any(~isfinite(p(:))) || any(p(:) < 0)
                error('lsqvce:batchSystem:weightMatrix', ...
                      'batch %d returned weights that are negative or not finite; a weight is >= 0.', day);
            end
            s = sqrt(p(:));
            A = s .* A;  l = s .* l;
            if any(p(:) == 0), ex = {p(:) == 0}; end
        elseif ismatrix(p) && isequal(size(p), [m m])
            % a full weight matrix P = W'W (correlated rows within the batch):
            % whitening by W is the exact GLS identity (R5 M5 5b'); P must be SPD
            if po.nGroups > 0
                gc = groupsOf(g, m, po.nGroups, day);
                if any(p(gc ~= gc.') ~= 0)              % WP-170: no weight between groups
                    error('lsqvce:batchSystem:groupCoupling', ...
                          ['batch %d returned a weight matrix that couples rows of different ' ...
                           'groups; a variance factor per group needs P block-diagonal by group.'], day);
                end
            end
            [W, flag] = chol(full(p));
            if flag > 0
                error('lsqvce:batchSystem:weightMatrix', ...
                      'batch %d returned a %d x %d weight matrix that is not positive definite.', day, m, m);
            end
            A = W * A;  l = W * l;
        else
            error('lsqvce:batchSystem:weightMatrix', ...
                  ['batch %d returned a %s weight argument; expected m x 1 weights ' ...
                   'or an m x m positive-definite weight matrix (m = %d).'], day, mat2str(size(p)), m);
        end
    end
    B = A(:, po.cols);  A = A(:, 1:po.nc);        % whitened together, then split
    if po.nGroups > 0
        D = groupArcs(A, B, l, groupsOf(g, m, po.nGroups, day), ex, po);
        return
    end
    D.A = {A};  D.B = {B};  D.l = {l};  D.t = {(1:m).'};   % v6: one cell = one arc
    if ~isempty(ex), D.excluded = ex; end         % weight 0: kept for its index, not an observation
end

function g = groupsOf(g, m, G, day)
%GROUPSOF  WP-170: the batch's group vector, checked -- m x 1 integers in 1..G.
    if ~isnumeric(g) || numel(g) ~= m || any(~isfinite(g(:))) || any(g(:) ~= round(g(:))) ...
            || any(g(:) < 1) || any(g(:) > G)
        error('lsqvce:batchSystem:badGroups', ...
              ['batch %d returned a %s %s group vector; expected %d x 1 numeric integers ' ...
               'in 1..%d (the index of each row''s group in the declared Groups).'], ...
              day, mat2str(size(g)), class(g), m, G);
    end
    g = double(g(:));
end

function D = groupArcs(A, B, l, g, ex, po)
%GROUPARCS  WP-170: the whitened rows of one batch as G arcs, arc k the rows
%   of group k (an empty cell where there are none), each row divided by
%   sqrt(f(k)), f the groups' current variance factors.
    G = po.nGroups;  f = ones(G, 1);
    if isKey(po.state, 'factors'), f = po.state('factors'); end
    s = 1 ./ sqrt(f(g));                          % one scale per row, from its group
    A = s .* A;  B = s .* B;  l = s .* l;
    t = (1:numel(l)).';
    D.A = cell(1, G);  D.B = cell(1, G);  D.l = cell(1, G);  D.t = cell(1, G);
    if ~isempty(ex), D.excluded = cell(1, G); end
    for k = 1:G
        r = g == k;
        D.A{k} = A(r, :);  D.B{k} = B(r, :);  D.l{k} = l(r);  D.t{k} = t(r);
        if ~isempty(ex), D.excluded{k} = ex{1}(r); end
    end
end
