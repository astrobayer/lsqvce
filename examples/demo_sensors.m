function demo_sensors()
%DEMO_SENSORS  The full hierarchy: satellite system / sensor / day.
%
%   DEMO_SENSORS()
%
%   Two satellite systems, each carrying several sensors, each observing over
%   several days. The common gravity field is shared; each system has its own
%   PER-SYSTEM local parameters (a scale factor, say) that all its sensors see.
%
%   THE KEY STRUCTURAL FACT
%   -----------------------
%   A lsqvce.TaskDefinition states the whole hierarchy declaratively:
%     * a SYSTEM is one task.addSystem (its sys.addLocal(..., Scope="system")
%       are the per-system locals -- every sensor of the system sees them);
%     * a SENSOR is a stream: one sys.addStream, with a Build of its own that
%       is called once per (day, sensor);
%     * a DAY is an entry of the task's Days; a sensor that was down on a day
%       is a DATA GAP -- the system's Arcs resolver returns no arcs for it,
%       nothing else changes.
%   No batching logic is yours to write: fit streams (system, sensor, day)
%   in whatever order it likes, and the solution is invariant to that order.
%
%   What the hierarchy DOES buy you is attribution: "GRACE-C, KBR, day 7"
%   instead of "observation 4193" -- every arc is one (system, sensor, day),
%   and so is its variance factor.
%
%   WHAT IT SHOWS, in order: the layout; the symptom (sigma0 far from 1
%   under the claimed weights); the bad day, found FIRST -- one variance
%   factor per sensor-day, read against its stream's median; then the
%   per-sensor variance components with that day left out, each stream
%   against its planted truth. The order is the lesson: a component is an
%   average over its stream, so an event inside it corrupts the level.
%
%   INPUT   none
%   OUTPUT  none (prints the walk-through; ~3 s)
%
%   ACCURACY  (MEASURED 2026-10-16, R2026a, v6.25.2; the data are seeded)
%     The planted event (a 6-sigma offset on GRACE-C / KBR / day 7) comes
%     back at 15.9 x its stream's median factor; every other sensor-day lies
%     between 0.5 and 1.8. Without it, the levels are C|GPS 2.536, C|KBR
%     0.987, C|LRI 0.400, D|KBR 0.988, D|LRI 0.416 against the planted 2.5 /
%     1.0 / 0.4 / 1.0 / 0.4 -- within 4.0 %, sigma0 1.000, converged in 6
%     passes (7 under the stop rule before 6.26.0; the factor run in about
%     14 of its 20). WP-145 measured what the
%     earlier order cost: the levels estimated WITH the event in the data
%     came back C|KBR +46 % and D|KBR +43 % (the shared KBR shape carries
%     it), and the table, normalised on C|KBR, showed LRI and GPS 32 % low
%     while it said they were recovered. Noise.Grid 8 because an arc holds 60
%     samples: the default 60-bin law needed 168 passes on this white noise.
%
%   ERRORS  none of its own; a declaration error is raised by the add-call
%           that makes it (lsqvce:TaskDefinition:*), a mistake inside a Build
%           while the day is read (lsqvce:DayContext:*).
%
%   See also LSQVCE.TASKDEFINITION, LSQVCE.SYSTEMDEFINITION, LSQVCE.DAYCONTEXT,
%   LSQVCE.FIT, LSQVCE.OPTIONS, LSQVCE.RESULTS, DEMO_COMBINE, DEMO_GRACE
%
%   Updated 2026-11-30 (CET, UTC+01:00), WP-174: no clc / clear / close all --
%   an example leaves the caller's session alone. With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-11-02 (CET, UTC+01:00), WP-161: declared as a lsqvce.TaskDefinition, one Build per sensor. With
%   assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Generated with assistance from Claude (Anthropic), Claude Opus 4.8,
%   2026-07-11.
%   Updated 2026-10-18 (CEST, UTC+02:00), WP-154: the bad-day run (the event in
%   the data on purpose) switches the poolNotWhite check off for that run only.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-17 (CEST, UTC+02:00), WP-147: the level run settles in
%   6 passes under the new stop rule (ACCURACY). With assistance from Claude
%   (Anthropic), model Claude Opus 5.5.
%   Updated 2026-10-16 (CEST, UTC+02:00), WP-145: the bad day is found
%   (per-arc factors) BEFORE the variance components, which are estimated
%   without it and shown against the truth stream by stream; Noise.Grid 8;
%   both runs converge. With assistance from Claude (Anthropic), model
%   Claude Opus 5.5.
%   Updated 2026-09-07 (CEST, UTC+02:00), R6 WP-95: the declaration is named
%   the v5 data struct (help block and the STEP 2 banner).
%   With assistance from Claude (Anthropic), model Claude Opus 5.
%   Updated 2026-08-31 (CEST, UTC+02:00), v4 SCOPED tables (Level L11,
%   WP-77): the declaration tables carry the scope column (commonParams
%   'common'|'day', localParams 'arc'|'day'|'system'); localsPerArc left the
%   USER surface. With assistance from Claude (Anthropic), model
%   Claude Fable 5.
%   Updated 2026-08-31 (CEST, UTC+02:00), v3 data contract (Level L10,
%   WP-74; v5 R5 M5): USER surface only -- the v1 combine/batch machinery is gone; the
%   multi-system fit is lsqvce.fit on the one accumulator, replaced
%   by the declarative hierarchy (systems x covariance fields x days), one
%   lsqvce.fit per question (gls for the symptom, Estimate="noise", Pool="stream", ArcFactors=false for the
%   weights), R.residuals() for the attribution. With assistance from
%   Claude (Anthropic), model Claude Fable 5.
%   Updated 2026-10-29 (CET, UTC+01:00), WP-159: the declaration is the data
%   struct of the API reference (it was called "v5"; since v6 a day is one
%   cell per arc). With assistance from Claude (Anthropic), model Claude
%   Opus 5.5.

rs = RandStream('mt19937ar', 'Seed', 2026);

%% ------------------------------------------------------------------------
% THE LAYOUT
% -------------------------------------------------------------------------
uC   = 6;                                   % common: gravity coefficients
sysN = {'GRACE-C', 'GRACE-D'};
sysId = {'C', 'D'};
sens = { {'KBR','LRI','GPS'}, {'KBR','LRI'} };
uL   = [4, 3];                              % PER-SYSTEM locals (all sensors see them)
days = 1:10;
nk   = 60;                                  % observations per (sensor, day)

% The TRUE sensor noise. We will CLAIM sigma = 1 for all of them and let the
% variance components find out otherwise -- which is the normal state of
% affairs when combining instruments whose headers disagree with reality.
sigTrue = containers.Map( ...
    {'KBR','LRI','GPS'}, ...
    {  1.0,  0.4,  2.5});     % LRI is much quieter, GPS much noisier

fprintf('LAYOUT\n');
for i = 1:numel(sysN)
    fprintf('  %-9s  sensors: %-18s  locals: %d\n', ...
            sysN{i}, strjoin(sens{i}, ', '), uL(i));
end
fprintf('  %d days, %d observations per (sensor, day)\n', numel(days), nk);

%% ------------------------------------------------------------------------
% STEP 1 -- generate the data (in real work, each sensor's Build reads from disk)
% -------------------------------------------------------------------------
xC_true = randn(rs, uC, 1);
xL_true = cell(numel(sysN), 1);
store   = cell(numel(sysN), 1);             % store{i} maps 'sensor|day' -> batch
for i = 1:numel(sysN)
    xL_true{i} = randn(rs, uL(i), 1);
    store{i} = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for s = 1:numel(sens{i})
        for d = days
            % simulate an outage: GRACE-D's LRI is down on days 4-5
            if i == 2 && strcmp(sens{i}{s}, 'LRI') && ismember(d, [4 5])
                continue;
            end
            sg = sigTrue(sens{i}{s}) * ones(nk, 1);
            AC = randn(rs, nk, uC);
            AL = randn(rs, nk, uL(i));
            l  = AC*xC_true + AL*xL_true{i} + sg .* randn(rs, nk, 1);
            store{i}(sprintf('%s|%d', sens{i}{s}, d)) = ...
                struct('AC', AC, 'AL', AL, 'l', l);
        end
    end
end

% Plant a bad DAY: a thermal event corrupts GRACE-C's KBR on day 7.
b = store{1}('KBR|7');
b.l = b.l + 6.0;                            % a systematic offset
store{1}('KBR|7') = b;
fprintf('\n  [planted] a 6-sigma offset in GRACE-C / KBR / day 7\n');
fprintf('  [planted] GRACE-D''s LRI is down on days 4-5 (a data gap)\n');

%% ------------------------------------------------------------------------
% STEP 2 -- declare the hierarchy: the lsqvce.TaskDefinition
% -------------------------------------------------------------------------
task = lsqvce.TaskDefinition(Days=days);
task.addCommon(compose("grav%d", 1:uC));                 % Scope "common" (default)
for i = 1:numel(sysN)
    sys = task.addSystem(sysN{i}, Arcs=makeSchedule(store{i}), ...   % ragged: none on an outage day
                         Id=sysId{i});
    localNames = compose("loc%d", 1:uL(i));
    sys.addLocal(localNames, Scope="system");            % every sensor of the system sees them
    for t = sens{i}                                      % one stream per SENSOR,
        sys.addStream(t{1}, Build=makeBuild(store{i}, nk, t{1}, localNames), ...
                      Noise=lsqvce.Noise.white(1));      % ... its sigma the CLAIM
    end
end

%% ------------------------------------------------------------------------
% STEP 3 -- the symptom: one GLS solve under the claimed weights
% -------------------------------------------------------------------------
R = lsqvce.fit(task, lsqvce.Options(Verbose=false));
fprintf('\nSYMPTOM\n');
fprintf('  sigma0 = %.4f   (we CLAIMED sigma0 = 1)\n', R.sigma0);
fprintf('  -> far from 1, so at least one sensor is mis-weighted.\n');

%% ------------------------------------------------------------------------
% STEP 4 -- HUNT THE BAD DAY FIRST. This is what the hierarchy buys you.
% -------------------------------------------------------------------------
% A variance component is an AVERAGE over its stream: one corrupted day inside
% it is averaged in, and the level comes back wrong for every sensor read
% against it. (WP-145, measured: run on the data below with the day-7 event
% still in it, C|KBR came back 46 % high, D|KBR -- which shares the KBR shape
% -- 43 %, and a table normalised on C|KBR showed LRI and GPS 32 % low.) So the
% event is found BEFORE the levels are estimated. ArcFactors=true gives every
% arc -- here one (system, sensor, day) -- its own variance factor; read
% against the MEDIAN of its own stream (the factors are absolute against the
% claimed sigma 1, so a GPS arc sits at ~6 legitimately), a clean arc is near
% 1 and an event stands out. The run needs more passes than the toolbox's 10
% -- one factor per arc is many components -- so it gets a budget of 20 (it
% settles in about 14). Noise.Grid 8: an arc holds only nk = 60 samples, too
% few to resolve the default 60 spectral bins (bins the data barely determine
% creep toward zero and the loop needed 168 passes).
fprintf('\n%s\n', repmat('=', 1, 72));
fprintf('  IS THERE A BAD DAY?  (one variance factor per sensor-day)\n');
fprintf('%s\n', repmat('=', 1, 72));
% The event is IN the data on purpose here: it makes C|KBR non-white under
% the KBR group's shared law, which the model check poolNotWhite reports
% (WP-154). That is this step's finding, read below from the arc factors; the
% check is off for this one run and back on for STEP 5, which removes the event.
wCheck = warning('off', 'lsqvce:adjustVCEjoint:poolNotWhite');
Rh = lsqvce.fit(task, lsqvce.Options(Estimate="noise", Pool="obsType", ArcFactors=true, ...
        MaxPasses=20, Noise=struct('Grid', 8), Verbose=false));
warning(wCheck);
factor = containers.Map(Rh.noise.arcKeys, num2cell(Rh.noise.sigma2(:)));
flagged = {};
fprintf('  %-9s %-6s %s\n', 'system', 'sensor', 'factor / stream median, days 1..10');
for i = 1:numel(sysN)
    for s = 1:numel(sens{i})
        rel = nan(1, numel(days));
        for d = days
            k = lsqvce.util.arcKey(sysId{i}, sens{i}{s}, d, 1);   % the toolbox's one arc key
            if isKey(factor, k), rel(d) = factor(k); end
        end
        rel = rel / median(rel, 'omitnan');
        fprintf('  %-9s %-6s %s\n', sysN{i}, sens{i}{s}, sprintf('%5.1f', rel));
        % a clean arc's factor scatters by about sqrt(2/60) = 0.18 around 1;
        % 5 is twenty such widths away
        for d = find(rel > 5)
            flagged(end+1, :) = {i, sens{i}{s}, d, rel(d)}; %#ok<AGROW>
        end
    end
end
for e = 1:size(flagged, 1)
    fprintf('  <<< EVENT: %s / %s / day %d, %.1f x its stream''s median\n', ...
            sysN{flagged{e,1}}, flagged{e,2}, flagged{e,3}, flagged{e,4});
end
fprintf(['  -> One sensor-day stands out. That is not a set of independent\n' ...
         '     blunders, it is an EVENT. Investigate the cause; do not snoop it\n' ...
         '     away -- and keep it OUT of the noise estimate below.\n']);

%% ------------------------------------------------------------------------
% STEP 5 -- PER-SENSOR VARIANCE COMPONENTS, without the event
% -------------------------------------------------------------------------
% The event's arc leaves the declaration the way an outage does (STEP 2): the
% arc resolver returns no arc for it, nothing else changes. Both satellites'
% KBR are the same INSTRUMENT TYPE, so they may share one estimated spectral
% SHAPE: Pool="obsType" pools the streams of one observation type across
% systems (v5). Every stream keeps its OWN level regardless -- that is the
% variance component. (Pool="stream" gives every (system, sensor) pair its own
% shape as well -- a modelling choice the toolbox will not make for you.)
for e = 1:size(flagged, 1)
    remove(store{flagged{e,1}}, sprintf('%s|%d', flagged{e,2}, flagged{e,3}));
end
Rv = lsqvce.fit(task, lsqvce.Options(Estimate="noise", Pool="obsType", ArcFactors=false, ...
        Noise=struct('Grid', 8), Verbose=false));

T = Rv.summary();
fprintf('\nPER-SENSOR COMPONENTS (one level per stream, the event left out)\n');
fprintf('  %-8s %12s %12s %10s\n', 'stream', 'recovered', 'truth', 'error');
fprintf('  %s\n', repmat('-', 1, 46));
for k = 1:height(T)
    tru = sigTrue(char(extractAfter(T.stream(k), '|')));
    fprintf('  %-8s %12.4f %12.4f %9.1f%%\n', T.stream(k), T.sigma(k), tru, ...
            100*(T.sigma(k) - tru)/tru);
end
fprintf(['\n  -> the components recovered every sensor''s noise from the data,\n' ...
         '     rescaled the covariances and re-solved (sigma0 = %.3f, %d passes,\n' ...
         '     converged: %d).\n'], Rv.sigma0, Rv.history.nIter, Rv.converged);
fprintf(['  RESOLUTION: with a few hundred redundancies per group you cannot\n' ...
         '  resolve a sigma ratio better than a few percent. A 5%% "correction"\n' ...
         '  is NOISE -- read the report before believing a small one.\n\n']);

end

%% ========================================================================
function f = makeBuild(st, nk, sensor, localNames)
%MAKEBUILD  The Build of one SENSOR of one system, over the pre-generated
%   store. Deterministic by construction: it only READS the store. The day is
%   one arc; its local partials are ONE matrix (nk x uL, the per-system
%   locals), placed in B at the columns ctx.cols gives for their names.
    f = @build;
    function out = build(day, ctx)
        b = st(sprintf('%s|%d', sensor, day));
        B = zeros(nk, ctx.NumLocal);
        B(:, ctx.cols(localNames)) = b.AL;       % nk x uL -- the per-system locals
        out = ctx.newDay();
        out.addArc(b.AC, b.l, day*86400 + (0:nk-1).' * 5, B=B);   % A nk x uC; t in seconds
    end
end

function f = makeSchedule(st)
%MAKESCHEDULE  Ragged arc resolver: one arc per (day, sensor) with data,
%   NO arcs on an outage day -- the documented data-gap mechanism.
    f = @(day, obsType) resolve(st, day, obsType);
    function ids = resolve(st, day, obsType)
        if st.isKey(sprintf('%s|%d', obsType, day))
            ids = 1;
        else
            ids = zeros(1, 0);
        end
    end
end
