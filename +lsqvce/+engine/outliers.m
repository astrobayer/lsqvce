function out = outliers(acc, sol, varargin)
%LSQVCE.ENGINE.OUTLIERS  Data snooping (Baarda) using exact partial redundancy.
%
%   out = LSQVCE.ENGINE.OUTLIERS(acc, sol, 'Name', value, ...)
%
%   Flags observations whose NORMALISED residual is large:
%
%       w_i = |v_i| / sqrt(r_i)        with  r_i = 1 - h_ii
%
%   Here v_i is the WHITENED residual of LSQVCE.ENGINE.REDUNDANCY, row i of
%   W*(l - A*x - B*y) (observed minus computed), and w_i is UNSIGNED and assumes
%   sigma0 = 1 (it is not divided by any sigma0). It is not LSQVCE.ENGINE.VERDICT's
%   signed D.w, nor the whitened residual res.sys(k).obs(j).w of
%   LSQVCE.ENGINE.RESIDUALS.
%
%   The normalisation by sqrt(r_i) is what makes this correct. A raw residual is
%   misleading: an observation with high leverage (h_ii near 1) is fitted almost
%   exactly BY CONSTRUCTION, so its residual is small even when it is badly
%   wrong. Dividing by sqrt(r_i) removes that effect. What a test pins against
%   planted blunders -- one flagged in its own arc, clean data without a false
%   storm -- is under ACCURACY.
%
%   INPUT
%     acc      1x1 lsqvce.engine.BlockAccumulator   after solve
%     sol      1x1 struct                            its solution (x, Cxx, s0sq;
%                                                    sol.sigma0 is not used)
%     Name, Value                                    the OPTIONS below
%
%   OPTIONS
%     'Threshold'  critical value for w_i (default 4.0)
%                  3.29 = 99.9% for a single test; 4.0 is a sensible default
%                  once you account for testing millions of observations.
%     'GroupBy'    as LSQVCE.ENGINE.REDUNDANCY, for the summary (default 'arc')
%     'RMin'       per-OBSERVATION threshold on r_i in [0,1] (default
%                  0.05): observations with r_i below it are NOT testable and
%                  are reported separately (the name VERDICT and
%                  Options.Diagnostics give the per-observation idea). Not
%                  REDUNDANCY's/VCE's 'MinRedundancy', a per-GROUP threshold on r_g.
%     'Verbose'    default true
%
%   OUTPUT
%     out.flagged(j).sysID .obsType .day .arc .idx .w .v .r .h
%                        (.idx the row in its arc; .w the unsigned w_i above;
%                        .v the signed whitened residual; .r = 1 - .h)
%     out.nFlagged
%     out.nUntestable    r_i below RMin: no local redundancy, so a
%                        blunder there is INVISIBLE. This is a design weakness
%                        in the observation geometry, not a data problem.
%     out.byGroup        containers.Map  group key -> flagged count
%     out.threshold      the Threshold used
%     out.red            the LSQVCE.ENGINE.REDUNDANCY output the test ran on
%     out.mask           @(sysID,obsType,day,arcId) -> m_arc x 1 logical, true
%                        on the arc's flagged rows (all false: none flagged;
%                        []: an arc the redundancy pass did not see). The
%                        toolbox's one key order (sysID, obsType, day, arcId),
%                        as GroupBy and LSQVCE.UTIL.ROWWEIGHTKEY; day and arcId
%                        are both numeric, so swapping them silently returns [].
%
%   THE UNTESTABLE OBSERVATIONS MATTER
%     If r_i ~ 0 the observation is not checked by any other -- an error in it
%     passes straight into the parameters undetected. A large nUntestable means
%     the geometry is weak (too many local parameters for too short an arc), not
%     that the data is clean. Fix the parameterisation, not the threshold.
%
%   REJECT AND RE-SOLVE
%     Rejection changes the solution, which changes the residuals, which changes
%     what is flagged. Iterate, and reject conservatively (a few at a time, the
%     largest first). Rejecting many at once on a single pass is how good data
%     gets thrown away.
%
%   ACCURACY
%     w_i = |v_i| / sqrt(r_i) is exact arithmetic on the exact r_i of
%     LSQVCE.ENGINE.REDUNDANCY; the flag is Baarda's test at the caller's
%     fixed Threshold (no critical value is computed here). Against planted
%     data, a +15 sigma blunder is flagged in its own arc and clean data flag
%     fewer than 0.05 x the total redundancy at 4.0 (test_signalCore
%     (testOutliersFlagsInjectedBlunder, testOutliersCleanDataNoFalseStorm);
%     properties first set in v8verify.py, HANDOVER 6.1.4 row "Python mirrors
%     (second language)"). WP-139.
%
%   EXAMPLE
%     m = 200;  A = randn(m, 3);  B = [ones(m, 1), (1:m).' / m];    % 3 commons, 2 locals
%     l = A * [1; 2; -1] + B * [0.5; -0.3] + randn(m, 1);           % unit-weight noise
%     l(77) = l(77) + 15;                                           % one blunder
%     cov.obs = struct('type', 'diag', 'sigma', 1);
%     loaderOf = @(keep) lsqvce.engine.makeLoader(@(d, ot) struct('A', {{A(keep, :)}}, ...
%         'B', {{B(keep, :)}}, 'l', {{l(keep)}}, 't', {{find(keep)}}), 'ObservationTypes', {'obs'}, ...
%         'Covariance', cov, 'Arcs', 1, 'NumCommon', 3, 'NumLocal', 2, 'Days', 1);
%     L = loaderOf(true(m, 1));
%     acc = lsqvce.engine.BlockAccumulator(3, 'Verbose', false);
%     acc.addSystem(L.sysID, L.nl, L.closure, L.days);
%     sol = acc.solve();
%     out = lsqvce.engine.outliers(acc, sol, 'Threshold', 4.0, 'Verbose', false);
%
%     lsqvce.util.log.msg('%d flagged, %d untestable\n', out.nFlagged, out.nUntestable);
%
%     % drop the flagged rows (mask arguments: sysID, obsType, day, arcId) and re-solve
%     L2 = loaderOf(~out.mask(L.sysID, 'obs', 1, 1));
%     acc2 = lsqvce.engine.BlockAccumulator(3, 'Verbose', false);
%     acc2.addSystem(L2.sysID, L2.nl, L2.closure, L2.days);
%     sol2 = acc2.solve();
%
%   See also LSQVCE.ENGINE.REDUNDANCY, LSQVCE.ENGINE.BLOCKCOFACTOR, LSQVCE.ENGINE.VCE
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-002, D-003; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.

arguments
    acc
    sol
end
arguments (Repeating)
    varargin
end
[opt, dataPairs] = lsqvce.internal.optionsEntry("outliers", ["GroupBy"], varargin);
data = dataArguments(dataPairs{:});
    narginchk(2,inf);

    % WP-131: outliers NEEDS the per-observation series; an accumulator in
    % 'spmd' mode made redundancy drop it (Collect forced false) and this
    % reported "0 flagged, 0 untestable" -- clean-looking data. spmd becomes
    % parfor here (the same per-arc work, the series shipped back).
    pm = '';
    if strcmpi(lsqvce.util.getfielddef(acc.opt, 'Parallel', 'serial'), 'spmd'), pm = 'parfor'; end
    red = lsqvce.engine.redundancy(acc, sol, 'GroupBy', data.GroupBy, ...
                         'Collect', true, 'Verbose', false, 'Parallel', pm);

    F = struct([]);
    nUn = 0;
    masks = containers.Map('KeyType','char','ValueType','any');   % WP-135: per arc
    keyCount = containers.Map('KeyType','char','ValueType','double');

    for k = 1:numel(red.obs)
        e  = red.obs(k);
        ri = e.r;
        vi = e.v;

        testable = ri >= opt.RMin;
        nUn = nUn + sum(~testable);

        w = zeros(size(vi));
        w(testable) = abs(vi(testable)) ./ sqrt(ri(testable));

        idx = find(w > opt.Threshold);
        mk = false(numel(vi), 1);  mk(idx) = true;
        masks(lsqvce.util.rowWeightKey(e.sysID, e.obsType, e.day, e.arc)) = mk;
        for j = idx(:).'
            rec = struct('sysID',e.sysID, 'obsType',e.obsType, 'day',e.day, ...
                         'arc',e.arc, 'idx',j, 'w',w(j), 'v',vi(j), ...
                         'r',ri(j), 'h',e.h(j));
            if isempty(F), F = rec; else, F(end+1) = rec; end          %#ok<AGROW>

            ck = char(string(e.key));
            if keyCount.isKey(ck), keyCount(ck) = keyCount(ck) + 1;
            else,                  keyCount(ck) = 1; end
        end
    end

    out = struct('flagged', F, 'nFlagged', numel(F), 'nUntestable', nUn, ...
                 'threshold', opt.Threshold, 'byGroup', keyCount, ...
                 'red', red);
    out.mask = @(s,ot,d,a) maskOf(masks, s, ot, d, a);

    if lsqvce.util.verbosity.progress(opt.Verbose)
        lsqvce.util.log.msg('%s%d flagged at w > %.2f   (%d untestable, r_i < %.3f)\n', ...
                lsqvce.util.verbosity.banner('Data snooping'), ...
                out.nFlagged, opt.Threshold, nUn, opt.RMin);
        if nUn > 0
            lsqvce.util.log.msg(['           %d observations have almost no local redundancy: ' ...
                     'a blunder in them is INVISIBLE. That is a geometry ' ...
                     'weakness, not a data problem.\n'], nUn);
        end
    end
end

%==========================================================================
function m = maskOf(masks, s, ot, d, a)
%MASKOF  The logical rejection mask of one arc (true = flagged), for the loader
%   to apply; [] for an arc the redundancy pass did not see. WP-135 (review 3,
%   lane 6): it returned the flagged ROW INDICES while documented as a logical
%   mask -- a loader applying ~mask kept the wrong rows.
    m = [];
    key = lsqvce.util.rowWeightKey(s, ot, d, a);
    if isKey(masks, key), m = masks(key); end
end

function data = dataArguments(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.GroupBy = 'arc'
end
end
