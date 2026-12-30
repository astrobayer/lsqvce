function out = solveLinkedDays(C, columns, sigma, correlationDays, varargin)
%LSQVCE.SOLVELINKEDDAYS  Common parameters that vary from day to day, the days linked by a prior.
%
%   out = LSQVCE.SOLVELINKEDDAYS(C, columns, sigma, correlationDays)
%   out = LSQVCE.SOLVELINKEDDAYS(C, columns, sigma, correlationDays, 'Days', days)
%   out = LSQVCE.SOLVELINKEDDAYS(C, columns, sigma, correlationDays, 'Probe', p)
%
%   A fit has one value of every common parameter for all its days. Here the
%   parameters named by columns may depart from it, day by day: day k observes
%       x + E d_k,      E the columns named,
%   x the common parameters, d_k the day's departure. The departures are a
%   stationary first-order Gauss-Markov process with zero mean, independent
%   from column to column:
%       cov(d_k(i), d_l(i)) = sigma(i)^2 exp(-|t_k - t_l| / correlationDays(i)),
%   t the day numbers, so a gap counts with its true length. A departure is
%   estimated from its own day and from the neighbouring days, the less the
%   farther they are. The use: the daily gravity fields of a month, which one
%   day's data determine poorly.
%
%   C = R.contributions() holds the days' reduced rows of a fit WITHOUT daily
%   parameters: a departure enters the observations as its common parameter
%   does, so these rows hold all that is needed and no data are read. The
%   solution is the least-squares one of all days, all departures and x
%   together; one step per day (a square-root information filter, orthogonal
%   transformations only), then a backward pass for the departures and all
%   covariances. The cost is O(D (nc + 2 nd)^3) for D days, nc common and nd
%   varying parameters.
%
%   PROBES. How much of the noise do the parameters absorb? A probe is a second
%   observation vector n, known noise, sent through the same solution. It enters
%   the fit as a common parameter: its partials are n. 'Probe' names that column.
%   It is then no unknown here: x(p) is 0, and the solution of n (weights and
%   priors as the data's, the priors' values zero) is in out.probe. The spectrum
%   of R.linkedResiduals(out)'s .vProbe against that of n is the share of noise
%   left at each frequency.
%
%   INPUT
%     C        1x1 struct   R.contributions() of a linear fit, Backend "qr"
%     columns  1 x nd | nd x 1   indices of the common parameters that vary, distinct
%     sigma    1x1 | nd x 1  standard deviation of a departure, > 0, in the
%                       parameter's own unit (absolute: like a prior's Sigma it
%                       belongs to noise laws given in absolute units)
%     correlationDays 1x1 | nd x 1  correlation time in days, finite, >= 0;
%                       0: independent days
%
%   OPTIONS (Name/Value)
%     'Days'    1 x M double  the day numbers to solve for: every day of C.days and
%                       any without data, whose departure is then predicted
%                       from the others ([]: the days of C)
%     'Probe'   1 x P double  common columns that are observation vectors of their
%                       own and not unknowns ([]: none); none of columns
%
%   OUTPUT
%     out.x        nc x 1   the common parameters: where columns vary, the
%                           process's mean
%     out.Cxx      nc x nc  their covariance (with the factor s0sq, as fit's)
%     out.sigma0, out.s0sq, out.r, out.vPv   as fit's; vPv holds the
%                           departures' prior, r counts its rows
%     out.logLikelihood 1x1 the restricted log-likelihood of the days' data at
%                           sigma0 = 1, up to a constant of C: its difference
%                           between two calls with the same C compares their
%                           sigma and correlationDays (larger is better)
%     out.days     1 x M    the days, ascending
%     out.columns  nd x 1   columns
%     out.departure     nd x M  d_k
%     out.departureStd  nd x M  their standard deviations (with s0sq)
%     out.valueStd nd x M   standard deviations of the days' values x(columns) + d_k
%                           (with s0sq): what a day knows of its parameter
%     out.mean     nc x 1   x plus the mean departure over out.days: the mean of
%                           the days' values (with 'Days' the whole month, the
%                           month's mean)
%     out.Cmean    nc x nc  its covariance (with s0sq)
%     out.priorVPv 1x1      the departures' share of vPv
%     out.locals   struct array, one per system and day: .sysID, .day,
%                           .localIdx (the system's local indices), .y, .Cyy
%     out.probe    1 x P struct  the probes' solutions: .column, .x (nc x 1, as
%                           out.x, with -1 at the probe's own column: its
%                           residuals are -A x - B y), .departure (nd x M). The
%                           locals' are out.locals.yProbe (one column per probe)
%     out.weights  1x1      C.weights
%   R.linkedResiduals(out) returns the residuals of this solution.
%
%   EXAMPLE
%     % a level that wanders over 20 days, each day observed 50 times
%     level = 5 + cumsum(0.3 * randn(RandStream('twister', 'Seed', 1), 20, 1));
%     draw  = @(day) 0.5 * randn(RandStream('twister', 'Seed', 100 + day), 50, 1);
%     build = @(day, ctx) ctx.newDay().addArc(ones(50, 1), level(day) + draw(day), (1:50).');
%     task = lsqvce.TaskDefinition(Days=1:20);
%     task.addCommon("level");
%     task.addSystem("gauge").addStream("y", Build=build, Noise=lsqvce.Noise.white(0.5));
%     R = lsqvce.fit(task);                                % one level for all days
%     L = lsqvce.solveLinkedDays(R.contributions(), 1, 1, 10);
%     plot(L.days, L.x + L.departure, 1:20, level)         % the estimate and the truth
%
%   ACCURACY
%     Against the dense generalised least squares of the same model (the
%     departures' covariance in the observations', solved by its Cholesky
%     factor) x, the departures, their covariances and the mean agree to 1e-9
%     relative, differences of the likelihood to 1e-8 (test_linkedDays
%     (testEqualsTheDenseGeneralisedLeastSquares)). A probe's solution is that
%     of a run whose data are the probe, to 1e-9 relative
%     (testAProbeIsTheSolutionOfItsOwnData). With sigma toward 0 it is
%     LSQVCE.SOLVECONTRIBUTIONS, with correlationDays 0 a fit with one free
%     set of parameters per day under its prior (testTheLimitsAreKnownFits).
%
%   ERRORS
%     lsqvce:solveLinkedDays:badContributions C is not R.contributions()'s struct
%     lsqvce:solveLinkedDays:needsFactor      C is of Backend "normal": a day alone
%                                             need not determine the commons, and its
%                                             normal matrix has then no factor
%     lsqvce:solveLinkedDays:badColumns       columns are not distinct indices 1..C.nc
%     lsqvce:solveLinkedDays:badProcess       sigma or correlationDays of another size, or
%                                             outside its range
%     lsqvce:solveLinkedDays:badProbe         Probe holds no distinct common columns, one of
%                                             columns, one with a prior, or all of them
%     lsqvce:solveLinkedDays:badDays          Days not finite and distinct, or without a day of C
%     lsqvce:solveLinkedDays:rankDeficient    the days together do not determine x
%
%   LIMITATIONS
%     The weights are the run's final ones, as in LSQVCE.SOLVECONTRIBUTIONS.
%     One correlation time per column: a sum of two processes is not offered.
%
%   See also LSQVCE.FIT, LSQVCE.RESULTS, LSQVCE.SOLVECONTRIBUTIONS
%
%   Created 2026-12-29 (CET, UTC+01:00) with assistance from Claude
%   (Anthropic), model Claude Opus 5.6 -- WP-212.
%   Updated 2026-12-30 (CET, UTC+01:00), WP-213 (Probe). With assistance from Claude
%   (Anthropic), model Claude Opus 5.6.

arguments
    C (1,1) struct
    columns double
    sigma double
    correlationDays double
end
arguments (Repeating)
    varargin
end
opt = lsqvce.internal.optionsEntry("solveLinkedDays", string.empty, varargin);
    [J, sigma, tau, days] = checkedInputs(C, columns, sigma, correlationDays, opt.Days);
    [keep, probe, Jx] = probeColumns(C, J, opt.Probe);
    ncAll = C.nc;                               % nc from here on: the unknowns among them
    nc = numel(keep);  nd = numel(J);  D = numel(days);
    nr = numel(probe) + 1;                      % right-hand sides: the probes, the data last
    solveU = @lsqvce.engine.BlockAccumulator.factorSolve;     % triangular, columns equilibrated
    dn = 1:nd;                                  % a day's departure, first in every factor
    if ~isempty(C.prior) && C.prior.nc ~= ncAll
        error('lsqvce:solveLinkedDays:badContributions', 'C.prior is of another size than C.nc.');
    end

    % ---- forward: the days' departures eliminated one after another -----------------------
    % carry: rows [d_k | x | right-hand sides] that hold all of the past; at first d_1's prior
    carry = [diag(1 ./ sigma), zeros(nd, nc + nr)];
    logPrior = -2 * sum(log(sigma));            % log det of the prior's information
    logSolved = 0;
    step = struct('Rd', cell(1, D), 'Rn', [], 'z', []);   % Rd d_k + Rn [d_k+1; x] = z
    for k = 1:D
        rows = dayRows(C, days(k), ncAll);
        rows = rows(:, [keep, probe, ncAll + 1]);
        M = [carry; rows(:, Jx), rows];
        if k < D
            rho = zeros(nd, 1);  on = tau > 0;
            rho(on) = exp(-(days(k+1) - days(k)) ./ tau(on));
            w = 1 ./ (sigma .* sqrt(1 - rho.^2));
            logPrior = logPrior + 2 * sum(log(w));
            M = [M(:, dn), zeros(size(M, 1), nd), M(:, nd+1:end); ...
                 diag(-rho .* w), diag(w), zeros(nd, nc + nr)]; %#ok<AGROW>
        end
        F = triangular(M);
        step(k).Rd = F(dn, dn);  step(k).Rn = F(dn, nd+1:end-nr);  step(k).z = F(dn, end-nr+1:end);
        logSolved = logSolved + 2 * sum(log(abs(diag(step(k).Rd))));
        carry = F(nd+1:end, nd+1:end);
    end
    nk = 0;
    if ~isempty(C.prior)                        % the common prior once, as in fit
        nk = C.prior.nk;
        carry = triangular([carry; [C.prior.K(:, keep), zeros(size(C.prior.K, 1), nr - 1), ...
            C.prior.x0] / C.prior.sigma]);
    end
    carry(end+1:nc+nr, :) = 0;
    Rx = carry(1:nc, 1:nc);
    pivot = abs(diag(Rx)) .* lsqvce.engine.BlockAccumulator.columnScale(Rx);
    if any(~(pivot > lsqvce.engine.QRSystem.RankTol * max(pivot)))
        error('lsqvce:solveLinkedDays:rankDeficient', ...
              'The days together do not determine the %d common parameters.', nc);
    end
    logSolved = logSolved + 2 * sum(log(abs(diag(Rx))));
    vPv = sum(carry(nc+1:end, end).^2);
    r = sum(arrayfun(@(it) it.red.r, C.items)) + nk - nc;       % each departure has its prior row
    s0sq = vPv / r / lsqvce.util.getfielddef(C, 'truncation', 1);
    X = solveU(Rx, carry(1:nc, nc+1:end));      % one column per right-hand side
    x = X(:, end);

    % ---- backward: the departures, every covariance (cofactors, s0sq at the end) ---------
    % P the cofactor of u = [d_k+1; x]; s = the weighted sum of the departures behind k,
    % Psu its cross-cofactor with u, Pss its own
    Rxi = solveU(Rx, eye(nc));
    P = Rxi * Rxi.';  Qxx = P;
    u = X;  s = zeros(nd, 1);  Pss = zeros(nd);  Psu = zeros(nd, nc);
    [departure, departureStd, valueStd] = deal(zeros(nd, D));
    probeDeparture = zeros(nd, D, nr - 1);
    varX = diag(Qxx);  varX = varX(Jx);
    locals = struct('sysID', {}, 'day', {}, 'localIdx', {}, 'y', {}, 'Cyy', {}, 'yProbe', {});
    for k = D:-1:1
        H = solveU(step(k).Rd, step(k).Rn);
        dk = solveU(step(k).Rd, step(k).z - step(k).Rn * u);
        Ri = solveU(step(k).Rd, eye(nd));
        ix = size(P, 1) - nc + (1:nc);          % x in u
        HP = H * P;
        Pdd = Ri * Ri.' + HP * H.';  Pdd = (Pdd + Pdd.') / 2;
        Pdx = -HP(:, ix);
        Psd = -Psu * H.';
        Psx = Psu(:, ix);
        Pss = Pss + (Psd + Psd.') / D + Pdd / D^2;
        Psu = [Psd + Pdd / D, Psx + Pdx / D];
        P = [Pdd, Pdx; Pdx.', Qxx];
        u = [dk; X];  s = s + dk(:, end) / D;
        probeDeparture(:, k, :) = reshape(dk(:, 1:end-1), nd, 1, nr - 1);
        departure(:, k) = dk(:, end);  departureStd(:, k) = sqrt(max(diag(Pdd), 0) * s0sq);
        valueStd(:, k) = sqrt(max(diag(Pdd) + 2 * diag(Pdx(:, Jx)) + varX, 0) * s0sq);
        for it = C.items([C.items.day] == days(k))
            if isempty(it.R11), continue, end
            G = solveU(it.R11, it.R12(:, keep));  R1i = solveU(it.R11, eye(size(it.R11, 1)));
            Xk = X;  Xk(Jx, :) = Xk(Jx, :) + dk;
            Y = solveU(it.R11, [it.R12(:, probe), it.r1] - it.R12(:, keep) * Xk);
            Gu = [G(:, Jx), G];
            Qyy = R1i * R1i.' + Gu * P * Gu.';
            locals(end+1) = struct('sysID', it.sysID, 'day', it.day, 'localIdx', it.localIdx, ...
                'y', Y(:, end), 'Cyy', s0sq * (Qyy + Qyy.') / 2, 'yProbe', Y(:, 1:end-1)); %#ok<AGROW>
        end
        step(k) = struct('Rd', [], 'Rn', [], 'z', []);
    end
    Psx = Psu(:, nd+1:end);
    Qmean = Qxx;
    Qmean(Jx, :) = Qmean(Jx, :) + Psx;
    Qmean(:, Jx) = Qmean(:, Jx) + Psx.';
    Qmean(Jx, Jx) = Qmean(Jx, Jx) + Pss;
    xMean = x;  xMean(Jx) = xMean(Jx) + s;

    % ---- back to the fit's columns: a probe's is 0 among the unknowns ---------------------
    probes = struct('column', cell(1, nr - 1), 'x', [], 'departure', []);
    for q = 1:nr-1
        xq = zeros(ncAll, 1);  xq(keep) = X(:, q);  xq(probe(q)) = -1;
        probes(q) = struct('column', probe(q), 'x', xq, 'departure', probeDeparture(:, :, q));
    end
    if nr > 1
        wide = zeros(ncAll, 2);  wide(keep, :) = [x, xMean];
        x = wide(:, 1);  xMean = wide(:, 2);
        [narrow, narrowMean] = deal(Qxx, Qmean);
        [Qxx, Qmean] = deal(zeros(ncAll));
        Qxx(keep, keep) = narrow;  Qmean(keep, keep) = narrowMean;
    end

    out = struct('x', x, 'Cxx', s0sq * Qxx, 'sigma0', sqrt(s0sq), 's0sq', s0sq, 'r', r, 'vPv', vPv, ...
                 'logLikelihood', -(vPv + logSolved - logPrior) / 2, 'days', days, 'columns', J, ...
                 'departure', departure, 'departureStd', departureStd, ...
                 'valueStd', valueStd, 'mean', xMean, ...
                 'Cmean', s0sq * (Qmean + Qmean.') / 2, ...
                 'priorVPv', processVPv(departure, sigma, tau, days), ...
                 'locals', locals, 'probe', probes, 'weights', C.weights);
end

function [keep, probe, Jx] = probeColumns(C, J, probe)
%PROBECOLUMNS  The unknown columns (1 x nx), the probes (1 x P), and J counted among the unknowns.
    probe = probe(:).';
    keep = setdiff(1:C.nc, probe);
    if any(~ismember(probe, 1:C.nc)) || numel(unique(probe)) < numel(probe) || ...
            any(ismember(probe, J)) || isempty(keep) || ...
            (~isempty(probe) && ~isempty(C.prior) && any(C.prior.K(:, probe), 'all'))
        error('lsqvce:solveLinkedDays:badProbe', ...
              ['Probe must hold distinct indices of the %d common parameters, none of columns, ' ...
               'none with a prior, and leave an unknown.'], C.nc);
    end
    [~, Jx] = ismember(J, keep);
end

function [J, sigma, tau, days] = checkedInputs(C, columns, sigma, tau, days)
%CHECKEDINPUTS  The inputs as columns (nd x 1) and ascending days, or the refusal that names the fault.
    need = {'nc', 'backend', 'prior', 'days', 'items', 'weights'};
    if ~all(isfield(C, need))
        error('lsqvce:solveLinkedDays:badContributions', ...
              'C must be the struct R.contributions() returns (fields %s).', strjoin(need, ', '));
    end
    if ~strcmp(C.backend, 'qr')
        error('lsqvce:solveLinkedDays:needsFactor', ...
              'The days'' square-root rows are needed: fit with Backend "qr" (these are of "%s").', C.backend);
    end
    J = columns(:);
    if isempty(J) || any(~ismember(J, 1:C.nc)) || numel(unique(J)) < numel(J)
        error('lsqvce:solveLinkedDays:badColumns', ...
              'columns must hold distinct indices of the %d common parameters.', C.nc);
    end
    nd = numel(J);
    if ~any(numel(sigma) == [1 nd]) || ~any(numel(tau) == [1 nd]) || ...
            ~all(isfinite(sigma(:)) & sigma(:) > 0) || ~all(isfinite(tau(:)) & tau(:) >= 0)
        error('lsqvce:solveLinkedDays:badProcess', ...
              ['sigma must be positive and finite, correlationDays finite and not negative, ' ...
               'each one value or one per column (%d).'], nd);
    end
    sigma = sigma(:) .* ones(nd, 1);  tau = tau(:) .* ones(nd, 1);
    if isempty(days), days = C.days; end
    days = sort(days(:).');
    if any(~isfinite(days)) || any(diff(days) == 0) || ~all(ismember(C.days, days))
        error('lsqvce:solveLinkedDays:badDays', ...
              'Days must be finite and distinct and hold every day of C.days.');
    end
end

function rows = dayRows(C, day, nc)
%DAYROWS  The square-root rows [common | rhs] of every system on one day (0 x nc+1: no data).
    items = C.items([C.items.day] == day);
    rows = zeros(0, nc + 1);
    for it = items(:).', rows = [rows; it.red.Rows]; end %#ok<AGROW>
end

function F = triangular(M)
%TRIANGULAR  The upper triangular factor of M, at least as many rows as M has columns.
    F = triu(qr(M, 0));
    F(end+1:size(M, 2), :) = 0;
end

function s = processVPv(d, sigma, tau, days)
%PROCESSVPV  The departures' weighted square sum under their process.
    s = sum((d(:, 1) ./ sigma).^2);
    for k = 1:numel(days) - 1
        rho = zeros(size(tau));  on = tau > 0;
        rho(on) = exp(-(days(k+1) - days(k)) ./ tau(on));
        s = s + sum((d(:, k+1) - rho .* d(:, k)).^2 ./ (sigma.^2 .* (1 - rho.^2)));
    end
end
