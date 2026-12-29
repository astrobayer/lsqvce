function [z, del, scale] = epochSnoop(P, v, B, Q, excl, thr)
%LSQVCE.KERNEL.EPOCHSNOOP  Data snooping of one arc of a solved adjustment, epoch by epoch.
%
%   [z, del, scale] = LSQVCE.KERNEL.EPOCHSNOOP(P, v, B, Q, excl, thr)
%     argument groups: the law (P) | the arc's residuals, local design and its
%     cofactor, excluded rows (v, B, Q, excl) | the threshold (thr)
%
%   Baarda's test on the EPOCHS of a correlated arc, for a first solution whose
%   outliers are to be left out of the next. With the residuals v = l - A x - B y,
%   P the inverse law and Q the cofactor of the local parameters y,
%       g = P v,   R = P - P B Q B' P,   w_i = g_i / sqrt(R_ii).
%   Deleting row j (y estimated again, x kept) gives g - R_:j g_j / R_jj and
%   R - R_:j R_j: / R_jj, one rank-one update; it removes w_j^2 from v'Pv. The
%   epoch with the largest statistic beyond THR is deleted with all its axes, the
%   others are tested again, and so on until none is left: a large outlier cannot
%   hide a small one, nor flag its neighbours.
%
%   SCALE. w is in units of the declared noise. A stream that is weighted on
%   purpose with another sigma than its scatter would be tested against the
%   wrong size, so the statistic is divided by the arc's own robust scale,
%   sqrt(median(w'w / median of chi^2_d)) over the epochs (d live axes), taken
%   before any deletion: up to half the epochs can be outliers.
%
%   Unlike LSQVCE.KERNEL.WSNOOP, which estimates the arc's parameters from the arc
%   alone and is given its scale, this one uses the solution as it is: Q holds
%   what the other arcs and the priors say about y.
%
%   INPUT
%     P     m x m       inverse temporal law of the arc (LSQVCE.KERNEL.LAWINVERSE)
%     v     m x d       residual per epoch and axis, descaled by the epoch's Cep
%     B     m*d x n     local design, epoch-major rows, descaled as v; n may be 0
%     Q     n x n       cofactor of the local parameters, positive semidefinite
%     excl  m x d       logical, rows that are no observations (weight 0)
%     thr   1x1         |z| beyond which an epoch is snooped; Inf: none
%
%   OUTPUT
%     z      m x 1  the statistic in units of the scale: w for one live axis, for d > 1
%                   the normal deviate of the chi^2 tail of w'w (at most 37.5, where the tail
%                   underflows), sign of the summed w; of a snooped epoch the value it was
%                   deleted with; NaN where the epoch is excluded or not controlled
%     del    m x 1  logical, the snooped epochs
%     scale  1x1    the arc's robust scale; NaN when no epoch is testable (z NaN)
%
%   LIMITATIONS
%     The uncertainty of the common parameters is left out of R: w is too small by about half
%     their share of the observations. The axes of an epoch are taken as uncorrelated in w'w.
%     The scale is of the arc: an arc disturbed in more than half its epochs is not found.
%
%   COST. O(m^2 n) for R's diagonal, O(m n d) per deleted row.
%
%   EXAMPLE
%     Sig = toeplitz(0.9 .^ (0:255));  P = lsqvce.kernel.lawInverse(Sig);
%     v = chol(Sig, 'lower') * randn(256, 1);  v(100) = v(100) + 5;
%     [z, del] = lsqvce.kernel.epochSnoop(P, v, zeros(256, 0), [], false(256, 1), 6);
%     find(del)                                % 100
%
%   ACCURACY
%     The statistic after k deletions equals that of the adjustment solved again without the
%     k epochs to 1e-9 relative (test_precision, testEpochSnoopEqualsTheAdjustmentWithoutTheEpochs).
%
%   ERRORS
%     lsqvce:epochSnoop:badSize   v, B, Q or excl do not match P
%
%   See also LSQVCE.KERNEL.WSNOOP, LSQVCE.KERNEL.LAWINVERSE, LSQVCE.ENGINE.RESIDUALS
%
%   Created 2026-12-29 (CET, UTC+01:00) with assistance from Claude (Anthropic), model Claude
%   Opus 5.6 -- WP-210.

    [m, d] = size(v);
    n = size(B, 2);
    if ~isequal(size(P), [m m]) || ~isequal(size(excl), [m d]) || size(B, 1) ~= m * d || ...
            (n > 0 && ~isequal(size(Q), [n n]))
        error('lsqvce:epochSnoop:badSize', ...
              'P is %s, v %s, excl %s, B %s and Q %s.', mat2str(size(P)), ...
              mat2str(size(v)), mat2str(size(excl)), mat2str(size(B)), mat2str(size(Q)));
    end
    [L, g, dR, dP] = deal(cell(1, d), zeros(m, d), zeros(m, d), zeros(m, d));
    excl = logical(excl);
    H = halfFactor(Q, n);                                  % H H' = Q
    PD = cell(1, d);
    for k = 1:d                                            % R_kk = PD - L L'
        if k > 1 && isequal(excl(:, k), excl(:, k - 1))
            PD{k} = PD{k - 1};
        else
            PD{k} = deleteRows(P, excl(:, k));
        end
        L{k} = PD{k} * (B(k:d:end, :) * H);
        g(:, k) = PD{k} * v(:, k);
        dP(:, k) = diag(PD{k});
        dR(:, k) = dP(:, k) - sum(L{k}.^2, 2);
    end
    live = ~excl & dR > 1e-10 * dP;                        % else the epoch checks itself

    [z, del, scale] = deal(nan(m, 1), false(m, 1), NaN);
    de = sum(live, 2);
    q = statistic(g, dR, live);
    if ~any(de), return, end
    scale = sqrt(median(q(de > 0) ./ (2 * gammaincinv(0.5, de(de > 0) / 2))));
    if ~(scale > 0), scale = NaN; return, end              % more than half fit exactly
    z = deviate(q / scale^2, de, g, dR, live);
    while thr < Inf
        over = find(abs(z) > thr & ~del);
        if isempty(over), break, end
        [~, i] = max(q(over));  j = over(i);
        kept = z(del);
        for k = find(live(j, :))                           % its axes, one row each
            if ~(dR(j, k) > 1e-10 * dP(j, k)), continue, end
            root = sqrt(dR(j, k));
            gj = g(j, k) / root;
            rowL = L{k}(j, :).';
            for a = 1:d                                    % the axes share y
                c = -(L{a} * rowL);
                if a == k, c = c + PD{k}(:, j); end
                c = c / root;
                L{a} = [L{a}, c];
                g(:, a) = g(:, a) - c * gj;
                dR(:, a) = dR(:, a) - c.^2;
            end
        end
        zj = z(j);
        live(j, :) = false;
        live = live & dR > 1e-10 * dP;
        q = statistic(g, dR, live);
        z = deviate(q / scale^2, sum(live, 2), g, dR, live);
        z(del) = kept;  del(j) = true;  z(j) = zj;
    end
end

function H = halfFactor(Q, n)
%HALFFACTOR  H (n x n) with H H' = Q, also for a singular Q.
    if n == 0, H = zeros(0); return, end
    Q = full(Q + Q.') / 2;
    s = sqrt(max(diag(Q), 0));  s(s == 0) = 1;             % the parameters' units
    [U, D] = eig(Q ./ (s * s.'), 'vector');
    H = s .* U .* sqrt(max(D, 0)).';
end

function q = statistic(g, dR, live)
%STATISTIC  w'w over the live axes of each epoch.
    w2 = zeros(size(g));
    w2(live) = g(live).^2 ./ dR(live);
    q = sum(w2, 2);
end

function z = deviate(q, de, g, dR, live)
%DEVIATE  The normal deviate with the two-sided tail of chi^2_de at q; NaN without a live axis.
    w = zeros(size(g));
    w(live) = g(live) ./ sqrt(dR(live));
    s = sign(sum(w, 2));  s(s == 0) = 1;
    z = nan(size(q));
    one = de == 1;
    z(one) = sqrt(q(one));
    more = de > 1;
    z(more) = min(sqrt(2) * erfcinv(gammainc(q(more) / 2, de(more) / 2, 'upper')), 37.5);
    z = s .* z;
end
