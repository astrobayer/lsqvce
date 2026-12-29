function [z, snooped, scale] = snoopArc(arc, v, Qll, uo, thr)
%SNOOPARC  LSQVCE.KERNEL.EPOCHSNOOP on one loaded arc of a residual pass.
%   [z, snooped, scale] = snoopArc(arc, v, Qll, uo, thr)
%
%   INPUT
%     arc  1x1 struct  the loaded arc: .B, .Cfcn (the law over epochs) or no law (unit
%                      weights), optional .Cep, .nAxis, .excluded
%     v    m x 1       its raw residuals l - A x - B y
%     Qll  nl x nl     cofactor of the system's local parameters, the commons fixed
%     uo   1x1 struct  the UserOpt the arc was loaded with
%     thr  1x1         the threshold (Inf: no epoch is snooped)
%   OUTPUT
%     z, snooped (mE x 1, one per epoch), scale: as LSQVCE.KERNEL.EPOCHSNOOP
%
%   ERRORS
%     lsqvce:residuals:noEpochLaw   the arc's law is no covariance over its epochs (a
%                                   dense whitener W, a vector-AR law)
%
%   See also LSQVCE.ENGINE.RESIDUALS, LSQVCE.KERNEL.EPOCHSNOOP
%
%   Created 2026-12-29 (CET, UTC+01:00) with assistance from Claude (Anthropic), model Claude
%   Opus 5.6 -- WP-210.

    d  = lsqvce.util.getfielddef(arc, 'nAxis', 1);
    mE = numel(v) / d;
    act = any(arc.B ~= 0, 1);
    B = full(arc.B(:, act));
    Cep = lsqvce.util.getfielddef(arc, 'Cep', []);
    if ~isempty(Cep)                                       % descale each epoch, as the solve did
        [~, B, v] = lsqvce.kernel.separableWhiten(1, 1, 1, Cep, d, zeros(numel(v), 0), B, v, true);
    end
    Sig = [];
    if isfield(arc, 'Cfcn') && ~isempty(arc.Cfcn), Sig = arc.Cfcn(1:mE, uo); end
    if isvector(Sig) && mE > 1, Sig = diag(Sig(:)); end
    hasOther = any(isfield(arc, {'Wfcn', 'W'}) & ...
        cellfun(@(f) ~isempty(lsqvce.util.getfielddef(arc, f, [])), {'Wfcn', 'W'}));
    rowLaw = d > 1 && lsqvce.util.getfielddef(arc, 'rowLaw', false);
    if rowLaw || (isempty(Sig) && hasOther) || (~isempty(Sig) && size(Sig, 1) ~= mE)
        error('lsqvce:residuals:noEpochLaw', ...
              ['Snoop: the law of stream "%s", day %s, arc %s is no covariance over its %d ' ...
               'epochs.'], char(string(uo.obsType)), string(uo.day), string(uo.arc), mE);
    end
    if isempty(Sig), Sig = eye(mE); end
    ex = lsqvce.util.getfielddef(arc, 'excluded', []);
    if isempty(ex), ex = false(numel(v), 1); end
    [z, snooped, scale] = lsqvce.kernel.epochSnoop(lsqvce.kernel.lawInverse(Sig), ...
        reshape(v, d, mE).', B, Qll(act, act), reshape(logical(ex(:)), d, mE).', thr);
end
