function PD = deleteRows(P, gone)
%DELETEROWS  The epochs GONE out of the inverse law, exactly (the inverse of
%   the law restricted to the others: P - P_:g P_gg^-1 P_g:), their rows and
%   columns zero -- one block update.
%   PD = deleteRows(P, gone)
%   Shared by LSQVCE.KERNEL.WSNOOP and LSQVCE.KERNEL.WINSORDEFICIT (one
%   implementation of the exact row deletion; it was local to wSnoop).
%   INPUT
%     P     m x m double   the inverse law (weight matrix) of the arc
%     gone  m x 1 logical  the epochs to delete (excluded on every axis)
%   OUTPUT
%     PD    m x m double   P - P(:,g) (P(g,g) \ P(:,g)'), g = find(gone), with
%                          rows and columns g zero; P itself when none is gone
%
%   Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude (Anthropic), model Claude
%   Opus 5.5 -- WP-191 (readability review C-009).
    PD = P;
    g = find(gone);
    if isempty(g), return, end
    Pg = P(:, g);
    PD = P - Pg * (P(g, g) \ Pg.');
    PD(:, g) = 0;  PD(g, :) = 0;
end
