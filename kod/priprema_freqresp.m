% PRIPREMA_FREQRESP Predobrada: min(m,p) kontrolerskih Hessenbergovih formi.
% Ako je m <= p, stupac po stupac (A, b_j, C), inace redak po redak preko
% dualnog sustava (A', c_i', B'). Koristi je izracunaj_freqresp.
function F = priprema_freqresp(A, B, C, D)
A = full(A); B = full(B); C = full(C);
[n,m] = size(B); [p,n] = size(C);
if isempty(D), D = zeros(p,m); end
F.m = m; F.p = p; F.dual = (m > p);
for j = 1 : min(m,p)
    if ~F.dual
        [F.H{j}, F.beta(j), F.Cq{j}] = kontroler_hess(A, B(:,j), C); F.d{j} = D(:,j);
    else
        [F.H{j}, F.beta(j), F.Cq{j}] = kontroler_hess(A', C(j,:)', B'); F.d{j} = D(j,:)';
    end
end
end
