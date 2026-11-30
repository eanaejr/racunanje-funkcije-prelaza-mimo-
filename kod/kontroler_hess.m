% KONTROLER_HESS Kontrolerska Hessenbergova forma para (A,b), clanak (3.1):
% H = Q'*A*Q gornja Hessenbergova, Q'*b = beta*e1, Cq = C*Q (Q se ne vraca).
function [H, beta, Cq] = kontroler_hess(A, b, C)
b = b(:); n = length(b); nb = norm(b);
if nb == 0, error('kontroler_hess: b = 0'); end
if b(1) >= 0, s = 1; else s = -1; end
w = b; w(1) = w(1) + s*nb; w = w/norm(w); beta = -s*nb; % Householder W = I - 2*w*w', W*b = beta*e1
WA = A - 2*w*(w'*A); WAW = WA - 2*(WA*w)*w'; % W*A*W, O(n^2)
[P, H] = hess(WAW); % Hessenbergova redukcija, P(:,1) = e1
if norm(P(:,1) - eye(n,1)) > 1e-12, error('kontroler_hess: hess je promijenio e1'); end
H = triu(H,-1); Cq = (C - 2*(C*w)*w')*P; % Cq = C*W*P
end
