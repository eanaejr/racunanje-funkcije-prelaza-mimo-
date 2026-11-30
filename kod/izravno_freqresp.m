% IZRAVNO_FREQRESP Naivno: za svaku frekvenciju rijesi (i*w*I - A) X = B, O(n^3) po frekvenciji.
function G = izravno_freqresp(A, B, C, D, w)
A = full(A); [n,m] = size(B); [p,n] = size(C);
if isempty(D), D = zeros(p,m); end
w = w(:); G = zeros(p, m, length(w));
for k = 1 : length(w)
    G(:,:,k) = D + C*((1i*w(k)*eye(n) - A) \ B);
end
end
