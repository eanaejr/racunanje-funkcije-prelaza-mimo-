% IZRACUNAJ_FREQRESP G(i*w) iz predobrade F = priprema_freqresp(A,B,C,D).
% G je p x m x r polje (kao freqresp). Algoritam 3 za svaki stupac (ili redak).
function G = izracunaj_freqresp(F, w)
sigma = 1i*w(:).'; r = length(sigma); G = zeros(F.p, F.m, r);
for j = 1 : length(F.H)
    Gj = alg3(F.H{j}, F.beta(j), F.Cq{j}, F.d{j}, sigma);
    if ~F.dual, G(:,j,:) = reshape(Gj, F.p, 1, r); else, G(j,:,:) = reshape(Gj, 1, F.m, r); end
end
end
