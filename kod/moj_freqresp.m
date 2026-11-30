% MOJ_FREQRESP Frekvencijski odziv G(i*w) = D + C*(i*w*I - A)^{-1}*B, p x m x r (kao freqresp).
% Predobrada min(m,p)*O(n^3), zatim min(m,p)*O(n^2) po frekvenciji.
function G = moj_freqresp(A, B, C, D, w)
G = izracunaj_freqresp(priprema_freqresp(A, B, C, D), w);
end
