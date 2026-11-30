% MOJ_BODE Vlastiti Bodeov dijagram, kao [mag,phase,w] = bode(sys,w):
% mag = |G| (ne u dB), phase u stupnjevima, oba p x m x r.
% Bez izlaznih argumenata crta dijagram (magnituda u dB i faza za svaki par ulaz -> izlaz).
% Faza je odredena do na 360 stupnjeva; odmatamo je od w = 0 (G(0) je realan, ako je A
% regularna), a gdje je skok faze izmedu susjednih frekvencija velik, G racunamo i u
% dodatnim tockama (bez nove redukcije), vidi odmotaj_fazu.
function [mag, phase, w] = moj_bode(A, B, C, D, w)
w = w(:);
F = priprema_freqresp(A, B, C, D); % predobrada, jednom
G = izracunaj_freqresp(F, w);
mag = abs(G);
phase = odmotaj_fazu(F, A, w, G);
if nargout == 0
    [p,m,r] = size(G);
    for i = 1:p
        for j = 1:m
            subplot(2*p, m, (2*i-2)*m + j), semilogx(w, 20*log10(squeeze(mag(i,j,:)))), grid
            if i == 1, title(sprintf('ulaz %d', j)), end
            if j == 1, ylabel(sprintf('izlaz %d: |G| [dB]', i)), end
            subplot(2*p, m, (2*i-1)*m + j), semilogx(w, squeeze(phase(i,j,:))), grid
            if j == 1, ylabel('faza [deg]'), end
            if i == p, xlabel('\omega [rad/s]'), end
        end
    end
    clear mag phase w
end
end

function phase = odmotaj_fazu(F, A, w, G)
% Odmotana faza u stupnjevima.
if w(1) > 0 && rcond(full(A)) > 1e-12 % sidro u w = 0: faza od G(0) je 0 ili 180
    w = [0; w]; G = cat(3, izracunaj_freqresp(F, 0), G); sidro = true;
else
    sidro = false;
end
d = omotaj(diff(angle(G), 1, 3)); % prirasti faze izmedu susjednih frekvencija
losi = find(any(any(abs(d) > pi/3, 1), 2))'; % prirast veci od 60 stupnjeva
X = zeros(6, length(losi)); % po 4 nove tocke u svakom takvom intervalu
for t = 1:length(losi)
    k = losi(t);
    if w(k) == 0, X(:,t) = linspace(0, w(k+1), 6); else, X(:,t) = logspace(log10(w(k)), log10(w(k+1)), 6); end
end
GX = izracunaj_freqresp(F, reshape(X(2:5,:), [], 1)); % jedan poziv za sve intervale
for t = 1:length(losi)
    k = losi(t); Gk = cat(3, G(:,:,k), GX(:,:,4*t-3:4*t), G(:,:,k+1)); d(:,:,k) = 0;
    for s = 1:5
        d(:,:,k) = d(:,:,k) + prirast(F, X(s,t), X(s+1,t), Gk(:,:,s), Gk(:,:,s+1), 2);
    end
end
phase = cumsum(cat(3, angle(G(:,:,1)), d), 3)*180/pi;
if sidro, phase = phase(:,:,2:end); end
end

function d = prirast(F, wa, wb, Ga, Gb, razina)
% Promjena faze od wa do wb: interval dijelimo (4 nove tocke) dok svi koraci nisu < 60 st.
d = omotaj(angle(Gb) - angle(Ga));
if all(abs(d(:)) <= pi/3) || razina > 10, return, end
if wa == 0, x = linspace(0, wb, 6); else, x = logspace(log10(wa), log10(wb), 6); end
Gx = cat(3, Ga, izracunaj_freqresp(F, x(2:5)), Gb);
d = 0;
for t = 1:5
    d = d + prirast(F, x(t), x(t+1), Gx(:,:,t), Gx(:,:,t+1), razina + 1);
end
end

function y = omotaj(x)
% kut sveden na [-pi, pi)
y = mod(x + pi, 2*pi) - pi;
end
