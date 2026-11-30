% PROVJERA Testovi tocnosti vlastite implementacije (32 testa).
% Kontrolerska forma, rotacija (3.3), Algoritam 3, moj_freqresp za SISO/SIMO/MISO/MIMO,
% neupravljiv sustav, moj_bode (magnituda i faza) naspram bode.
clear, rng(7); ok = [];

% 1.kontrolerska forma: Q'*Q = I, Q'*A*Q = H, Q'*b = beta*e1, C*Q = Cq
for n = [7 8 50]
    A = randn(n); b = randn(n,1); C = randn(3,n);
    [H, beta, Cq] = kontroler_hess(A, b, C);
    s = sign(b(1)) + (b(1) == 0); w = b; w(1) = w(1) + s*norm(b); w = w/norm(w);
    W = eye(n) - 2*(w*w'); [P, ~] = hess(W*A*W); Q = W*P; % Q kao u kontroler_hess
    g = [norm(Q'*Q - eye(n)), norm(Q'*A*Q - H)/norm(A), norm(Q'*b - beta*eye(n,1))/norm(b), ...
         norm(C*Q - Cq)/norm(C), abs(abs(beta) - norm(b))/norm(b)];
    ok(end+1) = test(all(g < 1e-13) && all(all(tril(H,-2) == 0)), sprintf('kontrolerska forma, n = %d', n), max(g));
end

% 2.rotacija (3.3): (alpha zeta)*Phi = (0 rho), Phi unitarna
g = 0;
for it = 1:100
    alpha = randn; zeta = randn + 1i*randn; rho = hypot(alpha, abs(zeta));
    Phi = [zeta/rho, alpha/rho; -alpha/rho, conj(zeta)/rho];
    g = max([g, norm([alpha zeta]*Phi - [0 rho])/rho, norm(Phi'*Phi - eye(2))]);
end
ok(end+1) = test(g < 1e-15, 'Givensova rotacija (3.3)', g);

% 3.Algoritam 3 naspram (H - sigma*I) \ (beta*e1), realni i kompleksni pomaci
for n = [7 8]
    A = randn(n); b = randn(n,1); C = randn(2,n); d = randn(2,1);
    [H, beta, Cq] = kontroler_hess(A, b, C);
    sigma = [0.3, -1.7, 2i, -0.5+4i, 1e3i]; G = alg3(H, beta, Cq, d, sigma); Gref = zeros(2,5);
    for k = 1:5, Gref(:,k) = d - Cq*((H - sigma(k)*eye(n)) \ (beta*eye(n,1))); end
    g = max(abs(G(:) - Gref(:)))/max(abs(Gref(:)));
    ok(end+1) = test(g < 1e-12, sprintf('Algoritam 3, n = %d', n), g);
end

% 4.moj_freqresp naspram izravnog rjesavanja i freqresp, razni (m,p) i D
n = 30; A = randn(n)/sqrt(n) - 1.5*eye(n); w = logspace(-2,2,40);
for mp = [1 1; 1 3; 3 1; 2 2; 3 2; 2 3]'
    m = mp(1); p = mp(2); B = randn(n,m); C = randn(p,n);
    Ds = {zeros(p,m), randn(p,m), []}; imena = {'D = 0', 'D slucajna', 'D = []'};
    for id = 1:3
        G = moj_freqresp(A, B, C, Ds{id}, w);
        D0 = Ds{id}; if isempty(D0), D0 = zeros(p,m); end
        Gref = izravno_freqresp(A, B, C, D0, w); Gfr = freqresp(ss(A,B,C,D0), w);
        g = max([abs(G(:) - Gref(:)); abs(G(:) - Gfr(:))])/max(abs(Gref(:)));
        ok(end+1) = test(g < 1e-10 && isequal(size(G), [p m length(w)]), ...
            sprintf('moj_freqresp, m = %d, p = %d, %s', m, p, imena{id}), g);
    end
end

% 5.frekvencije kao stupac i rijetka (sparse) matrica A
B = randn(n,2); C = randn(2,n); D = zeros(2);
G1 = moj_freqresp(A, B, C, D, w); G2 = moj_freqresp(sparse(A), B, C, D, w(:));
g = max(abs(G1(:) - G2(:)))/max(abs(G1(:)));
ok(end+1) = test(g < 1e-14, 'w kao stupac, A rijetka', g);

% 6.neupravljiv sustav: reducibilna kontrolerska forma
A = blkdiag(randn(6) - 3*eye(6), randn(5) - 3*eye(5)); b = [randn(6,1); zeros(5,1)]; C = randn(2,11);
H = kontroler_hess(A, b, C);
G = moj_freqresp(A, b, C, zeros(2,1), w); Gref = izravno_freqresp(A, b, C, zeros(2,1), w);
g = max(abs(G(:) - Gref(:)))/max(abs(Gref(:)));
ok(end+1) = test(g < 1e-10, sprintf('neupravljiv sustav (min |h(k+1,k)| = %.1e)', min(abs(diag(H,-1)))), g);

% 7.moj_bode naspram bode: magnituda i faza (do na 360)
n = 40; A = randn(n)/sqrt(n) - 1.5*eye(n); B = randn(n,2); C = randn(2,n); D = zeros(2);
w = logspace(-2,3,200);
[mag_b, faza_b] = bode(ss(A,B,C,D), w); [mag_m, faza_m] = moj_bode(A, B, C, D, w);
g = max(abs(mag_b(:) - mag_m(:)))/max(mag_b(:)); df = mod(faza_b - faza_m + 180, 360) - 180;
ok(end+1) = test(g < 1e-10, 'moj_bode: magnituda', g);
ok(end+1) = test(max(abs(df(:))) < 1e-6, 'moj_bode: faza do na 360 [stupnjevi]', max(abs(df(:))));

% 8. NICONET: odmotana faza ista kao bode, bez modula 360
% (CD player, ulaz 1 -> izlaz 2, oko w = 1e4: skok faze -210 stupnjeva izmedu susjednih frekvencija)
for ime = {'CDplayer', 'iss', 'beam'}
    load(['podaci/' ime{1} '.mat'], 'A', 'B', 'C', 'w');
    A = full(A); B = full(B); C = full(C); D = zeros(size(C,1), size(B,2));
    [mag_b, faza_b] = bode(ss(A,B,C,D), w); [mag_m, faza_m] = moj_bode(A, B, C, D, w);
    g = max(abs(faza_b(:) - faza_m(:)));
    ok(end+1) = test(g < 1e-4, ['moj_bode: odmotana faza, ' ime{1}], g);
end

% 9.singularna A (integrator): faza se odmata bez sidra u w = 0
n = 20; A = randn(n)/sqrt(n) - 1.5*eye(n); A(:,1) = 0; B = randn(n,1); C = randn(1,n);
w = logspace(-1,2,100);
[mag_b, faza_b] = bode(ss(A,B,C,0), w); [mag_m, faza_m] = moj_bode(A, B, C, 0, w);
g = max(abs(mag_b(:) - mag_m(:)))/max(mag_b(:)); df = mod(faza_b - faza_m + 180, 360) - 180;
ok(end+1) = test(g < 1e-10 && max(abs(df(:))) < 1e-6, 'moj_bode: singularna A', max(g, max(abs(df(:)))));

fprintf('\nProslo: %d, palo: %d\n', sum(ok), sum(~ok));
if ~all(ok), error('provjera: neki testovi nisu prosli'); end
fprintf('SVI TESTOVI PROSLI\n');

function ok = test(ok, opis, greska)
if ok, s = 'OK '; else, s = 'PAO'; end
fprintf('  %s  %-50s greska %.1e\n', s, opis, greska);
end
