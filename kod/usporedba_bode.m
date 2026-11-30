% USPOREDBA_BODE Usporedba vlastitog Bodeovog dijagrama s Matlabovim bode i freqresp.
% freqresp vraca kompleksni G(i*w), a bode magnitudu i fazu; zato usporedjujemo
% moj_freqresp s freqresp i moj_bode s bode. Kao dodatnu referencu koristimo izravno
% rjesavanje (izravno_freqresp). Tocnost i vrijeme na NICONET primjerima, te brzina
% za slucajne SISO i MIMO sustave. Rezultat: rezultati.mat. Traje nekoliko minuta.
clear, close all
PONAVLJANJA = 3; % svako mjerenje 3 puta, uzima se najkrace vrijeme
fprintf('Matlab %s, %s\n\n', version, computer);

% 1.NICONET primjeri: tocnost i vrijeme
for ime = {'CDplayer', 'iss', 'beam'}
    load(['podaci/' ime{1} '.mat'], 'A', 'B', 'C', 'w');
    A=full(A); B=full(B); C=full(C);
    [n,m]=size(B); [p,n]=size(C); D=zeros(p,m);
    sys=ss(A,B,C,D);
    t = inf(1,4); % bode, moj_bode, freqresp, moj_freqresp
    for it = 1:PONAVLJANJA
        tic, [mag_b, faza_b] = bode(sys,w);            
        t(1) = min(t(1), toc);
        tic, [mag_m, faza_m] = moj_bode(A,B,C,D,w);    
        t(2) = min(t(2), toc);
        tic, G_fr = freqresp(sys,w);                   
        t(3) = min(t(3), toc);
        tic, G_moj = moj_freqresp(A,B,C,D,w);          
        t(4) = min(t(4), toc);
    end
    tic, G_izr = izravno_freqresp(A,B,C,D,w); t_izr = toc;
    R = struct('n', n, 'm', m, 'p', p, 'w', w, ...
        'mag_bode', mag_b, 'faza_bode', faza_b, 'mag_moj', mag_m, 'faza_moj', faza_m, ...
        'G_freqresp', G_fr, 'G_moj', G_moj, 'G_izravno', G_izr, ...
        't_bode', t(1), 't_moj_bode', t(2), 't_freqresp', t(3), 't_moj', t(4), 't_izravno', t_izr, ...
        'rel_G', max(abs(G_moj(:) - G_fr(:)))/max(abs(G_fr(:))), ...  moj - freqresp
        'rel_izr', max(abs(G_moj(:) - G_izr(:)))/max(abs(G_izr(:))), ... % moj - izravno
        'rel_fr_izr', max(abs(G_fr(:) - G_izr(:)))/max(abs(G_izr(:))), ... % freqresp - izravno
        'rel_mag', max(abs(mag_m(:) - mag_b(:)))/max(mag_b(:)), ...
        'max_dfaza', max(abs(faza_m(:) - faza_b(:))));   % bez modula 360
    rez.(ime{1}) = R;
    fprintf('%-9s n=%4d m=%d p=%d r=%4d\n', ime{1}, n, m, p, length(w));
    fprintf('vrijeme: bode %.4f s, moj_bode %.4f s, freqresp %.4f s, moj_freqresp %.4f s, izravno %.4f s\n', t, t_izr);
    fprintf('rel. razlika: moj-freqresp %.1e, moj-izravno %.1e, freqresp-izravno %.1e, |G| moj-bode %.1e, faza %.1e st.\n', ...
        R.rel_G, R.rel_izr, R.rel_fr_izr, R.rel_mag, R.max_dfaza);
end

% 2. Brzina, SISO, r = n frekvencija (kao primjer 5.1 u clanku)
% stupci T_siso: izravno, freqresp, moj_freqresp, bode, moj_bode
nvec = 100:100:1000; N_IZRAVNO = 600; % izravno (O(r*n^3)) samo do n = 600
T_siso = nan(length(nvec), 5);
rng(0); fprintf('\nSISO, r = n frekvencija:\n');
for k = 1:length(nvec)
    n = nvec(k);
    A = randn(n)/sqrt(n) - 1.5*eye(n); % stabilna (svojstvene vrijednosti oko -1.5)
    b = randn(n,1); c = randn(1,n); w = logspace(-2,3,n); sys = ss(A,b,c,0);
    t = inf(1,5);
    for it = 1:PONAVLJANJA
        if n <= N_IZRAVNO, tic, izravno_freqresp(A,b,c,0,w); t(1) = min(t(1), toc); end
        tic, freqresp(sys,w);                 
        t(2) = min(t(2), toc);
        tic, moj_freqresp(A,b,c,0,w);         
        t(3) = min(t(3), toc);
        tic, [mg, ph] = bode(sys,w);          
        t(4) = min(t(4), toc);
        tic, [mg, ph] = moj_bode(A,b,c,0,w);  
        t(5) = min(t(5), toc);
    end
    if n > N_IZRAVNO, t(1) = NaN; end
    T_siso(k,:) = t;
    fprintf('n = %4d: izravno %8.3f s, freqresp %7.3f s, moj_freqresp %7.3f s, bode %7.3f s, moj_bode %7.3f s\n', n, t);
end

% 3. Brzina, MIMO: n = r = 400, m = p = 1, 2, 4, 8
% stupci T_mimo: freqresp, moj_freqresp, bode, moj_bode
mvec = [1 2 4 8]; T_mimo = zeros(length(mvec), 4);
n = 400; w = logspace(-2,3,n);
rng(1); A = randn(n)/sqrt(n) - 1.5*eye(n);
fprintf('\nMIMO, n = r = %d:\n', n);
for k = 1:length(mvec)
    m = mvec(k); B = randn(n,m); C = randn(m,n); D = zeros(m); sys = ss(A,B,C,D);
    t = inf(1,4);
    for it = 1:PONAVLJANJA
        tic, freqresp(sys,w);                 
        t(1) = min(t(1), toc);
        tic, moj_freqresp(A,B,C,D,w);         
        t(2) = min(t(2), toc);
        tic, [mg, ph] = bode(sys,w);          
        t(3) = min(t(3), toc);
        tic, [mg, ph] = moj_bode(A,B,C,D,w);  
        t(4) = min(t(4), toc);
    end
    T_mimo(k,:) = t;
    fprintf('m = p = %d: freqresp %7.3f s, moj_freqresp %7.3f s, bode %7.3f s, moj_bode %7.3f s\n', m, t);
end

verzija = version; racunalo = computer;
save('rezultati.mat', 'rez', 'nvec', 'T_siso', 'N_IZRAVNO', 'mvec', 'T_mimo', 'verzija', 'racunalo');
fprintf('\nSpremljeno u rezultati.mat\n');
