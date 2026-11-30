% DEMO_BODE Vlastiti Bodeov dijagram za CD player naspram Matlabovog bode.
load podaci/CDplayer.mat % spremljene matrice A, B, C i frekvencije w
A=full(A); B=full(B); C=full(C);
[n,m]=size(B); [p,n]=size(C); D=zeros(p,m);
CDP=ss(A,B,C,D); % "state space" realizacija LTI sustava
figure, bode(CDP,w), grid % Matlab
figure, moj_bode(A,B,C,D,w) % vlastiti
tic, [mag_b, faza_b] = bode(CDP,w); t_b = toc;
tic, [mag_m, faza_m] = moj_bode(A,B,C,D,w); t_m = toc;
fprintf('CD player: n = %d, m = %d, p = %d, %d frekvencija\n', n, m, p, length(w));
fprintf('max ||G_moj| - |G_bode|| / max |G_bode| = %.1e\n', max(abs(mag_m(:)-mag_b(:)))/max(mag_b(:)));
fprintf('max |faza_moj - faza_bode|             = %.1e stupnjeva\n', max(abs(faza_m(:)-faza_b(:))));
fprintf('vrijeme: bode %.3f s, moj_bode %.3f s\n', t_b, t_m);
