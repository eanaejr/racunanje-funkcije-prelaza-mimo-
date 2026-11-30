# Računanje funkcije prelaza za MIMO sustave — Matlab kod

Seminar T4, Matematičko modeliranje i znanstveno računanje, PMF–MO, 2026./2027.
Ana Jerković

Vlastiti Bodeov dijagram za MIMO sustave prema članku C. Beattie, Z. Drmač, S. Gugercin,
*A note on shifted Hessenberg systems and frequency response computation*, ACM TOMS 38(2), 2011:
kontrolerska Hessenbergova forma + Algoritam 3, za MIMO stupac po stupac ili preko dualnog sustava.
Testirano u Matlabu R2026b; Control System Toolbox treba samo za usporedbu (`ss`, `bode`, `freqresp`).

## Pokretanje (u Matlabu, iz ove mape)

```
demo_bode         % CD player: Matlabov bode i vlastiti moj_bode, ispis razlika i vremena
provjera          % 32 testa točnosti, desetak sekundi
usporedba_bode    % sva mjerenja iz rada (nekoliko minuta) -> rezultati.mat
```

## Datoteke

```
kontroler_hess.m       kontrolerska Hessenbergova forma para (A, b)
alg3.m                 Algoritam 3 iz članka, svi pomaci odjednom
priprema_freqresp.m    min(m,p) kontrolerskih formi (predobrada, O(n^3) svaka)
izracunaj_freqresp.m   G(iw) iz predobrade, Algoritam 3 za svaki stupac/redak
moj_freqresp.m         G = moj_freqresp(A,B,C,D,w), p x m x r, kao freqresp
moj_bode.m             [mag,phase] = moj_bode(A,B,C,D,w), kao bode; bez izlaza crta dijagram
izravno_freqresp.m     naivno: (1i*w*I - A)\B za svaku frekvenciju (za usporedbu)
demo_bode.m            demonstracija (CD player)
provjera.m             testovi
usporedba_bode.m       mjerenja točnosti i brzine (mjeri i SISO sustave s r = n, koji u radu nisu prikazani)
podaci/                NICONET primjeri: CDplayer.mat, iss.mat, beam.mat
rezultati.mat, ispis.txt   rezultati mjerenja korišteni u radu (Matlab R2026b, Apple M4)
```

`freqresp` vraća kompleksni G(iω), a `bode` magnitudu i fazu; zato se `moj_freqresp`
uspoređuje s `freqresp`, a `moj_bode` s `bode`.
