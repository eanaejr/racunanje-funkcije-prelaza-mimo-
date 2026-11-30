% ALG3 Algoritam 3 iz clanka [Beattie, Drmac, Gugercin 2011]:
% G(:,s) = d - C*(H - sigma(s)*I)^{-1}*(beta*e1), za sve pomake sigma odjednom.
% H gornja Hessenbergova (kontrolerska forma), C je p x n, d je p x 1; G je p x r.
function G = alg3(H, beta, C, d, sigma)
n = size(H,1); sigma = sigma(:).'; r = length(sigma);
z = repmat(H(:,n),1,r); z(n,:) = z(n,:) - sigma; % radni stupac za svaki pomak
gam = repmat(C(:,n),1,r);
for k = n-1 : -1 : 1
    alpha = H(k+1,k); zeta = z(k+1,:); % rotacija Phi(alpha,zeta), (3.3)
    rho = hypot(alpha, abs(zeta)); triv = (rho == 0); rho(triv) = 1;
    f11 = zeta./rho; f21 = -alpha./rho;% Phi_11 kompleksan, Phi_21 realan
    f11(triv) = 1; f21(triv) = 0;
    z(1:k-1,:) = H(1:k-1,k)*f11 + z(1:k-1,:).*f21;
    z(k,:) = (H(k,k) - sigma).*f11 + z(k,:).*f21;
    gam = C(:,k)*f11 + gam.*f21;
end
G = d(:) - gam.*(beta./z(1,:)); % z(1) = T_11
end
