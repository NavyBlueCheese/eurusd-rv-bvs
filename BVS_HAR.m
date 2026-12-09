function [betam, Gamm, sig2m, pm, yfm] = BVS_HAR(Y, Z, X, Z_T, X_T, prior, n0, n1)

a0 = prior.a0;
c0 = prior.c0;
b0 = prior.b0;
b1 = prior.b1;
alpha0 = prior.alpha0;
delta0 = prior.delta0;
vz = prior.vz;

W = [Z, X];
W_T = [Z_T, X_T];
T = size(Y, 1);
kz = size(Z, 2);
K = size(X, 2);
k = kz + K;
WW = W'*W;
WY = W'*Y;

n = n0 + n1;
sig2 = var(Y);
Gam = ones(K, 1);
p = a0/(a0 + c0);

betam = zeros(n1, k);
Gamm = zeros(n1, K);
sig2m = zeros(n1, 1);
pm = zeros(n1, 1);
yfm = zeros(n1, 1);

for iter = 1:n

    B0_diag = [vz*ones(kz, 1); Gam*b1 + (1 - Gam)*b0];
    B1inv = WW/sig2 + diag(1./B0_diag);
    C = chol(B1inv);
    beta1 = C\(C'\(WY/sig2));
    beta = beta1 + C\randn(k, 1);

    e = Y - W*beta;
    alpha1 = alpha0 + T;
    delta1 = delta0 + e'*e;
    sig2 = (delta1/2)/randg(alpha1/2);

    bx = beta(kz+1:end);
    lnd1 = log(p) - 0.5*log(b1) - 0.5*bx.^2/b1;
    lnd0 = log(1 - p) - 0.5*log(b0) - 0.5*bx.^2/b0;
    prob1 = 1./(1 + exp(lnd0 - lnd1));
    Gam = double(rand(K, 1) < prob1);

    G1 = randg(a0 + sum(Gam));
    G2 = randg(c0 + K - sum(Gam));
    p = G1/(G1 + G2);

    if iter > n0
        j = iter - n0;
        betam(j, :) = beta';
        Gamm(j, :) = Gam';
        sig2m(j) = sig2;
        pm(j) = p;
        yfm(j) = W_T*beta + sqrt(sig2)*randn;
    end

end

end
