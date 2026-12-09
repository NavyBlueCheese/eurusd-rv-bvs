function [betam, sig2m, yfm] = BLR(Y, W, W_T, prior, n0, n1)

alpha0 = prior.alpha0;
delta0 = prior.delta0;
vz = prior.vz;

T = size(Y, 1);
k = size(W, 2);
WW = W'*W;
WY = W'*Y;
B0inv = eye(k)/vz;

n = n0 + n1;
sig2 = var(Y);
betam = zeros(n1, k);
sig2m = zeros(n1, 1);
yfm = zeros(n1, 1);

for iter = 1:n

    C = chol(WW/sig2 + B0inv);
    beta1 = C\(C'\(WY/sig2));
    beta = beta1 + C\randn(k, 1);

    e = Y - W*beta;
    sig2 = ((delta0 + e'*e)/2)/randg((alpha0 + T)/2);

    if iter > n0
        j = iter - n0;
        betam(j, :) = beta';
        sig2m(j) = sig2;
        yfm(j) = W_T*beta + sqrt(sig2)*randn;
    end

end

end
