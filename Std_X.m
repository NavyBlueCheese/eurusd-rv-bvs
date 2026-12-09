function [Xs, X_Ts] = Std_X(X, X_T)

mu = mean(X);
sd = std(X);
Xs = (X - mu)./sd;
X_Ts = (X_T - mu)./sd;

A = [Xs(:, 1).^2, Xs(:, 1).*Xs(:, 7)];
A_T = [X_Ts(:, 1).^2, X_Ts(:, 1).*X_Ts(:, 7)];
ma = mean(A);
sa = std(A);

Xs = [Xs, (A - ma)./sa];
X_Ts = [X_Ts, (A_T - ma)./sa];

end
