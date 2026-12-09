function [Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, t, H)

s = (s0:(t - H))';
Y_in = Y(s + H);
Z_in = Z(s, :);
X_in = X(s, :);
Z_T = Z(t, :);
X_T = X(t, :);

end
