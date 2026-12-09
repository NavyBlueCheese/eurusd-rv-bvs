function y = lagv(x, L)

y = [nan(L, size(x, 2)); x(1:end-L, :)];

end
