function v = NW_Var(x, L)

x = x(:) - mean(x);
n = length(x);
v = x'*x/n;
for l = 1:L
    g = x(1+l:end)'*x(1:end-l)/n;
    v = v + 2*(1 - l/(L + 1))*g;
end

end
