function q = Quant(x, a)

x = sort(x);
n = length(x);
q = zeros(1, length(a));
for i = 1:length(a)
    q(i) = x(max(1, round(a(i)*n)));
end

end
