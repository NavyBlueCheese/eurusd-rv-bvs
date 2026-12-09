function [S, N, Plast] = month_stats(t, p, ym)

keep = ~isnan(p) & p > 0;
t = t(keep);
p = p(keep);

r = 100*diff(log(p));
yr = year(t(2:end))*12 + month(t(2:end));
yp = year(t)*12 + month(t);

nM = length(ym);
S = nan(nM, 1);
N = zeros(nM, 1);
Plast = nan(nM, 1);
for i = 1:nM
    j = (yr == ym(i));
    N(i) = sum(j);
    if N(i) > 0
        S(i) = sum(r(j).^2);
    end
    j = find(yp == ym(i));
    if ~isempty(j)
        Plast(i) = p(j(end));
    end
end

end
