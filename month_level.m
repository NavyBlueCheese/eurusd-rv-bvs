function [Xlast, Xmean] = month_level(t, x, ym)

yx = year(t)*12 + month(t);
nM = length(ym);
Xlast = nan(nM, 1);
Xmean = nan(nM, 1);
for i = 1:nM
    j = find(yx == ym(i));
    if ~isempty(j)
        Xlast(i) = x(j(end));
        Xmean(i) = mean(x(j));
    end
end

end
