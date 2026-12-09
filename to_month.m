function x = to_month(t, v, ym)

yt = year(t)*12 + month(t);
x = nan(length(ym), 1);
[tf, loc] = ismember(ym, yt);
x(tf) = v(loc(tf));

end
