function [t, v] = read_gpr(file)

T = readtable(file);
m = T.month;
if ~isdatetime(m)
    m = datetime(m, 'ConvertFrom', 'excel');
end
t = datetime(year(m), month(m), 1);
v = T.GPR;
keep = ~isnat(t) & ~isnan(v);
t = t(keep);
v = v(keep);

end
