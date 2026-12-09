function [t, v] = read_fred(file)

opts = detectImportOptions(file);
opts = setvartype(opts, opts.VariableNames{1}, 'datetime');
opts = setvaropts(opts, opts.VariableNames{1}, 'InputFormat', 'yyyy-MM-dd');
opts = setvartype(opts, opts.VariableNames{2}, 'double');
T = readtable(file, opts);

t = T{:, 1};
v = T{:, 2};
keep = ~isnat(t) & ~isnan(v);
t = t(keep);
v = v(keep);

end
