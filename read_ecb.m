function [t, v] = read_ecb(file)

opts = detectImportOptions(file);
opts = setvartype(opts, 'TIME_PERIOD', 'char');
opts = setvartype(opts, 'OBS_VALUE', 'double');
T = readtable(file, opts);

t = datetime(T.TIME_PERIOD, 'InputFormat', 'yyyy-MM');
v = T.OBS_VALUE;

end
