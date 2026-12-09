function [t, v] = read_yahoo(file)

J = jsondecode(fileread(file));
R = J.chart.result;
if iscell(R)
    R = R{1};
end
ts = R.timestamp;
Q = R.indicators.quote;
if iscell(Q)
    Q = Q{1};
end
c = Q.close;
if iscell(c)
    c2 = nan(length(c), 1);
    for i = 1:length(c)
        if ~isempty(c{i})
            c2(i) = c{i};
        end
    end
    c = c2;
end

t = datetime(ts, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
t = datetime(year(t), month(t), day(t));
v = c(:);
keep = ~isnan(v);
t = t(keep);
v = v(keep);

end
