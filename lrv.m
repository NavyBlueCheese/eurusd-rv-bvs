function L = lrv(S, N, w)

nM = length(S);
L = nan(nM, 1);
for i = w:nM
    s = S(i-w+1:i);
    n = N(i-w+1:i);
    if all(n > 0)
        L(i) = log(sqrt(252*sum(s)/sum(n)));
    end
end

end
