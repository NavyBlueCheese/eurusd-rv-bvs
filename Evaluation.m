load(fullfile('data', 'Data.mat'))
load(fullfile('results', 'OOS.mat'))

nMod = length(Model_Names);
nH = length(Hset);
RV2 = exp(2*OSm);

RMSE = zeros(nMod, nH);
QLIKE = zeros(nMod, nH);
LPPL = zeros(nMod, nH);
R2OS = zeros(nMod, nH);
CW_AR = nan(nMod, nH);
CW_HAR = nan(nMod, nH);
DM_RW = nan(nMod, nH);

for ih = 1:nH
    H = Hset(ih);
    L = H - 1;
    E = OSm - Fm(:, :, ih);
    V = Vm(:, :, ih);
    for m = 1:nMod
        RMSE(m, ih) = sqrt(mean(E(:, m).^2));
        q = RV2./Em(:, m, ih);
        QLIKE(m, ih) = mean(q - log(q) - 1);
        LPPL(m, ih) = sum(-0.5*log(2*pi*V(:, m)) - 0.5*E(:, m).^2./V(:, m));
        R2OS(m, ih) = 1 - sum(E(:, m).^2)/sum(E(:, 2).^2);
        if m >= 3
            f = E(:, 2).^2 - (E(:, m).^2 - (Fm(:, 2, ih) - Fm(:, m, ih)).^2);
            tstat = mean(f)/sqrt(NW_Var(f, L)/OSS);
            CW_AR(m, ih) = 0.5*erfc(tstat/sqrt(2));
        end
        if m >= 4
            f = E(:, 3).^2 - (E(:, m).^2 - (Fm(:, 3, ih) - Fm(:, m, ih)).^2);
            tstat = mean(f)/sqrt(NW_Var(f, L)/OSS);
            CW_HAR(m, ih) = 0.5*erfc(tstat/sqrt(2));
        end
        if m >= 2
            d = E(:, 1).^2 - E(:, m).^2;
            tstat = mean(d)/sqrt(NW_Var(d, L)/OSS);
            DM_RW(m, ih) = erfc(abs(tstat)/sqrt(2));
        end
    end
end

Tab = table();
for ih = 1:nH
    Ti = table(repmat(Hset(ih), nMod, 1), Model_Names', RMSE(:, ih), QLIKE(:, ih), LPPL(:, ih), ...
        R2OS(:, ih), CW_AR(:, ih), CW_HAR(:, ih), DM_RW(:, ih), ...
        'VariableNames', {'H', 'Model', 'RMSE', 'QLIKE', 'LPPL', 'R2OS_vs_AR1', 'CW_p_vs_AR1', 'CW_p_vs_HAR', 'DM_p_vs_RW'});
    Tab = [Tab; Ti];
end
writetable(Tab, fullfile('results', 'Table_OOS.csv'))
disp(Tab)

pre = Mon_OS < datetime(2020,1,1);
Sub = zeros(nMod, 4);
for m = 1:nMod
    e = OSm - Fm(:, m, 1);
    Sub(m, :) = [sqrt(mean(e(pre).^2)), sqrt(mean(e(~pre).^2)), ...
                 sqrt(mean(e(pre).^2))/sqrt(mean((OSm(pre) - Fm(pre, 2, 1)).^2)), ...
                 sqrt(mean(e(~pre).^2))/sqrt(mean((OSm(~pre) - Fm(~pre, 2, 1)).^2))];
end
TabS = table(Model_Names', Sub(:, 1), Sub(:, 2), Sub(:, 3), Sub(:, 4), ...
    'VariableNames', {'Model', 'RMSE_2010_2019', 'RMSE_2020_2025', 'Ratio_AR_2010_2019', 'Ratio_AR_2020_2025'});
writetable(TabS, fullfile('results', 'Table_Subperiod.csv'))
disp(TabS)

ys = Y(s0:end);
rv = exp(ys);
dy = diff(ys);
A = [ones(length(dy) - 2, 1), ys(3:end-1), dy(2:end-1), dy(1:end-2)];
b = A\dy(3:end);
u = dy(3:end) - A*b;
s2 = u'*u/(length(u) - size(A, 2));
se = sqrt(diag(s2*inv(A'*A)));
ADF_t = b(2)/se(2);
B1 = [ones(length(ys) - 1, 1), ys(1:end-1)]\ys(2:end);
phi = B1(2);
half_life = log(0.5)/log(phi);
Desc = [mean(rv), std(rv), min(rv), max(rv), mean(ys), std(ys), phi, half_life, ADF_t, length(ys)];
writetable(array2table(Desc, 'VariableNames', {'MeanRV', 'SdRV', 'MinRV', 'MaxRV', 'MeanLnRV', ...
    'SdLnRV', 'AR1', 'HalfLife', 'ADF_t', 'T'}), fullfile('results', 'Table_Desc.csv'))
fprintf('RV mean %.2f sd %.2f min %.2f max %.2f | lnRV AR1 %.3f half-life %.2f months | ADF t %.2f\n', ...
    Desc(1), Desc(2), Desc(3), Desc(4), phi, half_life, ADF_t)
[~, imax] = max(rv);
Mon_s = Mon(s0:end);
fprintf('Max RV month: %s\n', datestr(Mon_s(imax), 'yyyy-mm'))

evz = EVZ(o_first - 1:end - 1);
ok = ~isnan(evz) & Mon_OS <= datetime(2025,3,1);
y_e = OSm(ok);
f_evz = log(evz(ok));
f_bvs = Fm(ok, 5, 1);
f_har = Fm(ok, 3, 1);
n_e = sum(ok);
RMSE_e = [sqrt(mean((y_e - f_evz).^2)), sqrt(mean((y_e - (f_evz - mean(f_evz - y_e))).^2)), ...
          sqrt(mean((y_e - f_bvs).^2)), sqrt(mean((y_e - f_har).^2))];
bias_e = mean(f_evz - y_e);
Ae = [ones(n_e, 1), f_bvs, f_evz];
be = Ae\y_e;
ue = y_e - Ae*be;
Q = inv(Ae'*Ae);
Lnw = 3;
S = zeros(3);
for l = 0:Lnw
    w = 1 - l/(Lnw + 1);
    G = (Ae(1+l:end, :).*ue(1+l:end))'*(Ae(1:end-l, :).*ue(1:end-l));
    if l == 0
        S = S + G;
    else
        S = S + w*(G + G');
    end
end
se_e = sqrt(diag(Q*S*Q));
K_var = evz(ok).^2;
pay_long = (RV2(ok) - K_var)./K_var;
pos = 2*(Em(ok, 5, 1) > K_var) - 1;
strat = pos.*pay_long;
short = -pay_long;
VS = [mean(short), mean(short)/sqrt(var(short)/n_e), mean(strat), mean(strat)/sqrt(var(strat)/n_e), ...
      mean(pos < 0), mean(short > 0), mean(strat > 0), n_e];
Opt = table(RMSE_e(1), RMSE_e(2), RMSE_e(3), RMSE_e(4), bias_e, be(1), be(2), be(3), se_e(1), se_e(2), se_e(3), ...
    'VariableNames', {'RMSE_lnEVZ', 'RMSE_lnEVZ_biasadj', 'RMSE_BVS', 'RMSE_HAR', 'Bias_lnEVZ', ...
    'a', 'b_BVS', 'b_EVZ', 'se_a', 'se_BVS', 'se_EVZ'});
writetable(Opt, fullfile('results', 'Table_Options_Forecast.csv'))
VSt = array2table(VS, 'VariableNames', {'Mean_short', 't_short', 'Mean_timed', 't_timed', ...
    'Share_short_signal', 'Hit_short', 'Hit_timed', 'N'});
writetable(VSt, fullfile('results', 'Table_VarSwap.csv'))
disp(Opt)
disp(VSt)
fprintf('EVZ sample: %s to %s\n', datestr(min(Mon_OS(ok)), 'yyyy-mm'), datestr(max(Mon_OS(ok)), 'yyyy-mm'))

save(fullfile('results', 'Evaluation.mat'), 'RMSE', 'QLIKE', 'LPPL', 'R2OS', 'CW_AR', 'CW_HAR', 'DM_RW', ...
    'Sub', 'Desc', 'RMSE_e', 'bias_e', 'be', 'se_e', 'VS')
