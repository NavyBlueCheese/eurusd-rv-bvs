clc
clear
close all

if ~isfolder(fullfile(pwd, 'results'))
    mkdir('results')
end
if ~isfolder(fullfile(pwd, 'figures'))
    mkdir('figures')
end
diary(fullfile('results', 'log.txt'))

load('IF_Data.mat')


Mon = (datetime(1999,1,1):calmonths(1):datetime(2025,12,1))';
nM = length(Mon);
ym = year(Mon)*12 + month(Mon);

t = DEXUSEU.Date; v = DEXUSEU.Value;
[S_eur, N_eur, P_eur] = month_stats(t, v, ym);
Mon_post = (datetime(2026,1,1):calmonths(1):datetime(2026,10,1))';
[S_p, N_p] = month_stats(t, v, year(Mon_post)*12 + month(Mon_post));
Y_post = log(sqrt(252*S_p./N_p));

t = DEXUSUK.Date; v = DEXUSUK.Value;  [S_gbp, N_gbp] = month_stats(t, v, ym);
t = DEXJPUS.Date; v = DEXJPUS.Value;  [S_jpy, N_jpy] = month_stats(t, v, ym);
t = DEXSZUS.Date; v = DEXSZUS.Value;  [S_chf, N_chf] = month_stats(t, v, ym);
t = DCOILWTICO.Date; v = DCOILWTICO.Value;  [S_oil, N_oil] = month_stats(t, v, ym);

t = GSPC.Date; v = GSPC.Value;  [S_spx, N_spx, P_spx] = month_stats(t, v, ym);
t = NDX.Date; v = NDX.Value;  [S_ndx, N_ndx, P_ndx] = month_stats(t, v, ym);
t = SOX.Date; v = SOX.Value;  [S_sox, N_sox] = month_stats(t, v, ym);
t = GDAXI.Date; v = GDAXI.Value;  [S_dax, N_dax] = month_stats(t, v, ym);
t = GOLD.Date; v = GOLD.Value;  [S_gld, N_gld] = month_stats(t, v, ym);
t = COPPER.Date; v = COPPER.Value;  [S_cop, N_cop] = month_stats(t, v, ym);

t = VIXCLS.Date; v = VIXCLS.Value;  VIX = month_level(t, v, ym);
t = BAA10Y.Date; v = BAA10Y.Value;  BAA = month_level(t, v, ym);
t = DGS2.Date; v = DGS2.Value;  US2Y = month_level(t, v, ym);
t = DTB3.Date; v = DTB3.Value;  [~, TB3] = month_level(t, v, ym);
t = DGS10.Date; v = DGS10.Value;  [~, US10Y] = month_level(t, v, ym);
t = EVZCLS.Date; v = EVZCLS.Value;  EVZ = month_level(t, v, ym);

t = CPIAUCSL.Date; v = CPIAUCSL.Value;  CPI = fillmissing(to_month(t, v, ym), 'previous');
t = INDPRO.Date; v = INDPRO.Value;  IP_US = fillmissing(to_month(t, v, ym), 'previous');
t = UNRATE.Date; v = UNRATE.Value;  UN_US = fillmissing(to_month(t, v, ym), 'previous');
t = IRLTLT01EZM156N.Date; v = IRLTLT01EZM156N.Value;  EA10Y = to_month(t, v, ym);
t = USEPUINDXM.Date; v = USEPUINDXM.Value;  EPU_US = to_month(t, v, ym);
t = EUEPUINDXM.Date; v = EUEPUINDXM.Value;  EPU_EU = to_month(t, v, ym);
t = GPR.Date; v = GPR.Value;  GPR = to_month(t, v, ym);

t = EA_EURIBOR3M.Date; v = EA_EURIBOR3M.Value;  EUR3M = to_month(t, v, ym);
t = EA_HICP.Date; v = EA_HICP.Value;  HICP = to_month(t, v, ym);
t = EA_IP.Date; v = EA_IP.Value;  IP_EA = fillmissing(to_month(t, v, ym), 'previous');
t = EA_UNEMP.Date; v = EA_UNEMP.Value;  UN_EA = to_month(t, v, ym);

Y = lrv(S_eur, N_eur, 1);
Y3 = lrv(S_eur, N_eur, 3);
Y12 = lrv(S_eur, N_eur, 12);

r_eur = [NaN; 100*diff(log(P_eur))];
r_spx = [NaN; 100*diff(log(P_spx))];
r_ndx = [NaN; 100*diff(log(P_ndx))];
CPI_yoy = 100*(CPI./lagv(CPI, 12) - 1);

X = [log(VIX), ...
     [NaN; diff(log(VIX))], ...
     BAA, ...
     lagv(log(EPU_US), 1), ...
     lagv(log(EPU_EU), 1), ...
     lagv(log(GPR), 1), ...
     TB3 - EUR3M, ...
     US10Y - TB3, ...
     EA10Y - EUR3M, ...
     lagv(CPI_yoy - HICP, 1), ...
     [NaN; diff(US2Y)], ...
     [NaN; diff(EUR3M)], ...
     lagv([NaN; 100*diff(log(IP_US))], 1), ...
     lagv([NaN; 100*diff(log(IP_EA))], 2), ...
     lagv([NaN; diff(UN_US)], 1), ...
     lagv([NaN; diff(UN_EA)], 2), ...
     lrv(S_oil, N_oil, 1), ...
     lrv(S_gld, N_gld, 1), ...
     lrv(S_cop, N_cop, 1), ...
     lrv(S_spx, N_spx, 1), ...
     lrv(S_dax, N_dax, 1), ...
     min(r_spx, 0), ...
     r_ndx - r_spx, ...
     lrv(S_sox, N_sox, 1), ...
     lrv(S_ndx, N_ndx, 1), ...
     lrv(S_gbp, N_gbp, 1), ...
     lrv(S_jpy, N_jpy, 1), ...
     lrv(S_chf, N_chf, 1), ...
     min(r_eur, 0)];

X_Names = {'VIX', 'dVIX', 'BAA', 'EPU_US', 'EPU_EU', 'GPR', ...
           'RDIFF', 'TS_US', 'TS_EA', 'INFDIFF', 'dUS2Y', 'dEUR3M', ...
           'IP_US', 'IP_EA', 'dUN_US', 'dUN_EA', ...
           'RV_OIL', 'RV_GOLD', 'RV_COPPER', ...
           'RV_SPX', 'RV_DAX', 'NEG_SPX', ...
           'TECH_REL', 'RV_SOX', 'RV_NDX', ...
           'RV_GBP', 'RV_JPY', 'RV_CHF', ...
           'NEG_EUR', 'VIX_SQ', 'VIXxRDIFF'};
Group = [1 1 1 1 1 1, 2 2 2 2 2 2, 3 3 3 3, 4 4 4, 5 5 5, 6 6 6, 7 7 7, 8, 9 9];
Group_Names = {'Global risk', 'Rates', 'Real activity', 'Commodities', 'Equity', ...
               'Tech cycle', 'FX spillover', 'Own return', 'Nonlinear'};

s0 = find(Mon == datetime(2001,1,1));
Z = [ones(nM, 1), Y, Y3, Y12];

bad = any(isnan(X(s0:end, :)), 1);
if any(bad)
    disp(X_Names(bad))
    error('missing predictor values after 2001M1')
end
if any(isnan(Y(s0:end)))
    error('missing target values')
end

save(fullfile('results', 'Data.mat'), 'Mon', 'Y', 'Y3', 'Y12', 'Z', 'X', 'X_Names', 'Group', ...
     'Group_Names', 's0', 'EVZ', 'Mon_post', 'Y_post')

Tab = array2table([Y, Y3, Y12, X, EVZ], 'VariableNames', [{'lnRV_EURUSD', 'lnRV3', 'lnRV12'}, X_Names(1:29), {'EVZ'}]);
Tab = [table(Mon, 'VariableNames', {'Month'}), Tab];
writetable(Tab, fullfile('results', 'Data_Monthly.csv'))

fprintf('Build_Data done: %d months, estimation sample starts %s\n', nM, datestr(Mon(s0), 'yyyy-mm'))

load(fullfile('results', 'Data.mat'))
rng(101)

prior.a0 = 2;
prior.c0 = 8;
prior.alpha0 = 5;
prior.delta0 = 0.25;
prior.vz = 10;

b0_grid = [0.00001, 0.0001, 0.001];
b1_grid = [0.0025, 0.01, 0.1, 1];
H = 1;
n0 = 500;
n1 = 2500;

v_first = find(Mon == datetime(2006,1,1));
v_last = find(Mon == datetime(2009,12,1));
VS = v_last - v_first + 1;

Grid = zeros(length(b0_grid)*length(b1_grid), 5);
row = 0;
tic
for i0 = 1:length(b0_grid)
    for i1 = 1:length(b1_grid)
        prior.b0 = b0_grid(i0);
        prior.b1 = b1_grid(i1);
        err = zeros(VS, 1);
        lpd = zeros(VS, 1);
        for ind = 1:VS
            tau = v_first + ind - 1;
            t = tau - H;
            [Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, t, H);
            [Xs, X_Ts] = Std_X(X_in, X_T);
            [~, ~, ~, ~, yfm] = BVS_HAR(Y_in, Z_in, Xs, Z_T, X_Ts, prior, n0, n1);
            f = mean(yfm);
            v = var(yfm);
            err(ind) = Y(tau) - f;
            lpd(ind) = -0.5*log(2*pi*v) - 0.5*err(ind)^2/v;
        end
        row = row + 1;
        Grid(row, :) = [prior.b0, prior.b1, sqrt(mean(err.^2)), sum(lpd), prior.b1/prior.b0];
        fprintf('b0 = %8.5f  b1 = %7.4f  RMSE = %.4f  LPPL = %.2f\n', Grid(row, 1:4))
    end
end
toc

[~, best] = min(Grid(:, 3));
b0_opt = Grid(best, 1);
b1_opt = Grid(best, 2);
fprintf('Selected: b0 = %.4f, b1 = %.2f\n', b0_opt, b1_opt)

writetable(array2table(Grid(:, 1:4), 'VariableNames', {'b0', 'b1', 'RMSE_val', 'LPPL_val'}), ...
    fullfile('results', 'Table_Tuning.csv'))
save(fullfile('results', 'Tuning.mat'), 'Grid', 'b0_opt', 'b1_opt', 'prior', 'b0_grid', 'b1_grid')

load(fullfile('results', 'Data.mat'))
load(fullfile('results', 'Tuning.mat'))
rng(202)

prior.b0 = b0_opt;
prior.b1 = b1_opt;
nM = length(Mon);
Hset = [1, 3, 6, 12];
n0 = 2000;
n1 = 10000;
K = length(X_Names);
nG = length(Group_Names);

PIP = zeros(K, length(Hset));
GPIP = zeros(nG, length(Hset));
Bhat = zeros(4 + K, length(Hset));
B05 = zeros(4 + K, length(Hset));
B95 = zeros(4 + K, length(Hset));
P_mean = zeros(1, length(Hset));
Size_mean = zeros(1, length(Hset));

tic
for ih = 1:length(Hset)
    H = Hset(ih);
    [Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, nM, H);
    [Xs, X_Ts] = Std_X(X_in, X_T);
    [betam, Gamm, ~, pm] = BVS_HAR(Y_in, Z_in, Xs, Z_T, X_Ts, prior, n0, n1);
    PIP(:, ih) = mean(Gamm)';
    for g = 1:nG
        GPIP(g, ih) = mean(any(Gamm(:, Group == g), 2));
    end
    Bhat(:, ih) = mean(betam)';
    for j = 1:size(betam, 2)
        q = Quant(betam(:, j), [0.05, 0.95]);
        B05(j, ih) = q(1);
        B95(j, ih) = q(2);
    end
    P_mean(ih) = mean(pm);
    Size_mean(ih) = mean(sum(Gamm, 2));
    if H == 1
        Gamm_H1 = Gamm;
    end
end
toc

Hmax = 12;
Path = zeros(Hmax, 4);
for H = 1:Hmax
    [Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, nM, H);
    [Xs, X_Ts] = Std_X(X_in, X_T);
    [~, ~, ~, ~, yfm] = BVS_HAR(Y_in, Z_in, Xs, Z_T, X_Ts, prior, 1000, 5000);
    q = Quant(yfm, [0.05, 0.95]);
    Path(H, :) = [H, mean(yfm), q(1), q(2)];
    if H == 1
        yfm_Jan2026 = yfm;
    end
end

D20 = double(Mon >= datetime(2020,1,1));
[Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, nM, 1);
[Xs, X_Ts] = Std_X(X_in, X_T);
s = (s0:(nM - 1))';
Dw = D20(s);
Xa = [Xs, Dw, Xs(:, 23).*Dw, Xs(:, 24).*Dw, Xs(:, 25).*Dw];
X_Ta = [X_Ts, D20(nM), X_Ts(23)*D20(nM), X_Ts(24)*D20(nM), X_Ts(25)*D20(nM)];
[betam_ai, Gamm_ai] = BVS_HAR(Y_in, Z_in, Xa, Z_T, X_Ta, prior, n0, n1);
PIP_ai = mean(Gamm_ai)';
Bhat_ai = mean(betam_ai)';
AI_Names = [X_Names, {'D2020', 'TECH_RELxD', 'RV_SOXxD', 'RV_NDXxD'}];

Sens = zeros(K, length(b0_grid)*length(b1_grid));
Sens_lab = cell(1, size(Sens, 2));
col = 0;
for i0 = 1:length(b0_grid)
    for i1 = 1:length(b1_grid)
        pr = prior;
        pr.b0 = b0_grid(i0);
        pr.b1 = b1_grid(i1);
        [~, Gs] = BVS_HAR(Y_in, Z_in, Xs, Z_T, X_Ts, pr, 1000, 5000);
        col = col + 1;
        Sens(:, col) = mean(Gs)';
        Sens_lab{col} = sprintf('b0=%g,b1=%g', pr.b0, pr.b1);
    end
end

Coef_Names = [{'Const', 'lnRV(-1)', 'lnRV3', 'lnRV12'}, X_Names];
T1 = table(X_Names', PIP(:, 1), PIP(:, 2), PIP(:, 3), PIP(:, 4), ...
    'VariableNames', {'Variable', 'PIP_H1', 'PIP_H3', 'PIP_H6', 'PIP_H12'});
writetable(T1, fullfile('results', 'Table_PIP.csv'))
T2 = table(Coef_Names', Bhat(:, 1), B05(:, 1), B95(:, 1), [NaN(4, 1); PIP(:, 1)], ...
    'VariableNames', {'Coefficient', 'PostMean', 'Q05', 'Q95', 'PIP'});
writetable(T2, fullfile('results', 'Table_Coef_H1.csv'))
T3 = table(Group_Names', GPIP(:, 1), GPIP(:, 2), GPIP(:, 3), GPIP(:, 4), ...
    'VariableNames', {'Group', 'H1', 'H3', 'H6', 'H12'});
writetable(T3, fullfile('results', 'Table_GroupPIP.csv'))
T4 = table(AI_Names', PIP_ai, Bhat_ai(5:end), 'VariableNames', {'Variable', 'PIP', 'PostMean'});
writetable(T4, fullfile('results', 'Table_AI.csv'))
T5 = array2table(Sens, 'VariableNames', matlab.lang.makeValidName(Sens_lab));
T5 = [table(X_Names', 'VariableNames', {'Variable'}), T5];
writetable(T5, fullfile('results', 'Table_Sensitivity.csv'))
T6 = array2table(Path, 'VariableNames', {'H', 'Mean', 'Q05', 'Q95'});
writetable(T6, fullfile('results', 'Table_Path2026.csv'))

disp(T1)
disp(T3)
fprintf('Posterior mean of p: %s\n', num2str(P_mean, '%.3f  '))
fprintf('Posterior mean model size: %s\n', num2str(Size_mean, '%.2f  '))

save(fullfile('results', 'Full_Sample.mat'), 'PIP', 'GPIP', 'Bhat', 'B05', 'B95', 'P_mean', 'Size_mean', ...
    'Hset', 'Path', 'yfm_Jan2026', 'PIP_ai', 'Bhat_ai', 'AI_Names', 'Sens', 'Sens_lab', 'Coef_Names', 'prior')

load(fullfile('results', 'Data.mat'))
load(fullfile('results', 'Tuning.mat'))
rng(303)

prior.b0 = b0_opt;
prior.b1 = b1_opt;
nM = length(Mon);
Hset = [1, 3, 6, 12];
Model_Names = {'RW', 'AR(1)', 'HAR', 'Kitchen sink', 'HAR-BVS'};
nMod = length(Model_Names);
K = length(X_Names);
nG = length(Group_Names);

o_first = find(Mon == datetime(2010,1,1));
OSS = nM - o_first + 1;
OSm = Y(o_first:nM);
Mon_OS = Mon(o_first:nM);

Fm = zeros(OSS, nMod, length(Hset));
Vm = zeros(OSS, nMod, length(Hset));
Em = zeros(OSS, nMod, length(Hset));
PIP_t = zeros(OSS, K, length(Hset));
GPIP_t = zeros(OSS, nG, length(Hset));
P_t = zeros(OSS, length(Hset));

i_covid = find(Mon_OS == datetime(2020,3,1));
i_last = OSS;
Draws = struct();

tic
for ih = 1:length(Hset)
    H = Hset(ih);
    for ind_OSF = 1:OSS
        tau = o_first + ind_OSF - 1;
        t = tau - H;
        [Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, t, H);
        [Xs, X_Ts] = Std_X(X_in, X_T);

        d = Y_in - Z_in(:, 2);
        Fm(ind_OSF, 1, ih) = Z_T(2);
        Vm(ind_OSF, 1, ih) = var(d);
        Em(ind_OSF, 1, ih) = exp(2*Z_T(2) + 2*var(d));

        [~, ~, yf_ar] = BLR(Y_in, Z_in(:, 1:2), Z_T(1:2), prior, 500, 2500);
        [~, ~, yf_har] = BLR(Y_in, Z_in, Z_T, prior, 500, 2500);
        [~, ~, yf_ks] = BLR(Y_in, [Z_in, Xs], [Z_T, X_Ts], prior, 500, 2500);
        [~, Gamm, ~, pm, yf_bvs] = BVS_HAR(Y_in, Z_in, Xs, Z_T, X_Ts, prior, 1000, 4000);

        D = {yf_ar, yf_har, yf_ks, yf_bvs};
        for m = 1:4
            Fm(ind_OSF, m + 1, ih) = mean(D{m});
            Vm(ind_OSF, m + 1, ih) = var(D{m});
            Em(ind_OSF, m + 1, ih) = mean(exp(2*D{m}));
        end

        PIP_t(ind_OSF, :, ih) = mean(Gamm);
        for g = 1:nG
            GPIP_t(ind_OSF, g, ih) = mean(any(Gamm(:, Group == g), 2));
        end
        P_t(ind_OSF, ih) = mean(pm);

        if H == 1 && ind_OSF == i_covid
            Draws.covid_bvs = yf_bvs;
            Draws.covid_har = yf_har;
        end
        if H == 1 && ind_OSF == i_last
            Draws.last_bvs = yf_bvs;
            Draws.last_har = yf_har;
        end
    end
    fprintf('H = %d finished, %.1f sec\n', H, toc)
end

save(fullfile('results', 'OOS.mat'), 'Fm', 'Vm', 'Em', 'PIP_t', 'GPIP_t', 'P_t', 'OSm', 'Mon_OS', ...
    'Hset', 'Model_Names', 'Draws', 'o_first', 'OSS', 'i_covid')

load(fullfile('results', 'Data.mat'))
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

load(fullfile('results', 'Data.mat'))
load(fullfile('results', 'OOS.mat'))
load(fullfile('results', 'Full_Sample.mat'))
set(0, 'DefaultAxesFontSize', 11)

f = figure('Position', [100 100 900 360], 'Color', 'w');
try, theme(f, 'light'), catch, end
plot(Mon(s0:end), exp(Y(s0:end)), 'k-', 'LineWidth', 1.1)
hold on
plot(Mon(s0:end), EVZ(s0:end), 'r:', 'LineWidth', 1.1)
hold off
grid on
ylabel('Annualized volatility (%)')
legend('Realized volatility (daily returns)', 'EVZ implied volatility (month-end)', 'Location', 'northwest')
xlim([Mon(s0), Mon(end)])
exportgraphics(f, fullfile('figures', 'Fig1_RV.png'), 'Resolution', 200)

f = figure('Position', [100 100 900 380], 'Color', 'w');
try, theme(f, 'light'), catch, end
band = 1.645*sqrt(Vm(:, 5, 1));
fill([Mon_OS; flipud(Mon_OS)], [Fm(:, 5, 1) - band; flipud(Fm(:, 5, 1) + band)], [0.85 0.88 1], ...
    'EdgeColor', 'none')
hold on
plot(Mon_OS, OSm, 'k-', 'LineWidth', 1.1)
plot(Mon_OS, Fm(:, 5, 1), 'b-', 'LineWidth', 1.1)
plot(Mon_OS, Fm(:, 3, 1), 'r--', 'LineWidth', 1)
plot(Mon_OS, Fm(:, 2, 1), 'g:', 'LineWidth', 1.1)
hold off
grid on
ylabel('log realized volatility')
legend('HAR-BVS 90% predictive interval', 'Realized', 'HAR-BVS', 'HAR', 'AR(1)', 'Location', 'northwest')
xlim([Mon_OS(1), Mon_OS(end)])
exportgraphics(f, fullfile('figures', 'Fig2_OOS_H1.png'), 'Resolution', 200)

f = figure('Position', [100 100 620 760], 'Color', 'w');
try, theme(f, 'light'), catch, end
imagesc(PIP)
colormap(flipud(gray))
caxis([0 1])
colorbar
set(gca, 'YTick', 1:length(X_Names), 'YTickLabel', strrep(X_Names, '_', '\_'), ...
    'XTick', 1:4, 'XTickLabel', {'h=1', 'h=3', 'h=6', 'h=12'}, 'FontSize', 9)
for i = 1:size(PIP, 1)
    for j = 1:size(PIP, 2)
        if PIP(i, j) > 0.5
            c = 'w';
        else
            c = 'k';
        end
        text(j, i, sprintf('%.2f', PIP(i, j)), 'HorizontalAlignment', 'center', 'Color', c, 'FontSize', 8)
    end
end
exportgraphics(f, fullfile('figures', 'Fig3_PIP_heatmap.png'), 'Resolution', 200)

f = figure('Position', [100 100 900 420], 'Color', 'w');
try, theme(f, 'light'), catch, end
sel = [1 2 5 6 7];
sty = {'k-', 'b-', 'r-', 'm--', 'g-'};
hold on
for i = 1:length(sel)
    plot(Mon_OS, GPIP_t(:, sel(i), 1), sty{i}, 'LineWidth', 1.2)
end
hold off
grid on
ylim([0 1.02])
ylabel('Group inclusion probability')
legend(Group_Names(sel), 'Location', 'southwest')
xlim([Mon_OS(1), Mon_OS(end)])
exportgraphics(f, fullfile('figures', 'Fig4_GroupPIP_time.png'), 'Resolution', 200)

f = figure('Position', [100 100 1000 330], 'Color', 'w');
try, theme(f, 'light'), catch, end
subplot(1, 3, 1)
histogram(Draws.covid_bvs, 50, 'Normalization', 'pdf', 'FaceColor', 'b', 'FaceAlpha', 0.4)
hold on
histogram(Draws.covid_har, 50, 'Normalization', 'pdf', 'FaceColor', 'r', 'FaceAlpha', 0.3)
xline(OSm(i_covid), 'k-', 'LineWidth', 2)
hold off
title('Target 2020M3')
legend('HAR-BVS', 'HAR', 'Realized', 'Location', 'northwest')
subplot(1, 3, 2)
histogram(Draws.last_bvs, 50, 'Normalization', 'pdf', 'FaceColor', 'b', 'FaceAlpha', 0.4)
hold on
histogram(Draws.last_har, 50, 'Normalization', 'pdf', 'FaceColor', 'r', 'FaceAlpha', 0.3)
xline(OSm(end), 'k-', 'LineWidth', 2)
hold off
title('Target 2025M12')
subplot(1, 3, 3)
histogram(yfm_Jan2026, 50, 'Normalization', 'pdf', 'FaceColor', 'b', 'FaceAlpha', 0.4)
hold on
xline(Y_post(1), 'k-', 'LineWidth', 2)
hold off
title('Target 2026M1 (full sample)')
exportgraphics(f, fullfile('figures', 'Fig5_Predictive.png'), 'Resolution', 200)

f = figure('Position', [100 100 800 340], 'Color', 'w');
try, theme(f, 'light'), catch, end
Mf = Mon(end) + calmonths(1:12)';
plot(Mon(end-11:end), Y(end-11:end), 'k-o', 'LineWidth', 1)
hold on
plot([Mon(end); Mf], [Y(end); Path(:, 2)], 'b-s', 'LineWidth', 1.1)
plot([Mon(end); Mf], [Y(end); Path(:, 3)], 'b--')
plot([Mon(end); Mf], [Y(end); Path(:, 4)], 'b--')
plot(Mon_post, Y_post, 'r^', 'MarkerFaceColor', 'r')
hold off
grid on
ylabel('log realized volatility')
legend('Observed (2025)', 'Forecast', '90% band', '', 'Realized 2026 (not used)', 'Location', 'northwest')
exportgraphics(f, fullfile('figures', 'Fig6_Path2026.png'), 'Resolution', 200)

f = figure('Position', [100 100 900 340], 'Color', 'w');
try, theme(f, 'light'), catch, end
e_ar = (OSm - Fm(:, 2, 1)).^2;
e_har = (OSm - Fm(:, 3, 1)).^2;
e_bvs = (OSm - Fm(:, 5, 1)).^2;
plot(Mon_OS, cumsum(e_ar - e_bvs), 'k-', 'LineWidth', 1.2)
hold on
plot(Mon_OS, cumsum(e_har - e_bvs), 'r--', 'LineWidth', 1.2)
yline(0, 'k:')
hold off
grid on
ylabel('Cumulative SSE difference')
legend('AR(1) minus HAR-BVS', 'HAR minus HAR-BVS', 'Location', 'northwest')
xlim([Mon_OS(1), Mon_OS(end)])
exportgraphics(f, fullfile('figures', 'Fig7_CumSSE.png'), 'Resolution', 200)

diary off

function [betam, Gamm, sig2m, pm, yfm] = BVS_HAR(Y, Z, X, Z_T, X_T, prior, n0, n1)

a0 = prior.a0;
c0 = prior.c0;
b0 = prior.b0;
b1 = prior.b1;
alpha0 = prior.alpha0;
delta0 = prior.delta0;
vz = prior.vz;

W = [Z, X];
W_T = [Z_T, X_T];
T = size(Y, 1);
kz = size(Z, 2);
K = size(X, 2);
k = kz + K;
WW = W'*W;
WY = W'*Y;

n = n0 + n1;
sig2 = var(Y);
Gam = ones(K, 1);
p = a0/(a0 + c0);

betam = zeros(n1, k);
Gamm = zeros(n1, K);
sig2m = zeros(n1, 1);
pm = zeros(n1, 1);
yfm = zeros(n1, 1);

for iter = 1:n

    B0_diag = [vz*ones(kz, 1); Gam*b1 + (1 - Gam)*b0];
    B1inv = WW/sig2 + diag(1./B0_diag);
    C = chol(B1inv);
    beta1 = C\(C'\(WY/sig2));
    beta = beta1 + C\randn(k, 1);

    e = Y - W*beta;
    alpha1 = alpha0 + T;
    delta1 = delta0 + e'*e;
    sig2 = (delta1/2)/randg(alpha1/2);

    bx = beta(kz+1:end);
    lnd1 = log(p) - 0.5*log(b1) - 0.5*bx.^2/b1;
    lnd0 = log(1 - p) - 0.5*log(b0) - 0.5*bx.^2/b0;
    prob1 = 1./(1 + exp(lnd0 - lnd1));
    Gam = double(rand(K, 1) < prob1);

    G1 = randg(a0 + sum(Gam));
    G2 = randg(c0 + K - sum(Gam));
    p = G1/(G1 + G2);

    if iter > n0
        j = iter - n0;
        betam(j, :) = beta';
        Gamm(j, :) = Gam';
        sig2m(j) = sig2;
        pm(j) = p;
        yfm(j) = W_T*beta + sqrt(sig2)*randn;
    end

end

end

function [betam, sig2m, yfm] = BLR(Y, W, W_T, prior, n0, n1)

alpha0 = prior.alpha0;
delta0 = prior.delta0;
vz = prior.vz;

T = size(Y, 1);
k = size(W, 2);
WW = W'*W;
WY = W'*Y;
B0inv = eye(k)/vz;

n = n0 + n1;
sig2 = var(Y);
betam = zeros(n1, k);
sig2m = zeros(n1, 1);
yfm = zeros(n1, 1);

for iter = 1:n

    C = chol(WW/sig2 + B0inv);
    beta1 = C\(C'\(WY/sig2));
    beta = beta1 + C\randn(k, 1);

    e = Y - W*beta;
    sig2 = ((delta0 + e'*e)/2)/randg((alpha0 + T)/2);

    if iter > n0
        j = iter - n0;
        betam(j, :) = beta';
        sig2m(j) = sig2;
        yfm(j) = W_T*beta + sqrt(sig2)*randn;
    end

end

end

function [Xs, X_Ts] = Std_X(X, X_T)

mu = mean(X);
sd = std(X);
Xs = (X - mu)./sd;
X_Ts = (X_T - mu)./sd;

A = [Xs(:, 1).^2, Xs(:, 1).*Xs(:, 7)];
A_T = [X_Ts(:, 1).^2, X_Ts(:, 1).*X_Ts(:, 7)];
ma = mean(A);
sa = std(A);

Xs = [Xs, (A - ma)./sa];
X_Ts = [X_Ts, (A_T - ma)./sa];

end

function [Y_in, Z_in, X_in, Z_T, X_T] = Window(Y, Z, X, s0, t, H)

s = (s0:(t - H))';
Y_in = Y(s + H);
Z_in = Z(s, :);
X_in = X(s, :);
Z_T = Z(t, :);
X_T = X(t, :);

end

function q = Quant(x, a)

x = sort(x);
n = length(x);
q = zeros(1, length(a));
for i = 1:length(a)
    q(i) = x(max(1, round(a(i)*n)));
end

end

function v = NW_Var(x, L)

x = x(:) - mean(x);
n = length(x);
v = x'*x/n;
for l = 1:L
    g = x(1+l:end)'*x(1:end-l)/n;
    v = v + 2*(1 - l/(L + 1))*g;
end

end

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

function x = to_month(t, v, ym)

yt = year(t)*12 + month(t);
x = nan(length(ym), 1);
[tf, loc] = ismember(ym, yt);
x(tf) = v(loc(tf));

end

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

function y = lagv(x, L)

y = [nan(L, size(x, 2)); x(1:end-L, :)];

end
