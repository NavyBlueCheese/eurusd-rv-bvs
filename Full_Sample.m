load(fullfile('data', 'Data.mat'))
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
