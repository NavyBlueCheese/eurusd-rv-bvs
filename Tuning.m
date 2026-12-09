load(fullfile('data', 'Data.mat'))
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
