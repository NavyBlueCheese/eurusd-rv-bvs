load(fullfile('data', 'Data.mat'))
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
