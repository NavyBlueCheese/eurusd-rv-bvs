load(fullfile('data', 'Data.mat'))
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
