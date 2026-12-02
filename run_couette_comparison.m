function comparison = run_couette_comparison()
%RUN_COUETTE_COMPARISON Compare explicit RK2 and implicit BDF2 marching.
%
%   COMPARISON = RUN_COUETTE_COMPARISON() solves the nondimensional
%   start-up Couette-flow equation
%
%       du/dt = (1/Re_D) d2u/dy2,       0 <= y <= 1,
%
%   with u(0,t) = 0, u(1,t) = 1, and u(y,0) = 0 in the interior.
%   The explicit RK2 and implicit BDF2 solutions are advanced to
%   the same final time and checked against the exact transient solution.
%
%   Book basis:
%   J. D. Anderson, Jr., Computational Fluid Dynamics: The Basics with
%   Applications, Chapter 9, especially Sections 9.2-9.3. RK2 and BDF2 are
%   applied here as alternative second-order time-integration methods.

clc;
close all;

rootDir = fileparts(mfilename('fullpath'));
addpath(fullfile(rootDir, 'src'));

%% Configuration
% N is the number of equal intervals; there are N+1 grid points.
cfg.ReD        = 5000;
cfg.N          = 20;
cfg.tEnd       = 3000;
cfg.ERK2       = 0.40;  % E <= 0.5 is required for RK2 diffusion stability
cfg.EBDF2      = 5.00;  % BDF2 is implicit; accuracy still limits useful E
cfg.nExactModes = 500;
cfg.saveFigures = true;

% These times are reached exactly by the default time steps.
snapshotTimes = [0, 125, 750, 1500, 3000];

%% Solve
fprintf('\nStart-up Couette flow: explicit RK2 versus implicit BDF2\n');
fprintf('Re_D = %g, grid points = %d, final time = %g\n\n', ...
    cfg.ReD, cfg.N + 1, cfg.tEnd);

rk2 = solve_couette_rk2(cfg.ReD, cfg.N, cfg.ERK2, cfg.tEnd);
bdf2 = solve_couette_bdf2(cfg.ReD, cfg.N, cfg.EBDF2, cfg.tEnd);

y = rk2.y;
uExactFinal = couette_exact_transient(y, cfg.tEnd, cfg.ReD, cfg.nExactModes);
uSteady = y;

rk2.transientErrorInf = norm(rk2.uFinal - uExactFinal, inf);
bdf2.transientErrorInf = norm(bdf2.uFinal - uExactFinal, inf);
rk2.steadyErrorInf = norm(rk2.uFinal - uSteady, inf);
bdf2.steadyErrorInf = norm(bdf2.uFinal - uSteady, inf);

%% Console summary
fprintf('%-20s %12s %10s %12s %14s\n', ...
    'Method', 'Delta t', 'Steps', 'Runtime (s)', 'L_inf error');
fprintf('%s\n', repmat('-', 1, 74));
fprintf('%-20s %12.5g %10d %12.5g %14.5e\n', ...
    'Explicit RK2', rk2.dt, rk2.nSteps, ...
    rk2.runtime, rk2.transientErrorInf);
fprintf('%-20s %12.5g %10d %12.5g %14.5e\n\n', ...
    'Implicit BDF2', bdf2.dt, bdf2.nSteps, ...
    bdf2.runtime, bdf2.transientErrorInf);

fprintf('RK2 diffusion number E = %.3f (stability limit: E <= 0.5)\n', ...
    rk2.E);
fprintf('BDF2 diffusion number E = %.3f (implicit, but not accuracy-free)\n', ...
    bdf2.E);
fprintf('At t = %g, exact transient differs from steady Couette flow by %.3e.\n', ...
    cfg.tEnd, norm(uExactFinal - uSteady, inf));

%% Figure 1: transient profiles at common physical times
fig1 = figure('Color', 'w', 'Name', 'Couette transient profiles', ...
    'Position', [100, 100, 1250, 650]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:numel(snapshotTimes)
    tPlot = snapshotTimes(k);
    uRK2 = interpolate_history(rk2.t, rk2.uHistory, tPlot);
    uBDF2 = interpolate_history(bdf2.t, bdf2.uHistory, tPlot);
    uExact = couette_exact_transient(y, tPlot, cfg.ReD, cfg.nExactModes);

    nexttile;
    plot(uExact, y, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Exact transient');
    hold on;
    plot(uRK2, y, 'o-', 'Color', [0.00, 0.45, 0.74], ...
        'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Explicit RK2');
    plot(uBDF2, y, 's--', 'Color', [0.85, 0.33, 0.10], ...
        'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Implicit BDF2');
    plot(uSteady, y, ':', 'Color', [0.35, 0.35, 0.35], ...
        'LineWidth', 1.3, 'DisplayName', 'Steady u = y');
    hold off;
    grid on;
    box on;
    xlim([0, 1]);
    ylim([0, 1]);
    xlabel('u/U_e');
    ylabel('y/D');
    title(sprintf('t = %g', tPlot));

    if k == 1
        legend('Location', 'southeast', 'FontSize', 8);
    end
end

nexttile;
axis off;
text(0.02, 0.88, 'Default comparison', 'FontWeight', 'bold', 'FontSize', 12);
text(0.02, 0.70, sprintf('Re_D = %g', cfg.ReD), 'FontSize', 11);
text(0.02, 0.56, sprintf('N + 1 = %d points', cfg.N + 1), 'FontSize', 11);
text(0.02, 0.42, sprintf('E_{RK2} = %.2f', cfg.ERK2), 'FontSize', 11);
text(0.02, 0.28, sprintf('E_{BDF2} = %.2f', cfg.EBDF2), 'FontSize', 11);
text(0.02, 0.10, 'Both methods advance to the same physical time.', ...
    'FontSize', 10);

sgtitle('Start-up Couette flow: RK2 versus BDF2');

%% Figure 2: final accuracy and convergence cost
fig2 = figure('Color', 'w', 'Name', 'Couette method comparison', ...
    'Position', [140, 140, 1350, 430]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(uExactFinal, y, 'k-', 'LineWidth', 2.2, 'DisplayName', 'Exact transient');
hold on;
plot(rk2.uFinal, y, 'o-', 'Color', [0.00, 0.45, 0.74], ...
    'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', 'Explicit RK2');
plot(bdf2.uFinal, y, 's--', 'Color', [0.85, 0.33, 0.10], ...
    'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', 'Implicit BDF2');
plot(uSteady, y, ':', 'Color', [0.35, 0.35, 0.35], ...
    'LineWidth', 1.4, 'DisplayName', 'Steady u = y');
hold off;
grid on;
box on;
xlabel('u/U_e');
ylabel('y/D');
title(sprintf('Profiles at t = %g', cfg.tEnd));
legend('Location', 'southeast');

nexttile;
rk2Step = 1:numel(rk2.residual);
bdf2Step = 1:numel(bdf2.residual);
semilogy(rk2Step, max(rk2.residual, realmin), '-', ...
    'Color', [0.00, 0.45, 0.74], 'LineWidth', 1.8, ...
    'DisplayName', 'Explicit RK2');
hold on;
semilogy(bdf2Step, max(bdf2.residual, realmin), '--', ...
    'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.8, ...
    'DisplayName', 'Implicit BDF2');
hold off;
grid on;
box on;
xlabel('Time-step number, n');
ylabel('max |u^{n+1} - u^n|');
title('Change per time step');
legend('Location', 'northeast');

nexttile;
bar([rk2.nSteps, bdf2.nSteps], 0.58, ...
    'FaceColor', [0.30, 0.58, 0.76]);
set(gca, 'XTick', 1:2, 'XTickLabel', {'RK2', 'BDF2'});
ylabel('Number of time steps');
title('Steps to the same final time');
grid on;
box on;
for k = 1:2
    values = [rk2.nSteps, bdf2.nSteps];
    text(k, values(k), sprintf('  %d', values(k)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end

%% Save outputs
if cfg.saveFigures
    resultsDir = fullfile(rootDir, 'results');
    if ~exist(resultsDir, 'dir')
        mkdir(resultsDir);
    end
    print(fig1, fullfile(resultsDir, 'couette_transient_profiles.png'), ...
        '-dpng', '-r300');
    print(fig2, fullfile(resultsDir, 'couette_method_comparison.png'), ...
        '-dpng', '-r300');
    fprintf('Figures saved in: %s\n', resultsDir);
end

comparison.config = cfg;
comparison.rk2 = rk2;
comparison.bdf2 = bdf2;
comparison.uExactFinal = uExactFinal;
comparison.uSteady = uSteady;

end


function uQuery = interpolate_history(t, uHistory, tQuery)
%INTERPOLATE_HISTORY Interpolate every grid-point history to one time.

if tQuery < t(1) || tQuery > t(end)
    error('Requested snapshot time lies outside the computed interval.');
end

uQuery = interp1(t, uHistory.', tQuery, 'linear').';

end
