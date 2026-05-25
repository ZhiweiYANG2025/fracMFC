%% MFC_2D_VO_Protected_Area.m
% Two-dimensional hidden-memory variable-order fractional MFC benchmark.
%
% This code is designed for the paper:
% "A Hidden-Memory Variable-Order Time-Fractional Mean Field Control Model
%  for Subdiffusive Advective Transport"
%
% The code compares four cases:
%   1. Constant-order model without control
%   2. Constant-order model with MFC feedback control
%   3. Hidden-memory variable-order model without control
%   4. Hidden-memory variable-order model with MFC feedback control
%
% Generated files:
%   figs_2d_vo_mfc/Fig1_2d_physical_setup.pdf/.png/.eps
%   figs_2d_vo_mfc/Fig2_2d_fractional_order.pdf/.png/.eps
%   figs_2d_vo_mfc/Fig3_2d_terminal_density_four_cases.pdf/.png/.eps
%   figs_2d_vo_mfc/Fig4_2d_protected_mass.pdf/.png/.eps
%   figs_2d_vo_mfc/Fig5_2d_feedback_velocity.pdf/.png/.eps
%   figs_2d_vo_mfc/Fig6_2d_controlled_snapshots.pdf/.png/.eps
%   figs_2d_vo_mfc/Fig7_2d_terminal_mass_bar.pdf/.png/.eps
%   tables_2d_vo_mfc/table_2d_metrics.tex
%   results_2d_vo_mfc/metrics_2d_vo_mfc.csv

clear; clc; close all;

%% ------------------------------------------------------------
% Output folders
%% ------------------------------------------------------------
figDir = 'figs_2d_vo_mfc';
tabDir = 'tables_2d_vo_mfc';
resDir = 'results_2d_vo_mfc';

if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(tabDir, 'dir'), mkdir(tabDir); end
if ~exist(resDir, 'dir'), mkdir(resDir); end

%% ------------------------------------------------------------
% Parameters
%% ------------------------------------------------------------
P = struct();

% Domain
P.Lx = 1.0;
P.Ly = 1.0;

% Grid
P.Nx = 121;
P.Ny = 91;

P.x = linspace(0, P.Lx, P.Nx);
P.y = linspace(0, P.Ly, P.Ny);
[P.X, P.Y] = meshgrid(P.x, P.y);

P.dx = P.x(2) - P.x(1);
P.dy = P.y(2) - P.y(1);

% Time
P.T  = 4.5;
P.Nt = 300;
P.dt = P.T / P.Nt;
P.t  = linspace(0, P.T, P.Nt + 1);

% Transport parameters
P.K      = 6.0e-4;
P.kappa  = 0.28;
P.u0x    = 0.135;
P.u0y    = 0.000;

% Initial Gaussian plume
P.x0 = 0.18;
P.y0 = 0.50;
P.sigmaX0 = 0.045;
P.sigmaY0 = 0.075;

% Protected water-supply region: ellipse
P.xw = 0.78;
P.yw = 0.50;
P.Rx = 0.095;
P.Ry = 0.185;
P.smoothW = 0.045;

% MFC feedback barrier
P.xb = 0.61;
P.yb = 0.50;
P.sigmaBx = 0.040;
P.sigmaBy = 0.210;
P.vmax = 0.22;

% Feedback activation
P.alarmLeft = 0.46;
P.alarmSmooth = 0.035;
P.massScale = 0.018;

% Cost weights
P.lambda = 80.0;
P.eta    = 250.0;

% Fractional orders
P.alphaConst = 0.55;
P.alphaMin   = 0.18;
P.alphaAmp   = 0.62;
P.alphaGamma = 4.0;
P.alphaXc    = 0.52;
P.alphaSigX  = 0.045;
P.alphaSigY  = 0.260;

% Plot settings
P.snapTimes = [0.0, 1.5, 3.0, 4.5];

%% ------------------------------------------------------------
% Build indicators and initial condition
%% ------------------------------------------------------------
P = buildIndicators(P);

rho0 = exp(-((P.X - P.x0).^2 ./ (2 * P.sigmaX0^2) ...
           + (P.Y - P.y0).^2 ./ (2 * P.sigmaY0^2)));

% Normalize total initial mass to one
mass0 = sum(rho0(:)) * P.dx * P.dy;
rho0 = rho0 / mass0;

P.rho0 = rho0;

fprintf('\n====================================================\n');
fprintf('2D hidden-memory variable-order MFC benchmark\n');
fprintf('Grid: Nx = %d, Ny = %d, Nt = %d\n', P.Nx, P.Ny, P.Nt);
fprintf('dx = %.4e, dy = %.4e, dt = %.4e\n', P.dx, P.dy, P.dt);
fprintf('====================================================\n');

%% ------------------------------------------------------------
% Run four cases
%% ------------------------------------------------------------
fprintf('\nRunning case 1: constant order, uncontrolled...\n');
caseCO_U = simulate2DCase(P, 'constant', false);

fprintf('\nRunning case 2: constant order, controlled...\n');
caseCO_C = simulate2DCase(P, 'constant', true);

fprintf('\nRunning case 3: variable order, uncontrolled...\n');
caseVO_U = simulate2DCase(P, 'variable', false);

fprintf('\nRunning case 4: variable order, controlled...\n');
caseVO_C = simulate2DCase(P, 'variable', true);

%% ------------------------------------------------------------
% Metrics
%% ------------------------------------------------------------
metrics = computeMetrics(P, caseCO_U, caseCO_C, caseVO_U, caseVO_C);

csvFile = fullfile(resDir, 'metrics_2d_vo_mfc.csv');
writetable(metrics, csvFile);

texFile = fullfile(tabDir, 'table_2d_metrics.tex');
writeMetricsLatexTable(texFile, metrics);

fprintf('\nMetrics saved to:\n');
fprintf('  %s\n', csvFile);
fprintf('  %s\n', texFile);

%% ------------------------------------------------------------
% Figure 1: physical setup
%% ------------------------------------------------------------
fig1 = figure('Name', '2D physical setup', 'Color', 'w', ...
    'Position', [100, 100, 820, 560]);

contourf(P.x, P.y, P.rho0, 24, 'LineColor', 'none');
axis equal tight;
colormap(turbo);
colorbar;
hold on;

contour(P.x, P.y, P.chiW, [0.5, 0.5], 'w-', 'LineWidth', 2.2);
contour(P.x, P.y, P.barrierShape, [0.35, 0.35], 'k--', 'LineWidth', 2.0);

quiver(0.12, 0.88, 0.12, 0.0, 0, 'k', 'LineWidth', 2.0, 'MaxHeadSize', 1.5);
text(0.08, 0.92, 'background groundwater flow', ...
    'Color', 'k', 'FontSize', 11, 'FontWeight', 'bold');

plot(P.x0, P.y0, 'wo', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
text(P.x0 + 0.025, P.y0 + 0.03, 'initial plume', ...
    'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold');

text(P.xb - 0.09, P.yb - 0.23, 'MFC feedback barrier', ...
    'Color', 'k', 'FontSize', 11, 'FontWeight', 'bold');

text(P.xw - 0.10, P.yw, 'protected zone', ...
    'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold');

xlabel('x', 'FontSize', 12);
ylabel('y', 'FontSize', 12);
title('Two-dimensional groundwater contamination control configuration', ...
    'FontSize', 13);

saveFigureAll(fig1, figDir, 'Fig1_2d_physical_setup');

%% ------------------------------------------------------------
% Figure 2: fractional order
%% ------------------------------------------------------------
alphaEarly = alphaField(P, 0.15 * P.T, 'variable');
alphaLate  = alphaField(P, P.T, 'variable');
alphaConst = alphaField(P, P.T, 'constant');

fig2 = figure('Name', '2D fractional order', 'Color', 'w', ...
    'Position', [100, 100, 1200, 380]);

subplot(1, 3, 1);
imagesc(P.x, P.y, alphaConst);
axis xy equal tight;
colormap(gca, parula);
colorbar;
clim([0.15, 0.85]);
title('Constant order', 'FontSize', 12);
xlabel('x'); ylabel('y');

subplot(1, 3, 2);
imagesc(P.x, P.y, alphaEarly);
axis xy equal tight;
colormap(gca, parula);
colorbar;
clim([0.15, 0.85]);
title('Variable order, early history', 'FontSize', 12);
xlabel('x'); ylabel('y');

subplot(1, 3, 3);
imagesc(P.x, P.y, alphaLate);
axis xy equal tight;
colormap(gca, parula);
colorbar;
clim([0.15, 0.85]);
title('Variable order, late history', 'FontSize', 12);
xlabel('x'); ylabel('y');

sgtitle('Hidden-memory variable fractional order \alpha(x,y,s)', ...
    'FontSize', 14);

saveFigureAll(fig2, figDir, 'Fig2_2d_fractional_order');

%% ------------------------------------------------------------
% Figure 3: terminal density for four cases
%% ------------------------------------------------------------
rhoMax = max([caseCO_U.rhoFinal(:); caseCO_C.rhoFinal(:); ...
              caseVO_U.rhoFinal(:); caseVO_C.rhoFinal(:)]);

fig3 = figure('Name', 'Terminal density four cases', 'Color', 'w', ...
    'Position', [100, 100, 1080, 820]);

plotTerminalDensityPanel(1, P, caseCO_U.rhoFinal, rhoMax, ...
    'Constant order, uncontrolled');
plotTerminalDensityPanel(2, P, caseCO_C.rhoFinal, rhoMax, ...
    'Constant order, controlled');
plotTerminalDensityPanel(3, P, caseVO_U.rhoFinal, rhoMax, ...
    'Variable order, uncontrolled');
plotTerminalDensityPanel(4, P, caseVO_C.rhoFinal, rhoMax, ...
    'Variable order, controlled');

sgtitle('Terminal contaminant concentration for four cases', ...
    'FontSize', 14);

saveFigureAll(fig3, figDir, 'Fig3_2d_terminal_density_four_cases');

%% ------------------------------------------------------------
% Figure 4: protected-zone pollutant mass
%% ------------------------------------------------------------
fig4 = figure('Name', 'Protected mass', 'Color', 'w', ...
    'Position', [100, 100, 760, 500]);

plot(P.t, caseCO_U.massW, '--', 'LineWidth', 2.0, ...
    'Color', [0.10, 0.35, 0.90]);
hold on;
plot(P.t, caseCO_C.massW, '-', 'LineWidth', 2.2, ...
    'Color', [0.10, 0.35, 0.90]);

plot(P.t, caseVO_U.massW, '--', 'LineWidth', 2.0, ...
    'Color', [0.85, 0.25, 0.10]);
plot(P.t, caseVO_C.massW, '-', 'LineWidth', 2.2, ...
    'Color', [0.85, 0.25, 0.10]);

grid on;
xlabel('Time', 'FontSize', 12);
ylabel('Protected-zone pollutant mass M_w(t)', 'FontSize', 12);
title('Pollutant mass inside the protected region', 'FontSize', 13);

legend({ ...
    'Constant order, uncontrolled', ...
    'Constant order, controlled', ...
    'Variable order, uncontrolled', ...
    'Variable order, controlled'}, ...
    'Location', 'northwest', 'FontSize', 10);

saveFigureAll(fig4, figDir, 'Fig4_2d_protected_mass');

%% ------------------------------------------------------------
% Figure 5: feedback velocity field for variable-order controlled case
%% ------------------------------------------------------------
fig5 = figure('Name', 'Feedback velocity', 'Color', 'w', ...
    'Position', [100, 100, 1120, 450]);

skip = 6;

subplot(1, 2, 1);
speedV = sqrt(caseVO_C.vxFinal.^2 + caseVO_C.vyFinal.^2);
imagesc(P.x, P.y, speedV);
axis xy equal tight;
colormap(gca, turbo);
colorbar;
hold on;
contour(P.x, P.y, P.chiW, [0.5, 0.5], 'w-', 'LineWidth', 2.0);
quiver(P.X(1:skip:end,1:skip:end), P.Y(1:skip:end,1:skip:end), ...
       caseVO_C.vxFinal(1:skip:end,1:skip:end), ...
       caseVO_C.vyFinal(1:skip:end,1:skip:end), ...
       'k', 'LineWidth', 1.1);
title('MFC feedback velocity magnitude', 'FontSize', 12);
xlabel('x'); ylabel('y');

subplot(1, 2, 2);
speedA = sqrt(caseVO_C.axFinal.^2 + caseVO_C.ayFinal.^2);
imagesc(P.x, P.y, speedA);
axis xy equal tight;
colormap(gca, turbo);
colorbar;
hold on;
contour(P.x, P.y, P.chiW, [0.5, 0.5], 'w-', 'LineWidth', 2.0);
quiver(P.X(1:skip:end,1:skip:end), P.Y(1:skip:end,1:skip:end), ...
       caseVO_C.axFinal(1:skip:end,1:skip:end), ...
       caseVO_C.ayFinal(1:skip:end,1:skip:end), ...
       'k', 'LineWidth', 1.1);
title('Effective velocity u_0+v', 'FontSize', 12);
xlabel('x'); ylabel('y');

sgtitle('Feedback control redirects and slows down the plume before the protected region', ...
    'FontSize', 14);

saveFigureAll(fig5, figDir, 'Fig5_2d_feedback_velocity');

%% ------------------------------------------------------------
% Figure 6: snapshots for variable-order controlled case
%% ------------------------------------------------------------
fig6 = figure('Name', 'Controlled snapshots', 'Color', 'w', ...
    'Position', [100, 100, 1120, 760]);

snapRhos = caseVO_C.snapRhos;
snapTimes = caseVO_C.snapTimes;

rhoSnapMax = max(caseVO_U.rhoFinal(:));
rhoSnapMax = max(rhoSnapMax, max(caseVO_C.rhoFinal(:)));

for k = 1:length(snapTimes)
    subplot(2, 2, k);
    imagesc(P.x, P.y, snapRhos{k});
    axis xy equal tight;
    colormap(gca, turbo);
    clim([0, rhoSnapMax]);
    colorbar;
    hold on;
    contour(P.x, P.y, P.chiW, [0.5, 0.5], 'w-', 'LineWidth', 2.0);
    contour(P.x, P.y, P.barrierShape, [0.35, 0.35], 'k--', 'LineWidth', 1.4);
    title(sprintf('t = %.2f', snapTimes(k)), 'FontSize', 12);
    xlabel('x'); ylabel('y');
end

sgtitle('Evolution of the controlled variable-order contaminant plume', ...
    'FontSize', 14);

saveFigureAll(fig6, figDir, 'Fig6_2d_controlled_snapshots');

%% ------------------------------------------------------------
% Figure 7: terminal protected mass bar
%% ------------------------------------------------------------
fig7 = figure('Name', 'Terminal protected mass bar', 'Color', 'w', ...
    'Position', [100, 100, 740, 470]);

barVals = [caseCO_U.massW(end), caseCO_C.massW(end), ...
           caseVO_U.massW(end), caseVO_C.massW(end)];

b = bar(barVals, 0.65);
b.FaceColor = 'flat';
b.CData(1,:) = [0.10, 0.35, 0.90];
b.CData(2,:) = [0.35, 0.65, 1.00];
b.CData(3,:) = [0.85, 0.25, 0.10];
b.CData(4,:) = [1.00, 0.55, 0.25];

grid on;
set(gca, 'XTickLabel', { ...
    'CO-U', 'CO-C', 'VO-U', 'VO-C'}, ...
    'FontSize', 11);

ylabel('Terminal protected mass M_w(T)', 'FontSize', 12);
title('Terminal pollutant mass inside the protected region', 'FontSize', 13);

text(1:4, barVals, compose(' %.2e', barVals), ...
    'VerticalAlignment', 'bottom', ...
    'HorizontalAlignment', 'center', ...
    'FontSize', 10);

saveFigureAll(fig7, figDir, 'Fig7_2d_terminal_mass_bar');

fprintf('\n====================================================\n');
fprintf('All simulations and figures are completed.\n');
fprintf('Figures saved in: %s\n', figDir);
fprintf('Tables saved in:  %s\n', tabDir);
fprintf('Results saved in: %s\n', resDir);
fprintf('====================================================\n');

%% ============================================================
% Local functions
%% ============================================================

function P = buildIndicators(P)
    X = P.X;
    Y = P.Y;

    % Smooth protected-zone indicator
    rE = sqrt(((X - P.xw) / P.Rx).^2 + ((Y - P.yw) / P.Ry).^2);
    P.chiW = 0.5 * (1 - tanh((rE - 1) / P.smoothW));

    % Alarm indicator: activated when plume enters middle-right region
    chiX = 0.5 * (1 + tanh((X - P.alarmLeft) / P.alarmSmooth));
    chiY = exp(-((Y - P.yw).^2) / (2 * 0.34^2));
    P.chiAlarm = chiX .* chiY;

    % Barrier shape for plotting
    step = 0.5 * (1 + tanh((X - P.xb) / P.sigmaBx));
    gy = exp(-((Y - P.yb).^2) / (2 * P.sigmaBy^2));
    P.barrierShape = step .* gy;
end

function out = simulate2DCase(P, alphaMode, useControl)
    Ny = P.Ny;
    Nx = P.Nx;
    Nt = P.Nt;

    rhoHist = zeros(Ny, Nx, Nt + 1);
    rho = P.rho0;
    rhoHist(:,:,1) = rho;

    massW = zeros(Nt + 1, 1);
    massW(1) = sum(sum(P.chiW .* rho)) * P.dx * P.dy;

    Jkin = 0.0;
    Jrun = 0.0;

    snapTimes = P.snapTimes;
    snapIndex = zeros(size(snapTimes));
    for q = 1:length(snapTimes)
        [~, snapIndex(q)] = min(abs(P.t - snapTimes(q)));
    end

    snapRhos = cell(length(snapTimes), 1);
    snapCounter = 1;

    vxFinal = zeros(Ny, Nx);
    vyFinal = zeros(Ny, Nx);
    axFinal = P.u0x * ones(Ny, Nx);
    ayFinal = P.u0y * ones(Ny, Nx);

    for n = 1:Nt
        tNow = P.t(n);

        if any(n == snapIndex)
            snapRhos{snapCounter} = rho;
            snapCounter = snapCounter + 1;
        end

        mem = memoryTermHiddenVO(P, rhoHist, n, alphaMode);

        [vx, vy, amp] = feedbackVelocity(P, rho, tNow, useControl);

        ax = P.u0x + vx;
        ay = P.u0y + vy;

        lap = laplacianNeumann(rho, P.dx, P.dy);
        divAdv = advectiveDivergenceUpwind(rho, ax, ay, P.dx, P.dy);

        rhs = P.K * lap - divAdv - P.kappa * mem;

        rhoNew = rho + P.dt * rhs;

        % Positivity correction
        rhoNew = max(rhoNew, 0);

        rho = rhoNew;
        rhoHist(:,:,n+1) = rho;

        massW(n+1) = sum(sum(P.chiW .* rho)) * P.dx * P.dy;

        Jkin = Jkin + P.dt * sum(sum(0.5 * rho .* (vx.^2 + vy.^2))) * P.dx * P.dy;
        Jrun = Jrun + P.dt * sum(sum(0.5 * P.lambda * P.chiW .* rho.^2)) * P.dx * P.dy;

        if n == Nt
            vxFinal = vx;
            vyFinal = vy;
            axFinal = ax;
            ayFinal = ay;
        end

        if mod(n, 50) == 0
            fprintf('  %s control=%d, step %d/%d, M_w = %.4e, amp = %.3e\n', ...
                alphaMode, useControl, n, Nt, massW(n+1), amp);
        end
    end

    if snapCounter <= length(snapTimes)
        snapRhos{snapCounter} = rho;
    end

    JT = sum(sum(0.5 * P.eta * P.chiW .* rho.^2)) * P.dx * P.dy;

    out = struct();
    out.rhoHist = rhoHist;
    out.rhoFinal = rho;
    out.massW = massW;
    out.Jkin = Jkin;
    out.Jrun = Jrun;
    out.JT = JT;
    out.Jtotal = Jkin + Jrun + JT;
    out.snapRhos = snapRhos;
    out.snapTimes = snapTimes;
    out.vxFinal = vxFinal;
    out.vyFinal = vyFinal;
    out.axFinal = axFinal;
    out.ayFinal = ayFinal;
end

function mem = memoryTermHiddenVO(P, rhoHist, n, alphaMode)
    % Computes the explicit hidden-memory L1-type history contribution
    % at the current time t_n.
    %
    % rhoHist(:,:,1) corresponds to t = 0.
    % n = 1 corresponds to t = 0, so memory is zero.

    Ny = P.Ny;
    Nx = P.Nx;

    if n <= 1
        mem = zeros(Ny, Nx);
        return;
    end

    tObs = P.t(n);
    mem = zeros(Ny, Nx);

    for k = 1:(n-1)
        tLeft  = P.t(k);
        tRight = P.t(k+1);
        sMid   = 0.5 * (tLeft + tRight);

        alpha = alphaField(P, sMid, alphaMode);

        tauL = max(tObs - tLeft,  0);
        tauR = max(tObs - tRight, 0);

        w = (tauL.^(1 - alpha) - tauR.^(1 - alpha)) ./ gamma(2 - alpha);

        dRho = (rhoHist(:,:,k+1) - rhoHist(:,:,k)) / P.dt;

        mem = mem + w .* dRho;
    end
end

function alpha = alphaField(P, s, alphaMode)
    if strcmpi(alphaMode, 'constant')
        alpha = P.alphaConst * ones(P.Ny, P.Nx);
        return;
    end

    X = P.X;
    Y = P.Y;

    Sx = 1 ./ (1 + exp(-(X - P.alphaXc) / P.alphaSigX));
    Sy = 0.65 + 0.35 * exp(-((Y - 0.50).^2) / (2 * P.alphaSigY^2));
    Sxy = Sx .* Sy;

    temporal = 1 - exp(-P.alphaGamma * s / P.T);

    alpha = P.alphaMin + P.alphaAmp * temporal .* Sxy;

    alpha = min(max(alpha, 0.10), 0.88);
end

function [vx, vy, amp] = feedbackVelocity(P, rho, tNow, useControl)
    Ny = P.Ny;
    Nx = P.Nx;

    if ~useControl
        vx = zeros(Ny, Nx);
        vy = zeros(Ny, Nx);
        amp = 0.0;
        return;
    end

    % Mean-field risk mass in the alarm region
    Mrisk = sum(sum(P.chiAlarm .* rho)) * P.dx * P.dy;

    amp = P.vmax ...
        * (1 - exp(-5 * tNow / P.T)) ...
        * (0.15 + 0.85 * min(1.0, Mrisk / P.massScale));

    X = P.X;
    Y = P.Y;

    % Feedback potential:
    % phi_fb = amp * step(x) * gaussian_y(y)
    z = (X - P.xb) / P.sigmaBx;
    step = 0.5 * (1 + tanh(z));
    dstepdx = 0.5 * (1 - tanh(z).^2) / P.sigmaBx;

    gy = exp(-((Y - P.yb).^2) / (2 * P.sigmaBy^2));
    dgydy = gy .* (-(Y - P.yb) / P.sigmaBy^2);

    dphidx = amp * dstepdx .* gy;
    dphidy = amp * step .* dgydy;

    % Raw MFC velocity v = -grad phi_fb
    vxRaw = -dphidx;
    vyRaw = -dphidy;

    % Saturation
    spd = sqrt(vxRaw.^2 + vyRaw.^2);
    sat = P.vmax * tanh(spd / P.vmax) ./ (spd + 1.0e-14);

    vx = sat .* vxRaw;
    vy = sat .* vyRaw;
end

function lap = laplacianNeumann(rho, dx, dy)
    rhoL = [rho(:,1), rho(:,1:end-1)];
    rhoR = [rho(:,2:end), rho(:,end)];

    rhoD = [rho(1,:); rho(1:end-1,:)];
    rhoU = [rho(2:end,:); rho(end,:)];

    lap = (rhoR - 2*rho + rhoL) / dx^2 ...
        + (rhoU - 2*rho + rhoD) / dy^2;
end

function divAdv = advectiveDivergenceUpwind(rho, ax, ay, dx, dy)
    [Ny, Nx] = size(rho);

    % x-direction faces
    axF = zeros(Ny, Nx + 1);
    axF(:,2:Nx) = 0.5 * (ax(:,1:Nx-1) + ax(:,2:Nx));

    Fx = zeros(Ny, Nx + 1);
    vface = axF(:,2:Nx);
    rhoL = rho(:,1:Nx-1);
    rhoR = rho(:,2:Nx);

    Fx(:,2:Nx) = max(vface, 0) .* rhoL + min(vface, 0) .* rhoR;

    divX = (Fx(:,2:Nx+1) - Fx(:,1:Nx)) / dx;

    % y-direction faces
    ayF = zeros(Ny + 1, Nx);
    ayF(2:Ny,:) = 0.5 * (ay(1:Ny-1,:) + ay(2:Ny,:));

    Fy = zeros(Ny + 1, Nx);
    vface = ayF(2:Ny,:);
    rhoD = rho(1:Ny-1,:);
    rhoU = rho(2:Ny,:);

    Fy(2:Ny,:) = max(vface, 0) .* rhoD + min(vface, 0) .* rhoU;

    divY = (Fy(2:Ny+1,:) - Fy(1:Ny,:)) / dy;

    divAdv = divX + divY;
end

function metrics = computeMetrics(P, caseCO_U, caseCO_C, caseVO_U, caseVO_C)
    names = { ...
        'Constant order, uncontrolled'; ...
        'Constant order, controlled'; ...
        'Variable order, uncontrolled'; ...
        'Variable order, controlled'};

    finalMass = [ ...
        caseCO_U.massW(end); ...
        caseCO_C.massW(end); ...
        caseVO_U.massW(end); ...
        caseVO_C.massW(end)];

    maxMass = [ ...
        max(caseCO_U.massW); ...
        max(caseCO_C.massW); ...
        max(caseVO_U.massW); ...
        max(caseVO_C.massW)];

    Jkin = [caseCO_U.Jkin; caseCO_C.Jkin; caseVO_U.Jkin; caseVO_C.Jkin];
    Jrun = [caseCO_U.Jrun; caseCO_C.Jrun; caseVO_U.Jrun; caseVO_C.Jrun];
    JT   = [caseCO_U.JT;   caseCO_C.JT;   caseVO_U.JT;   caseVO_C.JT];
    Jtot = [caseCO_U.Jtotal; caseCO_C.Jtotal; caseVO_U.Jtotal; caseVO_C.Jtotal];

    reductionFinalCO = 100 * (1 - caseCO_C.massW(end) / max(caseCO_U.massW(end), 1e-14));
    reductionFinalVO = 100 * (1 - caseVO_C.massW(end) / max(caseVO_U.massW(end), 1e-14));

    reductionFinal = [0; reductionFinalCO; 0; reductionFinalVO];

    metrics = table(names, finalMass, maxMass, reductionFinal, Jkin, Jrun, JT, Jtot, ...
        'VariableNames', { ...
        'CaseName', 'FinalProtectedMass', 'MaxProtectedMass', ...
        'FinalReductionPercent', 'Jkin', 'Jrun', 'JT', 'Jtotal'});
end

function writeMetricsLatexTable(texFile, metrics)
    fid = fopen(texFile, 'w');

    if fid < 0
        error('Cannot open LaTeX table file.');
    end

    fprintf(fid, '%% Automatically generated by MFC_2D_VO_Protected_Area.m\n');
    fprintf(fid, '\\begin{table}[H]\n');
    fprintf(fid, '\\centering\n');
    fprintf(fid, '\\caption{Quantitative comparison for the two-dimensional protected-region MFC benchmark.}\n');
    fprintf(fid, '\\label{tab:ex2-2d-metrics}\n');
    fprintf(fid, '\\begin{tabular}{lcccc}\n');
    fprintf(fid, '\\toprule\n');
    fprintf(fid, 'Case & \\ensuremath{M_w(T)} & Max \\ensuremath{M_w(t)} & Reduction & Total objective \\\\\n');
    fprintf(fid, '\\midrule\n');

    for i = 1:height(metrics)
        fprintf(fid, '%s & %.3e & %.3e & %.2f\\%% & %.3e \\\\\n', ...
            metrics.CaseName{i}, ...
            metrics.FinalProtectedMass(i), ...
            metrics.MaxProtectedMass(i), ...
            metrics.FinalReductionPercent(i), ...
            metrics.Jtotal(i));
    end

    fprintf(fid, '\\bottomrule\n');
    fprintf(fid, '\\end{tabular}\n');
    fprintf(fid, '\\end{table}\n');

    fclose(fid);
end

function plotTerminalDensityPanel(panelId, P, rho, rhoMax, titleStr)
    subplot(2, 2, panelId);
    imagesc(P.x, P.y, rho);
    axis xy equal tight;
    colormap(gca, turbo);
    clim([0, rhoMax]);
    colorbar;
    hold on;
    contour(P.x, P.y, P.chiW, [0.5, 0.5], 'w-', 'LineWidth', 2.0);
    contour(P.x, P.y, P.barrierShape, [0.35, 0.35], 'k--', 'LineWidth', 1.4);
    title(titleStr, 'FontSize', 12);
    xlabel('x');
    ylabel('y');
end

function saveFigureAll(figHandle, figDir, baseName)
    pdfFile = fullfile(figDir, [baseName, '.pdf']);
    pngFile = fullfile(figDir, [baseName, '.png']);
    epsFile = fullfile(figDir, [baseName, '.eps']);

    set(figHandle, 'Color', 'w');

    try
        exportgraphics(figHandle, pdfFile, 'ContentType', 'vector');
    catch
        print(figHandle, pdfFile, '-dpdf', '-painters');
    end

    try
        exportgraphics(figHandle, pngFile, 'Resolution', 300);
    catch
        print(figHandle, pngFile, '-dpng', '-r300');
    end

    print(figHandle, epsFile, '-depsc', '-painters');

    fprintf('Saved figure:\n');
    fprintf('  %s\n', pdfFile);
    fprintf('  %s\n', pngFile);
    fprintf('  %s\n', epsFile);
end
