%% Simple_1D_Groundwater_MFC.m
% ==============================================================
% Clear 1D groundwater contamination benchmark with feedback MFC
% and hidden-memory variable-order transport.
%
% Main purpose:
%   - Provide a simple and readable benchmark.
%   - Clearly compare:
%       1. Constant-order, no control
%       2. Constant-order, MFC control
%       3. Variable-order, no control
%       4. Variable-order, MFC control
%   - Use clear colors and robust legends.
%
% Physical story:
%   - Initial pollutant plume is located on the left.
%   - Groundwater naturally flows to the right.
%   - The protected water-supply zone is located on the right.
%   - A feedback MFC control barrier is placed before the protected zone.
%   - The control generates a negative velocity to block or slow down
%     the plume before it enters the protected zone.
%
% Output folder:
%   figs_simple_groundwater_mfc
% ==============================================================

clear; clc; close all;

%% --------------------------------------------------------------
% Figure style
% --------------------------------------------------------------
set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');
set(groot,'defaultAxesFontSize',13);
set(groot,'defaultLineLineWidth',2.0);
set(groot,'defaultAxesLineWidth',1.0);

outdir = 'figs_simple_groundwater_mfc';
if ~exist(outdir,'dir')
    mkdir(outdir);
end

%% --------------------------------------------------------------
% Parameters
% --------------------------------------------------------------
par.L  = 1.0;
par.T  = 5.0;

par.Nx = 140;
par.Nt = 260;

% Transport parameters
par.K      = 7.0e-4;     % diffusion coefficient
par.kappa  = 0.35;       % strength of memory term
par.u0     = 0.125;      % natural groundwater velocity to the right

% Constant fractional order
par.alpha_const = 0.55;

% Initial contaminant plume
par.x0   = 0.18;
par.sig0 = 0.035;

% Protected groundwater supply zone
par.xw_left  = 0.75;
par.xw_right = 1.00;
par.sigma_w  = 0.015;

% Feedback MFC control barrier
par.xc_ctrl   = 0.68;
par.sig_ctrl  = 0.075;
par.vmax      = 0.20;

% MFC feedback activation scale
par.mass_scale = 0.012;

% Objective-function weights
par.lambda_run = 80.0;
par.eta_term   = 250.0;

%% --------------------------------------------------------------
% Color and line style convention
% --------------------------------------------------------------
% We deliberately use four clearly different colors.
% Dashed lines = no control.
% Solid lines  = MFC control.

sty.const_nc.color = [0.00 0.20 0.75];   % deep blue
sty.const_nc.line  = '--';
sty.const_nc.name  = 'Constant-order, no control';

sty.const_mfc.color = [0.00 0.65 0.95];  % cyan blue
sty.const_mfc.line  = '-';
sty.const_mfc.name  = 'Constant-order, MFC';

sty.var_nc.color = [0.75 0.00 0.00];     % dark red
sty.var_nc.line  = '--';
sty.var_nc.name  = 'Variable-order, no control';

sty.var_mfc.color = [1.00 0.45 0.00];    % orange
sty.var_mfc.line  = '-';
sty.var_mfc.name  = 'Variable-order, MFC';

sty.lw_nc  = 2.4;
sty.lw_mfc = 2.8;

fprintf('\n=============================================================\n');
fprintf('Clear 1D groundwater contamination benchmark with MFC control\n');
fprintf('=============================================================\n');

fprintf('\nPhysical setting:\n');
fprintf('  Initial contaminant plume center     x0 = %.2f\n',par.x0);
fprintf('  MFC control barrier center           xc = %.2f\n',par.xc_ctrl);
fprintf('  Protected water-supply zone          [%.2f, %.2f]\n', ...
        par.xw_left,par.xw_right);
fprintf('  Natural groundwater velocity         u0 = %.3f\n',par.u0);
fprintf('  Final time                           T  = %.2f\n',par.T);

%% --------------------------------------------------------------
% Run four cases
% --------------------------------------------------------------
fprintf('\nRunning Case 1: constant-order, no control...\n');
sol_const_pass = simulate_case(par,'constant',false);

fprintf('Running Case 2: constant-order, MFC control...\n');
sol_const_mfc = simulate_case(par,'constant',true);

fprintf('Running Case 3: variable-order, no control...\n');
sol_var_pass = simulate_case(par,'variable',false);

fprintf('Running Case 4: variable-order, MFC control...\n');
sol_var_mfc = simulate_case(par,'variable',true);

x = sol_const_pass.x;
t = sol_const_pass.t;

%% --------------------------------------------------------------
% Fig 1: physical setup
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 980 430]);

rho0 = exp(-0.5*((x-par.x0)/par.sig0).^2);
rho0 = rho0 / max(rho0);

h0 = plot(x,rho0,'k-','LineWidth',2.8); hold on;

add_initial_patch(gca,par);
add_control_patch(gca,par);
add_protected_patch(gca,par);

xlabel('x');
ylabel('Normalized initial concentration');
title('Physical setup: contaminant source, MFC barrier, and protected zone');

legend(h0,{'Initial contaminant plume'},'Location','northwest');

yl = ylim;
text(par.x0-0.055,0.78*yl(2),'initial polluted region', ...
     'Color',[0.25 0.25 0.25],'FontSize',12,'FontWeight','bold');

text(par.xc_ctrl-0.10,0.66*yl(2),'MFC control barrier', ...
     'Color',[0.85 0.35 0.05],'FontSize',12,'FontWeight','bold');

text(par.xw_left+0.025,0.54*yl(2),'protected zone', ...
     'Color',[0.1 0.25 0.8],'FontSize',12,'FontWeight','bold');

grid on; box on;

export_fig(fig,outdir,'Fig1_physical_setup');

%% --------------------------------------------------------------
% Fig 2: fractional-order functions
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1120 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;
h1 = plot(x,sol_const_pass.alphaField(:,end),'-', ...
          'Color',sty.const_nc.color,'LineWidth',2.6); hold on;
h2 = plot(x,sol_var_pass.alphaField(:,end),'-', ...
          'Color',sty.var_nc.color,'LineWidth',2.6);

add_control_patch(gca,par);
add_protected_patch(gca,par);

xlabel('x');
ylabel('\alpha(x,T)');
title('(a) Fractional order at final historical time');
legend([h1 h2],{'Constant order','Variable order'},'Location','northwest');
grid on; box on;

nexttile;
imagesc(t,x,sol_var_pass.alphaField);
set(gca,'YDir','normal');
colormap(parula);
colorbar;
xlabel('historical time s');
ylabel('x');
title('(b) Hidden-memory variable order \alpha(x,s)');

export_fig(fig,outdir,'Fig2_fractional_order');

%% --------------------------------------------------------------
% Fig 3: passive transport comparison
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1150 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

rho_max = max([sol_const_pass.rho(:); sol_var_pass.rho(:)]);
rho_max = max(rho_max,1e-10);

nexttile;
imagesc(t,x,sol_const_pass.rho);
set(gca,'YDir','normal');
caxis([0 rho_max]);
colormap(turbo);
colorbar;
xlabel('t');
ylabel('x');
title('(a) Constant-order transport, no control');

nexttile;
imagesc(t,x,sol_var_pass.rho);
set(gca,'YDir','normal');
caxis([0 rho_max]);
colormap(turbo);
colorbar;
xlabel('t');
ylabel('x');
title('(b) Variable-order transport, no control');

export_fig(fig,outdir,'Fig3_passive_transport');

%% --------------------------------------------------------------
% Fig 4: terminal passive profiles without control
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 940 500]);

h1 = plot(x,sol_const_pass.rhoT,sty.const_nc.line, ...
          'Color',sty.const_nc.color,'LineWidth',sty.lw_nc); hold on;

h2 = plot(x,sol_var_pass.rhoT,sty.var_nc.line, ...
          'Color',sty.var_nc.color,'LineWidth',sty.lw_nc);

add_initial_patch(gca,par);
add_control_patch(gca,par);
add_protected_patch(gca,par);
xline(par.xw_left,'Color',[0.1 0.25 0.8], ...
      'LineStyle',':','LineWidth',1.7,'HandleVisibility','off');

xlabel('x');
ylabel('\rho(x,T)');
title('Terminal concentration without control');

legend([h1 h2], ...
       {'Constant-order, no control', ...
        'Variable-order, no control'}, ...
       'Location','northwest');

yl = ylim;
text(par.xw_left+0.02,0.72*yl(2),'protected zone', ...
     'Color',[0.1 0.25 0.8],'FontSize',12,'FontWeight','bold');

grid on; box on;

export_fig(fig,outdir,'Fig4_terminal_without_control');

%% --------------------------------------------------------------
% Fig 5: MFC density comparison
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1150 720]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

rho_all = [sol_const_pass.rho(:); sol_const_mfc.rho(:); ...
           sol_var_pass.rho(:); sol_var_mfc.rho(:)];
rho_max = prctile(rho_all,99.5);
rho_max = max(rho_max,1e-10);

nexttile;
imagesc(t,x,sol_const_pass.rho);
set(gca,'YDir','normal');
caxis([0 rho_max]);
colormap(turbo);
colorbar;
xlabel('t');
ylabel('x');
title('(a) Constant order, no control');

nexttile;
imagesc(t,x,sol_const_mfc.rho);
set(gca,'YDir','normal');
caxis([0 rho_max]);
colormap(turbo);
colorbar;
xlabel('t');
ylabel('x');
title('(b) Constant order, MFC control');

nexttile;
imagesc(t,x,sol_var_pass.rho);
set(gca,'YDir','normal');
caxis([0 rho_max]);
colormap(turbo);
colorbar;
xlabel('t');
ylabel('x');
title('(c) Variable order, no control');

nexttile;
imagesc(t,x,sol_var_mfc.rho);
set(gca,'YDir','normal');
caxis([0 rho_max]);
colormap(turbo);
colorbar;
xlabel('t');
ylabel('x');
title('(d) Variable order, MFC control');

export_fig(fig,outdir,'Fig5_density_comparison');

%% --------------------------------------------------------------
% Fig 6: feedback velocity and effective velocity
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1120 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;
imagesc(t,x,sol_var_mfc.v);
set(gca,'YDir','normal');
caxis([-par.vmax par.vmax]);
colormap(redblue_colormap(256));
colorbar;
xlabel('t');
ylabel('x');
title('(a) Feedback MFC velocity v(x,t)');

nexttile;
ueff = par.u0 + sol_var_mfc.v;
imagesc(t,x,ueff);
set(gca,'YDir','normal');
umax = max(abs(ueff(:)));
umax = max(umax,1e-10);
caxis([-umax umax]);
colormap(redblue_colormap(256));
colorbar;
xlabel('t');
ylabel('x');
title('(b) Effective velocity u_0+v');

export_fig(fig,outdir,'Fig6_velocity');

%% --------------------------------------------------------------
% Fig 7: terminal concentration and protected-zone pollutant mass
% Main comparison figure with clear colors and robust legend
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1180 460]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% ---------------- left panel: terminal concentration ----------------
nexttile;

h1 = plot(x,sol_const_pass.rhoT,sty.const_nc.line, ...
          'Color',sty.const_nc.color,'LineWidth',sty.lw_nc); hold on;

h2 = plot(x,sol_const_mfc.rhoT,sty.const_mfc.line, ...
          'Color',sty.const_mfc.color,'LineWidth',sty.lw_mfc);

h3 = plot(x,sol_var_pass.rhoT,sty.var_nc.line, ...
          'Color',sty.var_nc.color,'LineWidth',sty.lw_nc);

h4 = plot(x,sol_var_mfc.rhoT,sty.var_mfc.line, ...
          'Color',sty.var_mfc.color,'LineWidth',sty.lw_mfc);

add_control_patch(gca,par);
add_protected_patch(gca,par);

xline(par.xw_left,'Color',[0.1 0.25 0.8], ...
      'LineStyle',':','LineWidth',1.7,'HandleVisibility','off');

xlabel('x');
ylabel('\rho(x,T)');
title('(a) Terminal concentration');

legend([h1 h2 h3 h4], ...
       {sty.const_nc.name,sty.const_mfc.name, ...
        sty.var_nc.name,sty.var_mfc.name}, ...
       'Location','northwest');

yl = ylim;
text(par.xc_ctrl-0.105,0.86*yl(2),'control barrier', ...
     'Color',[0.85 0.35 0.05], ...
     'FontSize',12,'FontWeight','bold');

text(par.xw_left+0.02,0.72*yl(2),'protected zone', ...
     'Color',[0.1 0.25 0.8], ...
     'FontSize',12,'FontWeight','bold');

grid on; box on;

% ---------------- right panel: protected-zone mass ----------------
nexttile;

g1 = plot(t,sol_const_pass.Mw,sty.const_nc.line, ...
          'Color',sty.const_nc.color,'LineWidth',sty.lw_nc); hold on;

g2 = plot(t,sol_const_mfc.Mw,sty.const_mfc.line, ...
          'Color',sty.const_mfc.color,'LineWidth',sty.lw_mfc);

g3 = plot(t,sol_var_pass.Mw,sty.var_nc.line, ...
          'Color',sty.var_nc.color,'LineWidth',sty.lw_nc);

g4 = plot(t,sol_var_mfc.Mw,sty.var_mfc.line, ...
          'Color',sty.var_mfc.color,'LineWidth',sty.lw_mfc);

xlabel('t');
ylabel('M_w(t)');
title('(b) Pollutant mass in protected zone');

legend([g1 g2 g3 g4], ...
       {sty.const_nc.name,sty.const_mfc.name, ...
        sty.var_nc.name,sty.var_mfc.name}, ...
       'Location','northwest');

grid on; box on;

export_fig(fig,outdir,'Fig7_terminal_and_protected_mass');

%% --------------------------------------------------------------
% Fig 8: control gain
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1120 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

gain_const = sol_const_pass.rho - sol_const_mfc.rho;
gain_var   = sol_var_pass.rho - sol_var_mfc.rho;

gmax = prctile(abs([gain_const(:); gain_var(:)]),99.5);
gmax = max(gmax,1e-10);

nexttile;
imagesc(t,x,gain_const);
set(gca,'YDir','normal');
caxis([-gmax gmax]);
colormap(redblue_colormap(256));
colorbar;
xlabel('t');
ylabel('x');
title('(a) Control gain: constant order');

nexttile;
imagesc(t,x,gain_var);
set(gca,'YDir','normal');
caxis([-gmax gmax]);
colormap(redblue_colormap(256));
colorbar;
xlabel('t');
ylabel('x');
title('(b) Control gain: variable order');

export_fig(fig,outdir,'Fig8_control_gain');

%% --------------------------------------------------------------
% Fig 9: objective/loss comparison
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 1120 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;

h1 = plot(t,sol_const_pass.cumLoss,sty.const_nc.line, ...
          'Color',sty.const_nc.color,'LineWidth',sty.lw_nc); hold on;
h2 = plot(t,sol_const_mfc.cumLoss,sty.const_mfc.line, ...
          'Color',sty.const_mfc.color,'LineWidth',sty.lw_mfc);
h3 = plot(t,sol_var_pass.cumLoss,sty.var_nc.line, ...
          'Color',sty.var_nc.color,'LineWidth',sty.lw_nc);
h4 = plot(t,sol_var_mfc.cumLoss,sty.var_mfc.line, ...
          'Color',sty.var_mfc.color,'LineWidth',sty.lw_mfc);

xlabel('t');
ylabel('Cumulative running loss');
title('(a) Cumulative running loss');

legend([h1 h2 h3 h4], ...
       {sty.const_nc.name,sty.const_mfc.name, ...
        sty.var_nc.name,sty.var_mfc.name}, ...
       'Location','northwest');

grid on; box on;

nexttile;

bar_data = [sol_const_pass.Jtotal, sol_const_mfc.Jtotal, ...
            sol_var_pass.Jtotal, sol_var_mfc.Jtotal];

b = bar(bar_data);
b.FaceColor = 'flat';
b.CData(1,:) = sty.const_nc.color;
b.CData(2,:) = sty.const_mfc.color;
b.CData(3,:) = sty.var_nc.color;
b.CData(4,:) = sty.var_mfc.color;

set(gca,'XTickLabel',{'Const no','Const MFC','Var no','Var MFC'});
ylabel('Total objective J');
title('(b) Total objective comparison');
grid on; box on;

export_fig(fig,outdir,'Fig9_loss_comparison');

%% --------------------------------------------------------------
% Fig 10: terminal protected-zone mass
% --------------------------------------------------------------
fig = figure('Color','w','Position',[80 80 820 460]);

MwT = [sol_const_pass.Mw(end), sol_const_mfc.Mw(end), ...
       sol_var_pass.Mw(end), sol_var_mfc.Mw(end)];

b = bar(MwT);
b.FaceColor = 'flat';
b.CData(1,:) = sty.const_nc.color;
b.CData(2,:) = sty.const_mfc.color;
b.CData(3,:) = sty.var_nc.color;
b.CData(4,:) = sty.var_mfc.color;

set(gca,'XTickLabel',{'Const no','Const MFC','Var no','Var MFC'});
ylabel('M_w(T)');
title('Terminal pollutant mass in protected zone');
grid on; box on;

export_fig(fig,outdir,'Fig10_terminal_protected_mass_bar');

%% --------------------------------------------------------------
% Print summary table
% --------------------------------------------------------------
fprintf('\n=============================================================\n');
fprintf('Summary table\n');
fprintf('=============================================================\n');
fprintf('%-26s %-12s %-12s %-12s %-12s %-12s\n', ...
        'Case','J_kin','J_run','J_T','J_total','M_w(T)');

print_summary(sty.const_nc.name,sol_const_pass);
print_summary(sty.const_mfc.name,sol_const_mfc);
print_summary(sty.var_nc.name,sol_var_pass);
print_summary(sty.var_mfc.name,sol_var_mfc);

fprintf('\nReduction of terminal protected-zone pollutant mass:\n');
red_const = 100*(1-sol_const_mfc.Mw(end)/(sol_const_pass.Mw(end)+1e-14));
red_var   = 100*(1-sol_var_mfc.Mw(end)/(sol_var_pass.Mw(end)+1e-14));

fprintf('  Constant-order MFC reduction: %.2f %%\n',red_const);
fprintf('  Variable-order MFC reduction: %.2f %%\n',red_var);

%% --------------------------------------------------------------
% Additional diagnostic inside protected zone
% --------------------------------------------------------------
idxW = (x >= par.xw_left) & (x <= par.xw_right);

fprintf('\n=============================================================\n');
fprintf('Protected-zone terminal diagnostic\n');
fprintf('=============================================================\n');
fprintf('%-26s %-18s %-18s\n', ...
        'Case','max rho in zone','M_w(T)');

fprintf('%-26s %-18.4e %-18.4e\n', ...
        sty.const_nc.name,max(sol_const_pass.rhoT(idxW)),sol_const_pass.Mw(end));

fprintf('%-26s %-18.4e %-18.4e\n', ...
        sty.const_mfc.name,max(sol_const_mfc.rhoT(idxW)),sol_const_mfc.Mw(end));

fprintf('%-26s %-18.4e %-18.4e\n', ...
        sty.var_nc.name,max(sol_var_pass.rhoT(idxW)),sol_var_pass.Mw(end));

fprintf('%-26s %-18.4e %-18.4e\n', ...
        sty.var_mfc.name,max(sol_var_mfc.rhoT(idxW)),sol_var_mfc.Mw(end));

fprintf('\nFigures saved in folder:\n');
fprintf('  %s\n',outdir);

%% ==============================================================
% Local functions
% ==============================================================

function sol = simulate_case(par,alphaMode,useControl)

    L  = par.L;
    T  = par.T;
    Nx = par.Nx;
    Nt = par.Nt;

    dx = L/Nx;
    dt = T/Nt;

    x = linspace(0,L,Nx+1)';
    t = linspace(0,T,Nt+1);

    N = Nx+1;

    % Initial Gaussian plume
    rho0 = exp(-0.5*((x-par.x0)/par.sig0).^2);
    rho0 = rho0 / max(rho0);

    % Smooth protected-zone indicator
    chi_w = smooth_indicator(x,par.xw_left,par.xw_right,par.sigma_w);
    chi_w = max(chi_w,0);

    % Laplacian operator
    D2 = build_laplacian_neumann(N,dx);

    % Fractional-history weights
    W = precompute_weights_1d(x,t,T,alphaMode,par.alpha_const);

    % Alpha field for visualization
    alphaField = zeros(N,Nt+1);
    for n = 1:Nt+1
        alphaField(:,n) = alpha_profile_1d(x,t(n),T,alphaMode,par.alpha_const);
    end

    rho = zeros(N,Nt+1);
    rho(:,1) = rho0;

    v = zeros(N,Nt+1);

    I = speye(N);

    for n = 1:Nt

        idx = n+1;

        % Feedback MFC velocity
        if useControl
            vnow = feedback_mfc_velocity(x,t(idx),rho(:,idx-1),par);
        else
            vnow = zeros(N,1);
        end

        v(:,idx) = vnow;

        % Effective velocity
        aeff = par.u0 + vnow;

        % No-through treatment at boundary
        aeff(1) = 0;
        aeff(end) = 0;

        Adv = build_upwind_advection_1d(aeff,dx);

        [cdiag,hist] = frac_history(W,rho,n,dt);
        Cnow = spdiags(cdiag,0,N,N);

        % Time stepping:
        % rho_t + kappa D_t^alpha rho - K rho_xx + a rho_x = 0
        A = (1/dt)*I ...
            + par.kappa*Cnow ...
            - par.K*D2 ...
            + Adv;

        rhs = rho(:,idx-1)/dt - par.kappa*hist;

        rho_new = A\rhs;

        if any(~isfinite(rho_new))
            error('Numerical blow-up detected.');
        end

        rho(:,idx) = max(rho_new,0);
    end

    % Velocity at initial time
    if useControl
        v(:,1) = feedback_mfc_velocity(x,t(1),rho(:,1),par);
    else
        v(:,1) = zeros(N,1);
    end

    % Metrics
    Mw = zeros(1,Nt+1);
    Mright = zeros(1,Nt+1);
    xc = zeros(1,Nt+1);

    indR = x >= par.xw_left;

    for n = 1:Nt+1
        mass = trapz(x,rho(:,n)) + 1e-14;

        Mw(n) = trapz(x,chi_w.*rho(:,n));
        Mright(n) = trapz(x(indR),rho(indR,n));
        xc(n) = trapz(x,x.*rho(:,n))/mass;
    end

    [Jtotal,Jkin,Jrun,Jterm,cumLoss] = compute_objective(x,t,rho,v,chi_w,par);

    sol.x = x;
    sol.t = t;
    sol.rho = rho;
    sol.rhoT = rho(:,end);
    sol.v = v;

    sol.Mw = Mw;
    sol.Mright = Mright;
    sol.xc = xc;

    sol.Jtotal = Jtotal;
    sol.Jkin = Jkin;
    sol.Jrun = Jrun;
    sol.Jterm = Jterm;
    sol.cumLoss = cumLoss;

    sol.alphaField = alphaField;
end

function v = feedback_mfc_velocity(x,t,rho_prev,par)

    % The controller observes pollutant mass in the warning region.
    % If more pollutant moves to the right, the barrier becomes stronger.
    chi_alarm = smooth_indicator(x,0.50,1.00,0.04);
    risk_mass = trapz(x,chi_alarm.*rho_prev);

    activation = min(1.0,risk_mass/(par.mass_scale+1e-14));

    % Smooth time ramp
    ramp = 1 - exp(-5*t/par.T);

    % Spatial barrier before the protected zone
    barrier = exp(-((x-par.xc_ctrl)/par.sig_ctrl).^2);

    % Negative velocity: leftward blocking effect
    amp = par.vmax * ramp * (0.15 + 0.85*activation);

    v = -amp * barrier;

    v(1) = 0;
    v(end) = 0;
end

function [Jtotal,Jkin,Jrun,Jterm,cumLoss] = compute_objective(x,t,rho,v,chi_w,par)

    Nt1 = length(t);

    kin = zeros(1,Nt1);
    run = zeros(1,Nt1);

    for n = 1:Nt1
        kin(n) = trapz(x,0.5*rho(:,n).*v(:,n).^2);
        run(n) = trapz(x,0.5*par.lambda_run*chi_w.*rho(:,n).^2);
    end

    running_total = kin + run;

    cumLoss = cumtrapz(t,running_total);

    Jkin = trapz(t,kin);
    Jrun = trapz(t,run);
    Jterm = trapz(x,0.5*par.eta_term*chi_w.*rho(:,end).^2);

    Jtotal = Jkin + Jrun + Jterm;
end

function [cdiag,hist] = frac_history(W,u,n,dt)

    idx = n+1;

    ann = W(:,idx,idx);

    cdiag = ann/dt;
    hist = -ann.*u(:,idx-1)/dt;

    if n >= 2
        for k = 1:n-1
            ak = W(:,idx,k+1);
            hist = hist + ak.*(u(:,k+1)-u(:,k))/dt;
        end
    end
end

function W = precompute_weights_1d(x,t,T,alphaMode,alpha_const)

    N = length(x);
    Nt = length(t)-1;

    W = zeros(N,Nt+1,Nt+1);

    for i = 1:N

        xi = x(i);

        for n = 1:Nt

            tn = t(n+1);

            for k = 1:n

                tk0 = t(k);
                tk1 = t(k+1);
                tm = 0.5*(tk0+tk1);

                alpha = alpha_profile_1d(xi,tm,T,alphaMode,alpha_const);

                W(i,n+1,k+1) = ((tn-tk0)^(1-alpha) ...
                               - (tn-tk1)^(1-alpha)) ...
                               / gamma(2-alpha);
            end
        end
    end
end

function alpha = alpha_profile_1d(x,s,T,alphaMode,alpha_const)

    switch lower(alphaMode)

        case 'constant'

            alpha = alpha_const + 0*x;

        case 'variable'

            % Memory barrier:
            % left region: lower fractional order
            % right region: higher fractional order
            S = 1 ./ (1 + exp(-(x-0.52)/0.035));

            time_factor = 1 - exp(-4*s/T);

            alpha = 0.18 + 0.62*time_factor.*S;

        otherwise

            error('Unknown alphaMode.');
    end

    alpha = min(max(alpha,0.08),0.90);
end

function psi = smooth_indicator(x,a,b,sigma)

    psi = 0.5*(erf((x-a)/sigma) - erf((x-b)/sigma));
end

function D2 = build_laplacian_neumann(N,dx)

    D2 = sparse(N,N);

    for i = 2:N-1
        D2(i,i-1) =  1/dx^2;
        D2(i,i)   = -2/dx^2;
        D2(i,i+1) =  1/dx^2;
    end

    % Neumann boundary approximation
    D2(1,1) = -2/dx^2;
    D2(1,2) =  2/dx^2;

    D2(N,N-1) =  2/dx^2;
    D2(N,N)   = -2/dx^2;
end

function Adv = build_upwind_advection_1d(a,dx)

    N = length(a);

    ii = [];
    jj = [];
    vv = [];

    for i = 2:N-1

        if a(i) >= 0
            % a_i * rho_x using backward difference
            ii = [ii; i; i];
            jj = [jj; i; i-1];
            vv = [vv; a(i)/dx; -a(i)/dx];
        else
            % a_i * rho_x using forward difference
            ii = [ii; i; i];
            jj = [jj; i+1; i];
            vv = [vv; a(i)/dx; -a(i)/dx];
        end
    end

    Adv = sparse(ii,jj,vv,N,N);
end

function add_initial_patch(ax,par)

    axes(ax);
    yl = ylim;

    xleft  = par.x0 - 2.5*par.sig0;
    xright = par.x0 + 2.5*par.sig0;

    p = patch([xleft xright xright xleft], ...
              [yl(1) yl(1) yl(2) yl(2)], ...
              [0.85 0.85 0.85], ...
              'FaceAlpha',0.25, ...
              'EdgeColor','none', ...
              'HandleVisibility','off');

    uistack(p,'bottom');
end

function add_control_patch(ax,par)

    axes(ax);
    yl = ylim;

    xc = par.xc_ctrl;
    w  = 1.4*par.sig_ctrl;

    p = patch([xc-w xc+w xc+w xc-w], ...
              [yl(1) yl(1) yl(2) yl(2)], ...
              [1.00 0.86 0.65], ...
              'FaceAlpha',0.26, ...
              'EdgeColor','none', ...
              'HandleVisibility','off');

    uistack(p,'bottom');
end

function add_protected_patch(ax,par)

    axes(ax);
    yl = ylim;

    p = patch([par.xw_left par.xw_right par.xw_right par.xw_left], ...
              [yl(1) yl(1) yl(2) yl(2)], ...
              [0.82 0.88 1.00], ...
              'FaceAlpha',0.24, ...
              'EdgeColor','none', ...
              'HandleVisibility','off');

    uistack(p,'bottom');
end

function cmap = redblue_colormap(n)

    if nargin < 1
        n = 256;
    end

    n1 = floor(n/2);
    n2 = n - n1;

    r = [linspace(0,1,n1), ones(1,n2)]';
    g = [linspace(0,1,n1), linspace(1,0,n2)]';
    b = [ones(1,n1), linspace(1,0,n2)]';

    cmap = [r,g,b];
end

function export_fig(fig,outdir,name)

    pdfname = fullfile(outdir,[name,'.pdf']);
    pngname = fullfile(outdir,[name,'.png']);

    try
        exportgraphics(fig,pdfname,'ContentType','vector');
        exportgraphics(fig,pngname,'Resolution',350);
    catch
        print(fig,pngname,'-dpng','-r350');
        print(fig,pdfname,'-dpdf','-bestfit');
    end
end

function print_summary(name,sol)

    fprintf('%-26s %-12.4e %-12.4e %-12.4e %-12.4e %-12.4e\n', ...
            name,sol.Jkin,sol.Jrun,sol.Jterm,sol.Jtotal,sol.Mw(end));
end
