%% Example1_HMVO_MFC_Convergence_1D.m
% =============================================================
% Example 1:
% Convergence test for hidden-memory variable-order
% time-fractional MFC in 1D.
%
% This follows the SISC-style contaminant-control setting:
% source on the left, remediation/sink near the groundwater
% supply zone on the right, terminal penalty in the water zone.
%
% Model:
%   rho_t + kappa D_t^{alpha(x,s)} rho
%   - K rho_xx - (rho phi_x)_x = source - sink*rho
%
%   phi_t - kappa Dhat_t^alpha phi
%   + K phi_xx - 0.5 |phi_x|^2 + f_rho phi = 0
%
% Optimal velocity:
%   v = -phi_x
%
% Since exact solution is unavailable, convergence is measured
% against refined reference solutions.
% =============================================================

clear; clc; close all;

fprintf('\n=============================================================\n');
fprintf('Example 1: HMVO time-fractional MFC convergence test\n');
fprintf('=============================================================\n');

%% Parameters
T      = 10.0;
K      = 1.0e-3;
kappa  = 1.0;
sigma  = 1.0e-3;
rhobar = 1.0;

maxPicard = 12;
tolPicard = 1.0e-6;
relax     = 0.55;

%% Hidden-memory variable order
alphaMode = 'hidden';

%% =============================================================
% Temporal convergence
% =============================================================
fprintf('\n--- Temporal convergence test ---\n');

Nx_time = 120;
Nt_list = [64, 128, 256];
Nt_ref  = 512;

fprintf('Computing temporal reference solution: Nx = %d, Nt = %d\n', Nx_time, Nt_ref);
ref_time = run_mfc_1d(Nx_time, Nt_ref, T, K, kappa, sigma, rhobar, ...
                      alphaMode, maxPicard, tolPicard, relax);

err_time = zeros(length(Nt_list),1);

for q = 1:length(Nt_list)

    Nt = Nt_list(q);

    fprintf('\nTemporal test: Nx = %d, Nt = %d\n', Nx_time, Nt);

    sol = run_mfc_1d(Nx_time, Nt, T, K, kappa, sigma, rhobar, ...
                     alphaMode, maxPicard, tolPicard, relax);

    rho_ref_on_grid = interp1(ref_time.x, ref_time.rhoT, sol.x, 'linear');

    err_time(q) = sqrt(trapz(sol.x, (sol.rhoT - rho_ref_on_grid).^2));

    fprintf('Error = %.6e\n', err_time(q));
end

rate_time = log(err_time(1:end-1)./err_time(2:end))/log(2);

fprintf('\nTemporal convergence table:\n');
fprintf('Nt\t\tError\t\tRate\n');
for q = 1:length(Nt_list)
    if q == 1
        fprintf('%d\t\t%.6e\t---\n', Nt_list(q), err_time(q));
    else
        fprintf('%d\t\t%.6e\t%.4f\n', Nt_list(q), err_time(q), rate_time(q-1));
    end
end

%% =============================================================
% Spatial convergence
% =============================================================
fprintf('\n--- Spatial convergence test ---\n');

Nt_space = 512;
Nx_list  = [20, 40, 80];
Nx_ref   = 160;

fprintf('Computing spatial reference solution: Nx = %d, Nt = %d\n', Nx_ref, Nt_space);
ref_space = run_mfc_1d(Nx_ref, Nt_space, T, K, kappa, sigma, rhobar, ...
                       alphaMode, maxPicard, tolPicard, relax);

err_space = zeros(length(Nx_list),1);

for q = 1:length(Nx_list)

    Nx = Nx_list(q);

    fprintf('\nSpatial test: Nx = %d, Nt = %d\n', Nx, Nt_space);

    sol = run_mfc_1d(Nx, Nt_space, T, K, kappa, sigma, rhobar, ...
                     alphaMode, maxPicard, tolPicard, relax);

    rho_ref_on_grid = interp1(ref_space.x, ref_space.rhoT, sol.x, 'linear');

    err_space(q) = sqrt(trapz(sol.x, (sol.rhoT - rho_ref_on_grid).^2));

    fprintf('Error = %.6e\n', err_space(q));
end

rate_space = log(err_space(1:end-1)./err_space(2:end))/log(2);

fprintf('\nSpatial convergence table:\n');
fprintf('Nx\t\tError\t\tRate\n');
for q = 1:length(Nx_list)
    if q == 1
        fprintf('%d\t\t%.6e\t---\n', Nx_list(q), err_space(q));
    else
        fprintf('%d\t\t%.6e\t%.4f\n', Nx_list(q), err_space(q), rate_space(q-1));
    end
end

%% =============================================================
% Plot convergence
% =============================================================
figure('Color','w');
loglog(Nt_list, err_time, 'ro-', 'LineWidth', 2, 'MarkerSize', 8); hold on;
loglog(Nt_list, err_time(1)*(Nt_list/Nt_list(1)).^(-1), 'k--', 'LineWidth', 1.5);
grid on;
xlabel('N_t');
ylabel('L^2 error at T');
title('Temporal convergence of HMVO-MFC');
legend('Numerical error','Reference slope 1','Location','southwest');
set(gca,'FontSize',12);

figure('Color','w');
loglog(Nx_list, err_space, 'bs-', 'LineWidth', 2, 'MarkerSize', 8); hold on;
loglog(Nx_list, err_space(1)*(Nx_list/Nx_list(1)).^(-2), 'k--', 'LineWidth', 1.5);
grid on;
xlabel('N_x');
ylabel('L^2 error at T');
title('Spatial convergence of HMVO-MFC');
legend('Numerical error','Reference slope 2','Location','southwest');
set(gca,'FontSize',12);

%% Plot reference solution
figure('Color','w');
imagesc(ref_time.t, ref_time.x, ref_time.rho);
set(gca,'YDir','normal');
xlabel('t');
ylabel('x');
title('Reference concentration \rho(x,t)');
colorbar;
set(gca,'FontSize',12);

figure('Color','w');
imagesc(ref_time.t, ref_time.x, ref_time.v);
set(gca,'YDir','normal');
xlabel('t');
ylabel('x');
title('Reference optimal velocity v(x,t)');
colorbar;
set(gca,'FontSize',12);

figure('Color','w');
plot(ref_time.x, ref_time.rhoT, 'r-', 'LineWidth', 2);
xlabel('x');
ylabel('\rho_T(x)');
title('Reference terminal concentration');
grid on;
set(gca,'FontSize',12);

fprintf('\nExample 1 finished.\n');

%% =============================================================
% Local solver
% =============================================================
function sol = run_mfc_1d(Nx, Nt, T, K, kappa, sigma, rhobar, ...
                          alphaMode, maxPicard, tolPicard, relax)

    L  = 1.0;
    dx = L/Nx;
    dt = T/Nt;

    x = linspace(0,L,Nx+1)';
    t = linspace(0,T,Nt+1);
    N = Nx+1;

    rho0 = zeros(N,1);

    psi_s = smooth_indicator(x, 0.0, 0.1, sigma);
    psi_w = smooth_indicator(x, 0.9, 1.0, sigma);

    % Scale the smooth indicators to avoid overly large source/sink
    psi_s = 0.5 * psi_s;
    psi_w = 0.5 * psi_w;

    source = rhobar * psi_s;
    sink   = psi_w;
    dfdrho = -sink;

    [D1,D2] = build_neumann_ops(N,dx);

    W = precompute_weights(x,t,T,alphaMode);

    rho_old = repmat(rho0,1,Nt+1);
    phi     = zeros(N,Nt+1);

    for iter = 1:maxPicard

        phi_old = phi;

        % Step 1: solve backward adjoint using previous rho
        phi = solve_adjoint_reverse(rho_old, phi_old, D1, D2, W, ...
                                    K, kappa, dt, sink, dfdrho, relax);

        % Step 2: solve forward density using new phi
        rho = solve_forward_density(rho0, phi, D1, D2, W, ...
                                    K, kappa, dt, source, sink);

        err = norm(rho(:)-rho_old(:))/(norm(rho_old(:))+1e-14);

        rho_old = relax*rho + (1-relax)*rho_old;

        if err < tolPicard
            break;
        end
    end

    rho = rho_old;

    v = zeros(N,Nt+1);
    for n = 1:Nt+1
        v(:,n) = -D1*phi(:,n);
        v(1,n) = 0;
        v(end,n) = 0;
    end

    sol.x = x;
    sol.t = t;
    sol.rho = rho;
    sol.phi = phi;
    sol.v = v;
    sol.rhoT = rho(:,end);
end

function rho = solve_forward_density(rho0, phi, D1, D2, W, ...
                                     K, kappa, dt, source, sink)

    [N,Nt1] = size(phi);
    Nt = Nt1-1;

    rho = zeros(N,Nt1);
    rho(:,1) = rho0;

    I = speye(N);

    for n = 1:Nt

        idx = n+1;

        [cdiag,hist] = frac_current_history(W,rho,n,dt);

        Cnow = spdiags(cdiag,0,N,N);

        phix = D1*phi(:,idx);
        phix(1) = 0;
        phix(end) = 0;

        Adv = -D1*spdiags(phix,0,N,N);

        % rho_t + kappa D rho - K rho_xx - (rho phi_x)_x = source - sink*rho
        A = (1/dt)*I + kappa*Cnow - K*D2 + Adv + spdiags(sink,0,N,N);

        rhs = rho(:,idx-1)/dt - kappa*hist + source;

        rho_new = A\rhs;
        rho_new = max(rho_new,0);

        rho(:,idx) = rho_new;
    end
end

function phi = solve_adjoint_reverse(rho, phi_old, D1, D2, W, ...
                                     K, kappa, dt, sink, dfdrho, relax)

    [N,Nt1] = size(rho);
    Nt = Nt1-1;
    I = speye(N);

    psi = zeros(N,Nt1);

    % Terminal condition phi(T) = rho_T * psi_w
    psi(:,1) = sink .* rho(:,end);

    for m = 1:Nt

        idx = m+1;

        orig_idx = Nt+2-idx;
        orig_idx = max(min(orig_idx,Nt1),1);

        [cdiag,hist] = frac_current_history(W,psi,m,dt);
        Cnow = spdiags(cdiag,0,N,N);

        phix_old = D1*phi_old(:,orig_idx);
        phix_old(1) = 0;
        phix_old(end) = 0;

        H = 0.5*phix_old.^2;

        % Reverse-time stable prototype:
        % psi_tau + kappa D psi - K psi_xx - dfdrho*psi = -H
        A = (1/dt)*I + kappa*Cnow - K*D2 + spdiags(-dfdrho,0,N,N);

        rhs = psi(:,idx-1)/dt - kappa*hist - H;

        psi_new = A\rhs;
        psi_new = psi_new - mean(psi_new);

        psi(:,idx) = relax*psi_new + (1-relax)*psi(:,idx-1);
    end

    phi = zeros(N,Nt1);
    for j = 1:Nt1
        phi(:,j) = psi(:,Nt+2-j);
    end
end

function [cdiag,hist] = frac_current_history(W,u,n,dt)

    [N,~,~] = size(W);
    idx = n+1;

    cdiag = zeros(N,1);
    hist  = zeros(N,1);

    for i = 1:N
        a_nn = W(i,idx,idx);
        cdiag(i) = a_nn/dt;

        h = -a_nn*u(i,idx-1)/dt;

        if n >= 2
            for k = 1:n-1
                a_nk = W(i,idx,k+1);
                h = h + a_nk*(u(i,k+1)-u(i,k))/dt;
            end
        end

        hist(i) = h;
    end
end

function W = precompute_weights(x,t,T,alphaMode)

    N  = length(x);
    Nt = length(t)-1;

    W = zeros(N,Nt+1,Nt+1);

    for i = 1:N
        xi = x(i);

        for n = 1:Nt
            tn = t(n+1);

            for k = 1:n
                tk0 = t(k);
                tk1 = t(k+1);
                tm  = 0.5*(tk0+tk1);

                switch alphaMode
                    case 'hidden'
                        alpha = 0.35 + 0.35*(1-exp(-tm/T))*(0.5+0.5*cos(2*pi*xi));
                    case 'constant'
                        alpha = 0.50;
                    otherwise
                        alpha = 0.50;
                end

                alpha = min(max(alpha,0.10),0.90);

                W(i,n+1,k+1) = ((tn-tk0)^(1-alpha) - (tn-tk1)^(1-alpha)) ...
                                / gamma(2-alpha);
            end
        end
    end
end

function psi = smooth_indicator(x,z1,z2,sigma)
    psi = erf((x-z1)/sigma) - erf((x-z2)/sigma);
end

function [D1,D2] = build_neumann_ops(N,dx)

    D1 = sparse(N,N);

    for i = 2:N-1
        D1(i,i+1) =  1/(2*dx);
        D1(i,i-1) = -1/(2*dx);
    end

    D1(1,1) = -1/dx;
    D1(1,2) =  1/dx;
    D1(N,N-1) = -1/dx;
    D1(N,N)   =  1/dx;

    D2 = sparse(N,N);

    for i = 2:N-1
        D2(i,i-1) =  1/dx^2;
        D2(i,i)   = -2/dx^2;
        D2(i,i+1) =  1/dx^2;
    end

    D2(1,1) = -2/dx^2;
    D2(1,2) =  2/dx^2;

    D2(N,N-1) =  2/dx^2;
    D2(N,N)   = -2/dx^2;
end
