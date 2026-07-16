%% single_tunnel_main.m
%% MATLAB analytical single-tunnel seepage solver — Tunnel 2 (Table 1)
%% Conformal mapping + Fourier series, zero external coupling
%% Generates total head H (m) and pore pressure p (kPa) contour plots
%% -------------------------------------------------------------------------

clc; clear; close all;
fprintf('=== MATLAB Single-Tunnel Analytical Solver — Tunnel 2 (r=2.9 m, H=36.8 m) ===\n');

%% ===================== Geometry and hydraulic parameters (Tunnel 2, Table 1) =====================
r = 2.9;                        % Tunnel outer radius (m)
h = 36.8;                       % Central burial depth (m)
N = 1;                          % Number of drainage holes
D = [0.5];                      % Arc-length width of each drainage hole (m)
beta = [90] ./ 180 .* pi;       % Central angle of drainage holes (rad)
[beta, sort_idx] = sort(beta); D = D(sort_idx);
hn = -h + r .* sin(beta);       % Total head at drainage-hole centres (H=y, zero pore pressure)

H1 = 27;                       % Reference total head (equal to surface head)
gamma_w = 1.0e4;                % Unit weight of water (N/m^3)
k_s = 1e-6;

%% ===================== Conformal mapping parameters =====================
N_keci = 80;                   % Radial (xi) discretisation points
N_yita = 90;                   % Circumferential (eta) discretisation points
N0 = 50;                       % Fourier-series truncation order

a = h/r - sqrt((h/r)^2 - 1);
A = h * (1 - a^2) / (1 + a^2);

for ii = 1:N
    u(ii) = imag(log((r*cos(beta(ii)-D(ii)/(2*r)) + (-h+r*sin(beta(ii)-D(ii)/(2*r))+A)*1i) ./ ...
                     (r*cos(beta(ii)-D(ii)/(2*r)) + (-h+r*sin(beta(ii)-D(ii)/(2*r))-A)*1i)));
    v(ii) = imag(log((r*cos(beta(ii)+D(ii)/(2*r)) + (-h+r*sin(beta(ii)+D(ii)/(2*r))+A)*1i) ./ ...
                     (r*cos(beta(ii)+D(ii)/(2*r)) + (-h+r*sin(beta(ii)+D(ii)/(2*r))-A)*1i)));
    if u(ii) < 0; u(ii) = u(ii) + 2*pi; end
    if v(ii) < 0; v(ii) = v(ii) + 2*pi; end
end

boundaries = [0];
for ii = 1:N
    boundaries = [boundaries, u(ii), v(ii)];
end
boundaries = [boundaries, 2*pi];

keci = linspace(log(a), -1e-4, N_keci);
for nn = 1:N
    if nn == 1
        tempI = linspace(0, u(nn), N_yita);
        tempJ = linspace(u(nn), v(nn), N_yita);
    else
        tempI = linspace(v(nn-1), u(nn), N_yita);
        tempJ = linspace(u(nn), v(nn), N_yita);
    end
    for ii = 1:N_yita
        yitaI(ii, nn) = tempI(ii);
        yitaJ(ii, nn) = tempJ(ii);
    end
end
yitaI(:, N+1) = linspace(v(end), 2*pi - 1e-4, N_yita);

%% ===================== Generate conformal mesh =====================
KeciI = zeros(N_yita, N_keci, N+1); YitaI = zeros(N_yita, N_keci, N+1);
KeciJ = zeros(N_yita, N_keci, N);   YitaJ = zeros(N_yita, N_keci, N);
WIx = zeros(N_yita, N_keci, N+1);   WIy = zeros(N_yita, N_keci, N+1);
WJx = zeros(N_yita, N_keci, N);     WJy = zeros(N_yita, N_keci, N);

for nn = 1:N
    [KeciI(:,:,nn), YitaI(:,:,nn)] = meshgrid(keci, yitaI(:, nn));
    [KeciJ(:,:,nn), YitaJ(:,:,nn)] = meshgrid(keci, yitaJ(:, nn));
    wI = -1i*A .* (1+exp(KeciI(:,:,nn)+YitaI(:,:,nn)*1i)) ./ (1-exp(KeciI(:,:,nn)+YitaI(:,:,nn)*1i));
    wJ = -1i*A .* (1+exp(KeciJ(:,:,nn)+YitaJ(:,:,nn)*1i)) ./ (1-exp(KeciJ(:,:,nn)+YitaJ(:,:,nn)*1i));
    WIx(:,:,nn) = real(wI); WIy(:,:,nn) = imag(wI);
    WJx(:,:,nn) = real(wJ); WJy(:,:,nn) = imag(wJ);
end
[KeciI(:,:,N+1), YitaI(:,:,N+1)] = meshgrid(keci, yitaI(:, N+1));
wI_last = -1i*A .* (1+exp(KeciI(:,:,N+1)+YitaI(:,:,N+1)*1i)) ./ (1-exp(KeciI(:,:,N+1)+YitaI(:,:,N+1)*1i));
WIx(:,:,N+1) = real(wI_last); WIy(:,:,N+1) = imag(wI_last);

%% ===================== Call single-tunnel Fourier solver (zero coupling, no Schwartz) =====================
fprintf('Solving single-tunnel seepage field via Fourier-series method (N0=%d)...\n', N0);
tic;

% For a pure single-tunnel problem: no coupling from a second tunnel
% -> hw_delta=0, N_other=0, center_other=[], F_grad=zeros(1,N+1)
[HH_hole, HHI, HHJ, vI_x, vI_y, vJ_x, vJ_y, QQ_chenqi] = ...
    single_tunnel_solver(h, r, N, D, beta, hn, H1, N0, N_keci, N_yita, 0, [], zeros(1, N+1));

fprintf('  Single-tunnel solve completed. Elapsed: %.2f s\n', toc);

%% ===================== Stitch mesh partitions into global field =====================
X_full = []; Y_full = []; H_full = [];
for nn = 1:N
    X_full = [X_full; WIx(1:end-1, :, nn)];
    Y_full = [Y_full; WIy(1:end-1, :, nn)];
    H_full = [H_full; HHI(1:end-1, :, nn)];

    X_full = [X_full; WJx(1:end-1, :, nn)];
    Y_full = [Y_full; WJy(1:end-1, :, nn)];
    H_full = [H_full; HHJ(1:end-1, :, nn)];
end
X_full = [X_full; WIx(:, :, N+1)];
Y_full = [Y_full; WIy(:, :, N+1)];
H_full = [H_full; HHI(:, :, N+1)];

% Close the loop around 2*pi
X_full = [X_full; X_full(1, :)];
Y_full = [Y_full; Y_full(1, :)];
H_full = [H_full; H_full(1, :)];

Y_disp = Y_full + h;                    % Shift: ground surface at y_disp = h (36.8 m)
P_full = gamma_w .* (H_full - Y_full) ./ 1e3;  % Pore pressure (kPa)

%% ===================== Project to uniform Cartesian grid + Gaussian smooth =====================
step_eta = 2; step_xi = 2;
idx_eta = unique([1:step_eta:size(X_full,1), size(X_full,1)]);
idx_xi  = unique([1:step_xi:size(X_full,2), size(X_full,2)]);

X_raw = X_full(idx_eta, idx_xi);
Y_raw = Y_disp(idx_eta, idx_xi);
H_raw = H_full(idx_eta, idx_xi);
P_raw = P_full(idx_eta, idx_xi);

valid_mask = ~isnan(X_raw(:)) & ~isnan(Y_raw(:)) & ~isnan(H_raw(:));
x_valid = X_raw(valid_mask);
y_valid = Y_raw(valid_mask);
h_valid = H_raw(valid_mask);
p_valid = P_raw(valid_mask);

% Uniform Cartesian grid
x_min = -30; x_max = 55;
y_min = h - 60; y_max = h + 20;
x_vec = linspace(x_min, x_max, 1000);
y_vec = linspace(y_min, y_max, 1000);
[X_plot, Y_plot] = meshgrid(x_vec, y_vec);

F_H = scatteredInterpolant(x_valid, y_valid, h_valid, 'linear', 'nearest');
H_grid = F_H(X_plot, Y_plot);

F_P = scatteredInterpolant(x_valid, y_valid, p_valid, 'linear', 'nearest');
P_grid = F_P(X_plot, Y_plot);

% 2-D Gaussian convolution smoothing
sigma = 8;
sz = 2*ceil(3*sigma) + 1;
[Xg, Yg] = meshgrid(-sz/2:sz/2, -sz/2:sz/2);
Hg = exp(-(Xg.^2 + Yg.^2) / (2*sigma^2));
Hg = Hg / sum(Hg(:));

H_smooth = conv2(H_grid, Hg, 'same');
P_smooth = conv2(P_grid, Hg, 'same');

% Mask: ground surface and tunnel interior
y_surface_max = max(y_valid(:));
dist_T = sqrt((X_plot - 0).^2 + (Y_plot - 0).^2);
mask_surface = (Y_plot > y_surface_max | dist_T < r*0.98);
H_smooth(mask_surface) = NaN;
P_smooth(mask_surface) = NaN;

%% ===================== Plotting parameters =====================
linewidth_line = 1.5; linewidth_gca = 0.7;
fontsize_gca = 15; fontsize_label = 15; fontsize_legend = 12;

cita_circle = linspace(0, 2*pi, 3600);
xxx = r .* cos(cita_circle);
yyy = -h + r .* sin(cita_circle);

%% ===================== Figure 1: Total Head  H (m) =====================
figure('Name', 'Single Tunnel — Total Head H', 'Position', [100, 100, 800, 600]);
plot(1, -1, 'r', 'LineWidth', linewidth_line+0.5); hold on;

[c1, hh1] = contourf(X_plot, Y_plot, H_smooth, 'r', 'LineWidth', linewidth_line);
set(hh1, 'showText', 'on', 'levellist', [-40 -30 -20 -10 0 10 20 27 35]);
hold on;
clabel(c1, hh1, 'FontName', 'Times New Roman');

plot(xxx, yyy+h, 'k', 'LineWidth', linewidth_line+0.5); hold on;
fill(xxx, yyy+h, 'w');

set(gcf, 'unit', 'centimeters', 'position', [14, 6, 12, 10]);
xlabel('\fontname{Times New Roman}\itx\rm  (m)', 'fontsize', fontsize_label);
ylabel('\fontname{Times New Roman}\ity\rm  (m)', 'fontsize', fontsize_label);
ht = title(['\fontname{Times New Roman}\itH\rm  (m)'], 'interpreter', 'tex', 'fontsize', fontsize_label);
set(ht, 'Position', [53.5, h+12, 0]);
set(gca, 'linewidth', linewidth_gca, 'fontsize', fontsize_gca);
hhh = colorbar;
set(get(hhh, 'Title'), 'FontName', 'Times New Roman');
set(hhh, 'FontName', 'Times New Roman');
xlim([-20 50]);
ylim([h-50, h+11]);
set(gca, 'XTick', [-20 0 30 50]);
set(gca, 'YTick', [h-50, h-15, h, h+15]);
ax = gca;
ax.XAxis.FontName = 'Times New Roman';
ax.YAxis.FontName = 'Times New Roman';

hh1_leg = legend('\fontname{Times New Roman}This analytical solution');
set(hh1_leg, 'fontsize', fontsize_legend, 'LineWidth', linewidth_line, 'Box', 'off');
fprintf('  [PLOT] Fig.1 — Total head H (m) rendered.\n');

%% ===================== Figure 2: Pore Pressure  p (kPa) =====================
figure('Name', 'Single Tunnel — Pore Pressure p', 'Position', [200, 200, 800, 600]);
plot(1, -1, 'r', 'LineWidth', linewidth_line+0.5); hold on;

[c2, hh2] = contourf(X_plot, Y_plot, P_smooth, 'r', 'LineWidth', linewidth_line);
set(hh2, 'showText', 'on', 'levellist', [0 50 150 200 300 400 500 700]);
hold on;
clabel(c2, hh2, 'FontName', 'Times New Roman');

plot(xxx, yyy+h, 'k', 'LineWidth', linewidth_line+0.5);
fill(xxx, yyy+h, 'w');

set(gcf, 'unit', 'centimeters', 'position', [14, 6, 12, 10]);
xlabel('\fontname{Times New Roman}\itx\rm  (m)', 'fontsize', fontsize_label);
ylabel('\fontname{Times New Roman}\ity\rm  (m)', 'fontsize', fontsize_label);
ht2 = title(['\fontname{Times New Roman}\itp\rm  (kPa)'], 'interpreter', 'tex', 'fontsize', fontsize_label);
set(ht2, 'Position', [53.5, h+12, 0]);
set(gca, 'linewidth', linewidth_gca, 'fontsize', fontsize_gca);
hhh2 = colorbar;
set(get(hhh2, 'Title'), 'FontName', 'Times New Roman');
set(hhh2, 'FontName', 'Times New Roman');
xlim([-20 50]);
ylim([h-50, h+11]);
set(gca, 'XTick', [-20 0 30 50]);
set(gca, 'YTick', [h-50, h-15, h, h+15]);
ax2 = gca;
ax2.XAxis.FontName = 'Times New Roman';
ax2.YAxis.FontName = 'Times New Roman';

hh2_leg = legend('\fontname{Times New Roman}This analytical solution');
set(hh2_leg, 'fontsize', fontsize_legend, 'LineWidth', linewidth_line, 'Box', 'off');
fprintf('  [PLOT] Fig.2 — Pore pressure p (kPa) rendered.\n');

fprintf('\n=== Single-tunnel (Tunnel 2) analytical solution completed. ===\n');
fprintf('  Output: two MATLAB figures displayed.\n');
