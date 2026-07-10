% % Copyright © 2026 Prof. Zhongxuan Yang's Research Group.
% % School of Civil Engineering and Architecture, Zhejiang University.
% % All rights reserved.  
% % This MATLAB computational framework and the associated manuscript titled "Analytical solution for seepage field around twin parallel lined tunnels with arbitrary drainage holes" are the exclusive intellectual property of Prof. Zhongxuan Yang's research team at Zhejiang University.  
% % Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files, to use, copy, and modify the code strictly for academic, peer-review, and non-commercial research purposes, subject to the following condition:
% % Any academic publication, public presentation, technical report, or derivative algorithmic work that utilizes this codebase or its underlying analytical derivations, in whole or in part, must provide appropriate and explicit citation to the original manuscript. Distribution of this code for commercial purposes without prior written consent from the copyright holders is strictly prohibited.

function plot_contours(WIx1, WIy1, WJx1, WJy1, ...
                        HHI, HHJ, vI_x, vI_y, vJ_x, vJ_y, ...
                        r1, h1, r2, h2, l, N1, N_yita, config)
% PLOT_CONTOURS Contour plotting of the seepage field for twin tunnels
%
%   Generates Fig. 5(a) Total head contours + Fig. 5(b) Water pressure contours
%   And Fig. 5(e)-(f) Velocity component contours
%
%   Input parameters:
%     WIx1,WIy1,WJx1,WJy1 - Physical coordinates of Tunnel 1 mesh
%     HHI,HHJ             - Merged global total head field
%     vI_x,vI_y,vJ_x,vJ_y - Merged global velocity field
%     r1,h1,r2,h2,l       - Geometrical parameters
%     N1,N_yita           - Mesh parameters
%     config              - Parameter configuration struct

    linewidth_line = config.linewidth_line;
    linewidth_gca  = config.linewidth_gca;
    fontsize_gca   = config.fontsize_gca;
    fontsize_label = config.fontsize_label;

    % Tunnel outline
    cita = linspace(0, 2*pi, 3600);
    xxx1 = r1 .* cos(cita);
    yyy1 = -h1 + r1 .* sin(cita);
    xxx2 = l + r2 .* cos(cita);
    yyy2 = -h2 + r2 .* sin(cita);

    %% ====== Fig. 5(a): Global Total Head Contours ======
    figure('Name', 'Fig.5(a) Total Head H', 'Position', [100, 100, 800, 600]);
    hold on;
    % Dummy lines for legend (offset placeholder technique)
    plot(1, -1, 'r', 'LineWidth', linewidth_line + 0.5);

    % Impermeable region I
    for nn = 1:N1
        contourf(WIx1(:,:,nn), WIy1(:,:,nn), HHI(:,:,nn), ...
            'LineWidth', linewidth_line, 'LevelStep', 5);
        hold on;
    end
    % Drainage region J
    for nn = 1:N1
        contourf(WJx1(:,:,nn), WJy1(:,:,nn), HHJ(:,:,nn), ...
            'LineWidth', linewidth_line, 'LevelStep', 5);
        hold on;
    end
    % Periodic impermeable region I_{N1+1}
    contourf(WIx1(1:N_yita-1,:,N1+1), WIy1(1:N_yita-1,:,N1+1), ...
             HHI(1:N_yita-1,:,N1+1), 'LineWidth', linewidth_line, 'LevelStep', 5);
    hold on;

    % Tunnel outline
    plot(xxx1, yyy1, 'k', 'LineWidth', linewidth_line + 0.5);
    plot(xxx2, yyy2, 'k', 'LineWidth', linewidth_line + 0.5);
    fill(xxx1, yyy1, 'w');
    fill(xxx2, yyy2, 'w');

    colorbar;
    axis equal;
    xlim([-35, 60]);
    ylim([-75, 15]);
    set(gca, 'XTick', [-25 -10 0 10 25 40]);
    set(gca, 'YTick', [-75 -50 -25 0]);
    set(gca, 'LineWidth', linewidth_gca, 'FontSize', fontsize_gca);
    xlabel('\fontname{Times New Roman}\itx\rm (m)', 'FontSize', fontsize_label);
    ylabel('\fontname{Times New Roman}\ity\rm (m)', 'FontSize', fontsize_label);
    title('Fig.5(a) Total Head H (m)', 'FontSize', 14);
    hh = legend('\fontname{Times New Roman}This analytical solution');
    set(hh, 'fontsize', config.fontsize_legend, 'Box', 'off');
    hold off;

    %% ====== Fig. 5(b): Water Pressure Contours ======
    % p = \gamma_w * (H - z) - \gamma_w * v^2/(2g) \approx \gamma_w * (H - z)
    % Where z is the elevation (y-coordinate), and H is the total head
    figure('Name', 'Fig.5(b) Water Pressure p', 'Position', [200, 200, 800, 600]);
    hold on;
    plot(1, -1, 'r', 'LineWidth', linewidth_line + 0.5);

    gamma_w = config.gamma_w;

    for nn = 1:N1
        pI = gamma_w * (HHI(:,:,nn) - WIy1(:,:,nn)) / 1e4;  % Convert to kPa (divide by 1e4)
        contourf(WIx1(:,:,nn), WIy1(:,:,nn), pI, ...
            'LineWidth', linewidth_line, 'LevelStep', 20);
        hold on;
    end
    for nn = 1:N1
        pJ = gamma_w * (HHJ(:,:,nn) - WJy1(:,:,nn)) / 1e4;
        contourf(WJx1(:,:,nn), WJy1(:,:,nn), pJ, ...
            'LineWidth', linewidth_line, 'LevelStep', 20);
        hold on;
    end
    pI_last = gamma_w * (HHI(1:N_yita-1,:,N1+1) - WIy1(1:N_yita-1,:,N1+1)) / 1e4;
    contourf(WIx1(1:N_yita-1,:,N1+1), WIy1(1:N_yita-1,:,N1+1), pI_last, ...
        'LineWidth', linewidth_line, 'LevelStep', 20);
    hold on;

    plot(xxx1, yyy1, 'k', 'LineWidth', linewidth_line + 0.5);
    plot(xxx2, yyy2, 'k', 'LineWidth', linewidth_line + 0.5);
    fill(xxx1, yyy1, 'w');
    fill(xxx2, yyy2, 'w');

    colorbar;
    axis equal;
    xlim([-35, 60]);
    ylim([-75, 15]);
    set(gca, 'XTick', [-25 -10 0 10 25 40]);
    set(gca, 'YTick', [-75 -50 -25 0]);
    set(gca, 'LineWidth', linewidth_gca, 'FontSize', fontsize_gca);
    xlabel('\fontname{Times New Roman}\itx\rm (m)', 'FontSize', fontsize_label);
    ylabel('\fontname{Times New Roman}\ity\rm (m)', 'FontSize', fontsize_label);
    title('Fig.5(b) Water Pressure p (kPa)', 'FontSize', 14);
    hh = legend('\fontname{Times New Roman}This analytical solution');
    set(hh, 'fontsize', config.fontsize_legend, 'Box', 'off');
    hold off;

    %% ====== Fig. 5(e): Horizontal Velocity Component vx Contours ======
    figure('Name', 'Fig.5(e) Velocity vx', 'Position', [300, 300, 800, 600]);
    hold on;

    for nn = 1:N1
        contourf(WIx1(:,:,nn), WIy1(:,:,nn), -vI_x(:,:,nn), ...
            'LineWidth', linewidth_line, 'LevelList', [-10 -4 -2 -1 -0.6 -0.4 -0.2 0 0.2 0.4 0.6 1 2 10]);
        hold on;
    end
    for nn = 1:N1
        contourf(WJx1(:,:,nn), WJy1(:,:,nn), -vJ_x(:,:,nn), ...
            'LineWidth', linewidth_line, 'LevelList', [-10 -4 -2 -1 -0.6 -0.4 -0.2 0 0.2 0.4 0.6 1 2 10]);
        hold on;
    end
    contourf(WIx1(1:N_yita-1,:,N1+1), WIy1(1:N_yita-1,:,N1+1), -vI_x(1:N_yita-1,:,N1+1), ...
        'LineWidth', linewidth_line, 'LevelList', [-10 -4 -2 -1 -0.6 -0.4 -0.2 0 0.2 0.4 0.6 1 2 10]);
    hold on;

    plot(xxx1, yyy1, 'k', 'LineWidth', linewidth_line + 0.5);
    plot(xxx2, yyy2, 'k', 'LineWidth', linewidth_line + 0.5);
    fill(xxx1, yyy1, 'w');
    fill(xxx2, yyy2, 'w');

    colorbar;
    axis equal;
    xlim([-35, 60]);
    ylim([-75, 15]);
    set(gca, 'XTick', [-25 -10 0 10 25 40]);
    set(gca, 'YTick', [-75 -50 -25 0]);
    set(gca, 'LineWidth', linewidth_gca, 'FontSize', fontsize_gca);
    xlabel('\fontname{Times New Roman}\itx\rm (m)', 'FontSize', fontsize_label);
    ylabel('\fontname{Times New Roman}\ity\rm (m)', 'FontSize', fontsize_label);
    title('Fig.5(e) Velocity Component v_x', 'FontSize', 14);
    hold off;

    %% ====== Fig. 5(f): Vertical Velocity Component vy Contours ======
    figure('Name', 'Fig.5(f) Velocity vy', 'Position', [400, 400, 800, 600]);
    hold on;

    for nn = 1:N1
        contourf(WIx1(:,:,nn), WIy1(:,:,nn), -vI_y(:,:,nn), ...
            'LineWidth', linewidth_line, 'LevelList', [-10 -2 -1 -0.6 -0.2 0 0.2 0.6 1 2 10]);
        hold on;
    end
    for nn = 1:N1
        contourf(WJx1(:,:,nn), WJy1(:,:,nn), -vJ_y(:,:,nn), ...
            'LineWidth', linewidth_line, 'LevelList', [-10 -2 -1 -0.6 -0.2 0 0.2 0.6 1 2 10]);
        hold on;
    end
    contourf(WIx1(1:N_yita-1,:,N1+1), WIy1(1:N_yita-1,:,N1+1), -vI_y(1:N_yita-1,:,N1+1), ...
        'LineWidth', linewidth_line, 'LevelList', [-10 -2 -1 -0.6 -0.2 0 0.2 0.6 1 2 10]);
    hold on;

    plot(xxx1, yyy1, 'k', 'LineWidth', linewidth_line + 0.5);
    plot(xxx2, yyy2, 'k', 'LineWidth', linewidth_line + 0.5);
    fill(xxx1, yyy1, 'w');
    fill(xxx2, yyy2, 'w');

    colorbar;
    axis equal;
    xlim([-35, 60]);
    ylim([-75, 15]);
    set(gca, 'XTick', [-25 -10 0 10 25 40]);
    set(gca, 'YTick', [-75 -50 -25 0]);
    set(gca, 'LineWidth', linewidth_gca, 'FontSize', fontsize_gca);
    xlabel('\fontname{Times New Roman}\itx\rm (m)', 'FontSize', fontsize_label);
    ylabel('\fontname{Times New Roman}\ity\rm (m)', 'FontSize', fontsize_label);
    title('Fig.5(f) Velocity Component v_y', 'FontSize', 14);
    hold off;

    %% ====== Total Flow Velocity Modulus Contours ======
    figure('Name', 'Total Flow Velocity |v|', 'Position', [500, 500, 800, 600]);
    hold on;

    for nn = 1:N1
        vI_mag = sqrt(vI_x(:,:,nn).^2 + vI_y(:,:,nn).^2);
        contourf(WIx1(:,:,nn), WIy1(:,:,nn), vI_mag, ...
            'LineWidth', linewidth_line, 'LevelList', [0 0.5 1 2 4 6 9 15]);
        hold on;
    end
    for nn = 1:N1
        vJ_mag = sqrt(vJ_x(:,:,nn).^2 + vJ_y(:,:,nn).^2);
        contourf(WJx1(:,:,nn), WJy1(:,:,nn), vJ_mag, ...
            'LineWidth', linewidth_line, 'LevelList', [0 0.5 1 2 4 6 9 15]);
        hold on;
    end
    vI_mag_last = sqrt(vI_x(1:N_yita-1,:,N1+1).^2 + vI_y(1:N_yita-1,:,N1+1).^2);
    contourf(WIx1(1:N_yita-1,:,N1+1), WIy1(1:N_yita-1,:,N1+1), vI_mag_last, ...
        'LineWidth', linewidth_line, 'LevelList', [0 0.5 1 2 4 6 9 15]);
    hold on;

    plot(xxx1, yyy1, 'k', 'LineWidth', linewidth_line + 0.5);
    plot(xxx2, yyy2, 'k', 'LineWidth', linewidth_line + 0.5);
    fill(xxx1, yyy1, 'w');
    fill(xxx2, yyy2, 'w');

    colorbar;
    axis equal;
    xlim([-35, 60]);
    ylim([-75, 15]);
    set(gca, 'XTick', [-25 -10 0 10 25 40]);
    set(gca, 'YTick', [-75 -50 -25 0]);
    set(gca, 'LineWidth', linewidth_gca, 'FontSize', fontsize_gca);
    xlabel('\fontname{Times New Roman}\itx\rm (m)', 'FontSize', fontsize_label);
    ylabel('\fontname{Times New Roman}\ity\rm (m)', 'FontSize', fontsize_label);
    title('Total Flow Velocity |v|', 'FontSize', 14);
    hold off;
end