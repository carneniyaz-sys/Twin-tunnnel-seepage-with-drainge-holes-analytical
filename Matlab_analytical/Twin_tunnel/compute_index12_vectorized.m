% % Copyright © 2026 Prof. Zhongxuan Yang's Research Group.
% % School of Civil Engineering and Architecture, Zhejiang University.
% % All rights reserved.  
% % This MATLAB computational framework and the associated manuscript titled "Analytical solution for seepage field around twin parallel lined tunnels with arbitrary drainage holes" are the exclusive intellectual property of Prof. Zhongxuan Yang's research team at Zhejiang University.  
% % Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files, to use, copy, and modify the code strictly for academic, peer-review, and non-commercial research purposes, subject to the following condition:
% % Any academic publication, public presentation, technical report, or derivative algorithmic work that utilizes this codebase or its underlying analytical derivations, in whole or in part, must provide appropriate and explicit citation to the original manuscript. Distribution of this code for commercial purposes without prior written consent from the copyright holders is strictly prohibited.

function [INDEX12, center_N_other, center_other] = ...
    compute_index12_vectorized(WIx1, WIy1, WJx1, WJy1, ...
                                WIx2, WIy2, WJx2, WJy2, ...
                                N1, N2, h1, h2, r1, l, a2, ...
                                keci2, yitaI2, yitaJ2, cita1, cita2, D2, r2)
% Vectorized calculation of mapped indices for twin tunnel mesh points - Fixed global Y-coordinate translation mapping bug

    [N_yita, N_keci, ~] = size(WIx1);
    ln_a2 = log(a2);

    %% ========== Step 1: Extract and flatten physical coordinates of all mesh points in Tunnel 2 ==========
    all_x2 = [];  all_y2 = [];
    for nn = 1:N2+1
        temp_x = WIx2(:,:,nn);  temp_y = WIy2(:,:,nn);
        all_x2 = [all_x2; temp_x(:)]; all_y2 = [all_y2; temp_y(:)];
    end
    for nn = 1:N2
        temp_x = WJx2(:,:,nn);  temp_y = WJy2(:,:,nn);
        all_x2 = [all_x2; temp_x(:)]; all_y2 = [all_y2; temp_y(:)];
    end

    %% ========== Step 2: Calculate the mapping from each point in Tunnel 1 to Tunnel 2 ==========
    total_regions1 = 2*N1 + 1;
    INDEX12 = zeros(total_regions1, N_yita, N_keci, 3);

    for nn1 = 1:total_regions1
        if mod(nn1, 2) == 1
            region_num = (nn1 + 1) / 2;
            x1_flat = reshape(WIx1(:,:,region_num), [], 1);
            y1_flat = reshape(WIy1(:,:,region_num), [], 1);
        else
            region_num = nn1 / 2;
            x1_flat = reshape(WJx1(:,:,region_num), [], 1);
            y1_flat = reshape(WJy1(:,:,region_num), [], 1);
        end

        % [Core Fix]: WIy1 and WJy1 are essentially global Y-coordinates.
        % The complex plane input Z for Tunnel 2 must be relative X + i * global Y
        x2_local = x1_flat - l;    
        y2_local = y1_flat;  % Before fix, erroneously added h2, causing surface limit bounds to be exceeded
        
        A2 = h2 * (1 - a2^2) / (1 + a2^2);
        z_complex = x2_local + 1i * y2_local;
        w_complex = (z_complex + 1i*A2) ./ (z_complex - 1i*A2);
        zeta = log(w_complex);

        xi_mapped  = real(zeta);   
        eta_mapped = mod(imag(zeta), 2*pi);   

        xi_idx = round((xi_mapped - ln_a2) / (0 - ln_a2) * (N_keci - 1)) + 1;
        xi_idx = max(1, min(N_keci, xi_idx));  

        best_nn2  = zeros(length(x1_flat), 1);
        best_eta_idx = zeros(length(x1_flat), 1);

        u2 = zeros(1, N2); v2 = zeros(1, N2);
        for ii = 1:N2
            u2(ii) = imag(log((r2*cos(cita2(ii)-D2(ii)/(2*r2)) + (-h2+r2*sin(cita2(ii)-D2(ii)/(2*r2))+A2)*1i) ./ ...
                              (r2*cos(cita2(ii)-D2(ii)/(2*r2)) + (-h2+r2*sin(cita2(ii)-D2(ii)/(2*r2))-A2)*1i)));
            v2(ii) = imag(log((r2*cos(cita2(ii)+D2(ii)/(2*r2)) + (-h2+r2*sin(cita2(ii)+D2(ii)/(2*r2))+A2)*1i) ./ ...
                              (r2*cos(cita2(ii)+D2(ii)/(2*r2)) + (-h2+r2*sin(cita2(ii)+D2(ii)/(2*r2))-A2)*1i)));
            if u2(ii) < 0; u2(ii) = u2(ii) + 2*pi; end
            if v2(ii) < 0; v2(ii) = v2(ii) + 2*pi; end
        end

        boundaries = [0];
        for ii = 1:N2
            boundaries = [boundaries, u2(ii), v2(ii)];
        end
        boundaries = [boundaries, 2*pi];

        for pp = 1:length(eta_mapped)
            eta_val = eta_mapped(pp);
            region_found = false;
            for seg = 1:(2*N2+1)  
                lo = boundaries(seg); 
                hi = boundaries(seg+1);
                if eta_val >= lo && eta_val <= hi
                    if mod(seg, 2) == 1  
                        I_num = (seg + 1) / 2;
                        if I_num <= N2 + 1
                            [~, best_idx] = min(abs(yitaI2(:, I_num) - eta_val));
                            best_nn2(pp) = seg;  
                            best_eta_idx(pp) = best_idx;
                            region_found = true;
                        end
                    else  
                        J_num = seg / 2;
                        if J_num <= N2
                            [~, best_idx] = min(abs(yitaJ2(:, J_num) - eta_val));
                            best_nn2(pp) = seg;  
                            best_eta_idx(pp) = best_idx;
                            region_found = true;
                        end
                    end
                    break;
                end
            end
            if ~region_found
                best_nn2(pp) = 1; best_eta_idx(pp) = 1;
            end
        end

        idx = 1;
        for ii = 1:N_yita
            for jj = 1:N_keci
                INDEX12(nn1, ii, jj, 1) = best_nn2(idx);
                INDEX12(nn1, ii, jj, 2) = best_eta_idx(idx);
                INDEX12(nn1, ii, jj, 3) = xi_idx(idx);
                idx = idx + 1;
            end
        end
    end

    %% ========== Step 3: Calculate the center index of the drainage holes ==========
    center_other = zeros(N2, 3);
    for nn2 = 1:N2
        x_hole = l + r2*cos(cita2(nn2));
        y_hole = -h2 + r2*sin(cita2(nn2));

        min_dist = inf;
        for nn1 = 1:total_regions1
            if mod(nn1, 2) == 1
                reg = (nn1 + 1) / 2;
                dist2 = (WIx1(:,:,reg) - x_hole).^2 + (WIy1(:,:,reg) - y_hole).^2;
            else
                reg = nn1 / 2;
                dist2 = (WJx1(:,:,reg) - x_hole).^2 + (WJy1(:,:,reg) - y_hole).^2;
            end
            [min_d, lin_idx] = min(dist2(:));
            if min_d < min_dist
                min_dist = min_d;
                [best_ii, best_jj] = ind2sub([N_yita, N_keci], lin_idx);
                center_other(nn2, :) = [nn1, best_ii, best_jj];
            end
        end
    end

    center_N_other = zeros(N1, 3);
    for nn1_h = 1:N1
        x_hole = r1*cos(cita1(nn1_h));
        y_hole = -h1 + r1*sin(cita1(nn1_h));

        min_dist = inf;
        for nn2 = 1:(2*N2 + 1)
            if mod(nn2, 2) == 1
                reg = (nn2 + 1) / 2;
                % [Core Fix]: WIx2 is already relative X, no need to subtract l. WIy2 is the global Y
                dist2 = (WIx2(:,:,reg) - (x_hole - l)).^2 + (WIy2(:,:,reg) - y_hole).^2;
            else
                reg = nn2 / 2;
                dist2 = (WJx2(:,:,reg) - (x_hole - l)).^2 + (WJy2(:,:,reg) - y_hole).^2;
            end
            [min_d, lin_idx] = min(dist2(:));
            if min_d < min_dist
                min_dist = min_d;
                [best_ii, best_jj] = ind2sub([N_yita, N_keci], lin_idx);
                center_N_other(nn1_h, :) = [nn2, best_ii, best_jj];
            end
        end
    end
end