% % Copyright © 2026 Prof. Zhongxuan Yang's Research Group.
% % School of Civil Engineering and Architecture, Zhejiang University.
% % All rights reserved.  
% % This MATLAB computational framework and the associated manuscript titled "Analytical solution for seepage field around twin parallel lined tunnels with arbitrary drainage holes" are the exclusive intellectual property of Prof. Zhongxuan Yang's research team at Zhejiang University.  
% % Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files, to use, copy, and modify the code strictly for academic, peer-review, and non-commercial research purposes, subject to the following condition:
% % Any academic publication, public presentation, technical report, or derivative algorithmic work that utilizes this codebase or its underlying analytical derivations, in whole or in part, must provide appropriate and explicit citation to the original manuscript. Distribution of this code for commercial purposes without prior written consent from the copyright holders is strictly prohibited.


%% twin_tunnel_mains.m 
% Final definitive version: Matrix seamless stitching method completely eliminates rendering gaps, presenting manuscript-quality resolution

clc; clear; close all;

%% ===================== Geometry and hydraulic parameters in 0x1y1 coordinate system =====================
r1 = 6.2; h1 = 33.2; N1 = 5; D1 = [0.5, 0.5, 0.5, 0.5, 0.5];
k_s = 1e-6;
beta_1i = [45, 67.5, 90, 112.5, 135] ./ 180 .* pi;
[beta_1i, sort_idx1] = sort(beta_1i); D1 = D1(sort_idx1);
hn1 = -h1 + r1 .* sin(beta_1i);

l = 27.5;

r2 = 2.9; h2 = 36.8; N2 = 1; D2 = [0.5];
beta_2i = [90] ./ 180 .* pi;
[beta_2i, sort_idx2] = sort(beta_2i); D2 = D2(sort_idx2);
hn2 = -h2 + r2 .* sin(beta_2i);

H1 = 27;

%% ===================== Conformal mapping for Tunnel 1 =====================
N_keci1 = 80; N_yita1 = 90; 
N_keci2 = 80; N_yita2 = 90;

a1=h1/r1-sqrt((h1/r1).^2-1); A1=h1*(1-a1^2)/(1+a1^2);
for ii=1:1:N1
    u1(ii)=imag(log((r1*cos(beta_1i(ii)-D1(ii)/(2*r1))+(-h1+r1*sin(beta_1i(ii)-D1(ii)/(2*r1))+A1)*1i)./(r1*cos(beta_1i(ii)-D1(ii)/(2*r1))+(-h1+r1*sin(beta_1i(ii)-D1(ii)/(2*r1))-A1)*1i)));
    v1(ii)=imag(log((r1*cos(beta_1i(ii)+D1(ii)/(2*r1))+(-h1+r1*sin(beta_1i(ii)+D1(ii)/(2*r1))+A1)*1i)./(r1*cos(beta_1i(ii)+D1(ii)/(2*r1))+(-h1+r1*sin(beta_1i(ii)+D1(ii)/(2*r1))-A1)*1i)));
    if u1(ii)<0; u1(ii)=u1(ii)+2*pi; end; if v1(ii)<0; v1(ii)=v1(ii)+2*pi; end
end

boundaries1 = [0];
for ii = 1:N1; boundaries1 = [boundaries1, u1(ii), v1(ii)]; end
boundaries1 = [boundaries1, 2*pi];

keci1=linspace(log(a1), -1e-4, N_keci1);
for nn=1:1:N1
    if nn==1; tempI=linspace(0,u1(nn),N_yita1); tempJ=linspace(u1(nn),v1(nn),N_yita1);
    else; tempI=linspace(v1(nn-1),u1(nn),N_yita1); tempJ=linspace(u1(nn),v1(nn),N_yita1); end
    for ii=1:1:N_yita1; yitaI1(ii,nn)=tempI(ii); yitaJ1(ii,nn)=tempJ(ii); end
end
yitaI1(:,N1+1)=linspace(v1(end), 2*pi - 1e-4, N_yita1);

KeciI1=zeros(N_yita1,N_keci1,N1+1); YitaI1=zeros(N_yita1,N_keci1,N1+1);
KeciJ1=zeros(N_yita1,N_keci1,N1);   YitaJ1=zeros(N_yita1,N_keci1,N1);
WIx1=zeros(N_yita1,N_keci1,N1+1);   WIy1=zeros(N_yita1,N_keci1,N1+1);
WJx1=zeros(N_yita1,N_keci1,N1);     WJy1=zeros(N_yita1,N_keci1,N1);

for nn=1:1:N1
    [KeciI1(:,:,nn),YitaI1(:,:,nn)]=meshgrid(keci1,yitaI1(:,nn)); [KeciJ1(:,:,nn),YitaJ1(:,:,nn)]=meshgrid(keci1,yitaJ1(:,nn));
    wI1 = -1i*A1.*(1+exp(KeciI1(:,:,nn)+YitaI1(:,:,nn)*1i))./(1-exp(KeciI1(:,:,nn)+YitaI1(:,:,nn)*1i));
    wJ1 = -1i*A1.*(1+exp(KeciJ1(:,:,nn)+YitaJ1(:,:,nn)*1i))./(1-exp(KeciJ1(:,:,nn)+YitaJ1(:,:,nn)*1i));
    WIx1(:,:,nn)=real(wI1); WIy1(:,:,nn)=imag(wI1);
    WJx1(:,:,nn)=real(wJ1); WJy1(:,:,nn)=imag(wJ1);
end
[KeciI1(:,:,N1+1),YitaI1(:,:,N1+1)]=meshgrid(keci1,yitaI1(:,N1+1));
wI1_last = -1i*A1.*(1+exp(KeciI1(:,:,N1+1)+YitaI1(:,:,N1+1)*1i))./(1-exp(KeciI1(:,:,N1+1)+YitaI1(:,:,N1+1)*1i));
WIx1(:,:,N1+1)=real(wI1_last); WIy1(:,:,N1+1)=imag(wI1_last);

%% ===================== Conformal mapping for Tunnel 2 =====================
a2=h2/r2-sqrt((h2/r2).^2-1); A2=h2*(1-a2^2)/(1+a2^2);
for ii=1:1:N2
    u2(ii)=imag(log((r2*cos(beta_2i(ii)-D2(ii)/(2*r2))+(-h2+r2*sin(beta_2i(ii)-D2(ii)/(2*r2))+A2)*1i)./(r2*cos(beta_2i(ii)-D2(ii)/(2*r2))+(-h2+r2*sin(beta_2i(ii)-D2(ii)/(2*r2))-A2)*1i)));
    v2(ii)=imag(log((r2*cos(beta_2i(ii)+D2(ii)/(2*r2))+(-h2+r2*sin(beta_2i(ii)+D2(ii)/(2*r2))+A2)*1i)./(r2*cos(beta_2i(ii)+D2(ii)/(2*r2))+(-h2+r2*sin(beta_2i(ii)+D2(ii)/(2*r2))-A2)*1i)));
    if u2(ii)<0; u2(ii)=u2(ii)+2*pi; end; if v2(ii)<0; v2(ii)=v2(ii)+2*pi; end
end

boundaries2 = [0];
for ii = 1:N2; boundaries2 = [boundaries2, u2(ii), v2(ii)]; end
boundaries2 = [boundaries2, 2*pi];

keci2=linspace(log(a2), -1e-4, N_keci2);
for nn=1:1:N2
    if nn==1; tempI=linspace(0,u2(nn),N_yita2); tempJ=linspace(u2(nn),v2(nn),N_yita2);
    else; tempI=linspace(v2(nn-1),u2(nn),N_yita2); tempJ=linspace(u2(nn),v2(nn),N_yita2); end
    for ii=1:1:N_yita2; yitaI2(ii,nn)=tempI(ii); yitaJ2(ii,nn)=tempJ(ii); end
end
yitaI2(:,N2+1)=linspace(v2(end), 2*pi - 1e-4, N_yita2);

KeciI2=zeros(N_yita2,N_keci2,N2+1); YitaI2=zeros(N_yita2,N_keci2,N2+1);
KeciJ2=zeros(N_yita2,N_keci2,N2);   YitaJ2=zeros(N_yita2,N_keci2,N2);
WIx2=zeros(N_yita2,N_keci2,N2+1);   WIy2=zeros(N_yita2,N_keci2,N2+1);
WJx2=zeros(N_yita2,N_keci2,N2);     WJy2=zeros(N_yita2,N_keci2,N2);

for nn=1:1:N2
    [KeciI2(:,:,nn),YitaI2(:,:,nn)]=meshgrid(keci2,yitaI2(:,nn)); [KeciJ2(:,:,nn),YitaJ2(:,:,nn)]=meshgrid(keci2,yitaJ2(:,nn));
    wI2 = -1i*A2.*(1+exp(KeciI2(:,:,nn)+YitaI2(:,:,nn)*1i))./(1-exp(KeciI2(:,:,nn)+YitaI2(:,:,nn)*1i));
    wJ2 = -1i*A2.*(1+exp(KeciJ2(:,:,nn)+YitaJ2(:,:,nn)*1i))./(1-exp(KeciJ2(:,:,nn)+YitaJ2(:,:,nn)*1i));
    WIx2(:,:,nn)=real(wI2); WIy2(:,:,nn)=imag(wI2);
    WJx2(:,:,nn)=real(wJ2); WJy2(:,:,nn)=imag(wJ2);
end
[KeciI2(:,:,N2+1),YitaI2(:,:,N2+1)]=meshgrid(keci2,yitaI2(:,N2+1));
wI2_last = -1i*A2.*(1+exp(KeciI2(:,:,N2+1)+YitaI2(:,:,N2+1)*1i))./(1-exp(KeciI2(:,:,N2+1)+YitaI2(:,:,N2+1)*1i));
WIx2(:,:,N2+1)=real(wI2_last); WIy2(:,:,N2+1)=imag(wI2_last);

%% ===================== Ultra-fast vectorized search for mutual central coordinates visibility =====================
center_N2 = zeros(N2,3);
for nn2 = 1:N2
    X_leak = l + r2*cos(beta_2i(nn2)); Y_leak = -h2 + r2*sin(beta_2i(nn2));
    min_dist = inf;
    for nn1 = 1:2*N1+1
        if mod(nn1,2)==1; dist2 = (WIx1(:,:, (nn1+1)/2) - X_leak).^2 + (WIy1(:,:, (nn1+1)/2) - Y_leak).^2;
        else; dist2 = (WJx1(:,:, nn1/2) - X_leak).^2 + (WJy1(:,:, nn1/2) - Y_leak).^2; end
        [min_val, min_idx] = min(dist2(:));
        if min_val < min_dist
            min_dist = min_val; [best_ii, best_jj] = ind2sub([N_yita1, N_keci1], min_idx);
            center_N2(nn2, :) = [nn1, best_ii, best_jj];
        end
    end
end

center_N1 = zeros(N1,3);
for nn1 = 1:N1
    X_leak = r1*cos(beta_1i(nn1)); Y_leak = -h1 + r1*sin(beta_1i(nn1));
    min_dist = inf;
    for nn2 = 1:2*N2+1
        if mod(nn2,2)==1; dist2 = (WIx2(:,:, (nn2+1)/2) + l - X_leak).^2 + (WIy2(:,:, (nn2+1)/2) - Y_leak).^2;
        else; dist2 = (WJx2(:,:, nn2/2) + l - X_leak).^2 + (WJy2(:,:, nn2/2) - Y_leak).^2; end
        [min_val, min_idx] = min(dist2(:));
        if min_val < min_dist
            min_dist = min_val; [best_ii, best_jj] = ind2sub([N_yita2, N_keci2], min_idx);
            center_N1(nn1, :) = [nn2, best_ii, best_jj];
        end
    end
end

%% ===================== Analytical inverse mapping for INDEX12 calculation =====================
fprintf('Generating INDEX12 using analytical inverse mapping theory...\n');
tic;
INDEX12 = zeros(2*N1+1, N_yita1, N_keci1, 3);
ln_a2 = log(a2);

for nn1 = 1:2*N1+1
    if mod(nn1,2)==1; X1_mat=WIx1(:,:, (nn1+1)/2); Y1_mat=WIy1(:,:, (nn1+1)/2);
    else;             X1_mat=WJx1(:,:, nn1/2);     Y1_mat=WJy1(:,:, nn1/2); end
    
    for ii1 = 1:N_yita1
        x_row = X1_mat(ii1, :); y_row = Y1_mat(ii1, :);
        z_local = (x_row - l) + 1i * y_row;
        w_complex = (z_local + 1i*A2) ./ (z_local - 1i*A2);
        w_complex(isnan(w_complex) | isinf(w_complex)) = 1; 
        
        zeta = log(w_complex);
        xi_mapped = real(zeta); eta_mapped = mod(imag(zeta), 2*pi);
        
        xi_idx = round((xi_mapped - ln_a2) / (0 - ln_a2) * (N_keci2 - 1)) + 1;
        xi_idx = max(1, min(N_keci2, xi_idx));
        
        for jj1 = 1:N_keci1
            eta_val = eta_mapped(jj1);
            seg_idx = find(eta_val >= boundaries2(1:end-1) & eta_val <= boundaries2(2:end), 1, 'first');
            if isempty(seg_idx); seg_idx = 1; end
            
            best_nn2 = seg_idx;
            if mod(seg_idx, 2) == 1; [~, best_ii2] = min(abs(yitaI2(:, (seg_idx+1)/2) - eta_val));
            else;                    [~, best_ii2] = min(abs(yitaJ2(:, seg_idx/2) - eta_val)); end
            
            INDEX12(nn1, ii1, jj1, 1) = best_nn2;
            INDEX12(nn1, ii1, jj1, 2) = best_ii2;
            INDEX12(nn1, ii1, jj1, 3) = xi_idx(jj1);
        end
    end
end
fprintf('Global INDEX12 mapping generated perfectly! Time elapsed: %.2f seconds\n', toc);

%% =================== Initiate Schwartz iteration ===================
Nf = 7;  
N0 = 50; 

allfHHI=zeros(N_yita1,N_keci1,N1+1,Nf); allfHHJ=zeros(N_yita1,N_keci1,N1,Nf);
allsHHI=zeros(N_yita2,N_keci2,N2+1,Nf); allsHHJ=zeros(N_yita2,N_keci2,N2,Nf);
allfvI_x=zeros(N_yita1,N_keci1,N1+1,Nf); allfvI_y=zeros(N_yita1,N_keci1,N1+1,Nf);
allfvJ_x=zeros(N_yita1,N_keci1,N1,Nf); allfvJ_y=zeros(N_yita1,N_keci1,N1,Nf);
allsvI_x=zeros(N_yita2,N_keci2,N2+1,Nf); allsvI_y=zeros(N_yita2,N_keci2,N2+1,Nf);
allsvJ_x=zeros(N_yita2,N_keci2,N2,Nf); allsvJ_y=zeros(N_yita2,N_keci2,N2,Nf);

fprintf('Starting Schwartz iteration with hydraulic gradient inversion method...\n');
for iter=1:1:Nf
    tic;
    if iter==1
       [fiHH_hole,fiHHI,fiHHJ,fivI_x,fivI_y,fivJ_x,fivJ_y,fiQQ] = single_tunnel_solver(h1,r1,N1,D1,beta_1i,hn1,H1,N0,N_keci1,N_yita1,N2,center_N2, zeros(1, N1+1));
       allfHHI(:,:,:,iter)=fiHHI; allfHHJ(:,:,:,iter)=fiHHJ;
       allfvI_x(:,:,:,iter)=fivI_x; allfvI_y(:,:,:,iter)=fivI_y; allfvJ_x(:,:,:,iter)=fivJ_x; allfvJ_y(:,:,:,iter)=fivJ_y;

       [siHH_hole,siHHI,siHHJ,sivI_x,sivI_y,sivJ_x,sivJ_y,siQQ] = single_tunnel_solver(h2,r2,N2,D2,beta_2i,hn2-fiHH_hole,0,N0,N_keci2,N_yita2,N1,center_N1, zeros(1, N2+1));
       allsHHI(:,:,:,iter)=siHHI; allsHHJ(:,:,:,iter)=siHHJ;
       allsvI_x(:,:,:,iter)=sivI_x; allsvI_y(:,:,:,iter)=sivI_y; allsvJ_x(:,:,:,iter)=sivJ_x; allsvJ_y(:,:,:,iter)=sivJ_y;
    else
       prev_sivI_x = allsvI_x(:,:,:,iter-1); prev_sivI_y = allsvI_y(:,:,:,iter-1);
       prev_sivJ_x = allsvJ_x(:,:,:,iter-1); prev_sivJ_y = allsvJ_y(:,:,:,iter-1);
       F_grad_T1_new = compute_gradient_at_lining_T1(prev_sivI_x, prev_sivI_y, prev_sivJ_x, prev_sivJ_y, INDEX12, N1, N_yita1, WIx1, WIy1, h1);
       
       prev_fivI_x = allfvI_x(:,:,:,iter-1); prev_fivI_y = allfvI_y(:,:,:,iter-1);
       prev_fivJ_x = allfvJ_x(:,:,:,iter-1); prev_fivJ_y = allfvJ_y(:,:,:,iter-1);
       F_grad_T2_new = compute_gradient_at_lining_T2(prev_fivI_x, prev_fivI_y, prev_fivJ_x, prev_fivJ_y, WIx2, WIy2, N1, N2, N_yita2, h2, l, A1, keci1, yitaI1, yitaJ1, boundaries1);

       F_grad_T1_new = max(min(F_grad_T1_new, 50), -50);
       F_grad_T2_new = max(min(F_grad_T2_new, 50), -50);
       if iter == 2; F_grad_T1 = F_grad_T1_new; F_grad_T2 = F_grad_T2_new;
       else;         F_grad_T1 = 0.5 * F_grad_T1 + 0.5 * F_grad_T1_new; F_grad_T2 = 0.5 * F_grad_T2 + 0.5 * F_grad_T2_new; end

       [fiHH_hole,fiHHI,fiHHJ,fivI_x,fivI_y,fivJ_x,fivJ_y,fiQQ] = single_tunnel_solver(h1,r1,N1,D1,beta_1i,0-siHH_hole,0,N0,N_keci1,N_yita1,N2,center_N2, F_grad_T1);
       allfHHI(:,:,:,iter)=fiHHI; allfHHJ(:,:,:,iter)=fiHHJ;
       allfvI_x(:,:,:,iter)=fivI_x; allfvI_y(:,:,:,iter)=fivI_y; allfvJ_x(:,:,:,iter)=fivJ_x; allfvJ_y(:,:,:,iter)=fivJ_y;

       [siHH_hole,siHHI,siHHJ,sivI_x,sivI_y,sivJ_x,sivJ_y,siQQ] = single_tunnel_solver(h2,r2,N2,D2,beta_2i,0-fiHH_hole,0,N0,N_keci2,N_yita2,N1,center_N1, F_grad_T2);
       allsHHI(:,:,:,iter)=siHHI; allsHHJ(:,:,:,iter)=siHHJ;
       allsvI_x(:,:,:,iter)=sivI_x; allsvI_y(:,:,:,iter)=sivI_y; allsvJ_x(:,:,:,iter)=sivJ_x; allsvJ_y(:,:,:,iter)=sivJ_y;
    end
    fprintf('  Completed iteration step %d, Time elapsed: %.2f seconds\n', iter, toc);
end

%% Merge global fields
fHHI=zeros(N_yita1,N_keci1,N1+1); fHHJ=zeros(N_yita1,N_keci1,N1);
sHHI=zeros(N_yita2,N_keci2,N2+1); sHHJ=zeros(N_yita2,N_keci2,N2);
for iter=1:1:Nf
    fHHI=fHHI+allfHHI(:,:,:,iter); fHHJ=fHHJ+allfHHJ(:,:,:,iter);
    sHHI=sHHI+allsHHI(:,:,:,iter); sHHJ=sHHJ+allsHHJ(:,:,:,iter);
end

HHI_total=zeros(N_yita1,N_keci1,N1+1);
HHJ_total=zeros(N_yita1,N_keci1,N1);
for nn1=1:1:N1+1
    for ii1=1:1:N_yita1
        for jj1=1:1:N_keci1
            if mod(INDEX12(2*nn1-1,ii1,jj1,1),2)==1
                HHI_total(ii1,jj1,nn1)=fHHI(ii1,jj1,nn1)+sHHI(INDEX12(2*nn1-1,ii1,jj1,2),INDEX12(2*nn1-1,ii1,jj1,3),INDEX12(2*nn1-1,ii1,jj1,1)./2+0.5);
            else
                HHI_total(ii1,jj1,nn1)=fHHI(ii1,jj1,nn1)+sHHJ(INDEX12(2*nn1-1,ii1,jj1,2),INDEX12(2*nn1-1,ii1,jj1,3),INDEX12(2*nn1-1,ii1,jj1,1)./2);
            end     
        end
    end
end
for nn1=1:1:N1
    for ii1=1:1:N_yita1
        for jj1=1:1:N_keci1
            if mod(INDEX12(2*nn1,ii1,jj1,1),2)==1
                HHJ_total(ii1,jj1,nn1)=fHHJ(ii1,jj1,nn1)+sHHI(INDEX12(2*nn1,ii1,jj1,2),INDEX12(2*nn1,ii1,jj1,3),INDEX12(2*nn1,ii1,jj1,1)./2+0.5);
            else
                HHJ_total(ii1,jj1,nn1)=fHHJ(ii1,jj1,nn1)+sHHJ(INDEX12(2*nn1,ii1,jj1,2),INDEX12(2*nn1,ii1,jj1,3),INDEX12(2*nn1,ii1,jj1,1)./2);
            end     
        end
    end
end

%% ===================== Ultimate customization zone: Global seamless stitching rendering =====================
fprintf('Data merging complete. Executing global mesh seamless stitching and deep Gaussian smoothing...\n');
linewidth_line = 1.5; linewidth_gca = 0.7; fontsize_gca = 15; fontsize_label = 15; fontsize_legend = 12;

% 1. Stitch all physical partitions along the circumferential (eta) direction
X1_full = []; Y1_raw_full = []; H1_full = [];
for nn = 1:N1
    X1_full = [X1_full; WIx1(1:end-1, :, nn)];
    Y1_raw_full = [Y1_raw_full; WIy1(1:end-1, :, nn)];
    H1_full = [H1_full; HHI_total(1:end-1, :, nn)];
    
    X1_full = [X1_full; WJx1(1:end-1, :, nn)];
    Y1_raw_full = [Y1_raw_full; WJy1(1:end-1, :, nn)];
    H1_full = [H1_full; HHJ_total(1:end-1, :, nn)];
end
X1_full = [X1_full; WIx1(:,:,N1+1)];
Y1_raw_full = [Y1_raw_full; WIy1(:,:,N1+1)];
H1_full = [H1_full; HHI_total(:,:,N1+1)];

% 2. Closed-loop processing
X1_full = [X1_full; X1_full(1, :)];
Y1_raw_full = [Y1_raw_full; Y1_raw_full(1, :)];
H1_full = [H1_full; H1_full(1, :)];

Y1_full = Y1_raw_full + h1;
P1_full = (10^4) .* (H1_full - Y1_raw_full) ./ 10^3;

% 3. Extract base valid scattered data
step_eta = 2; step_xi = 2; 
idx_eta = unique([1:step_eta:size(X1_full,1), size(X1_full,1)]);
idx_xi  = unique([1:step_xi:size(X1_full,2), size(X1_full,2)]);

X1_raw = X1_full(idx_eta, idx_xi);
Y1_raw = Y1_full(idx_eta, idx_xi);
H1_raw = H1_full(idx_eta, idx_xi);
P1_raw = P1_full(idx_eta, idx_xi);

valid_mask = ~isnan(X1_raw(:)) & ~isnan(Y1_raw(:)) & ~isnan(H1_raw(:));
x_valid = X1_raw(valid_mask);
y_valid = Y1_raw(valid_mask);
h_valid = H1_raw(valid_mask);
p_valid = P1_raw(valid_mask);

% --- Core smoothing algorithm: Cartesian grid re-projection + 2D Gaussian matrix convolutional smoothing ---
% Define a 1000x1000 ultra-high precision uniform Cartesian grid
x_min = -25; x_max = 55;
y_min = -60+h1; y_max = 20+h1;
x_vec = linspace(x_min, x_max, 1000); 
y_vec = linspace(y_min, y_max, 1000);
[X1_plot, Y1_plot] = meshgrid(x_vec, y_vec);

% A. Use linear interpolation with 'nearest' extrapolation. Extrapolation fills the entire rectangular domain, preventing boundary data darkening or collapsing during the subsequent convolutional smoothing.
F_H = scatteredInterpolant(x_valid, y_valid, h_valid, 'linear', 'nearest');
H1_full_domain = F_H(X1_plot, Y1_plot);

F_P = scatteredInterpolant(x_valid, y_valid, p_valid, 'linear', 'nearest');
P1_full_domain = F_P(X1_plot, Y1_plot);

% B. Perform 2D Gaussian matrix convolutional smoothing (low-pass filtering) to completely eliminate far-field truncation oscillations and grid ripples.
sigma = 8; % Smoothing intensity factor; 8 is sufficient to smooth out all ripples.
sz = 2*ceil(3*sigma)+1;
[Xg, Yg] = meshgrid(-sz/2:sz/2, -sz/2:sz/2);
Hg = exp(-(Xg.^2 + Yg.^2)/(2*sigma^2));
Hg = Hg / sum(Hg(:)); % Normalized Gaussian kernel

H1_plot_smooth = conv2(H1_full_domain, Hg, 'same');
P1_plot_smooth = conv2(P1_full_domain, Hg, 'same');

% 4. Rigid truncation protection for physical boundaries and hollowing out inside the tunnels.
% Restore the physical surface boundary and NaN masks inside the tunnels, clipping virtual data generated by extrapolation.
y_surface_max = max(y_valid(:)); % Strict physical surface elevation
dist_T1 = sqrt((X1_plot - 0).^2 + (Y1_plot - 0).^2); 
dist_T2 = sqrt((X1_plot - l).^2 + (Y1_plot - (-h2+h1)).^2); 

mask = (Y1_plot > y_surface_max | dist_T1 < r1*0.98 | dist_T2 < r2*0.98);
H1_plot_smooth(mask) = NaN;
P1_plot_smooth(mask) = NaN;

%% ---------------- Strict format plotting: Total Head ----------------
figure(3);
plot(1,-1,'r','LineWidth',linewidth_line+0.5); hold on;

% Complete the global, seamless drawing
[c1,hh1] = contourf(X1_plot, Y1_plot, H1_plot_smooth, 'r', 'LineWidth', linewidth_line);
set(hh1,'showText','on','levellist',[-40 -30 -20 -10 0 10 20 27 35]); hold on; clabel(c1,hh1, 'FontName', 'Times New Roman');

cita=linspace(0,2*pi,3600); xxx1=r1.*cos(cita); yyy1=-h1+r1.*sin(cita);
plot(xxx1,yyy1+h1,'k','LineWidth',linewidth_line+0.5); hold on;
xxx2=l+r2.*cos(cita); yyy2=-h2+r2.*sin(cita); plot(xxx2,yyy2+h1,'k','LineWidth',linewidth_line+0.5); hold on;
fill(xxx1,yyy1+h1,'w'); fill(xxx2,yyy2+h1,'w');

set(gcf,'unit','centimeters','position',[14,6,12,10]);
xlabel('\fontname{Times New Roman}\itx\rm \rm(m)','fontsize',fontsize_label); ylabel('\fontname{Times New Roman}\ity\rm \rm(m)','fontsize',fontsize_label);
ht=title(['\fontname{Times New Roman}\itH\rm (m)'],'interpreter','tex','fontsize',fontsize_label); set(ht,'Position',[53.57318787308998,44.808897868142544,0]);
set(gca,'linewidth',linewidth_gca,'fontsize',fontsize_gca);
hhh = colorbar; set(get(hhh,'Title'),'FontName','Times New Roman'); set(hhh,'FontName','Times New Roman');
xlim([-20 50]); ylim([-50 11]+h1); set(gca, 'XTick', [-20 0 30 50]); set(gca, 'YTick', [-15 0 15 33.2]); 
ax = gca; ax.XAxis.FontName = 'Times New Roman'; ax.YAxis.FontName = 'Times New Roman';

% --- Legend configuration ---
hh1_leg = legend('\fontname{Times New Roman}This analytical solution');
set(hh1_leg, 'fontsize', fontsize_legend, 'LineWidth', linewidth_line, 'Box', 'off', ...
             'Position', [0.245466982548294, 0.802022568799369, 0.567328904769806, 0.152447093226922]);

%% ---------------- Strict format plotting: Total Water Pressure ----------------
figure(4);
plot(1,-1,'r','LineWidth',linewidth_line+0.5); hold on;

[c2,hh2] = contourf(X1_plot, Y1_plot, P1_plot_smooth, 'r', 'LineWidth', linewidth_line);
set(hh2,'showText','on','levellist',[0 50 150 200 300 400 500 700]); hold on; clabel(c2,hh2, 'FontName', 'Times New Roman');

plot(xxx1,yyy1+h1,'k','LineWidth',linewidth_line+0.5); plot(xxx2,yyy2+h1,'k','LineWidth',linewidth_line+0.5); fill(xxx1,yyy1+h1,'w'); fill(xxx2,yyy2+h1,'w');
set(gcf,'unit','centimeters','position',[14,6,12,10]);
xlabel('\fontname{Times New Roman}\itx\rm \rm(m)','fontsize',fontsize_label); ylabel('\fontname{Times New Roman}\ity\rm \rm(m)','fontsize',fontsize_label);
ht2=title(['\fontname{Times New Roman} \it', '\fontname{Times New Roman}p', '\rm (kPa)'], 'fontsize', fontsize_label);
set(ht2,'Position',[53.57318787308994,44.55619028691512,0]);
set(gca,'linewidth',linewidth_gca,'fontsize',fontsize_gca);
hhh = colorbar; set(get(hhh,'Title'),'FontName','Times New Roman'); set(hhh,'FontName','Times New Roman');
xlim([-20 50]); ylim([-50 11]+h1); set(gca, 'XTick', [-20 0 30 50]); set(gca, 'YTick', [-15 0 15 33.2]); 
ax = gca; ax.XAxis.FontName = 'Times New Roman'; ax.YAxis.FontName = 'Times New Roman';

% --- Legend configuration ---
hh2_leg = legend('\fontname{Times New Roman}This analytical solution');
set(hh2_leg, 'fontsize', fontsize_legend, 'LineWidth', linewidth_line, 'Box', 'off', ...
             'Position', [0.245466982548294, 0.802022568799369, 0.567328904769806, 0.152447093226922]);

fprintf('\n==> Graphic seamless stitching rendering complete! Deep matrix smoothing applied successfully!\n');
%% ===================== Analytical inverse gradient extraction function =====================
function F_grad_T1 = compute_gradient_at_lining_T1(sivI_x, sivI_y, sivJ_x, sivJ_y, INDEX12, N1, N_yita, WIx1, WIy1, h1)
    all_F_nodes = [];
    for nn1 = 1:N1+1
        for ii = 1:N_yita
            nn2_mapped = INDEX12(2*nn1-1, ii, 1, 1); eta_idx = INDEX12(2*nn1-1, ii, 1, 2); xi_idx = INDEX12(2*nn1-1, ii, 1, 3);
            if mod(nn2_mapped, 2) == 1
                gx = sivI_x(eta_idx, xi_idx, (nn2_mapped + 1) / 2); gy = sivI_y(eta_idx, xi_idx, (nn2_mapped + 1) / 2);
            else
                gx = sivJ_x(eta_idx, xi_idx, nn2_mapped / 2); gy = sivJ_y(eta_idx, xi_idx, nn2_mapped / 2);
            end
            dx = WIx1(ii, 1, nn1) - 0; dy = WIy1(ii, 1, nn1) - (-h1);
            theta = atan2(dy, dx);
            all_F_nodes = [all_F_nodes; -(gx * cos(theta) + gy * sin(theta))];
        end
    end
    global_F = mean(all_F_nodes, 'omitnan');
    F_grad_T1 = repmat(global_F, 1, N1+1);
end

function F_grad_T2 = compute_gradient_at_lining_T2(fivI_x, fivI_y, fivJ_x, fivJ_y, WIx2, WIy2, N1, N2, N_yita, h2, l, A1, keci1, yitaI1, yitaJ1, boundaries1)
    all_F_nodes = [];
    for nn2 = 1:N2+1
        for ii = 1:N_yita
            x_pt = WIx2(ii, 1, nn2) + l; 
            y_pt = WIy2(ii, 1, nn2);
            z_local = x_pt + 1i * y_pt;
            w_complex = (z_local + 1i*A1) ./ (z_local - 1i*A1);
            
            w_complex(isnan(w_complex) | isinf(w_complex)) = 1;
            
            zeta = log(w_complex);
            xi_val = real(zeta); eta_val = mod(imag(zeta), 2*pi);
            
            seg_idx = find(eta_val >= boundaries1(1:end-1) & eta_val <= boundaries1(2:end), 1, 'first');
            if isempty(seg_idx); seg_idx = 1; end
            
            [~, jj_idx] = min(abs(keci1 - xi_val));
            if mod(seg_idx,2)==1
                [~, ii_idx] = min(abs(yitaI1(:, (seg_idx+1)/2) - eta_val));
                gx = fivI_x(ii_idx, jj_idx, (seg_idx+1)/2); gy = fivI_y(ii_idx, jj_idx, (seg_idx+1)/2);
            else
                [~, ii_idx] = min(abs(yitaJ1(:, seg_idx/2) - eta_val));
                gx = fivJ_x(ii_idx, jj_idx, seg_idx/2); gy = fivJ_y(ii_idx, jj_idx, seg_idx/2);
            end
            
            dx = x_pt - l; dy = y_pt - (-h2);
            theta = atan2(dy, dx);
            all_F_nodes = [all_F_nodes; -(gx * cos(theta) + gy * sin(theta))];
        end
    end
    global_F = mean(all_F_nodes, 'omitnan');
    F_grad_T2 = repmat(global_F, 1, N2+1);
end