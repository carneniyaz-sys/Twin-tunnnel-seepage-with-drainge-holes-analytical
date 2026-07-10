% % Copyright © 2026 Prof. Zhongxuan Yang's Research Group.
% % School of Civil Engineering and Architecture, Zhejiang University.
% % All rights reserved.  
% % This MATLAB computational framework and the associated manuscript titled "Analytical solution for seepage field around twin parallel lined tunnels with arbitrary drainage holes" are the exclusive intellectual property of Prof. Zhongxuan Yang's research team at Zhejiang University.  
% % Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files, to use, copy, and modify the code strictly for academic, peer-review, and non-commercial research purposes, subject to the following condition:
% % Any academic publication, public presentation, technical report, or derivative algorithmic work that utilizes this codebase or its underlying analytical derivations, in whole or in part, must provide appropriate and explicit citation to the original manuscript. Distribution of this code for commercial purposes without prior written consent from the copyright holders is strictly prohibited.

function config = config_params()
% CONFIG_PARAMS Unified parameter configuration struct for the analytical solution of seepage in porous twin tunnels
%   Based on the benchmark validation parameters from Table 1 of the manuscript (Qin et al., 2022 Fig. 7 configuration)
%
%   Output:
%     config - Struct containing all physical and solver parameters
%
%   Usage:
%     config = config_params();
%     % Example for modifying parameters:
%     config.T2.r = 4.0;  % Change the radius of Tunnel 2

    %% =================== Geometry parameters for Tunnel 1 ===================
    config.T1.r     = 6.2;                      % Outer radius of Tunnel 1 (m)
    config.T1.h     = 33.2;                     % Central burial depth of Tunnel 1 (m), Note: defined as vault burial depth in the manuscript
    config.T1.N     = 5;                        % Number of drainage holes for Tunnel 1
    config.T1.D     = [0.5, 0.5, 0.5, 0.5, 0.5];  % Arc length width of each drainage hole (m)
    config.T1.beta  = [45, 67.5, 90, 112.5, 135] .* pi/180;  % Central angle of drainage holes (rad)

    %% =================== Geometry parameters for Tunnel 2 ===================
    config.T2.r     = 2.9;                      % Outer radius of Tunnel 2 (m)
    config.T2.h     = 36.8;                     % Central burial depth of Tunnel 2 (m)
    config.T2.N     = 1;                        % Number of drainage holes for Tunnel 2
    config.T2.D     = [0.5];                    % Arc length width of each drainage hole (m)
    config.T2.beta  = [90] .* pi/180;           % Central angle of drainage holes (rad)

    %% =================== Twin tunnel spacing ===================
    config.l = 27.5;                            % Horizontal center-to-center spacing of the twin tunnels (m)

    %% =================== Hydraulic boundary parameters ===================
    config.H1 = 27;                             % Total surface head (m)
    config.hw = config.H1;                      % Reference head (equal to surface head)
    config.gamma_w = 1.0e4;                     % Unit weight of water (N/m^3)
    config.k_s   = 1.0e-6;                      % Soil permeability coefficient (m/s)

    %% =================== Solver parameters ===================
    config.N0       = 150;                      % Number of truncated Fourier series terms (Manuscript recommended value)
    config.N_keci   = 300;                      % Radial (\xi) discrete point count
    config.N_yita   = 150;                      % Circumferential (\eta) discrete point count
    config.max_iter = 2;                        % Maximum Schwartz iteration count
    config.tol_iter = 1e-3;                     % Iteration convergence tolerance (Relative error)
    config.BMP_pts  = 20;                       % Number of matching points per BMP segment (Boundary Matching Point method)

    %% =================== Plotting parameters ===================
    config.linewidth_line = 1.5;
    config.linewidth_gca  = 0.7;
    config.fontsize_gca   = 15;
    config.fontsize_label = 15;
    config.fontsize_legend= 12;

    %% =================== Head calculation at drainage hole locations ===================
    % Total head at the center of the drainage hole = Position head (Zero pore pressure assumption)
    % hn_i = -h + r*sin(beta_i)
    config.T1.hn = -config.T1.h + config.T1.r .* sin(config.T1.beta);
    config.T2.hn = -config.T2.h + config.T2.r .* sin(config.T2.beta);
end