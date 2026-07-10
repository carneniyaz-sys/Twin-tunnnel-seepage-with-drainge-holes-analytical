%% config_params_single.m
%% Parameter configuration for single-tunnel analytical seepage solver — Tunnel 2 (Table 1)
%%
%% Usage:
%%   config = config_params_single();
%%
%% Output:
%%   config — Struct containing geometry, hydraulics, solver, and plotting parameters
%%
%% Reference: Table 1 of the manuscript (Qin et al.)

function config = config_params_single()
    %% =================== Geometry parameters — Tunnel 2 (Table 1) ===================
    config.r     = 2.9;                     % Outer radius of Tunnel 2 (m)
    config.h     = 36.8;                    % Central burial depth of Tunnel 2 (m)
    config.N     = 1;                       % Number of drainage holes
    config.D     = [0.5];                   % Arc-length width of each drainage hole (m)
    config.beta  = [90] .* pi/180;          % Central angle of drainage holes (rad)

    %% =================== Hydraulic boundary parameters ===================
    config.H1      = 27;                    % Surface total head (m)
    config.hw      = config.H1;             % Reference total head (equal to surface head)
    config.gamma_w = 1.0e4;                 % Unit weight of water (N/m^3)

    %% =================== Solver parameters ===================
    config.N0       = 150;                  % Number of truncated Fourier series terms
    config.N_keci   = 300;                  % Radial (xi) discretisation points
    config.N_yita   = 150;                  % Circumferential (eta) discretisation points

    %% =================== Plotting parameters ===================
    config.linewidth_line = 1.5;
    config.linewidth_gca  = 0.7;
    config.fontsize_gca   = 15;
    config.fontsize_label = 15;
    config.fontsize_legend= 12;

    %% =================== Drainage-hole total head (H=y, zero pore pressure) ===================
    config.hn = -config.h + config.r .* sin(config.beta);
end
