function out = nh_d15_g2_thermal_model(mode)
% =========================================================================
% NOCTUA NH-D15 G2 (STANDARD) COUPLED AERODYNAMIC-THERMAL MODEL
% =========================================================================
% Audited, corrected, and extended MATLAB R2026a model for Heat and Mass
% Transfer Group Project 4: Thermal Performance of a CPU Heatsink.
%
% Physical Path Modelled:
%   CPU IHS -> TIM (NT-H2) -> Copper Baseplate (1D + Lateral Spreading)
%   -> Base-to-Pipe Joint -> 8x 6 mm U-Shaped Heat Pipes (Effective R_hp)
%   -> Asymmetric Dual Fin Stacks (58 fins/tower: 51 full + 7 shortened)
%   -> Parallel Forced Convection (eps-NTU Preheating) + Thermal Radiation
%      (Exact Parallel-Plate View Factors, Stefan-Boltzmann in Kelvin)
%
% Usage:
%   out = nh_d15_g2_thermal_model()                % Runs ALL studies + plots
%   out = nh_d15_g2_thermal_model('all')           % Runs ALL studies + plots
%   out = nh_d15_g2_thermal_model('baseline')      % Baseline + Figs 1-3
%   out = nh_d15_g2_thermal_model('fin_count')     % Sec 6.6 & 6.7A + Fig 4
%   out = nh_d15_g2_thermal_model('fin_thickness') % Sec 6.7B + Fig 5
%   out = nh_d15_g2_thermal_model('fin_height')    % Sec 6.7C + Fig 6
%   out = nh_d15_g2_thermal_model('materials')     % Sec 6.7D + Fig 7
%   out = nh_d15_g2_thermal_model('fan_speed')     % Sec 6.7E + Fig 8
%   out = nh_d15_g2_thermal_model('cpu_power')     % Sec 6.7F + Fig 9
%   out = nh_d15_g2_thermal_model('validation')    % Mesh + Analytical + Sens
%
% Outputs:
%   - All numerical tables exported as CSV files to ./nh_d15_g2_outputs/
%   - All plots displayed as MATLAB figures (black bg, white font, grid)
%   - Plots are NOT saved as image files (per specification).
%
% Requirements: Core MATLAB (R2026a compatible). Zero toolboxes required.
% =========================================================================

    if nargin < 1 || isempty(mode)
        mode = 'all';
    end
    mode = lower(strtrim(char(mode)));

    out_dir = 'nh_d15_g2_outputs';
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    p0 = get_nh_d15_g2_params();
    validate_parameters(p0);

    out = struct();
    out.params = p0;
    out.output_dir = out_dir;

    fprintf('===================================================================\n');
    fprintf(' NOCTUA NH-D15 G2 (STANDARD) COUPLED THERMAL-AERODYNAMIC MODEL\n');
    fprintf(' Execution Mode: %s | CSV Output Folder: ./%s/\n', upper(mode), out_dir);
    fprintf('===================================================================\n');

    % Always compute baseline reference solution first
    base = solve_nh_d15_g2(p0, p0.dx_report);
    out.baseline = base;
    print_and_export_baseline(p0, base, out_dir);

    if strcmp(mode, 'all') || strcmp(mode, 'baseline')
        plot_baseline_figures(p0, base);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'fin_count')
        out.fin_count = run_fin_count_study(p0, out_dir);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'fin_thickness')
        out.fin_thickness = run_fin_thickness_study(p0, out_dir);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'fin_height')
        out.fin_height = run_fin_height_study(p0, out_dir);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'materials')
        out.materials = run_material_study(p0, out_dir);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'fan_speed')
        out.fan_speed = run_fan_speed_study(p0, out_dir);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'cpu_power')
        out.cpu_power = run_cpu_power_study(p0, out_dir);
    end

    if strcmp(mode, 'all') || strcmp(mode, 'validation') || strcmp(mode, 'sensitivity')
        [out.validation, out.sensitivity] = run_validation_and_sensitivity(p0, base, out_dir);
    end

    fprintf('\nRun complete. CSV tables saved in ./%s/\n', out_dir);
    fprintf('All figures displayed (not saved as images).\n');
    fprintf('===================================================================\n');
end

%% ========================================================================
%  1. CENTRAL PARAMETER STRUCTURE (NOCTUA NH-D15 G2 STANDARD)
% =========================================================================
function p = get_nh_d15_g2_params()
    % Evidence classifications documented on every parameter:
    %   [Confirmed] - Manufacturer datasheet / official specification
    %   [Derived]   - Calculated directly from confirmed/working inputs
    %   [Estimated] - Reconstructed from geometry / independent sources
    %   [Assumed]   - Engineering assumption where product data unavailable

    % ---------------- FIN SUBSYSTEM (Fins.pdf) ---------------------------
    p.n_towers       = 2;          % [Confirmed] Dual-tower architecture
    p.N_fins         = 58;         % [Estimated] Fins per tower (116 total)
    p.N_full_ref     = 51;         % [Estimated] Full-height fins per tower
    p.N_short_ref    = 7;          % [Estimated] Shortened lower fins/tower
    p.t_fin          = 0.00038;    % [Estimated] Fin thickness (0.38 mm plated; range 0.35-0.43 mm)
    p.s_gap          = 0.00160;    % [Estimated] Clear fin gap (1.60 mm; range 1.50-1.65 mm)
    p.fin_pitch      = p.t_fin + p.s_gap; % [Derived] 1.98 mm pitch
    p.H_stack        = (p.N_fins - 1) * p.fin_pitch + p.t_fin; % [Derived] 113.24 mm (Fins.pdf: 113.2 mm)
    p.L_fin          = 0.150;      % [Estimated] Full fin width perpendicular to airflow [m]
    p.B1             = 0.0475;     % [Estimated] Front tower depth along airflow [m] (47.5 mm)
    p.B2             = 0.0525;     % [Estimated] Rear tower depth along airflow [m] (52.5 mm)
    p.tower_gap      = 0.027;      % [Estimated] Inter-tower gap for middle fan [m] (27 mm)
    p.L_short        = 0.084;      % [Estimated] Shortened lower fin width [m] (84 mm)
    p.B_short        = 0.035;      % [Estimated] Shortened lower fin depth [m] (35 mm)
    p.N_p_short      = 5;          % [Estimated] Pipes intersecting each shortened fin
    p.L_0_short      = 0.064;      % [Estimated] Pipe span across shortened fin [m]
    % Ratio aligning rectangular plate area (1.579 m^2) with Fins.pdf
    % reconstructed exposed area (1.48 m^2, accounting for V-cutouts/slots):
    p.fin_area_factor = 0.9373;    % [Derived/Estimated] 1.48 / 1.579 (range 1.367-1.572 m^2)
    p.k_fin          = 222.0;      % [Assumed/Proxy] AA1100-O Al proxy [W/(m*K)] (range 163-237)
    p.rho_Al         = 2710.0;     % [Assumed/Proxy] Al density [kg/m^3] (range 2700-2800)
    p.cp_Al          = 900.0;      % [Assumed/Proxy] Al specific heat [J/(kg*K)] (range 895-935)
    p.t_Ni_fin       = 5.0e-6;     % [Assumed] Fin nickel coating thickness [m] (range 3-8 um)
    p.rho_Ni         = 8500.0;     % [Assumed/Proxy] Nickel density [kg/m^3]
    p.cp_Ni          = 444.0;      % [Assumed/Proxy] Nickel specific heat [J/(kg*K)]
    p.emissivity     = 0.08;       % [Assumed] Outer nickel-plated emissivity (range 0.045-0.25)

    % ---------------- FAN SUBSYSTEM (Fans.pdf) ---------------------------
    p.fan_model      = 'Noctua NF-A14x25r G2 PWM'; % [Confirmed]
    p.n_fans         = 2;          % [Confirmed] Two fans in series (Push-Pull-Push)
    p.rpm_rated_max  = 1500.0;     % [Confirmed] Rated max RPM (+/-10%)
    p.rpm_rated_min  = 300.0;      % [Confirmed] Rated min RPM (20% PWM)
    p.rpm            = 1500.0;     % [Confirmed] Baseline operating speed [RPM]
    p.fan_power_nom  = 2.28;       % [Confirmed] Rated electrical power per fan [W] (4.56 W total)
    % Exact 5-point manufacturer P-Q curve at 1500 RPM (per fan, Fans.pdf):
    % Converted from m^3/h -> m^3/s and mm H2O -> Pa (1 mm H2O = 9.80665 Pa)
    p.fan_V_1500     = [0.0, 34.6, 77.7, 117.2, 155.6] / 3600.0;  % [Confirmed] [m^3/s]
    p.fan_dP_1500    = [2.56, 1.71, 1.41, 0.95, 0.00] * 9.80665;  % [Confirmed] [Pa]
    p.fan_pwm_pts    = [20, 40, 60, 80, 100];                     % [Confirmed] [%]
    p.fan_rpm_pts    = [300, 600, 900, 1200, 1500];               % [Confirmed] [RPM]
    p.K_loss         = 1.60;       % [Assumed] Lumped entrance/exit/pipe-wake minor loss factor [-]

    % ---------------- BASEPLATE & TIM SUBSYSTEM (BasePlate.pdf) ----------
    p.k_Cu           = 390.0;      % [Assumed/Proxy] Copper k [W/(m*K)] (range 385-394)
    p.rho_Cu         = 8900.0;     % [Assumed/Proxy] Copper density [kg/m^3] (range 8890-8940)
    p.cp_Cu          = 386.0;      % [Assumed/Proxy] Copper specific heat [J/(kg*K)] (range 385-394)
    p.base_Lx        = 0.0516;     % [Confirmed] Published base footprint length [m] (51.6 mm)
    p.base_Ly        = 0.0446;     % [Confirmed] Published base footprint width [m] (44.6 mm)
    p.A_base         = p.base_Lx * p.base_Ly; % [Derived] 2.301e-3 m^2
    p.t_base         = 0.0045;     % [Assumed] Provisional baseplate thickness [m] (4.5 mm; range 2-6 mm)
    p.include_Ni_base = false;     % [Assumed] Omit 8 um Ni from first-pass bulk conduction (BasePlate.pdf)
    p.t_Ni_base      = 8.0e-6;     % [Assumed] Baseplate Ni coating [m] (range 3-20 um)
    p.k_Ni           = 90.0;       % [Assumed/Proxy] Nickel thermal conductivity [W/(m*K)]
    p.h_bp           = 5.0e4;      % [Assumed] Base-to-pipe joint conductance [W/(m^2*K)] (range 1e4-3e5)
    p.k_TIM          = 6.0;        % [Assumed] NT-H2 effective conductivity [W/(m*K)] (range 3-12)
    p.t_TIM          = 40.0e-6;    % [Assumed] TIM bond-line thickness [m] (40 um; range 20-80 um)
    p.Hc_convex      = 0.0;        % [Assumed] Flat plate baseline (0 um); optional sensitivity 10-80 um
    % Resolved CPU IHS contact area (see Audit Sec 1C: fixes 1.225e-3 m^2 vs "352 mm^2" typo):
    % Distinct from bare silicon die (~200 mm^2) and baseplate footprint (2301 mm^2).
    p.A_ihs_contact  = 0.035 * 0.035; % [Estimated/Assumed] 1.225e-3 m^2 (35 x 35 mm effective IHS face; range 1.0-1.69e-3)

    % ---------------- HEAT-PIPE SUBSYSTEM (BasePlate.pdf & Fins.pdf) -----
    p.N_p            = 8;          % [Confirmed] 8 U-shaped heat pipes
    p.D_o            = 0.0060;     % [Confirmed] 6.0 mm outer diameter
    p.r_o            = p.D_o / 2;  % [Derived] 3.0 mm outer radius
    p.L_0            = 0.112;      % [Estimated] Center-to-center pipe span across 150 mm fin [m]
    p.L_e            = p.base_Ly;  % [Derived/Estimated] Evaporator contact length across base (44.6 mm)
    % Internal wick/wall geometry is NOT published by Noctua.
    % Use an explicit effective per-U-pipe thermal resistance model:
    p.R_hp_pipe      = 0.12;       % [Assumed] Effective thermal resistance per 6 mm U-pipe [K/W] (range 0.05-0.25)
    % Illustrative literature reference band for 6 mm sintered copper-water heat pipes
    % (NOT a verified Noctua NH-D15 G2 product specification):
    p.Q_hp_lit_low   = 35.0;       % [Assumed/Literature] Conservative 6 mm sintered pipe limit [W/pipe]
    p.Q_hp_lit_high  = 55.0;       % [Assumed/Literature] Upper 6 mm sintered pipe limit [W/pipe]
    % Assumed copper pipe wall mass estimate (only for transient C_th):
    p.t_pipe_wall_est = 0.0004;    % [Assumed] Estimated pipe wall thickness for transient mass only [m]

    % ---------------- OPERATING CONDITIONS & AIR PROPERTIES --------------
    p.P_cpu          = 180.0;      % [Assumed] Baseline desktop CPU thermal power [W] (sweep 65-300 W)
    p.T_air_in       = 25.0;       % [Confirmed/Assumed] Ambient inlet air temperature [degC] (Fans.pdf test: 25 C)
    p.T_sur          = 25.0;       % [Assumed] Radiative surroundings temperature [degC]
    p.T_cpu_ref_lim  = 95.0;       % [Assumed] Representative modern CPU Tjmax throttle reference [degC]
    % Dry air properties at ~35 C mean film temperature (standard textbook tables):
    p.rho_air        = 1.145;      % [Confirmed/Textbook] Air density [kg/m^3]
    p.mu_air         = 1.89e-5;    % [Confirmed/Textbook] Air dynamic viscosity [Pa*s]
    p.k_air          = 0.0268;     % [Confirmed/Textbook] Air thermal conductivity [W/(m*K)]
    p.cp_air         = 1007.0;     % [Confirmed/Textbook] Air specific heat [J/(kg*K)]
    p.Pr_air         = 0.71;       % [Confirmed/Textbook] Air Prandtl number [-]
    p.sigma_sb       = 5.670374419e-8; % [Confirmed] Stefan-Boltzmann constant [W/(m^2*K^4)]

    % ---------------- NUMERICAL SETTINGS ---------------------------------
    p.dx_report      = 0.0005;     % [Assumed] Baseline 2D FDM grid spacing [m] (0.5 mm)
    p.dx_fast        = 0.0008;     % [Assumed] Fast grid spacing for dense parametric sweeps [m]
    p.tol_energy     = 1.0e-8;     % [Assumed] Relative steady-state energy-balance tolerance
end

function validate_parameters(p)
    assert(p.N_fins >= 4, 'Fin count per tower must be >= 4.');
    assert(p.s_gap > 1e-4, 'Clear fin spacing s_gap must be positive (> 0.1 mm).');
    assert(p.t_fin > 5e-5, 'Fin thickness must be positive.');
    pitch_p = p.L_0 / (p.N_p - 1);
    assert(pitch_p > 2 * p.r_o, 'Full-fin heat pipes overlap: increase L_0 or reduce N_p/r_o.');
    assert((p.L_fin - p.L_0) / 2 > p.r_o, 'Outer heat pipes extend outside fin width L_fin.');
    assert(min(p.B1, p.B2) / 2 > p.r_o, 'Heat pipes extend outside fin depth B1/B2.');
    assert(p.rpm >= p.rpm_rated_min && p.rpm <= p.rpm_rated_max, ...
           'Baseline RPM must lie within manufacturer rated range [300, 1500] RPM.');
end

%% ========================================================================
%  2. GEOMETRY, MASS & THERMAL CAPACITANCE MODULE
% =========================================================================
function g = compute_geometry(p)
    N = round(p.N_fins);
    if abs(N - 58) == 0
        N_short = p.N_short_ref;
    else
        N_short = min(p.N_short_ref, max(0, round(N * (p.N_short_ref / 58))));
    end
    N_full = N - N_short;

    % Clear spacing & stack height consistency
    g.N_fins       = N;
    g.N_total      = 2 * N;
    g.N_full       = N_full;
    g.N_short      = N_short;
    g.s            = p.s_gap;
    g.t            = p.t_fin;
    g.pitch        = g.s + g.t;
    g.H_stack      = (N - 1) * g.pitch + g.t;

    % Open frontal airflow area per tower (accounting for full + shortened channels)
    n_gaps_total = N - 1;
    n_gaps_short = max(0, N_short - 1);
    n_gaps_full  = n_gaps_total - n_gaps_short;
    g.A_open_full_ch  = n_gaps_full  * g.s * p.L_fin;
    g.A_open_short_ch = n_gaps_short * g.s * p.L_short;
    g.A_open          = g.A_open_full_ch + g.A_open_short_ch;

    % Exposed heat-pipe curved surface area (CSA) per tower between fins
    g.A_CSA_tower = (n_gaps_full * p.N_p + n_gaps_short * p.N_p_short) * (2 * pi * p.r_o) * g.s;

    % Rectangular gross fin areas (both major faces + perimeter edges)
    A_1_full_rect = 2 * (p.L_fin * p.B1 - p.N_p * pi * p.r_o^2) + 2 * (p.L_fin + p.B1) * g.t;
    A_2_full_rect = 2 * (p.L_fin * p.B2 - p.N_p * pi * p.r_o^2) + 2 * (p.L_fin + p.B2) * g.t;
    A_short_rect  = 2 * (p.L_short * p.B_short - p.N_p_short * pi * p.r_o^2) + 2 * (p.L_short + p.B_short) * g.t;

    g.A_fin_gross_1   = N_full * A_1_full_rect + N_short * A_short_rect;
    g.A_fin_gross_2   = N_full * A_2_full_rect + N_short * A_short_rect;
    g.A_fin_gross_tot = g.A_fin_gross_1 + g.A_fin_gross_2;

    % Effective fin area adjusted by V-cutout / slot factor (aligns with Fins.pdf 1.48 m^2)
    g.A_fin_eff_1   = p.fin_area_factor * g.A_fin_gross_1;
    g.A_fin_eff_2   = p.fin_area_factor * g.A_fin_gross_2;
    g.A_fin_eff_tot = g.A_fin_eff_1 + g.A_fin_eff_2;

    % Fin material volume & mass (Aluminum core + assumed 5 um Nickel coating)
    V_Al_1 = (g.A_fin_eff_1 / 2) * max(g.t - 2 * p.t_Ni_fin, 0.5 * g.t);
    V_Al_2 = (g.A_fin_eff_2 / 2) * max(g.t - 2 * p.t_Ni_fin, 0.5 * g.t);
    g.V_Al_fins  = V_Al_1 + V_Al_2;
    g.m_Al_fins  = p.rho_Al * g.V_Al_fins;
    g.m_Ni_fins  = p.rho_Ni * (g.A_fin_eff_tot * p.t_Ni_fin);
    g.m_fins_tot = g.m_Al_fins + g.m_Ni_fins;

    % Copper baseplate + estimated copper heat-pipe walls (for transient C_th)
    g.V_Cu_base  = p.A_base * p.t_base;
    g.m_Cu_base  = p.rho_Cu * g.V_Cu_base;
    L_pipe_total = 2 * g.H_stack + p.base_Ly + p.tower_gap + 0.04;
    r_in_est     = max(p.r_o - p.t_pipe_wall_est, 0.5 * p.r_o);
    g.m_Cu_pipes = p.rho_Cu * p.N_p * pi * (p.r_o^2 - r_in_est^2) * L_pipe_total;

    % Lumped thermal capacitance [J/K]
    g.C_th_fins  = g.m_Al_fins * p.cp_Al + g.m_Ni_fins * p.cp_Ni;
    g.C_th_Cu    = (g.m_Cu_base + g.m_Cu_pipes) * p.cp_Cu;
    g.C_th_total = g.C_th_fins + g.C_th_Cu;
end

%% ========================================================================
%  3. FAN CURVE (5-POINT MANUFACTURER PCHIP + AFFINITY) & AERODYNAMICS
% =========================================================================
function dP = eval_fan_curve_single(V_dot, rpm, p)
    % Evaluates single-fan static pressure [Pa] at volumetric flow V_dot [m^3/s]
    % and speed rpm [RPM] using shape-preserving cubic Hermite interpolation
    % (pchip) through Noctua's 5 published 1500 RPM points + affinity laws.
    scale = rpm / p.rpm_rated_max;
    V_ref = V_dot / max(scale, 1e-6);
    V_max_1500 = p.fan_V_1500(end);

    if V_ref <= 0
        dP_1500 = p.fan_dP_1500(1);
    elseif V_ref >= V_max_1500
        dP_1500 = 0.0;
    else
        dP_1500 = interp1(p.fan_V_1500, p.fan_dP_1500, V_ref, 'pchip');
    end
    dP = (scale^2) * dP_1500;
end

function aero = solve_aerodynamics(p, g)
    % Dual asymmetric tower pressure balance:
    %   2 * dP_fan(V_dot, rpm) = dP_stack_1(V_dot) + dP_stack_2(V_dot)
    scale = p.rpm / p.rpm_rated_max;
    V_max_rpm = p.fan_V_1500(end) * scale;

    dP_stack_fn = @(V, B_d) (12 * p.mu_air * B_d / (g.s^2)) * (V / g.A_open) + ...
                            0.5 * p.K_loss * p.rho_air * (V / g.A_open)^2;

    resid_fn = @(V) p.n_fans * eval_fan_curve_single(V, p.rpm, p) - ...
                    (dP_stack_fn(V, p.B1) + dP_stack_fn(V, p.B2));

    V_lo = 1.0e-6;
    V_hi = V_max_rpm * (1 - 1e-6);

    if resid_fn(V_lo) <= 0
        V_op = V_lo;
    elseif resid_fn(V_hi) >= 0
        V_op = V_hi;
    else
        V_op = fzero(resid_fn, [V_lo, V_hi]);
    end

    aero.V_dot        = V_op;                      % [m^3/s]
    aero.V_dot_m3h    = V_op * 3600.0;             % [m^3/h]
    aero.V_dot_Ls     = V_op * 1000.0;             % [L/s]
    aero.V_max_rpm    = V_max_rpm;                 % [m^3/s]
    aero.flow_frac    = V_op / V_max_rpm;          % [-]
    aero.U            = V_op / g.A_open;           % [m/s] channel velocity
    aero.m_dot_air    = p.rho_air * V_op;          % [kg/s]
    aero.C_air        = aero.m_dot_air * p.cp_air; % [W/K]
    aero.dP_stack_1   = dP_stack_fn(V_op, p.B1);   % [Pa] Front tower drop
    aero.dP_stack_2   = dP_stack_fn(V_op, p.B2);   % [Pa] Rear tower drop
    aero.dP_total     = aero.dP_stack_1 + aero.dP_stack_2; % [Pa]
    aero.dP_per_fan   = eval_fan_curve_single(V_op, p.rpm, p); % [Pa]
    aero.P_aero_pump  = aero.dP_total * V_op;      % [W] aerodynamic pumping power
    aero.P_fan_elec   = p.n_fans * p.fan_power_nom * (scale^3); % [W] affinity power proxy
end

%% ========================================================================
%  4. CONVECTION MODULE (TEERTSTRA-YOVANOVICH-CULHAM PARALLEL PLATES)
% =========================================================================
function conv = compute_convection(p, g, aero)
    % Hydraulic diameter for parallel plates: D_h = 2*s
    Re_s  = (p.rho_air * aero.U * g.s) / p.mu_air;
    Re_Dh = 2.0 * Re_s;

    % Tower 1 (Front, B1 = 47.5 mm)
    Re_b1 = max(Re_s * (g.s / p.B1), 1e-9);
    Nu_1  = teertstra_nu(Re_b1, p.Pr_air);
    h_1   = Nu_1 * p.k_air / g.s;

    % Tower 2 (Rear, B2 = 52.5 mm)
    Re_b2 = max(Re_s * (g.s / p.B2), 1e-9);
    Nu_2  = teertstra_nu(Re_b2, p.Pr_air);
    h_2   = Nu_2 * p.k_air / g.s;

    % Shortened lower fin (B_short = 35 mm)
    Re_bs = max(Re_s * (g.s / p.B_short), 1e-9);
    Nu_s  = teertstra_nu(Re_bs, p.Pr_air);
    h_s   = Nu_s * p.k_air / g.s;

    conv.Re_s       = Re_s;
    conv.Re_Dh      = Re_Dh;
    conv.is_laminar = (Re_Dh < 2300.0);
    conv.Re_b1      = Re_b1;
    conv.Re_b2      = Re_b2;
    conv.Nu_1       = Nu_1;
    conv.Nu_2       = Nu_2;
    conv.h_1        = h_1;
    conv.h_2        = h_2;
    conv.h_short    = h_s;
    conv.h_mean     = 0.5 * (h_1 + h_2);
end

function Nu = teertstra_nu(Re_b_star, Pr)
    t1 = (Re_b_star * Pr / 2.0)^(-3);
    t2 = (0.664 * sqrt(Re_b_star) * (Pr^(1/3)) * ...
          sqrt(1.0 + 3.65 / sqrt(Re_b_star)))^(-3);
    Nu = (t1 + t2)^(-1/3);
end

%% ========================================================================
%  5. THERMAL RADIATION VIEW-FACTOR MODULE (INCROPERA & DEWITT TABLE 13.1)
% =========================================================================
function F12 = compute_view_factor_parallel_rects(L, B, s)
    % Exact diffuse view factor between two identical directly opposed
    % parallel rectangles of dimensions L x B separated by distance s.
    X = L / s;
    Y = B / s;
    term1 = log(sqrt(((1 + X^2) * (1 + Y^2)) / (1 + X^2 + Y^2)));
    term2 = X * sqrt(1 + Y^2) * atan(X / sqrt(1 + Y^2));
    term3 = Y * sqrt(1 + X^2) * atan(Y / sqrt(1 + X^2));
    term4 = -X * atan(X) - Y * atan(Y);
    F12   = (2.0 / (pi * X * Y)) * (term1 + term2 + term3 + term4);
    F12   = max(0.0, min(1.0, F12));
end

function rad = compute_radiation_geometry(p, g)
    % Internal facing fin surfaces primarily see adjacent isothermal fins
    % (F_fin-to-fin = F12); only the open view fraction (1 - F12) radiates
    % directly to the ambient surroundings. Outermost fin faces (top/bottom)
    % and exposed fin perimeter edges see the surroundings with F = 1.0.
    F12_1 = compute_view_factor_parallel_rects(p.L_fin, p.B1, g.s);
    F12_2 = compute_view_factor_parallel_rects(p.L_fin, p.B2, g.s);
    F_sur_1 = 1.0 - F12_1;
    F_sur_2 = 1.0 - F12_2;

    % Single major face area (adjusted by cutout factor)
    A_face_1 = p.fin_area_factor * (p.L_fin * p.B1 - p.N_p * pi * p.r_o^2);
    A_face_2 = p.fin_area_factor * (p.L_fin * p.B2 - p.N_p * pi * p.r_o^2);
    A_edge_1 = g.N_fins * 2 * (p.L_fin + p.B1) * g.t;
    A_edge_2 = g.N_fins * 2 * (p.L_fin + p.B2) * g.t;

    % Effective radiating area to surroundings per tower:
    %   2*(N-1) internal faces * (1 - F12) + 2 outer end faces * 1.0 + edges * 1.0
    A_rad_eff_1 = 2 * (g.N_fins - 1) * A_face_1 * F_sur_1 + 2 * A_face_1 + A_edge_1;
    A_rad_eff_2 = 2 * (g.N_fins - 1) * A_face_2 * F_sur_2 + 2 * A_face_2 + A_edge_2;

    rad.F12_1       = F12_1;
    rad.F12_2       = F12_2;
    rad.F_sur_1     = F_sur_1;
    rad.F_sur_2     = F_sur_2;
    rad.A_rad_eff_1 = A_rad_eff_1;
    rad.A_rad_eff_2 = A_rad_eff_2;
    rad.A_rad_eff   = A_rad_eff_1 + A_rad_eff_2;
    rad.F_eff_1     = A_rad_eff_1 / max(g.A_fin_eff_1, 1e-9);
    rad.F_eff_2     = A_rad_eff_2 / max(g.A_fin_eff_2, 1e-9);
end

%% ========================================================================
%  6. SPARSE 2D FINITE-DIFFERENCE FIN PDE SOLVER (QUADRANT I + GHOSTS)
% =========================================================================
function fdm = solve_2d_fin_pde(L_fin, B_fin, N_pipes, L_span, r_o, t_fin, k_fin, h_eff, dx_target)
    Nx = max(12, round((L_fin / 2) / dx_target) + 1);
    Ny = max(8,  round((B_fin / 2) / dx_target) + 1);

    x = linspace(0, L_fin / 2, Nx);
    y = linspace(0, B_fin / 2, Ny);
    dx = x(2) - x(1);
    dy = y(2) - y(1);
    [X, Y] = meshgrid(x, y); % Ny x Nx

    if N_pipes == 1
        pipe_x = 0;
    else
        x_all  = linspace(-L_span / 2, L_span / 2, N_pipes);
        pipe_x = x_all(x_all >= -1e-12);
    end

    is_pipe = false(Ny, Nx);
    for k = 1:numel(pipe_x)
        is_pipe = is_pipe | ((X - pipe_x(k)).^2 + Y.^2 <= r_o^2);
    end

    Nnodes = Nx * Ny;
    I = zeros(5 * Nnodes, 1);
    J = zeros(5 * Nnodes, 1);
    V = zeros(5 * Nnodes, 1);
    b = zeros(Nnodes, 1);
    cnt = 0;

    m2      = (2.0 * h_eff) / (k_fin * t_fin);
    inv_dx2 = 1.0 / (dx^2);
    inv_dy2 = 1.0 / (dy^2);
    diag_v  = 2.0 * inv_dx2 + 2.0 * inv_dy2 + m2;

    for i = 1:Nx
        col_off = (i - 1) * Ny;
        for j = 1:Ny
            row = col_off + j;
            if is_pipe(j, i)
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row; V(cnt) = 1.0;
                b(row) = 1.0;
                continue;
            end

            cnt = cnt + 1;
            I(cnt) = row; J(cnt) = row; V(cnt) = diag_v;

            % X-neighbors (2nd-order adiabatic / symmetry ghost reflection)
            if i == 1
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + Ny; V(cnt) = -2 * inv_dx2;
            elseif i == Nx
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - Ny; V(cnt) = -2 * inv_dx2;
            else
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + Ny; V(cnt) = -inv_dx2;
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - Ny; V(cnt) = -inv_dx2;
            end

            % Y-neighbors (2nd-order adiabatic / symmetry ghost reflection)
            if j == 1
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + 1; V(cnt) = -2 * inv_dy2;
            elseif j == Ny
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - 1; V(cnt) = -2 * inv_dy2;
            else
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + 1; V(cnt) = -inv_dy2;
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - 1; V(cnt) = -inv_dy2;
            end
        end
    end

    A = sparse(I(1:cnt), J(1:cnt), V(1:cnt), Nnodes, Nnodes);
    phi_q = reshape(A \ b, [Ny, Nx]);

    % Trapezoidal control-volume weights (1 interior, 0.5 borders, 0.25 corners)
    wx = ones(1, Nx); wx(1) = 0.5; wx(end) = 0.5;
    wy = ones(Ny, 1); wy(1) = 0.5; wy(end) = 0.5;
    W  = wy * wx;
    active = ~is_pipe;
    dA = dx * dy;

    Q_unit_fin = 4.0 * sum(2.0 * h_eff * phi_q(active) .* W(active) * dA);
    A_fin_full = 4.0 * sum(W(active) * dA);
    eta_f      = Q_unit_fin / (2.0 * h_eff * A_fin_full);

    % Exact discrete conservation check: conduction leaving pipe faces
    Q_cond_q = 0.0;
    for i = 1:Nx
        for j = 1:Ny
            if is_pipe(j, i), continue; end
            Gx = k_fin * t_fin * (dy / dx) * wy(j);
            Gy = k_fin * t_fin * (dx / dy) * wx(i);
            if i < Nx && is_pipe(j, i+1), Q_cond_q = Q_cond_q + Gx * (phi_q(j, i+1) - phi_q(j, i)); end
            if i > 1  && is_pipe(j, i-1), Q_cond_q = Q_cond_q + Gx * (phi_q(j, i-1) - phi_q(j, i)); end
            if j < Ny && is_pipe(j+1, i), Q_cond_q = Q_cond_q + Gy * (phi_q(j+1, i) - phi_q(j, i)); end
            if j > 1  && is_pipe(j-1, i), Q_cond_q = Q_cond_q + Gy * (phi_q(j-1, i) - phi_q(j, i)); end
        end
    end
    Q_cond_full    = 4.0 * Q_cond_q;
    energy_err_pct = abs(Q_cond_full - Q_unit_fin) / max(Q_unit_fin, 1e-12) * 100.0;

    % Mirror Quadrant I to full L x B plate
    phi_top  = [fliplr(phi_q(:, 2:end)), phi_q];
    phi_full = [flipud(phi_top(2:end, :)); phi_top];
    ip_top   = [fliplr(is_pipe(:, 2:end)), is_pipe];
    ip_full  = [flipud(ip_top(2:end, :)); ip_top];

    fdm.x_full         = [-fliplr(x(2:end)), x];
    fdm.y_full         = [-fliplr(y(2:end)), y];
    fdm.phi_full       = phi_full;
    fdm.is_pipe_full   = ip_full;
    fdm.Q_unit_fin     = Q_unit_fin;
    fdm.A_fin_full     = A_fin_full;
    fdm.eta_f          = eta_f;
    fdm.energy_err_pct = energy_err_pct;
    fdm.Nnodes         = Nnodes;
end

%% ========================================================================
%  7. BASEPLATE, TIM, SPREADING & HEAT-PIPE CONDUCTION CHAIN
% =========================================================================
function cond = solve_conduction_path(p, R_ext_sink)
    % 1. TIM Resistance (CPU IHS -> Copper Baseplate Bottom)
    % Optional illustrative convexity adds mean parabolic gap Hc/3 to TIM BLT
    t_TIM_eff = p.t_TIM + (p.Hc_convex / 3.0);
    Rpp_TIM   = t_TIM_eff / p.k_TIM;               % [m^2*K/W] area-specific
    R_TIM     = Rpp_TIM / p.A_ihs_contact;         % [K/W] total TIM resistance

    % Optional baseplate nickel coating (omitted in baseline per BasePlate.pdf)
    if p.include_Ni_base
        Rpp_Ni = p.t_Ni_base / p.k_Ni;
        R_Ni   = Rpp_Ni / p.A_ihs_contact;
    else
        Rpp_Ni = 0.0;
        R_Ni   = 0.0;
    end

    % 2. Base-to-Heat-Pipe Joint Interface (BasePlate.pdf Sec 2 & 5.3)
    % Assumed half-circumference contact of N_p pipes along base width L_e
    A_bp_contact = p.N_p * (pi * p.r_o * p.L_e);
    R_bp_joint   = 1.0 / (p.h_bp * A_bp_contact);

    % 3. Effective Heat-Pipe Bank Resistance (N_p parallel U-pipes)
    R_hp_bank = p.R_hp_pipe / p.N_p;

    % 4. Copper Baseplate Conduction: 1D Slab + Song-Lee-Au Lateral Spreading
    Rpp_Cu_1D   = p.t_base / p.k_Cu;               % [m^2*K/W]
    R_base_1D   = Rpp_Cu_1D / p.A_base;            % [K/W] over full base footprint

    a_eq = sqrt(p.A_ihs_contact / pi);
    b_eq = sqrt(p.A_base / pi);
    if b_eq > a_eq * (1 + 1e-6)
        eps_s  = a_eq / b_eq;
        tau_s  = p.t_base / b_eq;
        lam_c  = pi + 1.0 / (sqrt(pi) * eps_s);
        R_down = R_bp_joint + R_hp_bank + R_ext_sink;
        h_eq   = 1.0 / (p.A_base * max(R_down, 1e-6));
        Bi_sp  = (h_eq * b_eq) / p.k_Cu;
        phi_c  = (tanh(lam_c * tau_s) + lam_c / Bi_sp) / ...
                 (1.0 + (lam_c / Bi_sp) * tanh(lam_c * tau_s));
        R_base_spread = ((1.0 - eps_s)^1.5) * phi_c / (sqrt(pi) * p.k_Cu * a_eq);
    else
        R_base_spread = 0.0;
    end
    R_base_total = R_base_1D + R_base_spread;

    cond.Rpp_TIM        = Rpp_TIM;
    cond.R_TIM          = R_TIM;
    cond.Rpp_Ni         = Rpp_Ni;
    cond.R_Ni           = R_Ni;
    cond.Rpp_Cu_1D      = Rpp_Cu_1D;
    cond.R_base_1D      = R_base_1D;
    cond.R_base_spread  = R_base_spread;
    cond.R_base_total   = R_base_total;
    cond.A_bp_contact   = A_bp_contact;
    cond.R_bp_joint     = R_bp_joint;
    cond.R_hp_bank      = R_hp_bank;
end

%% ========================================================================
%  8. MASTER COUPLED STEADY-STATE + TRANSIENT SOLVER
% =========================================================================
function res = solve_nh_d15_g2(p, dx_target)
    g    = compute_geometry(p);
    aero = solve_aerodynamics(p, g);
    conv = compute_convection(p, g, aero);
    rad  = compute_radiation_geometry(p, g);

    % Solve normalized 2D fin PDE for Tower 1 (full), Tower 2 (full), and Shortened fin
    fdm1 = solve_2d_fin_pde(p.L_fin, p.B1, p.N_p, p.L_0, p.r_o, g.t, p.k_fin, conv.h_1, dx_target);
    fdm2 = solve_2d_fin_pde(p.L_fin, p.B2, p.N_p, p.L_0, p.r_o, g.t, p.k_fin, conv.h_2, dx_target);
    if g.N_short > 0
        fdms = solve_2d_fin_pde(p.L_short, p.B_short, p.N_p_short, p.L_0_short, ...
                                p.r_o, g.t, p.k_fin, conv.h_short, max(dx_target, 0.0006));
        Q_unit_short = p.fin_area_factor * fdms.Q_unit_fin;
    else
        Q_unit_short = 0.0;
    end

    % Single-fin unit convective conductance (adjusted for V-cutout factor)
    Q_unit_1 = p.fin_area_factor * fdm1.Q_unit_fin;
    Q_unit_2 = p.fin_area_factor * fdm2.Q_unit_fin;

    % Total convective conductance per tower [W/K] (fins + exposed pipe CSA)
    G_conv_1 = g.N_full * Q_unit_1 + g.N_short * Q_unit_short + conv.h_1 * g.A_CSA_tower;
    G_conv_2 = g.N_full * Q_unit_2 + g.N_short * Q_unit_short + conv.h_2 * g.A_CSA_tower;

    % Asymmetric series epsilon-NTU parameters
    NTU_1   = G_conv_1 / aero.C_air;
    NTU_2   = G_conv_2 / aero.C_air;
    eps_1   = 1.0 - exp(-NTU_1);
    eps_2   = 1.0 - exp(-NTU_2);
    eps_tot = 1.0 - exp(-(NTU_1 + NTU_2));

    % Nonlinear steady-state balance for shared fin-root/pipe-wall temperature T_s:
    %   P_CPU = Q_conv_1(T_s) + Q_conv_2(T_s) + Q_rad_1(T_s) + Q_rad_2(T_s)
    % Using exact Stefan-Boltzmann law in Kelvin with area-averaged fin surface
    % temperatures T_fin_mean_k = T_air_k + eta_f_k * (T_s - T_air_k).
    T_sur_K = p.T_sur + 273.15;

    function [Q_tot, qc1, qc2, qr1, qr2, Ta1, Ta2, Tfm1, Tfm2] = eval_rejection(Ts_val)
        dT_in = Ts_val - p.T_air_in;
        qc1   = aero.C_air * dT_in * eps_1;
        qc2   = aero.C_air * dT_in * exp(-NTU_1) * eps_2;
        Ta1   = Ts_val - qc1 / G_conv_1;
        Ta2   = Ts_val - qc2 / G_conv_2;
        Tfm1  = Ta1 + fdm1.eta_f * (Ts_val - Ta1);
        Tfm2  = Ta2 + fdm2.eta_f * (Ts_val - Ta2);
        qr1   = p.emissivity * p.sigma_sb * rad.A_rad_eff_1 * ((Tfm1 + 273.15)^4 - T_sur_K^4);
        qr2   = p.emissivity * p.sigma_sb * rad.A_rad_eff_2 * ((Tfm2 + 273.15)^4 - T_sur_K^4);
        Q_tot = qc1 + qc2 + qr1 + qr2;
    end

    % Initial guess from pure convection and root-find with fzero
    Ts_conv_only = p.T_air_in + p.P_cpu / max(aero.C_air * eps_tot, 1e-6);
    Ts_lo = p.T_air_in;
    Ts_hi = max(Ts_conv_only * 1.15, p.T_air_in + 5.0);
    T_s   = fzero(@(Ts_v) eval_rejection(Ts_v) - p.P_cpu, [Ts_lo, Ts_hi]);

    [Q_total, Q_conv_1, Q_conv_2, Q_rad_1, Q_rad_2, T_air_1, T_air_2, T_fin_mean_1, T_fin_mean_2] = eval_rejection(T_s);
    Q_conv_tot = Q_conv_1 + Q_conv_2;
    Q_rad_tot  = Q_rad_1  + Q_rad_2;

    % Air stream temperatures
    T_air_mid = p.T_air_in + Q_conv_1 / aero.C_air;
    T_air_out = p.T_air_in + Q_conv_tot / aero.C_air;

    % Reconstruct full 2D fin temperature fields for Tower 1 & Tower 2
    T1_full = T_air_1 + (T_s - T_air_1) * fdm1.phi_full;
    T2_full = T_air_2 + (T_s - T_air_2) * fdm2.phi_full;

    % Individual full-fin heat rejection (convection + radiation share)
    Q_indiv_fin_1 = Q_unit_1 * (T_s - T_air_1) + Q_rad_1 / g.N_fins;
    Q_indiv_fin_2 = Q_unit_2 * (T_s - T_air_2) + Q_rad_2 / g.N_fins;

    % External sink effective resistance from fin root T_s to ambient air
    R_ext_sink = (T_s - p.T_air_in) / p.P_cpu;

    % Internal series conduction path: CPU IHS -> TIM -> Baseplate -> Joint -> Pipes -> T_s
    cond = solve_conduction_path(p, R_ext_sink);

    dT_hp     = p.P_cpu * cond.R_hp_bank;
    dT_bp     = p.P_cpu * cond.R_bp_joint;
    dT_base1D = p.P_cpu * cond.R_base_1D;
    dT_spread = p.P_cpu * cond.R_base_spread;
    dT_base   = dT_base1D + dT_spread;
    dT_TIM    = p.P_cpu * (cond.R_TIM + cond.R_Ni);

    T_hp_evap     = T_s + dT_hp;
    T_base_top    = T_hp_evap + dT_bp;
    T_base_bottom = T_base_top + dT_base;
    T_cpu_ihs     = T_base_bottom + dT_TIM;

    % Overall steady-state energy balance residual check
    global_energy_err_pct = abs(Q_total - p.P_cpu) / p.P_cpu * 100.0;

    % Lumped-capacitance transient time constant
    G_total_overall = p.P_cpu / (T_cpu_ihs - p.T_air_in);
    tau_sec = g.C_th_total / G_total_overall;

    % Pack complete result struct
    res.geom  = g;
    res.aero  = aero;
    res.conv  = conv;
    res.rad   = rad;
    res.cond  = cond;
    res.fdm1  = fdm1;
    res.fdm2  = fdm2;

    res.G_conv_1       = G_conv_1;
    res.G_conv_2       = G_conv_2;
    res.NTU_1          = NTU_1;
    res.NTU_2          = NTU_2;
    res.Q_conv_1       = Q_conv_1;
    res.Q_conv_2       = Q_conv_2;
    res.Q_conv_tot     = Q_conv_tot;
    res.Q_rad_1        = Q_rad_1;
    res.Q_rad_2        = Q_rad_2;
    res.Q_rad_tot      = Q_rad_tot;
    res.Q_tower_1      = Q_conv_1 + Q_rad_1;
    res.Q_tower_2      = Q_conv_2 + Q_rad_2;
    res.Q_total        = Q_total;
    res.conv_share_pct = 100.0 * Q_conv_tot / Q_total;
    res.rad_share_pct  = 100.0 * Q_rad_tot  / Q_total;
    res.Q_indiv_fin_1  = Q_indiv_fin_1;
    res.Q_indiv_fin_2  = Q_indiv_fin_2;
    res.Q_per_pipe     = p.P_cpu / p.N_p;

    res.T_air_in       = p.T_air_in;
    res.T_air_mid      = T_air_mid;
    res.T_air_out      = T_air_out;
    res.T_air_1        = T_air_1;
    res.T_air_2        = T_air_2;
    res.T_fin_mean_1   = T_fin_mean_1;
    res.T_fin_mean_2   = T_fin_mean_2;
    res.T_s            = T_s;
    res.T_hp_evap      = T_hp_evap;
    res.T_base_top     = T_base_top;
    res.T_base_bottom  = T_base_bottom;
    res.T_cpu_ihs      = T_cpu_ihs;

    res.dT_TIM         = dT_TIM;
    res.dT_base_1D     = dT_base1D;
    res.dT_base_spread = dT_spread;
    res.dT_base_tot    = dT_base;
    res.dT_bp_joint    = dT_bp;
    res.dT_hp          = dT_hp;
    res.dT_fin_to_air  = T_s - p.T_air_in;
    res.R_total        = (T_cpu_ihs - p.T_air_in) / p.P_cpu;
    res.R_ext_sink     = R_ext_sink;

    res.T1_full        = T1_full;
    res.T2_full        = T2_full;
    res.tau_sec        = tau_sec;
    res.global_energy_err_pct = global_energy_err_pct;
end

%% ========================================================================
%  9. BASELINE REPORT, CSV EXPORT & FIGURES 1-3
% =========================================================================
function print_and_export_baseline(p, b, out_dir)
    fprintf('\n--- BASELINE NH-D15 G2 RESULTS (P_CPU = %.1f W, RPM = %.0f) ---\n', p.P_cpu, p.rpm);
    fprintf('Fins: %d/tower (%d total) | Gap s = %.2f mm | H = %.2f mm | A_fin_eff = %.3f m^2\n', ...
            b.geom.N_fins, b.geom.N_total, b.geom.s*1e3, b.geom.H_stack*1e3, b.geom.A_fin_eff_tot);
    fprintf('Airflow: V_dot = %.2f L/s (%.1f m^3/h, %.1f%% V_max) | U = %.2f m/s | m_dot = %.4f kg/s\n', ...
            b.aero.V_dot_Ls, b.aero.V_dot_m3h, 100*b.aero.flow_frac, b.aero.U, b.aero.m_dot_air);
    fprintf('Pressure Drop: Tower 1 = %.2f Pa | Tower 2 = %.2f Pa | Total = %.2f Pa (%.2f Pa/fan)\n', ...
            b.aero.dP_stack_1, b.aero.dP_stack_2, b.aero.dP_total, b.aero.dP_per_fan);
    fprintf('Convection: Re_Dh = %.1f (Laminar=%d) | Nu1=%.2f, Nu2=%.2f | h1=%.2f, h2=%.2f W/(m^2*K)\n', ...
            b.conv.Re_Dh, b.conv.is_laminar, b.conv.Nu_1, b.conv.Nu_2, b.conv.h_1, b.conv.h_2);
    fprintf('Fin Efficiency: Tower 1 eta_f = %.4f | Tower 2 eta_f = %.4f\n', b.fdm1.eta_f, b.fdm2.eta_f);
    fprintf('Heat Rejection: Convection = %.2f W (%.2f%%) | Radiation = %.3f W (%.2f%%) | Total = %.3f W\n', ...
            b.Q_conv_tot, b.conv_share_pct, b.Q_rad_tot, b.rad_share_pct, b.Q_total);
    fprintf('Tower Split: Tower 1 = %.2f W | Tower 2 = %.2f W | Per Full Fin: %.2f W (T1), %.2f W (T2)\n', ...
            b.Q_tower_1, b.Q_tower_2, b.Q_indiv_fin_1, b.Q_indiv_fin_2);
    fprintf('Temperatures (C): Air_in=%.2f | Air_mid=%.2f | Air_out=%.2f | T_s=%.2f | Base_top=%.2f | Base_bot=%.2f | CPU_IHS=%.2f\n', ...
            b.T_air_in, b.T_air_mid, b.T_air_out, b.T_s, b.T_base_top, b.T_base_bottom, b.T_cpu_ihs);
    fprintf('Internal dT (K): TIM=%.2f | Base1D=%.2f | BaseSpread=%.2f | Base-Pipe=%.2f | HeatPipes=%.2f\n', ...
            b.dT_TIM, b.dT_base_1D, b.dT_base_spread, b.dT_bp_joint, b.dT_hp);
    fprintf('Energy Balance Err: Global = %.2e%% | FDM T1 = %.2e%% | FDM T2 = %.2e%%\n', ...
            b.global_energy_err_pct, b.fdm1.energy_err_pct, b.fdm2.energy_err_pct);
    fprintf('Transient Time Constant: tau = %.1f s (C_th = %.1f J/K)\n', b.tau_sec, b.geom.C_th_total);

    % Export baseline summary CSV
    Metric = {
        'CPU_Power_W'; 'Fan_Speed_RPM'; 'Fins_Per_Tower'; 'Total_Fins'; ...
        'Fin_Clear_Gap_mm'; 'Fin_Thickness_mm'; 'Stack_Height_mm'; ...
        'Effective_Fin_Area_Total_m2'; 'Effective_Radiating_Area_m2'; ...
        'Volumetric_Airflow_Ls'; 'Volumetric_Airflow_m3h'; 'Channel_Velocity_ms'; ...
        'Mass_Flow_Rate_kgs'; 'Total_Pressure_Drop_Pa'; 'Pressure_Per_Fan_Pa'; ...
        'Reynolds_Dh'; 'Nusselt_Tower1'; 'Nusselt_Tower2'; ...
        'h_bar_Tower1_Wm2K'; 'h_bar_Tower2_Wm2K'; ...
        'Fin_Efficiency_Tower1'; 'Fin_Efficiency_Tower2'; ...
        'Indiv_Fin_Heat_Tower1_W'; 'Indiv_Fin_Heat_Tower2_W'; ...
        'Heat_Tower1_Total_W'; 'Heat_Tower2_Total_W'; ...
        'Q_Convection_Total_W'; 'Q_Radiation_Total_W'; 'Q_Rejected_Total_W'; ...
        'Convection_Share_pct'; 'Radiation_Share_pct'; ...
        'T_Air_In_C'; 'T_Air_Mid_C'; 'T_Air_Out_C'; ...
        'T_Fin_Mean_T1_C'; 'T_Fin_Mean_T2_C'; 'T_Fin_Base_Ts_C'; ...
        'T_HeatPipe_Evap_C'; 'T_Baseplate_Top_C'; 'T_Baseplate_Bottom_C'; 'T_CPU_IHS_C'; ...
        'R_TIM_KW'; 'R_Base_1D_KW'; 'R_Base_Spread_KW'; 'R_Base_Pipe_Joint_KW'; ...
        'R_HeatPipe_Bank_KW'; 'R_External_Sink_KW'; 'R_Total_System_KW'; ...
        'dT_TIM_K'; 'dT_Base_1D_K'; 'dT_Base_Spread_K'; 'dT_Base_Pipe_Joint_K'; 'dT_HeatPipes_K'; ...
        'Fin_Mass_Al_Ni_kg'; 'Thermal_Capacitance_JK'; 'Transient_Tau_s'; ...
        'Global_Energy_Error_pct'; 'FDM_T1_Energy_Error_pct'; 'FDM_T2_Energy_Error_pct'};

    Value = [
        p.P_cpu; p.rpm; b.geom.N_fins; b.geom.N_total; ...
        b.geom.s*1e3; b.geom.t*1e3; b.geom.H_stack*1e3; ...
        b.geom.A_fin_eff_tot; b.rad.A_rad_eff; ...
        b.aero.V_dot_Ls; b.aero.V_dot_m3h; b.aero.U; ...
        b.aero.m_dot_air; b.aero.dP_total; b.aero.dP_per_fan; ...
        b.conv.Re_Dh; b.conv.Nu_1; b.conv.Nu_2; ...
        b.conv.h_1; b.conv.h_2; ...
        b.fdm1.eta_f; b.fdm2.eta_f; ...
        b.Q_indiv_fin_1; b.Q_indiv_fin_2; ...
        b.Q_tower_1; b.Q_tower_2; ...
        b.Q_conv_tot; b.Q_rad_tot; b.Q_total; ...
        b.conv_share_pct; b.rad_share_pct; ...
        b.T_air_in; b.T_air_mid; b.T_air_out; ...
        b.T_fin_mean_1; b.T_fin_mean_2; b.T_s; ...
        b.T_hp_evap; b.T_base_top; b.T_base_bottom; b.T_cpu_ihs; ...
        b.cond.R_TIM; b.cond.R_base_1D; b.cond.R_base_spread; b.cond.R_bp_joint; ...
        b.cond.R_hp_bank; b.R_ext_sink; b.R_total; ...
        b.dT_TIM; b.dT_base_1D; b.dT_base_spread; b.dT_bp_joint; b.dT_hp; ...
        b.geom.m_fins_tot; b.geom.C_th_total; b.tau_sec; ...
        b.global_energy_err_pct; b.fdm1.energy_err_pct; b.fdm2.energy_err_pct];

    T_base = table(Metric, Value);
    writetable(T_base, fullfile(out_dir, 'baseline_results.csv'));
end

function plot_baseline_figures(p, b)
    % --- FIGURE 1: 2D Fin Temperature Maps (Tower 1 & Tower 2) + 1D Profile
    f1 = figure('Name', 'Fig 1: Fin Temperature Distributions (Tower 1 & Tower 2)', ...
                'Position', [50, 120, 1320, 440]);
    tl1 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl1, sprintf('NH-D15 G2 Fin Temperature Distribution (P_{CPU} = %.0f W, %d RPM)', ...
          p.P_cpu, p.rpm), 'FontWeight', 'bold');

    cmin = min(b.T_air_in, min(b.T1_full(:)));
    cmax = b.T_s + 0.5;
    cmap = get_dark_cmap();

    ax1 = nexttile; hold on;
    contourf(b.fdm1.x_full*1e3, b.fdm1.y_full*1e3, b.T1_full, 24, 'LineColor', 'none');
    contour(b.fdm1.x_full*1e3, b.fdm1.y_full*1e3, b.T1_full, 8, 'LineColor', [1 1 1], 'LineWidth', 0.45);
    draw_pipe_circles(p.N_p, p.L_0, p.r_o);
    axis equal; axis tight; set(ax1, 'CLim', [cmin, cmax]); colormap(ax1, cmap);
    cb1 = colorbar(ax1); cb1.Label.String = 'Temperature (degC)';
    xlabel('Width x (mm)'); ylabel('Depth y (mm)');
    title(sprintf('Front Tower 1 (B_1=%.1f mm, Q=%.1f W)', p.B1*1e3, b.Q_tower_1));

    ax2 = nexttile; hold on;
    contourf(b.fdm2.x_full*1e3, b.fdm2.y_full*1e3, b.T2_full, 24, 'LineColor', 'none');
    contour(b.fdm2.x_full*1e3, b.fdm2.y_full*1e3, b.T2_full, 8, 'LineColor', [1 1 1], 'LineWidth', 0.45);
    draw_pipe_circles(p.N_p, p.L_0, p.r_o);
    axis equal; axis tight; set(ax2, 'CLim', [cmin, cmax]); colormap(ax2, cmap);
    cb2 = colorbar(ax2); cb2.Label.String = 'Temperature (degC)';
    xlabel('Width x (mm)'); ylabel('Depth y (mm)');
    title(sprintf('Rear Tower 2 (B_2=%.1f mm, Q=%.1f W)', p.B2*1e3, b.Q_tower_2));

    % 1D profile along y=0 (across pipes)
    nexttile; hold on;
    [~, jmid1] = min(abs(b.fdm1.y_full));
    [~, jmid2] = min(abs(b.fdm2.y_full));
    plot(b.fdm1.x_full*1e3, b.T1_full(jmid1, :), '-',  'Color', [0.0 0.85 1.0], 'LineWidth', 2.0, 'DisplayName', 'Tower 1 (y=0)');
    plot(b.fdm2.x_full*1e3, b.T2_full(jmid2, :), '--', 'Color', [1.0 0.75 0.1], 'LineWidth', 2.0, 'DisplayName', 'Tower 2 (y=0)');
    yline(b.T_air_1, ':', 'Color', [0.0 0.85 1.0], 'LineWidth', 1.2, 'DisplayName', 'T_{air,1} eff');
    yline(b.T_air_2, ':', 'Color', [1.0 0.75 0.1], 'LineWidth', 1.2, 'DisplayName', 'T_{air,2} eff');
    xlabel('Fin Width Position x (mm)'); ylabel('Temperature (degC)');
    title('Centerline Temperature Profile (y = 0)');
    legend('Location', 'south');
    apply_dark_theme(f1);

    % --- FIGURE 2: Overall Thermal Path Cascade + Transient Startup T(t) --
    f2 = figure('Name', 'Fig 2: Overall Thermal Path & Transient Startup Response', ...
                'Position', [70, 90, 1260, 460]);
    tl2 = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl2, sprintf('Overall Thermal Path Temperature Profile & Transient Response (P_{CPU} = %.0f W)', p.P_cpu), 'FontWeight', 'bold');

    nexttile; hold on;
    stages = {'CPU IHS', 'Base Bot', 'Base Top', 'Pipe Evap', 'Fin Root', 'Fin Mean T1', 'Fin Mean T2', 'Air Out', 'Air In'};
    temps  = [b.T_cpu_ihs, b.T_base_bottom, b.T_base_top, b.T_hp_evap, b.T_s, ...
              b.T_fin_mean_1, b.T_fin_mean_2, b.T_air_out, b.T_air_in];
    plot(1:numel(temps), temps, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, ...
         'MarkerFaceColor', [1.0 0.80 0.1], 'MarkerSize', 7);
    for k = 1:numel(temps)
        text(k, temps(k) + 1.8, sprintf('%.1f C', temps(k)), ...
             'HorizontalAlignment', 'center', 'Color', [1 1 1], 'FontSize', 8.5);
    end
    xticks(1:numel(temps)); xticklabels(stages); xtickangle(25);
    ylabel('Temperature (degC)');
    ylim([p.T_air_in - 3, b.T_cpu_ihs + 8]);
    title('Steady-State Temperature Cascade Along Thermal Path');

    nexttile; hold on;
    t_sec = linspace(0, max(300, 5 * b.tau_sec), 250);
    efac  = 1.0 - exp(-t_sec / b.tau_sec);
    plot(t_sec, p.T_air_in + (b.T_cpu_ihs - p.T_air_in)*efac, '-',  'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'T_{CPU,IHS}(t)');
    plot(t_sec, p.T_air_in + (b.T_base_bottom - p.T_air_in)*efac, '--', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.7, 'DisplayName', 'T_{base}(t)');
    plot(t_sec, p.T_air_in + (b.T_s - p.T_air_in)*efac, '-.', 'Color', [0.3 1.0 0.45], 'LineWidth', 1.7, 'DisplayName', 'T_{fin,root}(t)');
    plot(t_sec, p.T_air_in + (b.T_air_out - p.T_air_in)*efac, ':', 'Color', [1.0 0.45 0.65], 'LineWidth', 1.8, 'DisplayName', 'T_{air,out}(t)');
    xline(b.tau_sec, '--', sprintf('\\tau = %.1f s', b.tau_sec), 'Color', [0.85 0.85 0.85], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    xlabel('Time t (s)'); ylabel('Temperature (degC)');
    title(sprintf('Lumped-Capacitance Transient Startup (C_{th} = %.0f J/K)', b.geom.C_th_total));
    legend('Location', 'southeast');
    apply_dark_theme(f2);

    % --- FIGURE 3: Heat-Transfer Mechanisms & Fan Operating Point --------
    f3 = figure('Name', 'Fig 3: Heat-Transfer Mechanisms & Fan Operating Point', ...
                'Position', [90, 70, 1340, 440]);
    tl3 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl3, 'Sec 6.4 Heat-Transfer Mechanisms & Aerodynamic Fan-Heatsink Matching', 'FontWeight', 'bold');

    % Panel 3A: Parallel Rejection (Convection vs Radiation)
    nexttile; hold on;
    b_rej = bar(categorical({'Convection', 'Radiation'}, {'Convection', 'Radiation'}), ...
                [b.Q_conv_tot, b.Q_rad_tot], 0.55);
    b_rej.FaceColor = 'flat';
    b_rej.CData = [0.0 0.80 1.0; 1.0 0.45 0.20];
    text(1, b.Q_conv_tot + 4, sprintf('%.2f W (%.2f%%)', b.Q_conv_tot, b.conv_share_pct), ...
         'HorizontalAlignment', 'center', 'Color', [1 1 1], 'FontWeight', 'bold');
    text(2, b.Q_rad_tot + 4, sprintf('%.2f W (%.2f%%)', b.Q_rad_tot, b.rad_share_pct), ...
         'HorizontalAlignment', 'center', 'Color', [1 1 1], 'FontWeight', 'bold');
    ylim([0, p.P_cpu * 1.18]);
    ylabel('Heat Rejected to Surroundings (W)');
    title(sprintf('Parallel Rejection (\\epsilon = %.2f)', p.emissivity));

    % Panel 3B: Series Internal Conduction Temperature Drops
    nexttile; hold on;
    cond_lbls = {'TIM', 'Base 1D', 'Base Spread', 'Base-Pipe', 'Heat Pipes', 'Fin-to-Air'};
    cond_dTs  = [b.dT_TIM, b.dT_base_1D, b.dT_base_spread, b.dT_bp_joint, b.dT_hp, b.dT_fin_to_air];
    b_dt = bar(categorical(cond_lbls, cond_lbls), cond_dTs, 0.6);
    b_dt.FaceColor = [1.0 0.78 0.15];
    for k = 1:numel(cond_dTs)
        text(k, cond_dTs(k) + 0.8, sprintf('%.2f K', cond_dTs(k)), ...
             'HorizontalAlignment', 'center', 'Color', [1 1 1], 'FontSize', 8.5);
    end
    ylabel('Temperature Drop \DeltaT (K)');
    title('Series Thermal Path Breakdown');

    % Panel 3C: Manufacturer Fan Curve vs Quadratic vs System Resistance
    nexttile; hold on;
    V_grid = linspace(0, p.fan_V_1500(end), 120);
    dP_2fans_pchip = arrayfun(@(v) 2 * eval_fan_curve_single(v, p.rpm, p), V_grid);
    dP_2fans_quad  = 2 * p.fan_dP_1500(1) * (1 - (V_grid / p.fan_V_1500(end)).^2);
    dP_sys = ((12 * p.mu_air * (p.B1 + p.B2)) / (b.geom.s^2)) * (V_grid / b.geom.A_open) + ...
             2 * 0.5 * p.K_loss * p.rho_air * (V_grid / b.geom.A_open).^2;
    plot(V_grid*1e3, dP_2fans_pchip, '-',  'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', '2x Fan (Noctua PCHIP)');
    plot(p.fan_V_1500*1e3, 2*p.fan_dP_1500, 'o', 'Color', [1 1 1], 'MarkerFaceColor', [0.0 0.85 1.0], 'DisplayName', '2x Datasheet Points');
    plot(V_grid*1e3, dP_2fans_quad,  ':',  'Color', [0.75 0.75 0.75], 'LineWidth', 1.4, 'DisplayName', '2x Old Quadratic Fit');
    plot(V_grid*1e3, dP_sys,         '-',  'Color', [1.0 0.40 0.45], 'LineWidth', 2.0, 'DisplayName', '2-Tower Heatsink Drag');
    plot(b.aero.V_dot_Ls, b.aero.dP_total, 'p', 'Color', [1.0 0.90 0.1], ...
         'MarkerFaceColor', [1.0 0.90 0.1], 'MarkerSize', 12, 'DisplayName', 'Operating Point');
    ylim([0, 2 * p.fan_dP_1500(1) * 1.12]);
    xlabel('Volumetric Airflow V_{dot} (L/s)'); ylabel('Total Pressure \DeltaP (Pa)');
    title('Series Fan Curve vs. Heatsink Resistance');
    legend('Location', 'northeast', 'FontSize', 7.5);
    apply_dark_theme(f3);
end

%% ========================================================================
%  10. PARAMETRIC STUDY A: FIN COUNT (SEC 6.6 & 6.7A)
% =========================================================================
function T_tbl = run_fin_count_study(p0, out_dir)
    % Fixed: H_stack = 113.24 mm, t_fin = 0.38 mm, L_fin, B1, B2, RPM = 1500, P_CPU = 180 W
    % Swept: N_fins per tower from 20 to 105 (step 5 -> 40 to 210 total fins)
    % Dependent: clear spacing s = (H_stack - N*t_fin) / (N - 1)
    fprintf('\nRunning Study A: Fin Count & Engineering Economics (Fixed H = %.2f mm)...\n', p0.H_stack*1e3);
    N_vec = 20:5:105;
    n = numel(N_vec);

    s_mm = zeros(n,1); V_Ls = zeros(n,1); U_ms = zeros(n,1); dP_Pa = zeros(n,1);
    h1 = zeros(n,1); h2 = zeros(n,1); eta1 = zeros(n,1);
    Qc = zeros(n,1); Qr = zeros(n,1); Q1 = zeros(n,1); Q2 = zeros(n,1);
    Tcpu = zeros(n,1); Tbase = zeros(n,1); Ts = zeros(n,1);
    m_fin = zeros(n,1); V_Al_cm3 = zeros(n,1); P_pump = zeros(n,1);

    for k = 1:n
        p = p0;
        p.N_fins = N_vec(k);
        p.s_gap  = (p0.H_stack - p.N_fins * p.t_fin) / (p.N_fins - 1);
        r = solve_nh_d15_g2(p, p0.dx_fast);

        s_mm(k)     = r.geom.s * 1e3;
        V_Ls(k)     = r.aero.V_dot_Ls;
        U_ms(k)     = r.aero.U;
        dP_Pa(k)    = r.aero.dP_total;
        h1(k)       = r.conv.h_1;
        h2(k)       = r.conv.h_2;
        eta1(k)     = r.fdm1.eta_f;
        Qc(k)       = r.Q_conv_tot;
        Qr(k)       = r.Q_rad_tot;
        Q1(k)       = r.Q_tower_1;
        Q2(k)       = r.Q_tower_2;
        Tcpu(k)     = r.T_cpu_ihs;
        Tbase(k)    = r.T_base_bottom;
        Ts(k)       = r.T_s;
        m_fin(k)    = r.geom.m_fins_tot;
        V_Al_cm3(k) = r.geom.V_Al_fins * 1e6;
        P_pump(k)   = r.aero.P_aero_pump;
    end

    % Engineering proxy: marginal cooling per +100 g added fin mass [K / 100g]
    dT_per_100g = [NaN; -diff(Tcpu) ./ (diff(m_fin) * 10.0)];

    [T_min, i_opt] = min(Tcpu);
    fprintf('  Thermal Optimum: N = %d/tower (%d total), s* = %.2f mm -> T_CPU = %.2f C\n', ...
            N_vec(i_opt), 2*N_vec(i_opt), s_mm(i_opt), T_min);
    fprintf('  Baseline NH-D15 G2 (58/tower, 116 total): T_CPU = %.2f C\n', ...
            interp1(N_vec, Tcpu, 58, 'linear'));

    T_tbl = table(N_vec(:), 2*N_vec(:), s_mm, V_Ls, U_ms, dP_Pa, h1, h2, eta1, ...
                  Qc, Qr, Q1, Q2, Ts, Tbase, Tcpu, m_fin, V_Al_cm3, P_pump, dT_per_100g, ...
        'VariableNames', {'N_per_Tower', 'N_Total', 's_mm', 'V_dot_Ls', 'U_ms', 'dP_Total_Pa', ...
                          'h1_Wm2K', 'h2_Wm2K', 'eta_f_T1', 'Q_conv_W', 'Q_rad_W', ...
                          'Q_Tower1_W', 'Q_Tower2_W', 'T_s_C', 'T_Base_C', 'T_CPU_C', ...
                          'Fin_Mass_kg', 'Al_Volume_cm3', 'Aero_Pump_Power_W', 'Marginal_Cooling_K_per_100g'});
    writetable(T_tbl, fullfile(out_dir, 'fin_count_study.csv'));

    % --- FIGURE 4: Fin Count Study (4 Panels) ---
    f4 = figure('Name', 'Fig 4: Fin-Count Study & Engineering Trade-Off (Sec 6.6 & 6.7A)', ...
                'Position', [80, 60, 1280, 760]);
    tl = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, sprintf('Sec 6.6 & 6.7A: Fin-Count Trade-Off (Fixed H = %.1f mm, t = %.2f mm | Optimum: %d Total Fins)', ...
          p0.H_stack*1e3, p0.t_fin*1e3, 2*N_vec(i_opt)), 'FontWeight', 'bold');

    nexttile; hold on;
    plot(2*N_vec, Tcpu,  '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'T_{CPU,IHS}');
    plot(2*N_vec, Tbase, '-s', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.6, 'DisplayName', 'T_{base}');
    plot(2*N_vec, Ts,    '-^', 'Color', [0.3 1.0 0.45], 'LineWidth', 1.6, 'DisplayName', 'T_{fin,root}');
    xline(2*p0.N_fins, '--', 'NH-D15 G2 (116)', 'Color', [1 1 1], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xline(2*N_vec(i_opt), '-.', sprintf('Opt (%d)', 2*N_vec(i_opt)), 'Color', [0.3 1.0 0.45], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    xlabel('Total Fin Count (Both Towers)'); ylabel('Temperature (degC)');
    title('CPU & Heatsink Temperatures vs. Total Fin Count');
    legend('Location', 'northeast');

    nexttile; hold on;
    yyaxis left
    plot(2*N_vec, Q1, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 1.9, 'DisplayName', 'Tower 1 Heat Q_1');
    plot(2*N_vec, Q2, '-s', 'Color', [1.0 0.45 0.65], 'LineWidth', 1.9, 'DisplayName', 'Tower 2 Heat Q_2');
    ylabel('Tower Heat Transfer Rate (W)');
    yyaxis right
    plot(2*N_vec, 0.5*(h1+h2), '--^', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.8, 'DisplayName', 'Mean h_{bar}');
    ylabel('Mean Convection Coeff h_{bar} (W/m^2-K)');
    xlabel('Total Fin Count (Both Towers)');
    title('Tower Heat-Transfer Split & Mean h_{bar} vs. Fin Count');
    legend('Location', 'best');

    nexttile; hold on;
    yyaxis left
    plot(2*N_vec, V_Ls, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.0, 'DisplayName', 'Airflow V_{dot}');
    ylabel('Operating Airflow V_{dot} (L/s)');
    yyaxis right
    plot(2*N_vec, dP_Pa, '--s', 'Color', [1.0 0.45 0.20], 'LineWidth', 1.9, 'DisplayName', 'Total \DeltaP');
    ylabel('Total 2-Tower Pressure Drop (Pa)');
    xlabel('Total Fin Count (Both Towers)');
    title('Aerodynamic Choking: Airflow Drop & Pressure Rise');
    legend('Location', 'best');

    nexttile; hold on;
    yyaxis left
    plot(2*N_vec, m_fin, '-o', 'Color', [0.3 1.0 0.45], 'LineWidth', 2.0, 'DisplayName', 'Total Fin Mass (kg)');
    ylabel('Fin Subsystem Mass (kg)');
    yyaxis right
    plot(2*N_vec(2:end), dT_per_100g(2:end), '--d', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.9, 'DisplayName', '-\DeltaT_{CPU} / 100g Al');
    yline(0, ':', 'Color', [1.0 0.35 0.35], 'LineWidth', 1.4, 'HandleVisibility', 'off');
    ylabel('Marginal Cooling Benefit (K per +100 g)');
    xlabel('Total Fin Count (Both Towers)');
    title('Economic Proxy: Material Mass & Diminishing Returns');
    legend('Location', 'best');

    apply_dark_theme(f4);
end

%% ========================================================================
%  11. PARAMETRIC STUDY B: FIN THICKNESS (SEC 6.7B -- ISOLATED VS COUPLED)
% =========================================================================
function T_tbl = run_fin_thickness_study(p0, out_dir)
    % Sweeps t_fin from 0.20 mm to 0.80 mm in two explicitly defined modes:
    %   Mode 1 (Fixed H & N): realistic envelope -> thicker fins narrow clear gap s
    %   Mode 2 (Fixed s & N): pure conduction isolation -> stack height H grows
    fprintf('\nRunning Study B: Fin Thickness Sweep (Fixed-H vs Fixed-s Modes)...\n');
    t_vec = [0.20, 0.25, 0.30, 0.35, 0.38, 0.43, 0.50, 0.60, 0.70, 0.80] * 1e-3;
    n = numel(t_vec);

    Tcpu_fixH = zeros(n,1); s_fixH = zeros(n,1); V_fixH = zeros(n,1); eta_fixH = zeros(n,1);
    Tcpu_fixS = zeros(n,1); H_fixS = zeros(n,1); V_fixS = zeros(n,1); eta_fixS = zeros(n,1);
    mass_vec  = zeros(n,1);

    for k = 1:n
        % Mode 1: Hold H_stack and N_fins constant -> s narrows
        p1 = p0;
        p1.t_fin = t_vec(k);
        p1.s_gap = (p0.H_stack - p1.N_fins * p1.t_fin) / (p1.N_fins - 1);
        r1 = solve_nh_d15_g2(p1, p0.dx_fast);
        Tcpu_fixH(k) = r1.T_cpu_ihs;
        s_fixH(k)    = r1.geom.s * 1e3;
        V_fixH(k)    = r1.aero.V_dot_Ls;
        eta_fixH(k)  = r1.fdm1.eta_f;

        % Mode 2: Hold s_gap and N_fins constant -> H_stack grows
        p2 = p0;
        p2.t_fin   = t_vec(k);
        p2.H_stack = (p2.N_fins - 1) * (p2.s_gap + p2.t_fin) + p2.t_fin;
        r2 = solve_nh_d15_g2(p2, p0.dx_fast);
        Tcpu_fixS(k) = r2.T_cpu_ihs;
        H_fixS(k)    = r2.geom.H_stack * 1e3;
        V_fixS(k)    = r2.aero.V_dot_Ls;
        eta_fixS(k)  = r2.fdm1.eta_f;
        mass_vec(k)  = r2.geom.m_fins_tot;
    end

    T_tbl = table(t_vec(:)*1e3, s_fixH, V_fixH, eta_fixH, Tcpu_fixH, ...
                  H_fixS, V_fixS, eta_fixS, Tcpu_fixS, mass_vec, ...
        'VariableNames', {'t_fin_mm', 'Mode1_s_mm', 'Mode1_V_Ls', 'Mode1_eta_f', 'Mode1_T_CPU_FixedH_C', ...
                          'Mode2_H_mm', 'Mode2_V_Ls', 'Mode2_eta_f', 'Mode2_T_CPU_FixedS_C', 'Fin_Mass_kg'});
    writetable(T_tbl, fullfile(out_dir, 'fin_thickness_study.csv'));

    f5 = figure('Name', 'Fig 5: Fin Thickness Parametric Study (Sec 6.7B)', ...
                'Position', [100, 100, 1200, 440]);
    tl = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Sec 6.7B: Effect of Fin Thickness (Fixed Envelope H vs. Isolated Conduction Fixed s)', 'FontWeight', 'bold');

    nexttile; hold on;
    plot(t_vec*1e3, Tcpu_fixH, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'Fixed H & N (s narrows)');
    plot(t_vec*1e3, Tcpu_fixS, '--s', 'Color', [1.0 0.80 0.1], 'LineWidth', 2.0, 'DisplayName', 'Fixed s & N (H grows)');
    xline(p0.t_fin*1e3, ':', 'Baseline (0.38 mm)', 'Color', [1 1 1], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    xlabel('Fin Thickness t (mm)'); ylabel('CPU IHS Temperature T_{CPU} (degC)');
    title('T_{CPU} vs. Fin Thickness');
    legend('Location', 'best');

    nexttile; hold on;
    yyaxis left
    plot(t_vec*1e3, eta_fixH, '-o', 'Color', [0.3 1.0 0.45], 'LineWidth', 2.0, 'DisplayName', 'Fin Eff \eta_f (Fixed H)');
    ylabel('Fin Efficiency \eta_f (-)');
    yyaxis right
    plot(t_vec*1e3, V_fixH, '--^', 'Color', [1.0 0.45 0.65], 'LineWidth', 1.8, 'DisplayName', 'Airflow V_{dot} (Fixed H)');
    plot(t_vec*1e3, V_fixS, ':d',  'Color', [1.0 0.80 0.1],  'LineWidth', 1.6, 'DisplayName', 'Airflow V_{dot} (Fixed s)');
    ylabel('Operating Airflow V_{dot} (L/s)');
    xlabel('Fin Thickness t (mm)');
    title('Conduction Gain (\eta_f) vs. Flow Restriction (V_{dot})');
    legend('Location', 'best');
    apply_dark_theme(f5);
end

%% ========================================================================
%  12. PARAMETRIC STUDY C: FIN STACK HEIGHT (SEC 6.7C)
% =========================================================================
function T_tbl = run_fin_height_study(p0, out_dir)
    % Defines fin height geometrically as vertical fin-stack height H_stack.
    % Held constant: clear gap s = 1.60 mm, t_fin = 0.38 mm, L_fin, B1, B2, RPM, P_CPU.
    % Geometric dependency: increasing H_stack adds fins at fixed pitch (1.98 mm)
    % and increases open frontal area A_open (valid while H is comparable to 138 mm fan).
    fprintf('\nRunning Study C: Fin Stack Height Sweep (Fixed s = %.2f mm, t = %.2f mm)...\n', ...
            p0.s_gap*1e3, p0.t_fin*1e3);
    N_vec = 35:5:75; % Exact integer fin counts -> H from ~68 mm to ~147 mm at strictly fixed s=1.60 mm
    n = numel(N_vec);

    H_mm = zeros(n,1); A_eff = zeros(n,1); V_Ls = zeros(n,1); h_m = zeros(n,1);
    Tcpu = zeros(n,1); Tbase = zeros(n,1); Ts = zeros(n,1); m_fin = zeros(n,1);

    for k = 1:n
        p = p0;
        p.N_fins  = N_vec(k);
        p.s_gap   = p0.s_gap;
        p.H_stack = (p.N_fins - 1) * (p.s_gap + p.t_fin) + p.t_fin;
        r = solve_nh_d15_g2(p, p0.dx_fast);

        H_mm(k)  = r.geom.H_stack * 1e3;
        A_eff(k) = r.geom.A_fin_eff_tot;
        V_Ls(k)  = r.aero.V_dot_Ls;
        h_m(k)   = r.conv.h_mean;
        Tcpu(k)  = r.T_cpu_ihs;
        Tbase(k) = r.T_base_bottom;
        Ts(k)    = r.T_s;
        m_fin(k) = r.geom.m_fins_tot;
    end

    T_tbl = table(H_mm, N_vec(:), 2*N_vec(:), A_eff, V_Ls, h_m, Ts, Tbase, Tcpu, m_fin, ...
        'VariableNames', {'H_stack_mm', 'N_per_Tower', 'N_Total', 'A_fin_eff_m2', ...
                          'V_dot_Ls', 'h_mean_Wm2K', 'T_s_C', 'T_Base_C', 'T_CPU_C', 'Fin_Mass_kg'});
    writetable(T_tbl, fullfile(out_dir, 'fin_height_study.csv'));

    f6 = figure('Name', 'Fig 6: Fin Stack Height Study (Sec 6.7C)', ...
                'Position', [120, 110, 1200, 440]);
    tl = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Sec 6.7C: Effect of Fin Stack Height H (Fixed Clear Gap s = 1.60 mm, t = 0.38 mm)', 'FontWeight', 'bold');

    nexttile; hold on;
    plot(H_mm, Tcpu,  '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'T_{CPU,IHS}');
    plot(H_mm, Tbase, '-s', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.6, 'DisplayName', 'T_{base}');
    plot(H_mm, Ts,    '-^', 'Color', [0.3 1.0 0.45], 'LineWidth', 1.6, 'DisplayName', 'T_{fin,root}');
    xline(p0.H_stack*1e3, '--', 'Baseline (113.2 mm)', 'Color', [1 1 1], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xline(138.0, ':', 'Fan Dia (138 mm)', 'Color', [1.0 0.45 0.45], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlabel('Fin Stack Height H (mm)'); ylabel('Temperature (degC)');
    title('Temperatures vs. Fin Stack Height');
    legend('Location', 'northeast');

    nexttile; hold on;
    yyaxis left
    plot(H_mm, A_eff, '-o', 'Color', [0.3 1.0 0.45], 'LineWidth', 2.0, 'DisplayName', 'Total Fin Area (m^2)');
    ylabel('Effective Fin Surface Area (m^2)');
    yyaxis right
    plot(H_mm, V_Ls, '--s', 'Color', [0.0 0.85 1.0], 'LineWidth', 1.9, 'DisplayName', 'Airflow V_{dot} (L/s)');
    ylabel('Operating Airflow V_{dot} (L/s)');
    xlabel('Fin Stack Height H (mm)');
    title('Surface Area & Airflow Scaling with Stack Height');
    legend('Location', 'southeast');
    apply_dark_theme(f6);
end

%% ========================================================================
%  13. PARAMETRIC STUDY D: FIN MATERIALS (SEC 6.7D)
% =========================================================================
function T_tbl = run_material_study(p0, out_dir)
    fprintf('\nRunning Study D: Fin Material Comparison (Thermal + Mass + Transient)...\n');
    % Candidate engineering fin materials with textbook k, rho, cp
    names = {'Carbon Steel', 'Al 6061-T6', 'Al 3003-H14', 'Al 1100-O (Base)', 'Copper C11000'};
    k_vec = [50.0,  167.0, 193.0, 222.0, 390.0];
    rho_v = [7850., 2700., 2730., 2710., 8900.];
    cp_v  = [486.0, 896.0, 893.0, 900.0, 386.0];
    mfg_note = {'Heavy/Low-k/Stamps well', 'Medium-k/Rigid/Costly stamp', ...
                'Good formability/Common', 'High-k/Soft/Optimal stamp', 'Best-k/Very heavy/High cost'};
    n = numel(names);

    Tcpu = zeros(n,1); Ts = zeros(n,1); eta1 = zeros(n,1); eta2 = zeros(n,1);
    mass_kg = zeros(n,1); Cth_fin = zeros(n,1); tau_s = zeros(n,1);

    for k = 1:n
        p = p0;
        p.k_fin  = k_vec(k);
        p.rho_Al = rho_v(k);
        p.cp_Al  = cp_v(k);
        r = solve_nh_d15_g2(p, p0.dx_fast);

        Tcpu(k)    = r.T_cpu_ihs;
        Ts(k)      = r.T_s;
        eta1(k)    = r.fdm1.eta_f;
        eta2(k)    = r.fdm2.eta_f;
        mass_kg(k) = r.geom.m_fins_tot;
        Cth_fin(k) = r.geom.C_th_fins;
        tau_s(k)   = r.tau_sec;
    end

    T_tbl = table(string(names(:)), k_vec(:), rho_v(:), cp_v(:), eta1, eta2, ...
                  Ts, Tcpu, mass_kg, Cth_fin, tau_s, string(mfg_note(:)), ...
        'VariableNames', {'Material', 'k_WmK', 'Density_kgm3', 'cp_JkgK', ...
                          'eta_f_T1', 'eta_f_T2', 'T_s_C', 'T_CPU_C', ...
                          'Fin_Mass_kg', 'Fin_Cth_JK', 'Transient_Tau_s', 'Engineering_Note'});
    writetable(T_tbl, fullfile(out_dir, 'material_comparison.csv'));

    f7 = figure('Name', 'Fig 7: Fin Material Comparison (Sec 6.7D)', ...
                'Position', [100, 90, 1320, 440]);
    tl = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Sec 6.7D: Fin Material Comparison (Thermal Performance, Mass & Thermal Inertia)', 'FontWeight', 'bold');
    cats = categorical(names, names);

    nexttile; hold on;
    b1 = bar(cats, [Tcpu, Ts]);
    b1(1).FaceColor = [0.0 0.85 1.0];
    b1(2).FaceColor = [1.0 0.80 0.1];
    ylabel('Temperature (degC)');
    title('T_{CPU} & Fin Root T_s by Material');
    legend({'T_{CPU,IHS}', 'T_{fin,root}'}, 'Location', 'northeast');

    nexttile; hold on;
    b2 = bar(cats, mass_kg, 0.55);
    b2.FaceColor = [1.0 0.45 0.65];
    for k = 1:n
        text(k, mass_kg(k) + 0.08, sprintf('%.2f kg', mass_kg(k)), ...
             'HorizontalAlignment', 'center', 'Color', [1 1 1], 'FontSize', 8.5);
    end
    ylabel('Total Fin Subsystem Mass (kg)');
    title('Mass Penalty (Socket Load & Cost Proxy)');

    nexttile; hold on;
    yyaxis left
    plot(1:n, eta1, '-o', 'Color', [0.3 1.0 0.45], 'LineWidth', 2.0, 'DisplayName', 'Fin Efficiency \eta_f');
    ylabel('Tower 1 Fin Efficiency \eta_f (-)');
    yyaxis right
    plot(1:n, tau_s, '--s', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.9, 'DisplayName', 'Time Constant \tau');
    ylabel('Transient Time Constant \tau (s)');
    xticks(1:n); xticklabels(names); xtickangle(20);
    title('Fin Efficiency & Transient Thermal Inertia');
    legend('Location', 'best');
    apply_dark_theme(f7);
end

%% ========================================================================
%  14. PARAMETRIC STUDY E: FAN SPEED WITHIN RATED 300-1500 RPM (SEC 6.7E)
% =========================================================================
function T_tbl = run_fan_speed_study(p0, out_dir)
    % Strictly within manufacturer rated operating range: 300-1500 RPM (20-100% PWM).
    % Includes datasheet PWM checkpoints: 300, 600, 900, 1200, 1500 RPM.
    fprintf('\nRunning Study E: Fan Speed Sweep (Rated 300-1500 RPM via Affinity Laws)...\n');
    rpm_vec = [300, 450, 600, 750, 900, 1050, 1200, 1350, 1500];
    pwm_est = rpm_vec / 1500.0 * 100.0;
    n = numel(rpm_vec);

    V_Ls = zeros(n,1); U_ms = zeros(n,1); dP_Pa = zeros(n,1); Re_Dh = zeros(n,1);
    h_m = zeros(n,1); Tcpu = zeros(n,1); Tbase = zeros(n,1); Ts = zeros(n,1);
    Tair_o = zeros(n,1); rad_pct = zeros(n,1); P_elec = zeros(n,1);

    for k = 1:n
        p = p0;
        p.rpm = rpm_vec(k);
        r = solve_nh_d15_g2(p, p0.dx_fast);

        V_Ls(k)    = r.aero.V_dot_Ls;
        U_ms(k)    = r.aero.U;
        dP_Pa(k)   = r.aero.dP_total;
        Re_Dh(k)   = r.conv.Re_Dh;
        h_m(k)     = r.conv.h_mean;
        Tcpu(k)    = r.T_cpu_ihs;
        Tbase(k)   = r.T_base_bottom;
        Ts(k)      = r.T_s;
        Tair_o(k)  = r.T_air_out;
        rad_pct(k) = r.rad_share_pct;
        P_elec(k)  = r.aero.P_fan_elec;
    end

    T_tbl = table(rpm_vec(:), pwm_est(:), V_Ls, U_ms, dP_Pa, Re_Dh, h_m, ...
                  Tair_o, Ts, Tbase, Tcpu, rad_pct, P_elec, ...
        'VariableNames', {'RPM', 'PWM_pct', 'V_dot_Ls', 'U_ms', 'dP_Total_Pa', ...
                          'Re_Dh', 'h_mean_Wm2K', 'T_Air_Out_C', 'T_s_C', ...
                          'T_Base_C', 'T_CPU_C', 'Radiation_Share_pct', 'Est_Fan_Elec_Power_W'});
    writetable(T_tbl, fullfile(out_dir, 'fan_speed_study.csv'));

    f8 = figure('Name', 'Fig 8: Fan Speed Parametric Study (Sec 6.7E)', ...
                'Position', [90, 80, 1340, 440]);
    tl = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Sec 6.7E: Fan Speed Study Within Rated 300-1500 RPM (20-100% PWM)', 'FontWeight', 'bold');

    % Panel 8A: Scaled Affinity Fan Curves vs System Resistance
    nexttile; hold on;
    g0 = compute_geometry(p0);
    rpms_plot = [600, 900, 1200, 1500];
    cols = {[1.0 0.45 0.65], [1.0 0.80 0.1], [0.3 1.0 0.45], [0.0 0.85 1.0]};
    for k = 1:numel(rpms_plot)
        sc = rpms_plot(k) / p0.rpm_rated_max;
        Vg = linspace(0, p0.fan_V_1500(end)*sc, 80);
        dPg = arrayfun(@(v) 2 * eval_fan_curve_single(v, rpms_plot(k), p0), Vg);
        plot(Vg*1e3, dPg, '-', 'Color', cols{k}, 'LineWidth', 1.8, 'DisplayName', sprintf('%d RPM', rpms_plot(k)));
    end
    V_sys = linspace(0, p0.fan_V_1500(end), 100);
    dP_sys = ((12 * p0.mu_air * (p0.B1 + p0.B2)) / (g0.s^2)) * (V_sys / g0.A_open) + ...
             2 * 0.5 * p0.K_loss * p0.rho_air * (V_sys / g0.A_open).^2;
    plot(V_sys*1e3, dP_sys, '--', 'Color', [1 1 1], 'LineWidth', 1.8, 'DisplayName', 'Heatsink Curve');
    ylim([0, 2 * p0.fan_dP_1500(1) * 1.1]);
    xlabel('Volumetric Airflow V_{dot} (L/s)'); ylabel('Total Pressure \DeltaP (Pa)');
    title('Affinity-Scaled 2-Fan Curves');
    legend('Location', 'northeast', 'FontSize', 7.5);

    % Panel 8B: Temperatures vs RPM
    nexttile; hold on;
    plot(rpm_vec, Tcpu,   '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'T_{CPU,IHS}');
    plot(rpm_vec, Tbase,  '-s', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.6, 'DisplayName', 'T_{base}');
    plot(rpm_vec, Ts,     '-^', 'Color', [0.3 1.0 0.45], 'LineWidth', 1.6, 'DisplayName', 'T_{fin,root}');
    plot(rpm_vec, Tair_o, '--', 'Color', [1.0 0.45 0.65], 'LineWidth', 1.5, 'DisplayName', 'T_{air,out}');
    yline(p0.T_cpu_ref_lim, '--', '95 C Ref', 'Color', [1.0 0.35 0.35], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlabel('Fan Speed (RPM)'); ylabel('Temperature (degC)');
    title('Temperatures vs. Rated Fan Speed');
    legend('Location', 'northeast');

    % Panel 8C: h_bar & Radiation Share vs RPM
    nexttile; hold on;
    yyaxis left
    plot(rpm_vec, h_m, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.0, 'DisplayName', 'Mean h_{bar}');
    ylabel('Mean Convection Coeff h_{bar} (W/m^2-K)');
    yyaxis right
    plot(rpm_vec, rad_pct, '--s', 'Color', [1.0 0.55 0.15], 'LineWidth', 1.8, 'DisplayName', 'Radiation Share (%)');
    ylabel('Radiation Share of Total Heat (%)');
    xlabel('Fan Speed (RPM)');
    title('Convection Coeff & Radiation Share vs. RPM');
    legend('Location', 'best');
    apply_dark_theme(f8);
end

%% ========================================================================
%  15. PARAMETRIC STUDY F: CPU POWER LEVELS (SEC 6.7F)
% =========================================================================
function T_tbl = run_cpu_power_study(p0, out_dir)
    fprintf('\nRunning Study F: CPU Thermal Power Sweep (65 W to 300 W)...\n');
    P_vec = [65, 95, 125, 150, 180, 210, 240, 270, 300];
    n = numel(P_vec);

    Tcpu = zeros(n,1); Tbase = zeros(n,1); Ts = zeros(n,1); Tair_o = zeros(n,1);
    Qc = zeros(n,1); Qr = zeros(n,1); rad_pct = zeros(n,1); Q_pipe = zeros(n,1);

    for k = 1:n
        p = p0;
        p.P_cpu = P_vec(k);
        r = solve_nh_d15_g2(p, p0.dx_fast);

        Tcpu(k)    = r.T_cpu_ihs;
        Tbase(k)   = r.T_base_bottom;
        Ts(k)      = r.T_s;
        Tair_o(k)  = r.T_air_out;
        Qc(k)      = r.Q_conv_tot;
        Qr(k)      = r.Q_rad_tot;
        rad_pct(k) = r.rad_share_pct;
        Q_pipe(k)  = r.Q_per_pipe;
    end

    T_tbl = table(P_vec(:), Q_pipe, Qc, Qr, rad_pct, Tair_o, Ts, Tbase, Tcpu, ...
        'VariableNames', {'P_CPU_W', 'Q_per_Pipe_W', 'Q_conv_W', 'Q_rad_W', ...
                          'Radiation_Share_pct', 'T_Air_Out_C', 'T_s_C', 'T_Base_C', 'T_CPU_C'});
    writetable(T_tbl, fullfile(out_dir, 'cpu_power_study.csv'));

    f9 = figure('Name', 'Fig 9: CPU Power Study & Heat-Pipe Load Check (Sec 6.7F)', ...
                'Position', [110, 90, 1240, 440]);
    tl = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Sec 6.7F: Effect of Processor Power Level (1500 RPM Baseline)', 'FontWeight', 'bold');

    nexttile; hold on;
    plot(P_vec, Tcpu,   '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'T_{CPU,IHS}');
    plot(P_vec, Tbase,  '-s', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.6, 'DisplayName', 'T_{base}');
    plot(P_vec, Ts,     '-^', 'Color', [0.3 1.0 0.45], 'LineWidth', 1.6, 'DisplayName', 'T_{fin,root}');
    plot(P_vec, Tair_o, '--', 'Color', [1.0 0.45 0.65], 'LineWidth', 1.5, 'DisplayName', 'T_{air,out}');
    yline(p0.T_cpu_ref_lim, '--', '95 C Throttle Ref', 'Color', [1.0 0.35 0.35], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    xlabel('CPU Thermal Power P_{CPU} (W)'); ylabel('Temperature (degC)');
    title('Component Temperatures vs. CPU Power');
    legend('Location', 'northwest');

    nexttile; hold on;
    yyaxis left
    plot(P_vec, Q_pipe, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.0, 'DisplayName', 'Per-Pipe Load (P/8)');
    yline(p0.Q_hp_lit_low,  '--', 'Lit. Lower Ref (35 W/pipe)', 'Color', [1.0 0.80 0.1], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    yline(p0.Q_hp_lit_high, ':',  'Lit. Upper Ref (55 W/pipe)', 'Color', [1.0 0.35 0.35], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    ylabel('Heat Load per Pipe (W/pipe)');
    yyaxis right
    plot(P_vec, rad_pct, '--s', 'Color', [0.3 1.0 0.45], 'LineWidth', 1.8, 'DisplayName', 'Radiation Share (%)');
    ylabel('Radiation Share (%)');
    xlabel('CPU Thermal Power P_{CPU} (W)');
    title('Per-Pipe Load vs. Illustrative Literature Band');
    legend('Location', 'northwest');
    apply_dark_theme(f9);
end

%% ========================================================================
%  16. NUMERICAL VERIFICATION: MESH, ANALYTICAL, ENERGY & SENSITIVITY
% =========================================================================
function [T_mesh, T_sens] = run_validation_and_sensitivity(p0, base, out_dir)
    fprintf('\nRunning Stage 8: Mesh Independence, Analytical Checks & Sensitivity...\n');

    % --- A. Mesh Independence Study ---
    dx_vec = [2.0, 1.0, 0.5, 0.25] * 1e-3;
    nm = numel(dx_vec);
    nodes_1 = zeros(nm,1); Tcpu_m = zeros(nm,1); Ts_m = zeros(nm,1);
    eta1_m  = zeros(nm,1); err_fdm1 = zeros(nm,1); err_glob = zeros(nm,1);

    for k = 1:nm
        r = solve_nh_d15_g2(p0, dx_vec(k));
        nodes_1(k)  = r.fdm1.Nnodes;
        Tcpu_m(k)   = r.T_cpu_ihs;
        Ts_m(k)     = r.T_s;
        eta1_m(k)   = r.fdm1.eta_f;
        err_fdm1(k) = r.fdm1.energy_err_pct;
        err_glob(k) = r.global_energy_err_pct;
    end

    % --- B. Exact 1D Analytical Benchmark on Same 2D Solver ---
    % Place a uniform Dirichlet strip at y = 0 (phi = 1) with adiabatic edges
    % on x=0, x=L/2, y=B1/2 -> exact solution is eta_1D = tanh(m*B1/2)/(m*B1/2)
    h_ref = base.conv.h_1;
    m_ref = sqrt(2 * h_ref / (p0.k_fin * p0.t_fin));
    L_c1d = p0.B1 / 2;
    eta_1D_exact = tanh(m_ref * L_c1d) / (m_ref * L_c1d);
    eta_1D_fdm   = verify_1d_analytical_fdm(p0.L_fin, p0.B1, p0.t_fin, p0.k_fin, h_ref, p0.dx_report);
    err_1D_pct   = abs(eta_1D_fdm - eta_1D_exact) / eta_1D_exact * 100.0;

    % --- C. Approximate Schmidt Equivalent Circular Fin (Geometry Differs!) ---
    A_cell = (p0.L_fin * p0.B1) / p0.N_p;
    r_eq   = sqrt(A_cell / pi);
    mr_o   = m_ref * p0.r_o;
    mr_eq  = m_ref * r_eq;
    eta_schmidt = (2 * p0.r_o / (m_ref * (r_eq^2 - p0.r_o^2))) * ...
                  (besselk(1, mr_o)*besseli(1, mr_eq) - besseli(1, mr_o)*besselk(1, mr_eq)) / ...
                  (besseli(0, mr_o)*besselk(1, mr_eq) + besselk(0, mr_o)*besseli(1, mr_eq));
    diff_schmidt_pct = abs(eta1_m(end) - eta_schmidt) / eta_schmidt * 100.0;

    fprintf('  Exact 1D FDM Verification: Analytical = %.5f | 2D FDM = %.5f (Err = %.4f%%)\n', ...
            eta_1D_exact, eta_1D_fdm, err_1D_pct);
    fprintf('  Approx. Schmidt Circular Fin (Tower 1): Bessel = %.4f | 2D FDM = %.4f (Diff = %.2f%%; geom differs)\n', ...
            eta_schmidt, eta1_m(end), diff_schmidt_pct);

    T_mesh = table(dx_vec(:)*1e3, nodes_1, Ts_m, Tcpu_m, eta1_m, err_fdm1, err_glob, ...
                   repmat(eta_1D_exact, nm, 1), repmat(eta_1D_fdm, nm, 1), repmat(eta_schmidt, nm, 1), ...
        'VariableNames', {'dx_mm', 'QuadI_Nodes_T1', 'T_s_C', 'T_CPU_C', 'eta_f_T1', ...
                          'FDM_Energy_Err_pct', 'Global_Energy_Err_pct', ...
                          'Exact_1D_Analytical_eta', 'Exact_1D_FDM_eta', 'Approx_Schmidt_Bessel_eta'});
    writetable(T_mesh, fullfile(out_dir, 'mesh_independence_validation.csv'));

    % --- D. Uncertainty Sensitivity Analysis (One-At-A-Time Tornado) ---
    cases = {
        'Fin Spacing s (1.50-1.65 mm)',       's_gap',         0.00150, 0.00165;
        'Fin Thickness t (0.35-0.43 mm)',     't_fin',         0.00035, 0.00043;
        'Fin Conductivity k_f (163-237)',     'k_fin',         163.0,   237.0;
        'Base Thickness t_base (2.0-6.0 mm)', 't_base',        0.0020,  0.0060;
        'TIM Conductivity k_TIM (3-12)',      'k_TIM',         3.0,     12.0;
        'TIM Thickness t_TIM (20-80 um)',     't_TIM',         20e-6,   80e-6;
        'Base-Pipe h_bp (1e4-3e5 W/m2K)',     'h_bp',          1.0e4,   3.0e5;
        'Heat-Pipe R_hp (0.05-0.25 K/W)',     'R_hp_pipe',     0.05,    0.25;
        'IHS Contact Area (1.0-1.69e-3 m2)',  'A_ihs_contact', 1.0e-3,  1.6875e-3;
        'Fin Emissivity eps (0.045-0.25)',    'emissivity',    0.045,   0.25;
        'Base Convexity Hc (0-80 um)',        'Hc_convex',     0.0,     80e-6;
        'Minor Loss K_loss (1.0-2.4)',        'K_loss',        1.0,     2.4
    };
    ns = size(cases, 1);
    T_lo = zeros(ns,1); T_hi = zeros(ns,1); dT_swing = zeros(ns,1);
    rad_hi = zeros(ns,1);

    for k = 1:ns
        fld = cases{k, 2};
        p_lo = p0; p_lo.(fld) = cases{k, 3};
        p_hi = p0; p_hi.(fld) = cases{k, 4};
        if strcmp(fld, 's_gap') || strcmp(fld, 't_fin')
            p_lo.H_stack = (p_lo.N_fins - 1)*(p_lo.s_gap + p_lo.t_fin) + p_lo.t_fin;
            p_hi.H_stack = (p_hi.N_fins - 1)*(p_hi.s_gap + p_hi.t_fin) + p_hi.t_fin;
        end
        r_lo = solve_nh_d15_g2(p_lo, p0.dx_fast);
        r_hi = solve_nh_d15_g2(p_hi, p0.dx_fast);
        T_lo(k)     = r_lo.T_cpu_ihs;
        T_hi(k)     = r_hi.T_cpu_ihs;
        dT_swing(k) = abs(T_hi(k) - T_lo(k));
        rad_hi(k)   = r_hi.rad_share_pct;
    end

    T_sens = table(string(cases(:,1)), cell2mat(cases(:,3)), cell2mat(cases(:,4)), ...
                   T_lo, T_hi, T_hi - T_lo, dT_swing, rad_hi, ...
                   repmat(base.T_cpu_ihs, ns, 1), repmat(base.global_energy_err_pct, ns, 1), ...
        'VariableNames', {'Uncertain_Parameter', 'Low_Value', 'High_Value', ...
                          'T_CPU_Low_C', 'T_CPU_High_C', 'Delta_T_High_minus_Low_K', ...
                          'Abs_Swing_K', 'Rad_Share_at_High_pct', ...
                          'Baseline_T_CPU_C', 'Baseline_Global_Energy_Err_pct'});
    writetable(T_sens, fullfile(out_dir, 'energy_balance_and_sensitivity.csv'));

    % --- FIGURE 10: Mesh Convergence, Energy Balance & Tornado Sensitivity
    f10 = figure('Name', 'Fig 10: Mesh Convergence, Verification & Sensitivity', ...
                 'Position', [70, 70, 1360, 460]);
    tl = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Stage 8 Verification: Mesh Independence, Energy Conservation & Parameter Sensitivity', 'FontWeight', 'bold');

    nexttile; hold on;
    semilogx(nodes_1, Tcpu_m, '-o', 'Color', [0.0 0.85 1.0], 'LineWidth', 2.2, 'DisplayName', 'T_{CPU,IHS}');
    xlabel('Quadrant I Grid Nodes (log scale)'); ylabel('Predicted T_{CPU} (degC)');
    title('Mesh Independence of T_{CPU}');
    legend('Location', 'best');

    nexttile; hold on;
    semilogx(nodes_1, eta1_m, '-s', 'Color', [0.3 1.0 0.45], 'LineWidth', 2.0, 'DisplayName', '2D FDM \eta_f (Tower 1)');
    yline(eta_schmidt, '--', sprintf('Approx. Schmidt (%.4f)', eta_schmidt), ...
          'Color', [1.0 0.80 0.1], 'LineWidth', 1.5, 'DisplayName', 'Schmidt Circular Approx.');
    xlabel('Quadrant I Grid Nodes (log scale)'); ylabel('Fin Efficiency \eta_f (-)');
    title(sprintf('Validation (1D Exact Err: %.3f%%)', err_1D_pct));
    legend('Location', 'best', 'FontSize', 8);

    nexttile; hold on;
    [sw_sorted, ord] = sort(dT_swing, 'ascend');
    lbls_s = cases(ord, 1);
    barh(1:ns, sw_sorted, 0.65, 'FaceColor', [1.0 0.45 0.65]);
    yticks(1:ns); yticklabels(lbls_s);
    xlabel('Total T_{CPU} Swing |\DeltaT_{CPU}| (K)');
    title('Uncertainty Sensitivity (Tornado)');
    apply_dark_theme(f10);
end

function eta_1d_fdm = verify_1d_analytical_fdm(L_fin, B_fin, t_fin, k_fin, h_eff, dx_target)
    % Exact 1D test case inside the 2D FDM matrix structure:
    % Dirichlet phi = 1 along entire bottom edge j = 1 (y = 0); adiabatic on all other edges.
    Nx = max(12, round((L_fin / 2) / dx_target) + 1);
    Ny = max(8,  round((B_fin / 2) / dx_target) + 1);
    dx = (L_fin / 2) / (Nx - 1);
    dy = (B_fin / 2) / (Ny - 1);
    Nnodes = Nx * Ny;

    I = zeros(5 * Nnodes, 1); J = zeros(5 * Nnodes, 1); V = zeros(5 * Nnodes, 1);
    b = zeros(Nnodes, 1); cnt = 0;
    m2 = (2.0 * h_eff) / (k_fin * t_fin);
    idx2 = 1 / dx^2; idy2 = 1 / dy^2;
    diag_v = 2 * idx2 + 2 * idy2 + m2;

    for i = 1:Nx
        col_off = (i - 1) * Ny;
        for j = 1:Ny
            row = col_off + j;
            if j == 1
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row; V(cnt) = 1.0; b(row) = 1.0;
                continue;
            end
            cnt = cnt + 1; I(cnt) = row; J(cnt) = row; V(cnt) = diag_v;
            if i == 1
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + Ny; V(cnt) = -2 * idx2;
            elseif i == Nx
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - Ny; V(cnt) = -2 * idx2;
            else
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + Ny; V(cnt) = -idx2;
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - Ny; V(cnt) = -idx2;
            end
            if j == Ny
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - 1; V(cnt) = -2 * idy2;
            else
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row + 1; V(cnt) = -idy2;
                cnt = cnt + 1; I(cnt) = row; J(cnt) = row - 1; V(cnt) = -idy2;
            end
        end
    end
    A = sparse(I(1:cnt), J(1:cnt), V(1:cnt), Nnodes, Nnodes);
    phi_q = reshape(A \ b, [Ny, Nx]);

    % Integrate along y using trapezoidal weights from y=0 to y=B/2
    wy = ones(Ny, 1); wy(1) = 0.5; wy(end) = 0.5;
    eta_1d_fdm = sum(phi_q(:, 1) .* wy * dy) / (B_fin / 2);
end

%% ========================================================================
%  17. GRAPHICS & DARK-THEME HELPERS (BLACK BG, WHITE FONT, GRIDLINES)
% =========================================================================
function draw_pipe_circles(N_p, L_0, r_o)
    th = linspace(0, 2*pi, 40);
    if N_p == 1
        px = 0;
    else
        px = linspace(-L_0/2, L_0/2, N_p);
    end
    for k = 1:numel(px)
        plot((px(k) + r_o*cos(th))*1e3, (r_o*sin(th))*1e3, 'w-', 'LineWidth', 1.2);
    end
end

function cmap = get_dark_cmap()
    if exist('turbo', 'file')
        cmap = turbo(256);
    else
        cmap = hot(256);
    end
end

function apply_dark_theme(fig)
    % Forces black background, white font colors, and visible gridlines
    % across all axes, tiledlayouts, legends, and colorbars.
    set(fig, 'Color', [0 0 0]);

    % Style tiledlayout titles/subtitles if present
    tls = findall(fig, 'Type', 'tiledlayout');
    for k = 1:numel(tls)
        if isprop(tls(k), 'Title') && ~isempty(tls(k).Title)
            tls(k).Title.Color = [1 1 1];
        end
        if isprop(tls(k), 'Subtitle') && ~isempty(tls(k).Subtitle)
            tls(k).Subtitle.Color = [0.9 0.9 0.9];
        end
    end

    % Style all axes
    axs = findall(fig, 'Type', 'axes');
    for k = 1:numel(axs)
        ax = axs(k);
        set(ax, 'Color', [0 0 0], 'XColor', [1 1 1], 'ZColor', [1 1 1], ...
                'GridColor', [0.45 0.45 0.45], 'GridAlpha', 0.65, ...
                'MinorGridColor', [0.30 0.30 0.30]);
        grid(ax, 'on');
        if numel(ax.YAxis) == 2
            ax.YAxis(1).Color = [1 1 1];
            ax.YAxis(2).Color = [1 1 1];
        else
            set(ax, 'YColor', [1 1 1]);
        end
        if ~isempty(ax.Title),  ax.Title.Color  = [1 1 1]; end
        if ~isempty(ax.XLabel), ax.XLabel.Color = [1 1 1]; end
        if ~isempty(ax.YLabel), ax.YLabel.Color = [1 1 1]; end
        if ~isempty(ax.ZLabel), ax.ZLabel.Color = [1 1 1]; end
    end

    % Style all legends
    legs = findall(fig, 'Type', 'legend');
    for k = 1:numel(legs)
        set(legs(k), 'Color', [0.08 0.08 0.08], 'TextColor', [1 1 1], ...
                     'EdgeColor', [0.6 0.6 0.6]);
    end

    % Style all colorbars
    cbs = findall(fig, 'Type', 'colorbar');
    for k = 1:numel(cbs)
        set(cbs(k), 'Color', [1 1 1]);
        if ~isempty(cbs(k).Label)
            cbs(k).Label.Color = [1 1 1];
        end
    end
end
