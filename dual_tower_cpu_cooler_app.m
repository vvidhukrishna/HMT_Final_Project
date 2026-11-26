function dual_tower_cpu_cooler_app()
% =========================================================================
% DUAL-TOWER HEAT-PIPE CPU COOLER: COUPLED AERODYNAMIC-THERMAL SOLVER & GUI
% =========================================================================
% Implements:
%   Step 1: Fixed-height parametric fin geometry (N, s, A_open, A_CSA)
%   Step 2: Dual-tower series aerodynamics (Mode A fan curve & Mode B s_min)
%   Step 3: Teertstra-Yovanovich-Culham parallel-plate convection (h_bar)
%   Step 4: Normalized 2D sparse FDM fin PDE (Quadrant I symmetry + ghosts)
%   Step 5: Coupled epsilon-NTU series air preheating & T1(x,y), T2(x,y)
%   Step 6: U-pipe radial/axial conduction chain to T_CPU + coolant limits
%
% Requirements: Core MATLAB (R2019b or newer). No toolboxes required.
% =========================================================================

    clc;
    p0 = get_reference_params();
    validate_geometry(p0);

    % Shared application state
    state.params = p0;
    state.mesh_dx_gui = p0.dx_gui; % Faster mesh for real-time sliders

    % --- Build Interactive Dashboard UI ---
    fig = uifigure('Name', 'Dual-Tower CPU Cooler Thermal Analyzer', ...
                   'Position', [60, 40, 1400, 840], ...
                   'Color', [0.96, 0.97, 0.98]);

    mainGrid = uigridlayout(fig, [1, 2]);
    mainGrid.ColumnWidth = {350, '1x'};
    mainGrid.Padding = [10, 10, 10, 10];
    mainGrid.ColumnSpacing = 12;

    % ================= LEFT PANEL: CONTROLS & READOUTS ===================
    ctrlPanel = uipanel(mainGrid, 'Title', 'Design Parameters & Controls', ...
                        'FontWeight', 'bold', 'BackgroundColor', [1, 1, 1]);
    ctrlGrid = uigridlayout(ctrlPanel, [19, 2]);
    ctrlGrid.RowHeight = {22, 32, 30, 22, 32, 22, 32, 22, 32, 22, 32, 22, 32, 26, 26, 36, 36, 36, '1x'};
    ctrlGrid.ColumnWidth = {'1x', '1x'};
    ctrlGrid.RowSpacing = 4;
    ctrlGrid.Padding = [10, 8, 10, 8];

    % 1. Fin Count per Stack N (updates s automatically inside fixed H)
    lblN = uilabel(ctrlGrid, 'Text', '', 'FontWeight', 'bold');
    lblN.Layout.Row = 1; lblN.Layout.Column = [1, 2];

    sldN = uislider(ctrlGrid, 'Limits', [p0.N_sweep_min, p0.N_sweep_max], ...
                    'Value', p0.N_ref, 'MajorTicks', p0.N_sweep_min:10:p0.N_sweep_max);
    sldN.Layout.Row = 2; sldN.Layout.Column = [1, 2];

    btnNminus = uibutton(ctrlGrid, 'Text', '-5 / Stack (-10 Total)', ...
                         'BackgroundColor', [0.92, 0.94, 0.98]);
    btnNminus.Layout.Row = 3; btnNminus.Layout.Column = 1;

    btnNplus = uibutton(ctrlGrid, 'Text', '+5 / Stack (+10 Total)', ...
                        'BackgroundColor', [0.92, 0.94, 0.98]);
    btnNplus.Layout.Row = 3; btnNplus.Layout.Column = 2;

    % 2. Fin Thickness t (mm)
    lblT = uilabel(ctrlGrid, 'Text', '', 'FontWeight', 'bold');
    lblT.Layout.Row = 4; lblT.Layout.Column = [1, 2];

    sldT = uislider(ctrlGrid, 'Limits', [0.2, 1.2], 'Value', p0.t * 1e3);
    sldT.Layout.Row = 5; sldT.Layout.Column = [1, 2];

    % 3. Stack Height H (mm)
    lblH = uilabel(ctrlGrid, 'Text', '', 'FontWeight', 'bold');
    lblH.Layout.Row = 6; lblH.Layout.Column = [1, 2];

    sldH = uislider(ctrlGrid, 'Limits', [80, 160], 'Value', p0.H * 1e3);
    sldH.Layout.Row = 7; sldH.Layout.Column = [1, 2];

    % 4. Fan Speed (% of Nominal RPM -> Affinity Scaling)
    lblRPM = uilabel(ctrlGrid, 'Text', '', 'FontWeight', 'bold');
    lblRPM.Layout.Row = 8; lblRPM.Layout.Column = [1, 2];

    sldRPM = uislider(ctrlGrid, 'Limits', [40, 130], 'Value', 100);
    sldRPM.Layout.Row = 9; sldRPM.Layout.Column = [1, 2];

    % 5. CPU Power P_CPU (W)
    lblP = uilabel(ctrlGrid, 'Text', '', 'FontWeight', 'bold');
    lblP.Layout.Row = 10; lblP.Layout.Column = [1, 2];

    sldP = uislider(ctrlGrid, 'Limits', [50, 260], 'Value', p0.P_cpu);
    sldP.Layout.Row = 11; sldP.Layout.Column = [1, 2];

    % 6. Fin Material Conductivity k_f (W/m*K)
    lblKf = uilabel(ctrlGrid, 'Text', '', 'FontWeight', 'bold');
    lblKf.Layout.Row = 12; lblKf.Layout.Column = [1, 2];

    sldKf = uislider(ctrlGrid, 'Limits', [45, 400], 'Value', p0.k_f);
    sldKf.Layout.Row = 13; sldKf.Layout.Column = [1, 2];

    lblMat = uilabel(ctrlGrid, 'Text', 'Material Preset:');
    lblMat.Layout.Row = 14; lblMat.Layout.Column = 1;

    ddMat = uidropdown(ctrlGrid, ...
        'Items', {'Al 1100 (205 W/m·K)', 'Al 6061 (167 W/m·K)', ...
                  'Copper (390 W/m·K)', 'Carbon Steel (50 W/m·K)'}, ...
        'ItemsData', [205, 167, 390, 50], 'Value', 205);
    ddMat.Layout.Row = 14; ddMat.Layout.Column = 2;

    % Status Banner
    lblStatus = uilabel(ctrlGrid, 'Text', 'Status: SAFE', ...
                        'HorizontalAlignment', 'center', ...
                        'FontWeight', 'bold', 'FontSize', 12, ...
                        'BackgroundColor', [0.85, 0.96, 0.87], ...
                        'FontColor', [0.05, 0.42, 0.12]);
    lblStatus.Layout.Row = 15; lblStatus.Layout.Column = [1, 2];

    % Action Buttons
    btnSweeps = uibutton(ctrlGrid, 'Text', 'Generate All Parametric Plots & Table', ...
                         'FontWeight', 'bold', ...
                         'BackgroundColor', [0.12, 0.44, 0.78], ...
                         'FontColor', [1, 1, 1]);
    btnSweeps.Layout.Row = 16; btnSweeps.Layout.Column = [1, 2];

    btnValid = uibutton(ctrlGrid, 'Text', 'Run Mesh Independence & Bessel Validation', ...
                        'FontWeight', 'bold', ...
                        'BackgroundColor', [0.22, 0.56, 0.42], ...
                        'FontColor', [1, 1, 1]);
    btnValid.Layout.Row = 17; btnValid.Layout.Column = [1, 2];

    btnReset = uibutton(ctrlGrid, 'Text', 'Reset Reference Geometry', ...
                        'BackgroundColor', [0.92, 0.92, 0.92]);
    btnReset.Layout.Row = 18; btnReset.Layout.Column = [1, 2];

    % Live Numeric Readout Box
    txtSummary = uitextarea(ctrlGrid, 'Editable', 'off', ...
                            'FontName', 'Consolas', 'FontSize', 10);
    txtSummary.Layout.Row = 19; txtSummary.Layout.Column = [1, 2];

    % ================= RIGHT PANEL: 3D & 2D VISUALIZATIONS ===============
    visGrid = uigridlayout(mainGrid, [2, 2]);
    visGrid.RowHeight = {'1.25x', '1x'};
    visGrid.ColumnWidth = {'1x', '1x'};
    visGrid.RowSpacing = 8;
    visGrid.ColumnSpacing = 8;

    % Top Span: 3D Dual-Tower Thermal Model
    ax3d = uiaxes(visGrid);
    ax3d.Layout.Row = 1; ax3d.Layout.Column = [1, 2];

    % Bottom Left: Stack 1 2D Fin Contour T1(x, y)
    axT1 = uiaxes(visGrid);
    axT1.Layout.Row = 2; axT1.Layout.Column = 1;

    % Bottom Right: Stack 2 2D Fin Contour T2(x, y)
    axT2 = uiaxes(visGrid);
    axT2.Layout.Row = 2; axT2.Layout.Column = 2;

    % Safe colormap compatible across MATLAB versions
    if exist('turbo', 'file')
        cmap = turbo(256);
    else
        cmap = hot(256);
    end
    colormap(ax3d, cmap); colormap(axT1, cmap); colormap(axT2, cmap);

    % ================= CALLBACK WIRING ===================================
    sldN.ValueChangedFcn   = @(~, ~) update_dashboard();
    sldT.ValueChangedFcn   = @(~, ~) update_dashboard();
    sldH.ValueChangedFcn   = @(~, ~) update_dashboard();
    sldRPM.ValueChangedFcn = @(~, ~) update_dashboard();
    sldP.ValueChangedFcn   = @(~, ~) update_dashboard();
    sldKf.ValueChangedFcn  = @(~, ~) update_dashboard();

    ddMat.ValueChangedFcn     = @(src, ~) on_material_select(src.Value);
    btnNminus.ButtonPushedFcn = @(~, ~) step_fin_count(-5);
    btnNplus.ButtonPushedFcn  = @(~, ~) step_fin_count(+5);
    btnReset.ButtonPushedFcn  = @(~, ~) reset_controls();
    btnSweeps.ButtonPushedFcn = @(~, ~) run_all_parametric_studies(get_current_params());
    btnValid.ButtonPushedFcn  = @(~, ~) run_validation_study(get_current_params());

    % Initial solve and render
    update_dashboard();

    % ----------------- Nested GUI Helpers --------------------------------
    function on_material_select(val)
        sldKf.Value = val;
        update_dashboard();
    end

    function step_fin_count(deltaN)
        newN = round(sldN.Value) + deltaN;
        newN = max(sldN.Limits(1), min(sldN.Limits(2), newN));
        sldN.Value = newN;
        update_dashboard();
    end

    function reset_controls()
        sldN.Value   = p0.N_ref;
        sldT.Value   = p0.t * 1e3;
        sldH.Value   = p0.H * 1e3;
        sldRPM.Value = 100;
        sldP.Value   = p0.P_cpu;
        sldKf.Value  = p0.k_f;
        ddMat.Value  = p0.k_f;
        update_dashboard();
    end

    function p = get_current_params()
        p = state.params;
        p.t     = sldT.Value * 1e-3;
        p.H     = sldH.Value * 1e-3;
        p.P_cpu = sldP.Value;
        p.k_f   = sldKf.Value;

        % Clamp N so clear spacing s stays physically positive (>= 0.25 mm)
        N_max_phys = floor((p.H - 0.00025) / (p.t + 0.00025));
        N_cur = min(round(sldN.Value), N_max_phys);
        N_cur = max(N_cur, 10);
        if N_cur ~= round(sldN.Value)
            sldN.Value = N_cur;
        end
        p.N_fins = N_cur;
        p.s      = (p.H - p.N_fins * p.t) / (p.N_fins - 1);
        p.L_c    = p.H; % Condenser length matches stack height

        % Fan Affinity Laws: V_max ~ RPM, dP_max ~ RPM^2
        rpm_ratio = sldRPM.Value / 100.0;
        p.V_max   = p0.V_max  * rpm_ratio;
        p.dP_max  = p0.dP_max * (rpm_ratio^2);
        p.dP_limit = p0.dP_limit_frac * p.dP_max;
        p.V_req    = p0.V_req_frac    * p.V_max;
    end

    function update_dashboard()
        p = get_current_params();

        % Update slider labels
        lblN.Text   = sprintf('Fins / Stack: %d (%d Total)  |  Spacing s = %.2f mm', ...
                              p.N_fins, 2*p.N_fins, p.s*1e3);
        lblT.Text   = sprintf('Fin Thickness t: %.2f mm', p.t*1e3);
        lblH.Text   = sprintf('Stack Height H: %.0f mm', p.H*1e3);
        lblRPM.Text = sprintf('Fan Speed: %.0f%%  (dP_max = %.1f Pa, V_max = %.1f L/s)', ...
                              sldRPM.Value, p.dP_max, p.V_max*1e3);
        lblP.Text   = sprintf('CPU Power P_CPU: %.0f W  (%.1f W / pipe)', ...
                              p.P_cpu, p.P_cpu/p.N_p);
        lblKf.Text  = sprintf('Fin Conductivity k_f: %.0f W/(m·K)', p.k_f);

        % Solve full coupled physics
        res = solve_dual_tower(p, state.mesh_dx_gui);
        s_min = solve_min_spacing_modeB(p);

        % Update Status Banner
        lblStatus.Text = ['Status: ', res.status];
        if strcmp(res.status, 'SAFE')
            lblStatus.BackgroundColor = [0.85, 0.96, 0.87];
            lblStatus.FontColor = [0.05, 0.42, 0.12];
        elseif contains(res.status, 'DRY-OUT') || contains(res.status, 'BOILING')
            lblStatus.BackgroundColor = [0.99, 0.82, 0.82];
            lblStatus.FontColor = [0.68, 0.05, 0.05];
        else
            lblStatus.BackgroundColor = [1.00, 0.92, 0.78];
            lblStatus.FontColor = [0.65, 0.32, 0.00];
        end

        % Update Readout Summary
        if isnan(s_min)
            smin_str = 'N/A (V_req > cap)';
        else
            smin_str = sprintf('%.2f mm', s_min * 1e3);
        end
        txtSummary.Value = {
            sprintf('--- TEMPERATURES (°C) ---')
            sprintf('CPU Die (T_CPU)      : %6.2f °C', res.T_cpu)
            sprintf('Pipe Evap (T_pipe_e) : %6.2f °C', res.T_pipe_evap)
            sprintf('Vapor Core (T_vapor) : %6.2f °C', res.T_vapor)
            sprintf('Fin Collar (T_s)     : %6.2f °C', res.T_s)
            sprintf('Air Mid (T_air_mid)  : %6.2f °C', res.T_air_mid)
            sprintf('Air Exit (T_air_out) : %6.2f °C', res.T_air_out)
            sprintf('--- AERODYNAMICS & CONVECTION ---')
            sprintf('Flow V_dot / Speed U : %.2f L/s | %.2f m/s', res.V_dot*1e3, res.U)
            sprintf('Stack dP_op / s_min  : %.2f Pa  | %s', res.dP_op, smin_str)
            sprintf('Mean h_bar / NTU     : %.1f W/m²K | %.3f', res.h_bar, res.NTU)
            sprintf('--- HEAT SPLIT & COOLANT ---')
            sprintf('Stack 1 P1 / Stack 2 : %.1f W | %.1f W', res.P1, res.P2)
            sprintf('Pipe Load / Q_max    : %.1f W / %.1f W', res.Q_pipe, res.Q_max_eff)
            sprintf('Fin Eff / FDM Err    : %.3f | %.1e%%', res.eta_f, res.energy_err_pct)
        };

        % Shared temperature color scale across 2D and 3D plots
        cmin = p.T_air_in;
        cmax = max(res.T_cpu, p.T_air_in + 5);

        % Render 3D Dual-Tower Model
        render_3d_cooler(ax3d, p, res, cmin, cmax);

        % Render 2D Contours T1(x, y) and T2(x, y)
        render_2d_fin(axT1, p, res.x_full, res.y_full, res.T1_full, ...
            sprintf('Stack 1 Fin Map T_1(x,y)  [P_1 = %.1f W, T_{air,1} = %.1f °C]', ...
                    res.P1, res.T_air_1), cmin, res.T_s + 0.5);

        render_2d_fin(axT2, p, res.x_full, res.y_full, res.T2_full, ...
            sprintf('Stack 2 Fin Map T_2(x,y)  [P_2 = %.1f W, T_{air,2} = %.1f °C]', ...
                    res.P2, res.T_air_2), cmin, res.T_s + 0.5);
    end
end

%% ========================================================================
%  1. EDITABLE REFERENCE INPUT PARAMETERS (PLUG YOUR MEASURED VALUES HERE)
% =========================================================================
function p = get_reference_params()
    % --- Fin Stack Geometry (Per Tower) ---
    p.H      = 0.120;      % Fixed vertical height of each fin stack [m] (120 mm)
    p.L      = 0.120;      % Fin plate length perpendicular to airflow [m] (120 mm)
    p.B      = 0.045;      % Single-tower fin depth along airflow [m] (45 mm)
    p.t      = 0.0004;     % Individual fin thickness [m] (0.4 mm)
    p.N_ref  = 45;         % Reference number of fins per stack (90 total)
    p.k_f    = 205.0;      % Fin thermal conductivity [W/(m*K)] (Al 1100)
    p.tower_gap = 0.025;   % Gap between Stack 1 & Stack 2 for Fan 2 [m] (visual 3D)

    % --- Heat Pipes (U-Shaped Copper-Water) ---
    p.N_p    = 6;          % Number of U-shaped heat pipes (passes per stack; e.g. 6 or 8)
    p.L_0    = 0.084;      % Center-to-center span of pipes along L [m] (L_0 < L)
    p.r_o    = 0.0030;     % Pipe outer radius [m] (6.0 mm OD)
    p.t_wall = 0.00030;    % Copper wall thickness [m] (0.30 mm -> r_w = 2.7 mm)
    p.t_wick = 0.00060;    % Sintered wick thickness [m] (0.60 mm -> r_v = 2.1 mm)
    p.r_w    = p.r_o - p.t_wall;
    p.r_v    = p.r_w - p.t_wick;
    p.k_Cu   = 400.0;      % Oxygen-free copper conductivity [W/(m*K)]
    p.k_wick = 30.0;       % Liquid-saturated sintered wick conductivity [W/(m*K)]
    p.L_e    = 0.035;      % Active evaporator contact length at CPU base [m]
    p.L_c    = p.H;        % Active condenser length per tower [m]
    p.R_vapor = 0.005;     % Axial vapor core thermal resistance per pipe [K/W]
    p.h_fg    = 2380e3;    % Water latent heat of vaporization [J/kg]

    % --- Coolant & CPU Failure Thresholds ---
    p.Q_max_nom        = 45.0;  % Nominal per-pipe capillary limit at 50°C [W/pipe]
    p.T_vapor_boil_max = 100.0; % Wick nucleate boiling failure ceiling [°C]
    p.T_cpu_throttle   = 95.0;  % Silicon thermal throttle ceiling [°C]

    % --- CPU, Cold Plate & TIM ---
    p.P_cpu  = 150.0;          % Total CPU thermal power [W]
    p.A_die  = 0.035 * 0.035;  % CPU IHS / die contact area [m^2] (35x35 mm)
    p.t_TIM  = 0.00005;        % Thermal paste bond-line thickness [m] (0.05 mm)
    p.k_TIM  = 8.5;            % Thermal paste conductivity [W/(m*K)]
    p.t_base = 0.004;          % Copper cold-plate thickness [m] (4.0 mm)

    % --- Air Properties (evaluated at ~35°C) ---
    p.T_air_in = 25.0;         % Ambient inlet air temperature [°C]
    p.rho      = 1.145;        % Air density [kg/m^3]
    p.mu       = 1.89e-5;      % Air dynamic viscosity [Pa*s]
    p.k_air    = 0.0268;       % Air thermal conductivity [W/(m*K)]
    p.c_p      = 1007.0;       % Air specific heat [J/(kg*K)]
    p.Pr       = 0.71;         % Air Prandtl number [-]

    % --- Fan Parameters (Per Fan) ---
    p.dP_max = 20.0;           % Single-fan max static pressure (dead-head) [Pa]
    p.V_max  = 0.032;          % Single-fan max free-air flow [m^3/s] (~68 CFM)
    p.K_loss = 1.6;            % Entrance + exit + pipe-wake minor loss factor [-]

    % --- Mode B Aerodynamic Minimum Spacing (s_min) Criterion ---
    % Defines s_min as the tightest spacing sustaining V_req within dP_limit
    p.dP_limit_frac = 0.85;    % Pressure ceiling fraction of dP_max
    p.V_req_frac    = 0.45;    % Minimum target flow fraction of V_max
    p.dP_limit      = p.dP_limit_frac * p.dP_max;
    p.V_req         = p.V_req_frac    * p.V_max;

    % --- Numerical Mesh & Sweep Bounds ---
    p.dx_gui    = 0.0010;      % Fast 1.0 mm grid for interactive sliders [m]
    p.dx_report = 0.0005;      % High-res 0.5 mm grid for report sweeps [m]
    p.N_sweep_min = 20;        % Min fins per stack in sweep (40 total)
    p.N_sweep_max = 90;        % Max fins per stack in sweep (180 total)
    p.N_sweep_step = 5;        % Step of +/-5 fins per stack (+/-10 total)

    % Derived initial spacing
    p.N_fins = p.N_ref;
    p.s      = (p.H - p.N_fins * p.t) / (p.N_fins - 1);
end

function validate_geometry(p)
    assert(p.r_w > 0 && p.r_v > 0, 'Invalid heat-pipe wall/wick thicknesses.');
    if p.N_p > 1
        pitch = p.L_0 / (p.N_p - 1);
        assert(pitch > 2 * p.r_o, 'Heat pipes overlap! Increase L_0 or reduce N_p/r_o.');
    end
    assert((p.L - p.L_0) / 2 > p.r_o, 'Outer heat pipes extend outside plate length L.');
    assert(p.B / 2 > p.r_o, 'Heat pipes extend outside plate depth B.');
end

%% ========================================================================
%  2. CORE COUPLED AERODYNAMIC-THERMAL SOLVER (STEPS 1 TO 6)
% =========================================================================
function res = solve_dual_tower(p, dx_target)
    % --- STEP 1: Spacing-Dependent Geometry ---
    N = p.N_fins;
    s = p.s;
    A_open      = (N - 1) * s * p.L;
    A_CSA_stack = p.N_p * (2 * pi * p.r_o) * (N - 1) * s;

    % --- STEP 2: Aerodynamic Pressure Balance (Mode A: Fan Curve) ---
    % 2*dP_fan(V) = 2*dP_stack(V) -> a*V^2 + b*V - c = 0
    a_coef = (p.dP_max / (p.V_max^2)) + (p.K_loss * p.rho) / (2 * A_open^2);
    b_coef = (12 * p.mu * p.B) / ((s^2) * A_open);
    c_coef = p.dP_max;

    V_dot = (-b_coef + sqrt(b_coef^2 + 4 * a_coef * c_coef)) / (2 * a_coef);
    U     = V_dot / A_open;
    m_air = p.rho * V_dot;
    dP_op = (12 * p.mu * p.B / s^2) * U + 0.5 * p.K_loss * p.rho * U^2;

    % --- STEP 3: Teertstra-Yovanovich-Culham Parallel-Plate h_bar ---
    Re_b_star = max((p.rho * U * s / p.mu) * (s / p.B), 1e-9);
    term1 = (Re_b_star * p.Pr / 2)^(-3);
    term2 = (0.664 * sqrt(Re_b_star) * (p.Pr^(1/3)) * ...
             sqrt(1 + 3.65 / sqrt(Re_b_star)))^(-3);
    Nu_s  = (term1 + term2)^(-1/3);
    h_bar = Nu_s * p.k_air / s;

    % --- STEP 4: Normalized 2D Sparse FDM Fin PDE (Quadrant I) ---
    fdm = solve_2d_fin_pde(p, h_bar, dx_target);
    G_stack = N * fdm.Q_unit_fin + h_bar * A_CSA_stack;

    % --- STEP 5: Coupled Dual-Tower Thermodynamics (epsilon-NTU) ---
    C_air = m_air * p.c_p;
    NTU   = G_stack / C_air;

    T_s       = p.T_air_in + p.P_cpu / (C_air * (1 - exp(-2 * NTU)));
    P1        = p.P_cpu / (1 + exp(-NTU));
    P2        = p.P_cpu - P1;
    T_air_mid = p.T_air_in + P1 / C_air;
    T_air_out = p.T_air_in + p.P_cpu / C_air;

    % Effective log-mean air temperatures for Stack 1 and Stack 2
    T_air_1 = T_s - P1 / G_stack;
    T_air_2 = T_s - P2 / G_stack;

    % Reconstruct full L x B temperature fields for Stack 1 and Stack 2
    T1_full = T_air_1 + (T_s - T_air_1) * fdm.phi_full;
    T2_full = T_air_2 + (T_s - T_air_2) * fdm.phi_full;

    % --- STEP 6: U-Pipe Conduction Chain to T_CPU ---
    Q_pipe = p.P_cpu / p.N_p;

    R_cond_leg = log(p.r_o / p.r_w) / (2 * pi * p.k_Cu * p.L_c) + ...
                 log(p.r_w / p.r_v) / (2 * pi * p.k_wick * p.L_c);
    R_evap     = log(p.r_w / p.r_v) / (2 * pi * p.k_wick * p.L_e) + ...
                 log(p.r_o / p.r_w) / (2 * pi * p.k_Cu * p.L_e);
    R_base     = p.t_base / (p.k_Cu * p.A_die);
    R_TIM      = p.t_TIM  / (p.k_TIM * p.A_die);

    % Each U-pipe has 2 parallel condenser legs (Stack 1 + Stack 2)
    T_vapor      = T_s + Q_pipe * (R_cond_leg / 2);
    T_vapor_evap = T_vapor + Q_pipe * p.R_vapor;
    T_pipe_evap  = T_vapor_evap + Q_pipe * R_evap;
    T_cpu        = T_pipe_evap + p.P_cpu * (R_base + R_TIM);

    % --- Coolant Failure & Thermal Status Evaluation ---
    % Surface-tension derating of capillary dry-out limit above 50°C
    Q_max_eff = p.Q_max_nom * max(0.25, 1.0 - 0.0045 * max(0, T_vapor - 50.0));
    m_dot_pipe = Q_pipe / p.h_fg; % Vapor mass flow rate per pipe [kg/s]

    if Q_pipe >= Q_max_eff
        status = 'PIPE DRY-OUT';
    elseif T_vapor >= p.T_vapor_boil_max
        status = 'VAPOR BOILING LIMIT';
    elseif T_cpu >= p.T_cpu_throttle
        status = 'CPU THROTTLE';
    else
        status = 'SAFE';
    end

    % Pack results
    res.N_fins         = N;
    res.s              = s;
    res.A_open         = A_open;
    res.A_CSA_stack    = A_CSA_stack;
    res.V_dot          = V_dot;
    res.U              = U;
    res.m_air          = m_air;
    res.dP_op          = dP_op;
    res.Re_b_star      = Re_b_star;
    res.h_bar          = h_bar;
    res.Q_unit_fin     = fdm.Q_unit_fin;
    res.eta_f          = fdm.eta_f;
    res.energy_err_pct = fdm.energy_err_pct;
    res.G_stack        = G_stack;
    res.NTU            = NTU;
    res.P1             = P1;
    res.P2             = P2;
    res.T_air_mid      = T_air_mid;
    res.T_air_out      = T_air_out;
    res.T_air_1        = T_air_1;
    res.T_air_2        = T_air_2;
    res.T_s            = T_s;
    res.T_vapor        = T_vapor;
    res.T_vapor_evap   = T_vapor_evap;
    res.T_pipe_evap    = T_pipe_evap;
    res.T_cpu          = T_cpu;
    res.Q_pipe         = Q_pipe;
    res.Q_max_eff      = Q_max_eff;
    res.m_dot_pipe     = m_dot_pipe;
    res.status         = status;
    res.x_full         = fdm.x_full;
    res.y_full         = fdm.y_full;
    res.T1_full        = T1_full;
    res.T2_full        = T2_full;
    res.is_pipe_full   = fdm.is_pipe_full;
end

%% ========================================================================
%  3. SPARSE 2D FINITE-DIFFERENCE SOLVER (QUADRANT I + GHOST NODES)
% =========================================================================
function fdm = solve_2d_fin_pde(p, h_bar, dx_target)
    Nx = max(12, round((p.L / 2) / dx_target) + 1);
    Ny = max(8,  round((p.B / 2) / dx_target) + 1);

    x = linspace(0, p.L / 2, Nx);
    y = linspace(0, p.B / 2, Ny);
    dx = x(2) - x(1);
    dy = y(2) - y(1);
    [X, Y] = meshgrid(x, y); % Size: Ny x Nx

    % Pipe center coordinates in Quadrant I (handles both even and odd N_p)
    if p.N_p == 1
        pipe_x = 0;
    else
        x_all  = linspace(-p.L_0 / 2, p.L_0 / 2, p.N_p);
        pipe_x = x_all(x_all >= -1e-12);
    end

    is_pipe = false(Ny, Nx);
    for k = 1:numel(pipe_x)
        is_pipe = is_pipe | ((X - pipe_x(k)).^2 + Y.^2 <= p.r_o^2);
    end

    % Preallocate sparse matrix triplets (max 5 non-zeros per row)
    Nnodes = Nx * Ny;
    I = zeros(5 * Nnodes, 1);
    J = zeros(5 * Nnodes, 1);
    V = zeros(5 * Nnodes, 1);
    b = zeros(Nnodes, 1);
    cnt = 0;

    m2      = (2 * h_bar) / (p.k_f * p.t);
    inv_dx2 = 1 / (dx^2);
    inv_dy2 = 1 / (dy^2);
    diag_v  = 2 * inv_dx2 + 2 * inv_dy2 + m2;

    % Column-major linear index: idx(j, i) = (i - 1)*Ny + j
    for i = 1:Nx
        col_off = (i - 1) * Ny;
        for j = 1:Ny
            row = col_off + j;

            % Pipe collar Dirichlet BC: phi = 1
            if is_pipe(j, i)
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row; V(cnt) = 1.0;
                b(row) = 1.0;
                continue;
            end

            % Center diagonal
            cnt = cnt + 1;
            I(cnt) = row; J(cnt) = row; V(cnt) = diag_v;

            % X-neighbors (2nd-order ghost reflection at i=1 and i=Nx)
            if i == 1
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row + Ny; V(cnt) = -2 * inv_dx2;
            elseif i == Nx
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row - Ny; V(cnt) = -2 * inv_dx2;
            else
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row + Ny; V(cnt) = -inv_dx2;
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row - Ny; V(cnt) = -inv_dx2;
            end

            % Y-neighbors (2nd-order ghost reflection at j=1 and j=Ny)
            if j == 1
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row + 1; V(cnt) = -2 * inv_dy2;
            elseif j == Ny
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row - 1; V(cnt) = -2 * inv_dy2;
            else
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row + 1; V(cnt) = -inv_dy2;
                cnt = cnt + 1;
                I(cnt) = row; J(cnt) = row - 1; V(cnt) = -inv_dy2;
            end
        end
    end

    A = sparse(I(1:cnt), J(1:cnt), V(1:cnt), Nnodes, Nnodes);
    phi_q = reshape(A \ b, [Ny, Nx]);

    % Trapezoidal control-volume weights (1 interior, 0.5 edges, 0.25 corners)
    wx = ones(1, Nx); wx(1) = 0.5; wx(end) = 0.5;
    wy = ones(Ny, 1); wy(1) = 0.5; wy(end) = 0.5;
    W  = wy * wx;
    active = ~is_pipe;
    dA = dx * dy;

    % Full-plate unit conductance (4 quadrants, both top & bottom faces)
    Q_unit_fin = 4 * sum(2 * h_bar * phi_q(active) .* W(active) * dA);
    A_fin_full = 4 * sum(W(active) * dA);
    eta_f      = Q_unit_fin / (2 * h_bar * A_fin_full);

    % Discrete energy conservation check: conduction leaving pipe faces
    Q_cond_q = 0;
    for i = 1:Nx
        for j = 1:Ny
            if is_pipe(j, i), continue; end
            Gx = p.k_f * p.t * (dy / dx) * wy(j);
            Gy = p.k_f * p.t * (dx / dy) * wx(i);
            if i < Nx && is_pipe(j, i+1), Q_cond_q = Q_cond_q + Gx * (phi_q(j, i+1) - phi_q(j, i)); end
            if i > 1  && is_pipe(j, i-1), Q_cond_q = Q_cond_q + Gx * (phi_q(j, i-1) - phi_q(j, i)); end
            if j < Ny && is_pipe(j+1, i), Q_cond_q = Q_cond_q + Gy * (phi_q(j+1, i) - phi_q(j, i)); end
            if j > 1  && is_pipe(j-1, i), Q_cond_q = Q_cond_q + Gy * (phi_q(j-1, i) - phi_q(j, i)); end
        end
    end
    Q_cond_full    = 4 * Q_cond_q;
    energy_err_pct = abs(Q_cond_full - Q_unit_fin) / Q_unit_fin * 100;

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
    fdm.eta_f          = eta_f;
    fdm.energy_err_pct = energy_err_pct;
    fdm.Nnodes         = Nnodes;
end

%% ========================================================================
%  4. MODE B: AERODYNAMIC MINIMUM FIN SPACING s_min (FAN PRESSURE LIMIT)
% =========================================================================
function s_min = solve_min_spacing_modeB(p)
    % Smooth continuous open area A_open(s) = ((H - t) * s / (t + s)) * L
    % Solves dP_stack(s_min, V_req) = dP_limit
    dP_resid = @(s_val) compute_dP_req(s_val, p) - p.dP_limit;
    s_lo = 1e-4;
    s_hi = 0.030;

    if dP_resid(s_hi) >= 0 || dP_resid(s_lo) <= 0
        s_min = NaN;
    else
        s_min = fzero(dP_resid, [s_lo, s_hi]);
    end
end

function dP = compute_dP_req(s_val, p)
    A_open = ((p.H - p.t) * s_val / (p.t + s_val)) * p.L;
    U_req  = p.V_req / A_open;
    dP     = (12 * p.mu * p.B / s_val^2) * U_req + 0.5 * p.K_loss * p.rho * U_req^2;
end

%% ========================================================================
%  5. 3D DUAL-TOWER COOLER & 2D FIN RENDERERS
% =========================================================================
function render_3d_cooler(ax, p, res, cmin, cmax)
    cla(ax); hold(ax, 'on');

    % Convert key dimensions to mm for clean 3D axes
    L_mm   = p.L * 1e3;
    B_mm   = p.B * 1e3;
    H_mm   = p.H * 1e3;
    gap_mm = p.tower_gap * 1e3;
    ro_mm  = p.r_o * 1e3;
    z0_mm  = 25.0; % Bottom height of fin stacks above cold plate

    x_mm = res.x_full * 1e3;
    y_mm = res.y_full * 1e3;
    [X_mm, Y_mm] = meshgrid(x_mm, y_mm);

    % Mask pipe holes for clean fin visualization
    T1_vis = res.T1_full; T1_vis(res.is_pipe_full) = NaN;
    T2_vis = res.T2_full; T2_vis(res.is_pipe_full) = NaN;

    % Y-offsets for Stack 1 (upstream, negative Y) and Stack 2 (downstream, positive Y)
    y1_off = -(gap_mm / 2 + B_mm / 2);
    y2_off = +(gap_mm / 2 + B_mm / 2);

    % Render representative horizontal fin layers across true stack height H
    n_vis = min(res.N_fins, 12);
    z_fins = linspace(z0_mm, z0_mm + H_mm, n_vis);
    for k = 1:n_vis
        Z_plane = z_fins(k) * ones(size(X_mm));
        surf(ax, X_mm, Y_mm + y1_off, Z_plane, T1_vis, 'EdgeColor', 'none', 'FaceAlpha', 0.92);
        surf(ax, X_mm, Y_mm + y2_off, Z_plane, T2_vis, 'EdgeColor', 'none', 'FaceAlpha', 0.92);
    end

    % Render N_p U-shaped Heat Pipes (vertical legs + bottom U-bends)
    if p.N_p == 1
        px_mm = 0;
    else
        px_mm = linspace(-p.L_0 / 2, p.L_0 / 2, p.N_p) * 1e3;
    end
    [cx, cy, cz] = cylinder(ro_mm, 14);
    z_leg = (z0_mm - 4) + cz * (H_mm + 8);

    for k = 1:numel(px_mm)
        % Stack 1 & Stack 2 vertical condenser legs (colored by T_s)
        surf(ax, cx + px_mm(k), cy + y1_off, z_leg, ...
             res.T_s * ones(size(z_leg)), 'EdgeColor', 'none');
        surf(ax, cx + px_mm(k), cy + y2_off, z_leg, ...
             res.T_s * ones(size(z_leg)), 'EdgeColor', 'none');

        % Bottom U-bend connecting Stack 1 leg -> Cold Plate -> Stack 2 leg
        y_bend = linspace(y1_off, y2_off, 16);
        z_bend = 3 + (z0_mm - 7) * ((y_bend / y2_off).^4);
        T_bend = res.T_pipe_evap + (res.T_s - res.T_pipe_evap) * ((y_bend / y2_off).^2);
        plot3(ax, px_mm(k) * ones(size(y_bend)), y_bend, z_bend, ...
              'Color', [0.72, 0.35, 0.12], 'LineWidth', 4.5);
        scatter3(ax, px_mm(k), 0, 3, 28, T_bend(8), 'filled');
    end

    % Render Copper Cold Plate & CPU Die at bottom center
    die_w = sqrt(p.A_die) * 1e3;
    draw_3d_box(ax, 0, 0, -2, die_w + 8, die_w + 8, 5, res.T_pipe_evap);
    draw_3d_box(ax, 0, 0, -6, die_w, die_w, 3, res.T_cpu);

    % Airflow direction arrows (Upstream -> Mid -> Exhaust)
    y_in  = y1_off - B_mm / 2 - 24;
    y_out = y2_off + B_mm / 2 + 6;
    quiver3(ax, 0, y_in,  z0_mm + H_mm/2, 0, 18, 0, 0, 'Color', [0.05, 0.45, 0.90], 'LineWidth', 2.5, 'MaxHeadSize', 0.8);
    quiver3(ax, 0, y_out, z0_mm + H_mm/2, 0, 18, 0, 0, 'Color', [0.85, 0.15, 0.10], 'LineWidth', 2.5, 'MaxHeadSize', 0.8);

    text(ax, 0, y_in - 6, z0_mm + H_mm/2 + 12, ...
         sprintf('Inlet Air %.1f°C', p.T_air_in), 'HorizontalAlignment', 'center', ...
         'Color', [0.05, 0.40, 0.85], 'FontWeight', 'bold', 'FontSize', 9);
    text(ax, 0, y_out + 22, z0_mm + H_mm/2 + 12, ...
         sprintf('Exhaust %.1f°C', res.T_air_out), 'HorizontalAlignment', 'center', ...
         'Color', [0.80, 0.12, 0.10], 'FontWeight', 'bold', 'FontSize', 9);

    hold(ax, 'off');
    view(ax, 38, 22);
    axis(ax, 'equal'); grid(ax, 'on');
    clim(ax, [cmin, cmax]);
    cb = colorbar(ax); cb.Label.String = 'Temperature (°C)';
    xlabel(ax, 'Width x (mm)');
    ylabel(ax, 'Airflow Direction y (mm)');
    zlabel(ax, 'Height z (mm)');
    title(ax, sprintf('3D Dual-Tower Cooler Thermal Distribution  |  N = %d/stack (%d Total), s = %.2f mm  |  T_{CPU} = %.1f °C', ...
                      res.N_fins, 2*res.N_fins, res.s*1e3, res.T_cpu), 'FontSize', 10);
end

function draw_3d_box(ax, cx, cy, z_bot, wx, wy, hz, temp_val)
    x = cx + [-wx/2, wx/2]; y = cy + [-wy/2, wy/2]; z = [z_bot, z_bot + hz];
    [X, Y] = meshgrid(x, y);
    surf(ax, X, Y, z(1)*ones(2), temp_val*ones(2), 'EdgeColor', 'k');
    surf(ax, X, Y, z(2)*ones(2), temp_val*ones(2), 'EdgeColor', 'k');
    [X, Z] = meshgrid(x, z);
    surf(ax, X, y(1)*ones(2), Z, temp_val*ones(2), 'EdgeColor', 'k');
    surf(ax, X, y(2)*ones(2), Z, temp_val*ones(2), 'EdgeColor', 'k');
    [Y, Z] = meshgrid(y, z);
    surf(ax, x(1)*ones(2), Y, Z, temp_val*ones(2), 'EdgeColor', 'k');
    surf(ax, x(2)*ones(2), Y, Z, temp_val*ones(2), 'EdgeColor', 'k');
end

function render_2d_fin(ax, p, x_full, y_full, T_full, ttl, cmin, cmax)
    cla(ax); hold(ax, 'on');
    contourf(ax, x_full*1e3, y_full*1e3, T_full, 24, 'LineColor', 'none');
    contour(ax,  x_full*1e3, y_full*1e3, T_full, 8, 'LineColor', [1 1 1], 'LineWidth', 0.5);

    % Draw circular pipe outlines
    th = linspace(0, 2*pi, 40);
    if p.N_p == 1, px = 0; else, px = linspace(-p.L_0/2, p.L_0/2, p.N_p); end
    for k = 1:numel(px)
        plot(ax, (px(k) + p.r_o*cos(th))*1e3, (p.r_o*sin(th))*1e3, 'k-', 'LineWidth', 1.2);
    end
    hold(ax, 'off');
    axis(ax, 'equal'); axis(ax, 'tight');
    clim(ax, [cmin, max(cmax, cmin + 1)]);
    cb = colorbar(ax); cb.Label.String = '°C';
    xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)');
    title(ax, ttl, 'FontSize', 9.5);
end

%% ========================================================================
%  6. ALL PARAMETRIC SWEEPS, FAILURE ANALYSIS & OUTPUT TABLE + CSV EXPORT
% =========================================================================
function run_all_parametric_studies(p_base)
    fprintf('\n==============================================================\n');
    fprintf('Running High-Resolution Parametric Sweeps (dx = %.2f mm)...\n', p_base.dx_report*1e3);
    dx = p_base.dx_report;

    % ---------------------------------------------------------------------
    % SWEEP 1: FIN COUNT N (+/-5 per stack = +/-10 total) & SPACING s
    % ---------------------------------------------------------------------
    N_list = p_base.N_sweep_min : p_base.N_sweep_step : p_base.N_sweep_max;
    N_max_phys = floor((p_base.H - 0.0003) / (p_base.t + 0.0003));
    N_list = N_list(N_list <= N_max_phys);
    nS = numel(N_list);

    s_arr = zeros(nS,1); V_arr = zeros(nS,1); U_arr = zeros(nS,1);
    dP_arr = zeros(nS,1); h_arr = zeros(nS,1); NTU_arr = zeros(nS,1);
    P1_arr = zeros(nS,1); P2_arr = zeros(nS,1);
    Tair_m = zeros(nS,1); Tair_o = zeros(nS,1); Ts_arr = zeros(nS,1);
    Tv_arr = zeros(nS,1); Tpe_arr = zeros(nS,1); Tcpu_arr = zeros(nS,1);
    Qpipe_arr = zeros(nS,1); Qmax_arr = zeros(nS,1);
    stat_cell = cell(nS, 1);

    for idx = 1:nS
        p = p_base;
        p.N_fins = N_list(idx);
        p.s      = (p.H - p.N_fins * p.t) / (p.N_fins - 1);
        r = solve_dual_tower(p, dx);

        s_arr(idx)     = r.s * 1e3;
        V_arr(idx)     = r.V_dot * 1e3;
        U_arr(idx)     = r.U;
        dP_arr(idx)    = r.dP_op;
        h_arr(idx)     = r.h_bar;
        NTU_arr(idx)   = r.NTU;
        P1_arr(idx)    = r.P1;
        P2_arr(idx)    = r.P2;
        Tair_m(idx)    = r.T_air_mid;
        Tair_o(idx)    = r.T_air_out;
        Ts_arr(idx)    = r.T_s;
        Tv_arr(idx)    = r.T_vapor;
        Tpe_arr(idx)   = r.T_pipe_evap;
        Tcpu_arr(idx)  = r.T_cpu;
        Qpipe_arr(idx) = r.Q_pipe;
        Qmax_arr(idx)  = r.Q_max_eff;
        stat_cell{idx} = r.status;
    end

    s_min_mm = solve_min_spacing_modeB(p_base) * 1e3;
    [T_opt, i_opt] = min(Tcpu_arr);
    s_opt_mm = s_arr(i_opt);
    N_opt    = N_list(i_opt);

    % Build Output Table & Export to CSV
    T_out = table(N_list(:), 2*N_list(:), round(s_arr, 3), round(V_arr, 2), ...
                  round(U_arr, 2), round(dP_arr, 2), round(h_arr, 2), ...
                  round(P1_arr, 2), round(P2_arr, 2), round(Tair_m, 2), ...
                  round(Tair_o, 2), round(Ts_arr, 2), round(Tv_arr, 2), ...
                  round(Tpe_arr, 2), round(Tcpu_arr, 2), round(Qpipe_arr, 1), ...
                  round(Qmax_arr, 1), string(stat_cell), ...
        'VariableNames', {'N_per_Stack', 'N_Total', 's_mm', 'V_dot_Ls', ...
                          'U_ms', 'dP_Pa', 'h_bar_Wm2K', 'P1_W', 'P2_W', ...
                          'T_air_mid_C', 'T_air_out_C', 'T_s_C', 'T_vapor_C', ...
                          'T_pipe_evap_C', 'T_CPU_C', 'Q_pipe_W', 'Q_max_W', 'Status'});

    writetable(T_out, 'dual_tower_results_table.csv');
    fprintf('Saved full results table to: dual_tower_results_table.csv\n');
    fprintf('Optimal Design: N = %d/stack (%d total), s* = %.2f mm -> Min T_CPU = %.2f °C\n', ...
            N_opt, 2*N_opt, s_opt_mm, T_opt);
    fprintf('Mode B Aerodynamic Min Spacing s_min = %.2f mm (at dP_limit = %.1f Pa, V_req = %.1f L/s)\n', ...
            s_min_mm, p_base.dP_limit, p_base.V_req*1e3);

    % Display Interactive Table Window
    tFig = uifigure('Name', 'Dual-Tower Output Table: Temperatures & Coolant Status', ...
                    'Position', [100, 120, 1280, 480]);
    uitable(tFig, 'Data', T_out, 'Units', 'normalized', 'Position', [0.01, 0.02, 0.98, 0.96]);

    % --- FIGURE 1: SPACING / FIN COUNT SWEEP (TEMPS, h_bar, HEAT SPLIT) --
    figure('Name', 'Sweep 1: Fin Spacing (s) & Fin Count (N) Analysis', ...
           'Position', [80, 80, 1300, 460], 'Color', 'w');
    tl1 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl1, sprintf('Dual-Tower Parametric Sweep over Fin Spacing s (N stepped ±5/stack | Optimal s* = %.2f mm, s_{min} = %.2f mm)', ...
          s_opt_mm, s_min_mm), 'FontWeight', 'bold');

    % Panel 1A: All Component Temperatures vs. Spacing s
    nexttile; hold on; grid on;
    plot(s_arr, Tcpu_arr, '-o', 'LineWidth', 2.0, 'DisplayName', 'T_{CPU}');
    plot(s_arr, Tpe_arr,  '-s', 'LineWidth', 1.4, 'DisplayName', 'T_{pipe,evap}');
    plot(s_arr, Tv_arr,   '-^', 'LineWidth', 1.4, 'DisplayName', 'T_{vapor}');
    plot(s_arr, Ts_arr,   '-d', 'LineWidth', 1.4, 'DisplayName', 'T_{s} (Fin Collar)');
    plot(s_arr, Tair_o,   '--', 'LineWidth', 1.3, 'DisplayName', 'T_{air,out}');
    plot(s_arr, Tair_m,   ':',  'LineWidth', 1.3, 'DisplayName', 'T_{air,mid}');
    yline(p_base.T_cpu_throttle, 'r--', 'CPU Throttle (95°C)', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xline(s_opt_mm, 'g-.', sprintf('s* = %.2f mm', s_opt_mm), 'LineWidth', 1.4, 'HandleVisibility', 'off');
    if ~isnan(s_min_mm)
        xline(s_min_mm, 'k:', sprintf('s_{min} = %.2f mm', s_min_mm), 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    xlabel('Fin Spacing s (mm)'); ylabel('Temperature (°C)');
    title('All Component Temperatures vs. s');
    legend('Location', 'northeast', 'FontSize', 8);

    % Panel 1B: Mean Convection Coeff h_bar & Channel Velocity U vs. s
    nexttile; hold on; grid on;
    yyaxis left
    plot(s_arr, h_arr, '-o', 'LineWidth', 2.0);
    ylabel('Mean Convection Coeff h_{bar} (W/m²·K)');
    yyaxis right
    plot(s_arr, U_arr, '--s', 'LineWidth', 1.6);
    ylabel('Channel Airspeed U (m/s)');
    if ~isnan(s_min_mm), xline(s_min_mm, 'k:', 's_{min}', 'LineWidth', 1.4); end
    xlabel('Fin Spacing s (mm)');
    title('Mean h_{bar} & Airspeed U vs. Spacing s');

    % Panel 1C: Stack 1 vs Stack 2 Heat Split & Stack Pressure Drop
    nexttile; hold on; grid on;
    yyaxis left
    plot(s_arr, P1_arr, '-o', 'LineWidth', 1.8, 'DisplayName', 'Stack 1 (P_1)');
    plot(s_arr, P2_arr, '-s', 'LineWidth', 1.8, 'DisplayName', 'Stack 2 (P_2)');
    ylabel('Heat Rejected per Stack (W)');
    yyaxis right
    plot(s_arr, dP_arr, ':^', 'LineWidth', 1.6, 'DisplayName', '\DeltaP_{op}');
    yline(p_base.dP_limit, 'r--', '\DeltaP_{limit}', 'HandleVisibility', 'off');
    ylabel('Operating Pressure Drop \DeltaP (Pa)');
    xlabel('Fin Spacing s (mm)');
    title('Series Heat Split (P_1 vs P_2) & Pressure Drop');
    legend('Location', 'best', 'FontSize', 8);

    % ---------------------------------------------------------------------
    % FIGURE 2: ALL REMAINING PROJECT 4 PARAMETRIC SWEEPS (6 PANELS)
    % ---------------------------------------------------------------------
    figure('Name', 'Project 4 Parametric Sweeps (t, H, Material, Fan Speed, Flow-h, Power & Failure)', ...
           'Position', [90, 50, 1400, 820], 'Color', 'w');
    tl2 = tiledlayout(2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl2, 'Dual-Tower Parametric Studies: Component Temperatures, Convection & Coolant Failure Limits', ...
          'FontWeight', 'bold');

    % --- Panel 2.1: Fin Thickness t Sweep (0.2 to 1.2 mm) ---
    t_vals = linspace(0.2, 1.2, 11) * 1e-3;
    M_t = sweep_1d(p_base, 't', t_vals, dx);
    nexttile; plot_temp_bundle(t_vals*1e3, M_t, 'Fin Thickness t (mm)', ...
                               'Effect of Fin Thickness t (Fixed N, H)', p_base.T_cpu_throttle);

    % --- Panel 2.2: Stack Height H Sweep (80 to 160 mm, fixed spacing s) ---
    H_vals = linspace(80, 160, 9) * 1e-3;
    M_H = sweep_1d(p_base, 'H', H_vals, dx);
    nexttile; plot_temp_bundle(H_vals*1e3, M_H, 'Stack Height H (mm)', ...
                               'Effect of Stack Height H (Fixed Spacing s)', p_base.T_cpu_throttle);

    % --- Panel 2.3: Fin Material Comparison (k_f) ---
    mat_names = {'Steel (50)', 'Al 6061 (167)', 'Al 1100 (205)', 'Copper (390)'};
    mat_kf    = [50, 167, 205, 390];
    M_mat     = sweep_1d(p_base, 'k_f', mat_kf, dx);
    nexttile;
    bar_data = [M_mat.T_cpu, M_mat.T_vapor, M_mat.T_s, M_mat.T_air_out];
    bar(categorical(mat_names, mat_names), bar_data);
    grid on; ylabel('Temperature (°C)');
    title('Effect of Fin Material (k_f)');
    legend({'T_{CPU}', 'T_{vapor}', 'T_s', 'T_{air,out}'}, 'Location', 'northeast', 'FontSize', 7.5);

    % --- Panel 2.4: Fan Speed Sweep (40% to 130% RPM via Affinity Laws) ---
    rpm_vals = 40:10:130;
    M_rpm = sweep_1d(p_base, 'rpm', rpm_vals, dx);
    nexttile; plot_temp_bundle(rpm_vals, M_rpm, 'Fan Speed (% Nominal RPM)', ...
                               'Effect of Fan Speed (Affinity Laws)', p_base.T_cpu_throttle);

    % --- Panel 2.5: Mean Convection Coefficient h_bar vs. Flow Rate V_dot ---
    nexttile; hold on; grid on;
    N_curves = [25, 45, 65, 85];
    for k = 1:numel(N_curves)
        p_tmp = p_base;
        p_tmp.N_fins = N_curves(k);
        p_tmp.s = (p_tmp.H - p_tmp.N_fins * p_tmp.t) / (p_tmp.N_fins - 1);
        if p_tmp.s <= 0.0003, continue; end
        V_curve = zeros(size(rpm_vals));
        h_curve = zeros(size(rpm_vals));
        for j = 1:numel(rpm_vals)
            p_run = p_tmp;
            r_sc = rpm_vals(j) / 100;
            p_run.V_max  = p_base.V_max  * r_sc;
            p_run.dP_max = p_base.dP_max * (r_sc^2);
            res_tmp = solve_dual_tower(p_run, p_base.dx_gui);
            V_curve(j) = res_tmp.V_dot * 1e3;
            h_curve(j) = res_tmp.h_bar;
        end
        plot(V_curve, h_curve, '-o', 'LineWidth', 1.6, ...
             'DisplayName', sprintf('N=%d/stack (s=%.2f mm)', N_curves(k), p_tmp.s*1e3));
    end
    xlabel('Operating Airflow Rate V_{dot} (L/s)');
    ylabel('Mean Convection Coeff h_{bar} (W/m²·K)');
    title('Mean h_{bar} vs. Airflow Rate Across Spacings');
    legend('Location', 'southeast', 'FontSize', 8);

    % --- Panel 2.6: CPU Power Sweep & Heat-Pipe Coolant Failure Map ---
    P_vals = 50:15:320;
    M_P = sweep_1d(p_base, 'P_cpu', P_vals, dx);
    nexttile; hold on; grid on;
    plot(P_vals, M_P.T_cpu,      '-o', 'LineWidth', 2.0, 'DisplayName', 'T_{CPU}');
    plot(P_vals, M_P.T_pipe_evap,'-s', 'LineWidth', 1.4, 'DisplayName', 'T_{pipe,evap}');
    plot(P_vals, M_P.T_vapor,    '-^', 'LineWidth', 1.4, 'DisplayName', 'T_{vapor}');
    plot(P_vals, M_P.T_s,        '-d', 'LineWidth', 1.4, 'DisplayName', 'T_s');
    plot(P_vals, M_P.T_air_out,  '--', 'LineWidth', 1.3, 'DisplayName', 'T_{air,out}');
    yline(p_base.T_cpu_throttle, 'r--', 'CPU Throttle (95°C)', 'LineWidth', 1.2, 'HandleVisibility', 'off');

    % Highlight exact power where heat-pipe capillary dry-out begins
    i_fail = find(M_P.Q_pipe >= M_P.Q_max_eff, 1, 'first');
    if ~isempty(i_fail)
        P_fail = P_vals(i_fail);
        xline(P_fail, 'm-.', sprintf('Coolant Dry-Out (%.0f W)', P_fail), ...
              'LineWidth', 1.8, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
        fprintf('Coolant Capillary Dry-Out Triggered at P_CPU >= %.0f W (T_vapor = %.1f °C)\n', ...
                P_fail, M_P.T_vapor(i_fail));
    end
    xlabel('CPU Power P_{CPU} (W)'); ylabel('Temperature (°C)');
    title('Effect of CPU Power & Coolant Dry-Out Limit');
    legend('Location', 'northwest', 'FontSize', 7.5);

    fprintf('All parametric figures generated successfully.\n');
    fprintf('==============================================================\n');
end

function M = sweep_1d(p_base, field_name, vals, dx)
    n = numel(vals);
    M.T_cpu = zeros(n,1); M.T_pipe_evap = zeros(n,1); M.T_vapor = zeros(n,1);
    M.T_s   = zeros(n,1); M.T_air_out   = zeros(n,1); M.T_air_mid = zeros(n,1);
    M.h_bar = zeros(n,1); M.Q_pipe = zeros(n,1); M.Q_max_eff = zeros(n,1);

    for i = 1:n
        p = p_base;
        if strcmp(field_name, 't')
            p.t = vals(i);
            p.s = (p.H - p.N_fins * p.t) / (p.N_fins - 1);
        elseif strcmp(field_name, 'H')
            % Keep reference spacing s fixed as stack height H changes
            p.H      = vals(i);
            p.L_c    = p.H;
            p.N_fins = floor((p.H + p.s) / (p.t + p.s));
            p.s      = (p.H - p.N_fins * p.t) / (p.N_fins - 1);
        elseif strcmp(field_name, 'rpm')
            r_sc     = vals(i) / 100;
            p.V_max  = p_base.V_max  * r_sc;
            p.dP_max = p_base.dP_max * (r_sc^2);
        else
            p.(field_name) = vals(i);
        end

        r = solve_dual_tower(p, dx);
        M.T_cpu(i)       = r.T_cpu;
        M.T_pipe_evap(i) = r.T_pipe_evap;
        M.T_vapor(i)     = r.T_vapor;
        M.T_s(i)         = r.T_s;
        M.T_air_out(i)   = r.T_air_out;
        M.T_air_mid(i)   = r.T_air_mid;
        M.h_bar(i)       = r.h_bar;
        M.Q_pipe(i)      = r.Q_pipe;
        M.Q_max_eff(i)   = r.Q_max_eff;
    end
end

function plot_temp_bundle(x_vals, M, x_lbl, ttl, T_lim)
    hold on; grid on;
    plot(x_vals, M.T_cpu,       '-o', 'LineWidth', 2.0, 'DisplayName', 'T_{CPU}');
    plot(x_vals, M.T_pipe_evap, '-s', 'LineWidth', 1.4, 'DisplayName', 'T_{pipe,evap}');
    plot(x_vals, M.T_vapor,     '-^', 'LineWidth', 1.4, 'DisplayName', 'T_{vapor}');
    plot(x_vals, M.T_s,         '-d', 'LineWidth', 1.4, 'DisplayName', 'T_s');
    plot(x_vals, M.T_air_out,   '--', 'LineWidth', 1.3, 'DisplayName', 'T_{air,out}');
    yline(T_lim, 'r--', '95°C Limit', 'LineWidth', 1.1, 'HandleVisibility', 'off');
    xlabel(x_lbl); ylabel('Temperature (°C)');
    title(ttl);
    legend('Location', 'best', 'FontSize', 7.5);
end

%% ========================================================================
%  7. MESH INDEPENDENCE & ANALYTICAL BESSEL VALIDATION (PROJECT 4 SEC. 14)
% =========================================================================
function run_validation_study(p)
    dx_list = [2.0, 1.0, 0.5, 0.25] * 1e-3;
    n = numel(dx_list);
    nodes_arr = zeros(n,1); Ts_arr = zeros(n,1); Tcpu_arr = zeros(n,1);
    etaf_arr  = zeros(n,1); err_arr = zeros(n,1);

    for k = 1:n
        r = solve_dual_tower(p, dx_list(k));
        fdm_tmp = solve_2d_fin_pde(p, r.h_bar, dx_list(k));
        nodes_arr(k) = fdm_tmp.Nnodes;
        Ts_arr(k)    = r.T_s;
        Tcpu_arr(k)  = r.T_cpu;
        etaf_arr(k)  = r.eta_f;
        err_arr(k)   = r.energy_err_pct;
        h_ref        = r.h_bar;
    end

    % Analytical Validation: Schmidt Equivalent Circular Fin (Modified Bessel)
    A_cell = (p.L * p.B) / p.N_p;
    r_eq   = sqrt(A_cell / pi);
    m      = sqrt(2 * h_ref / (p.k_f * p.t));
    mr_o   = m * p.r_o;
    mr_eq  = m * r_eq;
    eta_bessel = (2 * p.r_o / (m * (r_eq^2 - p.r_o^2))) * ...
                 (besselk(1, mr_o)*besseli(1, mr_eq) - besseli(1, mr_o)*besselk(1, mr_eq)) / ...
                 (besseli(0, mr_o)*besselk(1, mr_eq) + besselk(0, mr_o)*besseli(1, mr_eq));

    diff_bessel_pct = abs(etaf_arr(end) - eta_bessel) / eta_bessel * 100;

    fprintf('\n================ MESH INDEPENDENCE & VALIDATION ================\n');
    fprintf('%8s | %7s | %9s | %9s | %8s | %13s\n', ...
            'dx (mm)', 'Nodes', 'T_s (°C)', 'T_CPU(°C)', 'eta_f', 'FDM Err (%)');
    fprintf('----------------------------------------------------------------\n');
    for k = 1:n
        fprintf('%8.2f | %7d | %9.3f | %9.3f | %8.4f | %13.2e\n', ...
                dx_list(k)*1e3, nodes_arr(k), Ts_arr(k), Tcpu_arr(k), etaf_arr(k), err_arr(k));
    end
    fprintf('----------------------------------------------------------------\n');
    fprintf('Analytical Schmidt Bessel Fin Efficiency : %.4f\n', eta_bessel);
    fprintf('Finest 2D FDM Fin Efficiency             : %.4f (Diff = %.2f%%)\n', ...
            etaf_arr(end), diff_bessel_pct);
    fprintf('================================================================\n');

    % Visual Validation Plot
    figure('Name', 'Mesh Independence & Analytical Validation', ...
           'Position', [160, 160, 960, 400], 'Color', 'w');
    tl = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, 'Numerical Verification: Mesh Convergence & Schmidt Bessel Comparison', 'FontWeight', 'bold');

    nexttile;
    semilogx(nodes_arr, Tcpu_arr, '-o', 'LineWidth', 2); grid on;
    xlabel('Quadrant I Grid Nodes (log scale)'); ylabel('Predicted T_{CPU} (°C)');
    title('Mesh Independence of T_{CPU}');

    nexttile; hold on; grid on;
    semilogx(nodes_arr, etaf_arr, '-s', 'LineWidth', 2, 'DisplayName', '2D Sparse FDM \eta_f');
    yline(eta_bessel, 'r--', sprintf('Analytical Bessel \\eta_f = %.4f', eta_bessel), ...
          'LineWidth', 1.6, 'DisplayName', 'Schmidt Bessel Analytical');
    xlabel('Quadrant I Grid Nodes (log scale)'); ylabel('Fin Efficiency \eta_f');
    title('2D FDM vs. Analytical Circular-Fin Model');
    legend('Location', 'best');
end