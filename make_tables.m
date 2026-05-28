%% make_tables.m
% Generates four styled table PNGs in tables/ from analysis_results.mat.
% Uses the TeX interpreter for italics, Greek, subscripts, and the ±
% character.  Uncertainty is reported as SEM (= std/sqrt(n)) and the
% significant figures track the magnitude of the uncertainty.
%
% Tables:
%   table01_physical_setup.png
%   table02_cd_extraction.png
%   table03_damping_per_shape.png
%   table04_reynolds_regime.png

clear; close all;

%% Load
fprintf('Loading analysis_results.mat...\n');
S = load('analysis_results.mat');
results = S.results;
shapes  = S.shapes;
phys    = S.phys;

tab_dir = 'tables';
if ~isfolder(tab_dir); mkdir(tab_dir); end

shape_order = {'sphere', 'cylinder', 'square', 'bowl'};

%% Table 1: Physical setup parameters per shape
fprintf('Generating Table 1: Physical setup...\n');

headers = {'Shape', ...
           '{\it m}_{shell} [g]', ...
           '{\it m}_{total} [g]', ...
           '{\it I}_{pivot} [kg\cdot m^{2}]', ...
           '{\it A}_{ref} [m^{2}]', ...
           '{\it D}_{char} [m]', ...
           '\omega_{n,theory} [rad/s]'};

rows = cell(numel(shape_order), 1);
for i = 1:numel(shape_order)
    sh  = shape_order{i};
    sn  = phys.shape_map.(sh);
    sd  = phys.shape_data.(sh);
    shp = phys.shell.(sn);
    rows{i} = {nice_shape(sh), ...
               sprintf('%.1f',     shp.mass*1e3), ...
               sprintf('%.1f',     sd.m_total*1e3), ...
               sprintf('%.5f',     sd.I_pivot), ...
               sprintf('%.5f',     sd.A_ref), ...
               sprintf('%.4f',     sd.D_char), ...
               sprintf('%.3f',     sd.wn_theory)};
end
save_table_png(fullfile(tab_dir, 'table01_physical_setup.png'), ...
    'Table 1.  Physical setup per shape', headers, rows, ...
    [0.13 0.12 0.12 0.18 0.13 0.12 0.20]);

%% Table 2: C_D extraction (literature vs Methods A and B)
fprintf('Generating Table 2: C_D extraction comparison...\n');

cd_lit_map = literature_cd();
[cd_A, cd_A_sem, cd_B, cd_B_sem] = recompute_cd(results, phys, shape_order);

headers = {'Shape', ...
           'Literature {\it C}_{D}', ...
           'Method A: M4 \alpha direct', ...
           'Method B: M3 lumped'};

rows = cell(numel(shape_order), 1);
for i = 1:numel(shape_order)
    sh = shape_order{i};
    rows{i} = {nice_shape(sh), ...
               sprintf('%.2f', cd_lit_map.(sh)), ...
               format_cd_extracted(cd_A(i), cd_A_sem(i), cd_lit_map.(sh)), ...
               format_cd_extracted(cd_B(i), cd_B_sem(i), cd_lit_map.(sh))};
end
save_table_png(fullfile(tab_dir, 'table02_cd_extraction.png'), ...
    'Table 2.  Drag coefficient extraction (literature: Hoerner 1965; values are mean ± SEM)', ...
    headers, rows, [0.16 0.20 0.32 0.32]);

%% Table 3: M4 damping parameters per shape (mean ± SEM)
fprintf('Generating Table 3: M4 damping parameters...\n');

headers = {'Shape', ...
           '\beta_{p}  [rad/s]', ...
           '\gamma  [rad/s^{2}]', ...
           '\alpha  [1/rad]', ...
           '\omega_{n}  [rad/s]', ...
           'M4 {\it R}^{2}'};

rows = cell(numel(shape_order), 1);
for i = 1:numel(shape_order)
    sh = shape_order{i};
    idx = find(strcmp({shapes.shape}, sh), 1);
    if isempty(idx)
        rows{i} = {nice_shape(sh), '—', '—', '—', '—', '—'};
        continue;
    end
    s = shapes(idx);
    sel = results(strcmp({results.shape}, sh));
    r2_vals = arrayfun(@(r) r.m4.R2, sel);
    r2_vals = r2_vals(isfinite(r2_vals));
    r2_mean = mean(r2_vals);
    r2_sem  = std(r2_vals) / sqrt(numel(r2_vals));
    rows{i} = {nice_shape(sh), ...
               format_with_unc(s.m4.beta_p_mean,  s.m4.beta_p_sem), ...
               format_with_unc(s.m4.gamma_mean,   s.m4.gamma_sem), ...
               format_with_unc(s.m4.alpha_mean,   s.m4.alpha_sem), ...
               format_with_unc(s.m4.omega_n_mean, s.m4.omega_n_sem), ...
               format_with_unc(r2_mean,           r2_sem)};
end
save_table_png(fullfile(tab_dir, 'table03_damping_per_shape.png'), ...
    'Table 3.  M4 fitted damping parameters per shape  (mean ± SEM across trials)', ...
    headers, rows, [0.12 0.18 0.18 0.18 0.18 0.16]);

%% Table 4: Reynolds number regime
fprintf('Generating Table 4: Reynolds regime...\n');

headers = {'Scenario', ...
           '{\it V} [m/s]', ...
           '{\it D}_{char} [m]', ...
           '\rho_{air} [kg/m^{3}]', ...
           'Reynolds  {\it Re}', ...
           'Regime / {\it C}_{D} validity'};

% Pendulum Re bounded by low- and high-amplitude trials
have_Re = isfield(results, 'Re_peak');
if have_Re
    Re_all = [results.Re_peak];   Re_all = Re_all(isfinite(Re_all));
    v_all  = [results.v_peak];    v_all  = v_all(isfinite(v_all));
    pend_v_lo = min(v_all);  pend_v_hi = max(v_all);
    pend_Re_lo = min(Re_all); pend_Re_hi = max(Re_all);
else
    om = mean(arrayfun(@(s) s.m4.omega_n_mean, shapes));
    pend_v_lo = om * (5  * pi/180) * phys.L_com;
    pend_v_hi = om * (60 * pi/180) * phys.L_com;
    nu_air    = 1.48e-5;
    pend_Re_lo = pend_v_lo * 0.1016 / nu_air;
    pend_Re_hi = pend_v_hi * 0.1016 / nu_air;
end

rho_pend = phys.rho_air;
D_pend   = 0.1016;
rho_re   = 0.040;
V_re     = 350;
D_re     = 0.40;
nu_re    = 1.45e-5 / 0.040;
Re_re    = V_re * D_re / nu_re;

rows = {
    {'Pendulum (low amp, ~5°)',           sprintf('%.2f', pend_v_lo),  ...
     sprintf('%.4f', D_pend), sprintf('%.3f', rho_pend), ...
     format_sci(pend_Re_lo, 3), 'Subcritical (lit. {\it C}_{D} valid)'};

    {'Pendulum (high amp, ~60°)',         sprintf('%.2f', pend_v_hi),  ...
     sprintf('%.4f', D_pend), sprintf('%.3f', rho_pend), ...
     format_sci(pend_Re_hi, 3), 'Subcritical (lit. {\it C}_{D} valid)'};

    {'Reentry (25 km, {\it V} = 350 m/s)', sprintf('%d',  V_re),       ...
     sprintf('%.2f', D_re),    sprintf('%.3f', rho_re), ...
     format_sci(Re_re, 3),     'Supercritical for sphere; bluff bodies still constant {\it C}_{D}'};
};
save_table_png(fullfile(tab_dir, 'table04_reynolds_regime.png'), ...
    'Table 4.  Reynolds number for pendulum experiment and rocket-reentry scenario', ...
    headers, rows, [0.27 0.10 0.12 0.14 0.13 0.24]);

fprintf('\nAll tables saved to %s/\n', tab_dir);


%%                     LOCAL FUNCTIONS
function s = nice_shape(sh)
    switch sh
        case 'square';   s = 'cube (square)';
        case 'sphere';   s = 'sphere';
        case 'cylinder'; s = 'cylinder';
        case 'bowl';     s = 'bowl (cup)';
        otherwise;       s = sh;
    end
end


function txt = format_with_unc(val, unc)
% Format "value ± uncertainty" with consistent significant figures.
% Uncertainty determines decimal places:
%   - 2 sig figs if leading digit is 1 or 2; 1 sig fig otherwise
% The unicode ± character is preserved through the TeX interpreter as-is.
    if ~isfinite(val); txt = '—'; return; end
    if ~isfinite(unc) || unc <= 0
        txt = sprintf('%.4g', val); return;
    end

    log_unc  = floor(log10(unc));
    leading  = unc * 10^(-log_unc);
    if leading < 3; sig_unc = 2; else; sig_unc = 1; end
    n_dec = max(0, sig_unc - 1 - log_unc);

    fmt = sprintf('%%.%df  ±  %%.%df', n_dec, n_dec);
    txt = sprintf(fmt, val, unc);
end


function s = format_sci(x, sig_figs)
% Scientific notation rendered with TeX:  "m \times 10^{e}".
    if nargin < 2; sig_figs = 3; end
    if ~isfinite(x); s = '—'; return; end
    if x == 0;       s = '0'; return; end
    e = floor(log10(abs(x)));
    m = x / 10^e;
    mant = sprintf(['%.' num2str(max(sig_figs-1, 0)) 'f'], m);
    s = sprintf('%s \\times 10^{%d}', mant, e);
end


function txt = format_cd_extracted(cd_extr, cd_sem, cd_lit)
% C_D extraction cell: "0.470 ± 0.012  (=lit / +X.X%)"
    if ~isfinite(cd_extr); txt = '—'; return; end
    base = format_with_unc(cd_extr, cd_sem);
    err_pct = 100 * (cd_extr - cd_lit) / cd_lit;
    if abs(err_pct) < 0.5
        txt = sprintf('%s   (=lit)', base);
    else
        txt = sprintf('%s   (%+.1f%%)', base, err_pct);
    end
end


function cd_lit_map = literature_cd()
% Literature C_D values from Hoerner 1965, "Fluid-Dynamic Drag":
%   sphere   = 0.47   (smooth sphere, subcritical Re)
%   cylinder = 0.53   (finite-length cylinder L/D = 1, cross-flow)
%   square   = 1.05   (cube face-on)
%   bowl     = 1.38   (anemometer-cup pair, concave-side leading)
    cd_lit_map = struct('sphere', 0.47, 'cylinder', 0.53, ...
                        'square', 1.05, 'bowl',     1.38);
end


function [cd_A, cd_A_sem, cd_B, cd_B_sem] = recompute_cd(results, phys, shape_order)
% Mirror of make_graph4 C_D extraction with SEM uncertainties.
% Returns Method A (M4 alpha direct) and Method B (M3 lumped damping).

    n_shapes = numel(shape_order);
    cd_A = NaN(1, n_shapes);  cd_A_sem = NaN(1, n_shapes);
    cd_B = NaN(1, n_shapes);  cd_B_sem = NaN(1, n_shapes);

    cd_lit_map = literature_cd();

    high_amp_mask = [results.nominal_angle_deg] >= 40;

    L     = phys.L_com;
    rho   = phys.rho_air;
    A_sph = phys.shape_data.sphere.A_ref;
    I_sph = phys.shape_data.sphere.I_pivot;
    alpha_predicted_sphere = 0.5 * rho * A_sph * cd_lit_map.sphere * L^3 / I_sph;

    s = struct();
    for i = 1:n_shapes
        sh = shape_order{i};
        mask = strcmp({results.shape}, sh) & high_amp_mask;
        sel  = results(mask);
        if isempty(sel); continue; end
        a_vals  = arrayfun(@(r) r.m4.params.alpha,   sel);
        bp_vals = arrayfun(@(r) r.m3.params.beta_p,  sel);
        wn_vals = arrayfun(@(r) r.m4.params.omega_n, sel);
        th_vals = arrayfun(@(r) r.theta0_abs_deg * pi/180, sel);
        s.(sh).n          = numel(a_vals);
        s.(sh).alpha      = mean(a_vals);
        s.(sh).alpha_sem  = std(a_vals)  / sqrt(numel(a_vals));
        s.(sh).bpM3       = mean(bp_vals);
        s.(sh).bpM3_sem   = std(bp_vals) / sqrt(numel(bp_vals));
        s.(sh).omega_n    = mean(wn_vals, 'omitnan');
        s.(sh).theta_ref  = mean(th_vals, 'omitnan');
    end

    % --- Method A: sphere-anchored M4 alpha direct ---
    if isfield(s, 'sphere')
        alpha_extra_A = s.sphere.alpha - alpha_predicted_sphere;
    else
        alpha_extra_A = 0;
    end
    for i = 1:n_shapes
        sh = shape_order{i};
        if ~isfield(s, sh); continue; end
        I = phys.shape_data.(sh).I_pivot;
        A = phys.shape_data.(sh).A_ref;
        cd_A(i)     = 2 * I * (s.(sh).alpha - alpha_extra_A) / (rho * A * L^3);
        cd_A_sem(i) = 2 * I * s.(sh).alpha_sem / (rho * A * L^3);
    end

    % --- Method B: M3 lumped damping via energy balance ---
    alpha_eq     = NaN(1, n_shapes);
    alpha_eq_sem = NaN(1, n_shapes);
    for i = 1:n_shapes
        sh = shape_order{i};
        if ~isfield(s, sh); continue; end
        omega = s.(sh).omega_n;
        th_r  = s.(sh).theta_ref;
        alpha_eq(i)     = (3*pi/4) * s.(sh).bpM3      / (omega * th_r);
        alpha_eq_sem(i) = (3*pi/4) * s.(sh).bpM3_sem  / (omega * th_r);
    end
    if isfield(s, 'sphere')
        alpha_extra_B = alpha_eq(strcmp(shape_order, 'sphere')) - alpha_predicted_sphere;
    else
        alpha_extra_B = 0;
    end
    for i = 1:n_shapes
        sh = shape_order{i};
        if ~isfinite(alpha_eq(i)); continue; end
        I = phys.shape_data.(sh).I_pivot;
        A = phys.shape_data.(sh).A_ref;
        cd_B(i)     = 2 * I * (alpha_eq(i) - alpha_extra_B) / (rho * A * L^3);
        cd_B_sem(i) = 2 * I * alpha_eq_sem(i) / (rho * A * L^3);
    end
end


function save_table_png(out_path, title_str, headers, rows, col_widths_norm)
% Render a styled table as a PNG with the TeX interpreter so headers and
% cells display italics, subscripts, Greek letters, and \pm correctly.

    n_cols = numel(headers);
    n_rows = numel(rows);
    if nargin < 5 || isempty(col_widths_norm)
        col_widths_norm = ones(1, n_cols) / n_cols;
    end
    col_widths_norm = col_widths_norm(:)' / sum(col_widths_norm);

    % Layout (in pixels)
    fig_w_px      = 1500;
    title_h_px    = 64;
    header_h_px   = 54;
    row_h_px      = 44;
    bottom_pad_px = 18;
    side_pad_px   = 26;
    fig_h_px      = title_h_px + header_h_px + n_rows * row_h_px + bottom_pad_px;

    fig = figure('Position', [80 80 fig_w_px fig_h_px], ...
                 'Color', 'w', 'Visible', 'off');
    ax = axes(fig, 'Position', [0 0 1 1]);
    set(ax, 'XLim', [0 1], 'YLim', [0 1], 'Visible', 'off');
    hold(ax, 'on');

    y_title_top  = 1.0;
    y_title_bot  = y_title_top - title_h_px / fig_h_px;
    y_header_top = y_title_bot;
    y_header_bot = y_header_top - header_h_px / fig_h_px;
    y_data_top   = y_header_bot;

    % --- Title bar ---
    patch(ax, [0 1 1 0], [y_title_bot y_title_bot y_title_top y_title_top], ...
        [0.16 0.27 0.42], 'EdgeColor', 'none');
    text(ax, 0.5, (y_title_top + y_title_bot)/2, title_str, ...
        'FontSize', 17, 'FontWeight', 'bold', 'Color', 'w', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Interpreter', 'tex');

    % --- Header row ---
    patch(ax, [0 1 1 0], [y_header_bot y_header_bot y_header_top y_header_top], ...
        [0.90 0.93 0.97], 'EdgeColor', 'none');
    line(ax, [0 1], [y_header_bot y_header_bot], 'Color', [0.16 0.27 0.42], ...
        'LineWidth', 2);

    x_edges = side_pad_px/fig_w_px + ...
              (1 - 2*side_pad_px/fig_w_px) * [0, cumsum(col_widths_norm)];
    x_centers = (x_edges(1:end-1) + x_edges(2:end)) / 2;

    for c = 1:n_cols
        text(ax, x_centers(c), (y_header_top + y_header_bot)/2, headers{c}, ...
            'FontSize', 14, 'FontWeight', 'bold', 'Color', [0.10 0.10 0.20], ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'Interpreter', 'tex');
    end

    % --- Data rows (alternating shading) ---
    y_cursor = y_data_top;
    for r = 1:n_rows
        y_top = y_cursor;
        y_cursor = y_cursor - row_h_px / fig_h_px;
        y_bot = y_cursor;
        y_mid = (y_top + y_bot) / 2;

        if mod(r, 2) == 0
            patch(ax, [0 1 1 0], [y_bot y_bot y_top y_top], ...
                [0.97 0.98 0.99], 'EdgeColor', 'none');
        end
        line(ax, [0 1], [y_bot y_bot], 'Color', [0.85 0.88 0.92], ...
             'LineWidth', 0.5);

        for c = 1:n_cols
            cell_val = rows{r}{c};
            if c == 1
                text(ax, x_edges(1) + 0.005, y_mid, cell_val, ...
                    'FontSize', 13, 'FontWeight', 'bold', ...
                    'Color', [0.10 0.10 0.20], ...
                    'HorizontalAlignment', 'left', ...
                    'VerticalAlignment', 'middle', ...
                    'Interpreter', 'tex');
            else
                text(ax, x_centers(c), y_mid, cell_val, ...
                    'FontSize', 13, 'Color', [0.15 0.15 0.20], ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'middle', ...
                    'Interpreter', 'tex');
            end
        end
    end

    line(ax, [0 1], [y_cursor y_cursor], 'Color', [0.16 0.27 0.42], ...
        'LineWidth', 1.5);

    exportgraphics(fig, out_path, 'Resolution', 300);
    close(fig);
    fprintf('  Saved %s\n', out_path);
end
