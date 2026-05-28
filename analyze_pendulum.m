%% analyze_pendulum.m
% Fits four nested damping models to every preprocessed pendulum trial,
% aggregates per-shape statistics, and writes analysis_results.mat.
% Requires trials.mat from load_trials.m.
%
% Models (theta in radians):
%   M1  th'' + 2*beta*th' + wn^2*th = 0                                (log-decrement)
%   M2  th'' + 2*beta*th' + wn^2*sin(th) = 0                           (sin + viscous)
%   M3  th'' + 2*bp*th' + gamma*tanh(K*th') + wn^2*sin(th) = 0         (+Coulomb)
%   M4  M3 + alpha*th'*|th'|                                           (+quadratic drag)

%% Setup and physical parameters
clear; clc; close all;

load('trials.mat', 'trials');
fprintf('Loaded %d trials from trials.mat\n', numel(trials));

if ~isfolder('figures'); mkdir('figures'); end

% --- Physical constants ---
phys.L_com      = 0.4826;          % pivot-to-bob-center [m] (19 in)
phys.L_com_unc  = 0.0051;          % uncertainty [m] (0.2 in)
phys.L_rod      = 0.6;             % rod length [m]
phys.m_rod      = 0.0698;          % rod mass [kg]
phys.m_bob      = 0.2678;          % aluminum bob mass [kg]
phys.rho_air    = 1.225;           % air density [kg/m^3]
phys.mu_air     = 1.81e-5;         % air dynamic viscosity at ~20 C [Pa s]
phys.nu_air     = phys.mu_air / phys.rho_air;  % kinematic visc. [m^2/s]
phys.g          = 9.81;            % gravitational acceleration [m/s^2]

% --- Per-shape shell properties ---
% D_char is the characteristic length used for Reynolds number
% (the projected dimension that the flow "sees").
phys.shell.sphere.mass   = 0.1028;
phys.shell.sphere.A_ref  = 0.00811;   % pi*r^2, r = 2 in
phys.shell.sphere.D_char = 0.1016;    % 4 in diameter
phys.shell.sphere.I_cm   = (2/5) * 0.1028 * 0.0508^2;

phys.shell.cube.mass     = 0.2063;
phys.shell.cube.A_ref    = 0.01032;   % s^2, s = 4 in
phys.shell.cube.D_char   = 0.1016;    % 4 in side
phys.shell.cube.I_cm     = (1/6) * 0.2063 * 0.1016^2;

phys.shell.cylinder.mass = 0.1652;
phys.shell.cylinder.A_ref= 0.01032;   % d*h, d = h = 4 in (side projection)
phys.shell.cylinder.D_char = 0.1016;  % 4 in diameter (cross-flow)
phys.shell.cylinder.I_cm = (1/12) * 0.1652 * (3*0.0508^2 + 0.1016^2);

phys.shell.bowl.mass     = 0.1243;
phys.shell.bowl.A_ref    = 0.00811;   % pi*r_outer^2, r = 2 in
phys.shell.bowl.D_char   = 0.1016;    % 4 in outer rim diameter
phys.shell.bowl.I_cm     = (1/2) * 0.1243 * (0.0508^2 + 0.0381^2);

% Map data shape names to shell struct field names
phys.shape_map = struct('square','cube', 'sphere','sphere', ...
                        'cylinder','cylinder', 'bowl','bowl');

% Literature C_D values (all from Hoerner 1965, Fluid-Dynamic Drag,
% archive.org/details/FluidDynamicDragHoerner1965)
%   sphere   = 0.47   (smooth sphere, subcritical Re)
%   cube     = 1.05   (cube face-on)
%   cylinder = 0.53   (finite-length cylinder L/D = 1, cross-flow)
%   bowl     = 1.38   (anemometer-cup pair, concave-side leading)
phys.CD_lit.sphere   = 0.47;
phys.CD_lit.cube     = 1.05;
phys.CD_lit.cylinder = 0.53;
phys.CD_lit.bowl     = 1.38;

% --- Compute per-shape I_pivot and theoretical omega_n ---
I_rod = (1/3) * phys.m_rod * phys.L_rod^2;

fprintf('\n========== PHYSICAL PARAMETERS ==========\n\n');
fprintf('  %-10s  m_total[g]  I_pivot[kg*m^2]  omega_n_theory[rad/s]\n', 'Shape');
fprintf('  %-10s  ----------  ---------------  --------------------\n', '----------');

data_shapes = {'sphere', 'cylinder', 'square', 'bowl'};
for i = 1:4
    ds = data_shapes{i};
    sn = phys.shape_map.(ds);
    sh = phys.shell.(sn);

    m_total = phys.m_rod + phys.m_bob + sh.mass;
    I_bob   = phys.m_bob * phys.L_com^2;
    I_shell = sh.mass * phys.L_com^2 + sh.I_cm;
    I_piv   = I_rod + I_bob + I_shell;

    L_cm = (phys.m_rod * phys.L_rod/2 + (phys.m_bob + sh.mass) * phys.L_com) / m_total;
    wn_theory = sqrt(m_total * phys.g * L_cm / I_piv);

    phys.shape_data.(ds).m_total = m_total;
    phys.shape_data.(ds).I_pivot = I_piv;
    phys.shape_data.(ds).L_cm    = L_cm;
    phys.shape_data.(ds).wn_theory = wn_theory;
    phys.shape_data.(ds).A_ref   = sh.A_ref;
    phys.shape_data.(ds).D_char  = sh.D_char;

    fprintf('  %-10s  %10.1f  %15.5f  %20.3f\n', ds, m_total*1e3, I_piv, wn_theory);
end
fprintf('\n');

%% Model fitting
fprintf('========== MODEL FITTING ==========\n\n');

n_trials = numel(trials);
results = [];
n_skip = 0;
t_start = tic;

for i = 1:n_trials
    tr = trials(i);

    if ~tr.preproc.ok
        n_skip = n_skip + 1; continue;
    end
    if tr.used_for_sysid
        n_skip = n_skip + 1; continue;
    end

    t     = tr.t(:);
    theta = tr.theta(:);
    th0   = tr.theta0_rad;
    thd0  = tr.theta_dot0_rad_s;
    y0    = [th0; thd0];

    % M1 log-decrement on peaks within |theta| <= 30 deg, simulated over
    % the full trial so R^2 reflects small-angle breakdown.
    m1 = logdec_fit(t, theta, th0, thd0, 30);

    % --- ODE integrator options ---
    wn_seed = m1.params.omega_n;
    if ~isfinite(wn_seed) || wn_seed <= 0; wn_seed = 4.6; end
    max_step = max(1e-4, (2*pi/wn_seed) / 100);
    odeopts  = odeset('RelTol', 1e-9, 'AbsTol', 1e-11, 'MaxStep', max_step);

    beta_seed = m1.params.beta;
    if ~isfinite(beta_seed) || beta_seed < 0; beta_seed = 0.05; end

    % --- M2: sin + viscous ---
    m2 = fit_ode_model('m2', [beta_seed, wn_seed], ...
                       [0, 0.1], [5.0, 30.0], ...
                       t, theta, y0, odeopts);

    % --- M3: sin + viscous + Coulomb ---
    bp_seed    = max(0.5 * m2.params.beta, 1e-4);
    gamma_seed = max(0.5 * m2.params.beta * m2.params.omega_n * mean(abs(theta)), 1e-4);
    m3 = fit_ode_model('m3', [bp_seed, gamma_seed, m2.params.omega_n], ...
                       [0, 0, 0.1], [5.0, 5.0, 30.0], ...
                       t, theta, y0, odeopts);

    % --- M4: sin + viscous + Coulomb + quadratic drag ---
    alpha_seed = seed_alpha_hilbert(t, theta, m2.params.omega_n);
    if ~isfinite(alpha_seed) || alpha_seed < 0; alpha_seed = 0.05; end
    alpha_seed = max(alpha_seed, 0.01);
    m4 = fit_ode_model('m4', [m3.params.beta_p, m3.params.gamma, alpha_seed, m3.params.omega_n], ...
                       [0, 0, 0, 0.1], [5.0, 5.0, 10.0, 30.0], ...
                       t, theta, y0, odeopts);

    % --- Per-oscillation period extraction ---
    osc = oscillation_periods(t, theta);

    % --- Reynolds number at peak swing velocity ---
    % v_peak = omega * theta_max * L_com    (linear velocity at the bob)
    % Re_peak = v_peak * D_char / nu_air
    sd_tr = phys.shape_data.(tr.shape);
    omega_use = m4.params.omega_n;
    if ~isfinite(omega_use) || omega_use <= 0
        omega_use = sd_tr.wn_theory;
    end
    theta_max = max(abs(theta));
    v_peak    = omega_use * theta_max * phys.L_com;
    Re_peak   = v_peak * sd_tr.D_char / phys.nu_air;

    % --- Pack result ---
    rec.shape             = tr.shape;
    rec.nominal_angle_deg = tr.nominal_angle_deg;
    rec.trial_number      = tr.trial_number;
    rec.filename          = tr.filename;
    rec.theta0_deg        = th0 * 180/pi;
    rec.theta0_abs_deg    = abs(th0) * 180/pi;
    rec.n_full_cycles     = tr.n_full_cycles;
    rec.t                 = t;
    rec.theta             = theta;
    rec.y0                = y0;
    rec.m1 = m1;
    rec.m2 = m2;
    rec.m3 = m3;
    rec.m4 = m4;
    rec.osc = osc;
    rec.v_peak  = v_peak;
    rec.Re_peak = Re_peak;

    if isempty(results); results = rec; else; results(end+1) = rec; end %#ok<AGROW>

    if mod(i, 10) == 0 || i == n_trials
        fprintf('  %d/%d done (%.1fs, last: %s, M4 R^2=%.4f)\n', ...
                i, n_trials, toc(t_start), tr.filename, m4.R2);
    end
end

fprintf('\n%d trials fitted, %d skipped, %.1f s total\n\n', ...
        numel(results), n_skip, toc(t_start));

%% Aggregate per-group and per-shape
fprintf('========== AGGREGATION ==========\n\n');

groups = aggregate_groups(results);
shapes = aggregate_shapes(results, groups);

%% Console summary and verification
fprintf('========== RESULTS SUMMARY ==========\n\n');

% --- omega_n consistency ---
fprintf('--- Natural frequency consistency ---\n');
fprintf('  %-10s  M1_wn       M2_wn       M4_wn\n', 'Shape');
for i = 1:numel(shapes)
    s = shapes(i);
    fprintf('  %-10s  %.3f±%.3f  %.3f±%.3f  %.3f±%.3f\n', s.shape, ...
            s.m1.omega_n_mean, s.m1.omega_n_std, ...
            s.m2.omega_n_mean, s.m2.omega_n_std, ...
            s.m4.omega_n_mean, s.m4.omega_n_std);
end
all_wn = arrayfun(@(s) s.m4.omega_n_mean, shapes);
fprintf('  Cross-shape M4 omega_n: %.3f ± %.3f rad/s (CV = %.2f%%)\n\n', ...
        mean(all_wn), std(all_wn), 100*std(all_wn)/mean(all_wn));

% --- Model goodness-of-fit ---
fprintf('--- Model R^2 (per-shape mean) ---\n');
fprintf('  %-10s  M1_R2    M2_R2    M3_R2    M4_R2\n', 'Shape');
for i = 1:numel(shapes)
    s = shapes(i);
    fprintf('  %-10s  %.4f   %.4f   %.4f   %.4f\n', s.shape, ...
            s.m1.R2_mean, s.m2.R2_mean, s.m3.R2_mean, s.m4.R2_mean);
end
fprintf('\n');

% --- M4 damping parameters ---
fprintf('--- M4 damping parameters (per-shape mean ± std) ---\n');
fprintf('  %-10s  beta_p       gamma        alpha        omega_n\n', 'Shape');
for i = 1:numel(shapes)
    s = shapes(i);
    fprintf('  %-10s  %.4f±%.4f  %.4f±%.4f  %.4f±%.4f  %.3f±%.3f\n', s.shape, ...
            s.m4.beta_p_mean, s.m4.beta_p_std, ...
            s.m4.gamma_mean, s.m4.gamma_std, ...
            s.m4.alpha_mean, s.m4.alpha_std, ...
            s.m4.omega_n_mean, s.m4.omega_n_std);
end
all_gamma = arrayfun(@(s) s.m4.gamma_mean, shapes);
fprintf('  Coulomb gamma cross-shape: %.4f ± %.4f (CV = %.1f%%)\n\n', ...
        mean(all_gamma), std(all_gamma), 100*std(all_gamma)/mean(all_gamma));

% --- Verification: omega_n theory vs fitted ---
fprintf('--- Verification: omega_n theory vs fitted ---\n');
for i = 1:numel(shapes)
    s = shapes(i);
    sd = phys.shape_data.(s.shape);
    err_pct = 100 * abs(sd.wn_theory - s.m4.omega_n_mean) / s.m4.omega_n_mean;
    fprintf('  %-10s  theory=%.3f  fitted=%.3f  err=%.1f%%\n', ...
            s.shape, sd.wn_theory, s.m4.omega_n_mean, err_pct);
end
fprintf('\n');

% Re = v_peak * D_char / nu_air at the peak swing velocity.
fprintf('--- Reynolds number range (peak swing velocity) ---\n');
fprintf('  nu_air = %.2e m^2/s,  rho_air = %.3f kg/m^3\n', ...
        phys.nu_air, phys.rho_air);
fprintf('  %-10s  D_char[m]  v_peak[m/s]    Re_peak\n', 'Shape');
fprintf('  %-10s  ---------  -------------  --------------------\n', '----------');
all_Re = [];
for i = 1:numel(shapes)
    s = shapes(i);
    sel = results(strcmp({results.shape}, s.shape));
    if isempty(sel); continue; end
    Re_vals = arrayfun(@(r) r.Re_peak, sel);
    v_vals  = arrayfun(@(r) r.v_peak,  sel);
    sd = phys.shape_data.(s.shape);
    fprintf('  %-10s  %.4f     %.2f - %.2f    %.0f - %.0f  (mean %.0f)\n', ...
            s.shape, sd.D_char, ...
            min(v_vals), max(v_vals), ...
            min(Re_vals), max(Re_vals), mean(Re_vals));
    all_Re = [all_Re; Re_vals(:)]; %#ok<AGROW>
end
fprintf('  Overall Re range: %.0f - %.0f  (subcritical regime; literature\n', ...
        min(all_Re), max(all_Re));
fprintf('  C_D values are valid for Re > 1e3 and Re < ~3e5 sphere drag crisis)\n\n');

% --- Save results ---
save('analysis_results.mat', 'results', 'groups', 'shapes', 'phys', '-v7.3');
fprintf('Saved analysis_results.mat\n\n');

fprintf('Done.  Run make_figures.m next.\n');


%% Local functions

function style = mechops_style_local(ax)
    style.colors.shape.square   = [0.00 0.45 0.70];
    style.colors.shape.sphere   = [0.85 0.33 0.10];
    style.colors.shape.cylinder = [0.47 0.67 0.19];
    style.colors.shape.bowl     = [0.93 0.69 0.13];
    style.colors.linear         = [0.20 0.40 0.80];
    style.colors.nonlinear      = [0.85 0.20 0.15];
    style.colors.measured       = [0.00 0.00 0.00];

    style.colors.m1 = [0.20 0.40 0.80];   % blue
    style.colors.m2 = [0.50 0.30 0.70];   % purple
    style.colors.m3 = [0.95 0.55 0.10];   % orange
    style.colors.m4 = [0.85 0.20 0.15];   % red

    style.font.axes   = 16;
    style.font.legend = 13;
    style.font.panel  = 14;

    style.line_width = 1.2;

    if nargin >= 1 && ~isempty(ax) && all(isgraphics(ax))
        for k = 1:numel(ax)
            set(ax(k), 'FontSize', style.font.axes, ...
                       'Box', 'off', ...
                       'TickDir', 'out', ...
                       'LineWidth', 1.2);
            grid(ax(k), 'off');
        end
    end
end

% =========================================================================
function m1 = logdec_fit(t, theta, theta0, theta_dot0, max_amp_deg)
% Log-decrement system ID for the small-angle linear model.
% Extracts omega_d from peak spacing and zeta from amplitude decay,
% restricted to peaks where |amplitude| <= max_amp_deg (where the
% small-angle approximation sin(theta) ~ theta is valid). Default 30 deg.
%
% The simulation runs over the full trial using trial-start initial
% conditions, so R^2 against the full measurement reveals where the
% small-angle linear model fails as amplitude grows past the threshold.

    if nargin < 5 || isempty(max_amp_deg); max_amp_deg = 30; end
    max_amp_rad = max_amp_deg * pi/180;

    m1.name = 'M1_logdec';
    fallback_wn = 4.6;

    % Find positive peaks and negative troughs
    [pos_pks, pos_locs] = findpeaks(theta, 'MinPeakProminence', 0.3*pi/180);
    [neg_pks_raw, neg_locs] = findpeaks(-theta, 'MinPeakProminence', 0.3*pi/180);

    % Use whichever set has more peaks (positive peaks preferred)
    if numel(pos_pks) >= numel(neg_pks_raw) && numel(pos_pks) >= 3
        pks = pos_pks;
        locs = pos_locs;
    elseif numel(neg_pks_raw) >= 3
        pks = neg_pks_raw;
        locs = neg_locs;
    else
        m1 = m1_fallback(m1, fallback_wn, t, theta, theta0, theta_dot0, ...
                         max_amp_deg, 0);
        return;
    end

    % Filter: peaks must be in [0.5 deg, max_amp_deg] window
    %   - lower bound: above noise floor
    %   - upper bound: small-angle approximation is valid
    keep = pks > 0.5 * pi/180 & pks <= max_amp_rad;
    pks  = pks(keep);
    locs = locs(keep);

    % Filter: require monotonically decreasing amplitudes (drop late
    % noise peaks that rise above the decaying envelope)
    good = true(size(pks));
    for j = 2:numel(pks)
        if pks(j) > pks(j-1) * 1.15
            good(j) = false;
        end
    end
    pks  = pks(good);
    locs = locs(good);

    % Filter: drop peaks with suspiciously small spacing (< 0.3 s,
    % expected period is ~1.37 s so half-period is ~0.68 s)
    t_pks = t(locs);
    if numel(t_pks) >= 2
        dt_pks = diff(t_pks);
        keep2 = [true; dt_pks > 0.3];
        pks   = pks(keep2);
        locs  = locs(keep2);
        t_pks = t(locs);
    end

    if numel(pks) < 3
        m1 = m1_fallback(m1, fallback_wn, t, theta, theta0, theta_dot0, ...
                         max_amp_deg, numel(pks));
        return;
    end

    n_pks = numel(pks);

    % --- Damped frequency from peak spacing ---
    omega_d = 2*pi * (n_pks - 1) / (t_pks(end) - t_pks(1));

    % Sanity check: omega_d should be near expected ~4.6 rad/s
    if omega_d > 15 || omega_d < 1
        omega_d = 2*pi / median(diff(t_pks));
        if omega_d > 15 || omega_d < 1
            omega_d = fallback_wn;
        end
    end

    % --- Log-decrement: zeta(n) = ln(A1/An) / (2*pi*(n-1)) ---
    % Use first peak as reference
    A1 = pks(1);
    zeta_n = zeros(n_pks-1, 1);
    for n = 2:n_pks
        if pks(n) > 0 && A1 > 0
            zeta_n(n-1) = log(A1 / pks(n)) / (2*pi*(n-1));
        else
            zeta_n(n-1) = NaN;
        end
    end

    % Stable window: peaks where amplitude is 10%–80% of initial
    amp_frac = pks(2:end) / A1;
    stable = amp_frac >= 0.10 & amp_frac <= 0.80 & ~isnan(zeta_n);
    if sum(stable) < 2
        stable = ~isnan(zeta_n);  % fallback: use all valid
    end

    zeta_avg = mean(zeta_n(stable));
    zeta_std = std(zeta_n(stable));

    if ~isfinite(zeta_avg) || zeta_avg <= 0
        zeta_avg = 0.01;
    end

    % --- Recover omega_n and beta ---
    omega_n = omega_d / sqrt(max(1 - zeta_avg^2, 0.01));
    beta    = zeta_avg * omega_n;

    % --- Analytical simulation ---
    A = theta0;
    B = (theta_dot0 + beta * theta0) / omega_d;
    theta_sim = exp(-beta * t) .* (A * cos(omega_d * t) + B * sin(omega_d * t));

    % --- Goodness of fit ---
    resid   = theta_sim - theta;
    SS_res  = sum(resid.^2);
    SS_tot  = sum((theta - mean(theta)).^2);
    R2      = 1 - SS_res / max(SS_tot, eps);
    RMSE_deg = sqrt(mean(resid.^2)) * 180/pi;

    % --- Pack ---
    m1.params.beta    = beta;
    m1.params.omega_n = omega_n;
    m1.params.zeta    = zeta_avg;
    m1.R2        = R2;
    m1.RMSE_deg  = RMSE_deg;
    m1.sim_deg   = theta_sim * 180/pi;
    m1.resid_deg = resid * 180/pi;

    m1.logdec.n_peaks      = n_pks;
    m1.logdec.valid        = true;
    m1.logdec.max_amp_deg  = max_amp_deg;
    m1.logdec.omega_d      = omega_d;
    m1.logdec.zeta_n       = zeta_n;
    m1.logdec.zeta_avg     = zeta_avg;
    m1.logdec.zeta_std     = zeta_std;
    m1.logdec.stable_mask  = stable;
    m1.logdec.peak_amps    = pks;
    m1.logdec.peak_times   = t_pks;
end


% -------------------------------------------------------------------------
function m1 = m1_fallback(m1, fallback_wn, t, theta, theta0, theta_dot0, ...
                          max_amp_deg, n_peaks)
% When too few small-angle peaks are available to do log-decrement,
% still produce a (poor) simulation using the fallback parameters so
% downstream code that consumes m1.sim_deg keeps working. R^2 will
% reflect the bad fit honestly.
    beta_fb = 0.05;
    wn_fb   = fallback_wn;

    A = theta0;
    B = (theta_dot0 + beta_fb * theta0) / wn_fb;
    theta_sim = exp(-beta_fb * t) .* (A * cos(wn_fb * t) + B * sin(wn_fb * t));
    resid = theta_sim - theta;
    SS_res = sum(resid.^2);
    SS_tot = sum((theta - mean(theta)).^2);

    m1.params.beta    = beta_fb;
    m1.params.omega_n = wn_fb;
    m1.params.zeta    = beta_fb / wn_fb;
    m1.R2        = 1 - SS_res / max(SS_tot, eps);
    m1.RMSE_deg  = sqrt(mean(resid.^2)) * 180/pi;
    m1.sim_deg   = theta_sim * 180/pi;
    m1.resid_deg = resid * 180/pi;
    m1.logdec.n_peaks     = n_peaks;
    m1.logdec.valid       = false;
    m1.logdec.max_amp_deg = max_amp_deg;
end

% =========================================================================
function r = fit_ode_model(model_name, seed, lb, ub, t, theta_meas, y0, odeopts)
% Fit one ODE model via lsqnonlin (with fminsearch fallback).

    K_coul = 100;  % tanh sharpness for Coulomb smoothing

    seed = max(min(seed, ub - 1e-6), lb + 1e-6);
    fobj = @(p) sim_residuals(p, model_name, K_coul, t, theta_meas, y0, odeopts);

    try
        opt = optimoptions('lsqnonlin', ...
            'Display', 'off', ...
            'FunctionTolerance', 1e-10, ...
            'StepTolerance',     1e-10, ...
            'MaxIterations',     400, ...
            'MaxFunctionEvaluations', 4000);
        [p_opt, ~, residual, exitflag, ~, ~, J] = ...
            lsqnonlin(fobj, seed, lb, ub, opt);
        converged = exitflag > 0;
    catch
        fminopt = optimset('Display','off','MaxIter',1000,'MaxFunEvals',6000, ...
                           'TolX',1e-9,'TolFun',1e-9);
        p_opt = fminsearch(@(p) sum(sim_residuals( ...
                    max(min(p(:).', ub), lb), model_name, K_coul, t, theta_meas, y0, odeopts).^2), ...
                    seed, fminopt);
        p_opt = max(min(p_opt(:).', ub), lb);
        residual = sim_residuals(p_opt, model_name, K_coul, t, theta_meas, y0, odeopts);
        J = num_jacobian_local(@(p) sim_residuals(p, model_name, K_coul, t, theta_meas, y0, odeopts), p_opt);
        converged = true;
    end

    % --- Jacobian-based SE ---
    n = numel(residual); np = numel(p_opt);
    se = nan(1, np);
    if n > np
        sigma2 = sum(residual.^2) / (n - np);
        try
            JtJ = full(J' * J);
            if rcond(JtJ) < 1e-12
                JtJ = JtJ + 1e-10 * eye(size(JtJ));
            end
            Cov = sigma2 * inv(JtJ); %#ok<MINV>
            se = sqrt(max(diag(Cov), 0))';
        catch
        end
    end

    % --- Simulate and compute stats ---
    theta_sim = simulate_ode_local(p_opt, model_name, K_coul, t, y0, odeopts);
    resid_rad = theta_sim - theta_meas;
    SS_res = sum(resid_rad.^2);
    SS_tot = sum((theta_meas - mean(theta_meas)).^2);
    R2     = 1 - SS_res / max(SS_tot, eps);
    RMSE_deg = sqrt(mean(resid_rad.^2)) * 180/pi;

    r.name      = model_name;
    r.converged = converged;
    r.R2        = R2;
    r.RMSE_deg  = RMSE_deg;
    r.sim_deg   = theta_sim * 180/pi;
    r.resid_deg = resid_rad * 180/pi;

    switch model_name
        case 'm2'
            r.params = struct('beta', p_opt(1), 'omega_n', p_opt(2));
            r.se     = struct('beta', se(1),    'omega_n', se(2));
        case 'm3'
            r.params = struct('beta_p', p_opt(1), 'gamma', p_opt(2), 'omega_n', p_opt(3));
            r.se     = struct('beta_p', se(1),    'gamma', se(2),    'omega_n', se(3));
        case 'm4'
            r.params = struct('beta_p', p_opt(1), 'gamma', p_opt(2), ...
                              'alpha',  p_opt(3), 'omega_n', p_opt(4));
            r.se     = struct('beta_p', se(1),    'gamma', se(2), ...
                              'alpha',  se(3),    'omega_n', se(4));
    end
end

% =========================================================================
function res = sim_residuals(p, model_name, K_coul, t, theta_meas, y0, odeopts)
    theta_sim = simulate_ode_local(p, model_name, K_coul, t, y0, odeopts);
    res = theta_sim - theta_meas;
end

function theta_sim = simulate_ode_local(p, model_name, K_coul, t, y0, odeopts)
    switch model_name
        case 'm2'
            b = p(1); wn = p(2);
            f = @(~, yy) [yy(2); -2*b*yy(2) - wn^2 * sin(yy(1))];
        case 'm3'
            bp = p(1); g = p(2); wn = p(3);
            f = @(~, yy) [yy(2); -2*bp*yy(2) - g*tanh(K_coul*yy(2)) - wn^2*sin(yy(1))];
        case 'm4'
            bp = p(1); g = p(2); a = p(3); wn = p(4);
            f = @(~, yy) [yy(2); -2*bp*yy(2) - g*tanh(K_coul*yy(2)) ...
                           - a*yy(2)*abs(yy(2)) - wn^2*sin(yy(1))];
        otherwise
            error('Unknown model: %s', model_name);
    end
    [~, Y] = ode45(f, t, y0, odeopts);
    theta_sim = Y(:,1);
end

% =========================================================================
function osc = oscillation_periods(t, theta)
% Extract per-oscillation period and amplitude from all positive-slope
% zero crossings, with linear interpolation.

    osc.T_cycle     = [];
    osc.amp_deg     = [];
    osc.t_cross     = [];
    osc.cycle_num   = [];

    % Remove DC offset (signal should settle to zero, use last 50 samples)
    n_tail = min(numel(theta)-1, 50);
    dc = mean(theta(end-n_tail+1:end));
    y = theta - dc;

    % Smooth lightly to suppress encoder quantization jitter
    dt = median(diff(t));
    if dt > 0
        half_win = max(1, floor(0.02 / dt));  % 20 ms half-window
        y_sm = movmean(y, [half_win half_win]);
    else
        y_sm = y;
    end

    % Find positive-slope zero crossings
    idx = find(y_sm(1:end-1) < 0 & y_sm(2:end) >= 0);
    if numel(idx) < 2; return; end

    % Linear interpolation for precise crossing times
    t_zc = t(idx) + (0 - y_sm(idx)) ./ (y_sm(idx+1) - y_sm(idx)) .* (t(idx+1) - t(idx));

    % Per-oscillation period and amplitude
    n_osc = numel(t_zc) - 1;
    T_cyc = diff(t_zc);
    amp   = zeros(n_osc, 1);

    for k = 1:n_osc
        % Peak amplitude between consecutive zero crossings = max |theta|
        i1 = idx(k);
        i2 = min(idx(k+1), numel(theta));
        amp(k) = max(abs(theta(i1:i2)));
    end

    osc.T_cycle   = T_cyc;
    osc.amp_deg   = amp * 180/pi;
    osc.t_cross   = t_zc;
    osc.cycle_num = (1:n_osc)';
end

% =========================================================================
function T = fulcher_davis_period(omega_n, theta0_rad)
    T0 = 2*pi ./ omega_n;
    x  = theta0_rad.^2;
    T  = T0 .* (1 + x/16 + 11*x.^2/3072 + 173*x.^3/737280);
end

% =========================================================================
function alpha_seed = seed_alpha_hilbert(t, theta_rad, omega)
% Hilbert-envelope seed for alpha (from old fit_models.m).
    alpha_seed = NaN;
    try
        y = theta_rad - mean(theta_rad(end-min(50, numel(theta_rad)-1):end));
        env = abs(hilbert(y));
        startIdx = max(1, round(0.2 / median(diff(t))));
        stopIdx  = find(env(startIdx:end) < 1*pi/180, 1, 'first');
        if isempty(stopIdx); stopIdx = numel(env); else; stopIdx = stopIdx + startIdx - 1; end
        if stopIdx - startIdx < 20; return; end
        ti = t(startIdx:stopIdx);
        Ai = max(env(startIdx:stopIdx), eps);
        p = polyfit(ti, 1./Ai, 1);
        alpha_seed = max(0, p(1)) * 3*pi / (4 * max(omega, eps));
    catch
    end
end

% =========================================================================
function J = num_jacobian_local(fun, p)
    eps_f = max(1e-6 * max(abs(p), 1), 1e-9);
    f0 = fun(p);
    J = zeros(numel(f0), numel(p));
    for i = 1:numel(p)
        pp = p; pp(i) = pp(i) + eps_f(i);
        J(:,i) = (fun(pp) - f0) / eps_f(i);
    end
end

% =========================================================================
function groups = aggregate_groups(results)
% Aggregate per (shape, nominal_angle) group.
    groups = [];
    if isempty(results); return; end

    keys = strings(numel(results), 1);
    for i = 1:numel(results)
        keys(i) = sprintf('%s_%d', results(i).shape, round(results(i).nominal_angle_deg));
    end

    for k = unique(keys).'
        sel = results(keys == k);
        n = numel(sel);

        g.shape             = sel(1).shape;
        g.nominal_angle_deg = sel(1).nominal_angle_deg;
        g.n_trials          = n;
        g.theta0_mean_deg   = mean(arrayfun(@(s) s.theta0_abs_deg, sel));
        g.theta0_std_deg    = std( arrayfun(@(s) s.theta0_abs_deg, sel));

        % --- M1 (log-decrement) ---
        g.m1.beta_mean    = mean(arrayfun(@(s) s.m1.params.beta,    sel));
        g.m1.beta_std     = std( arrayfun(@(s) s.m1.params.beta,    sel));
        g.m1.omega_n_mean = mean(arrayfun(@(s) s.m1.params.omega_n, sel));
        g.m1.omega_n_std  = std( arrayfun(@(s) s.m1.params.omega_n, sel));
        g.m1.zeta_mean    = mean(arrayfun(@(s) s.m1.params.zeta,    sel));
        g.m1.zeta_std     = std( arrayfun(@(s) s.m1.params.zeta,    sel));
        g.m1.R2_mean      = mean(arrayfun(@(s) s.m1.R2,      sel), 'omitnan');
        g.m1.RMSE_mean    = mean(arrayfun(@(s) s.m1.RMSE_deg, sel), 'omitnan');

        % --- M2, M3, M4 ---
        for mn = {'m2','m3','m4'}
            mname = mn{1};
            fits = arrayfun(@(s) s.(mname), sel);
            g.(mname).R2_mean   = mean([fits.R2],       'omitnan');
            g.(mname).RMSE_mean = mean([fits.RMSE_deg], 'omitnan');
            g.(mname).RMSE_std  = std( [fits.RMSE_deg], 'omitnan');

            pnames = fieldnames(fits(1).params);
            for p = 1:numel(pnames)
                vals = arrayfun(@(f) f.params.(pnames{p}), fits);
                g.(mname).([pnames{p} '_mean']) = mean(vals, 'omitnan');
                g.(mname).([pnames{p} '_std'])  = std( vals, 'omitnan');
            end
        end

        if isempty(groups); groups = g; else; groups(end+1) = g; end %#ok<AGROW>
    end
end

% =========================================================================
function shapes = aggregate_shapes(results, groups)
% Aggregate per shape (across all angles).
    shapes = [];
    if isempty(results); return; end

    shape_names = unique({results.shape});
    for i = 1:numel(shape_names)
        sn = shape_names{i};
        sel_t = results(strcmp({results.shape}, sn));
        sel_g = groups(strcmp({groups.shape}, sn));

        s.shape    = sn;
        s.n_trials = numel(sel_t);
        s.n_groups = numel(sel_g);
        s.angles   = sort([sel_g.nominal_angle_deg]);

        % --- M1 ---
        vals_b  = arrayfun(@(t) t.m1.params.beta,    sel_t);
        vals_wn = arrayfun(@(t) t.m1.params.omega_n, sel_t);
        vals_z  = arrayfun(@(t) t.m1.params.zeta,    sel_t);
        s.m1.beta_mean    = mean(vals_b,  'omitnan');
        s.m1.beta_std     = std( vals_b,  'omitnan');
        s.m1.omega_n_mean = mean(vals_wn, 'omitnan');
        s.m1.omega_n_std  = std( vals_wn, 'omitnan');
        s.m1.zeta_mean    = mean(vals_z,  'omitnan');
        s.m1.zeta_std     = std( vals_z,  'omitnan');
        s.m1.R2_mean      = mean(arrayfun(@(t) t.m1.R2, sel_t), 'omitnan');

        % --- M2, M3, M4 ---
        for mn = {'m2','m3','m4'}
            mname = mn{1};
            fits = arrayfun(@(t) t.(mname), sel_t);
            s.(mname).R2_mean   = mean([fits.R2],       'omitnan');
            s.(mname).RMSE_mean = mean([fits.RMSE_deg], 'omitnan');
            pnames = fieldnames(fits(1).params);
            for p = 1:numel(pnames)
                vals = arrayfun(@(f) f.params.(pnames{p}), fits);
                s.(mname).([pnames{p} '_mean']) = mean(vals, 'omitnan');
                s.(mname).([pnames{p} '_std'])  = std( vals, 'omitnan');
                s.(mname).([pnames{p} '_sem'])  = std( vals, 'omitnan') / sqrt(numel(vals));
            end
        end

        if isempty(shapes); shapes = s; else; shapes(end+1) = s; end %#ok<AGROW>
    end
end
