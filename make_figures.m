%% make_figures.m
% Generates fig01-fig07 in figures/ from analysis_results.mat.
% Each graph section is independent and can be commented out.

clear; close all;

%% Load
fprintf('Loading analysis_results.mat...\n');
S = load('analysis_results.mat');
results = S.results;
groups  = S.groups;   %#ok<NASGU>
shapes  = S.shapes;
phys    = S.phys;
fprintf('  %d trials loaded.\n\n', numel(results));

%% Setup
fig_dir = 'figures';
if ~exist(fig_dir, 'dir'); mkdir(fig_dir); end

style = mechops_style_local();

%% ===== Graph 1: Period vs Angle =====
fprintf('Generating Graph 1: Period vs Angle...\n');
make_graph1(results, shapes, style, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 2: Period Error by Model =====
fprintf('Generating Graph 2: Period Error by Model...\n');
make_graph2(results, style, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 3: Representative Trace Fit =====
fprintf('Generating Graph 3: Representative Trace Fit...\n');
make_graph3(results, style, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 3b: Residual envelopes on shared time axis =====
fprintf('Generating Graph 3b: Residual envelopes...\n');
make_graph3b(results, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 3c: Representative traces across amplitudes =====
fprintf('Generating Graph 3c: Representative traces at 10/20/40/60 deg...\n');
make_graph3c(results, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 4: Drag Coefficient Extraction =====
fprintf('Generating Graph 4: Drag Coefficient Extraction...\n');
make_graph4(results, phys, style, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 5b: Model R^2 vs amplitude =====
fprintf('Generating Graph 5b: Model R^2 vs amplitude...\n');
make_graph5b(results, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 5c: Envelope decay (semilog) at 60 deg =====
fprintf('Generating Graph 5c: Envelope decay at 60 deg...\n');
make_graph5c(results, style, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 5d: Coulomb friction consistency across shapes =====
fprintf('Generating Graph 5d: Coulomb gamma consistency...\n');
make_graph5d(results, style, fig_dir, phys);
fprintf('  Done.\n\n');

%% ===== Graph 5e: Combined envelope decay comparison =====
fprintf('Generating Graph 5e: Combined envelope comparison...\n');
make_graph5e(results, style, fig_dir);
fprintf('  Done.\n\n');

%% ===== Graph 7: Damping mechanism energy budget =====
fprintf('Generating Graph 7: Damping mechanism energy budget...\n');
make_graph7(results, shapes, fig_dir);
fprintf('  Done.\n\n');

fprintf('All figures saved to %s/\n', fig_dir);


%% Local functions
function make_graph1(results, shapes, style, fig_dir)
% Two-panel figure:
%   (a) Mean first-cycle period vs nominal initial amplitude (per shape)
%       overlaid with Fulcher-Davis nonlinear period series and small-angle T0.
%   (b) Per-oscillation period evolution within a representative 60-deg
%       trial for each shape, overlaid with Fulcher-Davis prediction.

    shape_names = {'square', 'sphere', 'cylinder', 'bowl'};
    marker_map  = struct('square','s', 'sphere','o', 'cylinder','^', 'bowl','d');
    % Horizontal jitter to prevent error-bar overlap at the same nominal angle:
    jitter_map  = struct('square',-0.75, 'sphere',-0.25, 'cylinder',0.25, 'bowl',0.75);

    % --- Aggregate first-cycle period per (shape, nominal_angle) ---
    all_angles = unique([results.nominal_angle_deg]);
    pstats = struct();
    for s = 1:numel(shape_names)
        sh = shape_names{s};
        pstats.(sh).angle  = [];
        pstats.(sh).T_mean = [];
        pstats.(sh).T_std  = [];
        for a = 1:numel(all_angles)
            ang  = all_angles(a);
            mask = strcmp({results.shape}, sh) & ([results.nominal_angle_deg] == ang);
            sel  = results(mask);
            if isempty(sel); continue; end

            T_first = NaN(1, numel(sel));
            for k = 1:numel(sel)
                if ~isempty(sel(k).osc.T_cycle)
                    T_first(k) = sel(k).osc.T_cycle(1);
                end
            end
            T_first = T_first(isfinite(T_first));
            if isempty(T_first); continue; end

            pstats.(sh).angle(end+1)  = ang;
            pstats.(sh).T_mean(end+1) = mean(T_first);
            pstats.(sh).T_std(end+1)  = std(T_first);
        end
    end

    % --- Reference: cross-shape mean omega_n from M4 ---
    omega_n_vals = NaN(1, numel(shape_names));
    for s = 1:numel(shape_names)
        idx = find(strcmp({shapes.shape}, shape_names{s}), 1);
        if ~isempty(idx)
            omega_n_vals(s) = shapes(idx).m4.omega_n_mean;
        end
    end
    omega_n_avg = mean(omega_n_vals, 'omitnan');
    T0 = 2*pi / omega_n_avg;

    % --- Fulcher-Davis curve ---
    th0_curve = linspace(0, 65, 400) * pi/180;
    T_FD = T0 * (1 + th0_curve.^2/16 + 11*th0_curve.^4/3072 + 173*th0_curve.^6/737280);

    % --- Build figure ---
    fig = figure('Position', [100 100 1500 620], 'Color', 'w');

    % ---------- Panel (a) ----------
    ax1 = subplot(1, 2, 1);
    hold(ax1, 'on');

    h_a = gobjects(0);
    lab_a = {};

    % T0 reference line first (so it's behind data)
    h_T0 = yline(ax1, T0, 'Color',[0.4 0.4 0.4], 'LineStyle','--', 'LineWidth',1.2);

    % Fulcher-Davis curve
    h_FD = plot(ax1, th0_curve*180/pi, T_FD, 'k-', 'LineWidth', 2.0);

    h_a(end+1) = h_FD;     lab_a{end+1} = 'Fulcher-Davis series';
    h_a(end+1) = h_T0;     lab_a{end+1} = sprintf('Small-angle T_0 = %.3f s', T0);

    % Data per shape
    for s = 1:numel(shape_names)
        sh = shape_names{s};
        if isempty(pstats.(sh).angle); continue; end
        x = pstats.(sh).angle + jitter_map.(sh);
        y = pstats.(sh).T_mean;
        e = pstats.(sh).T_std;
        h = errorbar(ax1, x, y, e, ...
            'Marker',          marker_map.(sh), ...
            'MarkerSize',      8, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', 'k', ...
            'Color',           style.colors.(sh), ...
            'LineStyle',       'none', ...
            'LineWidth',       1.3, ...
            'CapSize',         4);
        h_a(end+1) = h;     lab_a{end+1} = sh; %#ok<AGROW>
    end

    xlabel(ax1, 'Initial amplitude  \theta_0  [deg]', 'FontSize', 15);
    ylabel(ax1, 'Measured period  \itT\rm  [s]',      'FontSize', 15);
    title(ax1,  '(a)', 'FontSize', 14, 'FontWeight', 'normal');
    apply_style(ax1);
    xlim(ax1, [0 65]);
    legend(ax1, h_a, lab_a, 'Location', 'northwest', 'FontSize', 12, ...
           'EdgeColor', [0.7 0.7 0.7]);

    % ---------- Panel (b) ----------
    ax2 = subplot(1, 2, 2);
    hold(ax2, 'on');

    h_b = gobjects(0);
    lab_b = {};

    h_FD2 = plot(ax2, th0_curve*180/pi, T_FD, 'k-', 'LineWidth', 2.0);
    h_T02 = yline(ax2, T0, 'Color',[0.4 0.4 0.4], 'LineStyle','--', 'LineWidth',1.2);

    h_b(end+1) = h_FD2;    lab_b{end+1} = 'Fulcher-Davis series';
    h_b(end+1) = h_T02;    lab_b{end+1} = sprintf('Small-angle T_0 = %.3f s', T0);

    % Filtering rationale for Panel (b):
    %   1) Below ~8 deg, encoder noise creates spurious zero crossings.
    %   2) FD theory has T >= T0 always, so any T < 0.98*T0_shape is a
    %      measurement artifact (e.g., split crossing, DC offset drift).
    amp_min_deg = 8.0;

    for s = 1:numel(shape_names)
        sh = shape_names{s};
        mask = strcmp({results.shape}, sh) & ([results.nominal_angle_deg] == 60);
        sel = results(mask);
        if isempty(sel); continue; end

        % Shape-specific T0 (since omega_n varies ~1% between shapes)
        idx_sh = find(strcmp({shapes.shape}, sh), 1);
        T0_sh  = 2*pi / shapes(idx_sh).m4.omega_n_mean;

        r = sel(1);  % first 60-deg trial of this shape
        amp = r.osc.amp_deg(:);
        T   = r.osc.T_cycle(:);
        if isempty(amp); continue; end

        % Apply both filters
        keep = (amp >= amp_min_deg) & (T >= 0.98 * T0_sh);
        amp  = amp(keep);
        T    = T(keep);
        if isempty(amp); continue; end

        % Sort by amplitude (descending = time-forward) so connecting line
        % traces the trial's evolution from high to low amplitude.
        [amp_sorted, ord] = sort(amp, 'descend');
        T_sorted = T(ord);

        h = plot(ax2, amp_sorted, T_sorted, ...
            'Marker',          marker_map.(sh), ...
            'MarkerSize',      6.5, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', 'k', ...
            'LineStyle',       '-', ...
            'LineWidth',       1.0, ...
            'Color',           style.colors.(sh));
        h_b(end+1) = h;     lab_b{end+1} = sprintf('%s (60° trial)', sh); %#ok<AGROW>
    end

    xlabel(ax2, 'Instantaneous amplitude  [deg]', 'FontSize', 15);
    ylabel(ax2, 'Measured period  \itT\rm  [s]',  'FontSize', 15);
    title(ax2,  '(b)', 'FontSize', 14, 'FontWeight', 'normal');
    apply_style(ax2);
    xlim(ax2, [0 65]);
    legend(ax2, h_b, lab_b, 'Location', 'northwest', 'FontSize', 12, ...
           'EdgeColor', [0.7 0.7 0.7]);

    % --- Match y-limits across panels for direct visual comparison ---
    yl1 = ylim(ax1);
    yl2 = ylim(ax2);
    yl  = [min(yl1(1), yl2(1)), max(yl1(2), yl2(2))];
    ylim(ax1, yl);
    ylim(ax2, yl);

    % --- Save ---
    out_path = fullfile(fig_dir, 'fig01_period_vs_angle.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);

    % Console summary for review
    fprintf('  T0 (small-angle)        = %.4f s  (omega_n = %.3f rad/s)\n', T0, omega_n_avg);
    fprintf('  Predicted T at 60 deg   = %.4f s  (FD: +%.2f%%)\n', ...
            T_FD(end), 100*(T_FD(end)-T0)/T0);
    fprintf('  Per-shape first-cycle T at nominal 60 deg:\n');
    for s = 1:numel(shape_names)
        sh = shape_names{s};
        idx = find(pstats.(sh).angle == 60, 1);
        if isempty(idx); continue; end
        fprintf('    %-8s  T = %.4f s (std %.4f, n trials per group)\n', ...
                sh, pstats.(sh).T_mean(idx), pstats.(sh).T_std(idx));
    end
end


function make_graph2(results, style, fig_dir)
% 2x2 subplot: per-cycle period error vs amplitude for each of M1-M4.
% Error = (T_sim - T_meas) / T_meas * 100.
% Aggregated across trials within shape via 5-deg amplitude bins.
% (xlabel reads "Initial amplitude" per user preference.)

    shape_names = {'square', 'sphere', 'cylinder', 'bowl'};
    model_names = {'m1', 'm2', 'm3', 'm4'};
    marker_map  = struct('square','s', 'sphere','o', 'cylinder','^', 'bowl','d');

    n_shapes = numel(shape_names);
    n_models = numel(model_names);

    % Amplitude bin edges (5-deg bins from 5 to 65)
    amp_edges   = 5:5:65;
    amp_centers = 0.5*(amp_edges(1:end-1) + amp_edges(2:end));
    n_bins      = numel(amp_centers);

    % Storage: errors{model, shape, bin} = vector of % errors across trials/cycles
    errors = cell(n_models, n_shapes, n_bins);

    % --- Loop trials, models, oscillations ---
    for k = 1:numel(results)
        r = results(k);
        if isempty(r.osc.T_cycle); continue; end

        sh_idx = find(strcmp(shape_names, r.shape), 1);
        if isempty(sh_idx); continue; end

        amp_meas = r.osc.amp_deg(:);
        T_meas   = r.osc.T_cycle(:);

        for m = 1:n_models
            fit = r.(model_names{m});
            if ~isstruct(fit) || ~isfield(fit, 'sim_deg'); continue; end
            sim = fit.sim_deg;
            if ~isnumeric(sim) || (isscalar(sim) && isnan(sim)); continue; end
            if numel(sim) ~= numel(r.t); continue; end

            % Per-oscillation period from simulated trajectory
            osc_sim = oscillation_periods_local(r.t, sim(:) * pi/180);
            if isempty(osc_sim.T_cycle); continue; end
            T_sim = osc_sim.T_cycle(:);

            % Match cycles by index (use whichever is shorter)
            n_match = min(numel(T_meas), numel(T_sim));
            for j = 1:n_match
                if amp_meas(j) < 5; continue; end
                if T_meas(j) <= 0 || T_sim(j) <= 0; continue; end
                err_pct = (T_sim(j) - T_meas(j)) / T_meas(j) * 100;

                % Place into bin
                bin_idx = find(amp_meas(j) >= amp_edges(1:end-1) & ...
                               amp_meas(j) <  amp_edges(2:end), 1);
                if isempty(bin_idx); continue; end

                errors{m, sh_idx, bin_idx}(end+1, 1) = err_pct;
            end
        end
    end

    % Reduce: mean per (model, shape, bin); error bars omitted
    mean_err = NaN(n_models, n_shapes, n_bins);
    for m = 1:n_models
        for s = 1:n_shapes
            for b = 1:n_bins
                v = errors{m, s, b};
                if isempty(v); continue; end
                mean_err(m, s, b) = mean(v);
            end
        end
    end

    % --- Plot ---
    % Wider figure to leave room for a single side legend on the right.
    fig = figure('Position', [80 60 1700 1100], 'Color', 'w');

    h_legend = gobjects(0); lab_legend = {};

    for m = 1:n_models
        ax = subplot(2, 2, m);
        hold(ax, 'on');

        % Reference line at zero
        yline(ax, 0, 'k-', 'LineWidth', 0.9);

        % +/- 1 deg threshold lines (the small-angle-approx breakdown
        % criterion used in our fit).  Only meaningful on M2-M4 panels
        % where the tight range makes them visible; we draw on all panels
        % for consistency.
        yline(ax, +1, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.0);
        yline(ax, -1, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.0);

        for s = 1:n_shapes
            sh = shape_names{s};
            y = squeeze(mean_err(m, s, :));
            valid = isfinite(y);
            if ~any(valid); continue; end
            line_h = plot(ax, amp_centers(valid), y(valid), ...
                'Marker',          marker_map.(sh), ...
                'MarkerSize',      7, ...
                'MarkerFaceColor', style.colors.(sh), ...
                'MarkerEdgeColor', 'k', ...
                'Color',           style.colors.(sh), ...
                'LineStyle',       '-', ...
                'LineWidth',       1.4);
            % Build legend handle list once (from M1 panel)
            if m == 1
                h_legend(end+1)   = line_h;       %#ok<AGROW>
                lab_legend{end+1} = sh;           %#ok<AGROW>
            end
        end

        xlabel(ax, 'Initial amplitude  \theta_{0}  [deg]', 'FontSize', 14);
        ylabel(ax, 'Period error  [%]',                    'FontSize', 14);
        title(ax, sprintf('(%s)', char('a'+m-1)), ...
              'FontSize', 13, 'FontWeight', 'normal');
        apply_style(ax);
        xlim(ax, [0 65]);

        % y-limits per user spec: (a) wide for M1; (b/c/d) tight
        if m == 1
            ylim(ax, [-6 2]);
            % Annotate where M1 breaks the +/- 1% threshold (small-angle
            % validity boundary).
            err_avg = squeeze(mean(mean_err(1, :, :), 2, 'omitnan'));
            cross_idx = find(abs(err_avg) > 1, 1, 'first');
            if ~isempty(cross_idx) && cross_idx > 1
                a0 = amp_centers(cross_idx-1); a1 = amp_centers(cross_idx);
                e0 = err_avg(cross_idx-1);     e1 = err_avg(cross_idx);
                if e1 < -1 && e0 > -1
                    a_break = a0 + (a1-a0)*(-1 - e0)/(e1 - e0);
                else
                    a_break = a1;
                end
                xline(ax, a_break, '--', 'Color', [0.85 0.20 0.15], ...
                      'LineWidth', 1.2, 'HandleVisibility', 'off');
                text(ax, a_break + 1, -5.4, ...
                     sprintf('M1 exceeds \\pm1%% at  %.1f°', a_break), ...
                     'Color', [0.85 0.20 0.15], 'FontSize', 10, ...
                     'FontAngle', 'italic');
            end
        else
            ylim(ax, [-0.5 0.5]);
        end
    end

    % --- Single side legend (figure-level, right of the 2x2 grid) ---
    % Place it as an annotation-axes with normalized figure coordinates.
    leg_ax = axes(fig, 'Position', [0.88 0.40 0.10 0.20], 'Visible', 'off');
    hold(leg_ax, 'on');
    h_leg_proxy = gobjects(0);
    for s = 1:n_shapes
        sh = shape_names{s};
        h_leg_proxy(end+1) = plot(leg_ax, NaN, NaN, ...
            'Marker',          marker_map.(sh), ...
            'MarkerSize',      8, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', 'k', ...
            'Color',           style.colors.(sh), ...
            'LineStyle',       '-', ...
            'LineWidth',       1.4);                                     %#ok<AGROW>
    end
    legend(leg_ax, h_leg_proxy, shape_names, 'Location', 'east', ...
           'FontSize', 12, 'EdgeColor', [0.7 0.7 0.7], 'Box', 'on');

    % Tighten subplot positions to leave room for the side legend
    for m = 1:n_models
        ax_m = subplot(2, 2, m);
        pos = get(ax_m, 'Position');
        pos(3) = pos(3) * 0.92;   % shrink width 8% to make room
        set(ax_m, 'Position', pos);
    end

    out_path = fullfile(fig_dir, 'fig02_period_error.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);

    % Console summary: max |error| per model (across shapes/bins) at high amp
    fprintf('  Max |period error| at amp >= 50 deg (across shapes):\n');
    hi_bins = amp_centers >= 50;
    for m = 1:n_models
        block = mean_err(m, :, hi_bins);
        block = block(:);
        block = block(isfinite(block));
        if isempty(block); continue; end
        fprintf('    %s : max |err| = %5.2f%%, mean = %+5.2f%%\n', ...
                upper(model_names{m}), max(abs(block)), mean(block));
    end
end


function make_graph3(results, style, fig_dir) %#ok<INUSD>
% Representative trace fit, split into THREE separate two-panel figures
% (one per zoom region) so each can sit on its own slide.  In every
% figure: panel (a) is the full trace with one region highlighted; panel
% (b) is the zoomed-in view of that region.
%   fig03a: early window  (large amplitude, ~initial)
%   fig03b: middle window (M1 maximally out of phase)
%   fig03c: late window   (small amplitude, friction regime)

    mask = strcmp({results.shape}, 'cylinder') & ([results.nominal_angle_deg] == 60);
    sel = results(mask);
    if isempty(sel)
        warning('Graph 3: no cylinder 60-deg trial found, skipping.');
        return;
    end
    r = sel(1);

    t = r.t(:);
    theta_meas = r.theta(:) * 180/pi;
    t_end = t(end);

    model_names  = {'m1', 'm2', 'm3', 'm4'};
    model_labels = {'M1', 'M2', 'M3', 'M4'};
    model_color  = {[0.10 0.30 0.65], ...   % M1 blue
                    [0.85 0.40 0.10], ...   % M2 orange
                    [0.20 0.55 0.30], ...   % M3 green
                    [0.75 0.05 0.10]};      % M4 red
    model_lstyle = {'--', '-.', ':',  '-'};
    model_lwidth_full = [ 1.3, 1.4, 1.7, 1.4 ];
    model_lwidth_zoom = [ 1.6, 1.6, 1.9, 1.6 ];

    win_early  = [1.0, 4.0];
    win_middle = [10.0, 13.0];
    win_late   = [min(25.0, t_end-3.0), min(28.0, t_end)];

    out_a = fullfile(fig_dir, 'fig03_trace_early.png');
    out_b = fullfile(fig_dir, 'fig03_trace_middle.png');
    out_c = fullfile(fig_dir, 'fig03_trace_late.png');

    make_one_trace_figure(t, theta_meas, r, t_end, win_early,  model_names, ...
        model_labels, model_color, model_lstyle, model_lwidth_full, ...
        model_lwidth_zoom, out_a);
    make_one_trace_figure(t, theta_meas, r, t_end, win_middle, model_names, ...
        model_labels, model_color, model_lstyle, model_lwidth_full, ...
        model_lwidth_zoom, out_b);
    make_one_trace_figure(t, theta_meas, r, t_end, win_late,   model_names, ...
        model_labels, model_color, model_lstyle, model_lwidth_full, ...
        model_lwidth_zoom, out_c);

    fprintf('  Saved %s\n', out_a);
    fprintf('  Saved %s\n', out_b);
    fprintf('  Saved %s\n', out_c);
    fprintf('  Trial: %s  (theta_0 = %.2f deg, T = %.1f s)\n', ...
            r.filename, r.theta0_deg, t_end);
    fprintf('  R^2 values:  M1 = %.4f, M2 = %.4f, M3 = %.4f, M4 = %.4f\n', ...
            r.m1.R2, r.m2.R2, r.m3.R2, r.m4.R2);
end

% --- Local helper: build one fig with full trace + one zoom panel ---
function make_one_trace_figure(t, theta_meas, r, t_end, zoom_win, ...
        model_names, model_labels, model_color, model_lstyle, ...
        model_lwidth_full, model_lwidth_zoom, out_path)

    % Wide figure; reserve ~14% on the right for a single side legend.
    fig = figure('Position', [60 80 1700 600], 'Color', 'w');

    % ---------- Panel (a): full time-domain overlay ----------
    ax1 = subplot(1, 2, 1);
    hold(ax1, 'on');

    h_legend = gobjects(0); lab_legend = {};

    h_meas = plot(ax1, t, theta_meas, 'k-', 'LineWidth', 2.0);
    h_legend(end+1) = h_meas;       lab_legend{end+1} = 'Measured';

    for m = 1:numel(model_names)
        sim = r.(model_names{m}).sim_deg;
        if ~isnumeric(sim) || (isscalar(sim) && isnan(sim)); continue; end
        h_m = plot(ax1, t, sim(:), ...
            'Color',     model_color{m}, ...
            'LineStyle', model_lstyle{m}, ...
            'LineWidth', model_lwidth_full(m));
        h_legend(end+1) = h_m;                                                     %#ok<AGROW>
        lab_legend{end+1} = sprintf('%s  (R^2 = %.4f)', ...
            model_labels{m}, r.(model_names{m}).R2);                              %#ok<AGROW>
    end

    % Shade ONLY the relevant zoom window
    yl = ylim(ax1);
    add_zoom_shade(ax1, zoom_win, yl, [0.85 0.85 0.85]);

    xlabel(ax1, 'Time  \itt\rm  [s]',                  'FontSize', 14);
    ylabel(ax1, 'Angular position  \theta  [deg]',     'FontSize', 14);
    title(ax1,  '(a)', 'FontSize', 13, 'FontWeight', 'normal');
    apply_style(ax1);
    xlim(ax1, [0 t_end]);

    % ---------- Panel (b): zoomed view of the highlighted window ----------
    ax2 = subplot(1, 2, 2);
    plot_zoom(ax2, '(b)', t, theta_meas, r, model_names, ...
              model_color, model_lstyle, model_lwidth_zoom, zoom_win);

    % Tighten subplot widths to make room for the side legend
    for ax = [ax1, ax2]
        pos = get(ax, 'Position');
        pos(3) = pos(3) * 0.92;
        set(ax, 'Position', pos);
    end

    % ---------- Side legend (figure-level, right margin) ----------
    leg_ax = axes(fig, 'Position', [0.86 0.30 0.13 0.40], 'Visible', 'off');
    hold(leg_ax, 'on');
    h_proxy = gobjects(0);
    for k = 1:numel(h_legend)
        col = get(h_legend(k), 'Color');
        ls  = get(h_legend(k), 'LineStyle');
        lw  = get(h_legend(k), 'LineWidth');
        h_proxy(end+1) = plot(leg_ax, NaN, NaN, ...
            'Color', col, 'LineStyle', ls, 'LineWidth', lw);                       %#ok<AGROW>
    end
    legend(leg_ax, h_proxy, lab_legend, 'Location', 'east', ...
           'FontSize', 11, 'EdgeColor', [0.7 0.7 0.7], 'Box', 'on');

    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    close(fig);
end

% ---- Local helper: shaded vertical band marking a zoom window ----
function add_zoom_shade(ax, win, yl, col)
    patch(ax, [win(1) win(2) win(2) win(1)], [yl(1) yl(1) yl(2) yl(2)], col, ...
        'FaceAlpha', 0.35, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    % Send patch to the back so it doesn't cover the data
    chs = get(ax, 'Children');
    set(ax, 'Children', [chs(2:end); chs(1)]);
end

% ---- Local helper: plot a zoom window with all 5 traces ----
function plot_zoom(ax, panel_label, t, theta_meas, r, model_names, ...
                   model_color, model_lstyle, model_lwidth, win)
    hold(ax, 'on');

    plot(ax, t, theta_meas, 'k-', 'LineWidth', 2.0);
    for m = 1:numel(model_names)
        sim = r.(model_names{m}).sim_deg;
        if ~isnumeric(sim) || (isscalar(sim) && isnan(sim)); continue; end
        plot(ax, t, sim(:), ...
            'Color',     model_color{m}, ...
            'LineStyle', model_lstyle{m}, ...
            'LineWidth', model_lwidth(m));
    end

    xlabel(ax, 'Time  \itt\rm  [s]',                'FontSize', 14);
    ylabel(ax, 'Angular position  \theta  [deg]',   'FontSize', 14);
    title(ax,  panel_label, 'FontSize', 13, 'FontWeight', 'normal');
    apply_style(ax);
    xlim(ax, win);

    % Auto-tighten y-axis to local data range with a small margin
    in_win = (t >= win(1) & t <= win(2));
    if any(in_win)
        y_local = [theta_meas(in_win)];
        for m = 1:numel(model_names)
            sim = r.(model_names{m}).sim_deg;
            if isnumeric(sim) && ~(isscalar(sim) && isnan(sim))
                y_local = [y_local; sim(in_win)]; %#ok<AGROW>
            end
        end
        ymin = min(y_local); ymax = max(y_local);
        pad  = max(0.5, 0.08 * (ymax - ymin));
        ylim(ax, [ymin - pad, ymax + pad]);
    end
end


function make_graph3b(results, fig_dir)
% Single-panel dual-axis residual envelope:
%   left axis  : M1 envelope (large amplitude, ~tens of degrees)
%   right axis : M2/M3/M4 envelopes (small amplitude, ~tenths of a degree)
% Same trial as Graph 3 (cylinder @ 60 deg).

    mask = strcmp({results.shape}, 'cylinder') & ([results.nominal_angle_deg] == 60);
    sel = results(mask);
    if isempty(sel)
        warning('Graph 3b: no cylinder 60-deg trial, skipping.'); return;
    end
    r = sel(1);
    t = r.t(:);
    theta_meas = r.theta(:) * 180/pi;
    dt = median(diff(t));
    win = max(1, round(0.10/dt));   % 100 ms moving-average smooth on envelope

    model_names  = {'m1', 'm2', 'm3', 'm4'};
    model_color  = {[0.10 0.30 0.65], [0.85 0.40 0.10], ...
                    [0.20 0.55 0.30], [0.75 0.05 0.10]};
    model_lstyle = {'--', '-.', ':', '-'};
    model_lwidth = [ 1.6, 1.6, 2.1, 1.6];

    % Compute Hilbert-envelope of (sim - meas) for each model
    envs = cell(1, 4);
    for m = 1:4
        sim = r.(model_names{m}).sim_deg;
        if ~isnumeric(sim) || (isscalar(sim) && isnan(sim)); continue; end
        resid = sim(:) - theta_meas;
        envs{m} = movmean(abs(hilbert(resid)), [win win]);
    end

    fig = figure('Position', [80 80 1500 700], 'Color', 'w');
    ax  = axes(fig); %#ok<LAXES>

    % --- Left axis: M1 ---
    yyaxis(ax, 'left');
    h_m1 = plot(ax, t, envs{1}, ...
        'Color', model_color{1}, 'LineStyle', model_lstyle{1}, ...
        'LineWidth', model_lwidth(1));
    set(ax, 'YColor', model_color{1});
    ylabel(ax, 'M1 residual envelope  [deg]', 'FontSize', 14, 'Color', model_color{1});
    if ~isempty(envs{1}) && max(envs{1}) > 0
        ylim(ax, [0, 1.10 * max(envs{1})]);
    end

    % --- Right axis: M2, M3, M4 ---
    yyaxis(ax, 'right');
    h_m2 = plot(ax, t, envs{2}, ...
        'Color', model_color{2}, 'LineStyle', model_lstyle{2}, ...
        'LineWidth', model_lwidth(2));
    hold(ax, 'on');
    h_m3 = plot(ax, t, envs{3}, ...
        'Color', model_color{3}, 'LineStyle', model_lstyle{3}, ...
        'LineWidth', model_lwidth(3));
    h_m4 = plot(ax, t, envs{4}, ...
        'Color', model_color{4}, 'LineStyle', model_lstyle{4}, ...
        'LineWidth', model_lwidth(4));
    set(ax, 'YColor', [0.20 0.20 0.20]);
    ylabel(ax, 'M2 / M3 / M4 residual envelope  [deg]', ...
           'FontSize', 14, 'Color', [0.20 0.20 0.20]);
    max234 = max([envs{2}; envs{3}; envs{4}]);
    if isfinite(max234) && max234 > 0
        ylim(ax, [0, 1.15 * max234]);
    end

    xlabel(ax, 'Time  \itt\rm  [s]', 'FontSize', 14);
    set(ax, 'Box','off', 'TickDir','out', 'LineWidth',1.2, ...
            'FontSize',14, 'Color','w', 'XGrid','off', 'YGrid','off');
    try
        ax.Toolbar.Visible = 'off';
        disableDefaultInteractivity(ax);
    catch
    end
    xlim(ax, [0 t(end)]);

    legend(ax, [h_m1, h_m2, h_m3, h_m4], ...
           {'M1 (left axis)', 'M2 (right axis)', 'M3 (right axis)', 'M4 (right axis)'}, ...
           'Location', 'north', 'NumColumns', 2, 'FontSize', 11, ...
           'EdgeColor', [0.7 0.7 0.7]);

    out_path = fullfile(fig_dir, 'fig03b_residual_envelopes.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
    fprintf('  Peak envelope:  M1 = %.3f deg,  M2 = %.4f deg,  M3 = %.4f deg,  M4 = %.4f deg\n', ...
            max(envs{1}), max(envs{2}), max(envs{3}), max(envs{4}));
end


function make_graph4(results, phys, style, fig_dir)
% Drag-coefficient extraction by THREE methods, all sphere-anchored.
%
% Method A (M4 direct):     alpha from M4 ODE fits directly.
% Method B (M3 indirect):   beta_p from M3 -> alpha_eq via cycle-energy match.
% Method C (ELPC):          Energy-Loss-Per-Cycle regression on raw peak data
%                           (no ODE fits). Pools all peak-pairs of a shape
%                           and fits  dE/cycle = a1*A + a2*A^2 + a3*A^3.
%                           Extracts gamma, beta_p, alpha simultaneously
%                           by their amplitude exponents.
%
% Methods A and B use high-amp trials (theta_0 >= 40 deg).
% Method C uses every peak pair from every trial (5 deg <= A <= 65 deg).
%
% Literature C_D values, all from Hoerner 1965 (Fluid-Dynamic Drag):
%   sphere  : 0.47   (smooth sphere, subcritical Re)
%   cylinder: 0.53   (finite-length cylinder L/D = 1, cross-flow)
%   square  : 1.05   (cube face-on)
%   bowl    : 1.38   (anemometer-cup pair, concave-side leading)

    shape_names = {'sphere', 'cylinder', 'square', 'bowl'};
    n_shapes    = numel(shape_names);
    marker_map  = struct('square','s', 'sphere','o', 'cylinder','^', 'bowl','d');

    % Literature C_D best estimate (used as nominal x-position).
    % All values from Hoerner 1965, "Fluid-Dynamic Drag".
    cd_lit_map = struct('sphere', 0.47, 'cylinder', 0.53, ...
                        'square', 1.05, 'bowl',     1.38);
    % Literature C_D uncertainty (half-width of horizontal error bar)
    cd_lit_unc = struct('sphere', 0.03, 'cylinder', 0.10, ...
                        'square', 0.05, 'bowl',     0.15);

    high_amp_mask = [results.nominal_angle_deg] >= 40;

    % --- Per-shape M3/M4 fit statistics on high-amp trials ---
    s = struct();
    for i = 1:n_shapes
        sh = shape_names{i};
        mask = strcmp({results.shape}, sh) & high_amp_mask;
        sel  = results(mask);
        if isempty(sel); continue; end

        a_vals  = arrayfun(@(r) r.m4.params.alpha,   sel);
        bp_M3   = arrayfun(@(r) r.m3.params.beta_p,  sel);
        wn_vals = arrayfun(@(r) r.m4.params.omega_n, sel);
        th_abs  = arrayfun(@(r) r.theta0_abs_deg * pi/180, sel);

        a_vals  = a_vals(isfinite(a_vals));
        bp_M3   = bp_M3(isfinite(bp_M3));

        s.(sh).n         = numel(a_vals);
        s.(sh).alpha     = mean(a_vals);
        s.(sh).alpha_sem = std(a_vals)  / sqrt(max(1,numel(a_vals)));
        s.(sh).bpM3      = mean(bp_M3);
        s.(sh).bpM3_sem  = std(bp_M3)   / sqrt(max(1,numel(bp_M3)));
        s.(sh).omega_n   = mean(wn_vals, 'omitnan');
        s.(sh).theta_ref = mean(th_abs,  'omitnan');
    end

    % --- Predicted alpha for sphere from known C_D = 0.47 ---
    L   = phys.L_com;
    rho = phys.rho_air;
    A_sph = phys.shape_data.sphere.A_ref;
    I_sph = phys.shape_data.sphere.I_pivot;
    alpha_predicted_sphere = 0.5 * rho * A_sph * cd_lit_map.sphere * L^3 / I_sph;

    % ============== METHOD A: M4 direct ==============
    alpha_extra_A = s.sphere.alpha - alpha_predicted_sphere;

    cd_A     = NaN(1, n_shapes);
    cd_A_sem = NaN(1, n_shapes);
    cd_lit   = NaN(1, n_shapes);
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfield(s, sh); continue; end
        I = phys.shape_data.(sh).I_pivot;
        A = phys.shape_data.(sh).A_ref;
        alpha_aero  = s.(sh).alpha - alpha_extra_A;
        cd_A(i)     = 2 * I * alpha_aero      / (rho * A * L^3);
        cd_A_sem(i) = 2 * I * s.(sh).alpha_sem / (rho * A * L^3);
        cd_lit(i)   = cd_lit_map.(sh);
    end

    % ============== METHOD B: M3 indirect ==============
    % Convert each shape's beta_p_M3 to equivalent alpha at its mean
    % reference amplitude (which is roughly 50 deg = 0.87 rad for high-amp).
    alpha_eq     = NaN(1, n_shapes);
    alpha_eq_sem = NaN(1, n_shapes);
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfield(s, sh); continue; end
        omega = s.(sh).omega_n;
        th_r  = s.(sh).theta_ref;
        alpha_eq(i)     = (3*pi/4) * s.(sh).bpM3      / (omega * th_r);
        alpha_eq_sem(i) = (3*pi/4) * s.(sh).bpM3_sem  / (omega * th_r);
    end

    alpha_extra_B = alpha_eq(strcmp(shape_names,'sphere')) - alpha_predicted_sphere;

    cd_B     = NaN(1, n_shapes);
    cd_B_sem = NaN(1, n_shapes);
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfinite(alpha_eq(i)); continue; end
        I = phys.shape_data.(sh).I_pivot;
        A = phys.shape_data.(sh).A_ref;
        alpha_aero  = alpha_eq(i) - alpha_extra_B;
        cd_B(i)     = 2 * I * alpha_aero        / (rho * A * L^3);
        cd_B_sem(i) = 2 * I * alpha_eq_sem(i)   / (rho * A * L^3);
    end

    % ============== METHOD C: Energy-Loss-Per-Cycle (ELPC) ==============
    % For each shape, pool all consecutive same-sign peak pairs (across
    % every trial), compute dE/cycle, and regress against
    %   dE = a1*A + a2*A^2 + a3*A^3
    % Coefficient interpretation:
    %   a1 = 4*gamma                  (Coulomb)
    %   a2 = 2*pi*beta_p*omega_n      (linear viscous)
    %   a3 = (8/3)*alpha*omega_n^2    (quadratic drag)
    elpc      = struct();
    cd_C      = NaN(1, n_shapes);
    cd_C_sem  = NaN(1, n_shapes);
    for i = 1:n_shapes
        sh = shape_names{i};
        mask = strcmp({results.shape}, sh);
        sel  = results(mask);
        if isempty(sel); continue; end

        omega = mean(arrayfun(@(r) r.m4.params.omega_n, sel), 'omitnan');

        all_A  = [];
        all_dE = [];
        for k = 1:numel(sel)
            r = sel(k);
            theta = r.theta;
            % Use both positive- and negative-peak sequences (each gives
            % full-cycle pairs; combining doubles the data points)
            for sgn = [+1, -1]
                [pks, ~] = findpeaks(sgn * theta, 'MinPeakProminence', 0.3*pi/180);
                for n = 1:numel(pks)-1
                    A_n   = pks(n);
                    A_nxt = pks(n+1);
                    if A_n <= 0 || A_nxt <= 0; continue; end
                    if A_n < A_nxt; continue; end          % require decay
                    dE = 0.5 * omega^2 * (A_n^2 - A_nxt^2);
                    if dE > 0
                        all_A(end+1)  = A_n; %#ok<AGROW>
                        all_dE(end+1) = dE;  %#ok<AGROW>
                    end
                end
            end
        end

        % Restrict to amplitude window where the regression is valid
        keep = all_A >= 5*pi/180 & all_A <= 65*pi/180;
        all_A  = all_A(keep);
        all_dE = all_dE(keep);

        if numel(all_A) < 10
            warning('ELPC: insufficient data for %s (n=%d)', sh, numel(all_A));
            continue;
        end

        % Regression  dE = a1*A + a2*A^2 + a3*A^3   (LSQ)
        X = [all_A(:), all_A(:).^2, all_A(:).^3];
        y = all_dE(:);
        coeffs = X \ y;
        a1 = coeffs(1);
        a2 = coeffs(2);
        a3 = coeffs(3);

        % SE from regression covariance
        nobs = numel(y); pdim = 3;
        residuals = y - X*coeffs;
        sigma2 = sum(residuals.^2) / max(nobs - pdim, 1);
        Cov = sigma2 * inv(X' * X); %#ok<MINV>
        se_a3 = sqrt(max(Cov(3,3), 0));

        gamma_C  = a1 / 4;
        beta_p_C = a2 / (2*pi*omega);
        alpha_C  = a3 / ((8/3)*omega^2);

        elpc.(sh).gamma     = gamma_C;
        elpc.(sh).beta_p    = beta_p_C;
        elpc.(sh).alpha     = alpha_C;
        elpc.(sh).alpha_sem = se_a3 / ((8/3)*omega^2);
        elpc.(sh).omega     = omega;
        elpc.(sh).n_pairs   = numel(all_A);
    end

    % Sphere-anchored subtraction in Method C
    if isfield(elpc, 'sphere') && isfinite(elpc.sphere.alpha)
        alpha_extra_C = elpc.sphere.alpha - alpha_predicted_sphere;
    else
        alpha_extra_C = 0;
    end
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfield(elpc, sh); continue; end
        I = phys.shape_data.(sh).I_pivot;
        A = phys.shape_data.(sh).A_ref;
        alpha_aero = elpc.(sh).alpha - alpha_extra_C;
        cd_C(i)     = 2 * I * alpha_aero        / (rho * A * L^3);
        cd_C_sem(i) = 2 * I * elpc.(sh).alpha_sem / (rho * A * L^3);
    end

    % --- Build figure: 1x2 panels (M3 lumped, M4 direct).  ELPC dropped. ---
    % Order chosen per user feedback: panel (a) is the cleaner extraction
    % (M3 lumped damping via energy equivalence), panel (b) is the
    % diagnostic from M4 alpha direct (which is biased low by the
    % alpha/gamma trade-off in the M4 ODE fit).
    cd_lit_unc_arr = arrayfun(@(i) cd_lit_unc.(shape_names{i}), 1:n_shapes);

    cd_max = max([cd_lit + cd_lit_unc_arr, cd_A + cd_A_sem, cd_B + cd_B_sem], ...
                 [], 'omitnan');
    if ~isfinite(cd_max); cd_max = 1.5; end
    lim_hi = 1.05 * cd_max;

    fig = figure('Position', [80 80 1380 650], 'Color', 'w');

    ax1 = subplot(1, 2, 1);
    plot_cd_panel(ax1, '(a)', shape_names, cd_lit, cd_lit_unc_arr, ...
                  cd_B, cd_B_sem, style, marker_map, lim_hi);

    ax2 = subplot(1, 2, 2);
    plot_cd_panel(ax2, '(b)', shape_names, cd_lit, cd_lit_unc_arr, ...
                  cd_A, cd_A_sem, style, marker_map, lim_hi);

    out_path = fullfile(fig_dir, 'fig04_drag_coefficient.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);

    % --- Console summary ---
    fprintf('\n  Literature C_D (Hoerner 1965, Fluid-Dynamic Drag):\n');
    fprintf('    sphere   = 0.47 ± 0.03  (smooth, subcritical)\n');
    fprintf('    cylinder = 0.53 ± 0.10  (L/D = 1 cross-flow, finite cylinder)\n');
    fprintf('    square   = 1.05 ± 0.05  (cube face-on)\n');
    fprintf('    bowl     = 1.38 ± 0.15  (anemometer cup; concave-side leading)\n');
    fprintf('\n  alpha_predicted(sphere; C_D=0.47) = %.4f\n', alpha_predicted_sphere);

    fprintf('\n  ----- Method A: M4 alpha direct -----\n');
    fprintf('  alpha_extra = %.4f\n', alpha_extra_A);
    fprintf('  %-10s  %5s  %10s  %16s  %16s  %s\n', ...
            'Shape','n','alpha_M4','C_D_extr ± SEM','C_D_lit ± unc','err');
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfield(s, sh); continue; end
        err_pct = 100*(cd_A(i) - cd_lit(i))/cd_lit(i);
        fprintf('  %-10s  %5d  %10.4f  %7.3f ± %5.3f  %7.3f ± %5.3f  %+6.1f%%\n', ...
                sh, s.(sh).n, s.(sh).alpha, ...
                cd_A(i), cd_A_sem(i), ...
                cd_lit(i), cd_lit_unc_arr(i), err_pct);
    end

    fprintf('\n  ----- Method B: M3 lumped damping -----\n');
    fprintf('  alpha_extra = %.4f\n', alpha_extra_B);
    fprintf('  %-10s  %5s  %10s  %10s  %16s  %16s  %s\n', ...
            'Shape','n','beta_p_M3','alpha_eq','C_D_extr ± SEM','C_D_lit ± unc','err');
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfield(s, sh); continue; end
        err_pct = 100*(cd_B(i) - cd_lit(i))/cd_lit(i);
        fprintf('  %-10s  %5d  %10.4f  %10.4f  %7.3f ± %5.3f  %7.3f ± %5.3f  %+6.1f%%\n', ...
                sh, s.(sh).n, s.(sh).bpM3, alpha_eq(i), ...
                cd_B(i), cd_B_sem(i), ...
                cd_lit(i), cd_lit_unc_arr(i), err_pct);
    end

    fprintf('\n  ----- Method C: ELPC peak regression -----\n');
    fprintf('  alpha_extra = %.4f\n', alpha_extra_C);
    fprintf('  %-10s  %7s  %10s  %10s  %10s  %10s  %10s  %s\n', ...
            'Shape','n_pairs','gamma_C','beta_p_C','alpha_C','C_D_extr','C_D_lit','err');
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfield(elpc, sh); continue; end
        err_pct = 100*(cd_C(i) - cd_lit(i))/cd_lit(i);
        fprintf('  %-10s  %7d  %10.4f  %10.4f  %10.4f  %10.3f  %10.3f  %+6.1f%%\n', ...
                sh, elpc.(sh).n_pairs, elpc.(sh).gamma, elpc.(sh).beta_p, ...
                elpc.(sh).alpha, cd_C(i), cd_lit(i), err_pct);
    end
end


function plot_cd_panel(ax, panel_label, shape_names, cd_lit, cd_lit_unc, ...
                       cd_extr, cd_sem, style, marker_map, lim_hi)
% cd_lit_unc is the half-width of the horizontal (literature) error bar.
% Use 6-arg errorbar form to draw both vertical (extraction SEM) and
% horizontal (literature uncertainty) bars.
    hold(ax, 'on');

    % 1:1 identity line
    plot(ax, [0 lim_hi], [0 lim_hi], 'k--', 'LineWidth', 1.2, ...
         'HandleVisibility', 'off');

    h_pts = gobjects(0); lab = {};
    n_shapes = numel(shape_names);
    for i = 1:n_shapes
        sh = shape_names{i};
        if ~isfinite(cd_extr(i)); continue; end
        % Vertical (extraction-SEM) error bar only; literature value
        % plotted as a single point with no horizontal uncertainty.
        % Sphere is the calibration anchor (C_D = 0.47 by construction),
        % so it has no extraction uncertainty -- draw it as a bare marker.
        if strcmp(sh, 'sphere')
            h = plot(ax, cd_lit(i), cd_extr(i), ...
                'Marker',          marker_map.(sh), ...
                'MarkerSize',      12, ...
                'MarkerFaceColor', style.colors.(sh), ...
                'MarkerEdgeColor', 'k', ...
                'Color',           style.colors.(sh), ...
                'LineStyle', 'none', 'LineWidth', 1.4);
        else
            h = errorbar(ax, cd_lit(i), cd_extr(i), cd_sem(i), ...
                'Marker',          marker_map.(sh), ...
                'MarkerSize',      12, ...
                'MarkerFaceColor', style.colors.(sh), ...
                'MarkerEdgeColor', 'k', ...
                'Color',           style.colors.(sh), ...
                'LineStyle', 'none', 'LineWidth', 1.4, 'CapSize', 6);
        end
        h_pts(end+1) = h; lab{end+1} = sh; %#ok<AGROW>
    end

    xlabel(ax, 'Literature  {\it C}_{D}', 'FontSize', 14);
    ylabel(ax, 'Sphere-anchored extracted  {\it C}_{D}',  'FontSize', 14);
    title(ax,  panel_label, 'FontSize', 13, 'FontWeight', 'normal');
    apply_style(ax);
    xlim(ax, [0 lim_hi]);
    ylim(ax, [0 lim_hi]);
    pbaspect(ax, [1 1 1]);    % keep 1:1 plot box without forcing axis 'square'
    legend(ax, h_pts, lab, 'Location', 'southeast', 'FontSize', 11, ...
           'EdgeColor', [0.7 0.7 0.7]);
end


function make_graph3c(results, fig_dir)
% 2x2 grid of full-trace overlays at four amplitudes (10, 20, 40, 60 deg),
% showing the small-angle approximation breaking down progressively.
% Cylinder shape used for consistency with Graph 3.

    target_angles = [10, 20, 40, 60];
    target_shape  = 'cylinder';
    panel_labels  = {'(a)', '(b)', '(c)', '(d)'};

    model_names  = {'m1', 'm2', 'm3', 'm4'};
    model_labels = {'M1', 'M2', 'M3', 'M4'};
    model_color  = {[0.10 0.30 0.65], [0.85 0.40 0.10], ...
                    [0.20 0.55 0.30], [0.75 0.05 0.10]};
    model_lstyle = {'--', '-.', ':',  '-'};
    model_lwidth = [ 1.3, 1.4, 1.7, 1.4 ];

    fig = figure('Position', [60 50 1500 1000], 'Color', 'w');

    for i = 1:4
        ax = subplot(2, 2, i);
        hold(ax, 'on');

        mask = strcmp({results.shape}, target_shape) & ...
               ([results.nominal_angle_deg] == target_angles(i));
        sel  = results(mask);
        if isempty(sel)
            apply_style(ax);
            title(ax, sprintf('%s   no %d° trial', panel_labels{i}, target_angles(i)), ...
                  'FontSize', 12, 'FontWeight', 'normal');
            continue;
        end
        r = sel(1);
        t = r.t(:);
        theta_meas = r.theta(:) * 180/pi;

        h_arr = gobjects(0); lab_arr = {};

        h_meas = plot(ax, t, theta_meas, 'k-', 'LineWidth', 2.0);
        h_arr(end+1) = h_meas; %#ok<AGROW>
        lab_arr{end+1} = 'Measured'; %#ok<AGROW>

        for m = 1:numel(model_names)
            sim = r.(model_names{m}).sim_deg;
            if ~isnumeric(sim) || (isscalar(sim) && isnan(sim)); continue; end
            h_m = plot(ax, t, sim(:), ...
                'Color',     model_color{m}, ...
                'LineStyle', model_lstyle{m}, ...
                'LineWidth', model_lwidth(m));
            h_arr(end+1)   = h_m; %#ok<AGROW>
            lab_arr{end+1} = sprintf('%s (R^2 = %.3f)', ...
                                     model_labels{m}, r.(model_names{m}).R2); %#ok<AGROW>
        end

        xlabel(ax, 'Time  \itt\rm  [s]',                'FontSize', 13);
        ylabel(ax, 'Angular position  \theta  [deg]',   'FontSize', 13);
        title(ax, sprintf('%s   \\theta_0 \\approx %d\\circ', ...
                          panel_labels{i}, target_angles(i)), ...
              'FontSize', 12, 'FontWeight', 'normal');
        apply_style(ax);
        xlim(ax, [0 t(end)]);

        legend(ax, h_arr, lab_arr, 'Location', 'northeast', ...
               'FontSize', 9, 'EdgeColor', [0.7 0.7 0.7]);
    end

    out_path = fullfile(fig_dir, 'fig03c_traces_by_angle.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
end


function make_graph5b(results, fig_dir)
% Model R^2 vs initial amplitude.
% For each model M1-M4, average R^2 across all 4 shapes at each nominal
% amplitude. Shows where the linear (M1) approximation fails, and confirms
% M2-M4 maintain near-perfect fit across all amplitudes tested.

    angles_deg = unique([results.nominal_angle_deg]);
    n_angles   = numel(angles_deg);

    model_names  = {'m1', 'm2', 'm3', 'm4'};
    model_labels = {'M1', 'M2', 'M3', 'M4'};
    model_color  = {[0.10 0.30 0.65], ...   % M1 blue
                    [0.85 0.40 0.10], ...   % M2 orange
                    [0.20 0.55 0.30], ...   % M3 green
                    [0.75 0.05 0.10]};      % M4 red
    model_lstyle = {'--', '-.', ':',  '-'};
    model_lwidth = [ 1.5, 1.6, 2.0, 1.6];
    model_marker = {'o',  's',  '^',  'd'};

    % --- Mean and std of R^2 across all trials at each amplitude ---
    R2_mean = NaN(numel(model_names), n_angles);
    R2_std  = NaN(numel(model_names), n_angles);
    for m = 1:numel(model_names)
        for a = 1:n_angles
            mask = [results.nominal_angle_deg] == angles_deg(a);
            sel  = results(mask);
            if isempty(sel); continue; end
            r2 = arrayfun(@(r) r.(model_names{m}).R2, sel);
            r2 = r2(isfinite(r2));
            if isempty(r2); continue; end
            R2_mean(m,a) = mean(r2);
            R2_std(m,a)  = std(r2);
        end
    end

    fig = figure('Position', [80 80 1300 700], 'Color', 'w');
    ax  = axes(fig); %#ok<LAXES>
    hold(ax, 'on');

    h = gobjects(0); lab = {};
    for m = 1:numel(model_names)
        valid = isfinite(R2_mean(m,:));
        if ~any(valid); continue; end
        h_m = errorbar(ax, angles_deg(valid), R2_mean(m,valid), R2_std(m,valid), ...
            'Marker',          model_marker{m}, ...
            'MarkerSize',      8, ...
            'MarkerFaceColor', model_color{m}, ...
            'MarkerEdgeColor', 'k', ...
            'Color',           model_color{m}, ...
            'LineStyle',       model_lstyle{m}, ...
            'LineWidth',       model_lwidth(m), ...
            'CapSize',         4);
        h(end+1)   = h_m;             %#ok<AGROW>
        lab{end+1} = model_labels{m}; %#ok<AGROW>
    end

    xlabel(ax, 'Initial amplitude  \theta_0  [deg]',                'FontSize', 14);
    ylabel(ax, 'Coefficient of determination  {\it R}^{2}', 'FontSize', 14);
    apply_style(ax);
    xlim(ax, [0 65]);
    ylim(ax, [-0.5 1.05]);
    yline(ax, 0, 'Color', [0.5 0.5 0.5], 'LineStyle', ':', 'LineWidth', 0.9, ...
          'HandleVisibility', 'off');
    legend(ax, h, lab, 'Location', 'southwest', 'FontSize', 12, ...
           'EdgeColor', [0.7 0.7 0.7], 'Orientation', 'horizontal');

    out_path = fullfile(fig_dir, 'fig05b_model_R2.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);

    % Console summary
    fprintf('  Model R^2 (mean across shapes per amplitude):\n');
    fprintf('  %5s', 'amp'); for m=1:numel(model_names); fprintf('  %8s', upper(model_names{m})); end; fprintf('\n');
    for a = 1:n_angles
        fprintf('  %5d', angles_deg(a));
        for m = 1:numel(model_names)
            if isfinite(R2_mean(m,a)); fprintf('  %8.4f', R2_mean(m,a));
            else;                       fprintf('  %8s', '-');
            end
        end
        fprintf('\n');
    end
end


function make_graph5c(results, style, fig_dir)
% Envelope-decay diagnostic at 60 deg, one panel per shape:
%   semilog y-axis of |peak amplitude| vs cycle number
%   measured peaks (markers) overlaid with M1 and M4 simulated peaks (lines)
%
% Pure linear-viscous decay -> straight line on semilog
% Coulomb friction adds a downward concavity at low amplitudes (energy loss
% per cycle stays ~constant in absolute amplitude, so the log plot curls
% downward as amplitude shrinks). M1 cannot capture this; M4 should.

    shape_names  = {'square', 'sphere', 'cylinder', 'bowl'};
    panel_labels = {'(a)', '(b)', '(c)', '(d)'};
    target_angle = 60;

    % Wider figure to make room for a single side legend at the right.
    fig = figure('Position', [60 50 1700 1050], 'Color', 'w');

    h_legend = gobjects(0); lab_legend = {};

    % Pre-compute global y range across all measured peaks for tighter axis
    y_all_min = inf; y_all_max = -inf;

    for s = 1:numel(shape_names)
        sh = shape_names{s};
        ax = subplot(2, 2, s);
        hold(ax, 'on');

        mask = strcmp({results.shape}, sh) & ...
               ([results.nominal_angle_deg] == target_angle);
        sel  = results(mask);
        if isempty(sel)
            apply_style(ax);
            title(ax, sprintf('%s   no %d° %s trial', panel_labels{s}, target_angle, sh), ...
                  'FontSize', 12, 'FontWeight', 'normal');
            continue;
        end
        r = sel(1);

        % Extract peak envelopes from each signal (rad)
        [peaks_meas, n_meas] = peak_envelope_local(r.theta);
        sim_M1_rad = r.m1.sim_deg * pi/180;
        sim_M4_rad = r.m4.sim_deg * pi/180;
        [peaks_M1, n_M1] = peak_envelope_local(sim_M1_rad);
        [peaks_M4, n_M4] = peak_envelope_local(sim_M4_rad);

        h_meas = plot(ax, n_meas, peaks_meas*180/pi, ...
            'Marker',          'o', ...
            'MarkerSize',      7, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', 'k', ...
            'LineStyle',       'none');

        h_M1 = plot(ax, n_M1, peaks_M1*180/pi, ...
            'Color',     [0.10 0.30 0.65], ...   % M1 blue
            'LineStyle', '--', ...
            'LineWidth', 1.6);

        h_M4 = plot(ax, n_M4, peaks_M4*180/pi, ...
            'Color',     [0.75 0.05 0.10], ...   % M4 red
            'LineStyle', '-', ...
            'LineWidth', 1.6);

        set(ax, 'YScale', 'log');
        xlabel(ax, 'Half-cycle number  {\it n}',                   'FontSize', 13);
        ylabel(ax, 'Peak amplitude  |\theta_n|  [deg]',      'FontSize', 13);
        title(ax,  sprintf('%s   %s', panel_labels{s}, sh), ...
              'FontSize', 12, 'FontWeight', 'normal');
        apply_style(ax);

        % Tight y-limits scaled to actual peak data (no more 0.2-100 default
        % white space).  Pad ~10% on the log axis at each end.
        all_y_pos = peaks_meas(peaks_meas > 0) * 180/pi;
        if ~isempty(all_y_pos)
            ymin_panel = min(all_y_pos) * 0.7;
            ymax_panel = max(all_y_pos) * 1.3;
            ylim(ax, [ymin_panel, ymax_panel]);
            y_all_min = min(y_all_min, ymin_panel);
            y_all_max = max(y_all_max, ymax_panel);
        end

        % Build legend handle list once (from first valid panel)
        if isempty(h_legend)
            h_legend   = [h_meas, h_M1, h_M4];
            lab_legend = {'Measured peaks (60° trial)', ...
                          'M1 (linear viscous)', ...
                          'M4 (full model)'};
        end
    end

    % Tighten subplot widths slightly to fit the side legend
    for s = 1:numel(shape_names)
        ax_s = subplot(2, 2, s);
        pos = get(ax_s, 'Position');
        pos(3) = pos(3) * 0.92;
        set(ax_s, 'Position', pos);
    end

    % Side legend (figure-level)
    leg_ax = axes(fig, 'Position', [0.87 0.42 0.12 0.16], 'Visible', 'off');
    hold(leg_ax, 'on');
    h_proxy = gobjects(0);
    h_proxy(1) = plot(leg_ax, NaN, NaN, 'o', ...
        'MarkerSize', 7, 'MarkerFaceColor', [0.5 0.5 0.5], ...
        'MarkerEdgeColor', 'k', 'LineStyle', 'none');
    h_proxy(2) = plot(leg_ax, NaN, NaN, '--', ...
        'Color', [0.10 0.30 0.65], 'LineWidth', 1.6);
    h_proxy(3) = plot(leg_ax, NaN, NaN, '-', ...
        'Color', [0.75 0.05 0.10], 'LineWidth', 1.6);
    legend(leg_ax, h_proxy, lab_legend, 'Location', 'east', ...
           'FontSize', 11, 'EdgeColor', [0.7 0.7 0.7], 'Box', 'on');

    out_path = fullfile(fig_dir, 'fig05c_envelope_decay.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
end


function [peaks_abs, n] = peak_envelope_local(theta_signal)
% Return |theta| at every detected extremum (positive peak OR negative
% trough), in chronological order, indexed by half-cycle number.
% Used for envelope decay plots; low prominence threshold to capture
% late-trial low-amplitude peaks where Coulomb-friction signature is
% strongest.

    s = theta_signal(:);
    [pos_pks, pos_locs] = findpeaks(s,  'MinPeakProminence', 0.03*pi/180);
    [neg_pks, neg_locs] = findpeaks(-s, 'MinPeakProminence', 0.03*pi/180);

    locs = [pos_locs; neg_locs];
    abs_pks = [pos_pks; neg_pks];   % both positive (neg_pks of -s)

    [locs_sorted, ord] = sort(locs);
    peaks_abs = abs_pks(ord);

    % Drop peaks below ~3x encoder resolution
    keep = peaks_abs > 0.08 * pi/180;
    peaks_abs = peaks_abs(keep);

    % Enforce monotonically decreasing trend with 30% tolerance to
    % suppress spurious noise spikes that ride above the decaying envelope
    good = true(size(peaks_abs));
    for k = 2:numel(peaks_abs)
        if peaks_abs(k) > peaks_abs(k-1) * 1.30
            good(k) = false;
        end
    end
    peaks_abs = peaks_abs(good);
    n = (1:numel(peaks_abs))';
end


function osc = oscillation_periods_local(t, theta)
% Same routine as analyze_pendulum.m: positive-slope zero crossings
% with linear interpolation, peak amplitude between crossings.

    osc.T_cycle = []; osc.amp_deg = []; osc.t_cross = []; osc.cycle_num = [];

    n_tail = min(numel(theta)-1, 50);
    dc = mean(theta(end-n_tail+1:end));
    y  = theta - dc;

    dt = median(diff(t));
    if dt > 0
        half_win = max(1, floor(0.02 / dt));
        y_sm = movmean(y, [half_win half_win]);
    else
        y_sm = y;
    end

    idx = find(y_sm(1:end-1) < 0 & y_sm(2:end) >= 0);
    if numel(idx) < 2; return; end

    t_zc = t(idx) + (0 - y_sm(idx)) ./ (y_sm(idx+1) - y_sm(idx)) .* (t(idx+1) - t(idx));

    n_osc = numel(t_zc) - 1;
    T_cyc = diff(t_zc);
    amp   = zeros(n_osc, 1);
    for k = 1:n_osc
        i1 = idx(k);
        i2 = min(idx(k+1), numel(theta));
        amp(k) = max(abs(theta(i1:i2)));
    end

    osc.T_cycle   = T_cyc;
    osc.amp_deg   = amp * 180/pi;
    osc.t_cross   = t_zc;
    osc.cycle_num = (1:n_osc)';
end


function make_graph5d(results, style, fig_dir, phys) %#ok<INUSD>
% Coulomb friction consistency across shapes.  Single panel: per-shape
% gamma with mean and trial-to-trial spread.  Trials with poor M4 fits
% (R^2 < 0.95) are filtered out so unreliable low-amplitude estimates
% don't pollute the means.

    shape_names  = {'square', 'sphere', 'cylinder', 'bowl'};
    n_shapes     = numel(shape_names);
    marker_map   = struct('square','s', 'sphere','o', 'cylinder','^', 'bowl','d');

    trial_shape = {results.shape};
    trial_gamma = arrayfun(@(r) r.m4.params.gamma, results);
    trial_r2    = arrayfun(@(r) r.m4.R2,           results);

    R2_threshold = 0.95;
    keep_trial   = trial_r2 >= R2_threshold;

    gam_mean_all = mean(trial_gamma(keep_trial));

    fig = figure('Position', [200 100 1100 700], 'Color', 'w');
    ax  = axes(fig); %#ok<LAXES>
    hold(ax, 'on');

    % --- Cross-shape mean as a faint horizontal reference ---
    h_mean_ref = yline(ax, gam_mean_all, 'k--', 'LineWidth', 1.3);

    % --- Per-shape: scatter + mean +/- 1 STD ---
    h_shapes = gobjects(n_shapes, 1);
    for s = 1:n_shapes
        sh = shape_names{s};
        mask = strcmp(trial_shape, sh) & keep_trial;
        if ~any(mask); continue; end

        gvals = trial_gamma(mask);
        n_pts = numel(gvals);
        gm    = mean(gvals);
        gstd  = std(gvals);

        % Trial dots (small, jittered around shape position)
        offsets = linspace(-0.18, 0.18, n_pts);
        x_pts   = s + offsets;
        plot(ax, x_pts, gvals, ...
            'Marker',          marker_map.(sh), ...
            'MarkerSize',      5, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', [0.5 0.5 0.5], ...
            'LineStyle',       'none', ...
            'HandleVisibility', 'off');

        % Mean +/- 1 STD error bar (honest representation of trial spread)
        h_shapes(s) = errorbar(ax, s, gm, gstd, ...
            'Marker',          marker_map.(sh), ...
            'MarkerSize',      13, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', 'k', ...
            'Color',           'k', ...
            'LineStyle',       'none', ...
            'LineWidth',       2.0, ...
            'CapSize',         10);
    end

    set(ax, 'XTick', 1:n_shapes, 'XTickLabel', shape_names);
    xlabel(ax, 'Bob shape', 'FontSize', 14);
    ylabel(ax, 'Coulomb parameter  \gamma  [rad/s^{2}]', 'FontSize', 14);
    apply_style(ax);
    xlim(ax, [0.4, n_shapes + 0.6]);

    % --- Simple legend: square, sphere, cylinder, bowl, mean ---
    legend(ax, [h_shapes; h_mean_ref], ...
        [shape_names, {'mean'}], ...
        'Location', 'best', 'FontSize', 12, ...
        'EdgeColor', [0.7 0.7 0.7]);

    out_path = fullfile(fig_dir, 'fig05d_gamma_consistency.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
    fprintf('  (Filtered %d/%d trials with M4 R^2 < %.2f)\n', ...
            sum(~keep_trial), numel(trial_gamma), R2_threshold);

    % Console summary (per-shape mean and STD on the filtered set)
    fprintf('  Coulomb friction gamma per shape (filtered):\n');
    fprintf('  %-10s  %8s  %8s  %5s\n', 'Shape', 'mean', 'std', 'n');
    for s = 1:n_shapes
        sh = shape_names{s};
        mask = strcmp(trial_shape, sh) & keep_trial;
        gvals = trial_gamma(mask);
        fprintf('  %-10s  %8.4f  %8.4f  %5d\n', sh, mean(gvals), ...
                std(gvals), numel(gvals));
    end
end


function make_graph5e(results, style, fig_dir)
% Combined envelope-decay comparison.  Plots the measured peak-amplitude
% envelopes from a representative 60-deg trial of each of the four shapes
% on a single semilog y axis, so the relative damping rates are directly
% comparable in one view.
%
% Reading: steeper downward slope = faster envelope decay = larger
% effective drag.  Bowl (anemometer-cup) should fall fastest, sphere
% (lowest C_D) slowest.

    shape_names  = {'square', 'sphere', 'cylinder', 'bowl'};
    marker_map   = struct('square','s', 'sphere','o', 'cylinder','^', 'bowl','d');
    target_angle = 60;

    fig = figure('Position', [80 80 1100 700], 'Color', 'w');
    ax  = axes(fig); %#ok<LAXES>
    hold(ax, 'on');

    h_arr = gobjects(0); lab = {};
    n_max_overall = 0;

    for s = 1:numel(shape_names)
        sh = shape_names{s};
        mask = strcmp({results.shape}, sh) & ([results.nominal_angle_deg] == target_angle);
        sel  = results(mask);
        if isempty(sel); continue; end
        r = sel(1);

        [peaks, n] = peak_envelope_local(r.theta);
        if isempty(peaks); continue; end

        h = plot(ax, n, peaks*180/pi, 'o-', ...
            'Marker',          marker_map.(sh), ...
            'MarkerSize',      7, ...
            'MarkerFaceColor', style.colors.(sh), ...
            'MarkerEdgeColor', 'k', ...
            'Color',           style.colors.(sh), ...
            'LineWidth',       1.6);
        h_arr(end+1)   = h;            %#ok<AGROW>
        lab{end+1}     = sh;           %#ok<AGROW>
        n_max_overall  = max(n_max_overall, max(n));
    end

    set(ax, 'YScale', 'log');
    xlabel(ax, 'Half-cycle number  {\it n}', 'FontSize', 14);
    ylabel(ax, 'Peak amplitude  |\theta_n|  [deg]', 'FontSize', 14);
    title(ax,  sprintf('Envelope decay comparison  -  \\theta_0 \\approx %d°', target_angle), ...
          'FontSize', 14, 'FontWeight', 'normal');
    apply_style(ax);
    xlim(ax, [0 n_max_overall + 2]);
    ylim(ax, [3 100]);
    legend(ax, h_arr, lab, 'Location', 'southwest', 'FontSize', 12, ...
           'EdgeColor', [0.7 0.7 0.7]);

    out_path = fullfile(fig_dir, 'fig05e_envelope_comparison.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
end


function make_graph7(results, shapes, fig_dir)
% Damping mechanism energy budget per shape (2x2 panels).
%
% Each panel decomposes the per-cycle energy loss into its three
% mechanisms, plotted on log-log axes vs amplitude:
%
%   Coulomb (pivot friction):  4*gamma*A              (slope 1)
%   Linear viscous:            2*pi*beta_p*omega*A^2  (slope 2)
%   Quadratic drag (aero):     (8/3)*alpha*omega^2*A^3 (slope 3)
%
% IMPORTANT: parameters here are NOT the M4 ODE-fit values.  They are
% obtained by direct linear regression on the measured peak-pair data
% (the ELPC method - Energy Loss Per Cycle).  The M4 ODE fit is
% optimized for time-domain residuals and can absorb extra apparent
% damping into alpha through phase/amplitude trade-offs; the resulting
% mechanism breakdown does NOT match the actual peak-envelope decay.
% Fitting the three coefficients directly to ΔE-vs-A (slope 1, 2, 3
% basis) guarantees the sum reproduces the measurement.

    shape_names  = {'square', 'sphere', 'cylinder', 'bowl'};
    panel_labels = {'(a)', '(b)', '(c)', '(d)'};

    fig = figure('Position', [60 50 1500 1050], 'Color', 'w');

    fprintf('  ELPC peak-pair regression per shape:\n');

    for s = 1:numel(shape_names)
        sh = shape_names{s};
        ax = subplot(2, 2, s);
        hold(ax, 'on');

        % --- Use M4 omega_n as the measurement basis (well-determined
        %     by the oscillation period; not subject to the alpha/beta
        %     trade-off problem) ---
        idx = find(strcmp({shapes.shape}, sh), 1);
        if isempty(idx)
            apply_style(ax);
            title(ax, sprintf('%s   no data for %s', panel_labels{s}, sh), ...
                  'FontSize', 12, 'FontWeight', 'normal');
            continue;
        end
        omega_m = shapes(idx).m4.omega_n_mean;

        % --- Collect peak-pair data across all trials of this shape ---
        sel = results(strcmp({results.shape}, sh));
        meas_A = []; meas_dE = [];
        for k = 1:numel(sel)
            theta = sel(k).theta;
            for sgn = [+1, -1]
                pks = findpeaks(sgn * theta, 'MinPeakProminence', 0.3*pi/180);
                for n = 1:numel(pks)-1
                    if pks(n) > pks(n+1) && pks(n) > 0 && pks(n+1) > 0
                        dE = 0.5 * omega_m^2 * (pks(n)^2 - pks(n+1)^2);
                        if dE > 0
                            meas_A(end+1)  = pks(n);    %#ok<AGROW>
                            meas_dE(end+1) = dE;        %#ok<AGROW>
                        end
                    end
                end
            end
        end

        % --- ELPC regression: dE = a1*A + a2*A^2 + a3*A^3 ---
        keep = meas_A >= 5*pi/180 & meas_A <= 65*pi/180;
        fit_A  = meas_A(keep);
        fit_dE = meas_dE(keep);

        if numel(fit_A) >= 10
            X = [fit_A(:), fit_A(:).^2, fit_A(:).^3];
            coeffs = X \ fit_dE(:);
            % Coefficients can come out slightly negative if a mechanism
            % is genuinely small; clamp to zero for plotting only
            a1 = max(coeffs(1), 0);
            a2 = max(coeffs(2), 0);
            a3 = max(coeffs(3), 0);
            gamma_fit = a1 / 4;
            bp_fit    = a2 / (2*pi*omega_m);
            alpha_fit = a3 / ((8/3)*omega_m^2);
        else
            gamma_fit = NaN; bp_fit = NaN; alpha_fit = NaN;
            a1 = 0; a2 = 0; a3 = 0;
        end

        % --- Smooth analytical curves over the data range ---
        A_min_deg = 0.8 * min(meas_A) * 180/pi;
        A_max_deg = 1.2 * max(meas_A) * 180/pi;
        A_min_deg = max(A_min_deg, 0.5);
        A_max_deg = min(A_max_deg, 90);
        A_deg = logspace(log10(A_min_deg), log10(A_max_deg), 100);
        A_rad = A_deg * pi/180;

        E_coul = a1 * A_rad;
        E_visc = a2 * A_rad.^2;
        E_drag = a3 * A_rad.^3;
        E_tot  = E_coul + E_visc + E_drag;

        % --- Plot ---
        h_meas = plot(ax, meas_A*180/pi, meas_dE, '.', ...
            'Color', [0.50 0.50 0.50], 'MarkerSize', 6);
        h_coul = plot(ax, A_deg, E_coul, '-', ...
            'Color', [0.95 0.55 0.10], 'LineWidth', 2.0);
        h_visc = plot(ax, A_deg, E_visc, '-', ...
            'Color', [0.20 0.40 0.80], 'LineWidth', 2.0);
        h_drag = plot(ax, A_deg, E_drag, '-', ...
            'Color', [0.85 0.20 0.15], 'LineWidth', 2.0);
        h_tot  = plot(ax, A_deg, E_tot,  '--', ...
            'Color', 'k', 'LineWidth', 1.8);

        set(ax, 'XScale', 'log', 'YScale', 'log');
        xlabel(ax, 'Peak amplitude  {\it A}  [deg]', 'FontSize', 13);
        ylabel(ax, '\Delta{\it E}_{cycle} / {\it I}_{pivot}   [rad^{2} s^{-2}]', 'FontSize', 13);
        title(ax, sprintf('%s   %s', panel_labels{s}, sh), ...
              'FontSize', 12, 'FontWeight', 'normal');
        apply_style(ax);

        % Tight axis limits based on data
        xlim(ax, [A_min_deg, A_max_deg]);
        if any(meas_dE > 0)
            ymin = max(min(meas_dE) * 0.3, 1e-4);
            ymax = max(meas_dE) * 3;
            ylim(ax, [ymin, ymax]);
        end

        if s == 1
            legend(ax, [h_meas, h_coul, h_visc, h_drag, h_tot], ...
                {'measured \DeltaE/cycle', ...
                 '4\gamma A   (Coulomb, slope 1)', ...
                 '2\pi\beta_p\omega A^2   (viscous, slope 2)', ...
                 '(8/3)\alpha\omega^2 A^3   (drag, slope 3)', ...
                 'sum  (ELPC fit)'}, ...
                'Location', 'southeast', 'FontSize', 9, ...
                'EdgeColor', [0.7 0.7 0.7]);
        end

        % Console: report fitted parameters
        fprintf('    %-10s  gamma=%.4f  beta_p=%.4f  alpha=%.4f  (n_pairs=%d)\n', ...
                sh, gamma_fit, bp_fit, alpha_fit, numel(fit_A));
    end

    out_path = fullfile(fig_dir, 'fig07_energy_budget.png');
    apply_tick_format_to_all_axes(fig);
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
end


%% ===== Style helpers =====

function s = mechops_style_local()
    s.colors.square   = [0.00 0.45 0.70];
    s.colors.sphere   = [0.85 0.33 0.10];
    s.colors.cylinder = [0.47 0.67 0.19];
    s.colors.bowl     = [0.93 0.69 0.13];
end

function apply_style(ax)
    set(ax, 'Box',      'off', ...
            'TickDir',  'out', ...
            'LineWidth', 1.2, ...
            'FontSize',  14, ...
            'Color',    'w', ...
            'XGrid',    'off', ...
            'YGrid',    'off');
    % Suppress hover toolbar so it doesn't bake into exportgraphics() output
    try
        ax.Toolbar.Visible = 'off';
        disableDefaultInteractivity(ax);
    catch
    end
end


function apply_tick_format_to_all_axes(fig)
% Walk every axes in the figure and force consistent decimal places on
% every linear-scale axis (so ticks like 1, 1.5, 2 render as 1.0, 1.5, 2.0).
% Auto-generated axes are reformatted; axes with custom string labels
% (e.g. shape names) are left alone, and hidden axes are skipped.
    drawnow;       % flush pending tick updates so TickValues are final
    axes_handles = findall(fig, 'Type', 'axes');
    for k = 1:numel(axes_handles)
        ax = axes_handles(k);
        if ~strcmp(ax.Visible, 'on'); continue; end
        apply_consistent_tick_decimals(ax);
    end
end


function apply_consistent_tick_decimals(ax)
    % X axis
    if isprop(ax, 'XAxis') && strcmp(ax.XAxis.Scale, 'linear')
        reformat_axis_labels(ax.XAxis);
    end
    % Y axis (yyaxis -> 1x2 array; standard axes -> 1 element)
    if isprop(ax, 'YAxis')
        for j = 1:numel(ax.YAxis)
            if strcmp(ax.YAxis(j).Scale, 'linear')
                reformat_axis_labels(ax.YAxis(j));
            end
        end
    end
end


function reformat_axis_labels(ruler)
% Set TickLabels on `ruler` to numeric strings with a uniform decimal
% count, picking the minimum number of decimals required so that no
% tick value is rounded.  Skips axes whose existing labels do NOT parse
% back to the tick values (i.e., custom string labels).
    tv = ruler.TickValues;
    tv = tv(isfinite(tv));
    if isempty(tv); return; end
    existing = ruler.TickLabels;
    if ~labels_are_numeric(existing, ruler.TickValues)
        return;       % custom (non-numeric) labels; leave alone
    end
    n_dec = decimal_places_needed(tv);
    fmt = sprintf('%%.%df', n_dec);
    new_labels = arrayfun(@(v) sprintf(fmt, v), ruler.TickValues(:), ...
                          'UniformOutput', false);
    ruler.TickLabels = new_labels;
end


function ok = labels_are_numeric(existing_labels, tick_values)
% True when every existing label parses to a number that matches its
% tick value (within a small tolerance).
    if isempty(existing_labels) || numel(existing_labels) ~= numel(tick_values)
        ok = false; return;
    end
    for k = 1:numel(existing_labels)
        s = strtrim(char(existing_labels{k}));
        if isempty(s); continue; end
        % Strip MATLAB's superscript/Unicode minus and thousands separators
        s = strrep(s, char(8722), '-');
        s = strrep(s, ',', '');
        v = str2double(s);
        if ~isfinite(v); ok = false; return; end
        ref = tick_values(k);
        if abs(v - ref) > 1e-3 * max(1, abs(ref))
            ok = false; return;
        end
    end
    ok = true;
end


function n = decimal_places_needed(tick_vals)
% Smallest d in 0..5 such that round(v, d) == v (within tolerance) for
% every tick value v.  Used to pick a consistent format for the axis.
    n = 0;
    for k = 1:numel(tick_vals)
        v = tick_vals(k);
        for d = 0:5
            if abs(v - round(v, d)) <= 1e-6 * max(1, abs(v)) + 1e-12
                n = max(n, d);
                break;
            end
        end
    end
    n = min(n, 5);
end
