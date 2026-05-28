%% simulate_basin.m
% Basin of attraction for the reentry stabilizer under quadratic
% aerodynamic damping.  Sweeps initial conditions (alpha_0, d-alpha-dt_0)
% over a 2D grid and classifies each as STABLE (bounded swing settling
% to alpha = 0) or TUMBLE (trajectory crosses |alpha| = pi).
%
% The undamped separatrix d-alpha-dt = +/- 2*omega_n*cos(alpha/2) is
% overlaid; the area between it and the actual basin boundary is the
% disturbance margin that drag adds.
%
% Output: figures/fig08_basin_of_attraction.png.

clear; clc; close all;

%% Parameters (mirror simulate_reentry.m)

omega_n = 1.5;                       % aerodynamic restoring frequency [rad/s]
K_norm  = 0.65;                      % alpha_q at C_D = 1.0

shape_names  = {'sphere', 'cube', 'cylinder', 'bowl'};
shape_labels = {'Sphere', 'Cube', 'Cylinder', 'Bowl (cup)'};
shape_colors = struct('sphere',   [0.85 0.33 0.10], ...
                      'cube',     [0.00 0.55 0.85], ...
                      'cylinder', [0.47 0.78 0.25], ...
                      'bowl',     [0.95 0.75 0.18]);
% Reference literature C_D (Hoerner 1965), kept for documentation only.
CD_lit  = struct('sphere', 0.47, 'cube', 1.05, 'cylinder', 0.53, 'bowl', 1.38);

% --- C_D values used to drive the simulation: M3-extracted (Method B)
%     sphere-anchored values from the pendulum experiment.
CD_used = struct('sphere',   0.470, ...   % anchor (= literature)
                 'cube',     1.082, ...   % +3.0% vs Hoerner 1.05
                 'cylinder', 0.612, ...   % +15% vs Hoerner 0.53
                 'bowl',     1.380);      % =0% vs Hoerner 1.38

alpha_q = struct();
for i = 1:numel(shape_names)
    sh = shape_names{i};
    alpha_q.(sh) = K_norm * CD_used.(sh);
end

n_alpha = 80;
n_rate  = 80;
alpha_max  = pi;                     % full -pi to +pi
rate_max   = 3 * omega_n;            % well past separatrix peak (2*omega_n)
alpha_grid = linspace(-alpha_max, alpha_max, n_alpha);
rate_grid  = linspace(-rate_max,  rate_max,  n_rate);

T_sim = 30;                          % long enough for slowest shape

opts = odeset('Events', @stop_at_pi, 'RelTol', 1e-7, 'AbsTol', 1e-9);

basin = struct();
fprintf('Computing basin of attraction (%dx%d grid per shape)...\n', n_alpha, n_rate);
for s = 1:numel(shape_names)
    sh = shape_names{s};
    aq = alpha_q.(sh);
    f = @(~, y) [y(2); -aq*y(2)*abs(y(2)) - omega_n^2 * sin(y(1))];

    is_stable = false(n_alpha, n_rate);
    tic;
    for i = 1:n_alpha
        for j = 1:n_rate
            y0 = [alpha_grid(i); rate_grid(j)];
            try
                [~, ~, te, ~, ~] = ode45(f, [0 T_sim], y0, opts);
                % Event fired = tumbled (|alpha| reached pi).  No event
                % within T_sim = bounded swing -> stable in our sense.
                is_stable(i, j) = isempty(te);
            catch
                is_stable(i, j) = false;
            end
        end
    end

    basin.(sh).is_stable    = is_stable;
    basin.(sh).fraction     = sum(is_stable(:)) / numel(is_stable);
    fprintf('  %-12s alpha_q = %.3f  basin = %.1f%%  (%.1f s)\n', ...
            shape_labels{s}, aq, 100*basin.(sh).fraction, toc);
end

if ~isfolder('figures'); mkdir('figures'); end

panel_labels = {'(a)', '(b)', '(c)', '(d)'};
fig = figure('Position', [60 50 1500 1100], 'Color', 'w');

% Colormap: stable = light blue-green, tumble = light red.
cmap = [0.95 0.78 0.78;    % 0 = tumble (light red)
        0.78 0.92 0.85];   % 1 = stable (light green)

% Undamped separatrix: d-alpha-dt = +/- 2*omega_n*cos(alpha/2) for |alpha|<=pi
a_sep    = linspace(-pi, pi, 400);
rate_sep = 2 * omega_n * cos(a_sep / 2);

for s = 1:numel(shape_names)
    sh = shape_names{s};
    ax = subplot(2, 2, s);
    hold(ax, 'on');

    % Image of basin: image(X, Y, C) needs C as (n_rows = n_y) x (n_cols = n_x)
    % so we transpose is_stable (which is indexed alpha-then-rate).
    image(ax, 'XData', alpha_grid * 180/pi, 'YData', rate_grid, ...
          'CData', double(basin.(sh).is_stable'), ...
          'CDataMapping', 'scaled');
    set(ax, 'YDir', 'normal');
    colormap(ax, cmap);
    caxis(ax, [0 1]);

    % Separatrix overlay
    plot(ax, a_sep * 180/pi,  rate_sep, '-', ...
         'Color', [0.10 0.10 0.20], 'LineWidth', 1.6);
    plot(ax, a_sep * 180/pi, -rate_sep, '-', ...
         'Color', [0.10 0.10 0.20], 'LineWidth', 1.6);

    % Mark equilibria
    plot(ax,    0, 0, 'p', 'MarkerSize', 14, ...
         'MarkerFaceColor', shape_colors.(sh), 'MarkerEdgeColor', 'k', ...
         'LineWidth', 1.2);
    plot(ax, +180, 0, 'x', 'MarkerSize', 11, ...
         'Color', [0.10 0.10 0.20], 'LineWidth', 2.0);
    plot(ax, -180, 0, 'x', 'MarkerSize', 11, ...
         'Color', [0.10 0.10 0.20], 'LineWidth', 2.0);

    xlabel(ax, 'Initial angle  \alpha_{0}  [deg]', 'FontSize', 13);
    ylabel(ax, 'Initial rate  d\alpha/d{\it t}_{0}  [rad/s]', 'FontSize', 13);
    title(ax, sprintf('%s   %s   ({\\it C}_{D} = %.2f)   basin = %.0f%%', ...
          panel_labels{s}, shape_labels{s}, CD_used.(sh), ...
          100 * basin.(sh).fraction), ...
          'FontSize', 12, 'FontWeight', 'normal');
    apply_basin_style(ax);
    xlim(ax, [-180 180]);
    ylim(ax, [-rate_max rate_max]);
end

% Single side legend (shape-independent: stable / tumble / separatrix /
% stable-equilibrium / unstable-equilibrium)
leg_ax = axes(fig, 'Position', [0.88 0.40 0.10 0.20], 'Visible', 'off');
hold(leg_ax, 'on');
h1 = patch(leg_ax, NaN, NaN, [0.78 0.92 0.85], 'EdgeColor', [0.4 0.6 0.5]);
h2 = patch(leg_ax, NaN, NaN, [0.95 0.78 0.78], 'EdgeColor', [0.7 0.5 0.5]);
h3 = plot(leg_ax, NaN, NaN, '-',  'Color', [0.10 0.10 0.20], 'LineWidth', 1.6);
h4 = plot(leg_ax, NaN, NaN, 'p',  'MarkerSize', 12, ...
          'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerEdgeColor', 'k', ...
          'LineStyle', 'none');
h5 = plot(leg_ax, NaN, NaN, 'x',  'Color', [0.10 0.10 0.20], ...
          'MarkerSize', 10, 'LineWidth', 2.0, 'LineStyle', 'none');
legend(leg_ax, [h1 h2 h3 h4 h5], ...
    {'stable', 'tumble', 'undamped separatrix', ...
     'stable equilibrium', 'unstable equilibrium'}, ...
    'Location', 'east', 'FontSize', 10, 'EdgeColor', [0.7 0.7 0.7]);

% Tighten subplots to leave room for the side legend
for s = 1:4
    ax_s = subplot(2, 2, s);
    pos = get(ax_s, 'Position');
    pos(3) = pos(3) * 0.92;
    set(ax_s, 'Position', pos);
end

out_path = fullfile('figures', 'fig08_basin_of_attraction.png');
exportgraphics(fig, out_path, 'Resolution', 300);
fprintf('\nSaved %s\n', out_path);


function [value, isterm, dir] = stop_at_pi(~, y)
% Event: stop integration when |alpha| crosses pi (tumble detected).
    value  = pi - abs(y(1));
    isterm = 1;
    dir    = -1;
end

function apply_basin_style(ax)
    set(ax, 'Box', 'on', 'TickDir', 'out', 'LineWidth', 1.2, ...
            'FontSize', 12, 'Layer', 'top');
    try
        ax.Toolbar.Visible = 'off';
        disableDefaultInteractivity(ax);
    catch
    end
end
