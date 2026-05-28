%% simulate_reentry.m
% Reentry stabilizer simulation using the C_D values extracted from the
% pendulum experiment.  The vehicle's angle-of-attack dynamics about the
% velocity vector match the free-decay pendulum:
%
%   alpha_dd + alpha_q * alpha_d * |alpha_d| + omega_n^2 * sin(alpha) = 0
%
% omega_n is the aerodynamic stability frequency; alpha_q is set by the
% stabilizer C_D, area, moment arm, and inertia.
%
% Outputs:
%   figures/fig06_reentry_comparison.png
%   videos/reentry_<shape>.mp4
%   videos/reentry_combined_2x2.mp4

clear; clc; close all;

%% Setup

fig_dir = 'figures';
vid_dir = 'videos';
if ~isfolder(fig_dir); mkdir(fig_dir); end
if ~isfolder(vid_dir); mkdir(vid_dir); end

% --- Reentry scenario (representative subsonic terminal phase) ---
reentry.altitude_km   = 25;
reentry.velocity_mps  = 350;
reentry.alpha0_deg    = 30;          % initial perturbation
reentry.alpha0        = reentry.alpha0_deg * pi/180;

% --- Atmospheric properties at altitude (US Standard Atmosphere, 25 km) ---
%  rho ~ 0.04 kg/m^3,  T ~ 221 K,  mu ~ 1.45e-5 Pa.s
reentry.rho_air = 0.040;             % [kg/m^3]
reentry.mu_air  = 1.45e-5;           % [Pa s]
reentry.nu_air  = reentry.mu_air / reentry.rho_air;   % [m^2/s]
reentry.q_dyn   = 0.5 * reentry.rho_air * reentry.velocity_mps^2;  % dynamic pressure [Pa]

% Characteristic stabilizer dimension used for Reynolds number
% (Falcon-9-grid-fin scale; representative of a small reentry vehicle's
% drag stabilizer)
reentry.D_stab  = 0.40;              % [m]
reentry.Re      = reentry.velocity_mps * reentry.D_stab / reentry.nu_air;

% --- Aerodynamic restoring frequency ---
% Linearized about alpha = 0:  M_alpha = -C_N_alpha * q_dyn * S_ref * SM
% omega_n^2 = -M_alpha / I.  We pick omega_n for visual clarity (~4 s
% period, so the 20-s simulation shows ~5 oscillations); this is
% consistent with a 1-2 m vehicle at ~25 km with a moderate stability
% margin.
omega_n = 1.5;                       % [rad/s]   (T = 4.19 s)
T_n     = 2*pi / omega_n;

% --- Shape definitions ---
shape_names  = {'sphere', 'cube', 'cylinder', 'bowl'};
shape_labels = {'Sphere', 'Cube', 'Cylinder', 'Bowl (cup)'};
shape_colors = struct('sphere',   [0.85 0.33 0.10], ...
                      'cube',     [0.00 0.55 0.85], ...
                      'cylinder', [0.47 0.78 0.25], ...
                      'bowl',     [0.95 0.75 0.18]);

% Literature C_D (Hoerner 1965); kept for on-screen display only.
CD_lit = struct('sphere', 0.47, 'cube', 1.05, 'cylinder', 0.53, 'bowl', 1.38);

% Measured Method B values from the pendulum experiment.  Sphere is the
% calibration anchor (= literature 0.47); the other three are predicted.
CD_used = struct('sphere',   0.470, ...
                 'cube',     1.082, ...
                 'cylinder', 0.612, ...
                 'bowl',     1.380);

% Quadratic drag coefficient.  Physical form is
% alpha_q = (1/2) * rho * A_ref * C_D * L_arm^3 / I, but here we scale
% with K_norm so the simulation shows clear decay while preserving the
% C_D ratios between shapes.
K_norm = 0.65;                       % alpha_q at C_D = 1.0
alpha_q = struct();
for i = 1:numel(shape_names)
    sh = shape_names{i};
    alpha_q.(sh) = K_norm * CD_used.(sh);
end

%% Simulate angular dynamics

% Stabilization criterion: |alpha| stays below this threshold permanently
threshold_deg = 2.0;
threshold_rad = threshold_deg * pi/180;

% --- Console: scenario summary including Reynolds ---
fprintf('========== REENTRY SCENARIO ==========\n');
fprintf('  Altitude:        %d km\n', reentry.altitude_km);
fprintf('  Velocity:        %d m/s   (Mach ~ %.1f at 25 km)\n', ...
        reentry.velocity_mps, reentry.velocity_mps/sqrt(1.4*287*221));
fprintf('  rho_air:         %.3f kg/m^3\n', reentry.rho_air);
fprintf('  q_dyn:           %.0f Pa\n', reentry.q_dyn);
fprintf('  Stabilizer dim:  %.2f m\n', reentry.D_stab);
fprintf('  Reynolds number: Re = V*D/nu = %.2e\n', reentry.Re);
fprintf('  Regime:          supercritical for sphere (Re_crit ~ 3e5);\n');
fprintf('                   bluff bodies (cube, plate, cup) still in\n');
fprintf('                   constant-C_D regime where literature values apply.\n');
fprintf('  Initial alpha:   %d deg\n', reentry.alpha0_deg);
fprintf('  Stabilization:   |alpha| < %.1f deg permanently\n\n', threshold_deg);

% --- Step 2a: find when each shape stabilizes (long horizon search) ---
t_long_max = 250;
t_stab_struct = struct();
fprintf('Searching for stabilization times (max horizon %.0f s)...\n', t_long_max);
for i = 1:numel(shape_names)
    sh = shape_names{i};
    aq = alpha_q.(sh);
    f_long = @(~, y) [y(2); -aq*y(2)*abs(y(2)) - omega_n^2 * sin(y(1))];
    [t_sol_long, Y_long] = ode45(f_long, [0 t_long_max], ...
                       [reentry.alpha0; 0], ...
                       odeset('RelTol', 1e-9, 'AbsTol', 1e-11));
    above = abs(Y_long(:,1)) > threshold_rad;
    last_above = find(above, 1, 'last');
    if isempty(last_above)
        t_stab_struct.(sh) = 0;
    elseif last_above >= numel(t_sol_long) - 1
        t_stab_struct.(sh) = t_long_max;       % did not stabilize within horizon
    else
        t_stab_struct.(sh) = t_sol_long(last_above + 1);
    end
end

% Set the simulation duration from the slowest shape (small buffer past)
t_end = max(structfun(@(x) x, t_stab_struct)) * 1.05;
n_t_grid = max(2000, round(t_end * 50));
t = linspace(0, t_end, n_t_grid)';

fprintf('  Per-shape stabilization times:\n');
for i = 1:numel(shape_names)
    sh = shape_names{i};
    fprintf('    %-12s  t_stab = %6.1f s\n', shape_labels{i}, t_stab_struct.(sh));
end
fprintf('  Sim duration:  %.1f s  (5%% buffer past slowest)\n\n', t_end);

% --- Step 2b: full simulation on common time grid ---
sim_out = struct();
fprintf('Simulating rocket dynamics for %d shapes on common grid...\n', numel(shape_names));
for i = 1:numel(shape_names)
    sh = shape_names{i};
    aq = alpha_q.(sh);
    f  = @(~, y) [y(2); -aq*y(2)*abs(y(2)) - omega_n^2 * sin(y(1))];
    [t_sol, Y] = ode45(f, t, [reentry.alpha0; 0], ...
                       odeset('RelTol', 1e-9, 'AbsTol', 1e-11));
    sim_out.(sh).t          = t_sol;
    sim_out.(sh).alpha_rad  = Y(:,1);
    sim_out.(sh).alpha_deg  = Y(:,1) * 180/pi;
    sim_out.(sh).alpha_dot  = Y(:,2);
    sim_out.(sh).t_stab     = t_stab_struct.(sh);

    % Peak envelope for diagnostic plot
    [pks, locs] = findpeaks(abs(Y(:,1)), 'MinPeakProminence', 0.005);
    sim_out.(sh).peak_t       = t_sol(locs);
    sim_out.(sh).peak_amp_deg = pks * 180/pi;

    fprintf('  %-12s  C_D=%.2f  alpha_q=%.3f  half-life~%.1fs  t_stab=%.1fs\n', ...
            shape_labels{i}, CD_used.(sh), aq, ...
            estimate_half_life(sim_out.(sh).peak_t, sim_out.(sh).peak_amp_deg), ...
            sim_out.(sh).t_stab);
end
fprintf('\n');

%% Comparison plot

fprintf('Generating comparison plot...\n');
make_comparison_plot(sim_out, shape_names, shape_labels, shape_colors, ...
                     CD_used, omega_n, reentry, fig_dir);
fprintf('  Done.\n\n');

%% Animation settings

% Master switch: skip video rendering (fast iteration on the plot only)
gen_videos = true;

% Aim for video duration around 15-18 s; pick playback to hit that window
target_video_seconds = 15;
playback   = max(round(t_end / target_video_seconds), 4);
fps        = 20;                     % output frame rate
n_frames   = round(t_end / playback * fps);
dt_frame   = playback / fps;         % real-world seconds per video frame

if ~gen_videos
    fprintf('\n[gen_videos = false]  Skipping video rendering.\n');
    fprintf('  Comparison plot: %s\n', fullfile(fig_dir, 'fig06_reentry_comparison.png'));
    return;
end

fprintf('Animation: %d frames @ %d fps  (playback %dx, video duration %.1f s)\n', ...
        n_frames, fps, playback, n_frames/fps);

% Pre-compute atmosphere gradient image (same for all panels)
grad_img = build_atmosphere_gradient(220);

% Pre-compute star field (deterministic so it's stable in video)
rng(7);
n_stars = 35;
stars.x = -1.25 + 2.5*rand(n_stars, 1);
stars.y = 0.45 + 0.75*rand(n_stars, 1);
stars.b = 0.5 + 0.5*rand(n_stars, 1);

%% Per-shape videos

for i = 1:numel(shape_names)
    sh = shape_names{i};
    out_path = fullfile(vid_dir, sprintf('reentry_%s.mp4', sh));
    fprintf('Rendering single video: %s ...', shape_labels{i});
    tic;
    render_single_video(sim_out.(sh), sh, shape_labels{i}, ...
                        shape_colors.(sh), CD_used.(sh), ...
                        playback, fps, n_frames, dt_frame, ...
                        grad_img, stars, threshold_deg, out_path);
    fprintf(' done (%.1f s).\n', toc);
end

%% Combined 2x2 video

out_path = fullfile(vid_dir, 'reentry_combined_2x2.mp4');
fprintf('Rendering combined 2x2 video ...');
tic;
render_combined_video(sim_out, shape_names, shape_labels, shape_colors, ...
                      CD_used, playback, fps, n_frames, dt_frame, ...
                      grad_img, stars, threshold_deg, out_path);
fprintf(' done (%.1f s).\n\n', toc);

fprintf('All outputs saved.\n');
fprintf('  Comparison plot: %s\n', fullfile(fig_dir, 'fig06_reentry_comparison.png'));
fprintf('  Videos in:       %s/\n', vid_dir);


%% Local functions

function thalf = estimate_half_life(peak_t, peak_amp_deg)
% Estimate time for peak amplitude to halve from initial.
    if numel(peak_amp_deg) < 2
        thalf = NaN; return;
    end
    A0 = peak_amp_deg(1);
    idx = find(peak_amp_deg <= A0/2, 1, 'first');
    if isempty(idx)
        thalf = NaN;
    else
        thalf = peak_t(idx) - peak_t(1);
    end
end


function make_comparison_plot(sim_out, shape_names, shape_labels, ...
                              shape_colors, CD_lit, omega_n, reentry, fig_dir)
% Two-panel comparison:
%   (a) alpha(t) full trajectory for all four shapes
%   (b) Peak-amplitude envelope on log y, showing decay rate ranking

    fig = figure('Position', [80 80 1500 700], 'Color', 'w');

    % ---------- Panel (a): alpha vs t ----------
    ax1 = subplot(1, 2, 1);
    hold(ax1, 'on');
    yline(ax1, 0, 'Color', [0.6 0.6 0.6], 'LineStyle', ':', 'LineWidth', 0.8);

    h_arr = gobjects(0); lab = {};
    for i = 1:numel(shape_names)
        sh = shape_names{i};
        h = plot(ax1, sim_out.(sh).t, sim_out.(sh).alpha_deg, ...
                 'Color', shape_colors.(sh), 'LineWidth', 1.6);
        h_arr(end+1)   = h;                                      %#ok<AGROW>
        lab{end+1}     = sprintf('%s  (C_D = %.2f)', shape_labels{i}, CD_lit.(sh)); %#ok<AGROW>
    end
    xlabel(ax1, 'Time  {\it t}  [s]', 'FontSize', 14);
    ylabel(ax1, 'Angle of attack  \alpha  [deg]', 'FontSize', 14);
    title(ax1,  '(a)  Angular response', 'FontSize', 13, 'FontWeight', 'normal');
    legend(ax1, h_arr, lab, 'Location', 'southeast', 'FontSize', 10, ...
           'EdgeColor', [0.7 0.7 0.7]);
    set(ax1, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.2, 'FontSize', 14);
    % Cap panel (a) at a window where the oscillatory dynamics are visible
    % (the full simulation can extend to ~100+ s once shapes stabilize, but
    % the interesting alpha-vs-t structure lives in the first few periods).
    t_full = sim_out.(shape_names{1}).t(end);
    xlim(ax1, [0 min(t_full, 40)]);
    % Add small headroom so the curves at t=0 (alpha=30°) don't sit
    % flush against the top of the panel under the sgtitle.
    ylim_curr = ylim(ax1);
    ylim(ax1, [ylim_curr(1), ylim_curr(2) * 1.10]);

    % ---------- Panel (b): envelope decay (semilog y) ----------
    ax2 = subplot(1, 2, 2);
    hold(ax2, 'on');
    h_arr2 = gobjects(0); lab2 = {};
    for i = 1:numel(shape_names)
        sh = shape_names{i};
        h = plot(ax2, sim_out.(sh).peak_t, sim_out.(sh).peak_amp_deg, ...
                 'o-', 'Color', shape_colors.(sh), ...
                 'MarkerFaceColor', shape_colors.(sh), ...
                 'MarkerEdgeColor', 'k', 'MarkerSize', 6, ...
                 'LineWidth', 1.5);
        h_arr2(end+1) = h;                                       %#ok<AGROW>
        lab2{end+1}   = sprintf('%s  (C_D = %.2f)', shape_labels{i}, CD_lit.(sh)); %#ok<AGROW>
    end
    set(ax2, 'YScale', 'log');
    xlabel(ax2, 'Time  {\it t}  [s]', 'FontSize', 14);
    ylabel(ax2, 'Peak amplitude  |\alpha|  [deg]', 'FontSize', 14);
    title(ax2,  '(b)  Envelope decay', 'FontSize', 13, 'FontWeight', 'normal');
    legend(ax2, h_arr2, lab2, 'Location', 'southwest', 'FontSize', 10, ...
           'EdgeColor', [0.7 0.7 0.7]);
    set(ax2, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.2, 'FontSize', 14);
    ylim(ax2, [0.5 50]);

    % Conditions caption only (sgtitle removed per feedback)
    annotation(fig, 'textbox', [0.0 0.95 1 0.04], ...
        'String', sprintf(['\\omega_n = %.2f rad/s     ' ...
                           '\\alpha_0 = %d°     alt = %d km     ' ...
                           'V = %d m/s     Re = %.1e'], ...
                          omega_n, reentry.alpha0_deg, ...
                          reentry.altitude_km, reentry.velocity_mps, ...
                          reentry.Re), ...
        'EdgeColor', 'none', 'FontSize', 11, 'Color', [0.4 0.4 0.4], ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    out_path = fullfile(fig_dir, 'fig06_reentry_comparison.png');
    exportgraphics(fig, out_path, 'Resolution', 300);
    fprintf('  Saved %s\n', out_path);
end


function render_single_video(sim, shape_name, shape_label, shape_color, CD, ...
                              playback, fps, n_frames, dt_frame, ...
                              grad_img, stars, threshold_deg, out_path)
% Render a single rocket animation video.  Once the shape stabilizes
% (|alpha| < threshold_deg permanently), overlay a "STABILIZED at t=X.X s"
% badge over a darkened/frozen scene.

    fig = figure('Position', [100 100 720 720], 'Color', 'k', 'Visible', 'off');
    ax  = axes(fig, 'Position', [0 0 1 1]);

    vw = VideoWriter(out_path, 'MPEG-4');
    vw.FrameRate = fps;
    vw.Quality   = 90;
    open(vw);

    % Smooth alpha(t) interpolant
    alpha_at = @(tq) interp1(sim.t, sim.alpha_rad, tq, 'pchip', 0);

    for f = 1:n_frames
        t_now      = (f-1) * dt_frame;
        stabilized = (t_now >= sim.t_stab);

        cla(ax);
        hold(ax, 'on');

        draw_atmosphere(ax, grad_img);
        draw_stars(ax, stars, f);
        draw_atmospheric_streaks(ax, f);
        draw_velocity_vector(ax);

        if stabilized
            % Frozen rocket aligned with V (alpha = 0)
            draw_rocket(ax, 0, shape_name, shape_color);
            % Greyed-out overlay + stabilization badge
            draw_stab_overlay(ax, sim.t_stab, threshold_deg, 'large');
            draw_hud_full(ax, t_now, 0, shape_label, CD, playback);
        else
            alpha_now = alpha_at(t_now);
            draw_rocket(ax, alpha_now, shape_name, shape_color);
            draw_angle_arc(ax, alpha_now);
            draw_hud_full(ax, t_now, alpha_now*180/pi, shape_label, CD, playback);
        end

        finish_axes(ax);

        drawnow;
        frame = getframe(fig);
        writeVideo(vw, frame);
    end

    close(vw);
    close(fig);
end


function render_combined_video(sim_out, shape_names, shape_labels, ...
                                shape_colors, CD_lit, playback, fps, ...
                                n_frames, dt_frame, grad_img, stars, ...
                                threshold_deg, out_path)
% Render the 2x2 grid combined animation.  Each panel runs independently:
% once a shape stabilizes (|alpha| < threshold_deg permanently), that
% panel is greyed out and replaced with a "STABILIZED at t=X.X s" badge
% while the other panels keep playing.

    fig = figure('Position', [60 30 1280 1340], 'Color', 'k', 'Visible', 'off');

    % 2x2 grid of axes; each panel is 640x640
    % Reserve top 60 px for title bar
    pad = 0.005;
    panel_w = 0.5 - 2*pad;
    panel_h = (1 - 60/1340)/2 - 2*pad;
    axes_arr = gobjects(4,1);
    for i = 1:4
        row = ceil(i/2); col = i - 2*(row-1);
        x0  = (col-1)*0.5 + pad;
        y0  = (2-row)*panel_h + pad + (2-row)*2*pad;
        axes_arr(i) = axes(fig, 'Position', [x0 y0 panel_w panel_h]);
    end

    title_y0 = 1 - 60/1340;
    title_h  = 60/1340;

    vw = VideoWriter(out_path, 'MPEG-4');
    vw.FrameRate = fps;
    vw.Quality   = 85;
    open(vw);

    alpha_funcs = cell(4,1);
    for i = 1:4
        sh = shape_names{i};
        alpha_funcs{i} = @(tq) interp1(sim_out.(sh).t, sim_out.(sh).alpha_rad, ...
                                        tq, 'pchip', 0);
    end

    for f = 1:n_frames
        t_now = (f-1) * dt_frame;

        for i = 1:4
            ax = axes_arr(i);
            sh = shape_names{i};
            t_stab_i  = sim_out.(sh).t_stab;
            stabilized = (t_now >= t_stab_i);

            cla(ax);
            hold(ax, 'on');

            draw_atmosphere(ax, grad_img);
            draw_stars(ax, stars, f);
            draw_atmospheric_streaks(ax, f + i*100);
            draw_velocity_vector(ax);

            if stabilized
                % Frozen rocket aligned with V; greyed out + badge
                draw_rocket(ax, 0, sh, shape_colors.(sh));
                draw_stab_overlay(ax, t_stab_i, threshold_deg, 'small');
                draw_hud_compact(ax, 0, shape_labels{i}, CD_lit.(sh));
            else
                alpha_now = alpha_funcs{i}(t_now);
                draw_rocket(ax, alpha_now, sh, shape_colors.(sh));
                draw_angle_arc(ax, alpha_now);
                draw_hud_compact(ax, alpha_now*180/pi, shape_labels{i}, CD_lit.(sh));
            end

            finish_axes(ax);
        end

        % Top title strip
        old = findall(fig, 'Tag', 'title_anno');
        delete(old);
        annotation(fig, 'rectangle', [0 title_y0 1 title_h], ...
                   'EdgeColor', 'none', 'FaceColor', [0.05 0.05 0.10], ...
                   'Tag', 'title_anno');
        annotation(fig, 'textbox', [0.02 title_y0 0.50 title_h], ...
                   'String', 'Rocket Reentry  -  Passive Aerodynamic Damping by Stabilizer Shape', ...
                   'Color', 'w', 'FontSize', 14, 'FontWeight', 'bold', ...
                   'EdgeColor', 'none', 'VerticalAlignment', 'middle', ...
                   'Tag', 'title_anno');
        annotation(fig, 'textbox', [0.55 title_y0 0.43 title_h], ...
                   'String', sprintf('t = %5.2f s     playback %d×     \\alpha_0 = 30°', ...
                                     t_now, playback), ...
                   'Color', [0.7 0.9 1], 'FontSize', 13, 'FontName', 'Consolas', ...
                   'EdgeColor', 'none', 'VerticalAlignment', 'middle', ...
                   'HorizontalAlignment', 'right', 'Tag', 'title_anno');

        drawnow;
        frame = getframe(fig);
        writeVideo(vw, frame);
    end

    close(vw);
    close(fig);
end


function img = build_atmosphere_gradient(n)
% Vertical gradient image: deep space (top) -> reentry plasma glow ->
% lower atmosphere haze (bottom).  Returns Nx2x3 uint-friendly double image.
    img = zeros(n, 2, 3);
    for k = 1:n
        f = (k-1)/(n-1);   % 0 at top, 1 at bottom
        img(k,:,1) = repmat(atmosphere_color_channel(f, 1), 1, 2);
        img(k,:,2) = repmat(atmosphere_color_channel(f, 2), 1, 2);
        img(k,:,3) = repmat(atmosphere_color_channel(f, 3), 1, 2);
    end
end

function v = atmosphere_color_channel(f, ch)
    % Three keypoints, smooth interpolation
    %   f = 0   : near-space dark navy [0.02 0.02 0.10]
    %   f = 0.45: reentry plasma glow  [0.55 0.18 0.06]
    %   f = 1   : lower atmosphere     [0.18 0.32 0.48]
    keypoints = [0    0.02 0.02 0.10;
                 0.30 0.10 0.04 0.12;
                 0.55 0.55 0.18 0.06;
                 0.80 0.50 0.30 0.18;
                 1.00 0.18 0.32 0.48];
    cols = keypoints(:, 1+ch);
    fs   = keypoints(:, 1);
    v = interp1(fs, cols, f, 'pchip');
end


function draw_atmosphere(ax, grad_img)
    % grad_img(1,:,:) is the TOP of the atmosphere (deep space).
    % With YDir 'normal', row 1 maps to YData(1).  Use YData = [top bot]
    % so row 1 lands at +1.25 (top of frame).
    set(ax, 'YDir', 'normal');
    image(ax, 'XData', [-1.25 1.25], 'YData', [1.25 -1.25], 'CData', grad_img);
end


function draw_stars(ax, stars, frame_idx)
    % Single plot call (much faster than per-star).  Twinkle effect from
    % small per-frame brightness modulation applied via marker size jitter.
    rng(frame_idx);
    twinkle = 0.85 + 0.15 * rand(numel(stars.b), 1);
    sizes   = 3 + 4*stars.b .* twinkle;
    plot(ax, stars.x, stars.y, '.', ...
         'Color', [1 1 0.95]*0.85, ...
         'MarkerSize', mean(sizes));
end


function draw_atmospheric_streaks(ax, frame_idx)
    % Faint downward streaks suggesting airflow past the (descending) rocket.
    % Single line() call with NaN-separated segments for performance.
    rng(frame_idx);
    n_streaks = 8;
    sx = -1.10 + 2.20*rand(n_streaks, 1);
    sy_top = 1.10 - 0.50*rand(n_streaks, 1);
    sy_bot = sy_top - 0.10 - 0.06*rand(n_streaks, 1);
    % Suppress streaks that would draw over the rocket centerline
    keep = ~(abs(sx) < 0.18 & sy_bot > -0.55 & sy_top < 0.55);
    sx = sx(keep); sy_top = sy_top(keep); sy_bot = sy_bot(keep);
    if isempty(sx); return; end
    n = numel(sx);
    xx = zeros(3*n, 1); yy = zeros(3*n, 1);
    xx(1:3:end) = sx; xx(2:3:end) = sx; xx(3:3:end) = NaN;
    yy(1:3:end) = sy_top; yy(2:3:end) = sy_bot; yy(3:3:end) = NaN;
    line(ax, xx, yy, 'Color', [0.75 0.85 1.00 0.30], 'LineWidth', 0.5);
end


function draw_velocity_vector(ax)
    % Vertical dashed reference (the velocity vector / nominal trajectory).
    % Drawn behind the rocket via a low z-order patch trick: just plot
    % first.  Caller draws rocket after.  The line stops just below the
    % parachute pivot so it doesn't visually pierce the canopy.
    pivot = pivot_pt();
    y = linspace(pivot(2) - 0.05, -1.05, 50);
    x = zeros(size(y));
    plot(ax, x, y, '--', 'Color', [1 1 1 0.35], 'LineWidth', 1);
    % Arrow at bottom (downward = direction of motion)
    plot(ax, [-0.05 0 0.05], [-0.97 -1.05 -0.97], '-', ...
         'Color', [1 1 1 0.55], 'LineWidth', 1.4);
    text(ax, 0.07, -1.00, 'V', 'Color', [1 1 1 0.65], ...
         'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');
end


function p = pivot_pt()
% Fixed location of the parachute attachment (pendulum pivot) in axes
% coordinates.  Used by draw_rocket, draw_angle_arc, and draw_velocity_vector
% so they share the same reference point.
    p = [0; 1.00];
end


function draw_rocket(ax, alpha, shape_name, shape_color)
% Draw the parachute (fixed) plus a swinging assembly that consists of
% suspension string -> bob shape -> rocket nose -> body -> tail.  The
% assembly rotates rigidly by alpha about the parachute pivot.  The
% canopy itself does NOT rotate, since it stays roughly aligned with the
% relative airflow during descent.

    pivot = pivot_pt();

    % --- Parachute canopy + rigging (fixed, drawn first behind assembly) ---
    draw_parachute(ax, pivot);

    % --- Geometry of the swinging assembly (pivot-local frame, +y up) ---
    string_len = 0.30;       % suspension string length (pivot -> bob top)
    shape_size = 0.20;       % bob characteristic dimension
    nose_h     = 0.13;       % rocket nose cone height
    L_body     = 0.95;       % rocket body length
    W_body     = 0.07;       % rocket body width

    % All offsets are below the pivot (y < 0 in pivot-local coords).
    y_str_top  = 0;
    y_str_bot  = -string_len;
    y_bob_cen  = -string_len - shape_size/2;
    y_nose_tip = -string_len - shape_size;          % rocket nose attaches to bob bottom
    y_body_top = -string_len - shape_size - nose_h; % body top / nose base
    y_body_bot = y_body_top - L_body;

    c = cos(alpha); s = sin(alpha);
    R = [c -s; s c];
    L2W = @(local_pts) R * local_pts + pivot;       % local -> world transform

    % --- Heating glow at rocket tail (drawn first, behind body) ---
    glow_center = L2W([0; y_body_bot - 0.07]);
    theta_g = linspace(0, 2*pi, 30);
    for layer = 3:-1:1
        rr = 0.08 + 0.05*layer;
        gx = glow_center(1) + rr*cos(theta_g);
        gy = glow_center(2) + rr*sin(theta_g);
        patch(ax, gx, gy, [1.0 0.45 0.15], ...
              'FaceAlpha', 0.12 - 0.025*layer, 'EdgeColor', 'none');
    end

    % --- Body ---
    body_local = [-W_body/2  W_body/2  W_body/2 -W_body/2;
                   y_body_bot y_body_bot y_body_top y_body_top];
    body_world = L2W(body_local);
    fill(ax, body_world(1,:), body_world(2,:), [0.88 0.88 0.90], ...
         'EdgeColor', [0.30 0.30 0.35], 'LineWidth', 1.2);

    % Body stripe (dark band near the rocket tail)
    stripe_local = [-W_body/2  W_body/2  W_body/2 -W_body/2;
                     y_body_bot+0.30 y_body_bot+0.30 y_body_bot+0.34 y_body_bot+0.34];
    stripe_world = L2W(stripe_local);
    fill(ax, stripe_world(1,:), stripe_world(2,:), [0.20 0.20 0.25], ...
         'EdgeColor', 'none');

    % USA-style insignia rectangle (visual interest)
    insignia_local = [-W_body/2  W_body/2  W_body/2 -W_body/2;
                       y_body_bot+0.18 y_body_bot+0.18 y_body_bot+0.24 y_body_bot+0.24];
    insignia_world = L2W(insignia_local);
    fill(ax, insignia_world(1,:), insignia_world(2,:), [0.85 0.20 0.15], ...
         'EdgeColor', 'none');

    % --- Nose cone (between body top and bob, apex points up to bob) ---
    nose_pts_local = [-W_body/2  W_body/2  0;
                       y_body_top y_body_top y_nose_tip];
    nose_pts_world = L2W(nose_pts_local);
    fill(ax, nose_pts_world(1,:), nose_pts_world(2,:), [0.95 0.95 0.97], ...
         'EdgeColor', [0.30 0.30 0.35], 'LineWidth', 1.2);

    % --- Bob shape (between suspension string and rocket nose) ---
    shape_center_world = L2W([0; y_bob_cen]);

    switch shape_name
        case 'sphere'
            theta_c = linspace(0, 2*pi, 50);
            sx = (shape_size/2) * cos(theta_c);
            sy = (shape_size/2) * sin(theta_c);
            fill(ax, shape_center_world(1)+sx, shape_center_world(2)+sy, ...
                 shape_color, 'EdgeColor', 'k', 'LineWidth', 1.3);
            % Specular highlight
            hl_off = R * [-shape_size*0.15; shape_size*0.15];
            theta_h = linspace(0, 2*pi, 20);
            hxx = shape_center_world(1) + hl_off(1) + (shape_size*0.13)*cos(theta_h);
            hyy = shape_center_world(2) + hl_off(2) + (shape_size*0.13)*sin(theta_h);
            fill(ax, hxx, hyy, [1 1 1], 'FaceAlpha', 0.35, 'EdgeColor', 'none');

        case 'cube'
            cube_local = (shape_size/2) * [-1  1  1 -1; -1 -1  1  1];
            cube_world = R * cube_local + shape_center_world;
            fill(ax, cube_world(1,:), cube_world(2,:), shape_color, ...
                 'EdgeColor', 'k', 'LineWidth', 1.3);
            % Top edge highlight (shaded)
            top_edge_local = [-shape_size/2  shape_size/2  shape_size/2 -shape_size/2;
                               shape_size/2-0.02  shape_size/2-0.02  shape_size/2  shape_size/2];
            top_edge_world = R * top_edge_local + shape_center_world;
            fill(ax, top_edge_world(1,:), top_edge_world(2,:), ...
                 min(shape_color*1.35, 1), 'EdgeColor', 'none');

        case 'cylinder'
            % Side view: rectangle for the body + ellipse cap on top
            cyl_local = (shape_size/2) * [-1  1  1 -1; -1 -1  1  1];
            cyl_world = R * cyl_local + shape_center_world;
            fill(ax, cyl_world(1,:), cyl_world(2,:), shape_color, ...
                 'EdgeColor', 'k', 'LineWidth', 1.3);
            % Top end ellipse
            theta_c = linspace(0, 2*pi, 30);
            ex = (shape_size/2)*cos(theta_c);
            ey = shape_size/2 + (shape_size/8)*sin(theta_c);
            ep_world = R * [ex; ey] + shape_center_world;
            fill(ax, ep_world(1,:), ep_world(2,:), min(shape_color*1.20, 1), ...
                 'EdgeColor', 'k', 'LineWidth', 1.0);

        case 'bowl'
            % Anemometer-cup-style assembly: two satellite-dish cups
            % mounted back-to-back with a central connecting cylinder.
            % CONCAVE (open) side of each cup faces OUTWARD in the swing
            % direction.  This is the high-drag (C_D ~ 1.4) configuration.
            cup_r     = shape_size * 0.50;   % rim half-width (vertical)
            cup_d     = shape_size * 0.35;   % cup depth (horizontal)
            conn_half = shape_size * 0.20;   % half-length of central cylinder

            n_arc = 30;
            th = linspace(-pi/2, pi/2, n_arc);
            cs = cos(th);  ss = sin(th);

            % --- Central connecting cylinder (drawn first, behind cups) ---
            cyl_w = cup_r * 0.50;
            cyl_local = [-conn_half  conn_half  conn_half -conn_half;
                         -cyl_w/2   -cyl_w/2    cyl_w/2    cyl_w/2];
            cyl_world = R * cyl_local + shape_center_world;
            fill(ax, cyl_world(1,:), cyl_world(2,:), shape_color * 0.75, ...
                 'EdgeColor', 'k', 'LineWidth', 1.0);

            % --- LEFT cup: apex attached at -conn_half, rim at far left ---
            x_apex_L = -conn_half;
            x_rim_L  = x_apex_L - cup_d;
            cup_L_x  = x_apex_L - cup_d * (1 - cs);
            cup_L_y  = cup_r * ss;
            cup_L_world = R * [cup_L_x; cup_L_y] + shape_center_world;
            fill(ax, cup_L_world(1,:), cup_L_world(2,:), shape_color, ...
                 'EdgeColor', 'k', 'LineWidth', 1.3);
            % Emphasize the rim (open mouth) on the LEFT
            rim_L = R * [x_rim_L  x_rim_L; -cup_r  cup_r] + shape_center_world;
            line(ax, rim_L(1,:), rim_L(2,:), 'Color', 'k', 'LineWidth', 2.0);

            % --- RIGHT cup: mirror of LEFT ---
            x_apex_R = +conn_half;
            x_rim_R  = x_apex_R + cup_d;
            cup_R_x  = x_apex_R + cup_d * (1 - cs);
            cup_R_y  = cup_r * ss;
            cup_R_world = R * [cup_R_x; cup_R_y] + shape_center_world;
            fill(ax, cup_R_world(1,:), cup_R_world(2,:), shape_color, ...
                 'EdgeColor', 'k', 'LineWidth', 1.3);
            % Emphasize the rim (open mouth) on the RIGHT
            rim_R = R * [x_rim_R  x_rim_R; -cup_r  cup_r] + shape_center_world;
            line(ax, rim_R(1,:), rim_R(2,:), 'Color', 'k', 'LineWidth', 2.0);
    end

    % --- Suspension string (pivot -> top of bob) ---
    str_pts = L2W([0 0; y_str_top y_str_bot]);
    line(ax, str_pts(1,:), str_pts(2,:), ...
         'Color', [0.92 0.92 0.97], 'LineWidth', 1.4);

    % --- Pivot marker (parachute attachment point) ---
    plot(ax, pivot(1), pivot(2), 'o', 'MarkerSize', 5, ...
         'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0.3 0.3 0.3]);
end


function draw_parachute(ax, pivot)
% Domed canopy above the pivot with rigging lines converging to it.
% Drawn fixed (does not rotate with the swinging assembly).
    canopy_radius = 0.36;
    canopy_height = 0.20;
    canopy_y0     = pivot(2);             % canopy base sits at pivot height

    n_arc = 40;
    th = linspace(0, pi, n_arc);
    canopy_x = canopy_radius * cos(th) + pivot(1);
    canopy_y = canopy_y0 + canopy_height * sin(th);

    canopy_color = [0.88 0.32 0.30];
    fill(ax, canopy_x, canopy_y, canopy_color, ...
         'EdgeColor', 'k', 'LineWidth', 1.3, 'FaceAlpha', 0.95);

    % Vertical seam stripes on the canopy
    for x_seam = [-0.20 -0.07 0.07 0.20]
        if abs(x_seam) < canopy_radius
            y_top_seam = canopy_y0 + canopy_height * sqrt(1 - (x_seam/canopy_radius)^2);
            line(ax, [x_seam x_seam] + pivot(1), [canopy_y0 y_top_seam], ...
                 'Color', [0.55 0.18 0.16], 'LineWidth', 0.9);
        end
    end

    % Open base of canopy
    line(ax, [-canopy_radius canopy_radius] + pivot(1), [canopy_y0 canopy_y0], ...
         'Color', 'k', 'LineWidth', 1.3);

    % Rigging lines from canopy edges down to pivot
    n_lines = 6;
    line_xs = linspace(-canopy_radius*0.92, canopy_radius*0.92, n_lines) + pivot(1);
    for k = 1:n_lines
        line(ax, [line_xs(k) pivot(1)], [canopy_y0 pivot(2)], ...
             'Color', [0.92 0.92 0.97 0.55], 'LineWidth', 0.7);
    end
end


function draw_angle_arc(ax, alpha)
    if abs(alpha) < 0.015; return; end
    pivot = pivot_pt();
    arc_r = 0.18;
    n_arc = 30;
    % Arc starts pointing straight DOWN from the pivot (the rest direction
    % of the swinging assembly) and sweeps to the current swing angle.
    arc_angles = linspace(0, alpha, n_arc);
    arc_x = pivot(1) + arc_r * sin(arc_angles);
    arc_y = pivot(2) - arc_r * cos(arc_angles);
    plot(ax, arc_x, arc_y, '-', 'Color', [1 0.85 0.30 0.85], 'LineWidth', 1.7);
    % Small alpha label near the arc midpoint
    mid_angle = alpha / 2;
    lab_r = arc_r + 0.08;
    text(ax, pivot(1) + lab_r*sin(mid_angle), pivot(2) - lab_r*cos(mid_angle), '\alpha', ...
         'Color', [1 0.85 0.30], 'FontSize', 13, 'FontWeight', 'bold');
end


function draw_hud_full(ax, t_now, alpha_deg, shape_label, CD, speed)
% Detailed HUD for single-shape video
    text(ax, -1.18, 1.16, sprintf('t = %5.2f s', t_now), ...
         'Color', [0.7 1.0 0.7], 'FontSize', 13, 'FontName', 'Consolas', ...
         'FontWeight', 'bold');
    text(ax, -1.18, 1.06, sprintf('\\alpha = %+6.1f°', alpha_deg), ...
         'Color', [0.7 1.0 0.7], 'FontSize', 13, 'FontName', 'Consolas', ...
         'FontWeight', 'bold');
    text(ax, 1.18, 1.16, shape_label, ...
         'Color', [1 0.85 0.4], 'FontSize', 14, 'FontWeight', 'bold', ...
         'HorizontalAlignment', 'right');
    text(ax, 1.18, 1.06, sprintf('C_D = %.2f', CD), ...
         'Color', [1 0.85 0.4], 'FontSize', 12, 'FontName', 'Consolas', ...
         'HorizontalAlignment', 'right');
    text(ax, -1.18, -1.18, sprintf('Playback: %d×  real-time', speed), ...
         'Color', [0.7 0.85 1.0], 'FontSize', 10, 'FontName', 'Consolas');
    text(ax, 1.18, -1.18, 'Passive aero damping', ...
         'Color', [0.7 0.85 1.0], 'FontSize', 10, 'FontName', 'Consolas', ...
         'HorizontalAlignment', 'right', 'FontAngle', 'italic');
end


function draw_hud_compact(ax, alpha_deg, shape_label, CD)
% Compact HUD for 2x2 panel
    text(ax, -1.18, 1.18, shape_label, ...
         'Color', [1 0.85 0.4], 'FontSize', 13, 'FontWeight', 'bold');
    text(ax, 1.18, 1.18, sprintf('C_D = %.2f', CD), ...
         'Color', [1 0.85 0.4], 'FontSize', 11, 'FontName', 'Consolas', ...
         'HorizontalAlignment', 'right');
    text(ax, -1.18, 1.06, sprintf('\\alpha = %+5.1f°', alpha_deg), ...
         'Color', [0.7 1.0 0.7], 'FontSize', 11, 'FontName', 'Consolas');
end


function draw_stab_overlay(ax, t_stab, threshold_deg, size_mode)
% Greyed-out overlay + "STABILIZED at t = X.X s" badge.
% size_mode = 'large' (single-shape video) or 'small' (2x2 panel).

    if nargin < 4 || isempty(size_mode); size_mode = 'large'; end

    % Semi-transparent dark overlay covering the whole panel
    patch(ax, [-1.25 1.25 1.25 -1.25], [-1.25 -1.25 1.25 1.25], ...
          [0.04 0.06 0.10], 'FaceAlpha', 0.62, 'EdgeColor', 'none');

    % "STABILIZED" badge background (rounded rectangle approximation)
    if strcmp(size_mode, 'large')
        bw = 0.92;  bh = 0.55;       % badge half-width/half-height
        fs_main = 30; fs_time = 22; fs_sub = 14;
    else
        bw = 0.95;  bh = 0.50;
        fs_main = 22; fs_time = 17; fs_sub = 11;
    end
    patch(ax, [-bw bw bw -bw], [-bh -bh bh bh], ...
          [0.10 0.18 0.30], 'FaceAlpha', 0.85, 'EdgeColor', [0.4 0.9 0.4], ...
          'LineWidth', 2.0);

    % "STABILIZED" main label
    text(ax, 0, 0.28, 'STABILIZED', ...
         'Color', [0.5 1.0 0.5], 'FontSize', fs_main, 'FontWeight', 'bold', ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    % Stabilization time
    text(ax, 0, -0.05, sprintf('at  t = %.1f s', t_stab), ...
         'Color', 'w', 'FontSize', fs_time, 'FontWeight', 'bold', ...
         'FontName', 'Consolas', ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    % Threshold criterion (smaller, italic)
    text(ax, 0, -0.32, sprintf('|\\alpha| < %.1f°  permanently', threshold_deg), ...
         'Color', [0.85 0.92 1.0], 'FontSize', fs_sub, 'FontAngle', 'italic', ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end


function finish_axes(ax)
% Common axes cleanup applied at end of every frame draw.
    axis(ax, 'equal');
    xlim(ax, [-1.25 1.25]);
    ylim(ax, [-1.25 1.25]);
    set(ax, 'Color', 'k', 'XTick', [], 'YTick', [], ...
            'XColor', 'none', 'YColor', 'none', 'Box', 'off');
end
