%% load_trials.m
% Ingests trial CSVs, detects release and stabilization, applies a
% canonical-angle alignment per nominal-amplitude group, and saves
% trials.mat for the analysis script.
%
% Pipeline:
%   1. Held-angle median over first 50 samples (0.1 s at 500 Hz).
%   2. Release at first sample whose deviation from held exceeds
%      max(0.5 deg, 5*sigma+0.30 deg), capped at 1.5 deg, with a
%      sustained-motion confirmation.
%   3. 0.10 s post-release buffer to skip the pin-disengage transient.
%   4. Stabilization at the last peak above 0.5 deg amplitude (Nelson &
%      Olsson 1986; Thomson & Dahleh 1998).
%   5. Sub-degree canonical-angle shift per trial within each nominal
%      group.  A constant offset does not affect any time derivative.
%
% Output: trials.mat, preprocessing_demo.png, alignment_demo.png.

clear; clc;

% --- Parameters ---
RELEASE_BUFFER_S    = 0.10;   % post-release wobble buffer
RELEASE_MIN_DEV_DEG = 0.5;    % min angle deviation to declare release
RELEASE_THR_CAP_DEG = 1.5;    % cap on release threshold
HELD_WINDOW_SAMPLES = 50;     % held-value window
STAB_THRESHOLD_DEG  = 1.0;    % stabilization envelope threshold
DEMO_TRIAL_FILE     = 'trial_20deg_cylinder_01.csv';
ALIGN_DEMO_NOMINAL  = 30;

% --- Paths ---
this_script = mfilename('fullpath');
if isempty(this_script); script_dir = pwd; else; script_dir = fileparts(this_script); end
data_dir       = fullfile(script_dir, 'data', 'pendulum_data');
out_file       = fullfile(script_dir, 'trials.mat');
fig_dir        = fullfile(script_dir, 'figures');
if ~isfolder(fig_dir); mkdir(fig_dir); end
fig_preproc    = fullfile(fig_dir, 'preprocessing_demo.png');
fig_alignment  = fullfile(fig_dir, 'alignment_demo.png');

if ~isfolder(data_dir)
    error('load_trials:noData', ...
        ['Data directory not found:\n  %s\n' ...
         'Edit data_dir at the top of load_trials.m.'], data_dir);
end

% --- Find CSV files ---
files = dir(fullfile(data_dir, 'trial_*.csv'));
nF = numel(files);
if nF == 0
    error('load_trials:emptyDir', 'No trial_*.csv files found in %s', data_dir);
end
fprintf('Found %d CSV files in %s\n', nF, data_dir);

% --- Pre-allocate ---
template = struct( ...
    'shape', '', 'nominal_angle_deg', NaN, 'release_angle_deg', NaN, ...
    'trial_number', '', 'filename', '', 'date', '', 'sample_rate_hz', NaN, ...
    'duration_s', NaN, 'used_for_sysid', false, ...
    't_raw', [], 'theta_raw', [], ...
    'preproc', struct('ok', false, 'reason', '', ...
        'theta_held_rad', NaN, 'noise_std_rad', NaN, ...
        'release_idx', NaN, 'start_idx', NaN, 'stop_idx', NaN, ...
        'release_threshold_rad', NaN, ...
        'canonical_held_rad', NaN, 'angle_shift_rad', NaN), ...
    't', [], 'theta', [], 'theta0_rad', NaN, 'theta_dot0_rad_s', NaN, ...
    'n_samples', 0, 'n_full_cycles', 0);

trials  = repmat(template, nF, 1);
keep    = false(nF, 1);
skipped = 0;

% --- Pass 1: ingest + per-trial preprocessing ---
fprintf('\nPass 1: ingesting and per-trial preprocessing...\n');
for i = 1:nF
    fp = fullfile(files(i).folder, files(i).name);

    meta = parse_header(fp);
    if isempty(meta.shape) || isnan(meta.nominal_angle_deg)
        warning('load_trials:badHeader', '%s: missing/bad header, skipping', files(i).name);
        skipped = skipped + 1; continue;
    end
    try
        T = readtable(fp, 'CommentStyle', '#');
    catch ME
        warning('load_trials:readFail', '%s: %s', files(i).name, ME.message);
        skipped = skipped + 1; continue;
    end
    if ~all(ismember({'time_s','angle_rad'}, T.Properties.VariableNames))
        warning('load_trials:badCols', '%s: missing time_s or angle_rad column', files(i).name);
        skipped = skipped + 1; continue;
    end

    t_raw     = T.time_s;
    theta_raw = T.angle_rad;

    pre = preprocess_trial(t_raw, theta_raw, ...
        RELEASE_MIN_DEV_DEG, RELEASE_THR_CAP_DEG, STAB_THRESHOLD_DEG, ...
        RELEASE_BUFFER_S, HELD_WINDOW_SAMPLES, meta.sample_rate_hz, ...
        meta.nominal_angle_deg);

    if ~pre.ok
        warning('load_trials:preprocFail', '%s: preprocessing failed (%s)', ...
            files(i).name, pre.reason);
    end

    trials(i).shape             = meta.shape;
    trials(i).nominal_angle_deg = meta.nominal_angle_deg;
    trials(i).release_angle_deg = meta.release_angle_deg;
    trials(i).trial_number      = meta.trial_number;
    trials(i).filename          = files(i).name;
    trials(i).date              = meta.date;
    trials(i).sample_rate_hz    = meta.sample_rate_hz;
    trials(i).duration_s        = meta.duration_s;
    trials(i).used_for_sysid    = meta.used_for_sysid;
    trials(i).t_raw             = t_raw;
    trials(i).theta_raw         = theta_raw;
    trials(i).preproc           = pre.diag;       % indices + held value
    keep(i) = true;
end
trials = trials(keep);

% --- Per-group canonical held angle ---
% Excludes failed preproc, sys-ID-flagged trials, and any held value > 5 deg
% from the running median (extreme outliers).
fprintf('\nComputing cross-trial canonical held angles per nominal amplitude...\n');
all_angles    = [trials.nominal_angle_deg];
unique_angles = unique(all_angles);
canonical_held_rad = nan(size(unique_angles));

for g = 1:numel(unique_angles)
    in_group  = (all_angles == unique_angles(g));
    held_vals = arrayfun(@(t) t.preproc.theta_held_rad, trials(in_group));
    ok_mask   = arrayfun(@(t) t.preproc.ok,             trials(in_group));
    sysid_mask= arrayfun(@(t) t.used_for_sysid,         trials(in_group));

    pool_mask = ok_mask & ~sysid_mask;
    pool      = held_vals(pool_mask);
    if isempty(pool)
        pool = held_vals(ok_mask);                       % fallback
    end

    % Robust outlier rejection: drop values more than 5 deg from running median
    if numel(pool) >= 3
        prelim_med = median(pool, 'omitnan');
        keep_pool  = abs(pool - prelim_med)*180/pi < 5;
        if sum(keep_pool) >= 2
            pool = pool(keep_pool);
        end
    end

    canonical_held_rad(g) = median(pool, 'omitnan');
    fprintf('  nominal %3d deg: canonical held = %+7.3f deg  (from %d trials)\n', ...
        unique_angles(g), canonical_held_rad(g)*180/pi, numel(pool));
end

% =====================================================================
% PASS 2: Apply cross-trial shift, pack trimmed window
% =====================================================================
fprintf('\nPass 2: applying per-trial shift to align starts...\n');
max_shift_abs_deg = 0;
big_shift_trials  = {};   % trials with |shift| > 2 deg, for warning
for i = 1:numel(trials)
    g = (unique_angles == trials(i).nominal_angle_deg);
    canonical = canonical_held_rad(g);
    held      = trials(i).preproc.theta_held_rad;
    shift     = canonical - held;
    trials(i).preproc.canonical_held_rad = canonical;
    trials(i).preproc.angle_shift_rad    = shift;

    if abs(shift)*180/pi > 2
        big_shift_trials{end+1, 1} = sprintf( ...
            '  %-40s  held=%+7.3f deg  shift=%+7.3f deg  (sys-ID=%d)', ...
            trials(i).filename, held*180/pi, shift*180/pi, trials(i).used_for_sysid);
    end

    if ~trials(i).preproc.ok
        continue;   % skip packing, but shift is recorded
    end

    start_idx = trials(i).preproc.start_idx;
    stop_idx  = trials(i).preproc.stop_idx;
    t_trim     = trials(i).t_raw(start_idx:stop_idx) - trials(i).t_raw(start_idx);

    % Build trimmed signal from the raw recording, then apply the same
    % sequence of corrections used during preprocessing:
    %   (a) subtract the encoder-zero offset (if any)
    %   (b) sign-flip (if released from the opposite direction)
    %   (c) add the canonical-alignment shift
    theta_segment = trials(i).theta_raw(start_idx:stop_idx);
    theta_segment = theta_segment - trials(i).preproc.encoder_offset_rad;
    if trials(i).preproc.flipped
        theta_segment = -theta_segment;
    end
    theta_trim = theta_segment + shift;

    % Numerical velocity at start (4-sample centered diff)
    if numel(theta_trim) >= 5
        dt_local = mean(diff(t_trim(1:5)));
        thdot0   = (theta_trim(5) - theta_trim(1)) / (4*dt_local);
    else
        thdot0   = 0;
    end

    trials(i).t                = t_trim;
    trials(i).theta            = theta_trim;
    trials(i).theta0_rad       = theta_trim(1);
    trials(i).theta_dot0_rad_s = thdot0;
    trials(i).n_samples        = numel(t_trim);

    if abs(shift)*180/pi > max_shift_abs_deg
        max_shift_abs_deg = abs(shift)*180/pi;
    end
end
fprintf('  max |shift| applied: %.3f deg\n', max_shift_abs_deg);
if ~isempty(big_shift_trials)
    fprintf('\n  Trials with |shift| > 2 deg (likely sys-ID / setup runs):\n');
    for k = 1:numel(big_shift_trials)
        fprintf('%s\n', big_shift_trials{k});
    end
end

% --- Sort and save ---
sort_keys = arrayfun( ...
    @(t) sprintf('%-9s_%03d_%s', t.shape, t.nominal_angle_deg, t.trial_number), ...
    trials, 'UniformOutput', false);
[~, idx] = sort(sort_keys);
trials   = trials(idx);

print_summary(trials);

save(out_file, 'trials', '-v7.3');
fprintf('\nSaved %d trials to %s\n', numel(trials), out_file);

make_preproc_figure(trials, DEMO_TRIAL_FILE, fig_preproc, RELEASE_BUFFER_S);
make_alignment_figure(trials, ALIGN_DEMO_NOMINAL, fig_alignment);


%% Local functions

function meta = parse_header(fp)
    meta = struct( ...
        'shape', '', 'release_angle_deg', NaN, 'nominal_angle_deg', NaN, ...
        'trial_number', '', 'date', '', 'sample_rate_hz', NaN, ...
        'duration_s', NaN, 'used_for_sysid', false);
    fid = fopen(fp, 'r'); if fid < 0; return; end
    cu = onCleanup(@() fclose(fid));
    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line); break; end
        if isempty(line);  continue; end
        if line(1) ~= '#'; break;    end
        c = strtrim(line(2:end));
        if     startsWith(c, 'Nominal angle'); meta.nominal_angle_deg = num_after_colon(c);
        elseif startsWith(c, 'Release angle'); meta.release_angle_deg = num_after_colon(c);
        elseif startsWith(c, 'Sample rate');   meta.sample_rate_hz    = num_after_colon(c);
        elseif startsWith(c, 'Duration');      meta.duration_s        = num_after_colon(c);
        elseif startsWith(c, 'Shape:');        meta.shape        = strtrim(extractAfter(c, 'Shape:'));
        elseif startsWith(c, 'Trial:');        meta.trial_number = strtrim(extractAfter(c, 'Trial:'));
        elseif startsWith(c, 'Date:');         meta.date         = strtrim(extractAfter(c, 'Date:'));
        elseif startsWith(c, 'Used for system ID:')
            v = strtrim(extractAfter(c, 'Used for system ID:'));
            meta.used_for_sysid = strcmpi(v, 'true');
        end
    end
end

function v = num_after_colon(s)
    tok = regexp(s, ':\s*([-\d.]+)', 'tokens', 'once');
    if isempty(tok); v = NaN; else; v = str2double(tok{1}); end
end

% =====================================================================
function [held_idx, held_deg] = find_held_segment(th_deg, nominal_deg, n_min)
% Identify the held plateau, the flat segment of the signal immediately
% before the pendulum is released.  Strategy:
%
%   1. First, look for a long flat plateau within ±5 deg of ±nominal_deg.
%      This is the most physically meaningful match (operator placed pin
%      at the nominal release position).
%   2. If that fails (trials with encoder-zero offsets, or where the
%      operator overshot the target), fall back to the LATEST flat plateau
%      in the first half of the trial.  "Latest" = the plateau closest in
%      time to the release motion (rules out an earlier rest segment from
%      before the pendulum was lifted).  "First half" rules out the
%      post-stabilization tail at the trial's end.
%   3. If even that fails, use the first n_min samples.
%
% Plateau detection: 50-sample sliding-window std < 0.5 deg = "flat".

    n = numel(th_deg);
    win = 50;
    if n < win + 10
        held_idx = 1:min(n_min, n);
        held_deg = median(th_deg(held_idx)); return;
    end

    local_std = zeros(n - win + 1, 1);
    for i = 1:numel(local_std)
        local_std(i) = std(th_deg(i:i+win-1));
    end
    is_flat = local_std < 0.5;

    d = diff([0; is_flat(:); 0]);
    starts = find(d == 1);
    ends   = find(d == -1) - 1;
    if isempty(starts)
        held_idx = 1:min(n_min, n);
        held_deg = median(th_deg(held_idx)); return;
    end
    lengths = ends - starts + 1;

    % Plateau-end indices in the original signal (account for window length)
    plateau_starts = starts;
    plateau_ends   = ends + win - 1;

    % --- Try 1: long plateau within +/-5 deg of +/-nominal -----------
    % Prefer the plateau whose mean is CLOSEST to +/-nominal (not just any
    % near-nominal plateau).  This matters for short low-amplitude trials
    % where the post-stabilization tail (settled at ~0°) also qualifies as
    % "near nominal" but is not the held segment we want.
    plateau_means = arrayfun(@(s,e) median(th_deg(s:e)), plateau_starts, plateau_ends);
    distances     = min(abs(plateau_means - nominal_deg), ...
                        abs(plateau_means + nominal_deg));
    near_nominal  = distances < 5;
    long_enough   = lengths >= n_min;
    cand_a = find(near_nominal & long_enough);
    if ~isempty(cand_a)
        [~, ord] = min(distances(cand_a));    % closest to +/-nominal
        k = cand_a(ord);
        held_idx = plateau_starts(k):plateau_ends(k);
        held_deg = median(th_deg(held_idx)); return;
    end

    % --- Try 2: latest long plateau in first half --------------------
    n_half  = floor(n / 2);
    in_half = plateau_ends < n_half;
    cand_b  = find(in_half & long_enough);
    if ~isempty(cand_b)
        [~, ord] = max(plateau_starts(cand_b));
        k = cand_b(ord);
        held_idx = plateau_starts(k):plateau_ends(k);
        held_deg = median(th_deg(held_idx)); return;
    end

    % --- Try 3: longest plateau in first half (any length) -----------
    if any(in_half)
        cand_c = find(in_half);
        [~, ord] = max(lengths(cand_c));
        k = cand_c(ord);
        held_idx = plateau_starts(k):plateau_ends(k);
        held_deg = median(th_deg(held_idx)); return;
    end

    % --- Final fallback: first n_min samples -------------------------
    held_idx = 1:min(n_min, n);
    held_deg = median(th_deg(held_idx));
end

% =====================================================================
function out = preprocess_trial(t_in, theta_rad_in, rel_min_deg, rel_thr_cap_deg, ...
                                stab_thr_deg, buffer_s, n_held_min, sample_rate_hz, ...
                                nominal_deg)
    out  = struct('ok', false, 'reason', '', 'diag', []);
    diag = struct('ok', false, 'reason', '', ...
                  'theta_held_rad', NaN, 'noise_std_rad', NaN, ...
                  'release_idx', NaN, 'start_idx', NaN, 'stop_idx', NaN, ...
                  'release_threshold_rad', NaN, ...
                  'canonical_held_rad', NaN, 'angle_shift_rad', NaN, ...
                  'flipped', false, 'encoder_offset_rad', 0);

    t  = t_in(:);
    th_rad = theta_rad_in(:);
    th_deg = th_rad * 180/pi;
    if numel(t) < 200 || numel(t) ~= numel(th_rad)
        diag.reason = 'Insufficient samples or mismatched lengths.';
        out.reason  = diag.reason; out.diag = diag; return;
    end

    % --- Step 0: Encoder-zero offset correction --------------------------
    % The long-time MEDIAN of the signal is the gravitational equilibrium
    % position (this holds whether the trial has fully settled or is still
    % oscillating, because a damped oscillation is symmetric about the
    % equilibrium).  When this median is significantly non-zero, the
    % encoder vertical was miscalibrated for that trial's session;
    % subtracting it re-centers the signal so the held plateau lies near
    % +/-nominal as expected.  We only apply correction if |median| > 2°
    % to avoid drifting normal trials by encoder-quantization-level noise.
    n_total = numel(th_deg);
    n_offset_win = max(1000, floor(n_total / 2));
    encoder_offset_deg = 0;
    if n_total >= 200
        offset_seg = th_deg(end-n_offset_win+1:end);
        offset_candidate = median(offset_seg);
        if abs(offset_candidate) > 2.0
            encoder_offset_deg = offset_candidate;
            th_deg = th_deg - encoder_offset_deg;
            th_rad = th_rad - encoder_offset_deg * pi/180;
        end
    end
    diag.encoder_offset_rad = encoder_offset_deg * pi/180;

    % --- Step 1: Held-segment detection ----------------------------------
    % Find the longest near-stationary plateau in the signal (regardless of
    % where it sits on the angle axis).  This handles:
    %   - trials where data acquisition started before the operator lifted
    %     the pendulum to the release angle
    %   - trials with encoder-zero calibration offsets
    %   - trials released from either positive or negative direction
    [held_idx, held_deg] = find_held_segment(th_deg, nominal_deg, n_held_min);
    sd_deg = std(th_deg(held_idx));

    % --- Sign flip: enforce negative held convention ---------------------
    % By experimental convention most trials are released from the negative
    % side (operator places pin on left, theta_held < 0).  A handful were
    % released from the positive side, which produces a mirror-image
    % swing.  Flip the entire signal so all trials have the same sign
    % convention; this is symmetric for the dynamics (a constant sign-flip
    % is just a rotation of the coordinate frame).
    if held_deg > 0
        th_rad   = -th_rad;
        th_deg   = -th_deg;
        held_deg = -held_deg;
        diag.flipped = true;
    end
    diag.theta_held_rad = held_deg * pi/180;
    diag.noise_std_rad  = sd_deg   * pi/180;

    % Release search starts from the END of the held segment, not from
    % sample 1 (which may be in a pre-lift rest segment).
    search_start = held_idx(end);

    % --- Step 2: Release detection ---------------------------------------
    rel_thr_deg = max(rel_min_deg, 5*sd_deg + 0.30);
    rel_thr_deg = min(rel_thr_deg, rel_thr_cap_deg);
    diag.release_threshold_rad = rel_thr_deg * pi/180;

    dev = abs(th_deg - held_deg);
    candidates = find(dev > rel_thr_deg);
    candidates = candidates(candidates > search_start);   % only post-held
    if isempty(candidates)
        diag.reason = sprintf('No sample after held segment exceeds release threshold (%.2f deg).', rel_thr_deg);
        out.reason  = diag.reason; out.diag = diag; return;
    end

    rel_trig = NaN;
    for k = 1:numel(candidates)
        ii = candidates(k);
        j2 = min(numel(th_deg), ii + 50);
        if median(dev(ii:j2)) > 2*rel_thr_deg
            rel_trig = ii; break;
        end
    end
    if isnan(rel_trig)
        diag.reason = 'Release candidate failed sustained-motion check.';
        out.reason  = diag.reason; out.diag = diag; return;
    end

    rel_idx = rel_trig;
    while rel_idx > 1 && abs(th_deg(rel_idx-1) - held_deg) > 0.30
        rel_idx = rel_idx - 1;
    end
    diag.release_idx = rel_idx;

    % --- Step 3: Apply post-release buffer -------------------------------
    if isnan(sample_rate_hz) || sample_rate_hz <= 0
        sample_rate_hz = 1 / median(diff(t));
    end
    buffer_samples = round(buffer_s * sample_rate_hz);
    start_idx = min(numel(t), rel_idx + buffer_samples);
    diag.start_idx = start_idx;

    % --- Step 4: Stabilization detection (envelope-based) ----------------
    %
    % Old peak-based logic had MinPeakProminence = 0.3 deg, which is below
    % the encoder noise floor; late-trial quantization steps were getting
    % detected as "real" peaks and stop_idx ended up at the trial's tail.
    %
    % New approach: take a forward-looking max of |theta - DC| and define
    % stabilization as the first sample after which that forward-window
    % max stays below `stab_thr_deg` for the rest of the trial.  The
    % forward-window requirement prevents brief lulls (e.g. zero
    % crossings) from being mistaken for stabilization.
    th_post = th_deg(rel_idx:end);
    nTail = min(numel(th_post)-1, max(50, round(1/median(diff(t)))));
    DC_late = mean(th_post(end-nTail+1:end));
    th_zc = th_post - DC_late;

    dt_local = median(diff(t));
    fwd_window_samples = max(20, round(1.5 / dt_local));   % look 1.5 s ahead

    % Forward-looking max over the next fwd_window_samples samples.
    % movmax(A, [kb kf]) takes kb back, kf forward.
    fwd_env = movmax(abs(th_zc), [0 fwd_window_samples]);

    % Stabilization = first sample where fwd_env stays below threshold.
    % "Stays below" is automatic with the forward-window definition.
    stable_mask = fwd_env < stab_thr_deg;
    first_stable = find(stable_mask, 1, 'first');

    % Edge cases
    if isempty(first_stable)
        % Never stabilized within the recording -> use trial end
        stab_local = numel(th_post);
    elseif first_stable < 5
        % Triggered immediately (signal never really moved)
        diag.reason = sprintf('Amplitude never exceeded stabilization threshold (%.2f deg).', stab_thr_deg);
        out.reason  = diag.reason; out.diag = diag; return;
    else
        stab_local = first_stable;
    end
    stop_idx = rel_idx + stab_local - 1;
    diag.stop_idx = stop_idx;

    if stop_idx <= start_idx + 50
        diag.reason = 'Trimmed window too short.';
        out.reason  = diag.reason; out.diag = diag; return;
    end

    diag.ok = true;
    out.ok  = true;
    out.diag = diag;
end

% =====================================================================
function print_summary(trials)
    shapes = unique({trials.shape});
    angles = unique([trials.nominal_angle_deg]);
    fprintf('\nTrial-count matrix (rows: shapes, cols: nominal angle [deg]):\n');
    fprintf('  %-9s', '');
    for a = 1:numel(angles); fprintf(' %4d', angles(a)); end
    fprintf('   total\n');
    for s = 1:numel(shapes)
        sn = shapes{s};
        sel = trials(strcmp({trials.shape}, sn));
        sel_ang = [sel.nominal_angle_deg];
        fprintf('  %-9s', sn);
        for a = 1:numel(angles); fprintf(' %4d', sum(sel_ang == angles(a))); end
        fprintf('   %4d\n', numel(sel));
    end
    n_sysid    = sum([trials.used_for_sysid]);
    n_preproc  = sum(arrayfun(@(t) t.preproc.ok, trials));
    fprintf('\nTotal trials: %d  (sys-ID flagged: %d,  preprocessing OK: %d)\n', ...
        numel(trials), n_sysid, n_preproc);
end

% =====================================================================
function make_preproc_figure(trials, demo_filename, out_path, buffer_s)
% Single-trial preprocessing demonstration (full + zoomed release).
    color_measured = [0.00 0.00 0.00];
    color_release  = [0.00 0.55 0.20];
    color_held     = [0.85 0.20 0.15];
    color_buffer   = [0.95 0.65 0.10];
    color_tail     = [0.50 0.50 0.50];
    font_axes      = 14;
    font_legend    = 12;
    font_panel     = 13;

    idx = find(strcmp({trials.filename}, demo_filename), 1, 'first');
    if isempty(idx)
        ok = arrayfun(@(t) t.preproc.ok, trials);
        idx = find(ok, 1, 'first');
        if isempty(idx); warning('load_trials:noDemo', 'No suitable demo trial found.'); return; end
        fprintf('\nDemo: requested %s not found, using %s instead.\n', ...
            demo_filename, trials(idx).filename);
    end
    tr = trials(idx);
    if ~tr.preproc.ok
        warning('load_trials:demoFailed', 'Demo trial %s preprocessing failed.', tr.filename); return;
    end

    t      = tr.t_raw;
    th_deg = tr.theta_raw * 180/pi;
    rel_idx   = tr.preproc.release_idx;
    start_idx = tr.preproc.start_idx;
    stop_idx  = tr.preproc.stop_idx;
    held_deg  = tr.preproc.theta_held_rad * 180/pi;

    t_rel = t(rel_idx); t_start = t(start_idx); t_stop = t(stop_idx);

    fig = figure('Position', [100 100 1150 760], 'Color', 'w');

    % -- Panel (a) -------------------------------------------------------
    ax1 = subplot(2, 1, 1, 'Parent', fig); hold(ax1, 'on');
    yl = [min(th_deg) - 5, max(th_deg) + 8];
    fill(ax1, [t(1) t_rel t_rel t(1)], [yl(1) yl(1) yl(2) yl(2)], color_held, ...
         'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    fill(ax1, [t_rel t_start t_start t_rel], [yl(1) yl(1) yl(2) yl(2)], color_buffer, ...
         'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    fill(ax1, [t_stop t(end) t(end) t_stop], [yl(1) yl(1) yl(2) yl(2)], color_tail, ...
         'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax1, t, th_deg, '-', 'Color', color_measured, 'LineWidth', 1.0, ...
         'DisplayName', 'measured \theta(t)');
    plot(ax1, [t_rel t_rel], yl, '--', 'Color', color_release, 'LineWidth', 1.4, ...
         'DisplayName', 'release');
    plot(ax1, [t_start t_start], yl, '--', 'Color', color_buffer*0.7, 'LineWidth', 1.4, ...
         'DisplayName', sprintf('release + %.2f s (analysis start)', buffer_s));
    plot(ax1, [t_stop t_stop], yl, '--', 'Color', color_release, 'LineWidth', 1.4, ...
         'DisplayName', 'stabilization (analysis end)');
    zoom_t0 = max(t(1),    t_rel - 0.30);
    zoom_t1 = min(t(end),  t_start + 0.50);
    zoom_y0 = held_deg - 8;
    zoom_y1 = max(th_deg(rel_idx:start_idx+200)) + 5;
    plot(ax1, [zoom_t0 zoom_t1 zoom_t1 zoom_t0 zoom_t0], ...
              [zoom_y0 zoom_y0 zoom_y1 zoom_y1 zoom_y0], ...
              ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.0, 'HandleVisibility', 'off');

    xlabel(ax1, '{\it t}  [s]', 'FontSize', font_axes);
    ylabel(ax1, '\theta  [deg]', 'FontSize', font_axes);
    title(ax1, '(a)', 'FontSize', font_panel, 'FontWeight', 'normal');
    set(ax1, 'FontSize', font_axes, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.2);
    grid(ax1, 'off'); xlim(ax1, [t(1) t(end)]); ylim(ax1, yl);

    % -- Panel (b) -------------------------------------------------------
    ax2 = subplot(2, 1, 2, 'Parent', fig); hold(ax2, 'on');
    z_idx = (t >= zoom_t0) & (t <= zoom_t1);
    yl2 = [zoom_y0 zoom_y1];
    fill(ax2, [zoom_t0 t_rel t_rel zoom_t0], [yl2(1) yl2(1) yl2(2) yl2(2)], color_held, ...
         'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    fill(ax2, [t_rel t_start t_start t_rel], [yl2(1) yl2(1) yl2(2) yl2(2)], color_buffer, ...
         'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax2, t(z_idx), th_deg(z_idx), '-o', 'Color', color_measured, ...
         'LineWidth', 1.0, 'MarkerSize', 3, 'MarkerFaceColor', color_measured, ...
         'DisplayName', 'measured (sample-by-sample)');
    plot(ax2, [zoom_t0 zoom_t1], [held_deg held_deg], ':', ...
         'Color', color_held*0.6, 'LineWidth', 1.0, ...
         'DisplayName', sprintf('held value (%.2f°)', held_deg));
    plot(ax2, [t_rel t_rel], yl2, '--', 'Color', color_release, 'LineWidth', 1.6, ...
         'DisplayName', 'release');
    plot(ax2, [t_start t_start], yl2, '--', 'Color', color_buffer*0.7, 'LineWidth', 1.6, ...
         'DisplayName', sprintf('release + %.2f s', buffer_s));
    xlabel(ax2, '{\it t}  [s]', 'FontSize', font_axes);
    ylabel(ax2, '\theta  [deg]', 'FontSize', font_axes);
    title(ax2, '(b)', 'FontSize', font_panel, 'FontWeight', 'normal');
    set(ax2, 'FontSize', font_axes, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.2);
    grid(ax2, 'off'); xlim(ax2, [zoom_t0 zoom_t1]); ylim(ax2, yl2);
    % One-decimal time ticks on panel (b) so we see "2.0" rather than "2"
    xtickformat(ax2, '%.1f');

    try; exportgraphics(fig, out_path, 'Resolution', 200);
    catch; print(fig, out_path, '-dpng', '-r200'); end
    fprintf('Preprocessing demo figure saved to %s\n', out_path);
end

% =====================================================================
function make_alignment_figure(trials, nominal_deg, out_path)
% Cross-trial alignment demonstration.  Top: raw held angles per trial
% (before normalization).  Bottom: trimmed signals at t=0 (after the
% angle_shift has been applied).  Demonstrates the shift moves all
% trials onto a common starting angle.

    % Mechops shape colors (matches mechops_style.m)
    shape_color = struct( ...
        'square',   [0.00 0.45 0.70], ...
        'sphere',   [0.85 0.33 0.10], ...
        'cylinder', [0.47 0.67 0.19], ...
        'bowl',     [0.93 0.69 0.13]);
    font_axes   = 14;
    font_legend = 11;
    font_panel  = 13;

    % Filter in two steps to avoid dimension mismatch between row & column masks
    sel = trials([trials.nominal_angle_deg] == nominal_deg);
    sel = sel(arrayfun(@(t) t.preproc.ok && ~t.used_for_sysid, sel));
    if numel(sel) < 2
        warning('load_trials:noAlign', ...
            'Not enough OK trials at nominal %d deg for alignment demo.', nominal_deg);
        return;
    end

    canonical_deg = sel(1).preproc.canonical_held_rad * 180/pi;

    fig = figure('Position', [100 100 1150 760], 'Color', 'w');

    % --- Top: raw held values per trial (before alignment) ------------
    ax1 = subplot(2, 1, 1, 'Parent', fig); hold(ax1, 'on');
    nT = numel(sel);
    bar_x = 1:nT;
    held_deg     = arrayfun(@(t) t.preproc.theta_held_rad * 180/pi, sel);
    shifts_deg   = arrayfun(@(t) t.preproc.angle_shift_rad * 180/pi, sel);
    labels       = arrayfun(@(t) sprintf('%s/%s', t.shape, t.trial_number), sel, ...
                            'UniformOutput', false);
    % Per-shape legend handles (one bar per shape, used only to populate the legend)
    seen_for_legend = struct();
    for k = 1:nT
        col = shape_color.(sel(k).shape);
        if ~isfield(seen_for_legend, sel(k).shape)
            seen_for_legend.(sel(k).shape) = true;
            bar(ax1, bar_x(k), held_deg(k), 'FaceColor', col, 'EdgeColor', 'none', ...
                'BarWidth', 0.7, 'DisplayName', sel(k).shape);
        else
            bar(ax1, bar_x(k), held_deg(k), 'FaceColor', col, 'EdgeColor', 'none', ...
                'BarWidth', 0.7, 'HandleVisibility', 'off');
        end
    end
    plot(ax1, [0.5 nT+0.5], [canonical_deg canonical_deg], '--', ...
         'Color', [0.3 0.3 0.3], 'LineWidth', 1.5, ...
         'DisplayName', sprintf('canonical = %.3f°', canonical_deg));

    set(ax1, 'XTick', bar_x, 'XTickLabel', labels, 'XTickLabelRotation', 45);
    xlabel(ax1, 'Trial', 'FontSize', font_axes);
    ylabel(ax1, 'Measured held angle, deg', 'FontSize', font_axes);
    title(ax1, '(a)', 'FontSize', font_panel, 'FontWeight', 'normal');
    set(ax1, 'FontSize', font_axes, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.2);
    grid(ax1, 'off');
    legend(ax1, 'Location', 'best', 'FontSize', font_legend, 'Box', 'off');

    % --- Bottom: trimmed signals overlaid (after shift) ---------------
    ax2 = subplot(2, 1, 2, 'Parent', fig); hold(ax2, 'on');
    seen_shapes = {};
    for k = 1:nT
        col   = shape_color.(sel(k).shape);
        t_k   = sel(k).t;
        th_k  = sel(k).theta * 180/pi;   % deg
        if ~ismember(sel(k).shape, seen_shapes)
            seen_shapes{end+1} = sel(k).shape; %#ok<AGROW>
            disp_name = sel(k).shape;
        else
            disp_name = '';
        end
        if isempty(disp_name)
            plot(ax2, t_k, th_k, '-', 'Color', [col 0.55], 'LineWidth', 1.0, ...
                 'HandleVisibility', 'off');
        else
            plot(ax2, t_k, th_k, '-', 'Color', [col 0.55], 'LineWidth', 1.0, ...
                 'DisplayName', disp_name);
        end
    end

    % Mark the canonical starting angle on the y-axis (no text label)
    plot(ax2, [0 0.3], [canonical_deg canonical_deg], ':', ...
         'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'HandleVisibility', 'off');

    xlabel(ax2, 'Time since analysis start, s', 'FontSize', font_axes);
    ylabel(ax2, 'Angle, deg', 'FontSize', font_axes);
    title(ax2, '(b)', 'FontSize', font_panel, 'FontWeight', 'normal');
    set(ax2, 'FontSize', font_axes, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.2);
    grid(ax2, 'off');
    legend(ax2, 'Location', 'southeast', 'FontSize', font_legend, 'Box', 'off');
    xlim(ax2, [0, min(8, max(arrayfun(@(s) s.t(end), sel)))]);

    try; exportgraphics(fig, out_path, 'Resolution', 200);
    catch; print(fig, out_path, '-dpng', '-r200'); end
    fprintf('Alignment demo figure saved to %s\n', out_path);
end
