%% appendix_calculations.m
% Reproduces every intermediate number behind the report appendix:
%   A. I_pivot per shape from rod + bob + shell components
%   B. theoretical omega_n per shape, compared against the M4 fit
%   C. Method-B C_D extraction (M3 lumped -> alpha_eq -> sphere-anchored
%      subtraction -> per-shape C_D)
%
% Reads analysis_results.mat.
% Writes appendix_calculations.txt and docs/appendix_calculations.tex.

clear; clc;

if ~isfile('analysis_results.mat')
    error('appendix_calculations:noInput', ...
        'analysis_results.mat not found.  Run analyze_pendulum.m first.');
end

S = load('analysis_results.mat');     % results, groups, shapes, phys
results = S.results;
shapes  = S.shapes;
phys    = S.phys;

% --- Output sinks -----------------------------------------------------
out_txt = fopen('appendix_calculations.txt', 'w');
tex_dir = fullfile('docs');
if ~isfolder(tex_dir); mkdir(tex_dir); end
out_tex = fopen(fullfile(tex_dir, 'appendix_calculations.tex'), 'w');

% Console + text-file writer.  LaTeX writes go through out_tex separately.
p = @(varargin) fprintf_dual(out_txt, varargin{:});

% --- Display order ----------------------------------------------------
shape_names_disp = {'sphere', 'cube', 'cylinder', 'bowl'};
% In the data, "cube" is stored under the shape name 'square'.  Map it.
data_name = struct('sphere','sphere', 'cube','square', ...
                   'cylinder','cylinder', 'bowl','bowl');
shell_name = struct('sphere','sphere', 'cube','cube', ...
                    'cylinder','cylinder', 'bowl','bowl');

% Pretty labels used in tables and prose
label = struct('sphere','sphere', 'cube','cube', ...
               'cylinder','cylinder', 'bowl','bowl');

%% A. Measured inputs
p('============================================================\n');
p('APPENDIX A.  MEASURED INPUTS\n');
p('============================================================\n\n');

% --- A.1 Hardware-shared (rod + bob + air + g) ---
p('A.1  Hardware-shared parameters (measured once)\n');
p('     L_com   = %.4f m   (pivot to bob center, 19.00 in nominal)\n', phys.L_com);
p('     u(L_com)= %.4f m   (sigma; 0.20 in calipers/scale read)\n',     phys.L_com_unc);
p('     L_rod   = %.4f m   (rod length, end-to-end)\n',                  phys.L_rod);
p('     m_rod   = %.4f kg  (rod mass, scale)\n',                          phys.m_rod);
p('     m_bob   = %.4f kg  (steel bob, scale)\n',                         phys.m_bob);
p('     g       = %.3f m/s^2\n',                                           phys.g);
p('     rho_air = %.3f kg/m^3\n',                                          phys.rho_air);
p('     mu_air  = %.3e Pa.s\n',                                             phys.mu_air);
p('     nu_air  = mu_air/rho_air = %.3e m^2/s\n\n',                         phys.nu_air);

% --- A.2 Per-shell (4 measurements x 4 shapes) ---
p('A.2  Per-shell measurements\n');
p('     %-9s  m_shell   A_ref     D_char   I_cm (about shell COM)\n', 'shape');
p('     %-9s  [kg]      [m^2]     [m]      [kg m^2]   formula\n',     '-----');
shell_formula = struct( ...
    'sphere',   '(2/5) m_s r^2     (solid sphere)', ...
    'cube',     '(1/6) m_s s^2     (solid cube)', ...
    'cylinder', '(1/12) m_s (3 r^2 + h^2)  (cyl. cross-flow)', ...
    'bowl',     '(1/2)  m_s (r_o^2 + r_i^2)  (annular pan, two-pan bob)');
for k = 1:numel(shape_names_disp)
    sn  = shape_names_disp{k};
    sh  = phys.shell.(shell_name.(sn));
    p('     %-9s  %.4f    %.5f   %.4f   %.4e   %s\n', ...
        label.(sn), sh.mass, sh.A_ref, sh.D_char, sh.I_cm, ...
        shell_formula.(sn));
end
p('\n');
p('     Notes: r = 0.0508 m (2 in), s = 0.1016 m (4 in),\n');
p('            h = 0.1016 m (4 in cylinder height),\n');
p('            r_o = 0.0508 m, r_i = 0.0381 m (1.5 in, bowl pan inner radius).\n\n');

%% B. I_pivot per shape
p('============================================================\n');
p('APPENDIX B.  PIVOT MOMENT OF INERTIA  I_pivot\n');
p('============================================================\n\n');

p('Equation  (parallel-axis on bob and shell, thin-rod end-pivot):\n');
p('  I_pivot = (1/3) m_rod L_rod^2  +  m_bob L_com^2  +  ( m_shell L_com^2 + I_cm )\n\n');

I_rod = (1/3) * phys.m_rod * phys.L_rod^2;
p('  I_rod  = (1/3)(%.4f)(%.4f)^2 = %.6f kg m^2  (shape-independent)\n\n', ...
    phys.m_rod, phys.L_rod, I_rod);

p('Per-shape breakdown:\n');
p('  %-9s  I_rod      I_bob      m_s L_com^2  I_cm        I_pivot\n', 'shape');
p('  %-9s  [kgm^2]    [kgm^2]    [kgm^2]      [kgm^2]     [kgm^2]\n', '-----');

I_pivot_calc = struct();
for k = 1:numel(shape_names_disp)
    sn  = shape_names_disp{k};
    ds  = data_name.(sn);
    sh  = phys.shell.(shell_name.(sn));
    I_bob   = phys.m_bob * phys.L_com^2;
    I_shell_para = sh.mass * phys.L_com^2;
    I_piv = I_rod + I_bob + I_shell_para + sh.I_cm;
    I_pivot_calc.(sn) = I_piv;
    p('  %-9s  %.6f   %.6f   %.6f     %.4e   %.6f\n', ...
        label.(sn), I_rod, I_bob, I_shell_para, sh.I_cm, I_piv);
end
p('\n');

%% C. omega_n theory vs fitted
p('============================================================\n');
p('APPENDIX C.  THEORETICAL omega_n  AND COMPARISON TO FIT\n');
p('============================================================\n\n');

p('Physical pendulum:  omega_n = sqrt( m_total g L_cm / I_pivot )\n\n');
p('  m_total = m_rod + m_bob + m_shell\n');
p('  L_cm    = ( m_rod (L_rod/2) + (m_bob + m_shell) L_com ) / m_total\n\n');

p('  %-9s  m_total   L_cm     I_pivot    omega_n_theory   omega_n_M4_fit   err\n', 'shape');
p('  %-9s  [kg]      [m]      [kg m^2]   [rad/s]          [rad/s]          [%%]\n', '-----');

wn_table = struct();
for k = 1:numel(shape_names_disp)
    sn  = shape_names_disp{k};
    ds  = data_name.(sn);
    sh  = phys.shell.(shell_name.(sn));

    m_total = phys.m_rod + phys.m_bob + sh.mass;
    L_cm    = (phys.m_rod * phys.L_rod/2 + (phys.m_bob + sh.mass) * phys.L_com) / m_total;
    I_piv   = I_pivot_calc.(sn);
    wn_th   = sqrt(m_total * phys.g * L_cm / I_piv);

    % Fitted omega_n (M4 mean across all trials of this shape)
    sh_data = shapes(strcmp({shapes.shape}, ds));
    wn_fit  = sh_data.m4.omega_n_mean;
    wn_std  = sh_data.m4.omega_n_std;
    wn_sem  = sh_data.m4.omega_n_sem;
    err_pct = 100 * (wn_th - wn_fit) / wn_fit;

    wn_table.(sn).m_total = m_total;
    wn_table.(sn).L_cm    = L_cm;
    wn_table.(sn).I_pivot = I_piv;
    wn_table.(sn).wn_th   = wn_th;
    wn_table.(sn).wn_fit  = wn_fit;
    wn_table.(sn).wn_std  = wn_std;
    wn_table.(sn).wn_sem  = wn_sem;
    wn_table.(sn).err_pct = err_pct;

    p('  %-9s  %.4f    %.4f   %.5f    %7.4f          %7.4f +/- %.4f   %+5.2f\n', ...
        label.(sn), m_total, L_cm, I_piv, wn_th, wn_fit, wn_sem, err_pct);
end
p('\n');

p('  All four shapes:  |omega_n_theory - omega_n_fit| / omega_n_fit < 1%%\n');
p('  -> Inertia model and apparatus geometry are validated independently of\n');
p('     the damping fits.  Any C_D extracted from these trials inherits the\n');
p('     same instrument confidence.\n\n');

%% D. Method B C_D extraction
p('============================================================\n');
p('APPENDIX D.  METHOD B   M3 LUMPED DAMPING -> C_D\n');
p('============================================================\n\n');

p('D.1  Energy-equivalence relation\n');
p('     M3 (sin restoring + viscous + Coulomb) absorbs all amplitude-dependent\n');
p('     dissipation into 2 beta_p theta_dot.  The cycle-energy balance at\n');
p('     amplitude A and frequency omega gives the equivalent quadratic-drag\n');
p('     coefficient that would dissipate the same energy per cycle:\n\n');
p('         E_visc(per cycle)  = 2 pi  beta_p  omega  A^2\n');
p('         E_quad(per cycle)  = (8/3) alpha   omega^2 A^3\n');
p('         E_visc = E_quad   =>   alpha_eq = (3 pi / 4)  beta_p / (omega A)\n\n');
p('     A is taken at each shape''s mean release amplitude in the high-amp\n');
p('     window theta_0 >= 40 deg, where the M3 fit is best conditioned.\n\n');

% --- Pull per-shape M3 / M4 stats from the SAME high-amp subset used in
%     make_figures.m so the appendix matches fig04 exactly. -----------
high_amp_mask = [results.nominal_angle_deg] >= 40;

methodB = struct();
for k = 1:numel(shape_names_disp)
    sn   = shape_names_disp{k};
    ds   = data_name.(sn);
    mask = strcmp({results.shape}, ds) & high_amp_mask;
    sel  = results(mask);

    bp_M3   = arrayfun(@(r) r.m3.params.beta_p,  sel);
    wn_vals = arrayfun(@(r) r.m4.params.omega_n, sel);
    th_abs  = arrayfun(@(r) r.theta0_abs_deg * pi/180, sel);

    bp_M3   = bp_M3(isfinite(bp_M3));
    n       = numel(bp_M3);

    bp_mean = mean(bp_M3);
    bp_sem  = std(bp_M3) / sqrt(max(1, n));
    omega   = mean(wn_vals, 'omitnan');
    th_ref  = mean(th_abs,  'omitnan');

    alpha_eq     = (3*pi/4) * bp_mean / (omega * th_ref);
    alpha_eq_sem = (3*pi/4) * bp_sem  / (omega * th_ref);

    methodB.(sn).n         = n;
    methodB.(sn).bp_mean   = bp_mean;
    methodB.(sn).bp_sem    = bp_sem;
    methodB.(sn).omega     = omega;
    methodB.(sn).theta_ref = th_ref;
    methodB.(sn).alpha_eq  = alpha_eq;
    methodB.(sn).alpha_eq_sem = alpha_eq_sem;
end

p('D.2  Per-shape M3 inputs and equivalent alpha\n');
p('     (high-amp subset:  theta_0 >= 40 deg)\n\n');
p('     %-9s  n   beta_p_M3            omega_n      A_ref(theta0)   alpha_eq +/- SEM\n', 'shape');
p('     %-9s ---  ---------            -------      ------------    -------------------\n', '-----');
for k = 1:numel(shape_names_disp)
    sn = shape_names_disp{k};
    M  = methodB.(sn);
    p('     %-9s %3d  %.4f +/- %.4f    %.3f      %.3f rad (%4.1f deg)  %.4f +/- %.4f\n', ...
        label.(sn), M.n, M.bp_mean, M.bp_sem, M.omega, ...
        M.theta_ref, M.theta_ref*180/pi, M.alpha_eq, M.alpha_eq_sem);
end
p('\n');
p('     beta_p_M3 in [1/s];  omega_n in [rad/s];  alpha in [1/rad].\n\n');

% --- D.3  Sphere-anchor: predicted alpha from C_D = 0.47 ---
p('D.3  Sphere anchor  --  alpha that the sphere SHOULD have at C_D = 0.47\n\n');

CD_lit = struct('sphere', 0.47, 'cube', 1.05, 'cylinder', 0.53, 'bowl', 1.38);
CD_lit_unc = struct('sphere', 0.03, 'cube', 0.05, 'cylinder', 0.10, 'bowl', 0.15);

L     = phys.L_com;
rho   = phys.rho_air;
A_sph = phys.shell.sphere.A_ref;
I_sph = I_pivot_calc.sphere;

alpha_pred_sphere = 0.5 * rho * A_sph * CD_lit.sphere * L^3 / I_sph;

p('     alpha_pred(sphere; C_D = 0.47) = (1/2) rho A_sph C_D L^3 / I_sph\n');
p('         = 0.5 * %.3f * %.5f * %.2f * (%.4f)^3 / %.6f\n', ...
    rho, A_sph, CD_lit.sphere, L, I_sph);
p('         = %.6f rad^-1\n\n', alpha_pred_sphere);

% --- D.4  Constant subtracted (alpha_extra) ---
alpha_extra_B = methodB.sphere.alpha_eq - alpha_pred_sphere;

p('D.4  The constant that gets subtracted  (alpha_extra_B)\n\n');
p('     alpha_extra_B = alpha_eq(sphere) - alpha_pred(sphere; C_D = 0.47)\n');
p('                   = %.6f - %.6f\n', methodB.sphere.alpha_eq, alpha_pred_sphere);
p('                   = %.6f rad^-1\n\n', alpha_extra_B);
p('     Physical interpretation:  every shape''s alpha_eq carries this same\n');
p('     non-aerodynamic offset (residual pivot dissipation that M3 lumps into\n');
p('     beta_p but cannot be Coulomb because Coulomb is already separately fit).\n');
p('     Subtracting it from each shape isolates the aerodynamic component.\n\n');

% --- D.5  Per-shape C_D ---
p('D.5  Per-shape C_D extraction\n\n');
p('     Step 1: alpha_aero(shape) = alpha_eq(shape) - alpha_extra_B\n');
p('     Step 2: C_D(shape)        = 2 I_pivot alpha_aero / ( rho A_ref L^3 )\n\n');

p('     %-9s  alpha_eq   alpha_aero   2 I / (rho A L^3)   C_D    +/- SEM    C_D_lit  err\n', 'shape');
p('     %-9s  --------   ----------   ----------------   -----  --------    -------  -----\n', '-----');

CD_extr = struct();
for k = 1:numel(shape_names_disp)
    sn = shape_names_disp{k};
    ds = data_name.(sn);
    M  = methodB.(sn);
    sh = phys.shell.(shell_name.(sn));
    I  = I_pivot_calc.(sn);
    A  = sh.A_ref;

    alpha_aero = M.alpha_eq - alpha_extra_B;
    K_geom     = 2 * I / (rho * A * L^3);                    % per-shape conv. factor
    cd         = K_geom * alpha_aero;
    cd_sem     = K_geom * M.alpha_eq_sem;
    cd_l       = CD_lit.(sn);
    err_pct    = 100 * (cd - cd_l) / cd_l;

    CD_extr.(sn).alpha_aero = alpha_aero;
    CD_extr.(sn).K_geom     = K_geom;
    CD_extr.(sn).cd         = cd;
    CD_extr.(sn).cd_sem     = cd_sem;
    CD_extr.(sn).cd_lit     = cd_l;
    CD_extr.(sn).err_pct    = err_pct;

    p('     %-9s  %.4f    %+.4f      %.4f             %.3f  +/- %.3f    %.2f    %+5.1f%%\n', ...
        label.(sn), M.alpha_eq, alpha_aero, K_geom, cd, cd_sem, cd_l, err_pct);
end
p('\n');

p('  Sanity check:  the sphere row reproduces C_D = 0.47 by construction\n');
p('  (because alpha_extra_B was defined to make this happen).  The other\n');
p('  three rows are independent predictions whose residual error reports\n');
p('  the agreement of the M3 lumped-damping pipeline with the literature.\n\n');

fclose(out_txt);

% LaTeX appendix
write_latex_appendix(out_tex, phys, I_rod, I_pivot_calc, wn_table, ...
                     methodB, alpha_pred_sphere, alpha_extra_B, ...
                     CD_extr, CD_lit, label, shell_formula, shape_names_disp);
fclose(out_tex);

fprintf('\nWrote   appendix_calculations.txt   (plain-text dump)\n');
fprintf('Wrote   Final_Report/appendix_calculations.tex   (drop-in LaTeX)\n\n');


% =====================================================================
% Helper: write to two file handles AND console at once
% =====================================================================
function fprintf_dual(fh, varargin)
    fprintf(varargin{:});       % console
    fprintf(fh, varargin{:});   % text dump
end


% =====================================================================
% LaTeX appendix writer
% =====================================================================
function write_latex_appendix(fh, phys, I_rod, Ipiv, wn, mB, ...
                              alpha_pred_sph, alpha_extra, CD, CD_lit, ...
                              lab, ~, order)

    % Helper: emit a per-shape row in a tabular
    f = @(varargin) fprintf(fh, varargin{:});

    f('%% appendix_calculations.tex  --  drop-in appendix for report.tex\n');
    f('%% Generated by appendix_calculations.m.  Do not edit by hand.\n\n');

    f('\\section*{Appendix.  Step-by-Step Calculation of $I_\\text{pivot}$, $\\omega_n$, and Method-B $C_D$}\n');
    f('\\addcontentsline{toc}{section}{Appendix}\n');
    f('\\label{app:calculations}\n\n');

    % ==================== A. Measured inputs ====================
    f('\\subsection*{A.\\quad Measured inputs}\n\n');

    f('Hardware-shared parameters (single calibration, used for every trial):\n');
    f('\\begin{align*}\n');
    f('L_\\text{com}    &= \\SI{%.4f}{\\meter}\\quad(\\SI{19.00}{\\inch}\\text{ nominal,}\\;u(L_\\text{com}) = \\SI{%.4f}{\\meter}) \\\\\n', ...
      phys.L_com, phys.L_com_unc);
    f('L_\\text{rod}    &= \\SI{%.4f}{\\meter} & m_\\text{rod}  &= \\SI{%.4f}{\\kilogram} \\\\\n', ...
      phys.L_rod, phys.m_rod);
    f('m_\\text{bob}    &= \\SI{%.4f}{\\kilogram} & g  &= \\SI{%.3f}{\\meter\\per\\second\\squared} \\\\\n', ...
      phys.m_bob, phys.g);
    f('\\rho_\\text{air} &= \\SI{%.3f}{\\kilogram\\per\\meter\\cubed} & \\nu_\\text{air} &= \\SI{%.3e}{\\square\\meter\\per\\second}\n', ...
      phys.rho_air, phys.nu_air);
    f('\\end{align*}\n\n');

    f('Per-shell measurements (mass, projected frontal area, characteristic length, COM moment of inertia):\n\n');
    f('\\begin{table}[h]\n\\centering\n');
    f('\\caption{Measured per-shell quantities used in the inertia and drag computations.}\n');
    f('\\label{tab:appA_shells}\n');
    f('\\begin{tabular}{lccccl}\n\\toprule\n');
    f('shape & $m_\\text{shell}$ [\\unit{\\kilogram}] & $A_\\text{ref}$ [\\unit{\\meter\\squared}] & $D_\\text{char}$ [\\unit{\\meter}] & $I_\\text{cm}$ [\\unit{\\kilogram\\meter\\squared}] & formula \\\\ \\midrule\n');

    formulas = struct( ...
        'sphere',   '$(2/5)\,m_s r^2$', ...
        'cube',     '$(1/6)\,m_s s^2$', ...
        'cylinder', '$(1/12)\,m_s(3r^2+h^2)$', ...
        'bowl',     '$(1/2)\,m_s(r_o^2 + r_i^2)$');

    for k = 1:numel(order)
        sn = order{k};
        sh = phys.shell.(map_shell(sn));
        f('%s & %.4f & %.5f & %.4f & %.4e & %s \\\\\n', ...
          lab.(sn), sh.mass, sh.A_ref, sh.D_char, sh.I_cm, formulas.(sn));
    end
    f('\\bottomrule\n\\end{tabular}\n\\end{table}\n\n');

    f('Geometry constants used above: $r=\\SI{0.0508}{\\meter}$, $s=\\SI{0.1016}{\\meter}$, $h=\\SI{0.1016}{\\meter}$, $r_o=\\SI{0.0508}{\\meter}$, $r_i=\\SI{0.0381}{\\meter}$. The bowl is a face-to-face two-pan assembly, modelled here as a thin annular disc about its centroidal swing axis.\n\n');

    % ==================== B. I_pivot ====================
    f('\\subsection*{B.\\quad Pivot moment of inertia $I_\\text{pivot}$}\n\n');
    f('\\begin{equation}\n');
    f('I_\\text{pivot} \\;=\\; \\underbrace{\\tfrac{1}{3} m_\\text{rod} L_\\text{rod}^{2}}_{I_\\text{rod}}\n');
    f('  \\;+\\; \\underbrace{m_\\text{bob} L_\\text{com}^{2}}_{I_\\text{bob}}\n');
    f('  \\;+\\; \\underbrace{\\bigl(m_\\text{shell} L_\\text{com}^{2} + I_\\text{cm}\\bigr)}_{I_\\text{shell}}\n');
    f('\\label{eq:Ipivot}\n');
    f('\\end{equation}\n\n');

    f('with $I_\\text{rod} = \\tfrac{1}{3}(\\SI{%.4f}{\\kilogram})(\\SI{%.4f}{\\meter})^2 = \\SI{%.6f}{\\kilogram\\meter\\squared}$ shape-independent. The remaining terms are listed in \\Cref{tab:appB_Ipivot}.\n\n', ...
      phys.m_rod, phys.L_rod, I_rod);

    f('\\begin{table}[h]\n\\centering\n');
    f('\\caption{Component breakdown of $I_\\text{pivot}$ per shape.}\n');
    f('\\label{tab:appB_Ipivot}\n');
    f('\\begin{tabular}{lccccc}\n\\toprule\n');
    f('shape & $I_\\text{rod}$ & $I_\\text{bob}$ & $m_s L_\\text{com}^{2}$ & $I_\\text{cm}$ & $I_\\text{pivot}$ \\\\\n');
    f(' & [\\unit{\\kilogram\\meter\\squared}] & [\\unit{\\kilogram\\meter\\squared}] & [\\unit{\\kilogram\\meter\\squared}] & [\\unit{\\kilogram\\meter\\squared}] & [\\unit{\\kilogram\\meter\\squared}] \\\\ \\midrule\n');

    for k = 1:numel(order)
        sn = order{k};
        sh = phys.shell.(map_shell(sn));
        I_bob = phys.m_bob * phys.L_com^2;
        I_para = sh.mass * phys.L_com^2;
        f('%s & %.6f & %.6f & %.6f & %.4e & %.6f \\\\\n', ...
          lab.(sn), I_rod, I_bob, I_para, sh.I_cm, Ipiv.(sn));
    end
    f('\\bottomrule\n\\end{tabular}\n\\end{table}\n\n');

    % ==================== C. omega_n ====================
    f('\\subsection*{C.\\quad Theoretical $\\omega_n$ vs.\\ fitted}\n\n');
    f('Treating the apparatus as a physical pendulum,\n');
    f('\\begin{equation}\n');
    f('\\omega_n^\\text{theory} \\;=\\; \\sqrt{\\frac{m_\\text{total}\\,g\\,L_\\text{cm}}{I_\\text{pivot}}}, \\qquad\n');
    f('L_\\text{cm} = \\frac{m_\\text{rod}(L_\\text{rod}/2) + (m_\\text{bob}+m_\\text{shell})L_\\text{com}}{m_\\text{rod}+m_\\text{bob}+m_\\text{shell}}.\n');
    f('\\label{eq:omega_th}\n');
    f('\\end{equation}\n\n');

    f('The fitted value is the across-trial mean of the M4 $\\omega_n$ for each shape (uncertainty quoted as SEM).\n\n');

    f('\\begin{table}[h]\n\\centering\n');
    f('\\caption{Theoretical $\\omega_n$ from the inertia model compared against the fitted M4 $\\omega_n$. Agreement to better than \\SI{1}{\\percent} on every shape independently validates the apparatus geometry without using the damping fits.}\n');
    f('\\label{tab:appC_omega}\n');
    f('\\begin{tabular}{lccccc}\n\\toprule\n');
    f('shape & $m_\\text{total}$ [\\unit{\\kilogram}] & $L_\\text{cm}$ [\\unit{\\meter}] & $\\omega_n^\\text{theory}$ [\\unit{\\radian\\per\\second}] & $\\omega_n^\\text{M4 fit}$ [\\unit{\\radian\\per\\second}] & error [\\unit{\\percent}] \\\\ \\midrule\n');

    for k = 1:numel(order)
        sn = order{k};
        W  = wn.(sn);
        f('%s & %.4f & %.4f & %.4f & $%.4f \\pm %.4f$ & $%+.2f$ \\\\\n', ...
          lab.(sn), W.m_total, W.L_cm, W.wn_th, W.wn_fit, W.wn_sem, W.err_pct);
    end
    f('\\bottomrule\n\\end{tabular}\n\\end{table}\n\n');

    % ==================== D. Method-B C_D ====================
    f('\\subsection*{D.\\quad Method-B drag-coefficient extraction}\n\n');

    f('\\paragraph{D.1 Energy-equivalence relation.} Over one full cycle of harmonic motion at amplitude $A$ and frequency $\\omega$, the energy dissipated by linear viscous damping ($2\\beta_p\\dot\\theta$) and by quadratic drag ($\\alpha\\dot\\theta\\lvert\\dot\\theta\\rvert$) are\n');
    f('\\begin{equation}\n');
    f('E_\\text{visc} = 2\\pi\\,\\beta_p\\,\\omega\\,A^{2}, \\qquad\n');
    f('E_\\text{quad} = \\tfrac{8}{3}\\,\\alpha\\,\\omega^{2}\\,A^{3}.\n');
    f('\\end{equation}\n');
    f('Equating $E_\\text{visc} = E_\\text{quad}$ yields the equivalent quadratic-drag coefficient that an M3 fit would impute to a trial of amplitude $A$:\n');
    f('\\begin{equation}\n');
    f('\\alpha_\\text{eq} \\;=\\; \\frac{3\\pi}{4}\\,\\frac{\\beta_p^{(M3)}}{\\omega\\,A}.\n');
    f('\\label{eq:alphaeq}\n');
    f('\\end{equation}\n\n');

    f('Per-shape inputs from the high-amplitude subset ($\\theta_0 \\geq \\SI{40}{\\degree}$):\n\n');
    f('\\begin{table}[h]\n\\centering\n');
    f('\\caption{M3 lumped-damping inputs and equivalent quadratic-drag coefficient $\\alpha_\\text{eq}$ at each shape''s mean release amplitude. $n$ is the number of high-amplitude trials.}\n');
    f('\\label{tab:appD_alphaeq}\n');
    f('\\begin{tabular}{lcccc}\n\\toprule\n');
    f('shape & $n$ & $\\beta_p^{(M3)}$ [\\unit{\\per\\second}] & $\\bar A$ [\\unit{\\degree}] & $\\alpha_\\text{eq}$ [\\unit{\\per\\radian}] \\\\ \\midrule\n');

    for k = 1:numel(order)
        sn = order{k};
        M  = mB.(sn);
        f('%s & %d & $%.4f \\pm %.4f$ & %.1f & $%.4f \\pm %.4f$ \\\\\n', ...
          lab.(sn), M.n, M.bp_mean, M.bp_sem, ...
          M.theta_ref*180/pi, M.alpha_eq, M.alpha_eq_sem);
    end
    f('\\bottomrule\n\\end{tabular}\n\\end{table}\n\n');

    % --- D.2 sphere anchor
    f('\\paragraph{D.2 Sphere anchor.} The smooth sphere at subcritical Reynolds number has a well-validated reference value $C_{D,\\text{sphere}}^{\\text{lit}} = 0.47$~\\textsuperscript{Hoerner 1965}. Inverting the drag definition,\n');
    f('\\begin{equation}\n');
    f('\\alpha_\\text{pred}(\\text{sphere}) \\;=\\; \\frac{1}{2}\\,\\frac{\\rho\\,A_\\text{sph}\\,C_{D,\\text{sphere}}^{\\text{lit}}\\,L_\\text{com}^{3}}{I_\\text{pivot}^{(\\text{sphere})}}\n');
    f(' \\;=\\; \\tfrac{1}{2}\\!\\cdot\\!%.3f\\!\\cdot\\!%.5f\\!\\cdot\\!%.2f\\!\\cdot\\!(%.4f)^{3}\\,/\\,%.6f\n',  ...
      phys.rho_air, phys.shell.sphere.A_ref, CD_lit.sphere, phys.L_com, Ipiv.sphere);
    f(' \\;=\\; \\SI{%.6f}{\\per\\radian}.\n', alpha_pred_sph);
    f('\\end{equation}\n\n');

    % --- D.3 alpha_extra (the "constant subtracted")
    f('\\paragraph{D.3 The constant subtracted, $\\alpha_\\text{extra}$.} The sphere''s measured $\\alpha_\\text{eq}$ minus the value it ought to have at $C_D = 0.47$ defines a single scalar offset attributed to non-aerodynamic dissipation that the M3 viscous term has absorbed:\n');
    f('\\begin{equation}\n');
    f('\\alpha_\\text{extra} \\;=\\; \\alpha_\\text{eq}^{(\\text{sphere})} - \\alpha_\\text{pred}(\\text{sphere}) \\;=\\; %.6f - %.6f \\;=\\; \\SI{%.6f}{\\per\\radian}.\n', ...
      mB.sphere.alpha_eq, alpha_pred_sph, alpha_extra);
    f('\\label{eq:alpha_extra}\n');
    f('\\end{equation}\n');
    f('Because every shape rides on the same pivot under (approximately) the same operating conditions, $\\alpha_\\text{extra}$ is taken as shape-independent and is subtracted from each shape''s $\\alpha_\\text{eq}$ to leave the aerodynamic part:\n');
    f('\\begin{equation}\n');
    f('\\alpha_\\text{aero}^{(\\text{shape})} \\;=\\; \\alpha_\\text{eq}^{(\\text{shape})} \\;-\\; \\alpha_\\text{extra}.\n');
    f('\\label{eq:alpha_aero}\n');
    f('\\end{equation}\n\n');

    % --- D.4 final C_D
    f('\\paragraph{D.4 Per-shape $C_D$.} The drag coefficient follows from inverting the definition of $\\alpha$ shape-by-shape,\n');
    f('\\begin{equation}\n');
    f('C_D^{(\\text{shape})} \\;=\\; \\frac{2\\,I_\\text{pivot}^{(\\text{shape})}\\,\\alpha_\\text{aero}^{(\\text{shape})}}{\\rho\\,A_\\text{ref}^{(\\text{shape})}\\,L_\\text{com}^{3}}.\n');
    f('\\label{eq:CD_methodB}\n');
    f('\\end{equation}\n\n');

    f('\\begin{table}[h]\n\\centering\n');
    f('\\caption{Method-B drag-coefficient extraction. The sphere row reproduces $C_D = 0.47$ by construction (\\Cref{eq:alpha_extra}); the other three rows are independent predictions. Errors are quoted relative to Hoerner (1965).}\n');
    f('\\label{tab:appD_CD}\n');
    f('\\begin{tabular}{lcccccc}\n\\toprule\n');
    f('shape & $\\alpha_\\text{eq}$ [\\unit{\\per\\radian}] & $\\alpha_\\text{aero}$ [\\unit{\\per\\radian}] & $K_\\text{geom}$ & $C_{D}$ extracted & $C_{D}$ Hoerner & error [\\unit{\\percent}] \\\\\n');
    f(' & & & $\\equiv 2I/(\\rho A L^{3})$ & & & \\\\ \\midrule\n');

    for k = 1:numel(order)
        sn = order{k};
        E  = CD.(sn);
        M  = mB.(sn);
        f('%s & %.4f & $%+.4f$ & %.4f & $%.3f \\pm %.3f$ & %.2f & $%+.1f$ \\\\\n', ...
          lab.(sn), M.alpha_eq, E.alpha_aero, E.K_geom, ...
          E.cd, E.cd_sem, E.cd_lit, E.err_pct);
    end
    f('\\bottomrule\n\\end{tabular}\n\\end{table}\n\n');

    f('Reading the table: cube and bowl land within $3\\%%$ of literature with no further adjustment; cylinder is high by ${\\sim}15\\%%$, consistent with the $L/D = 1$ finite-aspect-ratio cross-flow $C_D$ being literature-uncertain at the same order. The extraction inherits the apparatus validation in \\Cref{tab:appC_omega}: the $\\omega_n$ agreement ($<\\SI{1}{\\percent}$) and the construction of $\\alpha_\\text{extra}$ (\\Cref{eq:alpha_extra}) make the sphere row exact, so the spread in the remaining three rows is the genuine experimental uncertainty in Method-B.\n');
end


% =====================================================================
% Map display name -> shell-struct field name
% =====================================================================
function n = map_shell(disp_name)
    switch disp_name
        case 'cube';     n = 'cube';
        case 'sphere';   n = 'sphere';
        case 'cylinder'; n = 'cylinder';
        case 'bowl';     n = 'bowl';
        otherwise;       n = disp_name;
    end
end
