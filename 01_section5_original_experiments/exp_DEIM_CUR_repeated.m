% =========================================================================
% DEIM-induced CUR: repeated-sketch numerical experiment
%   mean curve + shaded +/- 0.5 s.d. band (narrower than the original 1 s.d.)
% -------------------------------------------------------------------------
% What changed w.r.t. the ORIGINAL active script
%   (1) N independent sketch trials (N = 10~30, here 20). Every curve is the
%       MEAN over trials; shaded bands are +/- 0.5 sample s.d. (switch
%       AGG_MODE to 'median_iqr' for the heavy-tailed alternative).
%   (2) Common random numbers: at each (trial, t) the three subsampled
%       variants share the SAME index set P (a nested P family) and the SAME
%       Gaussian draws; rSVD and gNc share one Gaussian sketch. Hence the
%       difference between two curves can only come from the algorithm
%       structure, not from "a different budget / a luckier random hand".
%   (3) Equal t for psgNc, ssgNc, sgNc; min/max over trials (best/worst case)
%       are printed and exported, so a single lucky draw cannot be mistaken
%       for "implicit regularization".
%   (4) Timing is NOT mixed into the N-trial accuracy loop (optional
%       single-pass timing protocol at the very end, section 6).
%   (5) Algorithm names follow the REVISED manuscript:
%           rSVD | gNc | psgNc | ssgNc | sgNc
%       (old: RSVD / GN-c / PS-GN-c / SS-GN-c / TPS-GN-c). This applies to
%       function names, variable names and the legend.
%   (6) The RGB colours, line styles, line widths and markers of all five
%       curves are EXACTLY the same as in the original script.
%   (7) Error metric unchanged: relative Frobenius norm error
%           ||A - C*U*R||_F / ||A||_F.
%       A mathematically equivalent QR/Pythagorean form is used so that the
%       10000 x 600 dense residual is NOT assembled N_trial x num_t times;
%       a cancellation guard falls back to the original explicit residual,
%       and a one-off check verifies the two agree.
%   (8) Per-matrix oversampling: l = 2 for A_1, 5 for A_2, 10 for A_3.
%       Hence d = k + l and t = alpha*(k + l) are evaluated PER MATRIX, so
%       each subplot has its own t grid, and its title records the l used,
%       e.g. "A_1 (l = 2)". Colours / line styles / widths / markers are
%       left exactly as in the original script.
%
% Output files: deim_cur_stats.csv (center/spread/min/max per method and t)
%               deim_cur_raw_errors.mat (all per-trial errors, l_vec, d_vec,
%               t_vec_all, for re-analysis / reproducibility)
% Requires: generate_test_matrices1.m (unchanged, as in the original script)
% =========================================================================

clear; clc; close all;

%% 1. Parameters
m = 10000; n = 2000;                 % matrix dimensions
k = 30;                              % target rank
l_vec = [10, 10, 10];                 % oversampling: A_1 -> 2, A_2 -> 5, A_3 -> 10
alpha_vec = 5:14;
density = 0.025;

T_GRID_MODE = 'per_matrix';         % 'per_matrix': t = alpha*(k+l_idx), one grid per matrix
                                    % 'common'    : all three subplots share one t grid

N_trial = 20;                       % number of independent sketches (10~30)
seed0   = 1000;                     % trial r uses rng(seed0 + r - 1)
AGG_MODE = 'mean_std';              % 'mean_std' or 'median_iqr'
CHECK_FRO_FORMULA = true;           % one-off check: QR form vs explicit residual
EXPORT_STATS = true;
DO_TIMING   = false;                % separate single-pass timing (see section 6)

d_vec = k + l_vec;                   % [32, 35, 40]
num_t = numel(alpha_vec);            % number of t points is the same for all matrices

% t = alpha*(k+l) now depends on l, hence on the matrix. One t vector per
% subplot. Set T_GRID_MODE = 'common' if you prefer a single shared t axis.
t_vec_all = cell(1, 3);
if strcmpi(T_GRID_MODE, 'common')
    t_common = alpha_vec * max(d_vec);
    for idx = 1:3
        t_vec_all{idx} = t_common;
    end
else
    for idx = 1:3
        t_vec_all{idx} = alpha_vec * d_vec(idx);
    end
end

%% 2. Test matrices (unchanged)
rng(42);
[A1, A2, A3] = generate_test_matrices1(m, n, density);
matrices = {A1, A2, A3};
titles = {'A_1', 'A_2', 'A_3'};     % also used as field names / CSV labels

%% 3. Figure (unchanged size / background)
figure('Name', 'CUR Relative Error Comparison', ...
       'Position', [100, 100, 750, 1000], 'Color', 'w');

% RGB values copied verbatim from the original code -- DO NOT CHANGE
c_rSVD  = [0.00, 0.45, 0.70];
c_gNc   = [0.90, 0.35, 0.40];
c_psgNc = [0.55, 0.90, 0.55];
c_ssgNc = [0.50, 0.95, 0.95];
c_sgNc  = [0.78, 0.63, 0.86];

stat_rows = cell(3 * (2 + 3 * num_t), 7);
srow = 0;
raw = struct();

for idx = 1:3
    A = matrices{idx};
    [mA, nA] = size(A);
    longdim = max(mA, nA);
    normA2 = norm(A, 'fro')^2;      % computed once per matrix

    % ---- quantities that now depend on the matrix through l ----
    l_now = l_vec(idx);             % 2 / 5 / 10
    d_now = d_vec(idx);             % k + l_now = 32 / 35 / 40
    t_vec = t_vec_all{idx};         % alpha * (k + l_now) for THIS subplot
    num_t_now = numel(t_vec);
    t_max = max(t_vec);

    % per-trial errors (baselines have no t, the three variants do)
    err_rSVD  = zeros(N_trial, 1);
    err_gNc   = zeros(N_trial, 1);
    err_psgNc = zeros(N_trial, num_t_now);
    err_ssgNc = zeros(N_trial, num_t_now);
    err_sgNc  = zeros(N_trial, num_t_now);

    %% ---------------------------------------------------------------------
    %% 3.1 N independent sketches. No timing is done inside this loop.
    %% ---------------------------------------------------------------------
    for r = 1:N_trial
        rng(seed0 + r - 1);

        % ---- common random numbers for this trial ----
        % nested P family: increasing t only ADDS indices, so the P's are
        % comparable across t; all three subsampled variants use the same P.
        perm_all    = randperm(longdim, min(t_max, longdim));
        Omega_base  = randn(nA, d_now);                  % shared by rSVD and gNc
        Omega_small = randn(numel(perm_all), d_now);    % psgNc / sgNc: t x d slices
        Omega_long  = randn(longdim, d_now);            % ssgNc

        % ---- baselines (no t freedom) ----
        [U_r, ~, V_r] = rSVD(A, k, l_now, Omega_base);
        err_rSVD(r) = deim_cur_error(A, U_r, V_r, k, normA2);
        [U_g, ~, V_g] = gNc(A, k, l_now, Omega_base);
        err_gNc(r) = deim_cur_error(A, U_g, V_g, k, normA2);

        if CHECK_FRO_FORMULA && idx == 1 && r == 1
            e_expl = deim_cur_error_explicit(A, U_r, V_r, k, sqrt(normA2));
            fprintf('[check] QR-form Fro = %.12e, explicit Fro = %.12e, rel.diff = %.2e\n', ...
                    err_rSVD(r), e_expl, abs(err_rSVD(r) - e_expl) / max(e_expl, eps));
            CHECK_FRO_FORMULA = false;   % check only once
        end

        % ---- subsampled variants: equal t, same P, same Gaussian draws ----
        for i = 1:num_t_now
            tt = min(t_vec(i), numel(perm_all));
            idxi = perm_all(1:tt);
            Om_t = Omega_small(1:tt, :);

            [U_p, ~, V_p] = psgNc(A, k, l_now, tt, idxi, Om_t);
            err_psgNc(r, i) = deim_cur_error(A, U_p, V_p, k, normA2);

            [U_s, ~, V_s] = ssgNc(A, k, l_now, tt, idxi, Omega_long);
            err_ssgNc(r, i) = deim_cur_error(A, U_s, V_s, k, normA2);

            [U_t, ~, V_t] = sgNc(A, k, l_now, tt, idxi, Om_t);
            err_sgNc(r, i) = deim_cur_error(A, U_t, V_t, k, normA2);
        end
    end

    %% ---------------------------------------------------------------------
    %% 3.2 Aggregate over trials: center +/- spread, plus min / max
    %% ---------------------------------------------------------------------
    [mu_rSVD, lo_rSVD, hi_rSVD, sd_rSVD] = aggregate(err_rSVD,   AGG_MODE);
    [mu_gNc,  lo_gNc,  hi_gNc,  sd_gNc]  = aggregate(err_gNc,    AGG_MODE);
    [mu_ps,   lo_ps,   hi_ps,   sd_ps]   = aggregate(err_psgNc, AGG_MODE);
    [mu_ss,   lo_ss,   hi_ss,   sd_ss]   = aggregate(err_ssgNc, AGG_MODE);
    [mu_sg,   lo_sg,   hi_sg,   sd_sg]   = aggregate(err_sgNc,  AGG_MODE);

    % y-axis floor (same "0.7 x min" rule as the original), used to clamp
    % the lower band so that a mean - s.d. < 0 cannot stretch the log axis.
    mu_all = [mu_rSVD(:); mu_gNc(:); mu_ps(:); mu_ss(:); mu_sg(:)];
    mu_all = mu_all(mu_all > 0 & isfinite(mu_all));
    ymin = min(mu_all) * 0.7;
    lo_rSVD = max(lo_rSVD, ymin);  lo_gNc = max(lo_gNc, ymin);
    lo_ps   = max(lo_ps,   ymin);  lo_ss  = max(lo_ss,  ymin);
    lo_sg   = max(lo_sg,   ymin);

    hi_all = [hi_rSVD(:); hi_gNc(:); hi_ps(:); hi_ss(:); hi_sg(:)];
    hi_all = hi_all(hi_all > 0 & isfinite(hi_all));
    ymax = max(mu_rSVD, mu_gNc) * 20;              % original 20x-baseline cap
    ymax = max(ymax, max(hi_all) * 1.05);           % never cut off a band

    %% ---------------------------------------------------------------------
    %% 3.3 Publication-style plot (line styles/widths/colours UNCHANGED)
    %% ---------------------------------------------------------------------
    ax_main = subplot(3, 1, idx);
    hold(ax_main, 'on');
    set(ax_main, 'YScale', 'log');       % before patches, so bands live on log axes

    % shaded +/- 0.5 s.d. (or IQR) bands, drawn first, excluded from legend
    draw_band(ax_main, t_vec, repmat(lo_rSVD, size(t_vec)), repmat(hi_rSVD, size(t_vec)), c_rSVD,  0.12);
    draw_band(ax_main, t_vec, repmat(lo_gNc,  size(t_vec)), repmat(hi_gNc,  size(t_vec)), c_gNc,   0.12);
    draw_band(ax_main, t_vec, lo_ps, hi_ps, c_psgNc, 0.15);
    draw_band(ax_main, t_vec, lo_ss, hi_ss, c_ssgNc, 0.15);
    draw_band(ax_main, t_vec, lo_sg, hi_sg, c_sgNc,  0.15);

    % dynamic curves first, so they do not cover the reference lines
    h3 = semilogy(t_vec, mu_ps, '-s', 'Color', c_psgNc, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
    h4 = semilogy(t_vec, mu_ss, '-d', 'Color', c_ssgNc, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
    h5 = semilogy(t_vec, mu_sg, '-^', 'Color', c_sgNc,  'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');

    % baselines last: horizontal reference lines
    h1 = semilogy(t_vec, repmat(mu_rSVD, size(t_vec)), ':o', 'Color', c_rSVD, 'LineWidth', 1.5);
    h2 = semilogy(t_vec, repmat(mu_gNc,  size(t_vec)), '-v', 'Color', c_gNc,  'LineWidth', 1.5);

    % Parenthetical note = the oversampling used for THIS subplot (and hence
    % for its own t = alpha*(k+l) grid). Font / size / weight are unchanged.
    title(ax_main, sprintf('%s (l = %d)', titles{idx}, l_now), ...
          'FontName', 'Helvetica', 'FontSize', 12, 'FontWeight', 'bold');
    % For the manuscript's \ell notation, replace the two lines above with:
    %   title(ax_main, sprintf('$%s$ ($\\ell=%d$)', titles{idx}, l_now), ...
    %         'Interpreter', 'latex', 'FontSize', 12);
    xlabel(ax_main, 'Subsampling parameter $t$', 'Interpreter', 'latex', 'FontSize', 11);
    ylabel(ax_main, 'Relative CUR Error (F-norm)', 'FontName', 'Helvetica', 'FontSize', 11);

    grid(ax_main, 'on');
    set(ax_main, 'GridColor', [0.85, 0.85, 0.85], 'GridAlpha', 0.6, 'GridLineStyle', ':');
    set(ax_main, 'Box', 'off', 'TickDir', 'out', 'Color', 'w');
    set(ax_main, 'FontName', 'Helvetica', 'FontSize', 10);
    xlim(ax_main, [min(t_vec) - 5, max(t_vec) + 5]);
    ylim(ax_main, [ymin, ymax]);

    % only the names changed; the five legend entries are otherwise identical
    if idx == 1
        lgd = legend([h1, h2, h3, h4, h5], ...
                    {'CUR (rSVD)', 'CUR (gNc)', 'CUR (psgNc)', 'CUR (ssgNc)', 'CUR (sgNc)'}, ...
                    'Orientation', 'horizontal', 'Location', 'northoutside');
        set(lgd, 'Box', 'off', 'Color', 'none', 'FontName', 'Helvetica', 'FontSize', 9);
    end

    %% ---------------------------------------------------------------------
    %% 3.4 Report center / spread / best / worst
    %% ---------------------------------------------------------------------
    fprintf('\n=== %s (l = %d, d = %d, t = %d ... %d) | N = %d independent sketches (%s) ===\n', ...
            titles{idx}, l_now, d_now, t_vec(1), t_vec(end), N_trial, AGG_MODE);
    fprintf('  rSVD   center %.4e  spread %.4e  [min %.3e, max %.3e]\n', ...
            mu_rSVD, sd_rSVD, min(err_rSVD), max(err_rSVD));
    fprintf('  gNc    center %.4e  spread %.4e  [min %.3e, max %.3e]\n', ...
            mu_gNc,  sd_gNc,  min(err_gNc),  max(err_gNc));
    fprintf('  psgNc  t=%3d center %.4e spread %.4e [min %.3e, max %.3e]\n', ...
            t_vec(end), mu_ps(end), sd_ps(end), min(err_psgNc(:,end)), max(err_psgNc(:,end)));
    fprintf('  ssgNc  t=%3d center %.4e spread %.4e [min %.3e, max %.3e]\n', ...
            t_vec(end), mu_ss(end), sd_ss(end), min(err_ssgNc(:,end)), max(err_ssgNc(:,end)));
    fprintf('  sgNc   t=%3d center %.4e spread %.4e [min %.3e, max %.3e]\n', ...
            t_vec(end), mu_sg(end), sd_sg(end), min(err_sgNc(:,end)), max(err_sgNc(:,end)));

    raw.(titles{idx}) = struct('l', l_now, 'd', d_now, 't_vec', t_vec, ...
                               'rSVD', err_rSVD, 'gNc', err_gNc, ...
                               'psgNc', err_psgNc, 'ssgNc', err_ssgNc, ...
                               'sgNc', err_sgNc);
    srow = srow + 1;  stat_rows(srow, :) = {titles{idx}, 'rSVD', NaN, mu_rSVD, sd_rSVD, min(err_rSVD), max(err_rSVD)};
    srow = srow + 1;  stat_rows(srow, :) = {titles{idx}, 'gNc',  NaN, mu_gNc,  sd_gNc,  min(err_gNc),  max(err_gNc)};
    for i = 1:num_t_now
        srow = srow + 1;  stat_rows(srow, :) = {titles{idx}, 'psgNc', t_vec(i), mu_ps(i), sd_ps(i), min(err_psgNc(:,i)), max(err_psgNc(:,i))};
        srow = srow + 1;  stat_rows(srow, :) = {titles{idx}, 'ssgNc', t_vec(i), mu_ss(i), sd_ss(i), min(err_ssgNc(:,i)), max(err_ssgNc(:,i))};
        srow = srow + 1;  stat_rows(srow, :) = {titles{idx}, 'sgNc',  t_vec(i), mu_sg(i), sd_sg(i), min(err_sgNc(:,i)),  max(err_sgNc(:,i))};
    end
end

%% 4. Figure footnote: what the shading means
if strcmpi(AGG_MODE, 'median_iqr')
    band_str = 'median with 25th--75th percentile band';
else
    band_str = 'mean +/- 0.5 s.d.';
end
annotation('textbox', [0.08, 0.008, 0.84, 0.028], ...
    'String', sprintf(['Shaded bands: %s over N = %d independent sketches; ' ...
                       'common P family and Gaussian seed for all algorithms at each t.'], ...
                       band_str, N_trial), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
    'FontSize', 8, 'Color', [0.3, 0.3, 0.3]);

%% 5. Export statistics
if EXPORT_STATS
    % Center/Spread = mean/std (mean_std) or median/IQR (median_iqr)
    stats = cell2table(stat_rows, ...
        'VariableNames', {'Matrix','Algorithm','t','Center','Spread','Min','Max'});
    writetable(stats, 'deim_cur_stats.csv');
    % l_vec / d_vec / t_vec_all record the (now matrix-dependent) experiment
    % protocol. Each raw.(titles{idx}) also stores its own l, d and t_vec.
    save('deim_cur_raw_errors.mat', 'raw', 'stats', 'N_trial', ...
         'k', 'alpha_vec', 'l_vec', 'd_vec', 't_vec_all', 'AGG_MODE');
    fprintf('\nExported: deim_cur_stats.csv, deim_cur_raw_errors.mat\n');
end

%% 6. OPTIONAL: separate single-pass timing protocol
%   Deliberately OUTSIDE the N-trial accuracy loop: the reported runtime is
%   never multiplied by N_trial. For an "equal wall-clock budget" comparison
%   use these numbers with a t-sweep of its own; do not mix it into Figure 4-1.
if DO_TIMING
    % Timed on A_3, hence with A_3's own l and its own t grid.
    A = matrices{3};
    [mA, nA] = size(A);
    longdim = max(mA, nA);
    l_now = l_vec(3);  d_now = d_vec(3);  t_vec = t_vec_all{3};
    t_max = max(t_vec);
    rng(seed0);
    perm_all    = randperm(longdim, min(t_max, longdim));
    Omega_base  = randn(nA, d_now);
    Omega_small = randn(numel(perm_all), d_now);
    Omega_long  = randn(longdim, d_now);
    tt   = t_vec(1);                 % a genuine t from A_3's own grid
    idxi = perm_all(1:tt);
    Om_t = Omega_small(1:tt, :);

    names = {'rSVD', 'gNc', 'psgNc', 'ssgNc', 'sgNc'};
    tm = zeros(5, 1);
    for rep = 1:3
        tic; rSVD(A, k, l_now, Omega_base);                  tm(1) = tm(1) + toc;
        tic; gNc(A, k, l_now, Omega_base);                   tm(2) = tm(2) + toc;
        tic; psgNc(A, k, l_now, tt, idxi, Om_t);             tm(3) = tm(3) + toc;
        tic; ssgNc(A, k, l_now, tt, idxi, Omega_long);       tm(4) = tm(4) + toc;
        tic; sgNc(A, k, l_now, tt, idxi, Om_t);              tm(5) = tm(5) + toc;
    end
    tm = tm / 3;
    fprintf('\nSingle-pass timing on A_3 (l = %d) at t = %d (error evaluation excluded):\n', ...
            l_now, tt);
    for j = 1:5
        fprintf('  %-6s %.4f s\n', names{j}, tm(j));
    end
end

%% =========================================================================
%% Local functions -- names consistent with the revised manuscript
%% =========================================================================

% --- rSVD (Algorithm 2.1) ---
function [U, S, V] = rSVD(A, k, l, Omega)
    if nargin < 4
        Omega = randn(size(A, 2), k + l);
    end
    [Q, ~] = qr(full(A * Omega), 0);
    [W, S, V] = svd(Q' * A, 'econ');
    U = Q * W;
end

% --- gNc (full-precision generalized Nystrom with column sketching) ---
function [U, S, V] = gNc(A, k, l, Omega)
    d = k + l;
    if nargin < 4
        Omega = randn(size(A, 2), d);
    end
    [Omega_r, ~] = qr(full(A * Omega), 0);
    [Omega_c, R_hat] = qr(full(A' * Omega_r), 0);
    [Q, R] = qr(full(A * Omega_c), 0);
    R_hat_T = R_hat';
    [W, S, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
    U = Q * W;
    V = Omega_c * V_svd;
end

% --- psgNc (Primary-Subsampled gNc; old PS-GN-c, Algorithm 4-1) ---
function [U, S, V] = psgNc(A, k, l, t, idx, Omega)
    d = k + l;
    if nargin < 6
        [idx, Omega] = internal_sketch(A, d, t, 'small');
    end
    [m, n] = size(A);
    if m <= n
        As = A(:, idx);
        X = As * Omega;
        [Phi, ~] = qr(full(X), 0);
        Z = A' * Phi;
        [Psi, R] = qr(full(Z), 0);
        W = A * Psi;
        [Q_W, R_W] = qr(full(W), 0);
        [U_m, S, V_m] = svd(R_W * pinv(R') * R', 'econ');
        U = Q_W * U_m;
        V = Psi * V_m;
    else
        As = A(idx, :);
        X = As' * Omega;
        [Phi, ~] = qr(full(X), 0);
        Z = A * Phi;
        [Psi, R] = qr(full(Z), 0);
        W = A' * Psi;
        [Q_W, R_W] = qr(full(W), 0);
        [U_m, S, V_m] = svd(R * pinv(R) * R_W', 'econ');
        U = Psi * U_m;
        V = Q_W * V_m;
    end
end

% --- ssgNc (Secondary-Subsampled gNc; old SS-GN-c, Algorithm 4-2) ---
function [U, S, V] = ssgNc(A, k, l, t, idx, Omega)
    d = k + l;
    if nargin < 6
        [idx, Omega] = internal_sketch(A, d, t, 'long');
    end
    [m, n] = size(A);
    if m <= n
        As = A(:, idx);
        X = A * Omega;                    % Omega: n x d
        [Phi, ~] = qr(full(X), 0);
        Y = As' * Phi;
        [Psi, R_hat] = qr(full(Y), 0);
        Z = As * Psi;
        W = A' * Phi;
        [Q_Z, R_Z] = qr(full(Z), 0);
        [Q_W, R_W] = qr(full(W), 0);
        M = R_Z * (pinv(R_hat') * R_W');
        [U_m, S, V_m] = svd(M, 'econ');
        U = Q_Z * U_m;
        V = Q_W * V_m;
    else
        As = A(idx, :);
        X = A' * Omega;                   % Omega: m x d
        [Phi, ~] = qr(full(X), 0);
        Y = As * Phi;
        [Psi, R_hat] = qr(full(Y), 0);
        Z = A * Phi;
        W = As' * Psi;
        [Q_Z, R_Z] = qr(full(Z), 0);
        [Q_W, R_W] = qr(full(W), 0);
        M = R_Z * (pinv(R_hat) * R_W');
        [U_m, S, V_m] = svd(M, 'econ');
        U = Q_Z * U_m;
        V = Q_W * V_m;
    end
end

% --- sgNc (Unified Two-Pass Subsampled gNc; old TPS-GN-c, Algorithm 4-3) ---
function [U, S, V] = sgNc(A, k, l, t, idx, Omega)
    d = k + l;
    if nargin < 6
        [idx, Omega] = internal_sketch(A, d, t, 'small');
    end
    [m, n] = size(A);
    if m <= n
        As = A(:, idx);
        X = As * Omega;
        [Phi, ~] = qr(full(X), 0);
        Y = As' * Phi;
        [Psi, R_hat] = qr(full(Y), 0);
        Z = As * Psi;
        W = A' * Phi;
        [Q_Z, R_Z] = qr(full(Z), 0);
        [Q_W, R_W] = qr(full(W), 0);
        M = R_Z * (pinv(R_hat') * R_W');
        [U_m, S, V_m] = svd(M, 'econ');
        U = Q_Z * U_m;
        V = Q_W * V_m;
    else
        As = A(idx, :);
        X = As' * Omega;
        [Phi, ~] = qr(full(X), 0);
        Y = As * Phi;
        [Psi, R_hat] = qr(full(Y), 0);
        Z = A * Phi;
        W = As' * Psi;
        [Q_Z, R_Z] = qr(full(Z), 0);
        [Q_W, R_W] = qr(full(W), 0);
        M = R_Z * (pinv(R_hat) * R_W');
        [U_m, S, V_m] = svd(M, 'econ');
        U = Q_Z * U_m;
        V = Q_W * V_m;
    end
end

% Fallback when a function is called without pre-drawn P / Omega
function [idx, Omega] = internal_sketch(A, d, t, kind)
    [m, n] = size(A);
    longdim = max(m, n);
    tt = min(t, longdim);
    idx = randperm(longdim, tt);
    if strcmpi(kind, 'long')
        Omega = randn(longdim, d);
    else
        Omega = randn(tt, d);
    end
end

% --- DEIM ---
function p = deim(U)
    k = size(U, 2);
    p = zeros(k, 1);
    [~, p(1)] = max(abs(U(:, 1)));
    for j = 2:k
        c = U(p(1:j-1), 1:j-1) \ U(p(1:j-1), j);
        r = U(:, j) - U(:, 1:j-1) * c;
        [~, p(j)] = max(abs(r));
    end
end

% --- DEIM-induced CUR error: relative Frobenius norm, QR/Pythagorean form ---
% Let C = Qc*Rc and R' = Qr*Rr (thin QR). With U = C^+ A R^+ one has
%   C*U*R = Qc*M*Qr',  M = Rc*U*Rr',  B = Qc'*A*Qr,
% and the exact identity
%   ||A - Qc*M*Qr'||_F^2 = ||A||_F^2 - ||B||_F^2 + ||M - B||_F^2.
% This avoids forming the dense m x n residual. If the leading difference
% suffers cancellation, fall back to the original explicit computation.
function err_cur = deim_cur_error(A, W, V, k, normA2)
    p = deim(W(:, 1:k));
    q = deim(V(:, 1:k));
    R_mat = A(p, :);
    C = A(:, q);
    U_cur = pinv(full(C)) * A * pinv(full(R_mat));

    [Qc, Rc] = qr(full(C), 0);
    [Qr, Rr] = qr(full(R_mat'), 0);
    B = Qc' * (A * Qr);
    M = Rc * U_cur * Rr';
    res2 = normA2 - norm(B, 'fro')^2 + norm(M - B, 'fro')^2;

    if ~isfinite(res2) || res2 < 1e-10 * normA2
        E = A - C * (U_cur * R_mat);
        res2 = norm(E, 'fro')^2;
    end
    err_cur = sqrt(max(res2, 0)) / sqrt(normA2);
end

% Original explicit residual, kept for the one-off verification
function err_cur = deim_cur_error_explicit(A, W, V, k, norm_A)
    p = deim(W(:, 1:k));
    q = deim(V(:, 1:k));
    R_mat = A(p, :);
    C = A(:, q);
    U_cur = pinv(full(C)) * A * pinv(full(R_mat));
    err_cur = norm(A - C * (U_cur * R_mat), 'fro') / norm_A;
end

% --- aggregation over trials ---
function [center, lo, hi, spread] = aggregate(err, mode)
    if strcmpi(mode, 'median_iqr')
        center = median(err, 1);
        lo = quantile_col(err, 0.25);
        hi = quantile_col(err, 0.75);
        spread = hi - lo;
    else
        center = mean(err, 1);
        spread = std(err, 0, 1);
        lo = center - 0.5 * spread;    % NARROWER shaded band: +/- 0.5 s.d.
        hi = center + 0.5 * spread;    % 'spread' stays the full 1 s.d.
    end
end

% linear-interpolation quantile along dimension 1 (no toolbox needed)
function q = quantile_col(X, p)
    Xs = sort(X, 1);
    N = size(Xs, 1);
    pos = 1 + (N - 1) * p;
    i0 = floor(pos);
    i1 = ceil(pos);
    w = pos - i0;
    q = (1 - w) * Xs(i0, :) + w * Xs(i1, :);
end

% --- shaded band (HandleVisibility off => never enters the legend) ---
function draw_band(ax, x, lo, hi, color, alpha)
    x = x(:)'; lo = lo(:)'; hi = hi(:)';
    lo = max(lo, min(hi) * 1e-12);
    xx = [x, fliplr(x)];
    yy = [lo, fliplr(hi)];
    patch(ax, xx, yy, color, 'EdgeColor', 'none', 'FaceAlpha', alpha, ...
          'HandleVisibility', 'off');
end
