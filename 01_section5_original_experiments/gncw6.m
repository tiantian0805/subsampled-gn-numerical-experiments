clear; clc; close all;
rng(42); % 固定随机种子

% 1. 参数设置
m = 10000;       
n = 3000;        
density = 0.025; 
k = 60;          
l = 5;           
t = 300;         

fprintf('正在生成三种不同衰减的稀疏测试矩阵 (A1, A2, A3)...\n');
[A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
matrix_names = {'A1 (Fast Decay)', 'A2 (Medium Decay)', 'A3 (Slow Decay)'};
num_matrices = length(matrices);

% 2. 算法名称配置 (包含 TSVD 用于计算与画图，但不放入图例)
all_algo_names = {'TSVD (Exact Baseline)', 'RSVD', 'GN-c (Alg 3-2)', ...
                  sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
                  sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
                  sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
              
% 用于图例显示的名称（剔除 TSVD）
legend_algo_names = {'RSVD', 'GN-c (Alg 3-2)', ...
                     sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
                     sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
                     sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};

num_algos = length(all_algo_names);
theta_all = zeros(num_matrices, num_algos, k);

% 3. 主夹角计算
for m_idx = 1:num_matrices
    A = matrices{m_idx};
    fprintf('正在计算 %s 的主夹角...\n', matrix_names{m_idx});
    
    [U_full, ~, ~] = svd(A, 'econ');
    U1 = U_full(:, 1:k);
    
    % 获取所有算法的子空间基底 W
    W_tsvd = get_w_tsvd(A, k);
    W_rsvd = get_w_rsvd(A, k, l);
    W_gnc  = get_w_gnc(A, k, l);
    W_ps   = get_w_ps_gnc(A, k, l, t);
    W_ss   = get_w_ss_gnc(A, k, l, t);
    W_tps  = get_w_tps_gnc(A, k, l, t);
    
    % 计算主夹角 (TSVD 与自身计算，理论上全为 0°)
    theta_all(m_idx, 1, :) = compute_principal_angles(W_tsvd, U1);
    theta_all(m_idx, 2, :) = compute_principal_angles(W_rsvd, U1);
    theta_all(m_idx, 3, :) = compute_principal_angles(W_gnc, U1);
    theta_all(m_idx, 4, :) = compute_principal_angles(W_ps, U1);
    theta_all(m_idx, 5, :) = compute_principal_angles(W_ss, U1);
    theta_all(m_idx, 6, :) = compute_principal_angles(W_tps, U1);
end

% 4. 角度区间分配
ang_sec1 = linspace(0, 2*pi/3 - pi/18, k);              
ang_sec2 = linspace(2*pi/3, 4*pi/3 - pi/18, k);          
ang_sec3 = linspace(4*pi/3, 2*pi - pi/18, k);            
spoke_angles_all = [ang_sec1, ang_sec2, ang_sec3, ang_sec1(1)];

% ==================== 构造平滑插值的高密度网格 ====================
k_fine = 350; % 插值密度
ang_sec1_fine = linspace(ang_sec1(1), ang_sec1(end), k_fine);
ang_sec2_fine = linspace(ang_sec2(1), ang_sec2(end), k_fine);
ang_sec3_fine = linspace(ang_sec3(1), ang_sec3(end), k_fine);
spoke_angles_fine = [ang_sec1_fine, ang_sec2_fine, ang_sec3_fine, ang_sec1_fine(1)];

% 5. 绘制图形
figure('Name', 'Unified Tri-Matrix Subspace Principal Angles Radar Plot', ...
       'Color', [1 1 1], 'Position', [100, 80, 950, 850]);

% 6 种算法的配色方案 (保持原脚本的设定不变)
algo_colors = [
    0.10, 0.10, 0.10;  % 1. TSVD 基准 (深黑灰)
    0.00, 0.45, 0.70;  % 2. rSVD (蓝)
    0.90, 0.35, 0.40;  % 3. GN-c (红)
    0.55, 0.90, 0.55;  % 4. PS-GN-c (绿)
    0.50, 0.95, 0.95;  % 5. SS-GN-c (青)
    0.78, 0.63, 0.86;  % 6. TPS-GN-c (紫)
];

% ==================== 样式设计 ====================
% 将 RSVD (第二个元素) 的线型改为 ':'
line_styles  = {'-', ':', '-', '-', '-', '-'};       
line_widths  = [2.0, 1.5, 1.8, 1.8, 1.6, 2.0];         
marker_types = {'none', 'o', 'v', 's', 'd', '^'};  
marker_sizes = [6.0, 6.5, 6.5, 6.5, 6.5, 7.5];

% 将抽稀步长设为 1，展示所有真实计算点
marker_stride = 1; 
marker_idx = 1:marker_stride:length(spoke_angles_all);

h_legend  = zeros(length(legend_algo_names), 1);
h_smooth  = cell(num_algos, 1);
h_markers = cell(num_algos, 1);

legend_idx = 0;

for a_idx = 1:num_algos
    % 提取并转为行向量
    r_a1 = squeeze(theta_all(1, a_idx, :)).';
    r_a2 = squeeze(theta_all(2, a_idx, :)).';
    r_a3 = squeeze(theta_all(3, a_idx, :)).';
    r_all_coarse = [r_a1, r_a2, r_a3, r_a1(1)];
    
    % PCHIP 保形平滑插值
    r_a1_fine = pchip(ang_sec1, r_a1, ang_sec1_fine);
    r_a2_fine = pchip(ang_sec2, r_a2, ang_sec2_fine);
    r_a3_fine = pchip(ang_sec3, r_a3, ang_sec3_fine);
    r_all_fine = [r_a1_fine, r_a2_fine, r_a3_fine, r_a1_fine(1)];
    
    c = algo_colors(a_idx, :);
    
    if a_idx == 1
        % --- TSVD (基准线)：仅绘制曲线与点，不生成图例项 ---
        h_smooth{a_idx} = polarplot(spoke_angles_fine, r_all_fine, ...
            'LineStyle', line_styles{a_idx}, 'Color', c, ...
            'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
        hold on;
        
        if ~strcmp(marker_types{a_idx}, 'none')
            h_markers{a_idx} = polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
                'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
                'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
                'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
                'HandleVisibility', 'off'); 
        end
    else
        % --- 其他算法：创建 Dummy 图例 + 底层平滑曲线 + 表层 Marker ---
        legend_idx = legend_idx + 1;
        
        % 图层 1：Dummy 曲线用于图例展示
        h_legend(legend_idx) = polarplot(NaN, NaN, ...
            'LineStyle', line_styles{a_idx}, 'Color', c, ...
            'LineWidth', line_widths(a_idx), 'Marker', marker_types{a_idx}, ...
            'MarkerSize', marker_sizes(a_idx), 'MarkerEdgeColor', c, ...
            'MarkerFaceColor', 'w', 'DisplayName', legend_algo_names{legend_idx}); 
        hold on;
        
        % 图层 2：底层平滑曲线
        h_smooth{a_idx} = polarplot(spoke_angles_fine, r_all_fine, ...
            'LineStyle', line_styles{a_idx}, 'Color', c, ...
            'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
            
        % 图层 3：表层数据点 Marker
        if ~strcmp(marker_types{a_idx}, 'none')
            h_markers{a_idx} = polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
                'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
                'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
                'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
                'HandleVisibility', 'off'); 
        end
    end
end

% ==================== 图层调序：将 TSVD 理论基准线提至最顶层 ====================
uistack(h_smooth{1}, 'top');

% 6. 绘制扇区边界分割线
max_r = max(theta_all(:)) * 1.15;
if max_r == 0, max_r = 1.0; end % 容错处理
polarplot([0 0], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
polarplot([2*pi/3 2*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
polarplot([4*pi/3 4*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');

% 7. 极坐标轴外观精细化配置
pax = gca;
pax.ThetaZeroLocation = 'top';          
pax.ThetaDir = 'clockwise';             

% 动态计算标签的中间值和末尾值
key_indices = [1, round(k/2), k];
tick_angles = [ang_sec1(key_indices), ang_sec2(key_indices), ang_sec3(key_indices)];

mid_k = round(k/2);
tick_labels = { ...
    'A_1:\theta_1', sprintf('A_1:\\theta_{%d}', mid_k), sprintf('A_1:\\theta_{%d}', k), ...
    'A_2:\theta_1', sprintf('A_2:\\theta_{%d}', mid_k), sprintf('A_2:\\theta_{%d}', k), ...
    'A_3:\theta_1', sprintf('A_3:\\theta_{%d}', mid_k), sprintf('A_3:\\theta_{%d}', k)};

pax.ThetaTick = rad2deg(tick_angles);
pax.ThetaTickLabel = tick_labels;
pax.FontName = 'Helvetica';
pax.FontSize = 9.5;
pax.GridColor = [0.3 0.3 0.3];
pax.GridAlpha = 0.2;
pax.LineWidth = 0.8;
rtickformat('%d°');
rlim([0 max_r]);

text(deg2rad(55),  max_r * 1.08, '\bf{Matrix A_1 (Fast Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.75 0.2 0.2]);
text(deg2rad(175), max_r * 1.08, '\bf{Matrix A_2 (Medium Decay)}', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.6 0.2]);
text(deg2rad(295), max_r * 1.08, '\bf{Matrix A_3 (Slow Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.3 0.75]);

title(sprintf('Subspace Principal Angles Unified Radar Plot (k = %d per matrix)\n[Center: \\theta = 0° (Exact Alignment)]', k), ...
    'FontSize', 12, 'FontWeight', 'bold');

% 图例仅包含除 TSVD 之外的算法
legend(h_legend, legend_algo_names, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9.5, 'Box', 'on');

% =========================================================================
% 算法子函数及主夹角计算 routine
% =========================================================================
function [A1, A2, A3] = generate_test_matrices1(m, n, density)
    if nargin < 1, m = 10000; end
    if nargin < 2, n = 3000; end
    if nargin < 3, density = 0.025; end
    A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
    for j = 1:min(m, n)
        xj = sprand(m, 1, density); yj = sprand(n, 1, density);
        if j <= 20
            c1 = 10000 / (j^2); c2 = 1000 / j; c3 = 100 / (j^0.5);
        else
            c1 = 1 / (j^2); c2 = 1 / j; c3 = 1 / (j^0.5);
        end
        A1 = A1 + c1 * (xj * yj'); A2 = A2 + c2 * (xj * yj'); A3 = A3 + c3 * (xj * yj');
    end
end

function theta_deg = compute_principal_angles(W, U1)
    s = svd(W' * U1);
    s = min(max(s, -1), 1); 
    theta_rad = acos(s);    
    theta_deg = (theta_rad * (180 / pi))'; 
end

% 0. TSVD (截断SVD基准)
function W = get_w_tsvd(A, k)
    [U, ~, ~] = svd(A, 'econ');
    W = U(:, 1:k);
end

% 1. RSVD
function W = get_w_rsvd(A, k, l)
    [~, n] = size(A);
    [Q, ~] = qr(A * randn(n, k + l), 0);
    [U_tilde, ~, ~] = svd(Q' * A, 'econ');
    W = Q * U_tilde(:, 1:k);
end

% 2. GN-c (Alg 3-2)
function W = get_w_gnc(A, k, l)
    d = k + l; [~, n] = size(A);
    [Omega_r, ~] = qr(A * randn(n, d), 0);
    [Omega_c, R_hat] = qr(A' * Omega_r, 0);
    [Q, R] = qr(A * Omega_c, 0);
    [U_tmp, ~, ~] = svd(R * (pinv(R_hat') * R_hat'), 'econ');
    W = Q * U_tmp(:, 1:k);
end

% 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
function W = get_w_ps_gnc(A, k, l, t)
    d = k + l; [m, n] = size(A);
    if m <= n
        t_sub = min(t, n); As = A(:, randperm(n, t_sub));
        X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
        Z = A' * Phi; [Psi, R_hat] = qr(Z, 0);
        W_mat = A * Psi; [Q_W, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_W * (pinv(R_hat') * R_hat'), 'econ'); W = Q_W * U_m(:, 1:k);
    else
        t_sub = min(t, m); As = A(randperm(m, t_sub), :);
        X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
        Z = A * Phi; [Psi, R_hat] = qr(Z, 0);
        W_mat = A' * Psi; [~, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_hat * (pinv(R_hat) * R_W'), 'econ'); W = Psi * U_m(:, 1:k);
    end
end

% 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
function W = get_w_ss_gnc(A, k, l, t)
    d = k + l; [m, n] = size(A);
    if m <= n
        t_sub = min(t, n); As = A(:, randperm(n, t_sub));
        X = A * randn(n, d); [Phi, ~] = qr(X, 0);
        Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
        Z = As * Psi; W_mat = A' * Phi;
        [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
    else
        t_sub = min(t, m); As = A(randperm(m, t_sub), :);
        X = A' * randn(m, d); [Phi, ~] = qr(X, 0);
        Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
        Z = A * Phi; W_mat = As' * Psi;
        [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
    end
end

% 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
function W = get_w_tps_gnc(A, k, l, t)
    d = k + l; [m, n] = size(A);
    if m <= n
        t_sub = min(t, n); As = A(:, randperm(n, t_sub));
        X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
        Y = As' * Phi; [Psi, R_hat] = qr(Y, 0); % 修复了原代码此处变量名未定义的笔误
        Z = As * Psi; W_mat = A' * Phi;
        [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
    else
        t_sub = min(t, m); As = A(randperm(m, t_sub), :);
        X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
        Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
        Z = A * Phi; W_mat = As' * Psi;
        [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
    end
end

% % =========================================================================
% % Unified Tri-Matrix Subspace Principal Angles Radar Plot (MATLAB 2022+)
% % Publication Quality Styling (Smooth Curves & High Contrast)
% % Algorithms: TSVD Baseline, RSVD, GN-c, PS-GN-c, SS-GN-c, TPS-GN-c
% % =========================================================================
% clear; clc; close all;
% rng(42); % 固定随机种子
% 
% % 1. 参数设置
% m = 10000;       
% n = 3000;        
% density = 0.025; 
% k = 30;          
% l = 5;           
% t = 300;         
% 
% fprintf('正在生成三种不同衰减的稀疏测试矩阵 (A1, A2, A3)...\n');
% [A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
% matrix_names = {'A1 (Fast Decay)', 'A2 (Medium Decay)', 'A3 (Slow Decay)'};
% num_matrices = length(matrices);
% 
% % 2. 算法名称配置 (包含 TSVD 用于计算与画图，但不放入图例)
% all_algo_names = {'TSVD (Exact Baseline)', 'RSVD', 'GN-c (Alg 3-2)', ...
%                   sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
%                   sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
%                   sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
%               
% % 用于图例显示的名称（剔除 TSVD）
% legend_algo_names = {'RSVD', 'GN-c (Alg 3-2)', ...
%                      sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
%                      sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
%                      sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
% 
% num_algos = length(all_algo_names);
% theta_all = zeros(num_matrices, num_algos, k);
% 
% % 3. 主夹角计算
% for m_idx = 1:num_matrices
%     A = matrices{m_idx};
%     fprintf('正在计算 %s 的主夹角...\n', matrix_names{m_idx});
%     
%     [U_full, ~, ~] = svd(A, 'econ');
%     U1 = U_full(:, 1:k);
%     
%     % 获取所有算法的子空间基底 W
%     W_tsvd = get_w_tsvd(A, k);
%     W_rsvd = get_w_rsvd(A, k, l);
%     W_gnc  = get_w_gnc(A, k, l);
%     W_ps   = get_w_ps_gnc(A, k, l, t);
%     W_ss   = get_w_ss_gnc(A, k, l, t);
%     W_tps  = get_w_tps_gnc(A, k, l, t);
%     
%     % 计算主夹角 (TSVD 与自身计算，理论上全为 0°)
%     theta_all(m_idx, 1, :) = compute_principal_angles(W_tsvd, U1);
%     theta_all(m_idx, 2, :) = compute_principal_angles(W_rsvd, U1);
%     theta_all(m_idx, 3, :) = compute_principal_angles(W_gnc, U1);
%     theta_all(m_idx, 4, :) = compute_principal_angles(W_ps, U1);
%     theta_all(m_idx, 5, :) = compute_principal_angles(W_ss, U1);
%     theta_all(m_idx, 6, :) = compute_principal_angles(W_tps, U1);
% end
% 
% % 4. 角度区间分配
% ang_sec1 = linspace(0, 2*pi/3 - pi/18, k);              
% ang_sec2 = linspace(2*pi/3, 4*pi/3 - pi/18, k);          
% ang_sec3 = linspace(4*pi/3, 2*pi - pi/18, k);            
% spoke_angles_all = [ang_sec1, ang_sec2, ang_sec3, ang_sec1(1)];
% 
% % ==================== 构造平滑插值的高密度网格 ====================
% k_fine = 150; % 插值密度
% ang_sec1_fine = linspace(ang_sec1(1), ang_sec1(end), k_fine);
% ang_sec2_fine = linspace(ang_sec2(1), ang_sec2(end), k_fine);
% ang_sec3_fine = linspace(ang_sec3(1), ang_sec3(end), k_fine);
% spoke_angles_fine = [ang_sec1_fine, ang_sec2_fine, ang_sec3_fine, ang_sec1_fine(1)];
% 
% % 5. 绘制图形
% figure('Name', 'Unified Tri-Matrix Subspace Principal Angles Radar Plot', ...
%        'Color', [1 1 1], 'Position', [100, 80, 950, 850]);
% 
% % 6 种算法的配色方案 (保持原脚本的设定不变)
% algo_colors = [
%     0.10, 0.10, 0.10;  % 1. TSVD 基准 (深黑灰)
%     0.00, 0.45, 0.70;  % 2. rSVD (蓝)
%     0.90, 0.35, 0.40;  % 3. GN-c (红)
%     0.55, 0.90, 0.55;  % 4. PS-GN-c (绿)
%     0.50, 0.95, 0.95;  % 5. SS-GN-c (青)
%     0.78, 0.63, 0.86;  % 6. TPS-GN-c (紫)
% ];
% 
% % ==================== 样式设计 (保持原脚本设定) ====================
% line_styles  = {'-', '--', '-', '-', '-', '-'};       
% line_widths  = [2.0, 1.5, 1.8, 1.8, 1.6, 2.0];         
% marker_types = {'none', 'o', 'v', 's', 'd', '^'};  
% marker_sizes = [6.0, 6.5, 6.5, 6.5, 6.5, 7.5];
% 
% marker_stride = 3; 
% marker_idx = 1:marker_stride:length(spoke_angles_all);
% 
% h_legend  = zeros(length(legend_algo_names), 1);
% h_smooth  = cell(num_algos, 1);
% h_markers = cell(num_algos, 1);
% 
% legend_idx = 0;
% 
% for a_idx = 1:num_algos
%     % 提取并转为行向量
%     r_a1 = squeeze(theta_all(1, a_idx, :)).';
%     r_a2 = squeeze(theta_all(2, a_idx, :)).';
%     r_a3 = squeeze(theta_all(3, a_idx, :)).';
%     r_all_coarse = [r_a1, r_a2, r_a3, r_a1(1)];
%     
%     % PCHIP 保形平滑插值
%     r_a1_fine = pchip(ang_sec1, r_a1, ang_sec1_fine);
%     r_a2_fine = pchip(ang_sec2, r_a2, ang_sec2_fine);
%     r_a3_fine = pchip(ang_sec3, r_a3, ang_sec3_fine);
%     r_all_fine = [r_a1_fine, r_a2_fine, r_a3_fine, r_a1_fine(1)];
%     
%     c = algo_colors(a_idx, :);
%     
%     if a_idx == 1
%         % --- TSVD (基准线)：仅绘制曲线与点，不生成图例项 ---
%         h_smooth{a_idx} = polarplot(spoke_angles_fine, r_all_fine, ...
%             'LineStyle', line_styles{a_idx}, 'Color', c, ...
%             'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
%         hold on;
%         
%         if ~strcmp(marker_types{a_idx}, 'none')
%             h_markers{a_idx} = polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
%                 'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
%                 'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
%                 'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
%                 'HandleVisibility', 'off'); 
%         end
%     else
%         % --- 其他算法：创建 Dummy 图例 + 底层平滑曲线 + 表层 Marker ---
%         legend_idx = legend_idx + 1;
%         
%         % 图层 1：Dummy 曲线用于图例展示
%         h_legend(legend_idx) = polarplot(NaN, NaN, ...
%             'LineStyle', line_styles{a_idx}, 'Color', c, ...
%             'LineWidth', line_widths(a_idx), 'Marker', marker_types{a_idx}, ...
%             'MarkerSize', marker_sizes(a_idx), 'MarkerEdgeColor', c, ...
%             'MarkerFaceColor', 'w', 'DisplayName', legend_algo_names{legend_idx}); 
%         hold on;
%         
%         % 图层 2：底层平滑曲线
%         h_smooth{a_idx} = polarplot(spoke_angles_fine, r_all_fine, ...
%             'LineStyle', line_styles{a_idx}, 'Color', c, ...
%             'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
%             
%         % 图层 3：表层数据点 Marker
%         if ~strcmp(marker_types{a_idx}, 'none')
%             h_markers{a_idx} = polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
%                 'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
%                 'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
%                 'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
%                 'HandleVisibility', 'off'); 
%         end
%     end
% end
% 
% % ==================== 图层调序：将 TSVD 理论基准线提至最顶层 ====================
% uistack(h_smooth{1}, 'top');
% 
% % 6. 绘制扇区边界分割线
% max_r = max(theta_all(:)) * 1.15;
% if max_r == 0, max_r = 1.0; end % 容错处理
% polarplot([0 0], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% polarplot([2*pi/3 2*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% polarplot([4*pi/3 4*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% 
% % 7. 极坐标轴外观精细化配置
% pax = gca;
% pax.ThetaZeroLocation = 'top';          
% pax.ThetaDir = 'clockwise';             
% key_indices = [1, round(k/2), k];
% tick_angles = [ang_sec1(key_indices), ang_sec2(key_indices), ang_sec3(key_indices)];
% tick_labels = { ...
%     'A_1:\theta_1', 'A_1:\theta_{15}', 'A_1:\theta_{30}', ...
%     'A_2:\theta_1', 'A_2:\theta_{15}', 'A_2:\theta_{30}', ...
%     'A_3:\theta_1', 'A_3:\theta_{15}', 'A_3:\theta_{30}'};
% pax.ThetaTick = rad2deg(tick_angles);
% pax.ThetaTickLabel = tick_labels;
% pax.FontName = 'Helvetica';
% pax.FontSize = 9.5;
% pax.GridColor = [0.3 0.3 0.3];
% pax.GridAlpha = 0.2;
% pax.LineWidth = 0.8;
% rtickformat('%d°');
% rlim([0 max_r]);
% 
% text(deg2rad(55),  max_r * 1.08, '\bf{Matrix A_1 (Fast Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.75 0.2 0.2]);
% text(deg2rad(175), max_r * 1.08, '\bf{Matrix A_2 (Medium Decay)}', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.6 0.2]);
% text(deg2rad(295), max_r * 1.08, '\bf{Matrix A_3 (Slow Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.3 0.75]);
% 
% title(sprintf('Subspace Principal Angles Unified Radar Plot (k = %d per matrix)\n[Center: \\theta = 0° (Exact Alignment)]', k), ...
%     'FontSize', 12, 'FontWeight', 'bold');
% 
% % 图例仅包含除 TSVD 之外的算法
% legend(h_legend, legend_algo_names, ...
%     'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9.5, 'Box', 'on');
% 
% % =========================================================================
% % 算法子函数及主夹角计算 routine
% % =========================================================================
% function [A1, A2, A3] = generate_test_matrices1(m, n, density)
%     if nargin < 1, m = 10000; end
%     if nargin < 2, n = 3000; end
%     if nargin < 3, density = 0.025; end
%     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
%     for j = 1:min(m, n)
%         xj = sprand(m, 1, density); yj = sprand(n, 1, density);
%         if j <= 20
%             c1 = 10000 / (j^2); c2 = 1000 / j; c3 = 100 / (j^0.5);
%         else
%             c1 = 1 / (j^2); c2 = 1 / j; c3 = 1 / (j^0.5);
%         end
%         A1 = A1 + c1 * (xj * yj'); A2 = A2 + c2 * (xj * yj'); A3 = A3 + c3 * (xj * yj');
%     end
% end
% 
% function theta_deg = compute_principal_angles(W, U1)
%     s = svd(W' * U1);
%     s = min(max(s, -1), 1); 
%     theta_rad = acos(s);    
%     theta_deg = (theta_rad * (180 / pi))'; 
% end
% 
% % 0. TSVD (截断SVD基准)
% function W = get_w_tsvd(A, k)
%     [U, ~, ~] = svd(A, 'econ');
%     W = U(:, 1:k);
% end
% 
% % 1. RSVD
% function W = get_w_rsvd(A, k, l)
%     [~, n] = size(A);
%     [Q, ~] = qr(A * randn(n, k + l), 0);
%     [U_tilde, ~, ~] = svd(Q' * A, 'econ');
%     W = Q * U_tilde(:, 1:k);
% end
% 
% % 2. GN-c (Alg 3-2)
% function W = get_w_gnc(A, k, l)
%     d = k + l; [~, n] = size(A);
%     [Omega_r, ~] = qr(A * randn(n, d), 0);
%     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
%     [Q, R] = qr(A * Omega_c, 0);
%     [U_tmp, ~, ~] = svd(R * (pinv(R_hat') * R_hat'), 'econ');
%     W = Q * U_tmp(:, 1:k);
% end
% 
% % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% function W = get_w_ps_gnc(A, k, l, t)
%     d = k + l; [m, n] = size(A);
%     if m <= n
%         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
%         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
%         Z = A' * Phi; [Psi, R_hat] = qr(Z, 0);
%         W_mat = A * Psi; [Q_W, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_W * (pinv(R_hat') * R_hat'), 'econ'); W = Q_W * U_m(:, 1:k);
%     else
%         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
%         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
%         Z = A * Phi; [Psi, R_hat] = qr(Z, 0);
%         W_mat = A' * Psi; [~, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_hat * (pinv(R_hat) * R_W'), 'econ'); W = Psi * U_m(:, 1:k);
%     end
% end
% 
% % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% function W = get_w_ss_gnc(A, k, l, t)
%     d = k + l; [m, n] = size(A);
%     if m <= n
%         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
%         X = A * randn(n, d); [Phi, ~] = qr(X, 0);
%         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
%         Z = As * Psi; W_mat = A' * Phi;
%         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
%     else
%         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
%         X = A' * randn(m, d); [Phi, ~] = qr(X, 0);
%         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
%         Z = A * Phi; W_mat = As' * Psi;
%         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
%     end
% end
% 
% % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% function W = get_w_tps_gnc(A, k, l, t)
%     d = k + l; [m, n] = size(A);
%     if m <= n
%         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
%         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
%         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0); % 保持原样
%         Z = As * Psi; W_mat = A' * Phi;
%         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
%     else
%         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
%         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
%         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
%         Z = A * Phi; W_mat = As' * Psi;
%         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
%     end
% end
% 
% 
% 
% 
% 
% % clear; clc; close all;
% % rng(42); % 固定随机种子
% % 
% % % 1. 参数设置
% % m = 10000;       
% % n = 3000;        
% % density = 0.025; 
% % k = 30;          
% % l = 5;           
% % t = 300;         
% % 
% % fprintf('正在生成三种不同衰减的稀疏测试矩阵 (A1, A2, A3)...\n');
% % [A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% % matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
% % matrix_names = {'A1 (Fast Decay)', 'A2 (Medium Decay)', 'A3 (Slow Decay)'};
% % num_matrices = length(matrices);
% % 
% % % 2. 算法名称配置 (恢复 TSVD 作为绝对基准线，共 6 种算法)
% % algo_names = {'TSVD (Exact Baseline)', 'RSVD', 'GN-c (Alg 3-2)', ...
% %               sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
% %               sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
% %               sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
% % num_algos = length(algo_names);
% % theta_all = zeros(num_matrices, num_algos, k);
% % 
% % % 3. 主夹角计算
% % for m_idx = 1:num_matrices
% %     A = matrices{m_idx};
% %     fprintf('正在计算 %s 的主夹角...\n', matrix_names{m_idx});
% %     
% %     [U_full, ~, ~] = svd(A, 'econ');
% %     U1 = U_full(:, 1:k);
% %     
% %     % 获取所有算法的子空间基底 W
% %     W_tsvd = get_w_tsvd(A, k);
% %     W_rsvd = get_w_rsvd(A, k, l);
% %     W_gnc  = get_w_gnc(A, k, l);
% %     W_ps   = get_w_ps_gnc(A, k, l, t);
% %     W_ss   = get_w_ss_gnc(A, k, l, t);
% %     W_tps  = get_w_tps_gnc(A, k, l, t);
% %     
% %     % 计算主夹角 (TSVD 与自身计算，理论上全为 0°)
% %     theta_all(m_idx, 1, :) = compute_principal_angles(W_tsvd, U1);
% %     theta_all(m_idx, 2, :) = compute_principal_angles(W_rsvd, U1);
% %     theta_all(m_idx, 3, :) = compute_principal_angles(W_gnc, U1);
% %     theta_all(m_idx, 4, :) = compute_principal_angles(W_ps, U1);
% %     theta_all(m_idx, 5, :) = compute_principal_angles(W_ss, U1);
% %     theta_all(m_idx, 6, :) = compute_principal_angles(W_tps, U1);
% % end
% % 
% % % 4. 角度区间分配
% % ang_sec1 = linspace(0, 2*pi/3 - pi/18, k);              
% % ang_sec2 = linspace(2*pi/3, 4*pi/3 - pi/18, k);          
% % ang_sec3 = linspace(4*pi/3, 2*pi - pi/18, k);            
% % spoke_angles_all = [ang_sec1, ang_sec2, ang_sec3, ang_sec1(1)];
% % 
% % % ==================== 构造平滑插值的高密度网格 ====================
% % k_fine = 150; % 插值密度
% % ang_sec1_fine = linspace(ang_sec1(1), ang_sec1(end), k_fine);
% % ang_sec2_fine = linspace(ang_sec2(1), ang_sec2(end), k_fine);
% % ang_sec3_fine = linspace(ang_sec3(1), ang_sec3(end), k_fine);
% % spoke_angles_fine = [ang_sec1_fine, ang_sec2_fine, ang_sec3_fine, ang_sec1_fine(1)];
% % 
% % % 5. 绘制图形
% % figure('Name', 'Unified Tri-Matrix Subspace Principal Angles Radar Plot', ...
% %        'Color', [1 1 1], 'Position', [100, 80, 950, 850]);
% % 
% % % 6 种算法的配色方案 (TSVD 用深黑灰色作为理论界限)
% % algo_colors = [
% %     0.10, 0.10, 0.10;  % 1. TSVD 基准 (深黑灰)
% %     0.00, 0.45, 0.70;  % 2. rSVD (蓝)
% %     0.90, 0.35, 0.40;  % 3. GN-c (红)
% %     0.55, 0.90, 0.55;  % 4. PS-GN-c (绿)
% %     0.50, 0.95, 0.95;  % 5. SS-GN-c (青)
% %     0.78, 0.63, 0.86;  % 6. TPS-GN-c (紫)
% % ];
% % 
% % % ==================== 样式设计 ====================
% % % 按照您的要求：rSVD为虚点虚线('--')，其余GN-c变种为实线('-')，TSVD为加粗实线
% % line_styles  = {'-', '--', '-', '-', '-', '-'};       
% % line_widths  = [2.0, 1.5, 1.8, 1.8, 1.6, 2.0];         
% % marker_types = {'none', 'o', 'v', 's', 'd', '^'};  % TSVD作为圆心基准线可不设marker或设点，这里设为none保持干净
% % marker_sizes = [6.0, 6.5, 6.5, 6.5, 6.5, 7.5];
% % 
% % marker_stride = 3; 
% % marker_idx = 1:marker_stride:length(spoke_angles_all);
% % 
% % h_legend  = zeros(num_algos, 1);
% % h_smooth  = cell(num_algos, 1);
% % h_markers = cell(num_algos, 1);
% % 
% % for a_idx = 1:num_algos
% %     % 提取并转为行向量
% %     r_a1 = squeeze(theta_all(1, a_idx, :)).';
% %     r_a2 = squeeze(theta_all(2, a_idx, :)).';
% %     r_a3 = squeeze(theta_all(3, a_idx, :)).';
% %     r_all_coarse = [r_a1, r_a2, r_a3, r_a1(1)];
% %     
% %     % PCHIP 保形平滑插值
% %     r_a1_fine = pchip(ang_sec1, r_a1, ang_sec1_fine);
% %     r_a2_fine = pchip(ang_sec2, r_a2, ang_sec2_fine);
% %     r_a3_fine = pchip(ang_sec3, r_a3, ang_sec3_fine);
% %     r_all_fine = [r_a1_fine, r_a2_fine, r_a3_fine, r_a1_fine(1)];
% %     
% %     c = algo_colors(a_idx, :);
% %     
% %     % 图层 1：Dummy 曲线用于图例展示
% %     h_legend(a_idx) = polarplot(NaN, NaN, ...
% %         'LineStyle', line_styles{a_idx}, 'Color', c, ...
% %         'LineWidth', line_widths(a_idx), 'Marker', marker_types{a_idx}, ...
% %         'MarkerSize', marker_sizes(a_idx), 'MarkerEdgeColor', c, ...
% %         'MarkerFaceColor', 'w', 'DisplayName', algo_names{a_idx}); 
% %     hold on;
% %     
% %     % 图层 2：底层平滑曲线
% %     h_smooth{a_idx} = polarplot(spoke_angles_fine, r_all_fine, ...
% %         'LineStyle', line_styles{a_idx}, 'Color', c, ...
% %         'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
% %         
% %     % 图层 3：表层数据点 Marker (如果 marker 不是 none)
% %     if ~strcmp(marker_types{a_idx}, 'none')
% %         h_markers{a_idx} = polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
% %             'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
% %             'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
% %             'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
% %             'HandleVisibility', 'off'); 
% %     end
% % end
% % 
% % % ==================== 图层调序：将 TSVD 理论基准线提至最顶层 ====================
% % uistack(h_smooth{1}, 'top');
% % 
% % % 6. 绘制扇区边界分割线
% % max_r = max(theta_all(:)) * 1.15;
% % if max_r == 0, max_r = 1.0; end % 容错处理
% % polarplot([0 0], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % polarplot([2*pi/3 2*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % polarplot([4*pi/3 4*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % 
% % % 7. 极坐标轴外观精细化配置
% % pax = gca;
% % pax.ThetaZeroLocation = 'top';          
% % pax.ThetaDir = 'clockwise';             
% % key_indices = [1, round(k/2), k];
% % tick_angles = [ang_sec1(key_indices), ang_sec2(key_indices), ang_sec3(key_indices)];
% % tick_labels = { ...
% %     'A_1:\theta_1', 'A_1:\theta_{15}', 'A_1:\theta_{30}', ...
% %     'A_2:\theta_1', 'A_2:\theta_{15}', 'A_2:\theta_{30}', ...
% %     'A_3:\theta_1', 'A_3:\theta_{15}', 'A_3:\theta_{30}'};
% % pax.ThetaTick = rad2deg(tick_angles);
% % pax.ThetaTickLabel = tick_labels;
% % pax.FontName = 'Helvetica';
% % pax.FontSize = 9.5;
% % pax.GridColor = [0.3 0.3 0.3];
% % pax.GridAlpha = 0.2;
% % pax.LineWidth = 0.8;
% % rtickformat('%d°');
% % rlim([0 max_r]);
% % 
% % text(deg2rad(55),  max_r * 1.08, '\bf{Matrix A_1 (Fast Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.75 0.2 0.2]);
% % text(deg2rad(175), max_r * 1.08, '\bf{Matrix A_2 (Medium Decay)}', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.6 0.2]);
% % text(deg2rad(295), max_r * 1.08, '\bf{Matrix A_3 (Slow Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.3 0.75]);
% % 
% % title(sprintf('Subspace Principal Angles Unified Radar Plot (k = %d per matrix)\n[Center: \\theta = 0° (Exact Alignment)]', k), ...
% %     'FontSize', 12, 'FontWeight', 'bold');
% % legend(h_legend, algo_names, ...
% %     'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9.5, 'Box', 'on');
% % 
% % % =========================================================================
% % % 算法子函数及主夹角计算 routine
% % % =========================================================================
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 10000; end
% %     if nargin < 2, n = 3000; end
% %     if nargin < 3, density = 0.025; end
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     for j = 1:min(m, n)
% %         xj = sprand(m, 1, density); yj = sprand(n, 1, density);
% %         if j <= 20
% %             c1 = 10000 / (j^2); c2 = 1000 / j; c3 = 100 / (j^0.5);
% %         else
% %             c1 = 1 / (j^2); c2 = 1 / j; c3 = 1 / (j^0.5);
% %         end
% %         A1 = A1 + c1 * (xj * yj'); A2 = A2 + c2 * (xj * yj'); A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % function theta_deg = compute_principal_angles(W, U1)
% %     s = svd(W' * U1);
% %     s = min(max(s, -1), 1); 
% %     theta_rad = acos(s);    
% %     theta_deg = (theta_rad * (180 / pi))'; 
% % end
% % 
% % % 0. TSVD (截断SVD基准)
% % function W = get_w_tsvd(A, k)
% %     [U, ~, ~] = svd(A, 'econ');
% %     W = U(:, 1:k);
% % end
% % 
% % % 1. RSVD
% % function W = get_w_rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [U_tilde, ~, ~] = svd(Q' * A, 'econ');
% %     W = Q * U_tilde(:, 1:k);
% % end
% % 
% % % 2. GN-c (Alg 3-2)
% % function W = get_w_gnc(A, k, l)
% %     d = k + l; [~, n] = size(A);
% %     [Omega_r, ~] = qr(A * randn(n, d), 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     [U_tmp, ~, ~] = svd(R * (pinv(R_hat') * R_hat'), 'econ');
% %     W = Q * U_tmp(:, 1:k);
% % end
% % 
% % % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % function W = get_w_ps_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi; [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A * Psi; [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W * (pinv(R_hat') * R_hat'), 'econ'); W = Q_W * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Z = A * Phi; [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A' * Psi; [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_hat * (pinv(R_hat) * R_W'), 'econ'); W = Psi * U_m(:, 1:k);
% %     end
% % end
% % 
% % % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % function W = get_w_ss_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = A * randn(n, d); [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = As * Psi; W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = A' * randn(m, d); [Phi, ~] = qr(X, 0);
% %         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi; W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     end
% % end
% % 
% % % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % function W = get_w_tps_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = As * Psi; W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi; W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     end
% % end
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% % clear; clc; close all;
% % rng(42); % 固定随机种子
% % 
% % % 1. 参数设置
% % m = 10000;       
% % n = 3000;        
% % density = 0.025; 
% % k = 30;          
% % l = 5;           
% % t = 300;         
% % 
% % fprintf('正在生成三种不同衰减的稀疏测试矩阵 (A1, A2, A3)...\n');
% % [A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% % matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
% % matrix_names = {'A1 (Fast Decay)', 'A2 (Medium Decay)', 'A3 (Slow Decay)'};
% % num_matrices = length(matrices);
% % 
% % % 加入 TSVD 作为理论基线 (前缀为 TSVD)
% % algo_names = {'TSVD (Exact Baseline)', 'RSVD', 'GN-c (Alg 3-2)', ...
% %               sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
% %               sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
% %               sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
% % num_algos = length(algo_names);
% % 
% % theta_all = zeros(num_matrices, num_algos, k);
% % 
% % for m_idx = 1:num_matrices
% %     A = matrices{m_idx};
% %     fprintf('正在计算 %s 的主夹角...\n', matrix_names{m_idx});
% %     
% %     [U_full, ~, ~] = svd(A, 'econ');
% %     U1 = U_full(:, 1:k);
% %     
% %     % 依次获取子空间基底 W
% %     W_tsvd = get_w_tsvd(A, k);
% %     W_rsvd = get_w_rsvd(A, k, l);
% %     W_gnc  = get_w_gnc(A, k, l);
% %     W_ps   = get_w_ps_gnc(A, k, l, t);
% %     W_ss   = get_w_ss_gnc(A, k, l, t);
% %     W_tps  = get_w_tps_gnc(A, k, l, t);
% %     
% %     % 计算主夹角
% %     theta_all(m_idx, 1, :) = compute_principal_angles(W_tsvd, U1);
% %     theta_all(m_idx, 2, :) = compute_principal_angles(W_rsvd, U1);
% %     theta_all(m_idx, 3, :) = compute_principal_angles(W_gnc, U1);
% %     theta_all(m_idx, 4, :) = compute_principal_angles(W_ps, U1);
% %     theta_all(m_idx, 5, :) = compute_principal_angles(W_ss, U1);
% %     theta_all(m_idx, 6, :) = compute_principal_angles(W_tps, U1);
% % end
% % 
% % % 5. 角度区间分配
% % ang_sec1 = linspace(0, 2*pi/3 - pi/18, k);              
% % ang_sec2 = linspace(2*pi/3, 4*pi/3 - pi/18, k);          
% % ang_sec3 = linspace(4*pi/3, 2*pi - pi/18, k);            
% % spoke_angles_all = [ang_sec1, ang_sec2, ang_sec3, ang_sec1(1)];
% % 
% % % ==================== 构造平滑插值的高密度网格 ====================
% % k_fine = 150; % 插值密度
% % ang_sec1_fine = linspace(ang_sec1(1), ang_sec1(end), k_fine);
% % ang_sec2_fine = linspace(ang_sec2(1), ang_sec2(end), k_fine);
% % ang_sec3_fine = linspace(ang_sec3(1), ang_sec3(end), k_fine);
% % spoke_angles_fine = [ang_sec1_fine, ang_sec2_fine, ang_sec3_fine, ang_sec1_fine(1)];
% % 
% % % 6. 绘制图形
% % figure('Name', 'Unified Tri-Matrix Subspace Principal Angles Radar Plot', ...
% %        'Color', [1 1 1], 'Position', [100, 80, 950, 850]);
% % 
% % % 6 种算法高对比度 RGB 配色 (包含黑色的 TSVD 基准线)
% % algo_colors = [
% %     0.15, 0.15, 0.15;  % 1. TSVD 基准 (深灰/黑色)
% %     0.00, 0.45, 0.70;  % 2. RSVD (蓝)
% %     0.90, 0.35, 0.40;  % 3. GN-c (红)
% %     0.10, 0.65, 0.30;  % 4. PS-GN-c (绿)
% %     0.85, 0.55, 0.10;  % 5. SS-GN-c (橙/黄)
% %     0.45, 0.45, 0.85;  % 6. TPS-GN-c (紫)
% % ];
% % 
% % % ==================== 样式增强设计 ====================
% % line_styles  = {'--', '-', ':', '-.', '--', '-'};       
% % line_widths  = [1.5, 1.2, 1.8, 1.8, 1.6, 2.0];         
% % marker_types = {'s', 'o', '*', 'd', 'h', '<'};         
% % marker_sizes = [6.0, 6.5, 6.5, 6.5, 6.5, 7.5];
% % 
% % marker_stride = 3; 
% % marker_idx = 1:marker_stride:length(spoke_angles_all);
% % h_lines = zeros(num_algos, 1);
% % 
% % for a_idx = 1:num_algos
% %     % 提取并转为行向量
% %     r_a1 = squeeze(theta_all(1, a_idx, :)).';
% %     r_a2 = squeeze(theta_all(2, a_idx, :)).';
% %     r_a3 = squeeze(theta_all(3, a_idx, :)).';
% %     r_all_coarse = [r_a1, r_a2, r_a3, r_a1(1)];
% %     
% %     % PCHIP 保形平滑插值 (防止曲线摆动过冲)
% %     r_a1_fine = pchip(ang_sec1, r_a1, ang_sec1_fine);
% %     r_a2_fine = pchip(ang_sec2, r_a2, ang_sec2_fine);
% %     r_a3_fine = pchip(ang_sec3, r_a3, ang_sec3_fine);
% %     r_all_fine = [r_a1_fine, r_a2_fine, r_a3_fine, r_a1_fine(1)];
% %     
% %     c = algo_colors(a_idx, :);
% %     
% %     % 图层 1：Dummy 曲线用于完美图例
% %     h_lines(a_idx) = polarplot(NaN, NaN, ...
% %         'LineStyle', line_styles{a_idx}, 'Color', c, ...
% %         'LineWidth', line_widths(a_idx), 'Marker', marker_types{a_idx}, ...
% %         'MarkerSize', marker_sizes(a_idx), 'MarkerEdgeColor', c, ...
% %         'MarkerFaceColor', 'w', 'DisplayName', algo_names{a_idx}); 
% %     hold on;
% %     
% %     % 图层 2：底层平滑曲线
% %     polarplot(spoke_angles_fine, r_all_fine, ...
% %         'LineStyle', line_styles{a_idx}, 'Color', c, ...
% %         'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
% %         
% %     % 图层 3：表层数据点 Marker
% %     polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
% %         'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
% %         'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
% %         'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
% %         'HandleVisibility', 'off'); 
% % end
% % 
% % % 7. 绘制扇区边界分割线
% % max_r = max(theta_all(:)) * 1.15;
% % if max_r == 0, max_r = 1.0; end % 容错处理
% % 
% % polarplot([0 0], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % polarplot([2*pi/3 2*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % polarplot([4*pi/3 4*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % 
% % % 8. 极坐标轴外观精细化配置
% % pax = gca;
% % pax.ThetaZeroLocation = 'top';          
% % pax.ThetaDir = 'clockwise';             
% % key_indices = [1, round(k/2), k];
% % tick_angles = [ang_sec1(key_indices), ang_sec2(key_indices), ang_sec3(key_indices)];
% % tick_labels = { ...
% %     'A_1:\theta_1', 'A_1:\theta_{15}', 'A_1:\theta_{30}', ...
% %     'A_2:\theta_1', 'A_2:\theta_{15}', 'A_2:\theta_{30}', ...
% %     'A_3:\theta_1', 'A_3:\theta_{15}', 'A_3:\theta_{30}'};
% % pax.ThetaTick = rad2deg(tick_angles);
% % pax.ThetaTickLabel = tick_labels;
% % pax.FontName = 'Helvetica';
% % pax.FontSize = 9.5;
% % pax.GridColor = [0.3 0.3 0.3];
% % pax.GridAlpha = 0.2;
% % pax.LineWidth = 0.8;
% % rtickformat('%d°');
% % rlim([0 max_r]);
% % 
% % text(deg2rad(55),  max_r * 1.08, '\bf{Matrix A_1 (Fast Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.75 0.2 0.2]);
% % text(deg2rad(175), max_r * 1.08, '\bf{Matrix A_2 (Medium Decay)}', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.6 0.2]);
% % text(deg2rad(295), max_r * 1.08, '\bf{Matrix A_3 (Slow Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.3 0.75]);
% % 
% % title(sprintf('Subspace Principal Angles Unified Radar Plot (k = %d per matrix)\n[Center: \\theta = 0° (Exact Alignment)]', k), ...
% %     'FontSize', 12, 'FontWeight', 'bold');
% % legend(h_lines, algo_names, ...
% %     'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9.5, 'Box', 'on');
% % 
% % % =========================================================================
% % % 算法子函数及主夹角计算 routine
% % % =========================================================================
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 10000; end
% %     if nargin < 2, n = 3000; end
% %     if nargin < 3, density = 0.025; end
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     for j = 1:min(m, n)
% %         xj = sprand(m, 1, density); yj = sprand(n, 1, density);
% %         if j <= 20
% %             c1 = 10000 / (j^2); c2 = 1000 / j; c3 = 100 / (j^0.5);
% %         else
% %             c1 = 1 / (j^2); c2 = 1 / j; c3 = 1 / (j^0.5);
% %         end
% %         A1 = A1 + c1 * (xj * yj'); A2 = A2 + c2 * (xj * yj'); A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % function theta_deg = compute_principal_angles(W, U1)
% %     s = svd(W' * U1);
% %     s = min(max(s, -1), 1); 
% %     theta_rad = acos(s);    
% %     theta_deg = (theta_rad * (180 / pi))'; 
% % end
% % 
% % % 0. TSVD (截断SVD基准)
% % function W = get_w_tsvd(A, k)
% %     [U, ~, ~] = svd(A, 'econ');
% %     W = U(:, 1:k);
% % end
% % 
% % % 1. RSVD
% % function W = get_w_rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [U_tilde, ~, ~] = svd(Q' * A, 'econ');
% %     W = Q * U_tilde(:, 1:k);
% % end
% % 
% % % 2. GN-c (Alg 3-2)
% % function W = get_w_gnc(A, k, l)
% %     d = k + l; [~, n] = size(A);
% %     [Omega_r, ~] = qr(A * randn(n, d), 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     [U_tmp, ~, ~] = svd(R * (pinv(R_hat') * R_hat'), 'econ');
% %     W = Q * U_tmp(:, 1:k);
% % end
% % 
% % % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % function W = get_w_ps_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi; [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A * Psi; [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W * (pinv(R_hat') * R_hat'), 'econ'); W = Q_W * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Z = A * Phi; [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A' * Psi; [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_hat * (pinv(R_hat) * R_W'), 'econ'); W = Psi * U_m(:, 1:k);
% %     end
% % end
% % 
% % % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % function W = get_w_ss_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = A * randn(n, d); [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = As * Psi; W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = A' * randn(m, d); [Phi, ~] = qr(X, 0);
% %         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi; W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     end
% % end
% % 
% % % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % function W = get_w_tps_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = As * Psi; W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi; W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     end
% % end
% 
% 
% 
% % % =========================================================================
% % % Unified Tri-Matrix Subspace Principal Angles Radar Plot (MATLAB 2022+)
% % % Publication Quality Styling (Smooth Curves & High Contrast)
% % % =========================================================================
% % clear; clc; close all;
% % rng(42); % 固定随机种子
% % 
% % % 1. 参数设置
% % m = 10000;       
% % n = 3000;        
% % density = 0.025; 
% % k = 30;          
% % l = 5;           
% % t = 300;         
% % 
% % fprintf('正在生成三种不同衰减的稀疏测试矩阵 (A1, A2, A3)...\n');
% % [A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% % matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
% % matrix_names = {'A1 (Fast Decay)', 'A2 (Medium Decay)', 'A3 (Slow Decay)'};
% % num_matrices = length(matrices);
% % 
% % algo_names = {'RSVD', 'GN-c (Alg 3-2)', ...
% %               sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
% %               sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
% %               sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
% % num_algos = length(algo_names);
% % 
% % theta_all = zeros(num_matrices, num_algos, k);
% % 
% % for m_idx = 1:num_matrices
% %     A = matrices{m_idx};
% %     fprintf('正在计算 %s 的主夹角...\n', matrix_names{m_idx});
% %     
% %     [U_full, ~, ~] = svd(A, 'econ');
% %     U1 = U_full(:, 1:k);
% %     
% %     W_rsvd = get_w_rsvd(A, k, l);
% %     W_gnc  = get_w_gnc(A, k, l);
% %     W_ps   = get_w_ps_gnc(A, k, l, t);
% %     W_ss   = get_w_ss_gnc(A, k, l, t);
% %     W_tps  = get_w_tps_gnc(A, k, l, t);
% %     
% %     theta_all(m_idx, 1, :) = compute_principal_angles(W_rsvd, U1);
% %     theta_all(m_idx, 2, :) = compute_principal_angles(W_gnc, U1);
% %     theta_all(m_idx, 3, :) = compute_principal_angles(W_ps, U1);
% %     theta_all(m_idx, 4, :) = compute_principal_angles(W_ss, U1);
% %     theta_all(m_idx, 5, :) = compute_principal_angles(W_tps, U1);
% % end
% % 
% % % 5. 角度区间分配
% % ang_sec1 = linspace(0, 2*pi/3 - pi/18, k);              
% % ang_sec2 = linspace(2*pi/3, 4*pi/3 - pi/18, k);          
% % ang_sec3 = linspace(4*pi/3, 2*pi - pi/18, k);            
% % spoke_angles_all = [ang_sec1, ang_sec2, ang_sec3, ang_sec1(1)];
% % 
% % % ==================== 构造平滑插值的高密度网格 ====================
% % k_fine = 150; % 插值密度
% % ang_sec1_fine = linspace(ang_sec1(1), ang_sec1(end), k_fine);
% % ang_sec2_fine = linspace(ang_sec2(1), ang_sec2(end), k_fine);
% % ang_sec3_fine = linspace(ang_sec3(1), ang_sec3(end), k_fine);
% % spoke_angles_fine = [ang_sec1_fine, ang_sec2_fine, ang_sec3_fine, ang_sec1_fine(1)];
% % 
% % % 6. 绘制图形
% % figure('Name', 'Unified Tri-Matrix Subspace Principal Angles Radar Plot', ...
% %        'Color', [1 1 1], 'Position', [100, 80, 950, 850]);
% % 
% % algo_colors = [
% %     0.00, 0.45, 0.70; 
% %     0.90, 0.35, 0.40;  
% %     0.55, 0.90, 0.55;  
% %     0.50, 0.95, 0.95;  
% %     0.45, 0.45, 0.85;   
% % ];
% % 
% % % ==================== 样式增强设计 ====================
% % % 差异化线型与阶梯线宽：解决重叠部分无法区分的问题
% % line_styles  = {'-', ':', '-.', '--', '-'};       % 实线, 点线, 点划线, 虚线, 粗实线
% % line_widths  = [1.2, 1.8, 1.8, 1.6, 1.6];         % 阶梯化线宽，最核心算法加粗至 2.8
% % marker_types = {'o', '*', 'd', 'h', '<'};         
% % marker_sizes = [6.5, 6.5, 6.5, 6.5, 7.5];
% % 
% % marker_stride = 3; 
% % marker_idx = 1:marker_stride:length(spoke_angles_all);
% % h_lines = zeros(num_algos, 1);
% % 
% % for a_idx = 1:num_algos
% %     % 提取并转为行向量
% %     r_a1 = squeeze(theta_all(1, a_idx, :)).';
% %     r_a2 = squeeze(theta_all(2, a_idx, :)).';
% %     r_a3 = squeeze(theta_all(3, a_idx, :)).';
% %     r_all_coarse = [r_a1, r_a2, r_a3, r_a1(1)];
% %     
% %     % PCHIP 保形平滑插值 (防止曲线摆动过冲)
% %     r_a1_fine = pchip(ang_sec1, r_a1, ang_sec1_fine);
% %     r_a2_fine = pchip(ang_sec2, r_a2, ang_sec2_fine);
% %     r_a3_fine = pchip(ang_sec3, r_a3, ang_sec3_fine);
% %     r_all_fine = [r_a1_fine, r_a2_fine, r_a3_fine, r_a1_fine(1)];
% %     
% %     c = algo_colors(a_idx, :);
% %     
% %     % 图层 1：不可见的 Dummy 曲线（专门用于生成包含线型和节点的完美图例）
% %     h_lines(a_idx) = polarplot(NaN, NaN, ...
% %         'LineStyle', line_styles{a_idx}, 'Color', c, ...
% %         'LineWidth', line_widths(a_idx), 'Marker', marker_types{a_idx}, ...
% %         'MarkerSize', marker_sizes(a_idx), 'MarkerEdgeColor', c, ...
% %         'MarkerFaceColor', 'w', 'DisplayName', algo_names{a_idx}); 
% %     hold on;
% %     
% %     % 图层 2：底层平滑曲线（无节点）
% %     polarplot(spoke_angles_fine, r_all_fine, ...
% %         'LineStyle', line_styles{a_idx}, 'Color', c, ...
% %         'LineWidth', line_widths(a_idx), 'HandleVisibility', 'off');
% %         
% %     % 图层 3：表层原始数据点 Marker
% %     polarplot(spoke_angles_all(marker_idx), r_all_coarse(marker_idx), ...
% %         'LineStyle', 'none', 'Marker', marker_types{a_idx}, ...
% %         'Color', c, 'MarkerSize', marker_sizes(a_idx), ...
% %         'MarkerEdgeColor', c, 'MarkerFaceColor', 'w', ... 
% %         'HandleVisibility', 'off'); 
% % end
% % 
% % % 7. 绘制扇区边界分割线
% % max_r = max(theta_all(:)) * 1.15;
% % polarplot([0 0], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % polarplot([2*pi/3 2*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % polarplot([4*pi/3 4*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % 
% % % 8. 极坐标轴外观精细化配置
% % pax = gca;
% % pax.ThetaZeroLocation = 'top';          
% % pax.ThetaDir = 'clockwise';             
% % 
% % key_indices = [1, round(k/2), k];
% % tick_angles = [ang_sec1(key_indices), ang_sec2(key_indices), ang_sec3(key_indices)];
% % tick_labels = { ...
% %     'A_1:\theta_1', 'A_1:\theta_{15}', 'A_1:\theta_{30}', ...
% %     'A_2:\theta_1', 'A_2:\theta_{15}', 'A_2:\theta_{30}', ...
% %     'A_3:\theta_1', 'A_3:\theta_{15}', 'A_3:\theta_{30}'};
% % pax.ThetaTick = rad2deg(tick_angles);
% % pax.ThetaTickLabel = tick_labels;
% % pax.FontName = 'Helvetica';
% % pax.FontSize = 9.5;
% % pax.GridColor = [0.3 0.3 0.3];
% % pax.GridAlpha = 0.2;
% % pax.LineWidth = 0.8;
% % rtickformat('%d°');
% % rlim([0 max_r]);
% % 
% % text(deg2rad(55),  max_r * 1.08, '\bf{Matrix A_1 (Fast Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.75 0.2 0.2]);
% % text(deg2rad(175), max_r * 1.08, '\bf{Matrix A_2 (Medium Decay)}', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.6 0.2]);
% % text(deg2rad(295), max_r * 1.08, '\bf{Matrix A_3 (Slow Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.3 0.75]);
% % title(sprintf('Subspace Principal Angles Unified Radar Plot (k = %d per matrix)\n[Center: \\theta = 0° (Exact Alignment)]', k), ...
% %     'FontSize', 12, 'FontWeight', 'bold');
% % legend(h_lines, algo_names, ...
% %     'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9.5, 'Box', 'on');
% % 
% % % =========================================================================
% % % 算法子函数及主夹角计算 routine 保持不变
% % % =========================================================================
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 10000; end
% %     if nargin < 2, n = 3000; end
% %     if nargin < 3, density = 0.025; end
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     for j = 1:min(m, n)
% %         xj = sprand(m, 1, density); yj = sprand(n, 1, density);
% %         if j <= 20
% %             c1 = 10000 / (j^2); c2 = 1000 / j; c3 = 100 / (j^0.5);
% %         else
% %             c1 = 1 / (j^2); c2 = 1 / j; c3 = 1 / (j^0.5);
% %         end
% %         A1 = A1 + c1 * (xj * yj'); A2 = A2 + c2 * (xj * yj'); A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % function theta_deg = compute_principal_angles(W, U1)
% %     s = svd(W' * U1);
% %     s = min(max(s, -1), 1); 
% %     theta_rad = acos(s);    
% %     theta_deg = (theta_rad * (180 / pi))'; 
% % end
% % 
% % function W = get_w_rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [U_tilde, ~, ~] = svd(Q' * A, 'econ');
% %     W = Q * U_tilde(:, 1:k);
% % end
% % 
% % function W = get_w_gnc(A, k, l)
% %     d = k + l; [~, n] = size(A);
% %     [Omega_r, ~] = qr(A * randn(n, d), 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     [U_tmp, ~, ~] = svd(R * (pinv(R_hat') * R_hat'), 'econ');
% %     W = Q * U_tmp(:, 1:k);
% % end
% % 
% % function W = get_w_ps_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi; [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A * Psi; [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W * (pinv(R_hat') * R_hat'), 'econ'); W = Q_W * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Z = A * Phi; [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A' * Psi; [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_hat * (pinv(R_hat) * R_W'), 'econ'); W = Psi * U_m(:, 1:k);
% %     end
% % end
% % 
% % function W = get_w_ss_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = A * randn(n, d); [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = As * Psi; W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = A' * randn(m, d); [Phi, ~] = qr(X, 0);
% %         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi; W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     end
% % end
% % 
% % function W = get_w_tps_gnc(A, k, l, t)
% %     d = k + l; [m, n] = size(A);
% %     if m <= n
% %         t_sub = min(t, n); As = A(:, randperm(n, t_sub));
% %         X = As * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = As * Psi; W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     else
% %         t_sub = min(t, m); As = A(randperm(m, t_sub), :);
% %         X = As' * randn(t_sub, d); [Phi, ~] = qr(X, 0);
% %         Y = As * Phi; [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi; W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0); [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ'); W = Q_Z * U_m(:, 1:k);
% %     end
% % end
% % 
% % 
% % 
% % 
% % 
% % % % =========================================================================
% % % % Unified Tri-Matrix Subspace Principal Angles Radar Plot (MATLAB 2022+)
% % % % Publication Quality Styling (Inspired by LAPACK Benchmark Templates)
% % % % Algorithms: RSVD, GN-c, PS-GN-c, SS-GN-c, TPS-GN-c
% % % % Sectors: 
% % % %   - Sector 1 (0° - 110°): Matrix A1 (Fast Decay)
% % % %   - Sector 2 (120° - 230°): Matrix A2 (Medium Decay)
% % % %   - Sector 3 (240° - 350°): Matrix A3 (Slow Decay)
% % % % Metric: Principal Angles \theta_j = acos(\sigma_j(W^T * U_1)) in Degrees
% % % % =========================================================================
% % % clear; clc; close all;
% % % rng(42); % 固定随机种子
% % % 
% % % % 1. 参数设置
% % % m = 10000;       % 行数
% % % n = 3000;        % 列数
% % % density = 0.025; % 稀疏度
% % % k = 30;          % 目标秩 (每个矩阵在各自区域内的辐条数)
% % % l = 5;           % 过采样参数
% % % t = 300;         % 子采样列数/行数
% % % 
% % % % 2. 生成三种衰减测试矩阵 (A1: Fast Decay, A2: Medium Decay, A3: Slow Decay)
% % % fprintf('正在生成三种不同衰减的稀疏测试矩阵 (A1, A2, A3)...\n');
% % % [A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% % % matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
% % % matrix_names = {'A1 (Fast Decay)', 'A2 (Medium Decay)', 'A3 (Slow Decay)'};
% % % num_matrices = length(matrices);
% % % 
% % % % 3. 算法名称定义
% % % algo_names = {'RSVD', 'GN-c (Alg 3-2)', ...
% % %               sprintf('PS-GN-c (Alg 4-1, t=%d)', t), ...
% % %               sprintf('SS-GN-c (Alg 4-2, t=%d)', t), ...
% % %               sprintf('TPS-GN-c (Alg 4-3, t=%d)', t)};
% % % num_algos = length(algo_names);
% % % 
% % % % 存储 3 个矩阵在 5 种算法下的主夹角角度 (3 x 5 x k)
% % % theta_all = zeros(num_matrices, num_algos, k);
% % % 
% % % % 4. 依次计算三个矩阵在各算法下的主夹角
% % % for m_idx = 1:num_matrices
% % %     A = matrices{m_idx};
% % %     fprintf('正在计算 %s 的主夹角...\n', matrix_names{m_idx});
% % %     
% % %     % 精确 SVD 提取前 k 个标准左奇异向量基底 U1
% % %     [U_full, ~, ~] = svd(A, 'econ');
% % %     U1 = U_full(:, 1:k);
% % %     
% % %     % 计算各算法重构的左子空间基底 W 并求解主夹角
% % %     W_rsvd = get_w_rsvd(A, k, l);
% % %     W_gnc  = get_w_gnc(A, k, l);
% % %     W_ps   = get_w_ps_gnc(A, k, l, t);
% % %     W_ss   = get_w_ss_gnc(A, k, l, t);
% % %     W_tps  = get_w_tps_gnc(A, k, l, t);
% % %     
% % %     theta_all(m_idx, 1, :) = compute_principal_angles(W_rsvd, U1);
% % %     theta_all(m_idx, 2, :) = compute_principal_angles(W_gnc, U1);
% % %     theta_all(m_idx, 3, :) = compute_principal_angles(W_ps, U1);
% % %     theta_all(m_idx, 4, :) = compute_principal_angles(W_ss, U1);
% % %     theta_all(m_idx, 5, :) = compute_principal_angles(W_tps, U1);
% % % end
% % % 
% % % % 5. 角度区间分配 (将圆周分为 3 个独立扇区)
% % % % Sector 1: 0° - 110° | Sector 2: 120° - 230° | Sector 3: 240° - 350°
% % % ang_sec1 = linspace(0, 2*pi/3 - pi/18, k);              % A1 (0° - 110°)
% % % ang_sec2 = linspace(2*pi/3, 4*pi/3 - pi/18, k);          % A2 (120° - 230°)
% % % ang_sec3 = linspace(4*pi/3, 2*pi - pi/18, k);            % A3 (240° - 350°)
% % % 
% % % % 拼接为完整的圆周角度序列 (闭合回路: 末尾连回第一个角度)
% % % spoke_angles_all = [ang_sec1, ang_sec2, ang_sec3, ang_sec1(1)];
% % % 
% % % % 6. 绘制单张三区域合并极坐标雷达图
% % % figure('Name', 'Unified Tri-Matrix Subspace Principal Angles Radar Plot', ...
% % %        'Color', [1 1 1], 'Position', [100, 80, 950, 850]);
% % % 
% % % % ==================== 视觉样式模板参数优化 (根据图片样式定制) ====================
% % % % 1) 精细调节学术论文专用的高对比度 RGB 配色
% % % algo_colors = [
% % %     0.00, 0.45, 0.70; % Classic rSVD
% % %     0.90, 0.35, 0.40;  % 2. GN-c     
% % %     0.55, 0.90, 0.55;  % 3. PS-GN-c  
% % %     0.50, 0.95, 0.95;  % 4. SS-GN-c  
% % %     0.45, 0.45, 0.85;   % 5. TPS-GN-c 
% % % ];
% % % line_styles  = {'-', '-', '-', '-', '-'};      % 都是实线
% % % marker_types = {'o', '*', 'd', 'h', '<'};      % 圆、星、菱形、六边形、左三角
% % % %markers = {'-o', '-*', '-d', '-h', '-<'};% 正三角, 倒三角, 左三角, 正方形, 五角星
% % % line_widths  = [1.5, 1.6, 1.6, 1.6, 1.6];
% % % marker_sizes = [6.5, 6.5, 6.5, 6.5, 7.5];
% % % %set(h_lines, 'MarkerFaceColor', 'w');
% % % % 2) 节点降采样处理：防止 90 个数据点全部画上 Marker 导致画面过度拥挤
% % % marker_stride = 3; % 每隔 3 个角度显示一个节点
% % % marker_idx = 1:marker_stride:length(spoke_angles_all);
% % % 
% % % h_lines = zeros(num_algos, 1);
% % % 
% % % for a_idx = 1:num_algos
% % %     % 提取当前算法在 A1, A2, A3 上的主夹角数值并闭合
% % %     r_a1 = squeeze(theta_all(1, a_idx, :));
% % %     r_a2 = squeeze(theta_all(2, a_idx, :));
% % %     r_a3 = squeeze(theta_all(3, a_idx, :));
% % %     r_all = [r_a1; r_a2; r_a3; r_a1(1)];
% % %     
% % %     c = algo_colors(a_idx, :);
% % %     
% % %     h_lines(a_idx) = polarplot(spoke_angles_all, r_all, ...
% % %         'LineStyle', line_styles{a_idx}, ...
% % %         'Color', c, ...
% % %         'LineWidth', line_widths(a_idx), ...
% % %         'Marker', marker_types{a_idx}, ...
% % %         'MarkerSize', marker_sizes(a_idx), ...
% % %         'MarkerEdgeColor', c, ...
% % %         'MarkerFaceColor', 'w', ... % 白底填充节点（经典 LAPACK/ScaLAPACK 高清空心质感）
% % %         'MarkerIndices', marker_idx); 
% % %     hold on;
% % % end
% % % 
% % % % 7. 绘制扇区边界分割线 (120°, 240°, 360°/0°)
% % % max_r = max(theta_all(:)) * 1.15;
% % % polarplot([0 0], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % % polarplot([2*pi/3 2*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % % polarplot([4*pi/3 4*pi/3], [0 max_r], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0, 'HandleVisibility', 'off');
% % % 
% % % % 8. 极坐标轴外观精细化配置
% % % pax = gca;
% % % pax.ThetaZeroLocation = 'top';          % 0 度位于顶部
% % % pax.ThetaDir = 'clockwise';             % 顺时针排列
% % % 
% % % % 选取关键刻度（每个区域标注 \theta_1, \theta_15, \theta_30）
% % % key_indices = [1, round(k/2), k];
% % % tick_angles = [ang_sec1(key_indices), ang_sec2(key_indices), ang_sec3(key_indices)];
% % % tick_labels = { ...
% % %     'A_1:\theta_1', 'A_1:\theta_{15}', 'A_1:\theta_{30}', ...
% % %     'A_2:\theta_1', 'A_2:\theta_{15}', 'A_2:\theta_{30}', ...
% % %     'A_3:\theta_1', 'A_3:\theta_{15}', 'A_3:\theta_{30}'};
% % % 
% % % pax.ThetaTick = rad2deg(tick_angles);
% % % pax.ThetaTickLabel = tick_labels;
% % % pax.FontName = 'Helvetica';
% % % pax.FontSize = 9.5;
% % % pax.GridColor = [0.3 0.3 0.3];
% % % pax.GridAlpha = 0.2;
% % % pax.LineWidth = 0.8;
% % % 
% % % rtickformat('%d°');
% % % rlim([0 max_r]);
% % % 
% % % % 添加三大矩阵扇区文字标签 (使用衬色与配色协调)
% % % text(deg2rad(55),  max_r * 1.08, '\bf{Matrix A_1 (Fast Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.75 0.2 0.2]);
% % % text(deg2rad(175), max_r * 1.08, '\bf{Matrix A_2 (Medium Decay)}', 'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.6 0.2]);
% % % text(deg2rad(295), max_r * 1.08, '\bf{Matrix A_3 (Slow Decay)}',   'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', [0.2 0.3 0.75]);
% % % 
% % % title(sprintf('Subspace Principal Angles Unified Radar Plot (k = %d per matrix)\n[Center: \\theta = 0° (Exact Alignment)]', k), ...
% % %     'FontSize', 12, 'FontWeight', 'bold');
% % % 
% % % legend(h_lines, algo_names, ...
% % %     'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9.5, 'Box', 'on');
% % % 
% % % % =========================================================================
% % % % 算法子函数及主夹角计算 routine
% % % % =========================================================================
% % % 
% % % % 矩阵生成函数 (A1, A2, A3)
% % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % %     if nargin < 1, m = 10000; end
% % %     if nargin < 2, n = 3000; end
% % %     if nargin < 3, density = 0.025; end
% % %     
% % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % %     for j = 1:min(m, n)
% % %         xj = sprand(m, 1, density);
% % %         yj = sprand(n, 1, density);
% % %         if j <= 20
% % %             c1 = 10000 / (j^2);  % Fast
% % %             c2 = 1000 / j;       % Medium
% % %             c3 = 100 / (j^0.5);   % Slow
% % %         else
% % %             c1 = 1 / (j^2);
% % %             c2 = 1 / j;
% % %             c3 = 1 / (j^0.5);
% % %         end
% % %         A1 = A1 + c1 * (xj * yj');
% % %         A2 = A2 + c2 * (xj * yj');
% % %         A3 = A3 + c3 * (xj * yj');
% % %     end
% % % end
% % % 
% % % % 主夹角计算 routine (输出 1 x k 行向量)
% % % function theta_deg = compute_principal_angles(W, U1)
% % %     s = svd(W' * U1);
% % %     s = min(max(s, -1), 1); % 截断浮点数值误差
% % %     theta_rad = acos(s);    % 弧度
% % %     theta_deg = (theta_rad * (180 / pi))'; % 转成 1 x k 角度
% % % end
% % % 
% % % % 1. RSVD
% % % function W = get_w_rsvd(A, k, l)
% % %     [~, n] = size(A);
% % %     [Q, ~] = qr(A * randn(n, k + l), 0);
% % %     [U_tilde, ~, ~] = svd(Q' * A, 'econ');
% % %     W = Q * U_tilde(:, 1:k);
% % % end
% % % 
% % % % 2. GN-c (Alg 3-2)
% % % function W = get_w_gnc(A, k, l)
% % %     d = k + l; [~, n] = size(A);
% % %     [Omega_r, ~] = qr(A * randn(n, d), 0);
% % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % %     [Q, R] = qr(A * Omega_c, 0);
% % %     [U_tmp, ~, ~] = svd(R * (pinv(R_hat') * R_hat'), 'econ');
% % %     W = Q * U_tmp(:, 1:k);
% % % end
% % % 
% % % % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % % function W = get_w_ps_gnc(A, k, l, t)
% % %     d = k + l; [m, n] = size(A);
% % %     if m <= n
% % %         t_sub = min(t, n);
% % %         As = A(:, randperm(n, t_sub));
% % %         X = As * randn(t_sub, d);
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A' * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         
% % %         W_mat = A * Psi;
% % %         [Q_W, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_W * (pinv(R_hat') * R_hat'), 'econ');
% % %         W = Q_W * U_m(:, 1:k);
% % %     else
% % %         t_sub = min(t, m);
% % %         As = A(randperm(m, t_sub), :);
% % %         X = As' * randn(t_sub, d);
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         
% % %         W_mat = A' * Psi;
% % %         [~, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_hat * (pinv(R_hat) * R_W'), 'econ');
% % %         W = Psi * U_m(:, 1:k);
% % %     end
% % % end
% % % 
% % % % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % % function W = get_w_ss_gnc(A, k, l, t)
% % %     d = k + l; [m, n] = size(A);
% % %     if m <= n
% % %         t_sub = min(t, n);
% % %         As = A(:, randperm(n, t_sub));
% % %         X = A * randn(n, d);
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As' * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = As * Psi;
% % %         W_mat = A' * Phi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ');
% % %         W = Q_Z * U_m(:, 1:k);
% % %     else
% % %         t_sub = min(t, m);
% % %         As = A(randperm(m, t_sub), :);
% % %         X = A' * randn(m, d);
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A * Phi;
% % %         W_mat = As' * Psi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ');
% % %         W = Q_Z * U_m(:, 1:k);
% % %     end
% % % end
% % % 
% % % % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % % function W = get_w_tps_gnc(A, k, l, t)
% % %     d = k + l; [m, n] = size(A);
% % %     if m <= n
% % %         t_sub = min(t, n);
% % %         As = A(:, randperm(n, t_sub));
% % %         X = As * randn(t_sub, d);
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As' * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = As * Psi;
% % %         W_mat = A' * Phi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat') * R_W'), 'econ');
% % %         W = Q_Z * U_m(:, 1:k);
% % %     else
% % %         t_sub = min(t, m);
% % %         As = A(randperm(m, t_sub), :);
% % %         X = As' * randn(t_sub, d);
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A * Phi;
% % %         W_mat = As' * Psi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_Z * (pinv(R_hat) * R_W'), 'econ');
% % %         W = Q_Z * U_m(:, 1:k);
% % %     end
% % % end