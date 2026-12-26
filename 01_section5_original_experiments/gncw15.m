%% Example 5.1 - 左奇异向量热力图对比 (针对 A1, A2, A3 独立配置子采样参数)
clear; clc; close all;
rng(42); % 固定随机数种子

% =========================================================================
% 1. 参数设置
% =========================================================================
m = 10000; n = 3000; density = 0.025;
k = 30; l = 5;
d = k + l; % 随机投影维度 (35)

% 为各子采样算法针对 A1, A2, A3 独立配置子采样列数/行数 t
t_ps_vals  = [350, 350, 350]; % PS-GN-c 对应 A1, A2, A3 的 t 值
t_ss_vals  = [350, 350, 350]; % SS-GN-c 对应 A1, A2, A3 的 t 值
t_tps_vals = [350, 350, 350]; % TPS-GN-c 对应 A1, A2, A3 的 t 值

% 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
[A1, A2, A3] = generate_test_matrices1(m, n, density);
matrix_list = {
    A1, '$A_1:\text{Fast Decay}$';
    A2, '$A_2:\text{Medium Decay}$';
    A3, '$A_3:\text{Slow Decay}$'
};

% 算法基础名称列表（5 种算法）
alg_base_names = {'rSVD', 'gNc', 'psgNc', 'ssgNc', 'sgNc'};
num_algs = length(alg_base_names);

% =========================================================================
% 2. 构造 Seaborn 发散型色板 (低饱和蓝 - 纯白 - 低饱和红)
% =========================================================================
color_blue  = [0.30, 0.45, 0.65]; 
color_white = [1.00, 1.00, 1.00]; 
color_red   = [0.85, 0.40, 0.40]; 

N = 128; 
cmap_blue_to_white = [linspace(color_blue(1), color_white(1), N)', ...
                      linspace(color_blue(2), color_white(2), N)', ...
                      linspace(color_blue(3), color_white(3), N)'];
                      
cmap_white_to_red  = [linspace(color_white(1), color_red(1), N)', ...
                      linspace(color_white(2), color_red(2), N)', ...
                      linspace(color_white(3), color_red(3), N)'];
                      
custom_cmap = [cmap_blue_to_white; cmap_white_to_red];

% =========================================================================
% 3. 主绘图循环 (采用 tiledlayout 紧凑排版)
% =========================================================================
fig = figure('Name', 'Figure 3 - Left Singular Vector Alignments for All Matrices across 5 Algorithms', ...
             'Position', [50, 50, 1500, 900], 'Color', 'w');
colormap(fig, custom_cmap);

% 使用与右奇异向量图一致的紧凑网格布局
t_layout = tiledlayout(3, num_algs, 'TileSpacing', 'compact', 'Padding', 'compact');

for m_idx = 1:3
    A_curr = matrix_list{m_idx, 1};
    mat_label = matrix_list{m_idx, 2};
    
    % 获取当前矩阵对应的独立 t 参数
    t_ps  = t_ps_vals(m_idx);
    t_ss  = t_ss_vals(m_idx);
    t_tps = t_tps_vals(m_idx);
    
    % 计算当前矩阵精确的前 k 个左奇异向量 W_star
    [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
    W_star = U_full(:, 1:k);
    
    % -----------------------------------------------------------------
    % 算法计算
    % -----------------------------------------------------------------
    [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
    W_rsvd = U_rsvd(:, 1:k);
    
    W_gn = gn_c_w(A_curr, k, l);
    W_gn = W_gn(:, 1:k);
    
    W_ps = ps_gn_c(A_curr, k, l, t_ps);
    W_ps = W_ps(:, 1:k);
    
    W_ss = ss_gn_c(A_curr, k, l, t_ss);
    W_ss = W_ss(:, 1:k);
    
    W_tps = tps_gn_c(A_curr, k, l, t_tps);
    W_tps = W_tps(:, 1:k);
    
    W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
    
    % 动态构建当前行的算法标题（包含各自独立的 t 值）
    alg_titles = {
        sprintf('%s (Full)', alg_base_names{1}), ...
        sprintf('%s (Full)', alg_base_names{2}), ...
        sprintf('%s (t=%d)', alg_base_names{3}, t_ps), ...
        sprintf('%s (t=%d)', alg_base_names{4}, t_ss), ...
        sprintf('%s (t=%d)', alg_base_names{5}, t_tps)
    };
    
    % -----------------------------------------------------------------
    % 绘制热力图
    % -----------------------------------------------------------------
    for a_idx = 1:num_algs
        nexttile;
        
        W_curr = W_all{a_idx};
        alignment_data = log10(abs(W_curr' * W_star) + 1e-16);
        
        imagesc(alignment_data);
        clim([-12, 0]); % 严格限定各子图的色彩映照范围
        axis square;
        
        % 将坐标轴刻度字号修改为 12，保留加粗
        set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 12, 'FontWeight', 'bold');
        
        % 每一个子图上部均标注算法名称，标题字号保持 15 号加粗
        title(alg_titles{a_idx}, 'FontSize', 15, 'FontWeight', 'bold');
          
        % 仅在最左侧标注矩阵类别与 W 组合，标签字号保持 15 号加粗
        if a_idx == 1
            ylabel({mat_label, '$\mathbf{W}$'}, 'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'bold');
        end
        
        % 底行部分子图下方显示 W_*，标签字号保持 15 号加粗
        if m_idx == 3 
            xlabel('$\mathbf{W}_*$', 'Interpreter', 'latex', 'FontSize', 16, 'FontWeight', 'bold');
        end
    end
end

% 配置全局唯一右侧 Colorbar，字号 15 号加粗
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = '$\log_{10} |\mathbf{W}^T \mathbf{W}_*|$';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 16;
cb.Label.FontWeight = 'bold';
cb.TickDirection = 'out';
cb.FontSize = 16;
cb.FontWeight = 'bold';

% =========================================================================
% 算法与辅助函数库
% =========================================================================
function [A1, A2, A3] = generate_test_matrices1(m, n, density)
    if nargin < 1, m = 30000; end
    if nargin < 2, n = 300; end
    if nargin < 3, density = 0.025; end
    
    A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
    
    for j = 1:n
        xj = sprand(m, 1, density);
        yj = sprand(n, 1, density);
        
        if j <= 20
            c1 = 10000 / (j^2); % A1: 快速衰减
            c2 = 1000 / j;       % A2: 中速衰减
            c3 = 100 / (j^0.5);   % A3: 慢速衰减
        else
            c1 = 1 / (j^2);     % A1 尾部衰减
            c2 = 1 / j;         % A2 尾部衰减
            c3 = 1 / (j^0.5);   % A3 尾部衰减
        end
        
        A1 = A1 + c1 * (xj * yj');
        A2 = A2 + c2 * (xj * yj');
        A3 = A3 + c3 * (xj * yj');
    end
end

function [U, S, V] = rsvd(A, k, l)
    [~, n] = size(A);
    [Q, ~] = qr(A * randn(n, k + l), 0);
    [W, S, V] = svd(Q' * A, 'econ'); 
    U = Q * W;
end

function W = gn_c_w(A, k, l)
    d = k + l;
    [~, n] = size(A);
    Omega = randn(n, d);
    [Omega_r, ~] = qr(A * Omega, 0);
    [Omega_c, R_hat] = qr(A' * Omega_r, 0);
    [Q, R] = qr(A * Omega_c, 0);
    
    R_hat_T = R_hat';
    [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
    W = Q * W_tmp;
end

function W = ps_gn_c(A, k, l, t)
    d = k + l;
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(t, d);
        X = As * Omega;
        [Phi, ~] = qr(X, 0);
        Z = A' * Phi;
        [Psi, R] = qr(Z, 0);
        
        W_mat = A * Psi;
        [Q_W, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
        W = Q_W * U_m;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, d);
        X = As' * Omega;
        [Phi, ~] = qr(X, 0);
        Z = A * Phi;
        [Psi, R] = qr(Z, 0);
        
        W_mat = A' * Psi;
        [~, R_W] = qr(W_mat, 0);
        [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
        W = Psi * U_m;
    end
end

function W = ss_gn_c(A, k, l, t)
    d = k + l;
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(n, d);
        X = A * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As' * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = As * Psi;
        W_mat = A' * Phi;
        [Q_Z, R_Z] = qr(Z, 0);
        [~, R_W] = qr(W_mat, 0);
        M = R_Z * (pinv(R_hat') * R_W');
        [U_m, ~, ~] = svd(M, 'econ');
        W = Q_Z * U_m;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(m, d);
        X = A' * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = A * Phi;
        W_mat = As' * Psi;
        [Q_Z, R_Z] = qr(Z, 0);
        [~, R_W] = qr(W_mat, 0);
        M = R_Z * (pinv(R_hat) * R_W');
        [U_m, ~, ~] = svd(M, 'econ');
        W = Q_Z * U_m;
    end
end

function W = tps_gn_c(A, k, l, t)
    d = k + l;
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(t, d);
        X = As * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As' * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = As * Psi;
        W_mat = A' * Phi;
        [Q_Z, R_Z] = qr(Z, 0);
        [~, R_W] = qr(W_mat, 0);
        M = R_Z * (pinv(R_hat') * R_W');
        [U_m, ~, ~] = svd(M, 'econ');
        W = Q_Z * U_m;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, d);
        X = As' * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = A * Phi;
        W_mat = As' * Psi;
        [Q_Z, R_Z] = qr(Z, 0);
        [~, R_W] = qr(W_mat, 0);
        M = R_Z * (pinv(R_hat) * R_W');
        [U_m, ~, ~] = svd(M, 'econ');
        W = Q_Z * U_m;
    end
end



% %% Example 5.1 - 左奇异向量热力图对比 (针对 A1, A2, A3 独立配置子采样参数)
% clear; clc; close all;
% rng(42); % 固定随机数种子
% 
% % =========================================================================
% % 1. 参数设置
% % =========================================================================
% m = 10000; n = 3000; density = 0.025;
% k = 30; l = 5;
% d = k + l; % 随机投影维度 (35)
% 
% % 为各子采样算法针对 A1, A2, A3 独立配置子采样列数/行数 t
% t_ps_vals  = [160, 200, 240]; % PS-GN-c 对应 A1, A2, A3 的 t 值
% t_ss_vals  = [200, 240, 280]; % SS-GN-c 对应 A1, A2, A3 的 t 值
% t_tps_vals = [240, 300, 340]; % TPS-GN-c 对应 A1, A2, A3 的 t 值
% 
% % 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% [A1, A2, A3] = generate_test_matrices1(m, n, density);
% matrix_list = {
%     A1, '$A_1:\text{Fast Decay}$';
%     A2, '$A_2:\text{Medium Decay}$';
%     A3, '$A_3:\text{Slow Decay}$'
% };
% 
% % 算法基础名称列表（5 种算法）
% alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% num_algs = length(alg_base_names);
% 
% % =========================================================================
% % 2. 构造 Seaborn 发散型色板 (低饱和蓝 - 纯白 - 低饱和红)
% % =========================================================================
% color_blue  = [0.30, 0.45, 0.65]; 
% color_white = [1.00, 1.00, 1.00]; 
% color_red   = [0.85, 0.40, 0.40]; 
% 
% N = 128; 
% cmap_blue_to_white = [linspace(color_blue(1), color_white(1), N)', ...
%                       linspace(color_blue(2), color_white(2), N)', ...
%                       linspace(color_blue(3), color_white(3), N)'];
%                       
% cmap_white_to_red  = [linspace(color_white(1), color_red(1), N)', ...
%                       linspace(color_white(2), color_red(2), N)', ...
%                       linspace(color_white(3), color_red(3), N)'];
%                       
% custom_cmap = [cmap_blue_to_white; cmap_white_to_red];
% 
% % =========================================================================
% % 3. 主绘图循环 (采用 tiledlayout 紧凑排版)
% % =========================================================================
% fig = figure('Name', 'Figure 3 - Left Singular Vector Alignments for All Matrices across 5 Algorithms', ...
%              'Position', [50, 50, 1500, 900], 'Color', 'w');
% colormap(fig, custom_cmap);
% 
% % 使用与右奇异向量图一致的紧凑网格布局
% t_layout = tiledlayout(3, num_algs, 'TileSpacing', 'compact', 'Padding', 'compact');
% 
% for m_idx = 1:3
%     A_curr = matrix_list{m_idx, 1};
%     mat_label = matrix_list{m_idx, 2};
%     
%     % 获取当前矩阵对应的独立 t 参数
%     t_ps  = t_ps_vals(m_idx);
%     t_ss  = t_ss_vals(m_idx);
%     t_tps = t_tps_vals(m_idx);
%     
%     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
%     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
%     W_star = U_full(:, 1:k);
%     
%     % -----------------------------------------------------------------
%     % 算法计算
%     % -----------------------------------------------------------------
%     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
%     W_rsvd = U_rsvd(:, 1:k);
%     
%     W_gn = gn_c_w(A_curr, k, l);
%     W_gn = W_gn(:, 1:k);
%     
%     W_ps = ps_gn_c(A_curr, k, l, t_ps);
%     W_ps = W_ps(:, 1:k);
%     
%     W_ss = ss_gn_c(A_curr, k, l, t_ss);
%     W_ss = W_ss(:, 1:k);
%     
%     W_tps = tps_gn_c(A_curr, k, l, t_tps);
%     W_tps = W_tps(:, 1:k);
%     
%     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
%     
%     % 动态构建当前行的算法标题（包含各自独立的 t 值）
%     alg_titles = {
%         sprintf('%s (Full)', alg_base_names{1}), ...
%         sprintf('%s (Full)', alg_base_names{2}), ...
%         sprintf('%s (t=%d)', alg_base_names{3}, t_ps), ...
%         sprintf('%s (t=%d)', alg_base_names{4}, t_ss), ...
%         sprintf('%s (t=%d)', alg_base_names{5}, t_tps)
%     };
%     
%     % -----------------------------------------------------------------
%     % 绘制热力图
%     % -----------------------------------------------------------------
%     for a_idx = 1:num_algs
%         nexttile;
%         
%         W_curr = W_all{a_idx};
%         alignment_data = log10(abs(W_curr' * W_star) + 1e-16);
%         
%         imagesc(alignment_data);
%         clim([-10, 0]); % 严格限定各子图的色彩映照范围
%         axis square;
%         
%         % 设置清晰轴刻度与样式，字号统一修改为 16 号加粗
%         set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 16, 'FontWeight', 'bold');
%         
%         % 仅在第一行显示算法列标题 (16号加粗)
%         if m_idx == 1
%             title(alg_titles{a_idx}, 'FontSize', 16, 'FontWeight', 'bold');
%         end
%           
%         % 左侧行标签：矩阵类型与 W 组合，字号 16 号加粗
%         if a_idx == 1
%             ylabel({mat_label, '$\mathbf{W}$'}, 'Interpreter', 'latex', 'FontSize', 16, 'FontWeight', 'bold');
%         end
%         
%         % 底行部分子图下方显示 W_*，字号 16 号加粗
%         if m_idx == 3 && (a_idx == 1 || a_idx == 2 || a_idx == 3)
%             xlabel('$\mathbf{W}_*$', 'Interpreter', 'latex', 'FontSize', 16, 'FontWeight', 'bold');
%         end
%     end
% end
% 
% % 配置全局唯一右侧 Colorbar，字号 16 号加粗
% cb = colorbar;
% cb.Layout.Tile = 'east';
% cb.Label.String = '$\log_{10} |\mathbf{W}^T \mathbf{W}_*|$';
% cb.Label.Interpreter = 'latex';
% cb.Label.FontSize = 16;
% cb.Label.FontWeight = 'bold';
% cb.TickDirection = 'out';
% cb.FontSize = 16;
% cb.FontWeight = 'bold';
% 
% % =========================================================================
% % 算法与辅助函数库
% % =========================================================================
% function [A1, A2, A3] = generate_test_matrices1(m, n, density)
%     if nargin < 1, m = 30000; end
%     if nargin < 2, n = 300; end
%     if nargin < 3, density = 0.025; end
%     
%     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
%     
%     for j = 1:n
%         xj = sprand(m, 1, density);
%         yj = sprand(n, 1, density);
%         
%         if j <= 20
%             c1 = 10000 / (j^2); % A1: 快速衰减
%             c2 = 1000 / j;       % A2: 中速衰减
%             c3 = 100 / (j^0.5);   % A3: 慢速衰减
%         else
%             c1 = 1 / (j^2);     % A1 尾部衰减
%             c2 = 1 / j;         % A2 尾部衰减
%             c3 = 1 / (j^0.5);   % A3 尾部衰减
%         end
%         
%         A1 = A1 + c1 * (xj * yj');
%         A2 = A2 + c2 * (xj * yj');
%         A3 = A3 + c3 * (xj * yj');
%     end
% end
% 
% function [U, S, V] = rsvd(A, k, l)
%     [~, n] = size(A);
%     [Q, ~] = qr(A * randn(n, k + l), 0);
%     [W, S, V] = svd(Q' * A, 'econ'); 
%     U = Q * W;
% end
% 
% function W = gn_c_w(A, k, l)
%     d = k + l;
%     [~, n] = size(A);
%     Omega = randn(n, d);
%     [Omega_r, ~] = qr(A * Omega, 0);
%     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
%     [Q, R] = qr(A * Omega_c, 0);
%     
%     R_hat_T = R_hat';
%     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
%     W = Q * W_tmp;
% end
% 
% function W = ps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(X, 0);
%         Z = A' * Phi;
%         [Psi, R] = qr(Z, 0);
%         
%         W_mat = A * Psi;
%         [Q_W, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
%         W = Q_W * U_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(X, 0);
%         Z = A * Phi;
%         [Psi, R] = qr(Z, 0);
%         
%         W_mat = A' * Psi;
%         [~, R_W] = qr(W_mat, 0);
%         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
%         W = Psi * U_m;
%     end
% end
% 
% function W = ss_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(n, d);
%         X = A * Omega;
%         [Phi, ~] = qr(X, 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(Y, 0);
%         
%         Z = As * Psi;
%         W_mat = A' * Phi;
%         [Q_Z, R_Z] = qr(Z, 0);
%         [~, R_W] = qr(W_mat, 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, ~, ~] = svd(M, 'econ');
%         W = Q_Z * U_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(m, d);
%         X = A' * Omega;
%         [Phi, ~] = qr(X, 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(Y, 0);
%         
%         Z = A * Phi;
%         W_mat = As' * Psi;
%         [Q_Z, R_Z] = qr(Z, 0);
%         [~, R_W] = qr(W_mat, 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, ~, ~] = svd(M, 'econ');
%         W = Q_Z * U_m;
%     end
% end
% 
% function W = tps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(X, 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(Y, 0);
%         
%         Z = As * Psi;
%         W_mat = A' * Phi;
%         [Q_Z, R_Z] = qr(Z, 0);
%         [~, R_W] = qr(W_mat, 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, ~, ~] = svd(M, 'econ');
%         W = Q_Z * U_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(X, 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(Y, 0);
%         
%         Z = A * Phi;
%         W_mat = As' * Psi;
%         [Q_Z, R_Z] = qr(Z, 0);
%         [~, R_W] = qr(W_mat, 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, ~, ~] = svd(M, 'econ');
%         W = Q_Z * U_m;
%     end
% end
% 
% 
% 
% 
% % %% Example 5.1 - 左奇异向量热力图对比 (针对 A1, A2, A3 独立配置子采样参数)
% % clear; clc; close all;
% % rng(42); % 固定随机数种子
% % 
% % % =========================================================================
% % % 1. 参数设置
% % % =========================================================================
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5;
% % d = k + l; % 随机投影维度 (35)
% % 
% % % 为各子采样算法针对 A1, A2, A3 独立配置子采样列数/行数 t
% % t_ps_vals  = [160, 200, 240]; % PS-GN-c 对应 A1, A2, A3 的 t 值
% % t_ss_vals  = [200, 240, 280]; % SS-GN-c 对应 A1, A2, A3 的 t 值
% % t_tps_vals = [240, 300, 340]; % TPS-GN-c 对应 A1, A2, A3 的 t 值
% % 
% % % 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % matrix_list = {
% %     A1, 'A_1 (Fast Decay: p=3.0)';
% %     A2, 'A_2 (Medium Decay: p=1.5)';
% %     A3, 'A_3 (Slow Decay: p=0.5)'
% % };
% % 
% % % 算法基础名称列表（5 种算法）
% % alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % num_algs = length(alg_base_names);
% % 
% % % =========================================================================
% % % 2. 构造 Seaborn 发散型色板 (低饱和蓝 - 纯白 - 低饱和红)
% % % =========================================================================
% % color_blue  = [0.30, 0.45, 0.65]; 
% % color_white = [1.00, 1.00, 1.00]; 
% % color_red   = [0.85, 0.40, 0.40]; 
% % 
% % N = 128; 
% % cmap_blue_to_white = [linspace(color_blue(1), color_white(1), N)', ...
% %                       linspace(color_blue(2), color_white(2), N)', ...
% %                       linspace(color_blue(3), color_white(3), N)'];
% %                       
% % cmap_white_to_red  = [linspace(color_white(1), color_red(1), N)', ...
% %                       linspace(color_white(2), color_red(2), N)', ...
% %                       linspace(color_white(3), color_red(3), N)'];
% %                       
% % custom_cmap = [cmap_blue_to_white; cmap_white_to_red];
% % 
% % % =========================================================================
% % % 3. 主绘图循环 (采用 tiledlayout 紧凑排版)
% % % =========================================================================
% % fig = figure('Name', 'Figure 3 - Left Singular Vector Alignments for All Matrices across 5 Algorithms', ...
% %              'Position', [50, 50, 1400, 850], 'Color', 'w');
% % % 应用 Figure 级 Colormap
% % colormap(fig, custom_cmap);
% % 
% % % 使用紧凑网格布局替换传统 subplot
% % t_layout = tiledlayout(3, num_algs, 'TileSpacing', 'compact', 'Padding', 'compact');
% % 
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     
% %     % 获取当前矩阵对应的独立 t 参数
% %     t_ps  = t_ps_vals(m_idx);
% %     t_ss  = t_ss_vals(m_idx);
% %     t_tps = t_tps_vals(m_idx);
% %     
% %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% %     W_star = U_full(:, 1:k);
% %     
% %     % -----------------------------------------------------------------
% %     % 算法计算
% %     % -----------------------------------------------------------------
% %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% %     W_rsvd = U_rsvd(:, 1:k);
% %     
% %     W_gn = gn_c_w(A_curr, k, l);
% %     W_gn = W_gn(:, 1:k);
% %     
% %     W_ps = ps_gn_c(A_curr, k, l, t_ps);
% %     W_ps = W_ps(:, 1:k);
% %     
% %     W_ss = ss_gn_c(A_curr, k, l, t_ss);
% %     W_ss = W_ss(:, 1:k);
% %     
% %     W_tps = tps_gn_c(A_curr, k, l, t_tps);
% %     W_tps = W_tps(:, 1:k);
% %     
% %     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% %     
% %     % 动态构建当前行的算法标题（包含各自独立的 t 值）
% %     alg_titles = {
% %         sprintf('%s (Full)', alg_base_names{1}), ...
% %         sprintf('%s (Full)', alg_base_names{2}), ...
% %         sprintf('%s (t=%d)', alg_base_names{3}, t_ps), ...
% %         sprintf('%s (t=%d)', alg_base_names{4}, t_ss), ...
% %         sprintf('%s (t=%d)', alg_base_names{5}, t_tps)
% %     };
% %     
% %     % -----------------------------------------------------------------
% %     % 绘制热力图
% %     % -----------------------------------------------------------------
% %     for a_idx = 1:num_algs
% %         nexttile;
% %         
% %         W_curr = W_all{a_idx};
% %         alignment_data = log10(abs(W_curr' * W_star) + 1e-16);
% %         
% %         imagesc(alignment_data);
% %         clim([-10, 0]); % 严格限定各子图的色彩映照范围
% %         axis square;
% %         
% %         % 设置清晰轴刻度与样式，坐标刻度字体大小设为 16 号
% %         set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 16);
% %         
% %         title(sprintf('%s\n%s', alg_titles{a_idx}, mat_name), ...
% %               'FontSize', 10, 'FontWeight', 'bold');
% %           
% %         % 仅在最左列和最底行添加标签，字体大小设为 16 号
% %         if a_idx == 1
% %             ylabel('$\mathbf{W}$', 'Interpreter', 'latex', 'FontSize', 16);
% %         end
% %         if m_idx == 3
% %             xlabel('$\mathbf{W}_*$', 'Interpreter', 'latex', 'FontSize', 16);
% %         end
% %     end
% % end
% % 
% % % 配置全局唯一右侧 Colorbar
% % cb = colorbar;
% % cb.Layout.Tile = 'east';
% % cb.Label.String = 'log_{10} |W^T W_*|';
% % cb.Label.FontSize = 14;
% % cb.TickDirection = 'out';
% % cb.FontSize = 12;
% % 
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 30000; end
% %     if nargin < 2, n = 300; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:n
% %         xj = sprand(m, 1, density);
% %         yj = sprand(n, 1, density);
% %         
% %         if j <= 20
% %             c1 = 10000 / (j^2); % A1: 快速衰减
% %             c2 = 1000 / j;       % A2: 中速衰减
% %             c3 = 100 / (j^0.5);   % A3: 慢速衰减
% %         else
% %             c1 = 1 / (j^2);     % A1 尾部衰减
% %             c2 = 1 / j;         % A2 尾部衰减
% %             c3 = 1 / (j^0.5);   % A3 尾部衰减
% %         end
% %         
% %         A1 = A1 + c1 * (xj * yj');
% %         A2 = A2 + c2 * (xj * yj');
% %         A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % function [U, S, V] = rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [W, S, V] = svd(Q' * A, 'econ'); 
% %     U = Q * W;
% % end
% % 
% % function W = gn_c_w(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     W = Q * W_tmp;
% % end
% % 
% % function W = ps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A * Psi;
% %         [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% %         W = Q_W * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A' * Psi;
% %         [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% %         W = Psi * U_m;
% %     end
% % end
% % 
% % function W = ss_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(n, d);
% %         X = A * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(m, d);
% %         X = A' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% % 
% % function W = tps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% 
% 
% % %% Example 5.1 - Figure 3 (三个衰减矩阵与 5 种算法热力图对比)
% % clear; clc; close all;
% % rng(42); % 固定随机数种子
% % 
% % % =========================================================================
% % % 1. 参数设置
% % % =========================================================================
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5;
% % d = k + l; % 随机投影维度 (35)
% % 
% % % 设置 3 个矩阵分别对应的子采样列数/行数 t
% % t_vals = [160, 200, 240]; % 分别对应 A1, A2, A3
% % 
% % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % matrix_list = {
% %     A1, 'A_1 (Fast Decay: p=3.0)';
% %     A2, 'A_2 (Medium Decay: p=1.5)';
% %     A3, 'A_3 (Slow Decay: p=0.5)'
% % };
% % 
% % % 算法基础名称列表（5 种算法）
% % alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % num_algs = length(alg_base_names);
% % 
% % % =========================================================================
% % % 2. 预先设置高对比度学术自定义色卡 (避免循环后再设置失效)
% % % =========================================================================
% % v = [-10, -8, -6, -4, -2, -0.8, -0.2, 0];
% % color_nodes = [
% %     0.00, 0.00, 0.04;   % -10.0: 极深黑紫 (背景)
% %     0.20, 0.08, 0.38;   %  -8.0: 暗紫
% %     0.47, 0.10, 0.48;   %  -6.0: 紫红
% %     0.73, 0.22, 0.40;   %  -4.0: 玫瑰红
% %     0.93, 0.42, 0.30;   %  -2.0: 珊瑚橙
% %     0.98, 0.68, 0.28;   %  -0.8: 亮金黄
% %     0.98, 0.96, 0.59;   %  -0.2: 明黄
% %     1.00, 1.00, 1.00    %   0.0: 纯白高亮
% % ];
% % v_grid = linspace(-10, 0, 256);
% % custom_cmap = interp1(v, color_nodes, v_grid, 'pchip');
% % 
% % % =========================================================================
% % % 3. 主绘图循环 (采用 tiledlayout 紧凑排版)
% % % =========================================================================
% % fig = figure('Name', 'Figure 3 - Alignments for All Matrices across 5 Algorithms', ...
% %              'Position', [50, 50, 1400, 850], 'Color', 'w');
% % 
% % % 应用 Figure 级 Colormap
% % colormap(fig, custom_cmap);
% % 
% % % 使用紧凑网格布局替换传统 subplot
% % t_layout = tiledlayout(3, num_algs, 'TileSpacing', 'compact', 'Padding', 'compact');
% % 
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     t_curr = t_vals(m_idx); % 提取当前矩阵指定的 t 值
% %     
% %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% %     W_star = U_full(:, 1:k);
% %     
% %     % -----------------------------------------------------------------
% %     % 算法计算
% %     % -----------------------------------------------------------------
% %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% %     W_rsvd = U_rsvd(:, 1:k);
% %     
% %     W_gn = gn_c_w(A_curr, k, l);
% %     W_gn = W_gn(:, 1:k);
% %     
% %     W_ps = ps_gn_c(A_curr, k, l, t_curr);
% %     W_ps = W_ps(:, 1:k);
% %     
% %     W_ss = ss_gn_c(A_curr, k, l, t_curr);
% %     W_ss = W_ss(:, 1:k);
% %     
% %     W_tps = tps_gn_c(A_curr, k, l, t_curr);
% %     W_tps = W_tps(:, 1:k);
% %     
% %     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% %     
% %     % -----------------------------------------------------------------
% %     % 绘制热力图
% %     % -----------------------------------------------------------------
% %     for a_idx = 1:num_algs
% %         nexttile;
% %         
% %         W_curr = W_all{a_idx};
% %         alignment_data = log10(abs(W_curr' * W_star) + 1e-16);
% %         
% %         imagesc(alignment_data);
% %         clim([-10, 0]); % 严格限定各子图的色彩映照范围
% %         axis square;
% %         
% %         % 设置清晰轴刻度与样式
% %         set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 8);
% %         
% %         % 构造标题
% %         if a_idx <= 2
% %             alg_title_str = sprintf('%s (Full)', alg_base_names{a_idx});
% %         else
% %             alg_title_str = sprintf('%s (t=%d)', alg_base_names{a_idx}, t_curr);
% %         end
% %         
% %         title(sprintf('%s\n%s', alg_title_str, mat_name), ...
% %               'FontSize', 8, 'FontWeight', 'bold');
% %           
% %         % 仅在最左列和最底行添加标签，保持画面整洁
% %         if a_idx == 1
% %             ylabel('$\mathbf{W}$', 'Interpreter', 'latex', 'FontSize', 10);
% %         end
% %         if m_idx == 3
% %             xlabel('$\mathbf{W}_*$', 'Interpreter', 'latex', 'FontSize', 10);
% %         end
% %     end
% % end
% % 
% % % 配置全局唯一右侧 Colorbar
% % cb = colorbar;
% % cb.Layout.Tile = 'east';
% % cb.Label.String = 'log_{10} |W^T W_*|';
% % cb.Label.FontSize = 10;
% % cb.TickDirection = 'out';
% % 
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 30000; end
% %     if nargin < 2, n = 300; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:n
% %         xj = sprand(m, 1, density);
% %         yj = sprand(n, 1, density);
% %         
% %         if j <= 20
% %             c1 = 10000 / (j^2); % A1: 快速衰减
% %             c2 = 1000 / j;       % A2: 中速衰减
% %             c3 = 100 / (j^0.5);   % A3: 慢速衰减
% %         else
% %             c1 = 1 / (j^2);     % A1 尾部衰减
% %             c2 = 1 / j;         % A2 尾部衰减
% %             c3 = 1 / (j^0.5);   % A3 尾部衰减
% %         end
% %         
% %         A1 = A1 + c1 * (xj * yj');
% %         A2 = A2 + c2 * (xj * yj');
% %         A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % function [U, S, V] = rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [W, S, V] = svd(Q' * A, 'econ'); 
% %     U = Q * W;
% % end
% % 
% % function W = gn_c_w(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     W = Q * W_tmp;
% % end
% % 
% % function W = ps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A * Psi;
% %         [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% %         W = Q_W * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A' * Psi;
% %         [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% %         W = Psi * U_m;
% %     end
% % end
% % 
% % function W = ss_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(n, d);
% %         X = A * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(m, d);
% %         X = A' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% % 
% % function W = tps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% 
% 
% 
% % %% Example 5.1 - Figure 3 (三个衰减矩阵与 5 种算法热力图对比)
% % clear; clc; close all;
% % 
% % rng(42); % 固定随机数种子
% % 
% % % =========================================================================
% % % 1. 参数设置
% % % =========================================================================
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5;
% % d = k + l; % 随机投影维度 (35)
% % 
% % % 设置 3 个矩阵分别对应的子采样列数/行数 t
% % t_vals = [160, 200, 240]; % 分别对应 A1, A2, A3
% % 
% % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % 
% % matrix_list = {
% %     A1, 'A_1 (Fast Decay: p=3.0)';
% %     A2, 'A_2 (Medium Decay: p=1.5)';
% %     A3, 'A_3 (Slow Decay: p=0.5)'
% % };
% % 
% % % 算法基础名称列表（5 种算法）
% % alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % num_algs = length(alg_base_names);
% % 
% % % =========================================================================
% % % 2. 循环处理每一个矩阵：在同一张 Figure 生成 3x5 的对齐度热力图
% % % =========================================================================
% % % 创建总热力图 Figure (3 行 矩阵 x 5 列 算法)
% % figure('Name', 'Figure 3 - Alignments for All Matrices across 5 Algorithms', ...
% %        'Position', [50, 50, 1500, 900]);
% % 
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     t_curr = t_vals(m_idx); % 提取当前矩阵指定的 t 值
% %     
% %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% %     W_star = U_full(:, 1:k);
% %     
% %     % -----------------------------------------------------------------
% %     % 算法计算
% %     % -----------------------------------------------------------------
% %     % (1) Standard RSVD (全矩阵，不依赖 t，作为性能基线)
% %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% %     W_rsvd = U_rsvd(:, 1:k);
% %     
% %     % (2) Alg 5-1: GN-c-W (全矩阵，不依赖 t，作为基线)
% %     W_gn = gn_c_w(A_curr, k, l);
% %     W_gn = W_gn(:, 1:k);
% %     
% %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% %     W_ps = ps_gn_c(A_curr, k, l, t_curr);
% %     W_ps = W_ps(:, 1:k);
% %     
% %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% %     W_ss = ss_gn_c(A_curr, k, l, t_curr);
% %     W_ss = W_ss(:, 1:k);
% %     
% %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c)
% %     W_tps = tps_gn_c(A_curr, k, l, t_curr);
% %     W_tps = W_tps(:, 1:k);
% %     
% %     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% %     
% %     % -----------------------------------------------------------------
% %     % 绘制当前矩阵（第 m_idx 行）的 5 个算法子图
% %     % -----------------------------------------------------------------
% %     for a_idx = 1:num_algs
% %         subplot_idx = (m_idx - 1) * num_algs + a_idx;
% %         subplot(3, num_algs, subplot_idx);
% %         
% %         W_curr = W_all{a_idx};
% %         imagesc(log10(abs(W_curr' * W_star) + 1e-16));
% %         colorbar;
% %         
% %         % 构造标题
% %         if a_idx <= 2
% %             alg_title_str = sprintf('%s (Full)', alg_base_names{a_idx});
% %         else
% %             alg_title_str = sprintf('%s (t=%d)', alg_base_names{a_idx}, t_curr);
% %         end
% %         
% %         title(sprintf('%s\n[%s]', alg_title_str, mat_name), 'FontSize', 7);
% %         xlabel('W_*'); ylabel('W');
% %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% %         axis square;
% %     end
% % end
% % 
% % % =========================================================================
% % % 应用高级自定义热力图配色 (深空蓝 -> 湖绿 -> 亮黄)
% % % =========================================================================
% % v = [-10, -8, -6, -4, -2, -0.8, -0.2, 0];
% % 
% % color_nodes = [
% %     0.00, 0.00, 0.04;   % -10.0: 极深黑紫 (背景)
% %     0.20, 0.08, 0.38;   %  -8.0: 暗紫
% %     0.47, 0.10, 0.48;   %  -6.0: 紫红
% %     0.73, 0.22, 0.40;   %  -4.0: 玫瑰红
% %     0.93, 0.42, 0.30;   %  -2.0: 珊瑚橙
% %     0.98, 0.68, 0.28;   %  -0.8: 亮金黄
% %     0.98, 0.96, 0.59;   %  -0.2: 明黄
% %     1.00, 1.00, 1.00    %   0.0: 纯白高亮
% % ];
% % 
% % % 2. 连续平滑插值 256 色阶
% % v_grid = linspace(-10, 0, 256);
% % custom_cmap = interp1(v, color_nodes, v_grid, 'pchip');
% % 
% % % 3. 应用色卡与设定
% % colormap(custom_cmap);
% % clim([-10, 0]);
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % % --- 测试矩阵生成函数 ---
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 30000; end
% %     if nargin < 2, n = 300; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:n
% %         xj = sprand(m, 1, density);
% %         yj = sprand(n, 1, density);
% %         
% %         if j <= 20
% %             c1 = 10000 / (j^2); % A1: 快速衰减
% %             c2 = 1000 / j;       % A2: 中速衰减
% %             c3 = 100 / (j^0.5);   % A3: 慢速衰减
% %         else
% %             c1 = 1 / (j^2);     % A1 尾部衰减
% %             c2 = 1 / j;         % A2 尾部衰减
% %             c3 = 1 / (j^0.5);   % A3 尾部衰减
% %         end
% %         
% %         A1 = A1 + c1 * (xj * yj');
% %         A2 = A2 + c2 * (xj * yj');
% %         A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % % --- 1. 标准 RSVD ---
% % function [U, S, V] = rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [W, S, V] = svd(Q' * A, 'econ'); 
% %     U = Q * W;
% % end
% % 
% % % --- 2. Algorithm 5-1: GN-c-W ---
% % function W = gn_c_w(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     W = Q * W_tmp;
% % end
% % 
% % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % function W = ps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A * Psi;
% %         [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% %         W = Q_W * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A' * Psi;
% %         [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% %         W = Psi * U_m;
% %     end
% % end
% % 
% % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % function W = ss_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(n, d);
% %         X = A * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(m, d);
% %         X = A' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% % 
% % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % function W = tps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% 
% 
% 
% 
% 
% 
% % %% Example 5.1 - Figure 3 (三个衰减矩阵与 5 种算法热力图对比)
% % clear; clc; close all;
% % rng(42); % 固定随机数种子
% % % =========================================================================
% % % 1. 参数设置
% % % =========================================================================
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5;
% % d = k + l; % 随机投影维度 (35)
% % % 设置 3 个矩阵分别对应的子采样列数/行数 t
% % t_vals = [160, 200, 240]; % 分别对应 A1, A2, A3
% % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % matrix_list = {
% %     A1, 'A_1 (Fast Decay: p=3.0)';
% %     A2, 'A_2 (Medium Decay: p=1.5)';
% %     A3, 'A_3 (Slow Decay: p=0.5)'
% % };
% % % 算法基础名称列表（5 种算法）
% % alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % num_algs = length(alg_base_names);
% % % =========================================================================
% % % 2. 循环处理每一个矩阵：在同一张 Figure 生成 3x5 的对齐度热力图
% % % =========================================================================
% % % 创建总热力图 Figure (3 行 矩阵 x 5 列 算法)
% % figure('Name', 'Figure 3 - Alignments for All Matrices across 5 Algorithms', ...
% %        'Position', [50, 50, 1500, 900]);
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     t_curr = t_vals(m_idx); % 提取当前矩阵指定的 t 值
% %     
% %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% %     W_star = U_full(:, 1:k);
% %     
% %     % -----------------------------------------------------------------
% %     % 算法计算
% %     % -----------------------------------------------------------------
% %     % (1) Standard RSVD (全矩阵，不依赖 t，作为性能基线)
% %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% %     W_rsvd = U_rsvd(:, 1:k);
% %     
% %     % (2) Alg 5-1: GN-c-W (全矩阵，不依赖 t，作为基线)
% %     W_gn = gn_c_w(A_curr, k, l);
% %     W_gn = W_gn(:, 1:k);
% %     
% %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% %     W_ps = ps_gn_c(A_curr, k, l, t_curr);
% %     W_ps = W_ps(:, 1:k);
% %     
% %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% %     W_ss = ss_gn_c(A_curr, k, l, t_curr);
% %     W_ss = W_ss(:, 1:k);
% %     
% %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c)
% %     W_tps = tps_gn_c(A_curr, k, l, t_curr);
% %     W_tps = W_tps(:, 1:k);
% %     
% %     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% %     
% %     % -----------------------------------------------------------------
% %     % 绘制当前矩阵（第 m_idx 行）的 5 个算法子图
% %     % -----------------------------------------------------------------
% %     for a_idx = 1:num_algs
% %         subplot_idx = (m_idx - 1) * num_algs + a_idx;
% %         subplot(3, num_algs, subplot_idx);
% %         
% %         W_curr = W_all{a_idx};
% %         imagesc(log10(abs(W_curr' * W_star) + 1e-16));
% %         colorbar;
% %         
% %         % 构造标题
% %         if a_idx <= 2
% %             alg_title_str = sprintf('%s (Full)', alg_base_names{a_idx});
% %         else
% %             alg_title_str = sprintf('%s (t=%d)', alg_base_names{a_idx}, t_curr);
% %         end
% %         
% %         title(sprintf('%s\n[%s]', alg_title_str, mat_name), 'FontSize', 7);
% %         xlabel('W_*'); ylabel('W');
% %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% %         axis square;
% %     end
% % end
% % colormap turbo; % 统一更换为美观大方的 turbo 色系
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % % --- 测试矩阵生成函数 ---
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 30000; end
% %     if nargin < 2, n = 300; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:n
% %         xj = sprand(m, 1, density);
% %         yj = sprand(n, 1, density);
% %         
% %         if j <= 20
% %             c1 = 10000 / (j^2); % A1: 快速衰减
% %             c2 = 1000 / j;       % A2: 中速衰减
% %             c3 = 100 / (j^0.5);   % A3: 慢速衰减
% %         else
% %             c1 = 1 / (j^2);     % A1 尾部衰减
% %             c2 = 1 / j;         % A2 尾部衰减
% %             c3 = 1 / (j^0.5);   % A3 尾部衰减
% %         end
% %         
% %         A1 = A1 + c1 * (xj * yj');
% %         A2 = A2 + c2 * (xj * yj');
% %         A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % % --- 1. 标准 RSVD ---
% % function [U, S, V] = rsvd(A, k, l)
% %     [~, n] = size(A);
% %     [Q, ~] = qr(A * randn(n, k + l), 0);
% %     [W, S, V] = svd(Q' * A, 'econ'); 
% %     U = Q * W;
% % end
% % % --- 2. Algorithm 5-1: GN-c-W ---
% % function W = gn_c_w(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [Q, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     W = Q * W_tmp;
% % end
% % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % function W = ps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A * Psi;
% %         [Q_W, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% %         W = Q_W * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R] = qr(Z, 0);
% %         
% %         W_mat = A' * Psi;
% %         [~, R_W] = qr(W_mat, 0);
% %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% %         W = Psi * U_m;
% %     end
% % end
% % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % function W = ss_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(n, d);
% %         X = A * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(m, d);
% %         X = A' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % function W = tps_gn_c(A, k, l, t)
% %     d = k + l;
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, d);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = As * Psi;
% %         W_mat = A' * Phi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat') * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W_mat = As' * Psi;
% %         [Q_Z, R_Z] = qr(Z, 0);
% %         [~, R_W] = qr(W_mat, 0);
% %         M = R_Z * (pinv(R_hat) * R_W');
% %         [U_m, ~, ~] = svd(M, 'econ');
% %         W = Q_Z * U_m;
% %     end
% % end
% % 
% % 
% % 
% % % %% Example 5.1 - Figure 3 (三个衰减矩阵与 5 种算法热力图对比)
% % % clear; clc; close all;
% % % rng(42); % 固定随机数种子
% % % 
% % % % =========================================================================
% % % % 1. 参数设置
% % % % =========================================================================
% % % m = 10000; n = 3000; density = 0.025;
% % % k = 30; l = 5;
% % % d = k + l; % 随机投影维度 (35)
% % % 
% % % % 设置 3 个矩阵分别对应的子采样列数/行数 t
% % % t_vals = [160, 200, 240]; % 分别对应 A1, A2, A3
% % % 
% % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % matrix_list = {
% % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % };
% % % 
% % % % 算法基础名称列表（5 种算法）
% % % alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % % num_algs = length(alg_base_names);
% % % 
% % % % =========================================================================
% % % % 2. 循环处理每一个矩阵：在同一张 Figure 生成 3x5 的对齐度热力图
% % % % =========================================================================
% % % % 创建总热力图 Figure (3 行 矩阵 x 5 列 算法)
% % % figure('Name', 'Figure 3 - Alignments for All Matrices across 5 Algorithms', ...
% % %        'Position', [50, 50, 1500, 900]);
% % % 
% % % for m_idx = 1:3
% % %     A_curr = matrix_list{m_idx, 1};
% % %     mat_name = matrix_list{m_idx, 2};
% % %     t_curr = t_vals(m_idx); % 提取当前矩阵指定的 t 值
% % %     
% % %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% % %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% % %     W_star = U_full(:, 1:k);
% % %     
% % %     % -----------------------------------------------------------------
% % %     % 算法计算
% % %     % -----------------------------------------------------------------
% % %     % (1) Standard RSVD (全矩阵，不依赖 t，作为性能基线)
% % %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% % %     W_rsvd = U_rsvd(:, 1:k);
% % %     
% % %     % (2) Alg 5-1: GN-c-W (全矩阵，不依赖 t，作为基线)
% % %     W_gn = gn_c_w(A_curr, k, l);
% % %     W_gn = W_gn(:, 1:k);
% % %     
% % %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% % %     W_ps = ps_gn_c(A_curr, k, l, t_curr);
% % %     W_ps = W_ps(:, 1:k);
% % %     
% % %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% % %     W_ss = ss_gn_c(A_curr, k, l, t_curr);
% % %     W_ss = W_ss(:, 1:k);
% % %     
% % %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c)
% % %     W_tps = tps_gn_c(A_curr, k, l, t_curr);
% % %     W_tps = W_tps(:, 1:k);
% % %     
% % %     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% % %     
% % %     % -----------------------------------------------------------------
% % %     % 绘制当前矩阵（第 m_idx 行）的 5 个算法子图
% % %     % -----------------------------------------------------------------
% % %     for a_idx = 1:num_algs
% % %         subplot_idx = (m_idx - 1) * num_algs + a_idx;
% % %         subplot(3, num_algs, subplot_idx);
% % %         
% % %         W_curr = W_all{a_idx};
% % %         imagesc(log10(abs(W_curr' * W_star) + 1e-16));
% % %         colorbar;
% % %         
% % %         % 构造标题
% % %         if a_idx <= 2
% % %             alg_title_str = sprintf('%s (Full)', alg_base_names{a_idx});
% % %         else
% % %             alg_title_str = sprintf('%s (t=%d)', alg_base_names{a_idx}, t_curr);
% % %         end
% % %         
% % %         title(sprintf('%s\n[%s]', alg_title_str, mat_name), 'FontSize', 7);
% % %         xlabel('W_*'); ylabel('W');
% % %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % %         axis square;
% % %     end
% % % end
% % % colormap jet;
% % % 
% % % % =========================================================================
% % % % 算法与辅助函数库
% % % % =========================================================================
% % % % --- 测试矩阵生成函数 ---
% % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % %     if nargin < 1, m = 30000; end
% % %     if nargin < 2, n = 300; end
% % %     if nargin < 3, density = 0.025; end
% % %     
% % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % %     
% % %     for j = 1:n
% % %         xj = sprand(m, 1, density);
% % %         yj = sprand(n, 1, density);
% % %         
% % %         if j <= 20
% % %             c1 = 10000 / (j^2); % A1: 快速衰减
% % %             c2 = 1000 / j;       % A2: 中速衰减
% % %             c3 = 100 / (j^0.5);   % A3: 慢速衰减
% % %         else
% % %             c1 = 1 / (j^2);     % A1 尾部衰减
% % %             c2 = 1 / j;         % A2 尾部衰减
% % %             c3 = 1 / (j^0.5);   % A3 尾部衰减
% % %         end
% % %         
% % %         A1 = A1 + c1 * (xj * yj');
% % %         A2 = A2 + c2 * (xj * yj');
% % %         A3 = A3 + c3 * (xj * yj');
% % %     end
% % % end
% % % 
% % % % --- 1. 标准 RSVD ---
% % % function [U, S, V] = rsvd(A, k, l)
% % %     [~, n] = size(A);
% % %     [Q, ~] = qr(A * randn(n, k + l), 0);
% % %     [W, S, V] = svd(Q' * A, 'econ'); 
% % %     U = Q * W;
% % % end
% % % 
% % % % --- 2. Algorithm 5-1: GN-c-W ---
% % % function W = gn_c_w(A, k, l)
% % %     d = k + l;
% % %     [~, n] = size(A);
% % %     Omega = randn(n, d);
% % %     [Omega_r, ~] = qr(A * Omega, 0);
% % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % %     [Q, R] = qr(A * Omega_c, 0);
% % %     
% % %     R_hat_T = R_hat';
% % %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % %     W = Q * W_tmp;
% % % end
% % % 
% % % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % function W = ps_gn_c(A, k, l, t)
% % %     d = k + l;
% % %     [m, n] = size(A);
% % %     if m <= n
% % %         t = min(t, n);
% % %         col_idx = randperm(n, t);
% % %         As = A(:, col_idx);
% % %         Omega = randn(t, d);
% % %         X = As * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A' * Phi;
% % %         [Psi, R] = qr(Z, 0);
% % %         
% % %         W_mat = A * Psi;
% % %         [Q_W, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% % %         W = Q_W * U_m;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(t, d);
% % %         X = As' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A * Phi;
% % %         [Psi, R] = qr(Z, 0);
% % %         
% % %         W_mat = A' * Psi;
% % %         [~, R_W] = qr(W_mat, 0);
% % %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% % %         W = Psi * U_m;
% % %     end
% % % end
% % % 
% % % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % function W = ss_gn_c(A, k, l, t)
% % %     d = k + l;
% % %     [m, n] = size(A);
% % %     if m <= n
% % %         t = min(t, n);
% % %         col_idx = randperm(n, t);
% % %         As = A(:, col_idx);
% % %         Omega = randn(n, d);
% % %         X = A * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As' * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = As * Psi;
% % %         W_mat = A' * Phi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         M = R_Z * (pinv(R_hat') * R_W');
% % %         [U_m, ~, ~] = svd(M, 'econ');
% % %         W = Q_Z * U_m;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(m, d);
% % %         X = A' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A * Phi;
% % %         W_mat = As' * Psi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         M = R_Z * (pinv(R_hat) * R_W');
% % %         [U_m, ~, ~] = svd(M, 'econ');
% % %         W = Q_Z * U_m;
% % %     end
% % % end
% % % 
% % % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % function W = tps_gn_c(A, k, l, t)
% % %     d = k + l;
% % %     [m, n] = size(A);
% % %     if m <= n
% % %         t = min(t, n);
% % %         col_idx = randperm(n, t);
% % %         As = A(:, col_idx);
% % %         Omega = randn(t, d);
% % %         X = As * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As' * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = As * Psi;
% % %         W_mat = A' * Phi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         M = R_Z * (pinv(R_hat') * R_W');
% % %         [U_m, ~, ~] = svd(M, 'econ');
% % %         W = Q_Z * U_m;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(t, d);
% % %         X = As' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A * Phi;
% % %         W_mat = As' * Psi;
% % %         [Q_Z, R_Z] = qr(Z, 0);
% % %         [~, R_W] = qr(W_mat, 0);
% % %         M = R_Z * (pinv(R_hat) * R_W');
% % %         [U_m, ~, ~] = svd(M, 'econ');
% % %         W = Q_Z * U_m;
% % %     end
% % % end
% % % 
% % % 
% % % 
% % % % %% Example 5.1 - Figure 3 & 计算效率对比分析 (按同一矩阵在不同 t 值下展开)
% % % % clear; clc; close all;
% % % % rng(42); % 固定随机数种子
% % % % 
% % % % % =========================================================================
% % % % % 1. 参数设置
% % % % % =========================================================================
% % % % m = 10000; n = 3000; density = 0.025;
% % % % k = 30; l = 5;
% % % % d = k + l; % 随机投影维度 (35)
% % % % 
% % % % % 设置 3 个均匀的子采样列数/行数 t
% % % % t_vals = round(linspace(140, 280, 3)); % [140, 210, 280]
% % % % num_t = length(t_vals);
% % % % 
% % % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % % matrix_list = {
% % % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % % };
% % % % 
% % % % % 算法基础名称列表（5 种算法）
% % % % alg_base_names = {'RSVD', 'GN-c-W', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % % % num_algs = length(alg_base_names);
% % % % 
% % % % % 用于存储 3 个矩阵在不同 t 和算法下的耗时数据: cell(3,1), 内部为 [num_algs x num_t] 矩阵
% % % % time_records = cell(3, 1);
% % % % 
% % % % % =========================================================================
% % % % % 2. 循环处理每一个矩阵：生成不同 t 下的 3x5 对齐度热力图 & 记录耗时
% % % % % =========================================================================
% % % % for m_idx = 1:3
% % % %     A_curr = matrix_list{m_idx, 1};
% % % %     mat_name = matrix_list{m_idx, 2};
% % % %     
% % % %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% % % %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% % % %     W_star = U_full(:, 1:k);
% % % %     
% % % %     % 初始化当前矩阵的耗时矩阵: 行代表算法，列代表 t 值
% % % %     T_mat = zeros(num_algs, num_t);
% % % %     
% % % %     % 创建当前矩阵的热力图 Figure (3 行 t 值 x 5 列 算法)
% % % %     fig_name = sprintf('Figure 3.%d - Alignments for %s across t', m_idx, mat_name);
% % % %     figure('Name', fig_name, 'Position', [50, 50, 1500, 850]);
% % % %     
% % % %     for t_idx = 1:num_t
% % % %         t_curr = t_vals(t_idx);
% % % %         
% % % %         % -----------------------------------------------------------------
% % % %         % 算法计算与耗时记录
% % % %         % -----------------------------------------------------------------
% % % %         % (1) Standard RSVD (全矩阵，不依赖 t，作为性能/耗时基线)
% % % %         tic;
% % % %         [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% % % %         W_rsvd = U_rsvd(:, 1:k);
% % % %         t1 = toc;
% % % %         
% % % %         % (2) Alg 5-1: GN-c-W (全矩阵，不依赖 t，作为基线)
% % % %         tic;
% % % %         W_gn = gn_c_w(A_curr, k, l);
% % % %         W_gn = W_gn(:, 1:k);
% % % %         t2 = toc;
% % % %         
% % % %         % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% % % %         tic;
% % % %         W_ps = ps_gn_c(A_curr, k, l, t_curr);
% % % %         W_ps = W_ps(:, 1:k);
% % % %         t3 = toc;
% % % %         
% % % %         % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% % % %         tic;
% % % %         W_ss = ss_gn_c(A_curr, k, l, t_curr);
% % % %         W_ss = W_ss(:, 1:k);
% % % %         t4 = toc;
% % % %         
% % % %         % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c)
% % % %         tic;
% % % %         W_tps = tps_gn_c(A_curr, k, l, t_curr);
% % % %         W_tps = W_tps(:, 1:k);
% % % %         t5 = toc;
% % % %         
% % % %         % 保存本次 t 值下的各算法耗时
% % % %         T_mat(:, t_idx) = [t1; t2; t3; t4; t5];
% % % %         
% % % %         W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% % % %         
% % % %         % -----------------------------------------------------------------
% % % %         % 绘制当前 t 值（第 t_idx 行）的 5 个算法子图
% % % %         % -----------------------------------------------------------------
% % % %         for a_idx = 1:num_algs
% % % %             subplot_idx = (t_idx - 1) * num_algs + a_idx;
% % % %             subplot(num_t, num_algs, subplot_idx);
% % % %             
% % % %             W_curr = W_all{a_idx};
% % % %             imagesc(log10(abs(W_curr' * W_star) + 1e-16));
% % % %             colorbar;
% % % %             
% % % %             % 构造标题
% % % %             if a_idx <= 2
% % % %                 alg_title_str = sprintf('%s (Full)', alg_base_names{a_idx});
% % % %             else
% % % %                 alg_title_str = sprintf('%s (t=%d)', alg_base_names{a_idx}, t_curr);
% % % %             end
% % % %             
% % % %             title(sprintf('%s\n[%s, Row t=%d]', alg_title_str, mat_name, t_curr), 'FontSize', 7);
% % % %             xlabel('W_*'); ylabel('W');
% % % %             clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % % %             axis square;
% % % %         end
% % % %     end
% % % %     colormap jet;
% % % %     
% % % %     % 保存当前矩阵的耗时记录
% % % %     time_records{m_idx} = T_mat;
% % % % end
% % % % 
% % % % % =========================================================================
% % % % % 3. 绘制每个矩阵在不同 t 值下的计算效率（耗时）对比图
% % % % % =========================================================================
% % % % figure('Name', 'Computational Time Comparison for Each Matrix across t', ...
% % % %        'Position', [100, 150, 1500, 450], 'Color', [1 1 1]);
% % % % 
% % % % % 配色方案
% % % % colors = [
% % % %     0.00, 0.45, 0.74;  % RSVD - 蓝
% % % %     0.85, 0.33, 0.10;  % GN-c-W - 红
% % % %     0.92, 0.69, 0.12;  % PS-GN-c - 黄
% % % %     0.49, 0.18, 0.56;  % SS-GN-c - 紫
% % % %     0.46, 0.67, 0.18   % TPS-GN-c - 绿
% % % % ];
% % % % 
% % % % for m_idx = 1:3
% % % %     subplot(1, 3, m_idx);
% % % %     T_mat = time_records{m_idx}; % [num_algs x num_t]
% % % %     
% % % %     % 分组柱状图对比耗时（横坐标为 t，每个 t 下按算法分组）
% % % %     b = bar(t_vals, T_mat', 'grouped');
% % % %     for c_idx = 1:num_algs
% % % %         b(c_idx).FaceColor = colors(c_idx, :);
% % % %     end
% % % %     
% % % %     grid on;
% % % %     xlabel('Subsampling Parameter (t)', 'FontSize', 10, 'FontWeight', 'bold');
% % % %     ylabel('Execution Time (seconds)', 'FontSize', 10, 'FontWeight', 'bold');
% % % %     title(sprintf('Computation Time (%s)', matrix_list{m_idx, 2}), 'FontSize', 10, 'FontWeight', 'bold');
% % % %     legend(alg_base_names, 'Location', 'northwest', 'FontSize', 8);
% % % %     set(gca, 'XTick', t_vals);
% % % % end
% % % % 
% % % % % =========================================================================
% % % % % 4. 在命令行打印输出耗时统计表格
% % % % % =========================================================================
% % % % fprintf('\n=======================================================================\n');
% % % % fprintf('                     各个矩阵在不同 t 值下算法耗时汇总 (秒)\n');
% % % % fprintf('=======================================================================\n');
% % % % for m_idx = 1:3
% % % %     fprintf('>>> 矩阵: %s\n', matrix_list{m_idx, 2});
% % % %     T_mat = time_records{m_idx};
% % % %     fprintf('%-12s', 'Algorithm');
% % % %     for t_idx = 1:num_t
% % % %         fprintf(' | t = %-4d', t_vals(t_idx));
% % % %     end
% % % %     fprintf('\n-----------------------------------------------------------------------\n');
% % % %     for a_idx = 1:num_algs
% % % %         fprintf('%-12s', alg_base_names{a_idx});
% % % %         for t_idx = 1:num_t
% % % %             fprintf(' | %7.4f s', T_mat(a_idx, t_idx));
% % % %         end
% % % %         fprintf('\n');
% % % %     end
% % % %     fprintf('-----------------------------------------------------------------------\n\n');
% % % % end
% % % % 
% % % % % =========================================================================
% % % % % 算法与辅助函数库
% % % % % =========================================================================
% % % % 
% % % % % --- 测试矩阵生成函数 ---
% % % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % % %     if nargin < 1, m = 30000; end
% % % %     if nargin < 2, n = 300; end
% % % %     if nargin < 3, density = 0.025; end
% % % %     
% % % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % % %     
% % % %     for j = 1:n
% % % %         xj = sprand(m, 1, density);
% % % %         yj = sprand(n, 1, density);
% % % %         
% % % %         if j <= 20
% % % %             c1 = 10000 / (j^2); % A1: 快速衰减
% % % %             c2 = 100 / j;       % A2: 中速衰减
% % % %             c3 = 10 / (j^0.5);   % A3: 慢速衰减
% % % %         else
% % % %             c1 = 1 / (j^2);     % A1 尾部衰减
% % % %             c2 = 1 / j;         % A2 尾部衰减
% % % %             c3 = 1 / (j^0.5);   % A3 尾部衰减
% % % %         end
% % % %         
% % % %         A1 = A1 + c1 * (xj * yj');
% % % %         A2 = A2 + c2 * (xj * yj');
% % % %         A3 = A3 + c3 * (xj * yj');
% % % %     end
% % % % end
% % % % 
% % % % % --- 1. 标准 RSVD ---
% % % % function [U, S, V] = rsvd(A, k, l)
% % % %     [~, n] = size(A);
% % % %     [Q, ~] = qr(A * randn(n, k + l), 0);
% % % %     [W, S, V] = svd(Q' * A, 'econ'); 
% % % %     U = Q * W;
% % % % end
% % % % 
% % % % % --- 2. Algorithm 5-1: GN-c-W ---
% % % % function W = gn_c_w(A, k, l)
% % % %     d = k + l;
% % % %     [~, n] = size(A);
% % % %     Omega = randn(n, d);
% % % %     [Omega_r, ~] = qr(A * Omega, 0);
% % % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % % %     [Q, R] = qr(A * Omega_c, 0);
% % % %     
% % % %     R_hat_T = R_hat';
% % % %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % % %     W = Q * W_tmp;
% % % % end
% % % % 
% % % % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % % function W = ps_gn_c(A, k, l, t)
% % % %     d = k + l;
% % % %     [m, n] = size(A);
% % % %     if m <= n
% % % %         t = min(t, n);
% % % %         col_idx = randperm(n, t);
% % % %         As = A(:, col_idx);
% % % %         Omega = randn(t, d);
% % % %         X = As * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Z = A' * Phi;
% % % %         [Psi, R] = qr(Z, 0);
% % % %         
% % % %         W_mat = A * Psi;
% % % %         [Q_W, R_W] = qr(W_mat, 0);
% % % %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% % % %         W = Q_W * U_m;
% % % %     else
% % % %         t = min(t, m);
% % % %         row_idx = randperm(m, t);
% % % %         As = A(row_idx, :);
% % % %         Omega = randn(t, d);
% % % %         X = As' * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Z = A * Phi;
% % % %         [Psi, R] = qr(Z, 0);
% % % %         
% % % %         W_mat = A' * Psi;
% % % %         [~, R_W] = qr(W_mat, 0);
% % % %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% % % %         W = Psi * U_m;
% % % %     end
% % % % end
% % % % 
% % % % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % % function W = ss_gn_c(A, k, l, t)
% % % %     d = k + l;
% % % %     [m, n] = size(A);
% % % %     if m <= n
% % % %         t = min(t, n);
% % % %         col_idx = randperm(n, t);
% % % %         As = A(:, col_idx);
% % % %         Omega = randn(n, d);
% % % %         X = A * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As' * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = As * Psi;
% % % %         W_mat = A' * Phi;
% % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % %         [~, R_W] = qr(W_mat, 0);
% % % %         M = R_Z * (pinv(R_hat') * R_W');
% % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % %         W = Q_Z * U_m;
% % % %     else
% % % %         t = min(t, m);
% % % %         row_idx = randperm(m, t);
% % % %         As = A(row_idx, :);
% % % %         Omega = randn(m, d);
% % % %         X = A' * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = A * Phi;
% % % %         W_mat = As' * Psi;
% % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % %         [~, R_W] = qr(W_mat, 0);
% % % %         M = R_Z * (pinv(R_hat) * R_W');
% % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % %         W = Q_Z * U_m;
% % % %     end
% % % % end
% % % % 
% % % % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % % function W = tps_gn_c(A, k, l, t)
% % % %     d = k + l;
% % % %     [m, n] = size(A);
% % % %     if m <= n
% % % %         t = min(t, n);
% % % %         col_idx = randperm(n, t);
% % % %         As = A(:, col_idx);
% % % %         Omega = randn(t, d);
% % % %         X = As * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As' * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = As * Psi;
% % % %         W_mat = A' * Phi;
% % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % %         [~, R_W] = qr(W_mat, 0);
% % % %         M = R_Z * (pinv(R_hat') * R_W');
% % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % %         W = Q_Z * U_m;
% % % %     else
% % % %         t = min(t, m);
% % % %         row_idx = randperm(m, t);
% % % %         As = A(row_idx, :);
% % % %         Omega = randn(t, d);
% % % %         X = As' * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = A * Phi;
% % % %         W_mat = As' * Psi;
% % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % %         [~, R_W] = qr(W_mat, 0);
% % % %         M = R_Z * (pinv(R_hat) * R_W');
% % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % %         W = Q_Z * U_m;
% % % %     end
% % % % end
% % % % 
% % % % 
% % % % % %% Example 5.1 - Figure 3 (不同衰减速度矩阵/左奇异向量热力图对比 - 5 种算法)
% % % % % clear; clc; close all;
% % % % % rng(42); % 固定随机数种子
% % % % % 
% % % % % % 1. 参数设置
% % % % % m = 10000; n = 3000; density = 0.025;
% % % % % k = 30; l = 5;
% % % % % d = k + l; % 随机投影维度 (45)
% % % % % 
% % % % % % 设置三个均匀的子采样列数/行数 t
% % % % % t_vals = round(linspace(140, 280, 3)); % [100, 1550, 3000]
% % % % % 
% % % % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % % % matrix_list = {
% % % % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % % % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % % % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % % % };
% % % % % 
% % % % % % 使用第 2 个均匀 t 值作为主绘图对比参数
% % % % % t_default = t_vals(3); 
% % % % % 
% % % % % % 算法名称列表（5 种算法）
% % % % % alg_names = {
% % % % %     'RSVD';
% % % % %     'Alg 5-1: GN-c-W';
% % % % %     sprintf('PS-GN-c (Alg 4-1, t=%d)', t_default);
% % % % %     sprintf('SS-GN-c (Alg 4-2, t=%d)', t_default);
% % % % %     sprintf('TPS-GN-c (Alg 4-3, t=%d)', t_default)
% % % % % };
% % % % % 
% % % % % figure('Name', 'Figure 3 - Alignment Matrix Heatmaps (3 Decay Rates & 5 Algorithms)', 'Position', [50, 50, 1500, 900]);
% % % % % 
% % % % % % 3. 循环计算 3 种矩阵下 5 种算法的左奇异向量对齐度 |W' * W_star|
% % % % % for m_idx = 1:3
% % % % %     A_curr = matrix_list{m_idx, 1};
% % % % %     mat_name = matrix_list{m_idx, 2};
% % % % %     
% % % % %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% % % % %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% % % % %     W_star = U_full(:, 1:k);
% % % % %     
% % % % %     % (1) Standard RSVD
% % % % %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% % % % %     W_rsvd = U_rsvd(:, 1:k);
% % % % %     
% % % % %     % (2) Alg 5-1: GN-c-W
% % % % %     W_gn = gn_c_w(A_curr, k, l);
% % % % %     W_gn = W_gn(:, 1:k);
% % % % %     
% % % % %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% % % % %     W_ps = ps_gn_c(A_curr, k, l, t_default);
% % % % %     W_ps = W_ps(:, 1:k);
% % % % %     
% % % % %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% % % % %     W_ss = ss_gn_c(A_curr, k, l, t_default);
% % % % %     W_ss = W_ss(:, 1:k);
% % % % %     
% % % % %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c)
% % % % %     W_tps = tps_gn_c(A_curr, k, l, t_default);
% % % % %     W_tps = W_tps(:, 1:k);
% % % % %     
% % % % %     W_all = {W_rsvd, W_gn, W_ps, W_ss, W_tps};
% % % % %     
% % % % %     % 绘制 3 行 x 5 列 子图热力图
% % % % %     for a_idx = 1:5
% % % % %         subplot_idx = (m_idx - 1) * 5 + a_idx;
% % % % %         subplot(3, 5, subplot_idx);
% % % % %         
% % % % %         W_curr = W_all{a_idx};
% % % % %         imagesc(log10(abs(W_curr' * W_star) + 1e-16));
% % % % %         colorbar;
% % % % %         
% % % % %         title(sprintf('%s\n[%s]', alg_names{a_idx}, mat_name), 'FontSize', 8);
% % % % %         xlabel('W_*'); ylabel('W');
% % % % %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % % % %         axis square;
% % % % %     end
% % % % % end
% % % % % colormap jet;
% % % % % 
% % % % % % 输出 3 个均匀 t 值下的运行状态信息
% % % % % fprintf('已完成测试！使用的 3 个均匀子采样列数 t 分别为: t1 = %d, t2 = %d, t3 = %d\n', ...
% % % % %         t_vals(1), t_vals(2), t_vals(3));
% % % % % 
% % % % % % =========================================================================
% % % % % % 算法与辅助函数库
% % % % % % =========================================================================
% % % % % 
% % % % % % --- 测试矩阵生成函数 ---
% % % % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % % % %     if nargin < 1, m = 30000; end
% % % % %     if nargin < 2, n = 300; end
% % % % %     if nargin < 3, density = 0.025; end
% % % % %     
% % % % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % % % %     
% % % % %     for j = 1:n
% % % % %         xj = sprand(m, 1, density);
% % % % %         yj = sprand(n, 1, density);
% % % % %         
% % % % %         if j <= 20
% % % % %             c1 = 10000 / (j^2); % A1: 快速衰减
% % % % %             c2 = 100 / j;         % A2: 中速衰减
% % % % %             c3 = 10 / (j^0.5);     % A3: 慢速衰减
% % % % %         else
% % % % %             c1 = 1 / (j^2);       % A1 尾部衰减
% % % % %             c2 = 1 / j;           % A2 尾部衰减
% % % % %             c3 = 1 / (j^0.5);     % A3 尾部衰减
% % % % %         end
% % % % %         
% % % % %         A1 = A1 + c1 * (xj * yj');
% % % % %         A2 = A2 + c2 * (xj * yj');
% % % % %         A3 = A3 + c3 * (xj * yj');
% % % % %     end
% % % % % end
% % % % % 
% % % % % % --- 1. 标准 RSVD ---
% % % % % function [U, S, V] = rsvd(A, k, l)
% % % % %     [~, n] = size(A);
% % % % %     [Q, ~] = qr(A * randn(n, k + l), 0);
% % % % %     [W, S, V] = svd(Q' * A, 'econ'); 
% % % % %     U = Q * W;
% % % % % end
% % % % % 
% % % % % % --- 2. Algorithm 5-1: GN-c-W ---
% % % % % function W = gn_c_w(A, k, l)
% % % % %     d = k + l;
% % % % %     [~, n] = size(A);
% % % % %     Omega = randn(n, d);
% % % % %     [Omega_r, ~] = qr(A * Omega, 0);
% % % % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % % % %     [Q, R] = qr(A * Omega_c, 0);
% % % % %     
% % % % %     R_hat_T = R_hat';
% % % % %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % % % %     W = Q * W_tmp;
% % % % % end
% % % % % 
% % % % % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % % % function W = ps_gn_c(A, k, l, t)
% % % % %     d = k + l;
% % % % %     [m, n] = size(A);
% % % % %     if m <= n
% % % % %         t = min(t, n);
% % % % %         col_idx = randperm(n, t);
% % % % %         As = A(:, col_idx);
% % % % %         Omega = randn(t, d);
% % % % %         X = As * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Z = A' * Phi;
% % % % %         [Psi, R] = qr(Z, 0);
% % % % %         
% % % % %         W_mat = A * Psi;
% % % % %         [Q_W, R_W] = qr(W_mat, 0);
% % % % %         [U_m, ~, ~] = svd(R_W*pinv(R')*R', 'econ');
% % % % %         W = Q_W * U_m;
% % % % %     else
% % % % %         t = min(t, m);
% % % % %         row_idx = randperm(m, t);
% % % % %         As = A(row_idx, :);
% % % % %         Omega = randn(t, d);
% % % % %         X = As' * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Z = A * Phi;
% % % % %         [Psi, R] = qr(Z, 0);
% % % % %         
% % % % %         W_mat = A' * Psi;
% % % % %         [~, R_W] = qr(W_mat, 0);
% % % % %         [U_m, ~, ~] = svd(R*pinv(R)*R_W', 'econ');
% % % % %         W = Psi * U_m;
% % % % %     end
% % % % % end
% % % % % 
% % % % % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % % % function W = ss_gn_c(A, k, l, t)
% % % % %     d = k + l;
% % % % %     [m, n] = size(A);
% % % % %     if m <= n
% % % % %         t = min(t, n);
% % % % %         col_idx = randperm(n, t);
% % % % %         As = A(:, col_idx);
% % % % %         Omega = randn(n, d);
% % % % %         X = A * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As' * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = As * Psi;
% % % % %         W_mat = A' * Phi;
% % % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % % %         [~, R_W] = qr(W_mat, 0);
% % % % %         M = R_Z * (pinv(R_hat') * R_W');
% % % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % % %         W = Q_Z * U_m;
% % % % %     else
% % % % %         t = min(t, m);
% % % % %         row_idx = randperm(m, t);
% % % % %         As = A(row_idx, :);
% % % % %         Omega = randn(m, d);
% % % % %         X = A' * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = A * Phi;
% % % % %         W_mat = As' * Psi;
% % % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % % %         [~, R_W] = qr(W_mat, 0);
% % % % %         M = R_Z * (pinv(R_hat) * R_W');
% % % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % % %         W = Q_Z * U_m;
% % % % %     end
% % % % % end
% % % % % 
% % % % % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % % % function W = tps_gn_c(A, k, l, t)
% % % % %     d = k + l;
% % % % %     [m, n] = size(A);
% % % % %     if m <= n
% % % % %         t = min(t, n);
% % % % %         col_idx = randperm(n, t);
% % % % %         As = A(:, col_idx);
% % % % %         Omega = randn(t, d);
% % % % %         X = As * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As' * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = As * Psi;
% % % % %         W_mat = A' * Phi;
% % % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % % %         [~, R_W] = qr(W_mat, 0);
% % % % %         M = R_Z * (pinv(R_hat') * R_W');
% % % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % % %         W = Q_Z * U_m;
% % % % %     else
% % % % %         t = min(t, m);
% % % % %         row_idx = randperm(m, t);
% % % % %         As = A(row_idx, :);
% % % % %         Omega = randn(t, d);
% % % % %         X = As' * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = A * Phi;
% % % % %         W_mat = As' * Psi;
% % % % %         [Q_Z, R_Z] = qr(Z, 0);
% % % % %         [~, R_W] = qr(W_mat, 0);
% % % % %         M = R_Z * (pinv(R_hat) * R_W');
% % % % %         [U_m, ~, ~] = svd(M, 'econ');
% % % % %         W = Q_Z * U_m;
% % % % %     end
% % % % % end
% % % % % 
% % % % % 
% % % % % 
% % % % % % %% Example 5.1 - Figure 3 (不同衰减速度矩阵/左奇异值热力图对比 - 4 种算法)
% % % % % % clear; clc; close all;
% % % % % % rng(42); % 固定随机数种子
% % % % % % 
% % % % % % % 1. 参数设置
% % % % % % m = 5000; n = 3000; density = 0.025;
% % % % % % k = 40; l = 5;
% % % % % % d = k + l; % 随机投影维度 (35)
% % % % % % 
% % % % % % % 设置三个均匀的子采样列数 t
% % % % % % t_vals = round(linspace(100, n, 3)); % [100, 200, 300]
% % % % % % 
% % % % % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % % % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % % % % matrix_list = {
% % % % % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % % % % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % % % % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % % % % };
% % % % % % 
% % % % % % % 使用第 2 个均匀 t 值 (t = 200) 作为主绘图对比参数
% % % % % % t_default = t_vals(2); 
% % % % % % 
% % % % % % % 算法名称列表（保留 4 种算法）
% % % % % % alg_names = {
% % % % % %     'RSVD';
% % % % % %     'Alg 5-1: GN-c-W';
% % % % % %     sprintf('Alg 5-2: One-Pass (t=%d)', t_default);
% % % % % %     sprintf('Alg 5-3: Two-Pass (t=%d)', t_default)
% % % % % % };
% % % % % % 
% % % % % % figure('Name', 'Figure 3 - Alignment Matrix Heatmaps (3 Decay Rates & 4 Algorithms)', 'Position', [50, 50, 1200, 900]);
% % % % % % 
% % % % % % % 3. 循环计算 3 种矩阵下 4 种算法的左奇异向量对齐度 |W' * W_star|
% % % % % % for m_idx = 1:3
% % % % % %     A_curr = matrix_list{m_idx, 1};
% % % % % %     mat_name = matrix_list{m_idx, 2};
% % % % % %     
% % % % % %     % 计算当前矩阵精确的前 k 个左奇异向量 W_star
% % % % % %     [U_full, ~, ~] = svd(full(A_curr), 'econ'); 
% % % % % %     W_star = U_full(:, 1:k);
% % % % % %     
% % % % % %     % (1) Standard RSVD
% % % % % %     [U_rsvd, ~, ~] = rsvd(A_curr, k, l);
% % % % % %     W_rsvd = U_rsvd(:, 1:k);
% % % % % %     
% % % % % %     % (2) Alg 5-1: GN-c-W
% % % % % %     W_gn = gn_c_w(A_curr, k, l);
% % % % % %     W_gn = W_gn(:, 1:k);
% % % % % %     
% % % % % %     % (3) Alg 5-2: One-Pass Subsampling GN-c-W
% % % % % %     W_op_gn = onepass_gn_c_w(A_curr, k, l, t_default);
% % % % % %     W_op_gn = W_op_gn(:, 1:k);
% % % % % %     
% % % % % %     % (4) Alg 5-3: Two-Pass Subsampling GN-c-W
% % % % % %     W_tp_gn = twopass_gn_c_w(A_curr, k, l, t_default);
% % % % % %     W_tp_gn = W_tp_gn(:, 1:k);
% % % % % %     
% % % % % %     W_all = {W_rsvd, W_gn, W_op_gn, W_tp_gn};
% % % % % %     
% % % % % %     % 绘制 3 行 x 4 列 子图热力图
% % % % % %     for a_idx = 1:4
% % % % % %         subplot_idx = (m_idx - 1) * 4 + a_idx;
% % % % % %         subplot(3, 4, subplot_idx);
% % % % % %         
% % % % % %         W_curr = W_all{a_idx};
% % % % % %         imagesc(log10(abs(W_curr' * W_star) + 1e-16));
% % % % % %         colorbar;
% % % % % %         
% % % % % %         title(sprintf('%s\n[%s]', alg_names{a_idx}, mat_name), 'FontSize', 8);
% % % % % %         xlabel('W_*'); ylabel('W');
% % % % % %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % % % % %         axis square;
% % % % % %     end
% % % % % % end
% % % % % % colormap jet;
% % % % % % 
% % % % % % % 输出 3 个均匀 t 值下的运行状态信息
% % % % % % fprintf('已完成测试！使用的 3 个均匀子采样列数 t 分别为: t1 = %d, t2 = %d, t3 = %d\n', ...
% % % % % %         t_vals(1), t_vals(2), t_vals(3));
% % % % % % 
% % % % % % % =========================================================================
% % % % % % % 算法与辅助函数库
% % % % % % % =========================================================================
% % % % % % 
% % % % % % % --- 1. 标准 RSVD ---
% % % % % % function [U, S, V] = rsvd(A, k, l)
% % % % % %     [~, n] = size(A);
% % % % % %     [Q, ~] = qr(A * randn(n, k + l), 0);
% % % % % %     [W, S, V] = svd(Q' * A, 'econ'); 
% % % % % %     U = Q * W;
% % % % % % end
% % % % % % 
% % % % % % % --- 2. Algorithm 5-1: GN-c-W ---
% % % % % % function W = gn_c_w(A, k, l)
% % % % % %     d = k + l;
% % % % % %     [~, n] = size(A);
% % % % % %     Omega = randn(n, d);
% % % % % %     [Omega_r, ~] = qr(A * Omega, 0);
% % % % % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % % % % %     [Q, R] = qr(A * Omega_c, 0);
% % % % % %     
% % % % % %     R_hat_T = R_hat';
% % % % % %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % % % % %     W = Q * W_tmp;
% % % % % % end
% % % % % % 
% % % % % % % --- 3. Algorithm 5-2: One-Pass Subsampling GN-c-W ---
% % % % % % function W = onepass_gn_c_w(A, k, l, t)
% % % % % %     d = k + l;
% % % % % %     [~, n] = size(A);
% % % % % %     if t > n, t = n; end
% % % % % %     col_idx = randperm(n, t);
% % % % % %     Ac = A(:, col_idx);
% % % % % %     
% % % % % %     Omega = randn(t, d);
% % % % % %     [Omega_r, ~] = qr(Ac * Omega, 0);
% % % % % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % % % % %     [Q, R] = qr(A * Omega_c, 0);
% % % % % %     
% % % % % %     R_hat_T = R_hat';
% % % % % %     [W_tmp, ~, ~] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % % % % %     W = Q * W_tmp;
% % % % % % end
% % % % % % 
% % % % % % % --- 4. Algorithm 5-3: Two-Pass Subsampling GN-c-W ---
% % % % % % function W = twopass_gn_c_w(A, k, l, t)
% % % % % %     d = k + l;
% % % % % %     [~, n] = size(A);
% % % % % %     if t > n, t = n; end
% % % % % %     col_idx = randperm(n, t);
% % % % % %     Ac = A(:, col_idx);
% % % % % %     
% % % % % %     Omega = randn(t, d);
% % % % % %     [Omega_r, ~] = qr(Ac * Omega, 0);
% % % % % %     [Omega_c, R_hat] = qr(Ac' * Omega_r, 0);
% % % % % %     [Q1, R1] = qr(Ac * Omega_c, 0);
% % % % % %     [~, R2] = qr(A' * Omega_r, 0);
% % % % % %     
% % % % % %     R_hat_T = R_hat';
% % % % % %     [W_tmp, ~, ~] = svd(R1 * (pinv(R_hat_T) * R2'), 'econ');
% % % % % %     W = Q1 * W_tmp;
% % % % % % end