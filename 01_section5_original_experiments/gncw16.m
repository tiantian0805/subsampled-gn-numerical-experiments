%% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图与算法耗时对比)
clear; clc; close all;
rng(42); % 固定随机数种子

% =========================================================================
% 1. 参数设置
% =========================================================================
m = 10000; n = 3000; density = 0.025;
k = 30; l = 5; % k: 目标秩, l: 过采样参数
d = k + l;    % 随机投影维度 (35)

% 为各算法针对 A1, A2, A3 独立配置子采样列数 t
t_ps_vals  = [350, 350, 350]; % PS-GN-c
t_ss_vals  = [350, 350, 350]; % SS-GN-c
t_tps_vals = [350, 350, 350]; % TPS-GN-c

% 初始化耗时记录数组
time_rsvd = zeros(1, 3);
time_tps  = zeros(1, 3);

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

% 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
[A1, A2, A3] = generate_test_matrices1(m, n, density);
matrix_list = {
    A1, '$A_1:\text{Fast Decay}$';
    A2, '$A_2:\text{Medium Decay}$';
    A3, '$A_3:\text{Slow Decay}$'
};

% =========================================================================
% 3. 绘制热力图 Figure
% =========================================================================
fig1 = figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps', ...
              'Position', [50, 50, 1500, 900], 'Color', 'w');
colormap(fig1, custom_cmap); % 绑定色卡
t_layout = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

for m_idx = 1:3
    A_curr = matrix_list{m_idx, 1};
    mat_label = matrix_list{m_idx, 2};
    
    % 获取当前矩阵对应的 t 参数
    t_ps  = t_ps_vals(m_idx);
    t_ss  = t_ss_vals(m_idx);
    t_tps = t_tps_vals(m_idx);
    
    % 计算精确的前 k 个右奇异向量 V_star
    [~, ~, V_full] = svd(full(A_curr), 'econ'); 
    V_star = V_full(:, 1:k);
    
    % (1) Standard rSVD (记录耗时)
    tic;
    [~, ~, V_rsvd] = rsvd(A_curr, k, l);
    time_rsvd(m_idx) = toc;
    V_rsvd = V_rsvd(:, 1:k);
    
    % (2) GN-c
    V_gn = gn_c_w_v(A_curr, k, l);
    V_gn = V_gn(:, 1:k);
    
    % (3) PS-GN-c
    V_ps = ps_gn_c_v(A_curr, k, l, t_ps);
    V_ps = V_ps(:, 1:k);
    
    % (4) SS-GN-c
    V_ss = ss_gn_c_v(A_curr, k, l, t_ss);
    V_ss = V_ss(:, 1:k);
    
    % (5) TPS-GN-c (记录耗时)
    tic;
    V_tps = tps_gn_c_v(A_curr, k, l, t_tps);
    time_tps(m_idx) = toc;
    V_tps = V_tps(:, 1:k);
    
    V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
    
    % 算法列标题
    alg_titles = {
        'rSVD', ...
        'gNc', ...
        sprintf('psNc (t=%d)', t_ps), ...
        sprintf('ssgNc (t=%d)', t_ss), ...
        sprintf('sgNc (t=%d)', t_tps)
    };
    
    % 绘制当前行的 5 个算法子图
    for a_idx = 1:5
        nexttile;
        
        V_curr = V_all{a_idx};
        imagesc(log10(abs(V_curr' * V_star) + 1e-16));
        clim([-12, 0]); % 统一锁定色彩区间
        
        % 设置坐标轴刻度及样式，全局字号修改为 12 号加粗
        set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 12, 'FontWeight', 'bold');
        axis square;
        
        % 每一个子图上部均标注算法名称，标题字号保持 15 号加粗
        title(alg_titles{a_idx}, 'FontSize', 15, 'FontWeight', 'bold');
          
        % 仅在最左侧标注矩阵类别与 V 组合，标签字号保持 15 号加粗
        if a_idx == 1
            ylabel({mat_label, '$\mathbf{V}$'}, 'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'bold');
        end
        
        % 底行部分子图下方显示 V_*，标签字号保持 15 号加粗
        if m_idx == 3 
            xlabel('$\mathbf{V}_*$', 'Interpreter', 'latex', 'FontSize', 16, 'FontWeight', 'bold');
        end
    end
end

% 配置全局唯一右侧 Colorbar，字号 15 号加粗
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = '$\log_{10} |\mathbf{V}^T \mathbf{V}_*|$'; 
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 16;
cb.Label.FontWeight = 'bold';
cb.TickDirection = 'out';
cb.FontSize = 16;
cb.FontWeight = 'bold';

% =========================================================================
% 4. 绘制 Standard rSVD 与 TPS-GN-c 算法计算耗时对比柱状图
% =========================================================================
figure('Name', 'Computation Time Comparison (rSVD vs TPS-GN-c)', 'Position', [200, 200, 750, 500], 'Color', 'w');
time_matrix = [time_rsvd', time_tps'];
b = bar(time_matrix, 0.6);

% 设置图形样式，坐标轴刻度字号为 12 号加粗
set(gca, 'XTickLabel', {'$A_1$', '$A_2$', '$A_3$'}, ...
         'XTickLabelInterpreter', 'latex', ...
         'FontSize', 12, 'FontWeight', 'bold', 'TickDir', 'out');

% 标签和标题字号设置为 15 号加粗
ylabel('Execution Time (seconds)', 'FontSize', 15, 'FontWeight', 'bold');
title('Computation Time Comparison: rSVD vs. TPS-GN-c', 'FontSize', 15, 'FontWeight', 'bold');
legend({'Standard rSVD', 'TPS-GN-c'}, 'Location', 'northwest', 'FontSize', 15);
grid on;

% 在柱状图上方标注精确数值，字号与坐标轴刻度对齐为 12 号加粗
for i = 1:size(time_matrix, 1)
    for j = 1:size(time_matrix, 2)
        text(b(j).XEndPoints(i), time_matrix(i, j), ...
            sprintf('%.4f s', time_matrix(i, j)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', ...
            'FontSize', 12, 'FontWeight', 'bold');
    end
end

% =========================================================================
% 算法与辅助函数库
% =========================================================================
function [A1, A2, A3] = generate_test_matrices1(m, n, density)
    if nargin < 1, m = 10000; end
    if nargin < 2, n = 3000; end
    if nargin < 3, density = 0.025; end
    
    A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
    
    for j = 1:min(m, n)
        xj = sprand(m, 1, density);
        yj = sprand(n, 1, density);
        
        if j <= 20
            c1 = 10000 / (j^2); 
            c2 = 1000 / j;      
            c3 = 100 / (j^0.5); 
        else
            c1 = 1 / (j^2);     
            c2 = 1 / j;         
            c3 = 1 / (j^0.5);   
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

function V = gn_c_w_v(A, k, l)
    d = k + l;
    [~, n] = size(A);
    Omega = randn(n, d);
    [Omega_r, ~] = qr(A * Omega, 0);
    [Omega_c, R_hat] = qr(A' * Omega_r, 0);
    [~, R] = qr(A * Omega_c, 0);
    
    R_hat_T = R_hat';
    [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
    V = Omega_c * V_svd;
end

function V = ps_gn_c_v(A, k, l, t)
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
        [Psi, R_hat] = qr(Z, 0);
        
        [~, R_L] = qr(A * Psi, 0);
        C = R_L * (pinv(R_hat') * R_hat');
        [~, ~, V_c] = svd(C, 'econ');
        V = Psi * V_c;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, d);
        X = As' * Omega;
        [Phi, ~] = qr(X, 0);
        Z = A * Phi;
        [Psi, R_hat] = qr(Z, 0);
        W_mat = A' * Psi;
        [Q_R, R_R] = qr(W_mat, 0);
        C = R_hat * pinv(R_hat) * R_R';
        [~, ~, V_c] = svd(C, 'econ');
        V = Q_R * V_c;
    end
end

function V = ss_gn_c_v(A, k, l, t)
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
        
        L = As * Psi;
        R = A' * Phi;
        [~, R_L] = qr(L, 0);
        [Q_R, R_R] = qr(R, 0);
        C = R_L * pinv(R_hat') * R_R';
        [~, ~, V_c] = svd(C, 'econ');
        V = Q_R * V_c;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(m, d);
        X = A' * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        L = A * Phi;
        R = As' * Psi;
        [~, R_L] = qr(L, 0);
        [Q_R, R_R] = qr(R, 0);
        C = R_L * pinv(R_hat) * R_R';
        [~, ~, V_c] = svd(C, 'econ');
        V = Q_R * V_c;
    end
end

function V = tps_gn_c_v(A, k, l, t)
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
        
        L = As * Psi;
        R = A' * Phi;
        [~, R_L] = qr(L, 0);
        [Q_R, R_R] = qr(R, 0);
        C = R_L * pinv(R_hat') * R_R';
        [~, ~, V_c] = svd(C, 'econ');
        V = Q_R * V_c;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, d);
        X = As' * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        L = A * Phi;
        R = As' * Psi;
        [~, R_L] = qr(L, 0);
        [Q_R, R_R] = qr(R, 0);
        C = R_L * pinv(R_hat) * R_R';
        [~, ~, V_c] = svd(C, 'econ');
        V = Q_R * V_c;
    end
end


% %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图与算法耗时对比)
% clear; clc; close all;
% rng(42); % 固定随机数种子
% 
% % =========================================================================
% % 1. 参数设置
% % =========================================================================
% m = 10000; n = 3000; density = 0.025;
% k = 30; l = 5; % k: 目标秩, l: 过采样参数
% d = k + l;    % 随机投影维度 (35)
% 
% % 为各算法针对 A1, A2, A3 独立配置子采样列数 t
% t_ps_vals  = [160, 200, 240]; % PS-GN-c
% t_ss_vals  = [200, 240, 280]; % SS-GN-c
% t_tps_vals = [240, 300, 340]; % TPS-GN-c
% 
% % 初始化耗时记录数组
% time_rsvd = zeros(1, 3);
% time_tps  = zeros(1, 3);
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
% % 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% [A1, A2, A3] = generate_test_matrices1(m, n, density);
% matrix_list = {
%     A1, 'A_1 (Fast Decay: p=3.0)';
%     A2, 'A_2 (Medium Decay: p=1.5)';
%     A3, 'A_3 (Slow Decay: p=0.5)'
% };
% 
% % =========================================================================
% % 3. 绘制热力图 Figure
% % =========================================================================
% fig1 = figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (5 Algorithms)', ...
%               'Position', [50, 50, 1400, 850], 'Color', 'w');
% colormap(fig1, custom_cmap); % 绑定色卡
% 
% t_layout = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
% 
% for m_idx = 1:3
%     A_curr = matrix_list{m_idx, 1};
%     mat_name = matrix_list{m_idx, 2};
%     
%     % 获取当前矩阵对应的 t 参数
%     t_ps  = t_ps_vals(m_idx);
%     t_ss  = t_ss_vals(m_idx);
%     t_tps = t_tps_vals(m_idx);
%     
%     % 计算精确的前 k 个右奇异向量 V_star
%     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
%     V_star = V_full(:, 1:k);
%     
%     % (1) Standard RSVD (记录耗时)
%     tic;
%     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
%     time_rsvd(m_idx) = toc;
%     V_rsvd = V_rsvd(:, 1:k);
%     
%     % (2) Alg 5-1: GN-c-W
%     V_gn = gn_c_w_v(A_curr, k, l);
%     V_gn = V_gn(:, 1:k);
%     
%     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
%     V_ps = ps_gn_c_v(A_curr, k, l, t_ps);
%     V_ps = V_ps(:, 1:k);
%     
%     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
%     V_ss = ss_gn_c_v(A_curr, k, l, t_ss);
%     V_ss = V_ss(:, 1:k);
%     
%     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) (记录耗时)
%     tic;
%     V_tps = tps_gn_c_v(A_curr, k, l, t_tps);
%     time_tps(m_idx) = toc;
%     V_tps = V_tps(:, 1:k);
%     
%     V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
%     
%     alg_titles = {
%         'RSVD', ...
%         'Alg 5-1: GN-c-W', ...
%         sprintf('PS-GN-c (t=%d)', t_ps), ...
%         sprintf('SS-GN-c (t=%d)', t_ss), ...
%         sprintf('TPS-GN-c (t=%d)', t_tps)
%     };
%     
%     % 绘制当前行的 5 个算法子图
%     for a_idx = 1:5
%         nexttile;
%         
%         V_curr = V_all{a_idx};
%         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
%         clim([-10, 0]); % 统一锁定色彩区间
%         
%         % 设置清晰轴刻度与样式，坐标刻度字体大小设为 16 号
%         set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 16);
%         axis square;
%         
%         title(sprintf('%s\n%s', alg_titles{a_idx}, mat_name), ...
%               'FontSize', 10, 'FontWeight', 'bold');
%           
%         % 优化坐标标签位置（仅在边缘显示），字体大小设为 16 号
%         if a_idx == 1
%             ylabel('$\mathbf{V}$', 'Interpreter', 'latex', 'FontSize', 16);
%         end
%         if m_idx == 3
%             xlabel('$\mathbf{V}_*$', 'Interpreter', 'latex', 'FontSize', 16);
%         end
%     end
% end
% 
% % 绑定全局 Colorbar
% cb = colorbar;
% cb.Layout.Tile = 'east';
% cb.Label.String = 'log_{10} |V^T V_*|';
% cb.Label.FontSize = 14;
% cb.TickDirection = 'out';
% cb.FontSize = 12;
% 
% % =========================================================================
% % 4. 绘制 Standard RSVD 与 TPS-GN-c 算法计算耗时对比柱状图
% % =========================================================================
% figure('Name', 'Computation Time Comparison (RSVD vs TPS-GN-c)', 'Position', [200, 200, 750, 500], 'Color', 'w');
% time_matrix = [time_rsvd', time_tps'];
% b = bar(time_matrix, 0.6);
% 
% % 设置图形样式
% set(gca, 'XTickLabel', {'A_1 (Fast Decay)', 'A_2 (Medium Decay)', 'A_3 (Slow Decay)'}, ...
%          'FontSize', 10, 'TickDir', 'out');
% ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% title('Computation Time Comparison: Standard RSVD vs. TPS-GN-c', 'FontSize', 12, 'FontWeight', 'bold');
% legend({'Standard RSVD', 'TPS-GN-c'}, 'Location', 'northwest', 'FontSize', 10);
% grid on;
% 
% % 在柱状图上方标注精确数值
% for i = 1:size(time_matrix, 1)
%     for j = 1:size(time_matrix, 2)
%         text(b(j).XEndPoints(i), time_matrix(i, j), ...
%             sprintf('%.4f s', time_matrix(i, j)), ...
%             'HorizontalAlignment', 'center', ...
%             'VerticalAlignment', 'bottom', ...
%             'FontSize', 9, 'FontWeight', 'bold');
%     end
% end
% 
% % =========================================================================
% % 算法与辅助函数库
% % =========================================================================
% function [A1, A2, A3] = generate_test_matrices1(m, n, density)
%     if nargin < 1, m = 10000; end
%     if nargin < 2, n = 3000; end
%     if nargin < 3, density = 0.025; end
%     
%     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
%     
%     for j = 1:min(m, n)
%         xj = sprand(m, 1, density);
%         yj = sprand(n, 1, density);
%         
%         if j <= 20
%             c1 = 10000 / (j^2); 
%             c2 = 1000 / j;      
%             c3 = 100 / (j^0.5); 
%         else
%             c1 = 1 / (j^2);     
%             c2 = 1 / j;         
%             c3 = 1 / (j^0.5);   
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
% function V = gn_c_w_v(A, k, l)
%     d = k + l;
%     [~, n] = size(A);
%     Omega = randn(n, d);
%     [Omega_r, ~] = qr(A * Omega, 0);
%     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
%     [~, R] = qr(A * Omega_c, 0);
%     
%     R_hat_T = R_hat';
%     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
%     V = Omega_c * V_svd;
% end
% 
% function V = ps_gn_c_v(A, k, l, t)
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
%         [Psi, R_hat] = qr(Z, 0);
%         
%         [~, R_L] = qr(A * Psi, 0);
%         C = R_L * (pinv(R_hat') * R_hat');
%         [~, ~, V_c] = svd(C, 'econ');
%         V = Psi * V_c;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(X, 0);
%         Z = A * Phi;
%         [Psi, R_hat] = qr(Z, 0);
%         W_mat = A' * Psi;
%         [Q_R, R_R] = qr(W_mat, 0);
%         C = R_hat * pinv(R_hat) * R_R';
%         [~, ~, V_c] = svd(C, 'econ');
%         V = Q_R * V_c;
%     end
% end
% 
% function V = ss_gn_c_v(A, k, l, t)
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
%         L = As * Psi;
%         R = A' * Phi;
%         [~, R_L] = qr(L, 0);
%         [Q_R, R_R] = qr(R, 0);
%         C = R_L * pinv(R_hat') * R_R';
%         [~, ~, V_c] = svd(C, 'econ');
%         V = Q_R * V_c;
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
%         L = A * Phi;
%         R = As' * Psi;
%         [~, R_L] = qr(L, 0);
%         [Q_R, R_R] = qr(R, 0);
%         C = R_L * pinv(R_hat) * R_R';
%         [~, ~, V_c] = svd(C, 'econ');
%         V = Q_R * V_c;
%     end
% end
% 
% function V = tps_gn_c_v(A, k, l, t)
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
%         L = As * Psi;
%         R = A' * Phi;
%         [~, R_L] = qr(L, 0);
%         [Q_R, R_R] = qr(R, 0);
%         C = R_L * pinv(R_hat') * R_R';
%         [~, ~, V_c] = svd(C, 'econ');
%         V = Q_R * V_c;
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
%         L = A * Phi;
%         R = As' * Psi;
%         [~, R_L] = qr(L, 0);
%         [Q_R, R_R] = qr(R, 0);
%         C = R_L * pinv(R_hat) * R_R';
%         [~, ~, V_c] = svd(C, 'econ');
%         V = Q_R * V_c;
%     end
% end
% 
% 
% % %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图与算法耗时对比)
% % clear; clc; close all;
% % rng(42); % 固定随机数种子
% % 
% % % =========================================================================
% % % 1. 参数设置
% % % =========================================================================
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5; % k: 目标秩, l: 过采样参数
% % d = k + l;    % 随机投影维度 (35)
% % 
% % % 为各算法针对 A1, A2, A3 独立配置子采样列数 t
% % t_ps_vals  = [160, 200, 240]; % PS-GN-c
% % t_ss_vals  = [200, 240, 280]; % SS-GN-c
% % t_tps_vals = [240, 300, 340]; % TPS-GN-c
% % 
% % % 初始化耗时记录数组
% % time_rsvd = zeros(1, 3);
% % time_tps  = zeros(1, 3);
% % 
% % % =========================================================================
% % % 2. 预先定义 8 节点非线性高对比色阶 (Magma 变体)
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
% % % 3. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % matrix_list = {
% %     A1, 'A_1 (Fast Decay: p=3.0)';
% %     A2, 'A_2 (Medium Decay: p=1.5)';
% %     A3, 'A_3 (Slow Decay: p=0.5)'
% % };
% % 
% % % =========================================================================
% % % 3. 绘制热力图 Figure
% % % =========================================================================
% % fig1 = figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (5 Algorithms)', ...
% %               'Position', [50, 50, 1400, 850], 'Color', 'w');
% % colormap(fig1, custom_cmap); % 绑定色卡
% % t_layout = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
% % 
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     
% %     % 获取当前矩阵对应的 t 参数
% %     t_ps  = t_ps_vals(m_idx);
% %     t_ss  = t_ss_vals(m_idx);
% %     t_tps = t_tps_vals(m_idx);
% %     
% %     % 计算精确的前 k 个右奇异向量 V_star
% %     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
% %     V_star = V_full(:, 1:k);
% %     
% %     % (1) Standard RSVD (记录耗时)
% %     tic;
% %     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
% %     time_rsvd(m_idx) = toc;
% %     V_rsvd = V_rsvd(:, 1:k);
% %     
% %     % (2) Alg 5-1: GN-c-W
% %     V_gn = gn_c_w_v(A_curr, k, l);
% %     V_gn = V_gn(:, 1:k);
% %     
% %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% %     V_ps = ps_gn_c_v(A_curr, k, l, t_ps);
% %     V_ps = V_ps(:, 1:k);
% %     
% %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% %     V_ss = ss_gn_c_v(A_curr, k, l, t_ss);
% %     V_ss = V_ss(:, 1:k);
% %     
% %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) (记录耗时)
% %     tic;
% %     V_tps = tps_gn_c_v(A_curr, k, l, t_tps);
% %     time_tps(m_idx) = toc;
% %     V_tps = V_tps(:, 1:k);
% %     
% %     V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
% %     
% %     alg_titles = {
% %         'RSVD', ...
% %         'Alg 5-1: GN-c-W', ...
% %         sprintf('PS-GN-c (t=%d)', t_ps), ...
% %         sprintf('SS-GN-c (t=%d)', t_ss), ...
% %         sprintf('TPS-GN-c (t=%d)', t_tps)
% %     };
% %     
% %     % 绘制当前行的 5 个算法子图
% %     for a_idx = 1:5
% %         nexttile;
% %         
% %         V_curr = V_all{a_idx};
% %         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
% %         clim([-10, 0]); % 统一锁定色彩区间
% %         
% %         set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 8);
% %         axis square;
% %         
% %         title(sprintf('%s\n%s', alg_titles{a_idx}, mat_name), ...
% %               'FontSize', 8, 'FontWeight', 'bold');
% %           
% %         % 优化坐标标签位置（仅在边缘显示）
% %         if a_idx == 1
% %             ylabel('$\mathbf{V}$', 'Interpreter', 'latex', 'FontSize', 10);
% %         end
% %         if m_idx == 3
% %             xlabel('$\mathbf{V}_*$', 'Interpreter', 'latex', 'FontSize', 10);
% %         end
% %     end
% % end
% % 
% % % 绑定全局 Colorbar
% % cb = colorbar;
% % cb.Layout.Tile = 'east';
% % cb.Label.String = 'log_{10} |V^T V_*|';
% % cb.Label.FontSize = 10;
% % cb.TickDirection = 'out';
% % 
% % % =========================================================================
% % % 4. 绘制 Standard RSVD 与 TPS-GN-c 算法计算耗时对比柱状图
% % % =========================================================================
% % figure('Name', 'Computation Time Comparison (RSVD vs TPS-GN-c)', 'Position', [200, 200, 750, 500], 'Color', 'w');
% % time_matrix = [time_rsvd', time_tps'];
% % b = bar(time_matrix, 0.6);
% % 
% % % 设置图形样式
% % set(gca, 'XTickLabel', {'A_1 (Fast Decay)', 'A_2 (Medium Decay)', 'A_3 (Slow Decay)'}, ...
% %          'FontSize', 10, 'TickDir', 'out');
% % ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% % title('Computation Time Comparison: Standard RSVD vs. TPS-GN-c', 'FontSize', 12, 'FontWeight', 'bold');
% % legend({'Standard RSVD', 'TPS-GN-c'}, 'Location', 'northwest', 'FontSize', 10);
% % grid on;
% % 
% % % 在柱状图上方标注精确数值
% % for i = 1:size(time_matrix, 1)
% %     for j = 1:size(time_matrix, 2)
% %         text(b(j).XEndPoints(i), time_matrix(i, j), ...
% %             sprintf('%.4f s', time_matrix(i, j)), ...
% %             'HorizontalAlignment', 'center', ...
% %             'VerticalAlignment', 'bottom', ...
% %             'FontSize', 9, 'FontWeight', 'bold');
% %     end
% % end
% % 
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 10000; end
% %     if nargin < 2, n = 3000; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:min(m, n)
% %         xj = sprand(m, 1, density);
% %         yj = sprand(n, 1, density);
% %         
% %         if j <= 20
% %             c1 = 10000 / (j^2); 
% %             c2 = 1000 / j;      
% %             c3 = 100 / (j^0.5); 
% %         else
% %             c1 = 1 / (j^2);     
% %             c2 = 1 / j;         
% %             c3 = 1 / (j^0.5);   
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
% % function V = gn_c_w_v(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [~, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     V = Omega_c * V_svd;
% % end
% % 
% % function V = ps_gn_c_v(A, k, l, t)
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
% %         [Psi, R_hat] = qr(Z, 0);
% %         
% %         [~, R_L] = qr(A * Psi, 0);
% %         C = R_L * (pinv(R_hat') * R_hat');
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Psi * V_c;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A' * Psi;
% %         [Q_R, R_R] = qr(W_mat, 0);
% %         C = R_hat * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % 
% % function V = ss_gn_c_v(A, k, l, t)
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
% %         L = As * Psi;
% %         R = A' * Phi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat') * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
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
% %         L = A * Phi;
% %         R = As' * Psi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % 
% % function V = tps_gn_c_v(A, k, l, t)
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
% %         L = As * Psi;
% %         R = A' * Phi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat') * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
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
% %         L = A * Phi;
% %         R = As' * Psi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% 
% 
% 
% % %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图与算法耗时对比)
% % clear; clc; close all;
% % rng(42); % 固定随机数种子
% % 
% % % 1. 参数设置
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5; % k: 目标秩, l: 过采样参数
% % d = k + l;    % 随机投影维度 (35)
% % 
% % % 为各算法针对 A1, A2, A3 独立配置子采样列数 t
% % t_ps_vals  = [160, 200, 240]; % PS-GN-c
% % t_ss_vals  = [200, 240, 280]; % SS-GN-c
% % t_tps_vals = [240, 300, 340]; % TPS-GN-c
% % 
% % % 初始化耗时记录数组
% % time_rsvd = zeros(1, 3);
% % time_tps  = zeros(1, 3);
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
% % figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (5 Algorithms)', ...
% %        'Position', [50, 50, 1500, 900]);
% % 
% % % 3. 循环计算 3 种矩阵下 5 种算法的右奇异向量对齐度 |V' * V_star|
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     
% %     % 获取当前矩阵对应的 t 参数
% %     t_ps  = t_ps_vals(m_idx);
% %     t_ss  = t_ss_vals(m_idx);
% %     t_tps = t_tps_vals(m_idx);
% %     
% %     % 计算当前矩阵精确的前 k 个右奇异向量 V_star
% %     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
% %     V_star = V_full(:, 1:k);
% %     
% %     % (1) Standard RSVD (记录耗时)
% %     tic;
% %     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
% %     time_rsvd(m_idx) = toc;
% %     V_rsvd = V_rsvd(:, 1:k);
% %     
% %     % (2) Alg 5-1: GN-c-W
% %     V_gn = gn_c_w_v(A_curr, k, l);
% %     V_gn = V_gn(:, 1:k);
% %     
% %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% %     V_ps = ps_gn_c_v(A_curr, k, l, t_ps);
% %     V_ps = V_ps(:, 1:k);
% %     
% %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% %     V_ss = ss_gn_c_v(A_curr, k, l, t_ss);
% %     V_ss = V_ss(:, 1:k);
% %     
% %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) (记录耗时)
% %     tic;
% %     V_tps = tps_gn_c_v(A_curr, k, l, t_tps);
% %     time_tps(m_idx) = toc;
% %     V_tps = V_tps(:, 1:k);
% %     
% %     V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
% %     
% %     % 当前矩阵下 5 种算法的子图标题
% %     alg_titles = {
% %         'RSVD', ...
% %         'Alg 5-1: GN-c-W', ...
% %         sprintf('PS-GN-c (t=%d)', t_ps), ...
% %         sprintf('SS-GN-c (t=%d)', t_ss), ...
% %         sprintf('TPS-GN-c (t=%d)', t_tps)
% %     };
% %     
% %     % 绘制 3 行 x 5 列 子图热力图
% %     for a_idx = 1:5
% %         subplot_idx = (m_idx - 1) * 5 + a_idx;
% %         subplot(3, 5, subplot_idx);
% %         
% %         V_curr = V_all{a_idx};
% %         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
% %         colorbar;
% %         
% %         title(sprintf('%s\n[%s]', alg_titles{a_idx}, mat_name), 'FontSize', 8);
% %         xlabel('V_*'); ylabel('V');
% %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% %         axis square;
% %     end
% % end
% % 
% % % =========================================================================
% % % 应用高级自定义热力图配色 (深空蓝 -> 湖绿 -> 亮黄)
% % % =========================================================================
% % c1 = [0.05, 0.05, 0.25];   % 深空蓝 (对应接近 -10 的极小值)
% % c2 = [0.15, 0.55, 0.55];   % 湖绿   (过渡色)
% % c3 = [0.95, 0.95, 0.75];   % 亮黄   (对应接近 0 的高亮对角线)
% % custom_cmap = [linspace(c1(1),c2(1),128)', linspace(c1(2),c2(2),128)', linspace(c1(3),c2(3),128)';
% %                linspace(c2(1),c3(1),128)', linspace(c2(2),c3(2),128)', linspace(c2(3),c3(3),128)'];
% % colormap(custom_cmap);
% % 
% % % =========================================================================
% % % 4. 绘制 Standard RSVD 与 TPS-GN-c 算法计算耗时对比柱状图
% % % =========================================================================
% % figure('Name', 'Computation Time Comparison (RSVD vs TPS-GN-c)', 'Position', [200, 200, 750, 500]);
% % time_matrix = [time_rsvd', time_tps'];
% % b = bar(time_matrix, 0.6);
% % 
% % % 设置图形样式
% % set(gca, 'XTickLabel', {'A_1 (Fast Decay)', 'A_2 (Medium Decay)', 'A_3 (Slow Decay)'}, 'FontSize', 10);
% % ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% % title('Computation Time Comparison: Standard RSVD vs. TPS-GN-c', 'FontSize', 12, 'FontWeight', 'bold');
% % legend({'Standard RSVD', 'TPS-GN-c'}, 'Location', 'northwest', 'FontSize', 10);
% % grid on;
% % 
% % % 在柱状图上方标注精确数值
% % for i = 1:size(time_matrix, 1)
% %     for j = 1:size(time_matrix, 2)
% %         text(b(j).XEndPoints(i), time_matrix(i, j), ...
% %             sprintf('%.4f s', time_matrix(i, j)), ...
% %             'HorizontalAlignment', 'center', ...
% %             'VerticalAlignment', 'bottom', ...
% %             'FontSize', 9, 'FontWeight', 'bold');
% %     end
% % end
% % 
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % % --- 测试矩阵生成函数 ---
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 10000; end
% %     if nargin < 2, n = 3000; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:min(m, n)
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
% % % --- 2. Algorithm 5-1: GN-c-W (返回 V) ---
% % function V = gn_c_w_v(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [~, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     V = Omega_c * V_svd;
% % end
% % 
% % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % function V = ps_gn_c_v(A, k, l, t)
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
% %         [Psi, R_hat] = qr(Z, 0);
% %         
% %         [~, R_L] = qr(A * Psi, 0);
% %         C = R_L * (pinv(R_hat') * R_hat');
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Psi * V_c;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A' * Psi;
% %         [Q_R, R_R] = qr(W_mat, 0);
% %         C = R_hat * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % 
% % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % function V = ss_gn_c_v(A, k, l, t)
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
% %         L = As * Psi;
% %         R = A' * Phi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat') * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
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
% %         L = A * Phi;
% %         R = As' * Psi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % 
% % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % function V = tps_gn_c_v(A, k, l, t)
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
% %         L = As * Psi;
% %         R = A' * Phi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat') * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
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
% %         L = A * Phi;
% %         R = As' * Psi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% 
% 
% 
% % %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图与算法耗时对比)
% % clear; clc; close all;
% % rng(42); % 固定随机数种子
% % % 1. 参数设置
% % m = 10000; n = 3000; density = 0.025;
% % k = 30; l = 5; % k: 目标秩, l: 过采样参数
% % d = k + l;    % 随机投影维度 (35)
% % % 为各算法针对 A1, A2, A3 独立配置子采样列数 t
% % t_ps_vals  = [160, 180, 200]; % PS-GN-c
% % t_ss_vals  = [200, 220, 240]; % SS-GN-c
% % t_tps_vals = [240, 260, 280]; % TPS-GN-c
% % % 初始化耗时记录数组
% % time_rsvd = zeros(1, 3);
% % time_tps  = zeros(1, 3);
% % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % matrix_list = {
% %     A1, 'A_1 (Fast Decay: p=3.0)';
% %     A2, 'A_2 (Medium Decay: p=1.5)';
% %     A3, 'A_3 (Slow Decay: p=0.5)'
% % };
% % figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (5 Algorithms)', ...
% %        'Position', [50, 50, 1500, 900]);
% % % 3. 循环计算 3 种矩阵下 5 种算法的右奇异向量对齐度 |V' * V_star|
% % for m_idx = 1:3
% %     A_curr = matrix_list{m_idx, 1};
% %     mat_name = matrix_list{m_idx, 2};
% %     
% %     % 获取当前矩阵对应的 t 参数
% %     t_ps  = t_ps_vals(m_idx);
% %     t_ss  = t_ss_vals(m_idx);
% %     t_tps = t_tps_vals(m_idx);
% %     
% %     % 计算当前矩阵精确的前 k 个右奇异向量 V_star
% %     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
% %     V_star = V_full(:, 1:k);
% %     
% %     % (1) Standard RSVD (记录耗时)
% %     tic;
% %     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
% %     time_rsvd(m_idx) = toc;
% %     V_rsvd = V_rsvd(:, 1:k);
% %     
% %     % (2) Alg 5-1: GN-c-W
% %     V_gn = gn_c_w_v(A_curr, k, l);
% %     V_gn = V_gn(:, 1:k);
% %     
% %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% %     V_ps = ps_gn_c_v(A_curr, k, l, t_ps);
% %     V_ps = V_ps(:, 1:k);
% %     
% %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% %     V_ss = ss_gn_c_v(A_curr, k, l, t_ss);
% %     V_ss = V_ss(:, 1:k);
% %     
% %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) (记录耗时)
% %     tic;
% %     V_tps = tps_gn_c_v(A_curr, k, l, t_tps);
% %     time_tps(m_idx) = toc;
% %     V_tps = V_tps(:, 1:k);
% %     
% %     V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
% %     
% %     % 当前矩阵下 5 种算法的子图标题
% %     alg_titles = {
% %         'RSVD', ...
% %         'Alg 5-1: GN-c-W', ...
% %         sprintf('PS-GN-c (t=%d)', t_ps), ...
% %         sprintf('SS-GN-c (t=%d)', t_ss), ...
% %         sprintf('TPS-GN-c (t=%d)', t_tps)
% %     };
% %     
% %     % 绘制 3 行 x 5 列 子图热力图
% %     for a_idx = 1:5
% %         subplot_idx = (m_idx - 1) * 5 + a_idx;
% %         subplot(3, 5, subplot_idx);
% %         
% %         V_curr = V_all{a_idx};
% %         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
% %         colorbar;
% %         
% %         title(sprintf('%s\n[%s]', alg_titles{a_idx}, mat_name), 'FontSize', 8);
% %         xlabel('V_*'); ylabel('V');
% %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% %         axis square;
% %     end
% % end
% % colormap turbo; % 统一更换为美观大方的 turbo 色系
% % % =========================================================================
% % % 4. 绘制 Standard RSVD 与 TPS-GN-c 算法计算耗时对比柱状图
% % % =========================================================================
% % figure('Name', 'Computation Time Comparison (RSVD vs TPS-GN-c)', 'Position', [200, 200, 750, 500]);
% % time_matrix = [time_rsvd', time_tps'];
% % b = bar(time_matrix, 0.6);
% % % 设置图形样式
% % set(gca, 'XTickLabel', {'A_1 (Fast Decay)', 'A_2 (Medium Decay)', 'A_3 (Slow Decay)'}, 'FontSize', 10);
% % ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% % title('Computation Time Comparison: Standard RSVD vs. TPS-GN-c', 'FontSize', 12, 'FontWeight', 'bold');
% % legend({'Standard RSVD', 'TPS-GN-c'}, 'Location', 'northwest', 'FontSize', 10);
% % grid on;
% % % 在柱状图上方标注精确数值
% % for i = 1:size(time_matrix, 1)
% %     for j = 1:size(time_matrix, 2)
% %         text(b(j).XEndPoints(i), time_matrix(i, j), ...
% %             sprintf('%.4f s', time_matrix(i, j)), ...
% %             'HorizontalAlignment', 'center', ...
% %             'VerticalAlignment', 'bottom', ...
% %             'FontSize', 9, 'FontWeight', 'bold');
% %     end
% % end
% % % =========================================================================
% % % 算法与辅助函数库
% % % =========================================================================
% % % --- 测试矩阵生成函数 ---
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 10000; end
% %     if nargin < 2, n = 3000; end
% %     if nargin < 3, density = 0.025; end
% %     
% %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% %     
% %     for j = 1:min(m, n)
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
% % % --- 2. Algorithm 5-1: GN-c-W (返回 V) ---
% % function V = gn_c_w_v(A, k, l)
% %     d = k + l;
% %     [~, n] = size(A);
% %     Omega = randn(n, d);
% %     [Omega_r, ~] = qr(A * Omega, 0);
% %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% %     [~, R] = qr(A * Omega_c, 0);
% %     
% %     R_hat_T = R_hat';
% %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% %     V = Omega_c * V_svd;
% % end
% % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % function V = ps_gn_c_v(A, k, l, t)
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
% %         [Psi, R_hat] = qr(Z, 0);
% %         
% %         [~, R_L] = qr(A * Psi, 0);
% %         C = R_L * (pinv(R_hat') * R_hat');
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Psi * V_c;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, d);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R_hat] = qr(Z, 0);
% %         W_mat = A' * Psi;
% %         [Q_R, R_R] = qr(W_mat, 0);
% %         C = R_hat * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % function V = ss_gn_c_v(A, k, l, t)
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
% %         L = As * Psi;
% %         R = A' * Phi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat') * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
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
% %         L = A * Phi;
% %         R = As' * Psi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % function V = tps_gn_c_v(A, k, l, t)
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
% %         L = As * Psi;
% %         R = A' * Phi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat') * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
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
% %         L = A * Phi;
% %         R = As' * Psi;
% %         [~, R_L] = qr(L, 0);
% %         [Q_R, R_R] = qr(R, 0);
% %         C = R_L * pinv(R_hat) * R_R';
% %         [~, ~, V_c] = svd(C, 'econ');
% %         V = Q_R * V_c;
% %     end
% % end
% % 
% % 
% % 
% % % %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图与算法耗时对比)
% % % clear; clc; close all;
% % % rng(42); % 固定随机数种子
% % % 
% % % % 1. 参数设置
% % % m = 10000; n = 3000; density = 0.025;
% % % k = 30; l = 5; % k: 目标秩, l: 过采样参数
% % % d = k + l;    % 随机投影维度 (35)
% % % 
% % % % 为各算法针对 A1, A2, A3 独立配置子采样列数 t
% % % t_ps_vals  = [160, 180, 200]; % PS-GN-c
% % % t_ss_vals  = [200, 220, 240]; % SS-GN-c
% % % t_tps_vals = [240, 260, 280]; % TPS-GN-c
% % % 
% % % % 初始化耗时记录数组
% % % time_rsvd = zeros(1, 3);
% % % time_tps  = zeros(1, 3);
% % % 
% % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % matrix_list = {
% % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % };
% % % 
% % % figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (5 Algorithms)', ...
% % %        'Position', [50, 50, 1500, 900]);
% % % 
% % % % 3. 循环计算 3 种矩阵下 5 种算法的右奇异向量对齐度 |V' * V_star|
% % % for m_idx = 1:3
% % %     A_curr = matrix_list{m_idx, 1};
% % %     mat_name = matrix_list{m_idx, 2};
% % %     
% % %     % 获取当前矩阵对应的 t 参数
% % %     t_ps  = t_ps_vals(m_idx);
% % %     t_ss  = t_ss_vals(m_idx);
% % %     t_tps = t_tps_vals(m_idx);
% % %     
% % %     % 计算当前矩阵精确的前 k 个右奇异向量 V_star
% % %     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
% % %     V_star = V_full(:, 1:k);
% % %     
% % %     % (1) Standard RSVD (记录耗时)
% % %     tic;
% % %     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
% % %     time_rsvd(m_idx) = toc;
% % %     V_rsvd = V_rsvd(:, 1:k);
% % %     
% % %     % (2) Alg 5-1: GN-c-W
% % %     V_gn = gn_c_w_v(A_curr, k, l);
% % %     V_gn = V_gn(:, 1:k);
% % %     
% % %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% % %     V_ps = ps_gn_c_v(A_curr, k, l, t_ps);
% % %     V_ps = V_ps(:, 1:k);
% % %     
% % %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% % %     V_ss = ss_gn_c_v(A_curr, k, l, t_ss);
% % %     V_ss = V_ss(:, 1:k);
% % %     
% % %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) (记录耗时)
% % %     tic;
% % %     V_tps = tps_gn_c_v(A_curr, k, l, t_tps);
% % %     time_tps(m_idx) = toc;
% % %     V_tps = V_tps(:, 1:k);
% % %     
% % %     V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
% % %     
% % %     % 当前矩阵下 5 种算法的子图标题
% % %     alg_titles = {
% % %         'RSVD', ...
% % %         'Alg 5-1: GN-c-W', ...
% % %         sprintf('PS-GN-c (t=%d)', t_ps), ...
% % %         sprintf('SS-GN-c (t=%d)', t_ss), ...
% % %         sprintf('TPS-GN-c (t=%d)', t_tps)
% % %     };
% % %     
% % %     % 绘制 3 行 x 5 列 子图热力图
% % %     for a_idx = 1:5
% % %         subplot_idx = (m_idx - 1) * 5 + a_idx;
% % %         subplot(3, 5, subplot_idx);
% % %         
% % %         V_curr = V_all{a_idx};
% % %         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
% % %         colorbar;
% % %         
% % %         title(sprintf('%s\n[%s]', alg_titles{a_idx}, mat_name), 'FontSize', 8);
% % %         xlabel('V_*'); ylabel('V');
% % %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % %         axis square;
% % %     end
% % % end
% % % colormap jet;
% % % 
% % % % =========================================================================
% % % % 4. 绘制 Standard RSVD 与 TPS-GN-c 算法计算耗时对比柱状图
% % % % =========================================================================
% % % figure('Name', 'Computation Time Comparison (RSVD vs TPS-GN-c)', 'Position', [200, 200, 750, 500]);
% % % time_matrix = [time_rsvd', time_tps'];
% % % b = bar(time_matrix, 0.6);
% % % 
% % % % 设置图形样式
% % % set(gca, 'XTickLabel', {'A_1 (Fast Decay)', 'A_2 (Medium Decay)', 'A_3 (Slow Decay)'}, 'FontSize', 10);
% % % ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% % % title('Computation Time Comparison: Standard RSVD vs. TPS-GN-c', 'FontSize', 12, 'FontWeight', 'bold');
% % % legend({'Standard RSVD', 'TPS-GN-c'}, 'Location', 'northwest', 'FontSize', 10);
% % % grid on;
% % % 
% % % % 在柱状图上方标注精确数值
% % % for i = 1:size(time_matrix, 1)
% % %     for j = 1:size(time_matrix, 2)
% % %         text(b(j).XEndPoints(i), time_matrix(i, j), ...
% % %             sprintf('%.4f s', time_matrix(i, j)), ...
% % %             'HorizontalAlignment', 'center', ...
% % %             'VerticalAlignment', 'bottom', ...
% % %             'FontSize', 9, 'FontWeight', 'bold');
% % %     end
% % % end
% % % 
% % % % =========================================================================
% % % % 算法与辅助函数库
% % % % =========================================================================
% % % % --- 测试矩阵生成函数 ---
% % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % %     if nargin < 1, m = 10000; end
% % %     if nargin < 2, n = 3000; end
% % %     if nargin < 3, density = 0.025; end
% % %     
% % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % %     
% % %     for j = 1:min(m, n)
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
% % % % --- 2. Algorithm 5-1: GN-c-W (返回 V) ---
% % % function V = gn_c_w_v(A, k, l)
% % %     d = k + l;
% % %     [~, n] = size(A);
% % %     Omega = randn(n, d);
% % %     [Omega_r, ~] = qr(A * Omega, 0);
% % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % %     [~, R] = qr(A * Omega_c, 0);
% % %     
% % %     R_hat_T = R_hat';
% % %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % %     V = Omega_c * V_svd;
% % % end
% % % 
% % % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % function V = ps_gn_c_v(A, k, l, t)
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
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         
% % %         [~, R_L] = qr(A * Psi, 0);
% % %         C = R_L * (pinv(R_hat') * R_hat');
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Psi * V_c;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(t, d);
% % %         X = As' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         W_mat = A' * Psi;
% % %         [Q_R, R_R] = qr(W_mat, 0);
% % %         C = R_hat * pinv(R_hat) * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
% % %     end
% % % end
% % % 
% % % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % function V = ss_gn_c_v(A, k, l, t)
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
% % %         L = As * Psi;
% % %         R = A' * Phi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat') * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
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
% % %         L = A * Phi;
% % %         R = As' * Psi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat) * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
% % %     end
% % % end
% % % 
% % % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % function V = tps_gn_c_v(A, k, l, t)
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
% % %         L = As * Psi;
% % %         R = A' * Phi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat') * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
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
% % %         L = A * Phi;
% % %         R = As' * Psi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat) * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
% % %     end
% % % end
% % % 
% % 
% % 
% % % %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图对比 - 5 种算法)
% % % clear; clc; close all;
% % % rng(42); % 固定随机数种子
% % % 
% % % % 1. 参数设置
% % % m = 10000; n = 3000; density = 0.025;
% % % k = 30; l = 5; % k: 目标秩, l: 过采样参数
% % % d = k + l;    % 随机投影维度 (35)
% % % 
% % % % 设置三个均匀的子采样列数/行数 t
% % % t_vals = round(linspace(150, 450, 3)); % [150, 300, 450]
% % % 
% % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % matrix_list = {
% % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % };
% % % 
% % % % 使用第 2 个均匀 t 值 (t = 300) 作为主绘图对比参数
% % % t_default = t_vals(2); 
% % % 
% % % % 算法名称列表（扩充至 5 种算法）
% % % alg_names = {
% % %     'RSVD';
% % %     'Alg 5-1: GN-c-W';
% % %     sprintf('PS-GN-c (Alg 4-1, t=%d)', t_default);
% % %     sprintf('SS-GN-c (Alg 4-2, t=%d)', t_default);
% % %     sprintf('TPS-GN-c (Alg 4-3, t=%d)', t_default)
% % % };
% % % 
% % % figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (5 Algorithms)', 'Position', [50, 50, 1500, 900]);
% % % 
% % % % 3. 循环计算 3 种矩阵下 5 种算法的右奇异向量对齐度 |V' * V_star|
% % % for m_idx = 1:3
% % %     A_curr = matrix_list{m_idx, 1};
% % %     mat_name = matrix_list{m_idx, 2};
% % %     
% % %     % 计算当前矩阵精确的前 k 个右奇异向量 V_star
% % %     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
% % %     V_star = V_full(:, 1:k);
% % %     
% % %     % (1) Standard RSVD
% % %     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
% % %     V_rsvd = V_rsvd(:, 1:k);
% % %     
% % %     % (2) Alg 5-1: GN-c-W
% % %     V_gn = gn_c_w_v(A_curr, k, l);
% % %     V_gn = V_gn(:, 1:k);
% % %     
% % %     % (3) Alg 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c)
% % %     V_ps = ps_gn_c_v(A_curr, k, l, t_default);
% % %     V_ps = V_ps(:, 1:k);
% % %     
% % %     % (4) Alg 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c)
% % %     V_ss = ss_gn_c_v(A_curr, k, l, t_default);
% % %     V_ss = V_ss(:, 1:k);
% % %     
% % %     % (5) Alg 4-3: Two-Pass Subsampling GN-c (TPS-GN-c)
% % %     V_tps = tps_gn_c_v(A_curr, k, l, t_default);
% % %     V_tps = V_tps(:, 1:k);
% % %     
% % %     V_all = {V_rsvd, V_gn, V_ps, V_ss, V_tps};
% % %     
% % %     % 绘制 3 行 x 5 列 子图热力图
% % %     for a_idx = 1:5
% % %         subplot_idx = (m_idx - 1) * 5 + a_idx;
% % %         subplot(3, 5, subplot_idx);
% % %         
% % %         V_curr = V_all{a_idx};
% % %         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
% % %         colorbar;
% % %         
% % %         title(sprintf('%s\n[%s]', alg_names{a_idx}, mat_name), 'FontSize', 8);
% % %         xlabel('V_*'); ylabel('V');
% % %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % %         axis square;
% % %     end
% % % end
% % % colormap jet;
% % % 
% % % fprintf('已完成测试！使用的 3 个均匀子采样列数 t 分别为: t1 = %d, t2 = %d, t3 = %d\n', ...
% % %         t_vals(1), t_vals(2), t_vals(3));
% % % 
% % % % =========================================================================
% % % % 算法与辅助函数库
% % % % =========================================================================
% % % 
% % % % --- 测试矩阵生成函数 ---
% % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % %     if nargin < 1, m = 10000; end
% % %     if nargin < 2, n = 6000; end
% % %     if nargin < 3, density = 0.025; end
% % %     
% % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % %     
% % %     for j = 1:min(m, n)
% % %         xj = sprand(m, 1, density);
% % %         yj = sprand(n, 1, density);
% % %         
% % %         if j <= 20
% % %             c1 = 10000 / (j^2); % A1: 快速衰减
% % %             c2 = 100 / j;         % A2: 中速衰减
% % %             c3 = 10 / (j^0.5);     % A3: 慢速衰减
% % %         else
% % %             c1 = 1 / (j^2);       % A1 尾部衰减
% % %             c2 = 1 / j;           % A2 尾部衰减
% % %             c3 = 1 / (j^0.5);     % A3 尾部衰减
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
% % % % --- 2. Algorithm 5-1: GN-c-W (返回 V) ---
% % % function V = gn_c_w_v(A, k, l)
% % %     d = k + l;
% % %     [~, n] = size(A);
% % %     Omega = randn(n, d);
% % %     [Omega_r, ~] = qr(A * Omega, 0);
% % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % %     [~, R] = qr(A * Omega_c, 0);
% % %     
% % %     R_hat_T = R_hat';
% % %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % %     V = Omega_c * V_svd;
% % % end
% % % 
% % % % --- 3. Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % function V = ps_gn_c_v(A, k, l, t)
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
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         
% % %         [~, R_L] = qr(A * Psi, 0);
% % %         C = R_L * (pinv(R_hat') * R_hat');
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Psi * V_c;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(t, d);
% % %         X = As' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         W_mat = A' * Psi;
% % %         [Q_R, R_R] = qr(W_mat, 0);
% % %         C = R_hat * pinv(R_hat) * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
% % %     end
% % % end
% % % 
% % % % --- 4. Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % function V = ss_gn_c_v(A, k, l, t)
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
% % %         L = As * Psi;
% % %         R = A' * Phi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat') * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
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
% % %         L = A * Phi;
% % %         R = As' * Psi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat) * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
% % %     end
% % % end
% % % 
% % % % --- 5. Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % function V = tps_gn_c_v(A, k, l, t)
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
% % %         L = As * Psi;
% % %         R = A' * Phi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat') * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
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
% % %         L = A * Phi;
% % %         R = As' * Psi;
% % %         [~, R_L] = qr(L, 0);
% % %         [Q_R, R_R] = qr(R, 0);
% % %         C = R_L * pinv(R_hat) * R_R';
% % %         [~, ~, V_c] = svd(C, 'econ');
% % %         V = Q_R * V_c;
% % %     end
% % % end
% % % 
% % % 
% % % 
% % % % %% Example 5.1 - Figure 3 (不同衰减速度矩阵右奇异向量热力图对比 - 4 种算法)
% % % % clear; clc; close all;
% % % % rng(42); % 固定随机数种子
% % % % 
% % % % % 1. 参数设置
% % % % m = 10000; n = 6000; density = 0.025;
% % % % k = 30; l = 5; % k: 目标秩, l: 过采样参数
% % % % d = k + l;    % 随机投影维度 (35)
% % % % 
% % % % % 设置三个均匀的子采样列数 t
% % % % t_vals = round(linspace(150, 450, 3)); % [100, 200, 300]
% % % % 
% % % % % 2. 生成 3 种多项式衰减速度的测试矩阵 (A1, A2, A3)
% % % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % % 
% % % % matrix_list = {
% % % %     A1, 'A_1 (Fast Decay: p=3.0)';
% % % %     A2, 'A_2 (Medium Decay: p=1.5)';
% % % %     A3, 'A_3 (Slow Decay: p=0.5)'
% % % % };
% % % % 
% % % % % 使用第 2 个均匀 t 值 (t = 200) 作为主绘图对比参数
% % % % t_default = t_vals(2); 
% % % % 
% % % % % 算法名称 (保留 4 种算法)
% % % % alg_names = {
% % % %     'RSVD';
% % % %     'Alg 5-1: GN-c-W';
% % % %     sprintf('Alg 5-2: One-Pass (t=%d)', t_default);
% % % %     sprintf('Alg 5-3: Two-Pass (t=%d)', t_default)
% % % % };
% % % % 
% % % % figure('Name', 'Figure 3 - Right Singular Vector Alignment Heatmaps (4 Algorithms)', 'Position', [50, 50, 1200, 900]);
% % % % 
% % % % % 3. 循环计算 3 种矩阵下 4 种算法的右奇异向量对齐度 |V' * V_star|
% % % % for m_idx = 1:3
% % % %     A_curr = matrix_list{m_idx, 1};
% % % %     mat_name = matrix_list{m_idx, 2};
% % % %     
% % % %     % 计算当前矩阵精确的前 k 个右奇异向量 V_star
% % % %     [~, ~, V_full] = svd(full(A_curr), 'econ'); 
% % % %     V_star = V_full(:, 1:k);
% % % %     
% % % %     % (1) Standard RSVD
% % % %     [~, ~, V_rsvd] = rsvd(A_curr, k, l);
% % % %     V_rsvd = V_rsvd(:, 1:k);
% % % %     
% % % %     % (2) Alg 5-1: GN-c-W
% % % %     V_gn = gn_c_w_v(A_curr, k, l);
% % % %     V_gn = V_gn(:, 1:k);
% % % %     
% % % %     % (3) Alg 5-2: One-Pass Subsampling GN-c-W
% % % %     V_op_gn = onepass_gn_c_w_v(A_curr, k, l, t_default);
% % % %     V_op_gn = V_op_gn(:, 1:k);
% % % %     
% % % %     % (4) Alg 5-3: Two-Pass Subsampling GN-c-W
% % % %     V_tp_gn = twopass_gn_c_w_v(A_curr, k, l, t_default);
% % % %     V_tp_gn = V_tp_gn(:, 1:k);
% % % %     
% % % %     V_all = {V_rsvd, V_gn, V_op_gn, V_tp_gn};
% % % %     
% % % %     % 绘制 3 行 x 4 列 子图热力图
% % % %     for a_idx = 1:4
% % % %         subplot_idx = (m_idx - 1) * 4 + a_idx;
% % % %         subplot(3, 4, subplot_idx);
% % % %         
% % % %         V_curr = V_all{a_idx};
% % % %         imagesc(log10(abs(V_curr' * V_star) + 1e-16));
% % % %         colorbar;
% % % %         
% % % %         title(sprintf('%s\n[%s]', alg_names{a_idx}, mat_name), 'FontSize', 8);
% % % %         xlabel('V_*'); ylabel('V');
% % % %         clim([-10, 0]); % 控制对角线与非对角线对比刻度
% % % %         axis square;
% % % %     end
% % % % end
% % % % colormap jet;
% % % % 
% % % % fprintf('已完成测试！使用的 3 个均匀子采样列数 t 分别为: t1 = %d, t2 = %d, t3 = %d\n', ...
% % % %         t_vals(1), t_vals(2), t_vals(3));
% % % % 
% % % % % =========================================================================
% % % % % 算法与辅助函数库
% % % % % =========================================================================
% % % % 
% % % % % --- 1. 标准 RSVD ---
% % % % function [U, S, V] = rsvd(A, k, l)
% % % %     [~, n] = size(A);
% % % %     [Q, ~] = qr(A * randn(n, k + l), 0);
% % % %     [W, S, V] = svd(Q' * A, 'econ'); 
% % % %     U = Q * W;
% % % % end
% % % % 
% % % % % --- 2. Algorithm 5-1: GN-c-W (返回 V) ---
% % % % function V = gn_c_w_v(A, k, l)
% % % %     d = k + l;
% % % %     [~, n] = size(A);
% % % %     Omega = randn(n, d);
% % % %     [Omega_r, ~] = qr(A * Omega, 0);
% % % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % % %     [~, R] = qr(A * Omega_c, 0);
% % % %     
% % % %     R_hat_T = R_hat';
% % % %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % % %     V = Omega_c * V_svd;
% % % % end
% % % % 
% % % % % --- 3. Algorithm 5-2: One-Pass Subsampling GN-c-W (返回 V) ---
% % % % function V = onepass_gn_c_w_v(A, k, l, t)
% % % %     d = k + l;
% % % %     [~, n] = size(A);
% % % %     if t > n, t = n; end
% % % %     col_idx = randperm(n, t);
% % % %     Ac = A(:, col_idx);
% % % %     
% % % %     Omega = randn(t, d);
% % % %     [Omega_r, ~] = qr(Ac * Omega, 0);
% % % %     [Omega_c, R_hat] = qr(A' * Omega_r, 0);
% % % %     [~, R] = qr(A * Omega_c, 0);
% % % %     
% % % %     R_hat_T = R_hat';
% % % %     [~, ~, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
% % % %     V = Omega_c * V_svd;
% % % % end
% % % % 
% % % % % --- 4. Algorithm 5-3: Two-Pass Subsampling GN-c-W (返回 V) ---
% % % % function V = twopass_gn_c_w_v(A, k, l, t)
% % % %     d = k + l;
% % % %     [~, n] = size(A);
% % % %     if t > n, t = n; end
% % % %     col_idx = randperm(n, t);
% % % %     Ac = A(:, col_idx);
% % % %     
% % % %     Omega = randn(t, d);
% % % %     [Omega_r, ~] = qr(Ac * Omega, 0);
% % % %     [Omega_c, R_hat] = qr(Ac' * Omega_r, 0);
% % % %     [~, R1] = qr(Ac * Omega_c, 0);
% % % %     [Q2, R2] = qr(A' * Omega_r, 0);
% % % %     
% % % %     R_hat_T = R_hat';
% % % %     [~, ~, V_svd] = svd(R1 * (pinv(R_hat_T) * R2'), 'econ');
% % % %     V = Q2 * V_svd;
% % % % end