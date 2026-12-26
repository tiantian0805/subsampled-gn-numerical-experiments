% =========================================================================
% Randomized SVD / GN-c Algorithms Comparison with DEIM-CUR
% (Integrated with Publication Style Plotting & Enhanced Visibility)
% Modified: Evaluated on 3 matrices, using Relative Frobenius Norm Error
% =========================================================================
clear; clc; close all;

%% 1. 参数设置
m = 10000; n = 3000;             % 矩阵维度 
k = 30; l = 5;                  % 目标秩 k 与超采样参数 l
alpha_vec = 2:14;               % 重采样比例系数
t_vec = alpha_vec * (k + l);    % 采样行/列数 t = alpha * (k+l)
density = 0.025;

%% 2. 构建目标矩阵 A1, A2, A3 (对应三种不同的奇异值衰减速度)
% 假设 generate_test_matrices1 会一次性返回三种不同衰减情况的矩阵
[A1, A2, A3] = generate_test_matrices1(m, n, density);

matrices = {A1, A2, A3};
titles = {'A_1', 'A_2', 'A_3'};

%% 3. 主实验与学术级绘图循环
% 增高了图像高度以容纳三个子图 (高度从 850 调整为 1000)
figure('Name', 'CUR Relative Error Comparison', 'Position', [100, 100, 750, 1000], 'Color', 'w');

for idx = 1:3
    A = matrices{idx};
    
    % [修改点] 将 normest (2-范数估计) 更改为 F 范数计算
    norm_A = norm(A, 'fro'); 
    
    % --- (1) Standard RSVD ---
    [U_rsvd, S_rsvd, V_rsvd] = run_rsvd(A, k, l);
    err_cur_rsvd = run_deim_cur(A, U_rsvd, V_rsvd, k, norm_A);
    
    % --- (2) Algorithm 5-1: GN-c-W ---
    [U_gncw, S_gncw, V_gncw] = gn_c_w(A, k, l);
    err_cur_gncw = run_deim_cur(A, U_gncw, V_gncw, k, norm_A);
    
    % --- (3) 随采样数 t 变化的采样 GN-c 算法 ---
    num_t = length(t_vec);
    err_cur_ps  = zeros(num_t, 1);
    err_cur_ss  = zeros(num_t, 1);
    err_cur_tps = zeros(num_t, 1);
    
    for i = 1:num_t
        t = t_vec(i);
        
        [U_ps, S_ps, V_ps] = ps_gn_c(A, k, l, t);
        err_cur_ps(i) = run_deim_cur(A, U_ps, V_ps, k, norm_A);
        
        [U_ss, S_ss, V_ss] = ss_gn_c(A, k, l, t);
        err_cur_ss(i) = run_deim_cur(A, U_ss, V_ss, k, norm_A);
        
        [U_tps, S_tps, V_tps] = tps_gn_c(A, k, l, t);
        err_cur_tps(i) = run_deim_cur(A, U_tps, V_tps, k, norm_A);
    end
    
    % --- 4. 学术级绘图排版融入 ---
    % [修改点] 更改为 3 行 1 列的子图布局
    ax_main = subplot(3, 1, idx);
    hold(ax_main, 'on');
    
    % 现代学术配色定义 (RGB)
    c_rsvd  = [0.00, 0.45, 0.70]; % 加深的冷灰色
    c_gncw  = [0.90, 0.35, 0.40]; % 醒目的深红色
    c_ps    = [0.55, 0.90, 0.55]; % 深蓝色
    c_ss    = [0.50, 0.95, 0.95]; % 青绿色
    c_tps   = [0.78, 0.63, 0.86]; % 紫色
    
    % 先画随 t 变化的动态曲线 (带标记)，避免其遮挡基准线
    h3 = semilogy(t_vec, err_cur_ps, '-s', 'Color', c_ps, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
    h4 = semilogy(t_vec, err_cur_ss, '-d', 'Color', c_ss, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
    h5 = semilogy(t_vec, err_cur_tps, '-^', 'Color', c_tps, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
    
    % 后画 RSVD 和 GN-c，去除标记，使用加粗线条作为贯穿全局的参考线
    h1 = semilogy(t_vec, repmat(err_cur_rsvd, size(t_vec)), ':o', 'Color', c_rsvd, 'LineWidth', 1.5);
    h2 = semilogy(t_vec, repmat(err_cur_gncw, size(t_vec)), '-v', 'Color', c_gncw, 'LineWidth', 1.5);
    
    % 坐标轴与风格精修
    title(titles{idx}, 'FontName', 'Helvetica', 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Subsampling parameter $t$', 'Interpreter', 'latex', 'FontSize', 11); 
    ylabel('Relative CUR Error (F-norm)', 'FontName', 'Helvetica', 'FontSize', 11);
    
    grid(ax_main, 'on');
    set(ax_main, 'GridColor', [0.85, 0.85, 0.85], 'GridAlpha', 0.6, 'GridLineStyle', ':');
    set(ax_main, 'Box', 'off', 'TickDir', 'out', 'Color', 'w');
    set(ax_main, 'FontName', 'Helvetica', 'FontSize', 10);
    xlim([min(t_vec)-5, max(t_vec)+5]);
    
    % 动态 Y 轴裁剪，强制放大算法间的差异细节
    all_y_data = [err_cur_rsvd; err_cur_gncw; err_cur_ps; err_cur_ss; err_cur_tps];
    ymin = min(all_y_data) * 0.7;
    ymax = max(err_cur_rsvd, err_cur_gncw) * 20; 
    ylim([ymin, ymax]);
    
    % 图例排版
    if idx == 1
        lgd = legend([h1, h2, h3, h4, h5], ...
                    {'CUR (RSVD)', 'CUR (GN-c)', 'CUR (PS-GN-c)', 'CUR (SS-GN-c)', 'CUR (TPS-GN-c)'}, ...
                    'Orientation', 'horizontal', 'Location', 'northoutside');
        set(lgd, 'Box', 'off', 'Color', 'none', 'FontName', 'Helvetica', 'FontSize', 9);
    end
end

%% =========================================================================
%% 4. GN-c 算法系列
%% =========================================================================
% --- Algorithm 5-1: GN-c ---
function [U, S, V] = gn_c_w(A, k, l)
    d = k + l;
    [~, n] = size(A);
    Omega = randn(n, d);
    [Omega_r, ~] = qr(full(A * Omega), 0);
    [Omega_c, R_hat] = qr(full(A' * Omega_r), 0);
    [Q, R] = qr(full(A * Omega_c), 0);
    R_hat_T = R_hat';
    [W, S, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
    U = Q * W;
    V = Omega_c * V_svd;
end

% --- Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
function [U, S, V] = ps_gn_c(A, k, l, t)
    d = k + l;
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(t, d);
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
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, d);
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

% --- Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
function [U, S, V] = ss_gn_c(A, k, l, t)
    d = k + l;
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(n, d);
        X = A * Omega;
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
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(m, d);
        X = A' * Omega;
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

% --- Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
function [U, S, V] = tps_gn_c(A, k, l, t)
    d = k + l;
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(t, d);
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
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, d);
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

%% =========================================================================
%% 5. 辅助算法与 CUR 误差评估函数
%% =========================================================================
% 标准 RSVD (Algorithm 2.1)
function [U, S, V] = run_rsvd(A, k, l)
    n = size(A, 2);
    Omega = randn(n, k + l);
    [Q, ~] = qr(full(A * Omega), 0);
    [W, S, V] = svd(Q' * A, 'econ');
    U = Q * W;
end

% DEIM 算法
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

% DEIM 诱导的 CUR 分解误差评估
function err_cur = run_deim_cur(A, W, V, k, norm_A)
    p = deim(W(:, 1:k)); % 行索引选取
    q = deim(V(:, 1:k)); % 列索引选取
    
    R_mat = A(p, :);
    C = A(:, q);
    
    U_cur = pinv(full(C)) * A * pinv(full(R_mat));
    
    % [修改点] 直接计算相对 F 范数误差
    % A 是稀疏矩阵，C * U_cur * R_mat 是低秩分解带来的扰动，计算十分高效
    err_cur = norm(A - C * (U_cur * R_mat), 'fro') / norm_A;
end




% % =========================================================================
% % Randomized SVD / GN-c Algorithms Comparison with DEIM-CUR
% % (Integrated with Publication Style Plotting & Enhanced Visibility)
% % =========================================================================
% clear; clc; close all;
% 
% %% 1. 参数设置
% m = 10000; n = 600;            % 矩阵维度 
% k = 30; l = 5;                  % 目标秩 k 与超采样参数 l
% alpha_vec = 2:14;               % 重采样比例系数
% t_vec = alpha_vec * (k + l);    % 采样行/列数 t = alpha * (k+l)
% density=0.025;
% %% 2. 构建稀疏随机向量与目标矩阵 A1, A2
% % rng(42); % 固定随机种子以保证可复现性
% % X = cell(3000, 1); 
% % Y = cell(3000, 1);
% % for j = 1:3000
% %     X{j} = sprand(m, 1, 0.025); % 密度为 0.025 的稀疏向量
% %     Y{j} = sprand(n, 1, 0.025);
% % end
% 
% % 构造 A1 (奇异值快速衰减)
% [~, A2, ~] = generate_test_matrices1(m, n, density);
% % A1 = sparse(m, n);
% % for j = 1:20
% %     A1 = A1 + (10000/j^2) * (X{j} * Y{j}');
% % end
% % for j = 21:3000
% %     A1 = A1 + (1/j^2) * (X{j} * Y{j}');
% % end
% 
% % 构造 A2 (奇异值缓慢衰减)
% [~, ~, A3] = generate_test_matrices1(m, n, density);
% % A2 = sparse(m, n);
% % for j = 1:20
% %     A2 = A2 + (1000/j) * (X{j} * Y{j}');
% % end
% % for j = 21:3000
% %     A2 = A2 + (1/j) * (X{j} * Y{j}');
% % end
% 
% matrices = {A2, A3};
% titles = {'A_2', 'A_3'};
% 
% %% 3. 主实验与学术级绘图循环
% figure('Name', 'CUR Relative Error Comparison', 'Position', [100, 100, 750, 850], 'Color', 'w');
% 
% for idx = 1:2
%     A = matrices{idx};
%     norm_A = normest(A); % 估计矩阵 2-范数用于计算相对误差
%     
%     % --- (1) Standard RSVD ---
%     [U_rsvd, S_rsvd, V_rsvd] = run_rsvd(A, k, l);
%     err_cur_rsvd = run_deim_cur(A, U_rsvd, V_rsvd, k, norm_A);
%     
%     % --- (2) Algorithm 5-1: GN-c-W ---
%     [U_gncw, S_gncw, V_gncw] = gn_c_w(A, k, l);
%     err_cur_gncw = run_deim_cur(A, U_gncw, V_gncw, k, norm_A);
%     
%     % --- (3) 随采样数 t 变化的采样 GN-c 算法 ---
%     num_t = length(t_vec);
%     err_cur_ps  = zeros(num_t, 1);
%     err_cur_ss  = zeros(num_t, 1);
%     err_cur_tps = zeros(num_t, 1);
%     
%     for i = 1:num_t
%         t = t_vec(i);
%         
%         [U_ps, S_ps, V_ps] = ps_gn_c(A, k, l, t);
%         err_cur_ps(i) = run_deim_cur(A, U_ps, V_ps, k, norm_A);
%         
%         [U_ss, S_ss, V_ss] = ss_gn_c(A, k, l, t);
%         err_cur_ss(i) = run_deim_cur(A, U_ss, V_ss, k, norm_A);
%         
%         [U_tps, S_tps, V_tps] = tps_gn_c(A, k, l, t);
%         err_cur_tps(i) = run_deim_cur(A, U_tps, V_tps, k, norm_A);
%     end
%     
%     % --- 4. 学术级绘图排版融入 ---
%     ax_main = subplot(2, 1, idx);
%     hold(ax_main, 'on');
%     
%     % 现代学术配色定义 (RGB)
%     c_rsvd  = [0.00, 0.45, 0.70]; % 加深的冷灰色
%     c_gncw  = [0.90, 0.35, 0.40]; % 醒目的深红色
%     c_ps    = [0.55, 0.90, 0.55]; % 深蓝色
%     c_ss    = [0.50, 0.95, 0.95]; % 青绿色
%     c_tps   = [0.78, 0.63, 0.86]; % 紫色
%     
%     % 先画随 t 变化的动态曲线 (带标记)，避免其遮挡基准线
%     h3 = semilogy(t_vec, err_cur_ps, '-s', 'Color', c_ps, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
%     h4 = semilogy(t_vec, err_cur_ss, '-d', 'Color', c_ss, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
%     h5 = semilogy(t_vec, err_cur_tps, '-^', 'Color', c_tps, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
% 
%     % 后画 RSVD 和 GN-c，去除标记，使用加粗线条作为贯穿全局的参考线
%     h1 = semilogy(t_vec, repmat(err_cur_rsvd, size(t_vec)), ':o', 'Color', c_rsvd, 'LineWidth', 1.5);
%     h2 = semilogy(t_vec, repmat(err_cur_gncw, size(t_vec)), '-v', 'Color', c_gncw, 'LineWidth', 1.5);
%     
%     % 坐标轴与风格精修
%     title(titles{idx}, 'FontName', 'Helvetica', 'FontSize', 12, 'FontWeight', 'bold');
%     xlabel('Subsampling parameter $t$', 'Interpreter', 'latex', 'FontSize', 11); 
%     ylabel('Relative CUR Error', 'FontName', 'Helvetica', 'FontSize', 11);
%     
%     grid(ax_main, 'on');
%     set(ax_main, 'GridColor', [0.85, 0.85, 0.85], 'GridAlpha', 0.6, 'GridLineStyle', ':');
%     set(ax_main, 'Box', 'off', 'TickDir', 'out', 'Color', 'w');
%     set(ax_main, 'FontName', 'Helvetica', 'FontSize', 10);
%     xlim([min(t_vec)-5, max(t_vec)+5]);
%     
%     % 动态 Y 轴裁剪，强制放大算法间的差异细节
%     all_y_data = [err_cur_rsvd; err_cur_gncw; err_cur_ps; err_cur_ss; err_cur_tps];
%     ymin = min(all_y_data) * 0.7;
%     % 将 Y 轴上限限制在基准线的 20 倍以内，过滤掉早期极差的重构值拉扯坐标系
%     ymax = max(err_cur_rsvd, err_cur_gncw) * 20; 
%     ylim([ymin, ymax]);
%     
%     % 图例排版
%     if idx == 1
%         lgd = legend([h1, h2, h3, h4, h5], ...
%                     {'CUR (RSVD)', 'CUR (GN-c)', 'CUR (PS-GN-c)', 'CUR (SS-GN-c)', 'CUR (TPS-GN-c)'}, ...
%                     'Orientation', 'horizontal', 'Location', 'northoutside');
%         set(lgd, 'Box', 'off', 'Color', 'none', 'FontName', 'Helvetica', 'FontSize', 9);
%     end
% end
% 
% %% =========================================================================
% %% 4. GN-c 算法系列
% %% =========================================================================
% % --- Algorithm 5-1: GN-c ---
% function [U, S, V] = gn_c_w(A, k, l)
%     d = k + l;
%     [~, n] = size(A);
%     Omega = randn(n, d);
%     [Omega_r, ~] = qr(full(A * Omega), 0);
%     [Omega_c, R_hat] = qr(full(A' * Omega_r), 0);
%     [Q, R] = qr(full(A * Omega_c), 0);
%     R_hat_T = R_hat';
%     [W, S, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
%     U = Q * W;
%     V = Omega_c * V_svd;
% end
% 
% % --- Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% function [U, S, V] = ps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A' * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         
%         W = A * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R_W * pinv(R') * R', 'econ');
%         U = Q_W * U_m;
%         V = Psi * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         
%         W = A' * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R * pinv(R) * R_W', 'econ');
%         U = Psi * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% % --- Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% function [U, S, V] = ss_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(n, d);
%         X = A * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(m, d);
%         X = A' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% % --- Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% function [U, S, V] = tps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% %% =========================================================================
% %% 5. 辅助算法与 CUR 误差评估函数
% %% =========================================================================
% % 标准 RSVD (Algorithm 2.1)
% function [U, S, V] = run_rsvd(A, k, l)
%     n = size(A, 2);
%     Omega = randn(n, k + l);
%     [Q, ~] = qr(full(A * Omega), 0);
%     [W, S, V] = svd(Q' * A, 'econ');
%     U = Q * W;
% end
% 
% % DEIM 算法
% function p = deim(U)
%     k = size(U, 2);
%     p = zeros(k, 1);
%     [~, p(1)] = max(abs(U(:, 1)));
%     for j = 2:k
%         c = U(p(1:j-1), 1:j-1) \ U(p(1:j-1), j);
%         r = U(:, j) - U(:, 1:j-1) * c;
%         [~, p(j)] = max(abs(r));
%     end
% end
% 
% % DEIM 诱导的 CUR 分解误差评估
% function err_cur = run_deim_cur(A, W, V, k, norm_A)
%     p = deim(W(:, 1:k)); % 行索引选取
%     q = deim(V(:, 1:k)); % 列索引选取
%     
%     R_mat = A(p, :);
%     C = A(:, q);
%     
%     U_cur = pinv(full(C)) * A * pinv(full(R_mat));
%     err_cur = normest_implicit_cur(A, C, U_cur, R_mat) / norm_A;
% end
% 
% % 隐式矩阵 (A - C*U*R) 谱范数估计
% function nVal = normest_implicit_cur(A, C, U_cur, R_mat)
%     A_op = @(x, flag) implicit_cur_mult(A, C, U_cur, R_mat, x, flag);
%     nVal = normest_handle(A_op, size(A, 1), size(A, 2));
% end
% 
% function y = implicit_cur_mult(A, C, U_cur, R_mat, x, flag)
%     if strcmp(flag, 'notransp')
%         y = A * x - C * (U_cur * (R_mat * x));
%     else
%         y = A' * x - R_mat' * (U_cur' * (C' * x));
%     end
% end
% 
% % 基于幂迭代的矩阵算子 2-范数估计器
% function e = normest_handle(A_op, m, n)
%     x = randn(n, 1);
%     x = x / norm(x);
%     for iter = 1:20
%         y = A_op(x, 'notransp');
%         norm_y = norm(y);
%         if norm_y == 0, e = 0; return; end
%         x = A_op(y / norm_y, 'transp');
%         e = norm(x);
%         if e == 0, return; end
%         x = x / e;
%     end
% end








% % =========================================================================
% % Randomized SVD / GN-c Algorithms Comparison with DEIM-CUR (Publication Style)
% % =========================================================================
% clear; clc; close all;
% 
% %% 1. 参数设置
% m = 10000; n = 300;            % 矩阵维度
% k = 30; l = 5;                  % 目标秩 k 与超采样参数 l
% alpha_vec = 2:14;               % 重采样比例系数
% t_vec = alpha_vec * (k + l);    % 采样行/列数 t = alpha * (k+l)
% 
% %% 2. 构建稀疏随机向量与目标矩阵 A1, A2
% rng(42); % 固定随机种子以保证可复现性
% X = cell(300, 1); 
% Y = cell(300, 1);
% for j = 1:300
%     X{j} = sprand(m, 1, 0.025); 
%     Y{j} = sprand(n, 1, 0.025);
% end
% 
% % 构造 A1 (奇异值快速衰减)
% A1 = sparse(m, n);
% for j = 1:20,  A1 = A1 + (10000/j^2) * (X{j} * Y{j}'); end
% for j = 21:300, A1 = A1 + (1/j^2) * (X{j} * Y{j}'); end
% 
% % 构造 A2 (奇异值缓慢衰减)
% A2 = sparse(m, n);
% for j = 1:20,  A2 = A2 + (1000/j) * (X{j} * Y{j}'); end
% for j = 21:300, A2 = A2 + (1/j) * (X{j} * Y{j}'); end
% 
% matrices = {A1, A2};
% titles = {'A_1 (Fast Decay)', 'A_2 (Slow Decay)'};
% 
% %% 3. 主实验与学术级绘图循环
% figure('Name', 'CUR Relative Error Comparison', 'Position', [100, 100, 750, 850], 'Color', 'w');
% 
% for idx = 1:2
%     A = matrices{idx};
%     norm_A = normest(A); % 估计矩阵 2-范数用于计算相对误差
%     
%     % --- (1) Standard RSVD ---
%     [U_rsvd, ~, V_rsvd] = run_rsvd(A, k, l);
%     err_cur_rsvd = run_deim_cur(A, U_rsvd, V_rsvd, k, norm_A);
%     
%     % --- (2) Algorithm 5-1: GN-c-W ---
%     [U_gncw, ~, V_gncw] = gn_c_w(A, k, l);
%     err_cur_gncw = run_deim_cur(A, U_gncw, V_gncw, k, norm_A);
%     
%     % --- (3) 随采样数 t 变化的采样 GN-c 算法 ---
%     num_t = length(t_vec);
%     err_cur_ps  = zeros(num_t, 1);
%     err_cur_ss  = zeros(num_t, 1);
%     err_cur_tps = zeros(num_t, 1);
%     
%     for i = 1:num_t
%         t = t_vec(i);
%         [U_ps, ~, V_ps]   = ps_gn_c(A, k, l, t);
%         err_cur_ps(i)     = run_deim_cur(A, U_ps, V_ps, k, norm_A);
%         
%         [U_ss, ~, V_ss]   = ss_gn_c(A, k, l, t);
%         err_cur_ss(i)     = run_deim_cur(A, U_ss, V_ss, k, norm_A);
%         
%         [U_tps, ~, V_tps] = tps_gn_c(A, k, l, t);
%         err_cur_tps(i)    = run_deim_cur(A, U_tps, V_tps, k, norm_A);
%     end
%     
%     % --- 4. 学术级绘图排版 ---
%     ax_main = subplot(2, 1, idx);
%     hold(ax_main, 'on');
%     
%     % 现代学术配色定义 (RGB)
%     c_rsvd  = [0.55, 0.55, 0.55]; % 冷灰色 (基准)
%     c_gncw  = [0.85, 0.32, 0.10]; % 橘红色 (基准GN-c-W)
%     c_ps    = [0.00, 0.45, 0.74]; % 深蓝色
%     c_ss    = [0.47, 0.67, 0.19]; % 青绿色
%     c_tps   = [0.49, 0.18, 0.56]; % 紫色
%     
%     % 绘制主图曲线
%     h1 = semilogy(t_vec, repmat(err_cur_rsvd, size(t_vec)), '--o', 'Color', c_rsvd, 'LineWidth', 1.2, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c_rsvd);
%     h2 = semilogy(t_vec, repmat(err_cur_gncw, size(t_vec)), '-.v', 'Color', c_gncw, 'LineWidth', 1.2, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c_gncw);
%     h3 = semilogy(t_vec, err_cur_ps, '-s', 'Color', c_ps, 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c_ps);
%     h4 = semilogy(t_vec, err_cur_ss, '-d', 'Color', c_ss, 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c_ss);
%     h5 = semilogy(t_vec, err_cur_tps, '-^', 'Color', c_tps, 'LineWidth', 1.8, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c_tps);
%     
%     % 坐标轴与风格精修
%     title(titles{idx}, 'FontName', 'Helvetica', 'FontSize', 12, 'FontWeight', 'bold');
%     xlabel('Subsampling parameter $t$', 'Interpreter', 'latex', 'FontSize', 11); 
%     ylabel('Relative CUR Error', 'FontName', 'Helvetica', 'FontSize', 11);
%     
%     grid(ax_main, 'on');
%     set(ax_main, 'GridColor', [0.85, 0.85, 0.85], 'GridAlpha', 0.6, 'GridLineStyle', ':');
%     set(ax_main, 'Box', 'off', 'TickDir', 'out', 'Color', 'w');
%     set(ax_main, 'XColor', [0.2, 0.2, 0.2], 'YColor', [0.2, 0.2, 0.2]);
%     set(ax_main, 'FontName', 'Helvetica', 'FontSize', 10);
%     
%     xlim([min(t_vec)-5, max(t_vec)+5]);
%     
%     % 自动调整 Y 轴上下界，防止数据被边缘裁切
%     all_y_data = [err_cur_rsvd; err_cur_gncw; err_cur_ps; err_cur_ss; err_cur_tps];
%     ymin = min(all_y_data) * 0.5;
%     ymax = max(all_y_data) * 2.0;
%     ylim([ymin, ymax]);
%     
%     % 仅在第一个子图上方设置美观的横向 5 列图例
%     if idx == 1
%         lgd = legend([h1, h2, h3, h4, h5], ...
%                     {'CUR (RSVD)', 'CUR (GN-c)', 'CUR (PS-GN-c)', 'CUR (SS-GN-c)', 'CUR (TPS-GN-c)'}, ...
%                     'Orientation', 'horizontal', 'Location', 'northoutside');
%         set(lgd, 'Box', 'off', 'Color', 'none', 'FontName', 'Helvetica', 'FontSize', 9);
%     end
% end
% 
% %% =========================================================================
% %% 4. GN-c 算法系列
% %% =========================================================================
% function [U, S, V] = gn_c_w(A, k, l)
%     d = k + l;
%     [~, n] = size(A);
%     Omega = randn(n, d);
%     [Omega_r, ~] = qr(full(A * Omega), 0);
%     [Omega_c, R_hat] = qr(full(A' * Omega_r), 0);
%     [Q, R] = qr(full(A * Omega_c), 0);
%     R_hat_T = R_hat';
%     [W, S, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
%     U = Q * W;
%     V = Omega_c * V_svd;
% end
% 
% function [U, S, V] = ps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A' * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         W = A * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R_W * pinv(R') * R', 'econ');
%         U = Q_W * U_m;
%         V = Psi * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         W = A' * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R * pinv(R) * R_W', 'econ');
%         U = Psi * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% function [U, S, V] = ss_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(n, d);
%         X = A * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(m, d);
%         X = A' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% function [U, S, V] = tps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% %% =========================================================================
% %% 5. 辅助算法与 CUR 误差评估函数
% %% =========================================================================
% function [U, S, V] = run_rsvd(A, k, l)
%     n = size(A, 2);
%     Omega = randn(n, k + l);
%     [Q, ~] = qr(full(A * Omega), 0);
%     [W, S, V] = svd(Q' * A, 'econ');
%     U = Q * W;
% end
% 
% function p = deim(U)
%     k = size(U, 2);
%     p = zeros(k, 1);
%     [~, p(1)] = max(abs(U(:, 1)));
%     for j = 2:k
%         c = U(p(1:j-1), 1:j-1) \ U(p(1:j-1), j);
%         r = U(:, j) - U(:, 1:j-1) * c;
%         [~, p(j)] = max(abs(r));
%     end
% end
% 
% function err_cur = run_deim_cur(A, W, V, k, norm_A)
%     p = deim(W(:, 1:k)); 
%     q = deim(V(:, 1:k)); 
%     R_mat = A(p, :);
%     C = A(:, q);
%     U_cur = pinv(full(C)) * A * pinv(full(R_mat));
%     err_cur = normest_implicit_cur(A, C, U_cur, R_mat) / norm_A;
% end
% 
% function nVal = normest_implicit_cur(A, C, U_cur, R_mat)
%     A_op = @(x, flag) implicit_cur_mult(A, C, U_cur, R_mat, x, flag);
%     nVal = normest_handle(A_op, size(A, 1), size(A, 2));
% end
% 
% function y = implicit_cur_mult(A, C, U_cur, R_mat, x, flag)
%     if strcmp(flag, 'notransp')
%         y = A * x - C * (U_cur * (R_mat * x));
%     else
%         y = A' * x - R_mat' * (U_cur' * (C' * x));
%     end
% end
% 
% function e = normest_handle(A_op, ~, n)
%     x = randn(n, 1);
%     x = x / norm(x);
%     for iter = 1:20
%         y = A_op(x, 'notransp');
%         norm_y = norm(y);
%         if norm_y == 0, e = 0; return; end
%         x = A_op(y / norm_y, 'transp');
%         e = norm(x);
%         if e == 0, return; end
%         x = x / e;
%     end
% end



% =========================================================================
% Randomized SVD / GN-c Algorithms Comparison with DEIM-CUR
% Matrix dimensions: m = 300000, n = 300
% =========================================================================

% clear; clc; close all;
% 
% %% 1. 参数设置
% m = 10000; n = 3000;            % 矩阵维度
% k = 30; l = 5;                  % 目标秩 k 与超采样参数 l
% alpha_vec = 2:14;               % 重采样比例系数
% t_vec = alpha_vec * (k + l);    % 采样行/列数 t = alpha * (k+l)
% 
% %% 2. 构建稀疏随机向量与目标矩阵 A1, A2
% %[A1, A2, A3] = generate_test_matrices1(m, n, 0.025);
% rng(42); % 固定随机种子以保证可复现性
% X = cell(300, 1); 
% Y = cell(300, 1);
% for j = 1:300
%     X{j} = sprand(m, 1, 0.025); % 密度为 0.025 的稀疏向量
%     Y{j} = sprand(n, 1, 0.025);
% end
% 
% % 构造 A1 (奇异值快速衰减)
% A1 = sparse(m, n);
% for j = 1:20
%     A1 = A1 + (10000/j^2) * (X{j} * Y{j}');
% end
% for j = 21:300
%     A1 = A1 + (1/j^2) * (X{j} * Y{j}');
% end
% 
% % 构造 A2 (奇异值缓慢衰减)
% A2 = sparse(m, n);
% for j = 1:20
%     A2 = A2 + (1000/j) * (X{j} * Y{j}');
% end
% for j = 21:300
%     A2 = A2 + (1/j) * (X{j} * Y{j}');
% end
% 
% matrices = {A1, A2};
% titles = {'A_1 (Fast Decay)', 'A_2 (Slow Decay)'};
% 
% %% 3. 主实验循环
% figure('Position', [100, 100, 700, 900]);
% 
% for idx = 1:2
%     A = matrices{idx};
%     norm_A = normest(A); % 估计矩阵 2-范数用于计算相对误差
%     
%     % --- (1) Standard RSVD ---
%     [U_rsvd, S_rsvd, V_rsvd] = run_rsvd(A, k, l);
%     err_cur_rsvd = run_deim_cur(A, U_rsvd, V_rsvd, k, norm_A);
%     
%     % --- (2) Algorithm 5-1: GN-c-W ---
%     [U_gncw, S_gncw, V_gncw] = gn_c_w(A, k, l);
%     err_cur_gncw = run_deim_cur(A, U_gncw, V_gncw, k, norm_A);
%     
%     % --- (3) 随采样数 t 变化的采样 GN-c 算法 ---
%     num_t = length(t_vec);
%     err_cur_ps  = zeros(num_t, 1);
%     err_cur_ss  = zeros(num_t, 1);
%     err_cur_tps = zeros(num_t, 1);
%     
%     for i = 1:num_t
%         t = t_vec(i);
%         
%         % Algorithm 4-1: PS-GN-c
%         [U_ps, S_ps, V_ps] = ps_gn_c(A, k, l, t);
%         err_cur_ps(i) = run_deim_cur(A, U_ps, V_ps, k, norm_A);
%         
%         % Algorithm 4-2: SS-GN-c
%         [U_ss, S_ss, V_ss] = ss_gn_c(A, k, l, t);
%         err_cur_ss(i) = run_deim_cur(A, U_ss, V_ss, k, norm_A);
%         
%         % Algorithm 4-3: TPS-GN-c
%         [U_tps, S_tps, V_tps] = tps_gn_c(A, k, l, t);
%         err_cur_tps(i) = run_deim_cur(A, U_tps, V_tps, k, norm_A);
%     end
%     
%     % --- 4. 绘图 (仅绘制虚线部分) ---
%     subplot(2, 1, idx);
%     
%     % 基准 1: RSVD (虚线)
%     semilogy(t_vec, repmat(err_cur_rsvd, size(t_vec)), 'k--o', 'LineWidth', 1, 'MarkerSize', 5); hold on;
%     
%     % 基准 2: GN-c-W (虚线)
%     semilogy(t_vec, repmat(err_cur_gncw, size(t_vec)), 'm--v', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % PS-GN-c (虚线)
%     semilogy(t_vec, err_cur_ps, 'b--s', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % SS-GN-c (虚线)
%     semilogy(t_vec, err_cur_ss, 'r--d', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % TPS-GN-c (虚线)
%     semilogy(t_vec, err_cur_tps, 'g--^', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     title(titles{idx});
%     xlabel('Subsampling parameter t'); ylabel('Relative Error');
%     grid on; xlim([min(t_vec)-10, max(t_vec)+10]);
%     
%     if idx == 1
%         legend({'CUR (RSVD)', ...
%                 'CUR (GN-c-W)', ...
%                 'CUR (PS-GN-c)', ...
%                 'CUR (SS-GN-c)', ...
%                 'CUR (TPS-GN-c)'}, ...
%                 'Location', 'northeastout');
%     end
% end
% 
% %% =========================================================================
% %% 4. GN-c 算法系列
% %% =========================================================================
% 
% % --- Algorithm 5-1: GN-c-W ---
% function [U, S, V] = gn_c_w(A, k, l)
%     d = k + l;
%     [~, n] = size(A);
%     Omega = randn(n, d);
%     [Omega_r, ~] = qr(full(A * Omega), 0);
%     [Omega_c, R_hat] = qr(full(A' * Omega_r), 0);
%     [Q, R] = qr(full(A * Omega_c), 0);
%     R_hat_T = R_hat';
%     [W, S, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
%     U = Q * W;
%     V = Omega_c * V_svd;
% end
% 
% % --- Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% function [U, S, V] = ps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A' * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         
%         W = A * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R_W * pinv(R') * R', 'econ');
%         U = Q_W * U_m;
%         V = Psi * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         
%         W = A' * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R * pinv(R) * R_W', 'econ');
%         U = Psi * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% % --- Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% function [U, S, V] = ss_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(n, d);
%         X = A * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(m, d);
%         X = A' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% % --- Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% function [U, S, V] = tps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% %% =========================================================================
% %% 5. 辅助算法与 CUR 误差评估函数
% %% =========================================================================
% 
% % 标准 RSVD (Algorithm 2.1)
% function [U, S, V] = run_rsvd(A, k, l)
%     n = size(A, 2);
%     Omega = randn(n, k + l);
%     [Q, ~] = qr(full(A * Omega), 0);
%     [W, S, V] = svd(Q' * A, 'econ');
%     U = Q * W;
% end
% 
% % DEIM 算法
% function p = deim(U)
%     k = size(U, 2);
%     p = zeros(k, 1);
%     [~, p(1)] = max(abs(U(:, 1)));
%     for j = 2:k
%         c = U(p(1:j-1), 1:j-1) \ U(p(1:j-1), j);
%         r = U(:, j) - U(:, 1:j-1) * c;
%         [~, p(j)] = max(abs(r));
%     end
% end
% 
% % DEIM 诱导的 CUR 分解误差评估
% function err_cur = run_deim_cur(A, W, V, k, norm_A)
%     p = deim(W(:, 1:k)); % 行索引选取
%     q = deim(V(:, 1:k)); % 列索引选取
%     
%     R_mat = A(p, :);
%     C = A(:, q);
%     
%     U_cur = pinv(full(C)) * A * pinv(full(R_mat));
%     err_cur = normest_implicit_cur(A, C, U_cur, R_mat) / norm_A;
% end
% 
% % 隐式矩阵 (A - C*U*R) 谱范数估计
% function nVal = normest_implicit_cur(A, C, U_cur, R_mat)
%     A_op = @(x, flag) implicit_cur_mult(A, C, U_cur, R_mat, x, flag);
%     nVal = normest_handle(A_op, size(A, 1), size(A, 2));
% end
% 
% function y = implicit_cur_mult(A, C, U_cur, R_mat, x, flag)
%     if strcmp(flag, 'notransp')
%         y = A * x - C * (U_cur * (R_mat * x));
%     else
%         y = A' * x - R_mat' * (U_cur' * (C' * x));
%     end
% end
% 
% % 基于幂迭代的矩阵算子 2-范数估计器
% function e = normest_handle(A_op, m, n)
%     x = randn(n, 1);
%     x = x / norm(x);
%     for iter = 1:20
%         y = A_op(x, 'notransp');
%         norm_y = norm(y);
%         if norm_y == 0, e = 0; return; end
%         x = A_op(y / norm_y, 'transp');
%         e = norm(x);
%         if e == 0, return; end
%         x = x / e;
%     end
% end
% % =========================================================================
% % Randomized SVD / GN-c Algorithms Comparison with DEIM-CUR
% % Matrix dimensions: m = 300000, n = 300
% % =========================================================================
% 
% clear; clc; close all;
% 
% %% 1. 参数设置
% m = 300000; n = 300;            % 矩阵维度
% k = 30; l = 5;                  % 目标秩 k 与超采样参数 l
% alpha_vec = 3:14;               % 重采样比例系数
% t_vec = alpha_vec * (k + l);    % 采样行/列数 t = alpha * (k+l)
% 
% %% 2. 构建稀疏随机向量与目标矩阵 A1, A2
% rng(42); % 固定随机种子以保证可复现性
% X = cell(300, 1); 
% Y = cell(300, 1);
% for j = 1:300
%     X{j} = sprand(m, 1, 0.025); % 密度为 0.025 的稀疏向量
%     Y{j} = sprand(n, 1, 0.025);
% end
% 
% % 构造 A1 (奇异值快速衰减)
% A1 = sparse(m, n);
% for j = 1:10
%     A1 = A1 + (1000/j) * (X{j} * Y{j}');
% end
% for j = 11:300
%     A1 = A1 + (1/j) * (X{j} * Y{j}');
% end
% 
% % 构造 A2 (奇异值缓慢衰减)
% A2 = sparse(m, n);
% for j = 1:10
%     A2 = A2 + (2/j) * (X{j} * Y{j}');
% end
% for j = 11:300
%     A2 = A2 + (1/j) * (X{j} * Y{j}');
% end
% 
% matrices = {A1, A2};
% titles = {'A_1 (Fast Decay)', 'A_2 (Slow Decay)'};
% 
% %% 3. 主实验循环
% figure('Position', [100, 100, 700, 900]);
% 
% for idx = 1:2
%     A = matrices{idx};
%     norm_A = normest(A); % 估计矩阵 2-范数用于计算相对误差
%     
%     % --- (1) Standard RSVD ---
%     [U_rsvd, S_rsvd, V_rsvd] = run_rsvd(A, k, l);
%     err_svd_rsvd = compute_rel_err(A, U_rsvd, S_rsvd, V_rsvd, norm_A);
%     err_cur_rsvd = run_deim_cur(A, U_rsvd, V_rsvd, k, norm_A);
%     
%     % --- (2) Algorithm 5-1: GN-c-W ---
%     [U_gncw, S_gncw, V_gncw] = gn_c_w(A, k, l);
%     err_svd_gncw = compute_rel_err(A, U_gncw, S_gncw, V_gncw, norm_A);
%     err_cur_gncw = run_deim_cur(A, U_gncw, V_gncw, k, norm_A);
%     
%     % --- (3) 随采样数 t 变化的采样 GN-c 算法 ---
%     num_t = length(t_vec);
%     err_svd_ps  = zeros(num_t, 1); err_cur_ps  = zeros(num_t, 1);
%     err_svd_ss  = zeros(num_t, 1); err_cur_ss  = zeros(num_t, 1);
%     err_svd_tps = zeros(num_t, 1); err_cur_tps = zeros(num_t, 1);
%     
%     for i = 1:num_t
%         t = t_vec(i);
%         
%         % Algorithm 4-1: PS-GN-c
%         [U_ps, S_ps, V_ps] = ps_gn_c(A, k, l, t);
%         err_svd_ps(i) = compute_rel_err(A, U_ps, S_ps, V_ps, norm_A);
%         err_cur_ps(i) = run_deim_cur(A, U_ps, V_ps, k, norm_A);
%         
%         % Algorithm 4-2: SS-GN-c
%         [U_ss, S_ss, V_ss] = ss_gn_c(A, k, l, t);
%         err_svd_ss(i) = compute_rel_err(A, U_ss, S_ss, V_ss, norm_A);
%         err_cur_ss(i) = run_deim_cur(A, U_ss, V_ss, k, norm_A);
%         
%         % Algorithm 4-3: TPS-GN-c
%         [U_tps, S_tps, V_tps] = tps_gn_c(A, k, l, t);
%         err_svd_tps(i) = compute_rel_err(A, U_tps, S_tps, V_tps, norm_A);
%         err_cur_tps(i) = run_deim_cur(A, U_tps, V_tps, k, norm_A);
%     end
%     
%     % --- 4. 绘图 ---
%     subplot(2, 1, idx);
%     
%     % 基准 1: RSVD (常线)
%     semilogy(t_vec, repmat(err_svd_rsvd, size(t_vec)), 'k-o', 'LineWidth', 1, 'MarkerSize', 5); hold on;
%     semilogy(t_vec, repmat(err_cur_rsvd, size(t_vec)), 'k--o', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % 基准 2: GN-c-W (常线)
%     semilogy(t_vec, repmat(err_svd_gncw, size(t_vec)), 'm-v', 'LineWidth', 1, 'MarkerSize', 5);
%     semilogy(t_vec, repmat(err_cur_gncw, size(t_vec)), 'm--v', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % PS-GN-c
%     semilogy(t_vec, err_svd_ps, 'b-s', 'LineWidth', 1, 'MarkerSize', 5);
%     semilogy(t_vec, err_cur_ps, 'b--s', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % SS-GN-c
%     semilogy(t_vec, err_svd_ss, 'r-d', 'LineWidth', 1, 'MarkerSize', 5);
%     semilogy(t_vec, err_cur_ss, 'r--d', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     % TPS-GN-c
%     semilogy(t_vec, err_svd_tps, 'g-^', 'LineWidth', 1, 'MarkerSize', 5);
%     semilogy(t_vec, err_cur_tps, 'g--^', 'LineWidth', 1, 'MarkerSize', 5);
%     
%     title(titles{idx});
%     xlabel('Subsampling parameter t'); ylabel('Relative Error');
%     grid on; xlim([min(t_vec)-10, max(t_vec)+10]);
%     
%     if idx == 1
%         legend({'SVD (RSVD)', 'CUR (RSVD)', ...
%                 'SVD (GN-c-W)', 'CUR (GN-c-W)', ...
%                 'SVD (PS-GN-c)', 'CUR (PS-GN-c)', ...
%                 'SVD (SS-GN-c)', 'CUR (SS-GN-c)', ...
%                 'SVD (TPS-GN-c)', 'CUR (TPS-GN-c)'}, ...
%                 'Location', 'northeastout');
%     end
% end
% 
% %% =========================================================================
% %% 4. GN-c 算法系列
% %% =========================================================================
% 
% % --- Algorithm 5-1: GN-c-W ---
% function [U, S, V] = gn_c_w(A, k, l)
%     d = k + l;
%     [~, n] = size(A);
%     Omega = randn(n, d);
%     [Omega_r, ~] = qr(full(A * Omega), 0);
%     [Omega_c, R_hat] = qr(full(A' * Omega_r), 0);
%     [Q, R] = qr(full(A * Omega_c), 0);
%     R_hat_T = R_hat';
%     [W, S, V_svd] = svd(R * (pinv(R_hat_T) * R_hat_T), 'econ');
%     U = Q * W;
%     V = Omega_c * V_svd;
% end
% 
% % --- Algorithm 4-1: Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% function [U, S, V] = ps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A' * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         
%         W = A * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R_W * pinv(R') * R', 'econ');
%         U = Q_W * U_m;
%         V = Psi * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Z = A * Phi;
%         [Psi, R] = qr(full(Z), 0);
%         
%         W = A' * Psi;
%         [Q_W, R_W] = qr(full(W), 0);
%         [U_m, S, V_m] = svd(R * pinv(R) * R_W', 'econ');
%         U = Psi * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% % --- Algorithm 4-2: Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% function [U, S, V] = ss_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(n, d);
%         X = A * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(m, d);
%         X = A' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% % --- Algorithm 4-3: Two-Pass Subsampling GN-c (TPS-GN-c) ---
% function [U, S, V] = tps_gn_c(A, k, l, t)
%     d = k + l;
%     [m, n] = size(A);
%     if m <= n
%         t = min(t, n);
%         col_idx = randperm(n, t);
%         As = A(:, col_idx);
%         Omega = randn(t, d);
%         X = As * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As' * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = As * Psi;
%         W = A' * Phi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat') * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     else
%         t = min(t, m);
%         row_idx = randperm(m, t);
%         As = A(row_idx, :);
%         Omega = randn(t, d);
%         X = As' * Omega;
%         [Phi, ~] = qr(full(X), 0);
%         Y = As * Phi;
%         [Psi, R_hat] = qr(full(Y), 0);
%         
%         Z = A * Phi;
%         W = As' * Psi;
%         [Q_Z, R_Z] = qr(full(Z), 0);
%         [Q_W, R_W] = qr(full(W), 0);
%         M = R_Z * (pinv(R_hat) * R_W');
%         [U_m, S, V_m] = svd(M, 'econ');
%         U = Q_Z * U_m;
%         V = Q_W * V_m;
%     end
% end
% 
% %% =========================================================================
% %% 5. 辅助算法与误差评估函数
% %% =========================================================================
% 
% % 标准 RSVD (Algorithm 2.1)
% function [U, S, V] = run_rsvd(A, k, l)
%     n = size(A, 2);
%     Omega = randn(n, k + l);
%     [Q, ~] = qr(full(A * Omega), 0);
%     [W, S, V] = svd(Q' * A, 'econ');
%     U = Q * W;
% end
% 
% % DEIM 算法
% function p = deim(U)
%     k = size(U, 2);
%     p = zeros(k, 1);
%     [~, p(1)] = max(abs(U(:, 1)));
%     for j = 2:k
%         c = U(p(1:j-1), 1:j-1) \ U(p(1:j-1), j);
%         r = U(:, j) - U(:, 1:j-1) * c;
%         [~, p(j)] = max(abs(r));
%     end
% end
% 
% % DEIM 诱导的 CUR 分解
% function err_cur = run_deim_cur(A, W, V, k, norm_A)
%     p = deim(W(:, 1:k)); % 行索引选取
%     q = deim(V(:, 1:k)); % 列索引选取
%     
%     R_mat = A(p, :);
%     C = A(:, q);
%     
%     U_cur = pinv(full(C)) * A * pinv(full(R_mat));
%     err_cur = normest_implicit_cur(A, C, U_cur, R_mat) / norm_A;
% end
% 
% % 计算 SVD 的相对谱范数误差 ||A - U*S*V'||_2 / ||A||_2
% function err_svd = compute_rel_err(A, U, S, V, norm_A)
%     err_svd = normest_implicit_svd(A, U, S, V) / norm_A;
% end
% 
% % 隐式矩阵 (A - U*S*V') 谱范数估计
% function nVal = normest_implicit_svd(A, U, S, V)
%     A_op = @(x, flag) implicit_svd_mult(A, U, S, V, x, flag);
%     nVal = normest_handle(A_op, size(A, 1), size(A, 2));
% end
% 
% function y = implicit_svd_mult(A, U, S, V, x, flag)
%     if strcmp(flag, 'notransp')
%         y = A * x - U * (S * (V' * x));
%     else
%         y = A' * x - V * (S' * (U' * x));
%     end
% end
% 
% % 隐式矩阵 (A - C*U*R) 谱范数估计
% function nVal = normest_implicit_cur(A, C, U_cur, R_mat)
%     A_op = @(x, flag) implicit_cur_mult(A, C, U_cur, R_mat, x, flag);
%     nVal = normest_handle(A_op, size(A, 1), size(A, 2));
% end
% 
% function y = implicit_cur_mult(A, C, U_cur, R_mat, x, flag)
%     if strcmp(flag, 'notransp')
%         y = A * x - C * (U_cur * (R_mat * x));
%     else
%         y = A' * x - R_mat' * (U_cur' * (C' * x));
%     end
% end
% 
% % 基于幂迭代的矩阵算子 2-范数估计器
% function e = normest_handle(A_op, m, n)
%     x = randn(n, 1);
%     x = x / norm(x);
%     for iter = 1:20
%         y = A_op(x, 'notransp');
%         norm_y = norm(y);
%         if norm_y == 0, e = 0; return; end
%         x = A_op(y / norm_y, 'transp');
%         e = norm(x);
%         if e == 0, return; end
%         x = x / e;
%     end
% end