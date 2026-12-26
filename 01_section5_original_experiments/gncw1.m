%% Example 5.1 - 三矩阵 (A1, A2 & A3) 性能与时间效率对比测试
clear; clc; close all;

rng(42); % 固定随机种子保证结果可复现

% 1. 矩阵参数设置
m = 10000;      % 行数
n = 3000;       % 列数
target_k = 30;  % 单次测试目标截断秩
p = 5;          % Oversampling 参数 (l = k + p)
t_sub = 300;    % Subsampling 采样的列数/行数
density = 0.025;% 稀疏度

fprintf('==================================================\n');
fprintf('正在生成 %d x %d 稀疏测试矩阵 (A1, A2 & A3)...\n', m, n);

% 生成稀疏测试矩阵并转为满矩阵
[A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% mat_file_path = '/Users/tiantian/Desktop/sparse/sinc15.mat';  % <-- 替换为目标矩阵的路径
% fprintf('==================================================\n');
% fprintf('正在读取 .mat 文件: %s ...\n', mat_file_path);
% 
% data = load(mat_file_path);
% [A1_sp, matrix_name] = extract_matrix_from_struct(data);


test_matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
matrix_names = {'Matrix A1 (Fast Decay)', 'Matrix A2 (Medium Decay)', 'Matrix A3 (Slow Decay)'};
num_matrices = length(test_matrices);

algorithms = { ...
    'Randomized SVD (rSVD)', ...
    'GN-c (Alg 3-2)', ...
    'Primary-Subsampled One-Pass GN-c (PS-GN-c)', ...
    'Secondary-Subsampled One-Pass GN-c (SS-GN-c)', ...
    'Two-Pass Subsampling GN-c (TPS-GN-c)'};
num_algos = length(algorithms);

%% 2. 单次运行 (k = 30) 性能评估与控制台表格输出
for m_idx = 1:num_matrices
    A = test_matrices{m_idx};
    norm_A_F = norm(A, 'fro');
    norm_A_2 = norm(A, 2);
    s_single = svd(A);
    
    times = zeros(num_algos, 1);
    errors_F = zeros(num_algos, 1);
    errors_2 = zeros(num_algos, 1);
    
    % --- 运行 5 种算法 ---
    tic; A_hat = algo_randomized_svd(A, target_k, p); times(1) = toc;
    errors_F(1) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(1) = norm(A - A_hat, 2) / norm_A_2;
    
    tic; A_hat = algo_gn_c(A, target_k); times(2) = toc;
    errors_F(2) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(2) = norm(A - A_hat, 2) / norm_A_2;
    
    tic; A_hat = algo_ps_gn_c(A, target_k, t_sub); times(3) = toc;
    errors_F(3) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(3) = norm(A - A_hat, 2) / norm_A_2;
    
    tic; A_hat = algo_ss_gn_c(A, target_k, t_sub); times(4) = toc;
    errors_F(4) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(4) = norm(A - A_hat, 2) / norm_A_2;
    
    tic; A_hat = algo_tps_gn_c(A, target_k, t_sub); times(5) = toc;
    errors_F(5) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(5) = norm(A - A_hat, 2) / norm_A_2;
    
    tsvd_F = norm(s_single(target_k+1:end), 2) / norm_A_F;
    tsvd_2 = s_single(target_k+1) / norm_A_2;
    
    T = table(algorithms', times, errors_F, errors_2, ...
        'VariableNames', {'Algorithm', 'Time_Sec', 'Rel_Fro_Error', 'Rel_2Norm_Error'});
    fprintf('\n=== 性能对比结果: %s (k = %d) ===\n', matrix_names{m_idx}, target_k);
    disp(T);
    fprintf('Optimal TSVD Baseline: Rel Fro Error = %g | Rel 2-Norm Error = %g\n', tsvd_F, tsvd_2);
end

%% 3. 多秩 (Rank k) 循环计算
fprintf('\n==================================================\n');
fprintf('正在进行多秩 (Rank k) 评估计算...\n');

max_k = min([floor(min(m, n) * 0.8), 200]);
k_list = 40:20:max_k; 
num_k = length(k_list);

% 存储 3 个矩阵的计算结果
t_mats = cell(num_matrices, 1);
err_F_mats = cell(num_matrices, 1);
err_2_mats = cell(num_matrices, 1);

tsvd_err_F_all = zeros(num_matrices, num_k);
tsvd_err_2_all = zeros(num_matrices, num_k);

for m_idx = 1:num_matrices
    A = test_matrices{m_idx};
    norm_A_F = norm(A, 'fro');
    norm_A_2 = norm(A, 2);
    
    fprintf('计算精确奇异值分解以作 TSVD 基线 (%s)...\n', matrix_names{m_idx});
    s = svd(A);
    
    t_mat = zeros(num_algos, num_k);
    err_mat_F = zeros(num_algos, num_k);
    err_mat_2 = zeros(num_algos, num_k);
    
    for idx = 1:num_k
        kk = k_list(idx);
        t_param = min(max(m, n), 4 * kk);
        
        % TSVD 下界
        tsvd_err_F_all(m_idx, idx) = norm(s(kk+1:end), 2) / norm_A_F;
        tsvd_err_2_all(m_idx, idx) = s(kk+1) / norm_A_2;
        
        % 1) rSVD
        tic; A_hat = algo_randomized_svd(A, kk, p);
        t_mat(1, idx) = toc;
        err_mat_F(1, idx) = norm(A - A_hat, 'fro') / norm_A_F;
        err_mat_2(1, idx) = norm(A - A_hat, 2) / norm_A_2;
        
        % 2) GN-c
        tic; A_hat = algo_gn_c(A, kk);
        t_mat(2, idx) = toc;
        err_mat_F(2, idx) = norm(A - A_hat, 'fro') / norm_A_F;
        err_mat_2(2, idx) = norm(A - A_hat, 2) / norm_A_2;
        
        % 3) PS-GN-c
        tic; A_hat = algo_ps_gn_c(A, kk, t_param);
        t_mat(3, idx) = toc;
        err_mat_F(3, idx) = norm(A - A_hat, 'fro') / norm_A_F;
        err_mat_2(3, idx) = norm(A - A_hat, 2) / norm_A_2;
        
        % 4) SS-GN-c
        tic; A_hat = algo_ss_gn_c(A, kk, t_param);
        t_mat(4, idx) = toc;
        err_mat_F(4, idx) = norm(A - A_hat, 'fro') / norm_A_F;
        err_mat_2(4, idx) = norm(A - A_hat, 2) / norm_A_2;
        
        % 5) TPS-GN-c
        tic; A_hat = algo_tps_gn_c(A, kk, t_param);
        t_mat(5, idx) = toc;
        err_mat_F(5, idx) = norm(A - A_hat, 'fro') / norm_A_F;
        err_mat_2(5, idx) = norm(A - A_hat, 2) / norm_A_2;
    end
    
    t_mats{m_idx} = t_mat;
    err_F_mats{m_idx} = err_mat_F;
    err_2_mats{m_idx} = err_mat_2;
end
%% 4. 图窗 1：三矩阵算法近似误差对比大图 (3x2 紧密结构)
fprintf('正在绘制图窗 1：三矩阵算法误差对比图 (3x2 结构)...\n');
% 预定义线型、线宽与标记（匹配高级排版要求）
line_styles = {':o', '--v', '-s', '-d', '-^'};
line_widths = [1.5, 1.5, 1.5, 1.5, 1.5];
colors = [
    0.00, 0.45, 0.70; % 1. rSVD
    0.90, 0.35, 0.40; % 2. GN-c     
    0.55, 0.90, 0.55; % 3. PS-GN-c  
    0.50, 0.95, 0.95; % 4. SS-GN-c  
    0.78, 0.63, 0.86; % 5. TPS-GN-c 
];

fig1 = figure('Name', 'Tri-Matrix Accuracy Comparison (A1, A2, A3)', 'Color', 'w', 'Position', [50, 50, 1100, 900]);
t1 = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for m_idx = 1:num_matrices
    err_mat_F = err_F_mats{m_idx};
    err_mat_2 = err_2_mats{m_idx};
    tsvd_err_F = tsvd_err_F_all(m_idx, :);
    tsvd_err_2 = tsvd_err_2_all(m_idx, :);
    
    % ================= (1) 相对 Frobenius 范数误差 =================
    ax1 = nexttile;
    semilogy(ax1, k_list, tsvd_err_F, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold(ax1, 'on');
    for i = 1:num_algos
        semilogy(ax1, k_list, err_mat_F(i, :), line_styles{i}, ...
            'Color', colors(i,:), 'LineWidth', line_widths(i), 'MarkerSize', 7, ...
            'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w', ...
            'DisplayName', algorithms{i});
    end
    xlabel(ax1, 'Rank / Sketch Size (k)'); ylabel(ax1, 'Rel Fro Error');
    title(ax1, sprintf('%s: Rel Fro Error', matrix_names{m_idx}), 'FontWeight', 'bold', 'FontSize', 13);
    xticks(ax1, k_list); xlim(ax1, [min(k_list)-5, max(k_list)+5]);
    set(ax1, 'Box', 'off', 'Color', 'none', 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
             'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', 'FontName', 'Helvetica', 'FontSize', 11);
    grid(ax1, 'on');
    if m_idx == 1
        lgd1 = legend(ax1, 'Location', 'northeastout');
        %legend(lgd1, 'boxoff');
    end
    
    % 插入局部放大子图 (A1 & A2) - 放置在右上角
    if m_idx == 1 || m_idx == 2
        drawnow; pos1 = ax1.Position; 
        ax_inset1 = axes(fig1, 'Position', [pos1(1)+pos1(3)*0.55, pos1(2)+pos1(4)*0.55, pos1(3)*0.4, pos1(4)*0.38]);
        semilogy(ax_inset1, k_list, tsvd_err_F, 'k--', 'LineWidth', 1.5); hold(ax_inset1, 'on');
        for i = 1:num_algos
            semilogy(ax_inset1, k_list, err_mat_F(i, :), line_styles{i}, 'Color', colors(i,:), ...
                'LineWidth', line_widths(i), 'MarkerSize', 5, 'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w');
        end
        xlim(ax_inset1, [60, 100]); % 截取 60-100 区间
        set(ax_inset1, 'Box', 'on', 'Color', 'w', 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
             'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', 'FontSize', 8);
        grid(ax_inset1, 'on');
    end
    
    % ================= (2) 相对 2-范数误差 =================
    ax2 = nexttile;
    semilogy(ax2, k_list, tsvd_err_2, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold(ax2, 'on');
    for i = 1:num_algos
        semilogy(ax2, k_list, err_mat_2(i, :), line_styles{i}, ...
            'Color', colors(i,:), 'LineWidth', line_widths(i), 'MarkerSize', 7, ...
            'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w', ...
            'DisplayName', algorithms{i});
    end
    xlabel(ax2, 'Rank / Sketch Size (k)'); ylabel(ax2, 'Rel 2-Norm Error');
    title(ax2, sprintf('%s: Rel 2-Norm Error', matrix_names{m_idx}), 'FontWeight', 'bold', 'FontSize', 13);
    xticks(ax2, k_list); xlim(ax2, [min(k_list)-5, max(k_list)+5]);
    set(ax2, 'Box', 'off', 'Color', 'none', 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
             'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', 'FontName', 'Helvetica', 'FontSize', 11);
    grid(ax2, 'on');
    if m_idx == 1
        lgd2 = legend(ax2, 'Location', 'northeastout');
        %legend(lgd2, 'boxoff');
    end
    
    % 插入局部放大子图 (A1 & A2) - 放置在右上角
    if m_idx == 1 || m_idx == 2
        drawnow; pos2 = ax2.Position; 
        ax_inset2 = axes(fig1, 'Position', [pos2(1)+pos2(3)*0.55, pos2(2)+pos2(4)*0.55, pos2(3)*0.4, pos2(4)*0.38]);
        semilogy(ax_inset2, k_list, tsvd_err_2, 'k--', 'LineWidth', 1.5); hold(ax_inset2, 'on');
        for i = 1:num_algos
            semilogy(ax_inset2, k_list, err_mat_2(i, :), line_styles{i}, 'Color', colors(i,:), ...
                'LineWidth', line_widths(i), 'MarkerSize', 5, 'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w');
        end
        xlim(ax_inset2, [60, 100]); % 截取 60-100 区间
        set(ax_inset2, 'Box', 'on', 'Color', 'w', 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
             'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', 'FontSize', 8);
        grid(ax_inset2, 'on');
    end
end
% %% 4. 图窗 1：三矩阵算法近似误差对比大图 (3x2 紧密结构)
% fprintf('正在绘制图窗 1：三矩阵算法误差对比图 (3x2 结构)...\n');
% 
% % 预定义线型、线宽与标记（匹配高级排版要求）
% line_styles = {':o', '--v', '-s', '-d', '-^'};
% line_widths = [1.5, 1.5, 1.5, 1.5, 2.0];
% colors = [
%     0.00, 0.45, 0.70; % 1. Classic rSVD
%     0.90, 0.35, 0.40; % 2. GN-c     
%     0.55, 0.90, 0.55; % 3. PS-GN-c  
%     0.50, 0.95, 0.95; % 4. SS-GN-c  
%     0.45, 0.45, 0.85; % 5. TPS-GN-c 
% ];
% 
% fig1 = figure('Name', 'Tri-Matrix Accuracy Comparison (A1, A2, A3)', 'Color', 'w', 'Position', [50, 50, 1100, 900]);
% t1 = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% 
% for m_idx = 1:num_matrices
%     err_mat_F = err_F_mats{m_idx};
%     err_mat_2 = err_2_mats{m_idx};
%     tsvd_err_F = tsvd_err_F_all(m_idx, :);
%     tsvd_err_2 = tsvd_err_2_all(m_idx, :);
%     
%     % (1) 相对 Frobenius 范数误差
%     nexttile;
%     semilogy(k_list, tsvd_err_F, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
%     for i = 1:num_algos
%         semilogy(k_list, err_mat_F(i, :), line_styles{i}, ...
%             'Color', colors(i,:), 'LineWidth', line_widths(i), 'MarkerSize', 7, ...
%             'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w', ...
%             'DisplayName', algorithms{i});
%     end
%     xlabel('Rank / Sketch Size (k)'); ylabel('Rel Fro Error');
%     title(sprintf('%s: Rel Fro Error', matrix_names{m_idx}), 'FontWeight', 'bold', 'FontSize', 13);
%     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
%     
%     % 高级排版格式应用
%     set(gca, 'Box', 'off', 'Color', 'none', ...
%              'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
%              'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', ...
%              'FontName', 'Helvetica', 'FontSize', 11);
%     grid on;
%     if m_idx == 1
%         legend('Location', 'northeastout');
%         legend('boxoff');
%     end
%     
%     % (2) 相对 2-范数误差
%     nexttile;
%     semilogy(k_list, tsvd_err_2, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
%     for i = 1:num_algos
%         semilogy(k_list, err_mat_2(i, :), line_styles{i}, ...
%             'Color', colors(i,:), 'LineWidth', line_widths(i), 'MarkerSize', 7, ...
%             'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w', ...
%             'DisplayName', algorithms{i});
%     end
%     xlabel('Rank / Sketch Size (k)'); ylabel('Rel 2-Norm Error');
%     title(sprintf('%s: Rel 2-Norm Error', matrix_names{m_idx}), 'FontWeight', 'bold', 'FontSize', 13);
%     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
%     
%     % 高级排版格式应用
%     set(gca, 'Box', 'off', 'Color', 'none', ...
%              'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
%              'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', ...
%              'FontName', 'Helvetica', 'FontSize', 11);
%     grid on;
%     if m_idx == 1
%         legend('Location', 'northeastout');
%         legend('boxoff');
%     end
% end
% 
%% 5. 图窗 2：三矩阵算法计算时间效率对比大图 (1x3 结构)
fprintf('正在绘制图窗 2：三矩阵计算效率对比图 (1x3 结构)...\n');

fig2 = figure('Name', 'Tri-Matrix Time Efficiency Comparison (A1, A2, A3)', 'Color', 'w', 'Position', [100, 100, 1400, 420]);
t2 = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for m_idx = 1:num_matrices
    t_mat = t_mats{m_idx};
    
    nexttile;
    for i = 1:num_algos
        plot(k_list, t_mat(i, :), line_styles{i}, ...
            'Color', colors(i,:), 'LineWidth', line_widths(i), 'MarkerSize', 7, ...
            'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', 'w', ...
            'DisplayName', algorithms{i}); hold on;
    end
    xlabel('Rank / Sketch Size (k)'); ylabel('Time (s)');
    title(sprintf('%s: Execution Time', matrix_names{m_idx}), 'FontWeight', 'bold', 'FontSize', 13);
    xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
    
    % 高级排版格式应用
    set(gca, 'Box', 'off', 'Color', 'none', ...
             'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], ...
             'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, 'GridLineStyle', ':', ...
             'FontName', 'Helvetica', 'FontSize', 11);
    grid on;
    if m_idx == 1
        legend('Location', 'northwest');
        legend('boxoff');
    end
end

fprintf('评估完成！所有图窗已生成。\n');

%% ==================== 辅助函数与算法实现 ====================
%% ==================== 辅助与核心算法函数 ====================
% 自动从嵌套的 struct 中深层提取数值矩阵
function [M, name] = extract_matrix_from_struct(data)
    M = []; name = '';
    if isnumeric(data)
        M = data;
        name = 'RawData';
        return;
    end
    if isstruct(data)
        flds = fieldnames(data);
        for i = 1:length(flds)
            val = data.(flds{i});
            if isnumeric(val)
                M = val;
                name = flds{i};
                return;
            elseif isstruct(val)
                [M, sub_name] = extract_matrix_from_struct(val);
                if ~isempty(M)
                    name = [flds{i}, '.', sub_name];
                    return;
                end
            end
        end
    end
end

% 矩阵生成函数
function [A1, A2, A3] = generate_test_matrices1(m, n, density)
    if nargin < 1, m = 300000; end
    if nargin < 2, n = 300; end
    if nargin < 3, density = 0.025; end
    
    A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
    
    for j = 1:n
        xj = sprand(m, 1, density);
        yj = sprand(n, 1, density);
        
        if j <= 20
            c1 = 10000 / (j^2);  % A1: 快速（陡峭）衰减
            c2 = 1000 / j;        % A2: 中速衰减
            c3 = 100 / (j^0.5);    % A3: 慢速（平缓）衰减
        else
            c1 = 1 / (j^2);      % A1 尾部二次方高速衰减
            c2 = 1 / j;          % A2 尾部代数衰减
            c3 = 1 / (j^0.5);    % A3 尾部慢速衰减
        end
        
        A1 = A1 + c1 * (xj * yj');
        A2 = A2 + c2 * (xj * yj');
        A3 = A3 + c3 * (xj * yj');
    end
end

% 1. 经典 Randomized SVD
function A_hat = algo_randomized_svd(A, k, p)
    if nargin < 3, p = 5; end
    [~, n] = size(A);
    l = k + p;
    Omega = randn(n, l);
    Y = A * Omega;
    [Q, ~] = qr(Y, 0);
    B = Q' * A;
    [U_tilde, S, V] = svd(B, 'econ');
    U = Q * U_tilde;
    A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
end

% 2. GN-c (Algorithm 3-2)
function A_hat = algo_gn_c(A, k)
    [~, n] = size(A);
    Omega = randn(n, k);
    Y1 = A * Omega;
    [Omega_r, ~] = qr(Y1, 0);
    Y2 = A' * Omega_r;
    [Omega_c, R_hat] = qr(Y2, 0);
    
    A_Om_c = A * Omega_c;
    W = Y2 / R_hat;
    A_hat = A_Om_c * W';
end

% 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
function A_hat = algo_ps_gn_c(A, k, t)
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(t, k);
        X = As * Omega;
        [Phi, ~] = qr(X, 0);
        Z = A' * Phi;
        [Psi, R_hat] = qr(Z, 0);
        
        W = Z / R_hat;
        A_hat = (A * Psi) * W';
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, k);
        X = As' * Omega;
        [Phi, ~] = qr(X, 0);
        Z = A * Phi;
        [Psi, R_hat] = qr(Z, 0);
        
        W = Z / R_hat;
        A_hat = W * (A' * Psi)';
    end
end

% 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
function A_hat = algo_ss_gn_c(A, k, t)
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(n, k);
        X = A * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As' * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = A' * Phi;
        W = Z / R_hat;
        A_hat = (As * Psi) * W';
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As_rows = A(row_idx, :);
        Omega = randn(m, k);
        X = A' * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As_rows * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = A * Phi;
        W = Z / R_hat;
        V = As_rows' * Psi;
        A_hat = W * V';
    end
end

% 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
function A_hat = algo_tps_gn_c(A, k, t)
    [m, n] = size(A);
    if m <= n
        t = min(t, n);
        col_idx = randperm(n, t);
        As = A(:, col_idx);
        Omega = randn(t, k);
        X = As * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As' * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = A' * Phi;
        W = Z / R_hat;
        A_hat = (As * Psi) * W';
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As_rows = A(row_idx, :);
        Omega = randn(t, k);
        X = As_rows' * Omega;
        [Phi, ~] = qr(X, 0);
        Y = As_rows * Phi;
        [Psi, R_hat] = qr(Y, 0);
        
        Z = A * Phi;
        W = Z / R_hat;
        V = As_rows' * Psi;
        A_hat = W * V';
    end
end

% 
% 
% 
% % %% Example 5.1 - 三矩阵 (A1, A2 & A3) 性能与时间效率对比测试
% % clear; clc; close all;
% % rng(42); % 固定随机种子保证结果可复现
% % 
% % % 1. 矩阵参数设置
% % m = 10000;      % 行数
% % n = 3000;       % 列数
% % target_k = 30;  % 单次测试目标截断秩
% % p = 5;          % Oversampling 参数 (l = k + p)
% % t_sub = 300;    % Subsampling 采样的列数/行数
% % density = 0.025;% 稀疏度
% % 
% % fprintf('==================================================\n');
% % fprintf('正在生成 %d x %d 稀疏测试矩阵 (A1, A2 & A3)...\n', m, n);
% % % 生成稀疏测试矩阵并转为满矩阵
% % [A1_sp, A2_sp, A3_sp] = generate_test_matrices1(m, n, density);
% % test_matrices = {full(A1_sp), full(A2_sp), full(A3_sp)};
% % matrix_names = {'Matrix A1 (Fast Decay)', 'Matrix A2 (Medium Decay)', 'Matrix A3 (Slow Decay)'};
% % num_matrices = length(test_matrices);
% % 
% % algorithms = { ...
% %     'Randomized SVD (rSVD)', ...
% %     'GN-c (Alg 3-2)', ...
% %     'Primary-Subsampled One-Pass GN-c (PS-GN-c)', ...
% %     'Secondary-Subsampled One-Pass GN-c (SS-GN-c)', ...
% %     'Two-Pass Subsampling GN-c (TPS-GN-c)'};
% % num_algos = length(algorithms);
% % 
% % %% 2. 单次运行 (k = 30) 性能评估与控制台表格输出
% % for m_idx = 1:num_matrices
% %     A = test_matrices{m_idx};
% %     norm_A_F = norm(A, 'fro');
% %     norm_A_2 = norm(A, 2);
% %     s_single = svd(A);
% %     
% %     times = zeros(num_algos, 1);
% %     errors_F = zeros(num_algos, 1);
% %     errors_2 = zeros(num_algos, 1);
% %     
% %     % --- 运行 5 种算法 ---
% %     tic; A_hat = algo_randomized_svd(A, target_k, p); times(1) = toc;
% %     errors_F(1) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(1) = norm(A - A_hat, 2) / norm_A_2;
% %     
% %     tic; A_hat = algo_gn_c(A, target_k); times(2) = toc;
% %     errors_F(2) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(2) = norm(A - A_hat, 2) / norm_A_2;
% %     
% %     tic; A_hat = algo_ps_gn_c(A, target_k, t_sub); times(3) = toc;
% %     errors_F(3) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(3) = norm(A - A_hat, 2) / norm_A_2;
% %     
% %     tic; A_hat = algo_ss_gn_c(A, target_k, t_sub); times(4) = toc;
% %     errors_F(4) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(4) = norm(A - A_hat, 2) / norm_A_2;
% %     
% %     tic; A_hat = algo_tps_gn_c(A, target_k, t_sub); times(5) = toc;
% %     errors_F(5) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(5) = norm(A - A_hat, 2) / norm_A_2;
% %     
% %     tsvd_F = norm(s_single(target_k+1:end), 2) / norm_A_F;
% %     tsvd_2 = s_single(target_k+1) / norm_A_2;
% %     
% %     T = table(algorithms', times, errors_F, errors_2, ...
% %         'VariableNames', {'Algorithm', 'Time_Sec', 'Rel_Fro_Error', 'Rel_2Norm_Error'});
% %     fprintf('\n=== 性能对比结果: %s (k = %d) ===\n', matrix_names{m_idx}, target_k);
% %     disp(T);
% %     fprintf('Optimal TSVD Baseline: Rel Fro Error = %g | Rel 2-Norm Error = %g\n', tsvd_F, tsvd_2);
% % end
% % 
% % %% 3. 多秩 (Rank k) 循环计算
% % fprintf('\n==================================================\n');
% % fprintf('正在进行多秩 (Rank k) 评估计算...\n');
% % max_k = min([floor(min(m, n) * 0.8), 200]);
% % k_list = 40:20:max_k; 
% % num_k = length(k_list);
% % 
% % % 存储 3 个矩阵的计算结果
% % t_mats = cell(num_matrices, 1);
% % err_F_mats = cell(num_matrices, 1);
% % err_2_mats = cell(num_matrices, 1);
% % tsvd_err_F_all = zeros(num_matrices, num_k);
% % tsvd_err_2_all = zeros(num_matrices, num_k);
% % 
% % for m_idx = 1:num_matrices
% %     A = test_matrices{m_idx};
% %     norm_A_F = norm(A, 'fro');
% %     norm_A_2 = norm(A, 2);
% %     
% %     fprintf('计算精确奇异值分解以作 TSVD 基线 (%s)...\n', matrix_names{m_idx});
% %     s = svd(A);
% %     
% %     t_mat = zeros(num_algos, num_k);
% %     err_mat_F = zeros(num_algos, num_k);
% %     err_mat_2 = zeros(num_algos, num_k);
% %     
% %     for idx = 1:num_k
% %         kk = k_list(idx);
% %         t_param = min(max(m, n), 4 * kk);
% %         
% %         % TSVD 下界
% %         tsvd_err_F_all(m_idx, idx) = norm(s(kk+1:end), 2) / norm_A_F;
% %         tsvd_err_2_all(m_idx, idx) = s(kk+1) / norm_A_2;
% %         
% %         % 1) rSVD
% %         tic; A_hat = algo_randomized_svd(A, kk, p);
% %         t_mat(1, idx) = toc;
% %         err_mat_F(1, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% %         err_mat_2(1, idx) = norm(A - A_hat, 2) / norm_A_2;
% %         
% %         % 2) GN-c
% %         tic; A_hat = algo_gn_c(A, kk);
% %         t_mat(2, idx) = toc;
% %         err_mat_F(2, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% %         err_mat_2(2, idx) = norm(A - A_hat, 2) / norm_A_2;
% %         
% %         % 3) PS-GN-c
% %         tic; A_hat = algo_ps_gn_c(A, kk, t_param);
% %         t_mat(3, idx) = toc;
% %         err_mat_F(3, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% %         err_mat_2(3, idx) = norm(A - A_hat, 2) / norm_A_2;
% %         
% %         % 4) SS-GN-c
% %         tic; A_hat = algo_ss_gn_c(A, kk, t_param);
% %         t_mat(4, idx) = toc;
% %         err_mat_F(4, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% %         err_mat_2(4, idx) = norm(A - A_hat, 2) / norm_A_2;
% %         
% %         % 5) TPS-GN-c
% %         tic; A_hat = algo_tps_gn_c(A, kk, t_param);
% %         t_mat(5, idx) = toc;
% %         err_mat_F(5, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% %         err_mat_2(5, idx) = norm(A - A_hat, 2) / norm_A_2;
% %     end
% %     
% %     t_mats{m_idx} = t_mat;
% %     err_F_mats{m_idx} = err_mat_F;
% %     err_2_mats{m_idx} = err_mat_2;
% % end
% % 
% % %% 4. 图窗 1：三矩阵算法近似误差对比大图 (3x2 紧密结构)
% % fprintf('正在绘制图窗 1：三矩阵算法误差对比图 (3x2 结构)...\n');
% % markers = {'-o', '-*', '-d', '-h', '-<'};
% % colors = [
% %     0.00, 0.45, 0.70; % Classic rSVD
% %     0.90, 0.35, 0.40;  % 2. GN-c     
% %     0.55, 0.90, 0.55;  % 3. PS-GN-c  
% %     0.50, 0.95, 0.95;  % 4. SS-GN-c  
% %     0.45, 0.45, 0.85;   % 5. TPS-GN-c 
% % ];
% % line_widths  = [1.5, 1.6, 1.6, 1.6, 1.6];
% % marker_sizes = [6.5, 6.5, 6.5, 6.5, 7.5];
% % %set(h_lines, 'MarkerFaceColor', 'w');
% % figure('Name', 'Tri-Matrix Accuracy Comparison (A1, A2, A3)', 'Color', [1 1 1], 'Position', [50, 50, 1100, 900]);
% % t1 = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% % 
% % for m_idx = 1:num_matrices
% %     err_mat_F = err_F_mats{m_idx};
% %     err_mat_2 = err_2_mats{m_idx};
% %     tsvd_err_F = tsvd_err_F_all(m_idx, :);
% %     tsvd_err_2 = tsvd_err_2_all(m_idx, :);
% %     
% %     % (1) 相对 Frobenius 范数误差
% %     nexttile;
% %     semilogy(k_list, tsvd_err_F, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
% %     for i = 1:num_algos
% %         semilogy(k_list, err_mat_F(i, :), markers{i}, 'Color', colors(i,:), ...
% %             'LineWidth', 1.5, 'DisplayName', algorithms{i});
% %     end
% %     grid on;
% %     xlabel('Rank / Sketch Size (k)', 'FontSize', 9);
% %     ylabel('Rel Fro Error', 'FontSize', 9);
% %     title(sprintf('%s: Rel Fro Error', matrix_names{m_idx}), 'FontSize', 10, 'FontWeight', 'bold');
% %     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
% %     if m_idx == 1, legend('Location', 'northeast', 'FontSize', 7.5); end
% %     
% %     % (2) 相对 2-范数误差
% %     nexttile;
% %     semilogy(k_list, tsvd_err_2, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
% %     for i = 1:num_algos
% %         semilogy(k_list, err_mat_2(i, :), markers{i}, 'Color', colors(i,:), ...
% %             'LineWidth', 1.5, 'DisplayName', algorithms{i});
% %     end
% %     grid on;
% %     xlabel('Rank / Sketch Size (k)', 'FontSize', 9);
% %     ylabel('Rel 2-Norm Error', 'FontSize', 9);
% %     title(sprintf('%s: Rel 2-Norm Error', matrix_names{m_idx}), 'FontSize', 10, 'FontWeight', 'bold');
% %     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
% %     if m_idx == 1, legend('Location', 'northeast', 'FontSize', 7.5); end
% % end
% % 
% % %% 5. 图窗 2：三矩阵算法计算时间效率对比大图 (1x3 结构)
% % fprintf('正在绘制图窗 2：三矩阵计算效率对比图 (1x3 结构)...\n');
% % figure('Name', 'Tri-Matrix Time Efficiency Comparison (A1, A2, A3)', 'Color', [1 1 1], 'Position', [100, 100, 1400, 420]);
% % t2 = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
% % 
% % for m_idx = 1:num_matrices
% %     t_mat = t_mats{m_idx};
% %     
% %     nexttile;
% %     for i = 1:num_algos
% %         plot(k_list, t_mat(i, :), markers{i}, 'Color', colors(i,:), ...
% %             'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% %     end
% %     grid on;
% %     xlabel('Rank / Sketch Size (k)', 'FontSize', 9);
% %     ylabel('Time (s)', 'FontSize', 9);
% %     title(sprintf('%s: Execution Time', matrix_names{m_idx}), 'FontSize', 10, 'FontWeight', 'bold');
% %     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
% %     if m_idx == 1, legend('Location', 'northwest', 'FontSize', 8); end
% % end
% % 
% % fprintf('评估完成！所有图窗已生成。\n');
% % 
% % %% ==================== 辅助函数与算法实现 ====================
% % % 矩阵生成函数
% % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% %     if nargin < 1, m = 300000; end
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
% %             c1 = 10000 / (j^2);  % A1: 快速（陡峭）衰减
% %             c2 = 1000 / j;        % A2: 中速衰减
% %             c3 = 100 / (j^0.5);    % A3: 慢速（平缓）衰减
% %         else
% %             c1 = 1 / (j^2);      % A1 尾部二次方高速衰减
% %             c2 = 1 / j;          % A2 尾部代数衰减
% %             c3 = 1 / (j^0.5);    % A3 尾部慢速衰减
% %         end
% %         
% %         A1 = A1 + c1 * (xj * yj');
% %         A2 = A2 + c2 * (xj * yj');
% %         A3 = A3 + c3 * (xj * yj');
% %     end
% % end
% % 
% % % 1. 经典 Randomized SVD
% % function A_hat = algo_randomized_svd(A, k, p)
% %     if nargin < 3, p = 5; end
% %     [~, n] = size(A);
% %     l = k + p;
% %     Omega = randn(n, l);
% %     Y = A * Omega;
% %     [Q, ~] = qr(Y, 0);
% %     B = Q' * A;
% %     [U_tilde, S, V] = svd(B, 'econ');
% %     U = Q * U_tilde;
% %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % end
% % 
% % % 2. GN-c (Algorithm 3-2)
% % function A_hat = algo_gn_c(A, k)
% %     [~, n] = size(A);
% %     Omega = randn(n, k);
% %     Y1 = A * Omega;
% %     [Omega_r, ~] = qr(Y1, 0);
% %     Y2 = A' * Omega_r;
% %     [Omega_c, R_hat] = qr(Y2, 0);
% %     
% %     A_Om_c = A * Omega_c;
% %     W = Y2 / R_hat;
% %     A_hat = A_Om_c * W';
% % end
% % 
% % % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % function A_hat = algo_ps_gn_c(A, k, t)
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, k);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A' * Phi;
% %         [Psi, R_hat] = qr(Z, 0);
% %         
% %         W = Z / R_hat;
% %         A_hat = (A * Psi) * W';
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, k);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R_hat] = qr(Z, 0);
% %         
% %         W = Z / R_hat;
% %         A_hat = W * (A' * Psi)';
% %     end
% % end
% % 
% % % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % function A_hat = algo_ss_gn_c(A, k, t)
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(n, k);
% %         X = A * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A' * Phi;
% %         W = Z / R_hat;
% %         A_hat = (As * Psi) * W';
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As_rows = A(row_idx, :);
% %         Omega = randn(m, k);
% %         X = A' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As_rows * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W = Z / R_hat;
% %         V = As_rows' * Psi;
% %         A_hat = W * V';
% %     end
% % end
% % 
% % % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % function A_hat = algo_tps_gn_c(A, k, t)
% %     [m, n] = size(A);
% %     if m <= n
% %         t = min(t, n);
% %         col_idx = randperm(n, t);
% %         As = A(:, col_idx);
% %         Omega = randn(t, k);
% %         X = As * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As' * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A' * Phi;
% %         W = Z / R_hat;
% %         A_hat = (As * Psi) * W';
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As_rows = A(row_idx, :);
% %         Omega = randn(t, k);
% %         X = As_rows' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As_rows * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         
% %         Z = A * Phi;
% %         W = Z / R_hat;
% %         V = As_rows' * Psi;
% %         A_hat = W * V';
% %     end
% % end
% % 
% % 
% % 
% % 
% % 
% % 
% % % %% Example 5.1 - 双矩阵 (A1 & A2) 性能对比测试 (2x3 紧密网格大图)
% % % clear; clc; close all;
% % % rng(42); % 固定随机种子保证结果可复现
% % % 
% % % % 1. 矩阵参数设置
% % % m = 10000;      % 行数
% % % n = 3000;       % 列数
% % % target_k = 30;  % 单次测试目标截断秩
% % % p = 5;          % Oversampling 参数 (l = k + p)
% % % t_sub = 300;    % Subsampling 采样的列数/行数
% % % density = 0.025;% 稀疏度
% % % 
% % % fprintf('==================================================\n');
% % % fprintf('正在生成 %d x %d 稀疏测试矩阵 (A1 & A2)...\n', m, n);
% % % 
% % % % 生成稀疏测试矩阵并转为满矩阵
% % % [A1_sp, A2_sp, ~] = generate_test_matrices1(m, n, density);
% % % test_matrices = {full(A1_sp), full(A2_sp)};
% % % matrix_names = {'Matrix A1 (Fast Decay)', 'Matrix A2 (Medium Decay)'};
% % % num_matrices = length(test_matrices);
% % % 
% % % algorithms = { ...
% % %     'Randomized SVD (rSVD)', ...
% % %     'GN-c (Alg 3-2)', ...
% % %     'Primary-Subsampled One-Pass GN-c (PS-GN-c)', ...
% % %     'Secondary-Subsampled One-Pass GN-c (SS-GN-c)', ...
% % %     'Two-Pass Subsampling GN-c (TPS-GN-c)'};
% % % num_algos = length(algorithms);
% % % 
% % % %% 2. 单次运行 (k = 30) 性能评估与控制台表格输出
% % % for m_idx = 1:num_matrices
% % %     A = test_matrices{m_idx};
% % %     norm_A_F = norm(A, 'fro');
% % %     norm_A_2 = norm(A, 2);
% % %     s_single = svd(A);
% % %     
% % %     times = zeros(num_algos, 1);
% % %     errors_F = zeros(num_algos, 1);
% % %     errors_2 = zeros(num_algos, 1);
% % %     
% % %     % --- 运行 5 种算法 ---
% % %     tic; A_hat = algo_randomized_svd(A, target_k, p); times(1) = toc;
% % %     errors_F(1) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(1) = norm(A - A_hat, 2) / norm_A_2;
% % %     
% % %     tic; A_hat = algo_gn_c(A, target_k); times(2) = toc;
% % %     errors_F(2) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(2) = norm(A - A_hat, 2) / norm_A_2;
% % %     
% % %     tic; A_hat = algo_ps_gn_c(A, target_k, t_sub); times(3) = toc;
% % %     errors_F(3) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(3) = norm(A - A_hat, 2) / norm_A_2;
% % %     
% % %     tic; A_hat = algo_ss_gn_c(A, target_k, t_sub); times(4) = toc;
% % %     errors_F(4) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(4) = norm(A - A_hat, 2) / norm_A_2;
% % %     
% % %     tic; A_hat = algo_tps_gn_c(A, target_k, t_sub); times(5) = toc;
% % %     errors_F(5) = norm(A - A_hat, 'fro') / norm_A_F; errors_2(5) = norm(A - A_hat, 2) / norm_A_2;
% % %     
% % %     tsvd_F = norm(s_single(target_k+1:end), 2) / norm_A_F;
% % %     tsvd_2 = s_single(target_k+1) / norm_A_2;
% % %     
% % %     T = table(algorithms', times, errors_F, errors_2, ...
% % %         'VariableNames', {'Algorithm', 'Time_Sec', 'Rel_Fro_Error', 'Rel_2Norm_Error'});
% % %     fprintf('\n=== 性能对比结果: %s (k = %d) ===\n', matrix_names{m_idx}, target_k);
% % %     disp(T);
% % %     fprintf('Optimal TSVD Baseline: Rel Fro Error = %g | Rel 2-Norm Error = %g\n', tsvd_F, tsvd_2);
% % % end
% % % 
% % % %% 3. 多秩 (Rank k) 循环计算
% % % fprintf('\n==================================================\n');
% % % fprintf('正在进行多秩 (Rank k) 评估计算...\n');
% % % 
% % % max_k = min([floor(min(m, n) * 0.8), 200]);
% % % k_list = 40:20:max_k; 
% % % num_k = length(k_list);
% % % 
% % % % 存储两个矩阵的计算结果
% % % t_mats = cell(num_matrices, 1);
% % % err_F_mats = cell(num_matrices, 1);
% % % err_2_mats = cell(num_matrices, 1);
% % % tsvd_err_F_all = zeros(num_matrices, num_k);
% % % tsvd_err_2_all = zeros(num_matrices, num_k);
% % % 
% % % for m_idx = 1:num_matrices
% % %     A = test_matrices{m_idx};
% % %     norm_A_F = norm(A, 'fro');
% % %     norm_A_2 = norm(A, 2);
% % %     
% % %     fprintf('计算精确奇异值分解以作 TSVD 基线 (%s)...\n', matrix_names{m_idx});
% % %     s = svd(A);
% % %     
% % %     t_mat = zeros(num_algos, num_k);
% % %     err_mat_F = zeros(num_algos, num_k);
% % %     err_mat_2 = zeros(num_algos, num_k);
% % %     
% % %     for idx = 1:num_k
% % %         kk = k_list(idx);
% % %         t_param = min(max(m, n), 4 * kk);
% % %         
% % %         % TSVD 下界
% % %         tsvd_err_F_all(m_idx, idx) = norm(s(kk+1:end), 2) / norm_A_F;
% % %         tsvd_err_2_all(m_idx, idx) = s(kk+1) / norm_A_2;
% % %         
% % %         % 1) rSVD
% % %         tic; A_hat = algo_randomized_svd(A, kk, p);
% % %         t_mat(1, idx) = toc;
% % %         err_mat_F(1, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % %         err_mat_2(1, idx) = norm(A - A_hat, 2) / norm_A_2;
% % %         
% % %         % 2) GN-c
% % %         tic; A_hat = algo_gn_c(A, kk);
% % %         t_mat(2, idx) = toc;
% % %         err_mat_F(2, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % %         err_mat_2(2, idx) = norm(A - A_hat, 2) / norm_A_2;
% % %         
% % %         % 3) PS-GN-c
% % %         tic; A_hat = algo_ps_gn_c(A, kk, t_param);
% % %         t_mat(3, idx) = toc;
% % %         err_mat_F(3, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % %         err_mat_2(3, idx) = norm(A - A_hat, 2) / norm_A_2;
% % %         
% % %         % 4) SS-GN-c
% % %         tic; A_hat = algo_ss_gn_c(A, kk, t_param);
% % %         t_mat(4, idx) = toc;
% % %         err_mat_F(4, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % %         err_mat_2(4, idx) = norm(A - A_hat, 2) / norm_A_2;
% % %         
% % %         % 5) TPS-GN-c
% % %         tic; A_hat = algo_tps_gn_c(A, kk, t_param);
% % %         t_mat(5, idx) = toc;
% % %         err_mat_F(5, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % %         err_mat_2(5, idx) = norm(A - A_hat, 2) / norm_A_2;
% % %     end
% % %     
% % %     t_mats{m_idx} = t_mat;
% % %     err_F_mats{m_idx} = err_mat_F;
% % %     err_2_mats{m_idx} = err_mat_2;
% % % end
% % % 
% % % %% 4. 融合绘图：2x3 紧密结构画布
% % % fprintf('正在绘制 2x3 紧密排布综合对比图...\n');
% % % 
% % % markers = {'-o', '-*', '-p', '-h', '-<'};
% % % colors = [
% % %     0.00, 0.45, 0.74; % Classic rSVD
% % %     0.85, 0.33, 0.10; % GN-c
% % %     0.63, 0.08, 0.18; % PS-GN-c
% % %     0.25, 0.25, 0.25; % SS-GN-c
% % %     0.75, 0.00, 0.75  % TPS-GN-c
% % % ];
% % % 
% % % figure('Name', 'Dual-Matrix Algorithm Comparison (A1 & A2)', 'Color', [1 1 1], 'Position', [50, 50, 1500, 800]);
% % % 
% % % % 使用 tiledlayout 消除子图间多余间隙
% % % t = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
% % % 
% % % for m_idx = 1:num_matrices
% % %     t_mat = t_mats{m_idx};
% % %     err_mat_F = err_F_mats{m_idx};
% % %     err_mat_2 = err_2_mats{m_idx};
% % %     tsvd_err_F = tsvd_err_F_all(m_idx, :);
% % %     tsvd_err_2 = tsvd_err_2_all(m_idx, :);
% % %     
% % %     % (1) 计算耗时
% % %     nexttile;
% % %     for i = 1:num_algos
% % %         plot(k_list, t_mat(i, :), markers{i}, 'Color', colors(i,:), ...
% % %             'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % %     end
% % %     grid on;
% % %     xlabel('Rank / Sketch Size (k)', 'FontSize', 9);
% % %     ylabel('Time (s)', 'FontSize', 9);
% % %     title(sprintf('%s: Time', matrix_names{m_idx}), 'FontSize', 10, 'FontWeight', 'bold');
% % %     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
% % %     if m_idx == 1, legend('Location', 'northwest', 'FontSize', 7.5); end
% % % 
% % %     % (2) 相对 Frobenius 范数误差
% % %     nexttile;
% % %     semilogy(k_list, tsvd_err_F, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
% % %     for i = 1:num_algos
% % %         semilogy(k_list, err_mat_F(i, :), markers{i}, 'Color', colors(i,:), ...
% % %             'LineWidth', 1.5, 'DisplayName', algorithms{i});
% % %     end
% % %     grid on;
% % %     xlabel('Rank / Sketch Size (k)', 'FontSize', 9);
% % %     ylabel('Rel Fro Error', 'FontSize', 9);
% % %     title(sprintf('%s: Rel Fro Error', matrix_names{m_idx}), 'FontSize', 10, 'FontWeight', 'bold');
% % %     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
% % %     if m_idx == 1, legend('Location', 'northeast', 'FontSize', 7.5); end
% % % 
% % %     % (3) 相对 2-范数误差
% % %     nexttile;
% % %     semilogy(k_list, tsvd_err_2, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
% % %     for i = 1:num_algos
% % %         semilogy(k_list, err_mat_2(i, :), markers{i}, 'Color', colors(i,:), ...
% % %             'LineWidth', 1.5, 'DisplayName', algorithms{i});
% % %     end
% % %     grid on;
% % %     xlabel('Rank / Sketch Size (k)', 'FontSize', 9);
% % %     ylabel('Rel 2-Norm Error', 'FontSize', 9);
% % %     title(sprintf('%s: Rel 2-Norm Error', matrix_names{m_idx}), 'FontSize', 10, 'FontWeight', 'bold');
% % %     xticks(k_list); xlim([min(k_list)-5, max(k_list)+5]);
% % %     if m_idx == 1, legend('Location', 'northeast', 'FontSize', 7.5); end
% % % end
% % % 
% % % fprintf('评估完成！\n');
% % % 
% % % %% ==================== 辅助函数与算法实现 ====================
% % % 
% % % % 矩阵生成函数
% % % function [A1, A2, A3] = generate_test_matrices1(m, n, density)
% % %     if nargin < 1, m = 300000; end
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
% % %             c1 = 10000 / (j^2);  % A1: 快速（陡峭）衰减
% % %             c2 = 1000 / j;        % A2: 中速衰减
% % %             c3 = 100 / (j^0.5);    % A3: 慢速（平缓）衰减
% % %         else
% % %             c1 = 1 / (j^2);      % A1 尾部二次方高速衰减
% % %             c2 = 1 / j;          % A2 尾部代数衰减
% % %             c3 = 1 / (j^0.5);    % A3 尾部慢速衰减
% % %         end
% % %         
% % %         A1 = A1 + c1 * (xj * yj');
% % %         A2 = A2 + c2 * (xj * yj');
% % %         A3 = A3 + c3 * (xj * yj');
% % %     end
% % % end
% % % 
% % % % 1. 经典 Randomized SVD
% % % function A_hat = algo_randomized_svd(A, k, p)
% % %     if nargin < 3, p = 5; end
% % %     [~, n] = size(A);
% % %     l = k + p;
% % %     Omega = randn(n, l);
% % %     Y = A * Omega;
% % %     [Q, ~] = qr(Y, 0);
% % %     B = Q' * A;
% % %     [U_tilde, S, V] = svd(B, 'econ');
% % %     U = Q * U_tilde;
% % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % end
% % % 
% % % % 2. GN-c (Algorithm 3-2)
% % % function A_hat = algo_gn_c(A, k)
% % %     [~, n] = size(A);
% % %     Omega = randn(n, k);
% % %     Y1 = A * Omega;
% % %     [Omega_r, ~] = qr(Y1, 0);
% % %     Y2 = A' * Omega_r;
% % %     [Omega_c, R_hat] = qr(Y2, 0);
% % %     
% % %     A_Om_c = A * Omega_c;
% % %     W = Y2 / R_hat;
% % %     A_hat = A_Om_c * W';
% % % end
% % % 
% % % % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % % function A_hat = algo_ps_gn_c(A, k, t)
% % %     [m, n] = size(A);
% % %     if m <= n
% % %         t = min(t, n);
% % %         col_idx = randperm(n, t);
% % %         As = A(:, col_idx);
% % %         Omega = randn(t, k);
% % %         X = As * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A' * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         
% % %         W = Z / R_hat;
% % %         A_hat = (A * Psi) * W';
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(t, k);
% % %         X = As' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         
% % %         W = Z / R_hat;
% % %         A_hat = W * (A' * Psi)';
% % %     end
% % % end
% % % 
% % % % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % % function A_hat = algo_ss_gn_c(A, k, t)
% % %     [m, n] = size(A);
% % %     if m <= n
% % %         t = min(t, n);
% % %         col_idx = randperm(n, t);
% % %         As = A(:, col_idx);
% % %         Omega = randn(n, k);
% % %         X = A * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As' * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A' * Phi;
% % %         W = Z / R_hat;
% % %         A_hat = (As * Psi) * W';
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As_rows = A(row_idx, :);
% % %         Omega = randn(m, k);
% % %         X = A' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As_rows * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A * Phi;
% % %         W = Z / R_hat;
% % %         V = As_rows' * Psi;
% % %         A_hat = W * V';
% % %     end
% % % end
% % % 
% % % % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % % function A_hat = algo_tps_gn_c(A, k, t)
% % %     [m, n] = size(A);
% % %     if m <= n
% % %         t = min(t, n);
% % %         col_idx = randperm(n, t);
% % %         As = A(:, col_idx);
% % %         Omega = randn(t, k);
% % %         X = As * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As' * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A' * Phi;
% % %         W = Z / R_hat;
% % %         A_hat = (As * Psi) * W';
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As_rows = A(row_idx, :);
% % %         Omega = randn(t, k);
% % %         X = As_rows' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As_rows * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         
% % %         Z = A * Phi;
% % %         W = Z / R_hat;
% % %         V = As_rows' * Psi;
% % %         A_hat = W * V';
% % %     end
% % % end
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % 
% % % % %% Example 5.1 - Figure 1 (精简版：5 种算法对比 + F范数 & 2范数双重误差评估 + TSVD 基线)
% % % % clear; clc; close all;
% % % % rng(42); % 固定随机种子保证结果可复现
% % % % 
% % % % m = 10000;      % 行数
% % % % n = 6000;      % 列数
% % % % target_k = 30; % 目标截断秩
% % % % p = 5;         % Oversampling 参数 (l = k + p)
% % % % t_sub = 300;   % Subsampling 采样的列数/行数
% % % % 
% % % % fprintf('==================================================\n');
% % % % fprintf('正在生成 %d x %d 稀疏低秩测试矩阵 (外积累加结构)...\n', m, n);
% % % % 
% % % % % 调用稀疏矩阵生成函数，取 A1 作为测试矩阵
% % % % density = 0.025;   % 稀疏度
% % % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % % A = full(A2);      % 转换为满矩阵供后续算法使用
% % % % 
% % % % norm_A_F = norm(A, 'fro'); % 基准 Frobenius 范数
% % % % norm_A_2 = norm(A, 2);     % 基准 2-范数 (谱范数)
% % % % fprintf('测试矩阵生成完成！\n  - Frobenius 范数 = %g\n  - 2-范数 = %g\n', norm_A_F, norm_A_2);
% % % % 
% % % % % 预先计算矩阵 A 的精确奇异值，用于 TSVD 理论误差下界评估
% % % % fprintf('正在计算精确奇异值 (用于 TSVD 基线对比)...\n');
% % % % s = svd(A);
% % % % fprintf('==================================================\n\n');
% % % % 
% % % % %% 2. 单次运行 5 种算法并记录运行时间与相对误差
% % % % algorithms = { ...
% % % %     'Randomized SVD (rSVD)', ...
% % % %     'GN-c (Alg 3-2)', ...
% % % %     'Primary-Subsampled One-Pass GN-c (PS-GN-c)', ...
% % % %     'Secondary-Subsampled One-Pass GN-c (SS-GN-c)', ...
% % % %     'Two-Pass Subsampling GN-c (TPS-GN-c)'};
% % % % 
% % % % num_algos = length(algorithms);
% % % % times = zeros(num_algos, 1);
% % % % errors_F = zeros(num_algos, 1);
% % % % errors_2 = zeros(num_algos, 1);
% % % % 
% % % % % --- 1) 经典 Randomized SVD ---
% % % % fprintf('正在运行: 1/5 Randomized SVD...\n');
% % % % tic;
% % % % A_rSVD = algo_randomized_svd(A, target_k, p);
% % % % times(1) = toc; 
% % % % errors_F(1) = norm(A - A_rSVD, 'fro') / norm_A_F;
% % % % errors_2(1) = norm(A - A_rSVD, 2) / norm_A_2;
% % % % 
% % % % % --- 2) GN-c (Algorithm 3-2) ---
% % % % fprintf('正在运行: 2/5 GN-c (Alg 3-2)...\n');
% % % % tic;
% % % % A_GNc = algo_gn_c(A, target_k);
% % % % times(2) = toc; 
% % % % errors_F(2) = norm(A - A_GNc, 'fro') / norm_A_F;
% % % % errors_2(2) = norm(A - A_GNc, 2) / norm_A_2;
% % % % 
% % % % % --- 3) Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % % fprintf('正在运行: 3/5 PS-GN-c (Alg 4-1)...\n');
% % % % tic;
% % % % A_PS_GNc = algo_ps_gn_c(A, target_k, t_sub);
% % % % times(3) = toc; 
% % % % errors_F(3) = norm(A - A_PS_GNc, 'fro') / norm_A_F;
% % % % errors_2(3) = norm(A - A_PS_GNc, 2) / norm_A_2;
% % % % 
% % % % % --- 4) Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % % fprintf('正在运行: 4/5 SS-GN-c (Alg 4-2)...\n');
% % % % tic;
% % % % A_SS_GNc = algo_ss_gn_c(A, target_k, t_sub);
% % % % times(4) = toc; 
% % % % errors_F(4) = norm(A - A_SS_GNc, 'fro') / norm_A_F;
% % % % errors_2(4) = norm(A - A_SS_GNc, 2) / norm_A_2;
% % % % 
% % % % % --- 5) Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % % fprintf('正在运行: 5/5 TPS-GN-c (Alg 4-3)...\n');
% % % % tic;
% % % % A_TPS_GNc = algo_tps_gn_c(A, target_k, t_sub);
% % % % times(5) = toc; 
% % % % errors_F(5) = norm(A - A_TPS_GNc, 'fro') / norm_A_F;
% % % % errors_2(5) = norm(A - A_TPS_GNc, 2) / norm_A_2;
% % % % 
% % % % %% 3. 控制台结果表格显示
% % % % % 计算单次 k = 30 下的 TSVD 最优误差基准
% % % % tsvd_F_single = norm(s(target_k+1:end), 2) / norm_A_F;
% % % % tsvd_2_single = s(target_k+1) / norm_A_2;
% % % % 
% % % % T = table(algorithms', times, errors_F, errors_2, ...
% % % %     'VariableNames', {'Algorithm', 'Time_Seconds', 'Rel_Frobenius_Error', 'Rel_2Norm_Error'});
% % % % disp('=== 5 种算法性能对比结果 (k = 30) ===');
% % % % disp(T);
% % % % fprintf('理论最优下界 (Optimal TSVD Baseline):\n  - Rel Frobenius Error: %g\n  - Rel 2-Norm Error:    %g\n\n', ...
% % % %     tsvd_F_single, tsvd_2_single);
% % % % 
% % % % %% 4. 绘图对比：不同 Rank k 下的计算性能趋势 (步长为 20)
% % % % fprintf('正在进行多秩 (Rank k) 评估与绘图...\n');
% % % % max_k = min([floor(min(m, n) * 0.8), 200]);
% % % % k_list = 40:20:max_k; % 横坐标间隔 20
% % % % num_k = length(k_list);
% % % % 
% % % % t_mat = zeros(num_algos, num_k);
% % % % err_mat_F = zeros(num_algos, num_k);
% % % % err_mat_2 = zeros(num_algos, num_k);
% % % % 
% % % % % 记录 TSVD 理论误差基准
% % % % tsvd_err_F = zeros(1, num_k);
% % % % tsvd_err_2 = zeros(1, num_k);
% % % % 
% % % % for idx = 1:num_k
% % % %     kk = k_list(idx);
% % % %     t_param = min(max(m, n), 4 * kk); % 采样参数 t
% % % %     
% % % %     % --- Compute Baselines (TSVD) ---
% % % %     tsvd_err_F(idx) = norm(s(kk+1:end), 2) / norm_A_F;
% % % %     tsvd_err_2(idx) = s(kk+1) / norm_A_2;
% % % %     
% % % %     % 1) rSVD
% % % %     tic; A_hat = algo_randomized_svd(A, kk, p);
% % % %     t_mat(1, idx) = toc; 
% % % %     err_mat_F(1, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % %     err_mat_2(1, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % %     
% % % %     % 2) GN-c
% % % %     tic; A_hat = algo_gn_c(A, kk);
% % % %     t_mat(2, idx) = toc; 
% % % %     err_mat_F(2, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % %     err_mat_2(2, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % %     
% % % %     % 3) PS-GN-c
% % % %     tic; A_hat = algo_ps_gn_c(A, kk, t_param);
% % % %     t_mat(3, idx) = toc; 
% % % %     err_mat_F(3, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % %     err_mat_2(3, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % %     
% % % %     % 4) SS-GN-c
% % % %     tic; A_hat = algo_ss_gn_c(A, kk, t_param);
% % % %     t_mat(4, idx) = toc; 
% % % %     err_mat_F(4, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % %     err_mat_2(4, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % %     
% % % %     % 5) TPS-GN-c
% % % %     tic; A_hat = algo_tps_gn_c(A, kk, t_param);
% % % %     t_mat(5, idx) = toc; 
% % % %     err_mat_F(5, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % %     err_mat_2(5, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % end
% % % % 
% % % % % 定义绘图样式 (5 种算法对应色彩及标记)
% % % % markers = {'-o', '-*', '-p', '-h', '-<'};
% % % % colors = [
% % % %     0.00, 0.45, 0.74; % Classic rSVD
% % % %     0.85, 0.33, 0.10; % GN-c
% % % %     0.63, 0.08, 0.18; % PS-GN-c
% % % %     0.25, 0.25, 0.25; % SS-GN-c
% % % %     0.75, 0.00, 0.75  % TPS-GN-c
% % % % ];
% % % % 
% % % % figure('Name', '5-Algorithm Multi-Metric Comparison', 'Color', [1 1 1], 'Position', [50, 100, 1600, 480]);
% % % % 
% % % % % (1) 计算耗时对比
% % % % subplot(1, 3, 1);
% % % % for i = 1:num_algos
% % % %     plot(k_list, t_mat(i, :), markers{i}, 'Color', colors(i,:), ...
% % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % % % end
% % % % grid on;
% % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 10);
% % % % ylabel('Time (seconds)', 'FontSize', 10);
% % % % title('Computational Efficiency (Time)', 'FontSize', 11);
% % % % xticks(k_list);
% % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % legend('Location', 'northwest', 'FontSize', 8);
% % % % 
% % % % % (2) 相对 Frobenius 范数误差对比
% % % % subplot(1, 3, 2);
% % % % semilogy(k_list, tsvd_err_F, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
% % % % for i = 1:num_algos
% % % %     semilogy(k_list, err_mat_F(i, :), markers{i}, 'Color', colors(i,:), ...
% % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i});
% % % % end
% % % % grid on;
% % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 10);
% % % % ylabel('Relative Frobenius Error', 'FontSize', 10);
% % % % title('Relative Frobenius-Norm Error', 'FontSize', 11);
% % % % xticks(k_list);
% % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % legend('Location', 'northeast', 'FontSize', 8);
% % % % 
% % % % % (3) 相对 2-范数 (谱范数) 误差对比
% % % % subplot(1, 3, 3);
% % % % semilogy(k_list, tsvd_err_2, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Optimal TSVD'); hold on;
% % % % for i = 1:num_algos
% % % %     semilogy(k_list, err_mat_2(i, :), markers{i}, 'Color', colors(i,:), ...
% % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i});
% % % % end
% % % % grid on;
% % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 10);
% % % % ylabel('Relative 2-Norm Error', 'FontSize', 10);
% % % % title('Relative Spectral (2-Norm) Error', 'FontSize', 11);
% % % % xticks(k_list);
% % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % legend('Location', 'northeast', 'FontSize', 8);
% % % % 
% % % % %% ==================== 算法子函数实现 ====================
% % % % % 1. 经典 Randomized SVD
% % % % function A_hat = algo_randomized_svd(A, k, p)
% % % %     if nargin < 3, p = 5; end
% % % %     [~, n] = size(A);
% % % %     l = k + p;
% % % %     Omega = randn(n, l);
% % % %     Y = A * Omega;
% % % %     [Q, ~] = qr(Y, 0);
% % % %     B = Q' * A;
% % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % %     U = Q * U_tilde;
% % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % end
% % % % 
% % % % % 2. GN-c (Algorithm 3-2)
% % % % function A_hat = algo_gn_c(A, k)
% % % %     [~, n] = size(A);
% % % %     Omega = randn(n, k);
% % % %     Y1 = A * Omega;
% % % %     [Omega_r, ~] = qr(Y1, 0);
% % % %     Y2 = A' * Omega_r;
% % % %     [Omega_c, R_hat] = qr(Y2, 0);
% % % %     
% % % %     A_Om_c = A * Omega_c;
% % % %     W = Y2 / R_hat;
% % % %     A_hat = A_Om_c * W';
% % % % end
% % % % 
% % % % % 3. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % % % function A_hat = algo_ps_gn_c(A, k, t)
% % % %     [m, n] = size(A);
% % % %     if m <= n
% % % %         t = min(t, n);
% % % %         col_idx = randperm(n, t);
% % % %         As = A(:, col_idx);
% % % %         Omega = randn(t, k);
% % % %         X = As * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Z = A' * Phi;
% % % %         [Psi, R_hat] = qr(Z, 0);
% % % %         
% % % %         W = Z / R_hat;
% % % %         A_hat = (A * Psi) * W';
% % % %     else
% % % %         t = min(t, m);
% % % %         row_idx = randperm(m, t);
% % % %         As = A(row_idx, :);
% % % %         Omega = randn(t, k);
% % % %         X = As' * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Z = A * Phi;
% % % %         [Psi, R_hat] = qr(Z, 0);
% % % %         
% % % %         W = Z / R_hat;
% % % %         A_hat = W * (A' * Psi)';
% % % %     end
% % % % end
% % % % 
% % % % % 4. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % % % function A_hat = algo_ss_gn_c(A, k, t)
% % % %     [m, n] = size(A);
% % % %     if m <= n
% % % %         t = min(t, n);
% % % %         col_idx = randperm(n, t);
% % % %         As = A(:, col_idx);
% % % %         Omega = randn(n, k);
% % % %         X = A * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As' * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = A' * Phi;
% % % %         W = Z / R_hat;
% % % %         A_hat = (As * Psi) * W';
% % % %     else
% % % %         t = min(t, m);
% % % %         row_idx = randperm(m, t);
% % % %         As_rows = A(row_idx, :);
% % % %         Omega = randn(m, k);
% % % %         X = A' * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As_rows * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = A * Phi;
% % % %         W = Z / R_hat;
% % % %         V = As_rows' * Psi;
% % % %         A_hat = W * V';
% % % %     end
% % % % end
% % % % 
% % % % % 5. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % % % function A_hat = algo_tps_gn_c(A, k, t)
% % % %     [m, n] = size(A);
% % % %     if m <= n
% % % %         t = min(t, n);
% % % %         col_idx = randperm(n, t);
% % % %         As = A(:, col_idx);
% % % %         Omega = randn(t, k);
% % % %         X = As * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As' * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = A' * Phi;
% % % %         W = Z / R_hat;
% % % %         A_hat = (As * Psi) * W';
% % % %     else
% % % %         t = min(t, m);
% % % %         row_idx = randperm(m, t);
% % % %         As_rows = A(row_idx, :);
% % % %         Omega = randn(t, k);
% % % %         X = As_rows' * Omega;
% % % %         [Phi, ~] = qr(X, 0);
% % % %         Y = As_rows * Phi;
% % % %         [Psi, R_hat] = qr(Y, 0);
% % % %         
% % % %         Z = A * Phi;
% % % %         W = Z / R_hat;
% % % %         V = As_rows' * Psi;
% % % %         A_hat = W * V';
% % % %     end
% % % % end
% % % % 
% % % % 
% % % % 
% % % % % %% Example 5.1 - Figure 1 (精简版：6 种算法对比 + F范数 & 2范数双重误差评估)
% % % % % clear; clc; close all;
% % % % % rng(42); % 固定随机种子保证结果可复现
% % % % % 
% % % % % m = 4000; % 行数
% % % % % n = 8000;   % 列数
% % % % % target_k = 30; % 目标截断秩
% % % % % p = 5;         % Oversampling 参数 (l = k + p)
% % % % % t_sub = 400;   % Subsampling 采样的列数/行数
% % % % % 
% % % % % fprintf('==================================================\n');
% % % % % fprintf('正在生成 %d x %d 稀疏低秩测试矩阵 (外积累加结构)...\n', m, n);
% % % % % 
% % % % % % 调用稀疏矩阵生成函数，取 A1 作为测试矩阵
% % % % % density = 0.025;   % 稀疏度
% % % % % [A1, A2, A3] = generate_test_matrices(m, n, density);
% % % % % A = full(A1);      % 转换为满矩阵供后续算法使用
% % % % % 
% % % % % norm_A_F = norm(A, 'fro'); % 基准 Frobenius 范数
% % % % % norm_A_2 = norm(A, 2);     % 基准 2-范数 (谱范数)
% % % % % fprintf('测试矩阵生成完成！\n  - Frobenius 范数 = %g\n  - 2-范数 = %g\n', norm_A_F, norm_A_2);
% % % % % fprintf('==================================================\n\n');
% % % % % 
% % % % % %% 2. 单次运行 6 种算法并记录运行时间与相对误差
% % % % % algorithms = { ...
% % % % %     'Randomized SVD (rSVD)', ...
% % % % %     'GN-c (Alg 3-2)', ...
% % % % %     'Row-Aware rSVD (R-RSVD)', ...
% % % % %     'Primary-Subsampled One-Pass GN-c (PS-GN-c)', ...
% % % % %     'Secondary-Subsampled One-Pass GN-c (SS-GN-c)', ...
% % % % %     'Two-Pass Subsampling GN-c (TPS-GN-c)'};
% % % % % 
% % % % % num_algos = length(algorithms);
% % % % % times = zeros(num_algos, 1);
% % % % % errors_F = zeros(num_algos, 1);
% % % % % errors_2 = zeros(num_algos, 1);
% % % % % 
% % % % % % --- 1) 经典 Randomized SVD ---
% % % % % fprintf('正在运行: 1/6 Randomized SVD...\n');
% % % % % tic;
% % % % % A_rSVD = algo_randomized_svd(A, target_k, p);
% % % % % times(1) = toc; 
% % % % % errors_F(1) = norm(A - A_rSVD, 'fro') / norm_A_F;
% % % % % errors_2(1) = norm(A - A_rSVD, 2) / norm_A_2;
% % % % % 
% % % % % % --- 2) GN-c (Algorithm 3-2) ---
% % % % % fprintf('正在运行: 2/6 GN-c (Alg 3-2)...\n');
% % % % % tic;
% % % % % A_GNc = algo_gn_c(A, target_k);
% % % % % times(2) = toc; 
% % % % % errors_F(2) = norm(A - A_GNc, 'fro') / norm_A_F;
% % % % % errors_2(2) = norm(A - A_GNc, 2) / norm_A_2;
% % % % % 
% % % % % % --- 3) Row-Aware Randomized SVD (R-RSVD) ---
% % % % % fprintf('正在运行: 3/6 Row-Aware Randomized SVD...\n');
% % % % % tic;
% % % % % A_R_RSVD = algo_row_aware_rsvd(A, target_k, p);
% % % % % times(3) = toc; 
% % % % % errors_F(3) = norm(A - A_R_RSVD, 'fro') / norm_A_F;
% % % % % errors_2(3) = norm(A - A_R_RSVD, 2) / norm_A_2;
% % % % % 
% % % % % % --- 4) Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % % % fprintf('正在运行: 4/6 PS-GN-c (Alg 4-1)...\n');
% % % % % tic;
% % % % % A_PS_GNc = algo_ps_gn_c(A, target_k, t_sub);
% % % % % times(4) = toc; 
% % % % % errors_F(4) = norm(A - A_PS_GNc, 'fro') / norm_A_F;
% % % % % errors_2(4) = norm(A - A_PS_GNc, 2) / norm_A_2;
% % % % % 
% % % % % % --- 5) Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % % % fprintf('正在运行: 5/6 SS-GN-c (Alg 4-2)...\n');
% % % % % tic;
% % % % % A_SS_GNc = algo_ss_gn_c(A, target_k, t_sub);
% % % % % times(5) = toc; 
% % % % % errors_F(5) = norm(A - A_SS_GNc, 'fro') / norm_A_F;
% % % % % errors_2(5) = norm(A - A_SS_GNc, 2) / norm_A_2;
% % % % % 
% % % % % % --- 6) Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % % % fprintf('正在运行: 6/6 TPS-GN-c (Alg 4-3)...\n');
% % % % % tic;
% % % % % A_TPS_GNc = algo_tps_gn_c(A, target_k, t_sub);
% % % % % times(6) = toc; 
% % % % % errors_F(6) = norm(A - A_TPS_GNc, 'fro') / norm_A_F;
% % % % % errors_2(6) = norm(A - A_TPS_GNc, 2) / norm_A_2;
% % % % % 
% % % % % %% 3. 控制台结果表格显示
% % % % % T = table(algorithms', times, errors_F, errors_2, ...
% % % % %     'VariableNames', {'Algorithm', 'Time_Seconds', 'Rel_Frobenius_Error', 'Rel_2Norm_Error'});
% % % % % disp('=== 6 种算法性能对比结果 (k = 30) ===');
% % % % % disp(T);
% % % % % 
% % % % % %% 4. 绘图对比：不同 Rank k 下的计算性能趋势 (步长为 20)
% % % % % fprintf('正在进行多秩 (Rank k) 评估与绘图...\n');
% % % % % 
% % % % % max_k = min([floor(min(m, n) * 0.8), 200]);
% % % % % k_list = 20:20:max_k; % 横坐标间隔 20
% % % % % num_k = length(k_list);
% % % % % 
% % % % % t_mat = zeros(num_algos, num_k);
% % % % % err_mat_F = zeros(num_algos, num_k);
% % % % % err_mat_2 = zeros(num_algos, num_k);
% % % % % 
% % % % % for idx = 1:num_k
% % % % %     kk = k_list(idx);
% % % % %     t_param = min(max(m, n), 4 * kk); % 采样参数 t
% % % % %     
% % % % %     % 1) rSVD
% % % % %     tic; A_hat = algo_randomized_svd(A, kk, p);
% % % % %     t_mat(1, idx) = toc; 
% % % % %     err_mat_F(1, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % %     err_mat_2(1, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % %     
% % % % %     % 2) GN-c
% % % % %     tic; A_hat = algo_gn_c(A, kk);
% % % % %     t_mat(2, idx) = toc; 
% % % % %     err_mat_F(2, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % %     err_mat_2(2, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % %     
% % % % %     % 3) R-RSVD
% % % % %     tic; A_hat = algo_row_aware_rsvd(A, kk, p);
% % % % %     t_mat(3, idx) = toc; 
% % % % %     err_mat_F(3, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % %     err_mat_2(3, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % %     
% % % % %     % 4) PS-GN-c
% % % % %     tic; A_hat = algo_ps_gn_c(A, kk, t_param);
% % % % %     t_mat(4, idx) = toc; 
% % % % %     err_mat_F(4, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % %     err_mat_2(4, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % %     
% % % % %     % 5) SS-GN-c
% % % % %     tic; A_hat = algo_ss_gn_c(A, kk, t_param);
% % % % %     t_mat(5, idx) = toc; 
% % % % %     err_mat_F(5, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % %     err_mat_2(5, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % %     
% % % % %     % 6) TPS-GN-c
% % % % %     tic; A_hat = algo_tps_gn_c(A, kk, t_param);
% % % % %     t_mat(6, idx) = toc; 
% % % % %     err_mat_F(6, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % %     err_mat_2(6, idx) = norm(A - A_hat, 2) / norm_A_2;
% % % % % end
% % % % % 
% % % % % % 定义绘图样式
% % % % % markers = {'-o', '-*', '-d', '-p', '-h', '-<'};
% % % % % colors = [
% % % % %     0.00, 0.45, 0.74; % Classic rSVD
% % % % %     0.85, 0.33, 0.10; % GN-c
% % % % %     0.46, 0.67, 0.18; % R-RSVD
% % % % %     0.63, 0.08, 0.18; % PS-GN-c
% % % % %     0.25, 0.25, 0.25; % SS-GN-c
% % % % %     0.75, 0.00, 0.75  % TPS-GN-c
% % % % % ];
% % % % % 
% % % % % figure('Name', '6-Algorithm Multi-Metric Comparison', 'Color', [1 1 1], 'Position', [50, 100, 1600, 480]);
% % % % % 
% % % % % % (1) 计算耗时对比
% % % % % subplot(1, 3, 1);
% % % % % for i = 1:num_algos
% % % % %     plot(k_list, t_mat(i, :), markers{i}, 'Color', colors(i,:), ...
% % % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % % % % end
% % % % % grid on;
% % % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 10);
% % % % % ylabel('Time (seconds)', 'FontSize', 10);
% % % % % title('Computational Efficiency (Time)', 'FontSize', 11);
% % % % % xticks(k_list);
% % % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % % legend('Location', 'northwest', 'FontSize', 8);
% % % % % 
% % % % % % (2) 相对 Frobenius 范数误差对比
% % % % % subplot(1, 3, 2);
% % % % % for i = 1:num_algos
% % % % %     semilogy(k_list, err_mat_F(i, :), markers{i}, 'Color', colors(i,:), ...
% % % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % % % % end
% % % % % grid on;
% % % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 10);
% % % % % ylabel('Relative Frobenius Error', 'FontSize', 10);
% % % % % title('Relative Frobenius-Norm Error', 'FontSize', 11);
% % % % % xticks(k_list);
% % % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % % legend('Location', 'northeast', 'FontSize', 8);
% % % % % 
% % % % % % (3) 相对 2-范数 (谱范数) 误差对比
% % % % % subplot(1, 3, 3);
% % % % % for i = 1:num_algos
% % % % %     semilogy(k_list, err_mat_2(i, :), markers{i}, 'Color', colors(i,:), ...
% % % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % % % % end
% % % % % grid on;
% % % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 10);
% % % % % ylabel('Relative 2-Norm Error', 'FontSize', 10);
% % % % % title('Relative Spectral (2-Norm) Error', 'FontSize', 11);
% % % % % xticks(k_list);
% % % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % % legend('Location', 'northeast', 'FontSize', 8);
% % % % % 
% % % % % 
% % % % % %% ==================== 算法子函数实现 ====================
% % % % % 
% % % % % % 1. 经典 Randomized SVD
% % % % % function A_hat = algo_randomized_svd(A, k, p)
% % % % %     if nargin < 3, p = 5; end
% % % % %     [~, n] = size(A);
% % % % %     l = k + p;
% % % % %     Omega = randn(n, l);
% % % % %     Y = A * Omega;
% % % % %     [Q, ~] = qr(Y, 0);
% % % % %     B = Q' * A;
% % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % %     U = Q * U_tilde;
% % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % end
% % % % % 
% % % % % % 2. GN-c (Algorithm 3-2)
% % % % % function A_hat = algo_gn_c(A, k)
% % % % %     [~, n] = size(A);
% % % % %     Omega = randn(n, k);
% % % % %     Y1 = A * Omega;
% % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % %     Y2 = A' * Omega_r;
% % % % %     [Omega_c, R_hat] = qr(Y2, 0);
% % % % %     
% % % % %     A_Om_c = A * Omega_c;
% % % % %     W = Y2 / R_hat;
% % % % %     A_hat = A_Om_c * W';
% % % % % end
% % % % % 
% % % % % % 3. Row-Aware Randomized SVD (R-RSVD)
% % % % % function A_hat = algo_row_aware_rsvd(A, k, p)
% % % % %     if nargin < 3, p = 5; end
% % % % %     [m, ~] = size(A);
% % % % %     l = k + p;
% % % % %     Omega = randn(m, l);
% % % % %     Y = A' * Omega;
% % % % %     [P, ~] = qr(Y, 0);
% % % % %     Z = A * P;
% % % % %     [Q, ~] = qr(Z, 0);
% % % % %     B = Q' * A;
% % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % %     U = Q * U_tilde;
% % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % end
% % % % % 
% % % % % % 4. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % % % % function A_hat = algo_ps_gn_c(A, k, t)
% % % % %     [m, n] = size(A);
% % % % %     if m <= n
% % % % %         t = min(t, n);
% % % % %         col_idx = randperm(n, t);
% % % % %         As = A(:, col_idx);
% % % % %         Omega = randn(t, k);
% % % % %         X = As * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Z = A' * Phi;
% % % % %         [Psi, R_hat] = qr(Z, 0);
% % % % %         
% % % % %         W = Z / R_hat;
% % % % %         A_hat = (A * Psi) * W';
% % % % %     else
% % % % %         t = min(t, m);
% % % % %         row_idx = randperm(m, t);
% % % % %         As = A(row_idx, :);
% % % % %         Omega = randn(t, k);
% % % % %         X = As' * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Z = A * Phi;
% % % % %         [Psi, R_hat] = qr(Z, 0);
% % % % %         
% % % % %         W = Z / R_hat;
% % % % %         A_hat = W * (A' * Psi)';
% % % % %     end
% % % % % end
% % % % % 
% % % % % % 5. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % % % % function A_hat = algo_ss_gn_c(A, k, t)
% % % % %     [m, n] = size(A);
% % % % %     if m <= n
% % % % %         t = min(t, n);
% % % % %         col_idx = randperm(n, t);
% % % % %         As = A(:, col_idx);
% % % % %         Omega = randn(n, k);
% % % % %         X = A * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As' * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = A' * Phi;
% % % % %         W = Z / R_hat;
% % % % %         A_hat = (As * Psi) * W';
% % % % %     else
% % % % %         t = min(t, m);
% % % % %         row_idx = randperm(m, t);
% % % % %         As_rows = A(row_idx, :);
% % % % %         Omega = randn(m, k);
% % % % %         X = A' * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As_rows * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = A * Phi;
% % % % %         W = Z / R_hat;
% % % % %         V = As_rows' * Psi;
% % % % %         A_hat = W * V';
% % % % %     end
% % % % % end
% % % % % 
% % % % % % 6. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % % % % function A_hat = algo_tps_gn_c(A, k, t)
% % % % %     [m, n] = size(A);
% % % % %     if m <= n
% % % % %         t = min(t, n);
% % % % %         col_idx = randperm(n, t);
% % % % %         As = A(:, col_idx);
% % % % %         Omega = randn(t, k);
% % % % %         X = As * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As' * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = A' * Phi;
% % % % %         W = Z / R_hat;
% % % % %         A_hat = (As * Psi) * W';
% % % % %     else
% % % % %         t = min(t, m);
% % % % %         row_idx = randperm(m, t);
% % % % %         As_rows = A(row_idx, :);
% % % % %         Omega = randn(t, k);
% % % % %         X = As_rows' * Omega;
% % % % %         [Phi, ~] = qr(X, 0);
% % % % %         Y = As_rows * Phi;
% % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % %         
% % % % %         Z = A * Phi;
% % % % %         W = Z / R_hat;
% % % % %         V = As_rows' * Psi;
% % % % %         A_hat = W * V';
% % % % %     end
% % % % % end
% % % % % 
% % % % % % % 稀疏矩阵生成辅助函数
% % % % % % function [A1, A2, A3] = generate_test_matrices(m, n, density)
% % % % % %     if nargin < 1, m = 30000; end
% % % % % %     if nargin < 2, n = 300; end
% % % % % %     if nargin < 3, density = 0.025; end
% % % % % %     
% % % % % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % % % % %     C0 = 10000;
% % % % % %     
% % % % % %     for j = 1:n
% % % % % %         xj = sprand(m, 1, density); 
% % % % % %         yj = sprand(n, 1, density);
% % % % % %         
% % % % % %         c1 = C0 / (j^3.0);   % A1: 快速多项式衰减
% % % % % %         c2 = C0 / (j^1.5);   % A2: 中速多项式衰减
% % % % % %         c3 = C0 / (j^0.5);   % A3: 慢速多项式衰减
% % % % % %         
% % % % % %         A1 = A1 + c1 * (xj * yj'); 
% % % % % %         A2 = A2 + c2 * (xj * yj');
% % % % % %         A3 = A3 + c3 * (xj * yj');
% % % % % %     end
% % % % % % end
% % % % % % 
% % % % % 
% % % % % % %% Example 5.1 - Figure 1 (拓展版：包含 9 种算法及动态横坐标)
% % % % % % clear; clc; close all;
% % % % % % rng(42); % 固定随机种子保证结果可复现
% % % % % % 
% % % % % % m = 10000; % 行数
% % % % % % n = 300;   % 列数
% % % % % % target_k = 30; % 目标截断秩
% % % % % % p = 5;         % Oversampling 参数 (l = k + p)
% % % % % % t_sub = 200;   % Subsampling GN-c 采样的列数/行数
% % % % % % s_sub = 200;   % Rsub-RSVD 采样的行数
% % % % % % 
% % % % % % fprintf('==================================================\n');
% % % % % % fprintf('正在生成 %d x %d 稀疏低秩测试矩阵 (外积累加结构)...\n', m, n);
% % % % % % 
% % % % % % % 调用稀疏矩阵生成函数，取 A1 作为测试矩阵
% % % % % % density = 0.025;   % 稀疏度
% % % % % % [A1, A2, A3] = generate_test_matrices1(m, n, density);
% % % % % % A = full(A1);      % 转换为满矩阵供后续算法使用
% % % % % % 
% % % % % % norm_A_F = norm(A, 'fro');
% % % % % % fprintf('测试矩阵生成完成！Frobenius 范数 = %g\n', norm_A_F);
% % % % % % fprintf('==================================================\n\n');
% % % % % % 
% % % % % % %% 2. 单次运行 9 种算法并记录运行时间与相对误差
% % % % % % algorithms = { ...
% % % % % %     'Randomized SVD (rSVD)', ...
% % % % % %     'GN-c (Alg 3-2)', ...
% % % % % %     'One-Pass Subsampling GN-c (Alg 4-1)', ...
% % % % % %     'Two-Pass Subsampling GN-c (Alg 4-2)', ...
% % % % % %     'Row-Aware rSVD (R-RSVD)', ...
% % % % % %     'Subsampled Row-Aware rSVD (Rsub-RSVD)', ...
% % % % % %     'Primary-Subsampled One-Pass GN-c (PS-GN-c)', ...
% % % % % %     'Secondary-Subsampled One-Pass GN-c (SS-GN-c)', ...
% % % % % %     'Two-Pass Subsampling GN-c (TPS-GN-c)'};
% % % % % % 
% % % % % % num_algos = length(algorithms);
% % % % % % times = zeros(num_algos, 1);
% % % % % % errors_F = zeros(num_algos, 1);
% % % % % % 
% % % % % % % --- 1) 经典 Randomized SVD ---
% % % % % % fprintf('正在运行: 1/9 Randomized SVD...\n');
% % % % % % tic;
% % % % % % A_rSVD = algo_randomized_svd(A, target_k, p);
% % % % % % times(1) = toc; errors_F(1) = norm(A - A_rSVD, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 2) GN-c (Algorithm 3-2) ---
% % % % % % fprintf('正在运行: 2/9 GN-c (Alg 3-2)...\n');
% % % % % % tic;
% % % % % % A_GNc = algo_gn_c(A, target_k);
% % % % % % times(2) = toc; errors_F(2) = norm(A - A_GNc, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 3) One-Pass Subsampling GN-c (Algorithm 4-1 Old) ---
% % % % % % fprintf('正在运行: 3/9 One-Pass Subsampling GN-c...\n');
% % % % % % tic;
% % % % % % A_1GNc = algo_onepass_gn_c(A, target_k, t_sub);
% % % % % % times(3) = toc; errors_F(3) = norm(A - A_1GNc, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 4) Two-Pass Subsampling GN-c (Algorithm 4-2 Old) ---
% % % % % % fprintf('正在运行: 4/9 Two-Pass Subsampling GN-c...\n');
% % % % % % tic;
% % % % % % A_2GNc = algo_twopass_gn_c(A, target_k, t_sub);
% % % % % % times(4) = toc; errors_F(4) = norm(A - A_2GNc, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 5) Row-Aware Randomized SVD (R-RSVD) ---
% % % % % % fprintf('正在运行: 5/9 Row-Aware Randomized SVD...\n');
% % % % % % tic;
% % % % % % A_R_RSVD = algo_row_aware_rsvd(A, target_k, p);
% % % % % % times(5) = toc; errors_F(5) = norm(A - A_R_RSVD, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 6) Subsampled Row-Aware Randomized SVD (Rsub-RSVD) ---
% % % % % % fprintf('正在运行: 6/9 Subsampled Row-Aware Randomized SVD...\n');
% % % % % % tic;
% % % % % % A_Rsub_RSVD = algo_subsampled_row_aware_rsvd(A, target_k, s_sub, p);
% % % % % % times(6) = toc; errors_F(6) = norm(A - A_Rsub_RSVD, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 7) Primary-Subsampled One-Pass GN-c (PS-GN-c) ---
% % % % % % fprintf('正在运行: 7/9 PS-GN-c (Alg 4-1 New)...\n');
% % % % % % tic;
% % % % % % A_PS_GNc = algo_ps_gn_c(A, target_k, t_sub);
% % % % % % times(7) = toc; errors_F(7) = norm(A - A_PS_GNc, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 8) Secondary-Subsampled One-Pass GN-c (SS-GN-c) ---
% % % % % % fprintf('正在运行: 8/9 SS-GN-c (Alg 4-2 New)...\n');
% % % % % % tic;
% % % % % % A_SS_GNc = algo_ss_gn_c(A, target_k, t_sub);
% % % % % % times(8) = toc; errors_F(8) = norm(A - A_SS_GNc, 'fro') / norm_A_F;
% % % % % % 
% % % % % % % --- 9) Two-Pass Subsampling GN-c (TPS-GN-c) ---
% % % % % % fprintf('正在运行: 9/9 TPS-GN-c (Alg 4-3 New)...\n');
% % % % % % tic;
% % % % % % A_TPS_GNc = algo_tps_gn_c(A, target_k, t_sub);
% % % % % % times(9) = toc; errors_F(9) = norm(A - A_TPS_GNc, 'fro') / norm_A_F;
% % % % % % 
% % % % % % %% 3. 控制台结果表格显示
% % % % % % T = table(algorithms', times, errors_F, ...
% % % % % %     'VariableNames', {'Algorithm', 'Time_Seconds', 'Rel_Frobenius_Error'});
% % % % % % disp('=== 9 种算法性能对比结果 (k = 30) ===');
% % % % % % disp(T);
% % % % % % 
% % % % % % %% 4. 绘图对比：不同 Rank k 下的计算性能趋势 (自动调节横坐标，步长为 20)
% % % % % % fprintf('正在进行多秩 (Rank k) 评估与绘图...\n');
% % % % % % 
% % % % % % % 自动计算 k 的上限（不大于 min(m,n) 的 80% 且不超过 200）
% % % % % % max_k = min([floor(min(m, n) * 0.8), 100]);
% % % % % % k_list = 10:10:max_k; % 横坐标间隔为 20
% % % % % % num_k = length(k_list);
% % % % % % 
% % % % % % t_mat = zeros(num_algos, num_k);
% % % % % % err_mat = zeros(num_algos, num_k);
% % % % % % 
% % % % % % for idx = 1:num_k
% % % % % %     kk = k_list(idx);
% % % % % %     t_param = min(max(m, n), 4 * kk); % 采样参数 t
% % % % % %     
% % % % % %     % 1) rSVD
% % % % % %     tic; A_hat = algo_randomized_svd(A, kk, p);
% % % % % %     t_mat(1, idx) = toc; err_mat(1, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 2) GN-c
% % % % % %     tic; A_hat = algo_gn_c(A, kk);
% % % % % %     t_mat(2, idx) = toc; err_mat(2, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 3) One-Pass GN-c (Old)
% % % % % %     tic; A_hat = algo_onepass_gn_c(A, kk, min(n, 4*kk));
% % % % % %     t_mat(3, idx) = toc; err_mat(3, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 4) Two-Pass GN-c (Old)
% % % % % %     tic; A_hat = algo_twopass_gn_c(A, kk, min(n, 4*kk));
% % % % % %     t_mat(4, idx) = toc; err_mat(4, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 5) R-RSVD
% % % % % %     tic; A_hat = algo_row_aware_rsvd(A, kk, p);
% % % % % %     t_mat(5, idx) = toc; err_mat(5, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 6) Rsub-RSVD
% % % % % %     tic; A_hat = algo_subsampled_row_aware_rsvd(A, kk, min(m, 4*kk), p);
% % % % % %     t_mat(6, idx) = toc; err_mat(6, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 7) PS-GN-c
% % % % % %     tic; A_hat = algo_ps_gn_c(A, kk, t_param);
% % % % % %     t_mat(7, idx) = toc; err_mat(7, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 8) SS-GN-c
% % % % % %     tic; A_hat = algo_ss_gn_c(A, kk, t_param);
% % % % % %     t_mat(8, idx) = toc; err_mat(8, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % %     
% % % % % %     % 9) TPS-GN-c
% % % % % %     tic; A_hat = algo_tps_gn_c(A, kk, t_param);
% % % % % %     t_mat(9, idx) = toc; err_mat(9, idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % end
% % % % % % 
% % % % % % % 定义绘图样式
% % % % % % markers = {'-o', '-*', '-s', '-^', '-d', '-v', '-p', '-h', '-<'};
% % % % % % colors = [
% % % % % %     0.00, 0.45, 0.74;
% % % % % %     0.85, 0.33, 0.10;
% % % % % %     0.92, 0.69, 0.12;
% % % % % %     0.49, 0.18, 0.56;
% % % % % %     0.46, 0.67, 0.18;
% % % % % %     0.30, 0.74, 0.93;
% % % % % %     0.63, 0.08, 0.18;
% % % % % %     0.25, 0.25, 0.25;
% % % % % %     0.75, 0.00, 0.75
% % % % % % ];
% % % % % % 
% % % % % % figure('Name', '9-Algorithm Comparison', 'Color', [1 1 1], 'Position', [100, 100, 1400, 550]);
% % % % % % 
% % % % % % % (1) 计算耗时对比
% % % % % % subplot(1, 2, 1);
% % % % % % for i = 1:num_algos
% % % % % %     plot(k_list, t_mat(i, :), markers{i}, 'Color', colors(i,:), ...
% % % % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % % % % % end
% % % % % % grid on;
% % % % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 11);
% % % % % % ylabel('Time (seconds)', 'FontSize', 11);
% % % % % % title('Computational Efficiency (Time)', 'FontSize', 12);
% % % % % % xticks(k_list); % 确保刻度按照每 20 一个间隔自动显示
% % % % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % % % legend('Location', 'northwest', 'FontSize', 8);
% % % % % % 
% % % % % % % (2) 相对近似误差对比
% % % % % % subplot(1, 2, 2);
% % % % % % for i = 1:num_algos
% % % % % %     semilogy(k_list, err_mat(i, :), markers{i}, 'Color', colors(i,:), ...
% % % % % %         'LineWidth', 1.5, 'DisplayName', algorithms{i}); hold on;
% % % % % % end
% % % % % % grid on;
% % % % % % xlabel('Rank / Sketch Size (k)', 'FontSize', 11);
% % % % % % ylabel('Relative Frobenius Error', 'FontSize', 11);
% % % % % % title('Approximation Accuracy (Error)', 'FontSize', 12);
% % % % % % xticks(k_list); % 确保刻度按照每 20 一个间隔自动显示
% % % % % % xlim([min(k_list)-5, max(k_list)+5]);
% % % % % % legend('Location', 'northeast', 'FontSize', 8);
% % % % % % 
% % % % % % 
% % % % % % %% ==================== 基础算法子函数实现 ====================
% % % % % % 
% % % % % % % 1. 经典 Randomized SVD
% % % % % % function A_hat = algo_randomized_svd(A, k, p)
% % % % % %     if nargin < 3, p = 5; end
% % % % % %     [~, n] = size(A);
% % % % % %     l = k + p;
% % % % % %     Omega = randn(n, l);
% % % % % %     Y = A * Omega;
% % % % % %     [Q, ~] = qr(Y, 0);
% % % % % %     B = Q' * A;
% % % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % % %     U = Q * U_tilde;
% % % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % % end
% % % % % % 
% % % % % % % 2. GN-c (Algorithm 3-2)
% % % % % % function A_hat = algo_gn_c(A, k)
% % % % % %     [~, n] = size(A);
% % % % % %     Omega = randn(n, k);
% % % % % %     Y1 = A * Omega;
% % % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % % %     Y2 = A' * Omega_r;
% % % % % %     [Omega_c, R_hat] = qr(Y2, 0);
% % % % % %     A_Om_c = A * Omega_c;
% % % % % %     AT_Om_r_T = Y2';
% % % % % %     A_hat = A_Om_c * (pinv(R_hat') * AT_Om_r_T);
% % % % % % end
% % % % % % 
% % % % % % % 3. One-Pass Subsampling GN-c (旧版)
% % % % % % function A_hat = algo_onepass_gn_c(A, k, t)
% % % % % %     [~, n] = size(A);
% % % % % %     t = min(t, n);
% % % % % %     col_idx = randperm(n, t);
% % % % % %     Ac = A(:, col_idx);
% % % % % %     Omega = randn(t, k);
% % % % % %     Y1 = Ac * Omega;
% % % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % % %     Y2 = A' * Omega_r;
% % % % % %     [Omega_c, R_hat] = qr(Y2, 0);
% % % % % %     A_Om_c = A * Omega_c;
% % % % % %     AT_Om_r_T = Y2';
% % % % % %     A_hat = A_Om_c * (pinv(R_hat') * AT_Om_r_T);
% % % % % % end
% % % % % % 
% % % % % % % 4. Two-Pass Subsampling GN-c (旧版)
% % % % % % function A_hat = algo_twopass_gn_c(A, k, t)
% % % % % %     [~, n] = size(A);
% % % % % %     t = min(t, n);
% % % % % %     col_idx = randperm(n, t);
% % % % % %     Ac = A(:, col_idx);
% % % % % %     Omega = randn(t, k);
% % % % % %     Y1 = Ac * Omega;
% % % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % % %     Y2_sub = Ac' * Omega_r;
% % % % % %     [Omega_c, R_hat] = qr(Y2_sub, 0);
% % % % % %     Ac_Om_c = Ac * Omega_c;
% % % % % %     Y2_full = A' * Omega_r;
% % % % % %     AT_Om_r_T = Y2_full';
% % % % % %     A_hat = Ac_Om_c * (pinv(R_hat') * AT_Om_r_T);
% % % % % % end
% % % % % % 
% % % % % % % 5. Row-Aware Randomized SVD (R-RSVD)
% % % % % % function A_hat = algo_row_aware_rsvd(A, k, p)
% % % % % %     if nargin < 3, p = 5; end
% % % % % %     [m, ~] = size(A);
% % % % % %     l = k + p;
% % % % % %     Omega = randn(m, l);
% % % % % %     Y = A' * Omega;
% % % % % %     [P, ~] = qr(Y, 0);
% % % % % %     Z = A * P;
% % % % % %     [Q, ~] = qr(Z, 0);
% % % % % %     B = Q' * A;
% % % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % % %     U = Q * U_tilde;
% % % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % % end
% % % % % % 
% % % % % % % 6. Subsampled Row-Aware Randomized SVD (Rsub-RSVD)
% % % % % % function A_hat = algo_subsampled_row_aware_rsvd(A, k, s, p)
% % % % % %     if nargin < 4, p = 5; end
% % % % % %     [m, ~] = size(A);
% % % % % %     l = k + p;
% % % % % %     s = min(s, m);
% % % % % %     idx = randperm(m, s);
% % % % % %     A_sub_rows = A(idx, :);
% % % % % %     Omega = randn(s, l);
% % % % % %     Y = A_sub_rows' * Omega;
% % % % % %     [P, ~] = qr(Y, 0);
% % % % % %     Z = A * P;
% % % % % %     [Q, ~] = qr(Z, 0);
% % % % % %     B = Q' * A;
% % % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % % %     U = Q * U_tilde;
% % % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % % end
% % % % % % 
% % % % % % 
% % % % % % %% ==================== 新加入算法实现 (Algorithms 4-1 ~ 4-3) ====================
% % % % % % 
% % % % % % % 7. Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % % % % % function A_hat = algo_ps_gn_c(A, k, t)
% % % % % %     [m, n] = size(A);
% % % % % %     if m <= n
% % % % % %         % Mode: col
% % % % % %         t = min(t, n);
% % % % % %         col_idx = randperm(n, t);
% % % % % %         As = A(:, col_idx);
% % % % % %         Omega = randn(t, k);
% % % % % %         X = As * Omega;
% % % % % %         [Phi, ~] = qr(X, 0);
% % % % % %         Z = A' * Phi;
% % % % % %         [Psi, R_hat] = qr(Z, 0);
% % % % % %         A_hat = A * Psi * (pinv(R_hat') * Z');
% % % % % %     else
% % % % % %         % Mode: row
% % % % % %         t = min(t, m);
% % % % % %         row_idx = randperm(m, t);
% % % % % %         As = A(row_idx, :)'; % n x t
% % % % % %         Omega = randn(t, k);
% % % % % %         X = As * Omega;
% % % % % %         [Phi, ~] = qr(X, 0);
% % % % % %         Z = A * Phi;
% % % % % %         [Psi, R_hat] = qr(Z, 0);
% % % % % %         A_hat = Z * (pinv(R_hat) * (A' * Psi)');
% % % % % %     end
% % % % % % end
% % % % % % 
% % % % % % % 8. Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % % % % % function A_hat = algo_ss_gn_c(A, k, t)
% % % % % %     [m, n] = size(A);
% % % % % %     if m <= n
% % % % % %         % Mode: col
% % % % % %         t = min(t, n);
% % % % % %         col_idx = randperm(n, t);
% % % % % %         As = A(:, col_idx);
% % % % % %         Omega = randn(n, k);
% % % % % %         X = A * Omega;
% % % % % %         [Phi, ~] = qr(X, 0);
% % % % % %         Y = As' * Phi;
% % % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % % %         A_hat = (As * Psi) * (pinv(R_hat') * (A' * Phi)');
% % % % % %     else
% % % % % %         % Mode: row
% % % % % %         t = min(t, m);
% % % % % %         row_idx = randperm(m, t);
% % % % % %         As = A(row_idx, :)'; % n x t
% % % % % %         Omega = randn(m, k);
% % % % % %         X = A' * Omega;
% % % % % %         [Phi, ~] = qr(X, 0);
% % % % % %         Y = As' * Phi;
% % % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % % %         A_hat = (A * Phi) * (pinv(R_hat) * (As * Psi)');
% % % % % %     end
% % % % % % end
% % % % % % 
% % % % % % % 9. Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % % % % % function A_hat = algo_tps_gn_c(A, k, t)
% % % % % %     [m, n] = size(A);
% % % % % %     if m <= n
% % % % % %         % Mode: col
% % % % % %         t = min(t, n);
% % % % % %         col_idx = randperm(n, t);
% % % % % %         As = A(:, col_idx);
% % % % % %         Omega = randn(t, k);
% % % % % %         X = As * Omega;
% % % % % %         [Phi, ~] = qr(X, 0);
% % % % % %         Y = As' * Phi;
% % % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % % %         A_hat = (As * Psi) * (pinv(R_hat') * (A' * Phi)');
% % % % % %     else
% % % % % %         % Mode: row
% % % % % %         t = min(t, m);
% % % % % %         row_idx = randperm(m, t);
% % % % % %         As = A(row_idx, :)'; % n x t
% % % % % %         Omega = randn(t, k);
% % % % % %         X = As * Omega;
% % % % % %         [Phi, ~] = qr(X, 0);
% % % % % %         Y = As' * Phi;
% % % % % %         [Psi, R_hat] = qr(Y, 0);
% % % % % %         A_hat = (A * Phi) * (pinv(R_hat) * (As * Psi)');
% % % % % %     end
% % % % % % end
% % % % % % 
% % % % % % % 稀疏矩阵生成辅助函数
% % % % % % function [A1, A2, A3] = generate_test_matrices(m, n, density)
% % % % % %     if nargin < 1, m = 30000; end
% % % % % %     if nargin < 2, n = 300; end
% % % % % %     if nargin < 3, density = 0.025; end
% % % % % %     
% % % % % %     A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
% % % % % %     C0 = 1000;
% % % % % %     
% % % % % %     for j = 1:n
% % % % % %         xj = sprand(m, 1, density); 
% % % % % %         yj = sprand(n, 1, density);
% % % % % %         
% % % % % %         c1 = C0 / (j^3.0);   % A1: 快速多项式衰减
% % % % % %         c2 = C0 / (j^1.5);   % A2: 中速多项式衰减
% % % % % %         c3 = C0 / (j^0.5);   % A3: 慢速多项式衰减
% % % % % %         
% % % % % %         A1 = A1 + c1 * (xj * yj'); 
% % % % % %         A2 = A2 + c2 * (xj * yj');
% % % % % %         A3 = A3 + c3 * (xj * yj');
% % % % % %     end
% % % % % % end
% % % % % % 
% % % % % % 
% % % % % % 
% % % % % % % %% Example 5.1 - Figure 1
% % % % % % %     %% 1. 环境初始化与测试矩阵生成（使用稀疏低秩结构）
% % % % % % %     clear; clc; close all;
% % % % % % %     rng(42); % 固定随机种子保证结果可复现
% % % % % % %     m = 30000; % 行数
% % % % % % %     n = 300;  % 列数
% % % % % % %     target_k = 30; % 目标截断秩
% % % % % % %     p = 5;         % Oversampling 参数 (l = k + p)
% % % % % % %     t_sub = 400;   % Subsampling GN-c 采样的列数 (t >= k)
% % % % % % %     s_sub = 400;   % Rsub-RSVD 采样的行数 (s >= k)
% % % % % % %     fprintf('==================================================\n');
% % % % % % %     fprintf('正在生成 %d x %d 稀疏低秩测试矩阵 (外积累加结构)...\n', m, n);
% % % % % % %     
% % % % % % %     % 调用稀疏矩阵生成函数，取 A1 作为测试矩阵
% % % % % % %     density = 0.025;   % 稀疏度
% % % % % % %     [A1, A2, A3] = generate_test_matrices(m, n, density);
% % % % % % %     A = full(A1);      % 转换为满矩阵供后续算法使用
% % % % % % %     
% % % % % % %     norm_A_F = norm(A, 'fro');
% % % % % % %     fprintf('测试矩阵生成完成！Frobenius 范数 = %g\n', norm_A_F);
% % % % % % %     fprintf('==================================================\n\n');
% % % % % % % 
% % % % % % %     %% 2. 单次运行 6 种算法并记录运行时间与相对误差
% % % % % % %     algorithms = { ...
% % % % % % %         'Randomized SVD (rSVD)', ...
% % % % % % %         'GN-c (Alg 3-2)', ...
% % % % % % %         'One-Pass Subsampling GN-c (Alg 4-1)', ...
% % % % % % %         'Two-Pass Subsampling GN-c (Alg 4-2)', ...
% % % % % % %         'Row-Aware rSVD (R-RSVD)', ...
% % % % % % %         'Subsampled Row-Aware rSVD (Rsub-RSVD)'};
% % % % % % %         
% % % % % % %     num_algos = length(algorithms);
% % % % % % %     times = zeros(num_algos, 1);
% % % % % % %     errors_F = zeros(num_algos, 1);
% % % % % % % 
% % % % % % %     % --- 1) 经典 Randomized SVD ---
% % % % % % %     fprintf('正在运行: 1/6 Randomized SVD...\n');
% % % % % % %     tic;
% % % % % % %     A_rSVD = algo_randomized_svd(A, target_k, p);
% % % % % % %     times(1) = toc;
% % % % % % %     errors_F(1) = norm(A - A_rSVD, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %     % --- 2) GN-c (Algorithm 3-2) ---
% % % % % % %     fprintf('正在运行: 2/6 GN-c (Alg 3-2)...\n');
% % % % % % %     tic;
% % % % % % %     A_GNc = algo_gn_c(A, target_k);
% % % % % % %     times(2) = toc;
% % % % % % %     errors_F(2) = norm(A - A_GNc, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %     % --- 3) One-Pass Subsampling GN-c (Algorithm 4-1) ---
% % % % % % %     fprintf('正在运行: 3/6 One-Pass Subsampling GN-c (Alg 4-1)...\n');
% % % % % % %     tic;
% % % % % % %     A_1GNc = algo_onepass_gn_c(A, target_k, t_sub);
% % % % % % %     times(3) = toc;
% % % % % % %     errors_F(3) = norm(A - A_1GNc, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %     % --- 4) Two-Pass Subsampling GN-c (Algorithm 4-2) ---
% % % % % % %     fprintf('正在运行: 4/6 Two-Pass Subsampling GN-c (Alg 4-2)...\n');
% % % % % % %     tic;
% % % % % % %     A_2GNc = algo_twopass_gn_c(A, target_k, t_sub);
% % % % % % %     times(4) = toc;
% % % % % % %     errors_F(4) = norm(A - A_2GNc, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %     % --- 5) Row-Aware Randomized SVD (R-RSVD) ---
% % % % % % %     fprintf('正在运行: 5/6 Row-Aware Randomized SVD...\n');
% % % % % % %     tic;
% % % % % % %     A_R_RSVD = algo_row_aware_rsvd(A, target_k, p);
% % % % % % %     times(5) = toc;
% % % % % % %     errors_F(5) = norm(A - A_R_RSVD, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %     % --- 6) Subsampled Row-Aware Randomized SVD (Rsub-RSVD) ---
% % % % % % %     fprintf('正在运行: 6/6 Subsampled Row-Aware Randomized SVD...\n');
% % % % % % %     tic;
% % % % % % %     A_Rsub_RSVD = algo_subsampled_row_aware_rsvd(A, target_k, s_sub, p);
% % % % % % %     times(6) = toc;
% % % % % % %     errors_F(6) = norm(A - A_Rsub_RSVD, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %     %% 3. 控制台结果表格显示
% % % % % % %     T = table(algorithms', times, errors_F, ...
% % % % % % %         'VariableNames', {'Algorithm', 'Time_Seconds', 'Rel_Frobenius_Error'});
% % % % % % %     disp('=== 6 种算法性能对比结果 (k = 50) ===');
% % % % % % %     disp(T);
% % % % % % % 
% % % % % % %     %% 4. 绘图对比：不同 Sketch Size / Target Rank k 下的计算性能趋势
% % % % % % %     fprintf('正在进行多秩 (Rank k) 评估与绘图...\n');
% % % % % % %     k_list = 10:10:100;
% % % % % % %     num_k = length(k_list);
% % % % % % %     
% % % % % % %     t_rSVD   = zeros(1, num_k); err_rSVD   = zeros(1, num_k);
% % % % % % %     t_GNc    = zeros(1, num_k); err_GNc    = zeros(1, num_k);
% % % % % % %     t_1GNc   = zeros(1, num_k); err_1GNc   = zeros(1, num_k);
% % % % % % %     t_2GNc   = zeros(1, num_k); err_2GNc   = zeros(1, num_k);
% % % % % % %     t_R_RSVD = zeros(1, num_k); err_R_RSVD = zeros(1, num_k);
% % % % % % %     t_Rsub   = zeros(1, num_k); err_Rsub   = zeros(1, num_k);
% % % % % % % 
% % % % % % %     for idx = 1:num_k
% % % % % % %         kk = k_list(idx);
% % % % % % %         
% % % % % % %         % 1) rSVD
% % % % % % %         tic; A_hat = algo_randomized_svd(A, kk, p);
% % % % % % %         t_rSVD(idx) = toc; err_rSVD(idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %         % 2) GN-c (Alg 3-2)
% % % % % % %         tic; A_hat = algo_gn_c(A, kk);
% % % % % % %         t_GNc(idx) = toc; err_GNc(idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % %         
% % % % % % %         % 3) One-Pass Subsampling GN-c (Alg 4-1)
% % % % % % %         tic; A_hat = algo_onepass_gn_c(A, kk, min(n, 4*kk));
% % % % % % %         t_1GNc(idx) = toc; err_1GNc(idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %         % 4) Two-Pass Subsampling GN-c (Alg 4-2)
% % % % % % %         tic; A_hat = algo_twopass_gn_c(A, kk, min(n, 4*kk));
% % % % % % %         t_2GNc(idx) = toc; err_2GNc(idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %         % 5) R-RSVD
% % % % % % %         tic; A_hat = algo_row_aware_rsvd(A, kk, p);
% % % % % % %         t_R_RSVD(idx) = toc; err_R_RSVD(idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % % 
% % % % % % %         % 6) Rsub-RSVD
% % % % % % %         tic; A_hat = algo_subsampled_row_aware_rsvd(A, kk, min(m, 4*kk), p);
% % % % % % %         t_Rsub(idx) = toc; err_Rsub(idx) = norm(A - A_hat, 'fro') / norm_A_F;
% % % % % % %     end
% % % % % % % 
% % % % % % %     % 绘制对比图表
% % % % % % %     figure('Name', 'Comprehensive Algorithm Comparison', 'Color', [1 1 1], 'Position', [100, 100, 1200, 500]);
% % % % % % %     
% % % % % % %     % (1) 计算耗时对比
% % % % % % %     subplot(1, 2, 1);
% % % % % % %     plot(k_list, t_rSVD,   '-o',  'LineWidth', 1.5, 'DisplayName', 'Classic rSVD'); hold on;
% % % % % % %     plot(k_list, t_GNc,    '-*',  'LineWidth', 1.5, 'DisplayName', 'GN-c (Alg 3-2)');
% % % % % % %     plot(k_list, t_1GNc,   '-s',  'LineWidth', 1.5, 'DisplayName', 'One-Pass GN-c (Alg 4-1)');
% % % % % % %     plot(k_list, t_2GNc,   '-^',  'LineWidth', 1.5, 'DisplayName', 'Two-Pass GN-c (Alg 4-2)');
% % % % % % %     plot(k_list, t_R_RSVD, '-d',  'LineWidth', 1.5, 'DisplayName', 'Row-Aware rSVD');
% % % % % % %     plot(k_list, t_Rsub,   '-v',  'LineWidth', 1.5, 'DisplayName', 'Subsampled Row-Aware rSVD');
% % % % % % %     grid on;
% % % % % % %     xlabel('Rank / Sketch Size (k)', 'FontSize', 11);
% % % % % % %     ylabel('Time (seconds)', 'FontSize', 11);
% % % % % % %     title('Computational Efficiency (Time)', 'FontSize', 12);
% % % % % % %     legend('Location', 'northwest');
% % % % % % % 
% % % % % % %     % (2) 相对近似误差对比
% % % % % % %     subplot(1, 2, 2);
% % % % % % %     semilogy(k_list, err_rSVD,   '-o',  'LineWidth', 1.5, 'DisplayName', 'Classic rSVD'); hold on;
% % % % % % %     semilogy(k_list, err_GNc,    '-*',  'LineWidth', 1.5, 'DisplayName', 'GN-c (Alg 3-2)');
% % % % % % %     semilogy(k_list, err_1GNc,   '-s',  'LineWidth', 1.5, 'DisplayName', 'One-Pass GN-c (Alg 4-1)');
% % % % % % %     semilogy(k_list, err_2GNc,   '-^',  'LineWidth', 1.5, 'DisplayName', 'Two-Pass GN-c (Alg 4-2)');
% % % % % % %     semilogy(k_list, err_R_RSVD, '-d',  'LineWidth', 1.5, 'DisplayName', 'Row-Aware rSVD');
% % % % % % %     semilogy(k_list, err_Rsub,   '-v',  'LineWidth', 1.5, 'DisplayName', 'Subsampled Row-Aware rSVD');
% % % % % % %     grid on;
% % % % % % %     xlabel('Rank / Sketch Size (k)', 'FontSize', 11);
% % % % % % %     ylabel('Relative Frobenius Error', 'FontSize', 11);
% % % % % % %     title('Approximation Accuracy (Error)', 'FontSize', 12);
% % % % % % %     legend('Location', 'northeast');
% % % % % % %     %end
% % % % % % % 
% % % % % % % %% ==================== 稀疏矩阵生成函数 ====================
% % % % % % % 
% % % % % % % 
% % % % % % % %% ==================== 算法子函数实现 ====================
% % % % % % % 
% % % % % % % % 1. 经典 Randomized SVD (Halko et al.)
% % % % % % % function A_hat = algo_randomized_svd(A, k, p)
% % % % % % %     if nargin < 3, p = 5; end
% % % % % % %     [~, n] = size(A);
% % % % % % %     l = k + p;
% % % % % % %     Omega = randn(n, l);
% % % % % % %     Y = A * Omega;
% % % % % % %     [Q, ~] = qr(Y, 0);
% % % % % % %     B = Q' * A;
% % % % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % % % %     U = Q * U_tilde;
% % % % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % % % end
% % % % % % % 
% % % % % % % % 2. GN-c (Algorithm 3-2)
% % % % % % % function A_hat = algo_gn_c(A, k)
% % % % % % %     [~, n] = size(A);
% % % % % % %     Omega = randn(n, k);
% % % % % % %     Y1 = A * Omega;
% % % % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % % % %     Y2 = A' * Omega_r;
% % % % % % %     [Omega_c, R_hat] = qr(Y2, 0);
% % % % % % %     
% % % % % % %     A_Om_c = A * Omega_c;
% % % % % % %     AT_Om_r_T = Y2';
% % % % % % %     A_hat = A_Om_c * (pinv(R_hat') * AT_Om_r_T);
% % % % % % % end
% % % % % % % 
% % % % % % % % 3. One-Pass Subsampling GN-c (Algorithm 4-1)
% % % % % % % function A_hat = algo_onepass_gn_c(A, k, t)
% % % % % % %     [~, n] = size(A);
% % % % % % %     t = min(t, n);
% % % % % % %     col_idx = randperm(n, t);
% % % % % % %     Ac = A(:, col_idx);
% % % % % % %     
% % % % % % %     Omega = randn(t, k);
% % % % % % %     Y1 = Ac * Omega;
% % % % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % % % %     
% % % % % % %     Y2 = A' * Omega_r; % 全矩阵乘法 A^T * Omega_r
% % % % % % %     [Omega_c, R_hat] = qr(Y2, 0);
% % % % % % %     
% % % % % % %     A_Om_c = A * Omega_c;
% % % % % % %     AT_Om_r_T = Y2';
% % % % % % %     A_hat = A_Om_c * (pinv(R_hat') * AT_Om_r_T);
% % % % % % % end
% % % % % % % 
% % % % % % % % 4. Two-Pass Subsampling GN-c (Algorithm 4-2)
% % % % % % % function A_hat = algo_twopass_gn_c(A, k, t)
% % % % % % %     [~, n] = size(A);
% % % % % % %     t = min(t, n);
% % % % % % %     col_idx = randperm(n, t);
% % % % % % %     Ac = A(:, col_idx);
% % % % % % %     
% % % % % % %     Omega = randn(t, k);
% % % % % % %     Y1 = Ac * Omega;
% % % % % % %     [Omega_r, ~] = qr(Y1, 0);
% % % % % % %     
% % % % % % %     Y2_sub = Ac' * Omega_r; % 仅使用子矩阵 A_c^T * Omega_r
% % % % % % %     [Omega_c, R_hat] = qr(Y2_sub, 0);
% % % % % % %     
% % % % % % %     Ac_Om_c = Ac * Omega_c; % Omega_c 为 t x k 维
% % % % % % %     Y2_full = A' * Omega_r;
% % % % % % %     AT_Om_r_T = Y2_full';
% % % % % % %     A_hat = Ac_Om_c * (pinv(R_hat') * AT_Om_r_T);
% % % % % % % end
% % % % % % % 
% % % % % % % % 5. Row-Aware Randomized SVD (R-RSVD)
% % % % % % % function A_hat = algo_row_aware_rsvd(A, k, p)
% % % % % % %     if nargin < 3, p = 5; end
% % % % % % %     [m, ~] = size(A);
% % % % % % %     l = k + p;
% % % % % % %     
% % % % % % %     Omega = randn(m, l);
% % % % % % %     Y = A' * Omega;
% % % % % % %     [P, ~] = qr(Y, 0);
% % % % % % %     
% % % % % % %     Z = A * P;
% % % % % % %     [Q, ~] = qr(Z, 0);
% % % % % % %     
% % % % % % %     B = Q' * A;
% % % % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % % % %     U = Q * U_tilde;
% % % % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % % % end
% % % % % % % 
% % % % % % % % 6. Subsampled Row-Aware Randomized SVD (Rsub-RSVD)
% % % % % % % function A_hat = algo_subsampled_row_aware_rsvd(A, k, s, p)
% % % % % % %     if nargin < 4, p = 5; end
% % % % % % %     [m, ~] = size(A);
% % % % % % %     l = k + p;
% % % % % % %     
% % % % % % %     s = min(s, m);
% % % % % % %     idx = randperm(m, s);
% % % % % % %     A_sub_rows = A(idx, :);
% % % % % % %     
% % % % % % %     Omega = randn(s, l);
% % % % % % %     Y = A_sub_rows' * Omega;
% % % % % % %     [P, ~] = qr(Y, 0);
% % % % % % %     
% % % % % % %     Z = A * P;
% % % % % % %     [Q, ~] = qr(Z, 0);
% % % % % % %     
% % % % % % %     B = Q' * A;
% % % % % % %     [U_tilde, S, V] = svd(B, 'econ');
% % % % % % %     U = Q * U_tilde;
% % % % % % %     A_hat = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
% % % % % % % end