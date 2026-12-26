% =========================================================================
% 数值试验：对比 Optimal SVD、Classical rSVD 与多种 GN-c 变体算法
% 包含：定量报表、3x3 布局联合展示（7幅图像 + 2幅收敛曲线）、600 DPI 高清自动保存
% 适配环境：MATLAB 2022 (R2022a / R2022b 及更新版本)
% =========================================================================
clear; clc; close all;

% 1. 获取测试图像（从桌面加载机械差速器高频图像）
desktopPath = fullfile(getenv('HOME'), 'Desktop');
img_name = fullfile(desktopPath, 'Diff_gear-grayscale.jpg');
try
    A = imread(img_name);
    if size(A, 3) == 3
        A = rgb2gray(A); % 若为彩色则转为灰度图
    end
    A = im2double(A);
    fprintf('成功加载真实高频测试图像: %s (分辨率: %d x %d)\n', img_name, size(A,1), size(A,2));
catch
    % 降级兜底方案：若未找到则自动生成合成低秩矩阵
    m = 512; n = 512;
    [X, Y] = meshgrid(linspace(-3, 3, n), linspace(-3, 3, m));
    base = exp(-(X.^2 + Y.^2)/2) + 0.5 * cos(X) .* sin(Y);
    texture = 0.2 * sin(5 * X .* Y) + 0.05 * randn(m, n);
    A = base + texture;
    A = (A - min(A(:))) / (max(A(:)) - min(A(:)));
    disp('未在桌面找到该图片，已自动生成合成低秩测试矩阵。');
end
[m, n] = size(A);

% 2. 设定算法核心参数
k = 80;   % 目标低秩 (Target Rank)
l = 2;    % 过采样参数 (Oversampling Parameter for rSVD)
s = k + l;% 草图矩阵维数
t = 300;  % 子采样参数 (Subsampling Parameter for Subsampled GN-c)
fprintf('----------------------------------------------------\n');
fprintf('图像分辨率: %d x %d | 目标秩 k = %d | 子采样 t = %d\n', m, n, k, t);
fprintf('----------------------------------------------------\n\n');

% =========================================================================
% 3. 核心算法实现 (单次运行基准)
% =========================================================================
% [Algorithm 1] Optimal Truncated SVD
tic;
[U_opt, S_opt, V_opt] = svd(A, 'econ');
A_opt = U_opt(:, 1:k) * S_opt(1:k, 1:k) * V_opt(:, 1:k)';
time_opt = toc;

% [Algorithm 2] Classical rSVD
tic;
Omega_c = randn(n, s);
Y = A * Omega_c;
[Q, ~] = qr(Y, 'econ');
B = Q' * A;
[U_tilde, S_tilde, V_tilde] = svd(B, 'econ');
U_rsvd = Q * U_tilde;
A_rsvd = U_rsvd(:, 1:k) * S_tilde(1:k, 1:k) * V_tilde(:, 1:k)';
time_rsvd = toc;

% [Algorithm 3] GN-c
tic;
A_gnc = algo_gn_c(A, k);
time_gnc = toc;

% [Algorithm 4] Primary-Subsampled One-Pass GN-c (PS-GN-c)
tic;
A_ps_gnc = algo_ps_gn_c(A, k, t);
time_ps_gnc = toc;

% [Algorithm 5] Secondary-Subsampled One-Pass GN-c (SS-GN-c)
tic;
A_ss_gnc = algo_ss_gn_c(A, k, t);
time_ss_gnc = toc;

% [Algorithm 6] Two-Pass Subsampling GN-c (TPS-GN-c)
tic;
A_tps_gnc = algo_tps_gn_c(A, k, t);
time_tps_gnc = toc;

% =========================================================================
% 4. 评估指标计算
% =========================================================================
A_opt_clip     = max(min(A_opt, 1), 0);
A_rsvd_clip    = max(min(A_rsvd, 1), 0);
A_gnc_clip     = max(min(A_gnc, 1), 0);
A_ps_gnc_clip  = max(min(A_ps_gnc, 1), 0);
A_ss_gnc_clip  = max(min(A_ss_gnc, 1), 0);
A_tps_gnc_clip = max(min(A_tps_gnc, 1), 0);

results = [
    struct('Name', 'TSVD',            'ErrF', norm(A - A_opt_clip, 'fro')/norm(A, 'fro'),     'PSNR', psnr(A_opt_clip, A, 1.0),     'SSIM', ssim(A_opt_clip, A),     'Time', time_opt,     'Img', A_opt_clip), ...
    struct('Name', 'rSVD',            'ErrF', norm(A - A_rsvd_clip, 'fro')/norm(A, 'fro'),    'PSNR', psnr(A_rsvd_clip, A, 1.0),    'SSIM', ssim(A_rsvd_clip, A),    'Time', time_rsvd,    'Img', A_rsvd_clip), ...
    struct('Name', 'gNc',            'ErrF', norm(A - A_gnc_clip, 'fro')/norm(A, 'fro'),     'PSNR', psnr(A_gnc_clip, A, 1.0),     'SSIM', ssim(A_gnc_clip, A),     'Time', time_gnc,     'Img', A_gnc_clip), ...
    struct('Name', 'psgNc',         'ErrF', norm(A - A_ps_gnc_clip, 'fro')/norm(A, 'fro'),  'PSNR', psnr(A_ps_gnc_clip, A, 1.0),  'SSIM', ssim(A_ps_gnc_clip, A),  'Time', time_ps_gnc,  'Img', A_ps_gnc_clip), ...
    struct('Name', 'ssgNc',         'ErrF', norm(A - A_ss_gnc_clip, 'fro')/norm(A, 'fro'),  'PSNR', psnr(A_ss_gnc_clip, A, 1.0),  'SSIM', ssim(A_ss_gnc_clip, A),  'Time', time_ss_gnc,  'Img', A_ss_gnc_clip), ...
    struct('Name', 'sgNc',        'ErrF', norm(A - A_tps_gnc_clip, 'fro')/norm(A, 'fro'), 'PSNR', psnr(A_tps_gnc_clip, A, 1.0), 'SSIM', ssim(A_tps_gnc_clip, A), 'Time', time_tps_gnc, 'Img', A_tps_gnc_clip)
];

% =========================================================================
% 5. 打印对比报表
% =========================================================================
fprintf('%-18s | %-14s | %-10s | %-8s | %-10s\n', 'Algorithm', 'Frobenius Err', 'PSNR (dB)', 'SSIM', 'Time (s)');
fprintf('--------------------------------------------------------------------\n');
for i = 1:length(results)
    fprintf('%-18s | %.4e     | %.2f       | %.4f   | %.4f\n', ...
        results(i).Name, results(i).ErrF, results(i).PSNR, results(i).SSIM, results(i).Time);
end
fprintf('--------------------------------------------------------------------\n');

% =========================================================================
% 6. 计算多秩 (Target Rank k) 下的收敛数据
% =========================================================================
rank_list = 15 : 10 : 80;
num_ranks = length(rank_list);
alg_names = {'TSVD', 'rSVD', 'gNc', 'psgNc', 'ssgNc', 'sgNc'};
num_algs  = length(alg_names);
psnr_matrix = zeros(num_algs, num_ranks);
ssim_matrix = zeros(num_algs, num_ranks);

for idx = 1:num_ranks
    rk = rank_list(idx);
    sk = rk + l;
    
    [Ut, St, Vt] = svd(A, 'econ');
    A_approx_k{1} = max(min(Ut(:,1:rk) * St(1:rk,1:rk) * Vt(:,1:rk)', 1), 0);
    
    Om_c = randn(n, sk); [Q_tmp, ~] = qr(A * Om_c, 'econ');
    [Ut, St, Vt] = svd(Q_tmp' * A, 'econ');
    A_approx_k{2} = max(min(Q_tmp * Ut(:,1:rk) * St(1:rk,1:rk) * Vt(:,1:rk)', 1), 0);
    
    A_approx_k{3} = max(min(algo_gn_c(A, rk), 1), 0);
    A_approx_k{4} = max(min(algo_ps_gn_c(A, rk, t), 1), 0);
    A_approx_k{5} = max(min(algo_ss_gn_c(A, rk, t), 1), 0);
    A_approx_k{6} = max(min(algo_tps_gn_c(A, rk, t), 1), 0);
    
    for i = 1:num_algs
        psnr_matrix(i, idx) = psnr(A_approx_k{i}, A, 1.0);
        ssim_matrix(i, idx) = ssim(A_approx_k{i}, A);
    end
end

% =========================================================================
% 7. 3x3 网格联合绘图与 600 DPI 高清导出
% =========================================================================
fig = figure('Name', 'Unified Subspace Algorithm Performance Comprehensive Analysis', ...
             'Position', [50, 50, 1400, 1400], 'Color', 'white');

% 设定为 3 行 3 列 (3x3) 的紧凑布局
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% ------------------- 前 7 格 (Tile 1~7)：图像重建效果对比 -------------------
% Grid (1): 原始图像
nexttile(tl, 1);
imshow(A);
title('Original Image', 'FontSize', 11, 'FontWeight', 'bold');

% Grid (2~7): 6 种算法对比图
for res_idx = 1:length(results)
    nexttile(tl, res_idx + 1);
    imshow(results(res_idx).Img);
    title(sprintf('%s\nPSNR: %.2f dB | SSIM: %.4f | Time: %.4fs', ...
          results(res_idx).Name, results(res_idx).PSNR, results(res_idx).SSIM, results(res_idx).Time), ...
          'FontSize', 9.5, 'FontWeight', 'bold');
end

% ------------------- 后 2 格 (Tile 8~9)：适应图像长宽比例的性能分析曲线 -------------------
% Grid (8): PSNR 曲线
nexttile(tl, 8);
plot(rank_list, psnr_matrix', '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
grid on; 
xlim([min(rank_list), max(rank_list)]); % 收紧 X 轴以消除多余留白
pbaspect([n, m, 1]); % 强制图框长宽比与原始图像 (m x n) 保持严格一致
xlabel('Target Rank ($k$)', 'Interpreter', 'latex', 'FontSize', 10); 
ylabel('PSNR (dB)', 'FontSize', 10);
legend(alg_names, 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 8);
title('Pixel Distortion (PSNR vs. Target Rank)', 'FontSize', 11, 'FontWeight', 'bold');

% Grid (9): SSIM 曲线
nexttile(tl, 9);
plot(rank_list, ssim_matrix', '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
grid on; 
xlim([min(rank_list), max(rank_list)]); % 收紧 X 轴以消除多余留白
pbaspect([n, m, 1]); % 强制图框长宽比与原始图像 (m x n) 保持严格一致
xlabel('Target Rank ($k$)', 'Interpreter', 'latex', 'FontSize', 10); 
ylabel('SSIM', 'FontSize', 10);
legend(alg_names, 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 8);
title('Structural Fidelity (SSIM vs. Target Rank)', 'FontSize', 11, 'FontWeight', 'bold');

% ------------------- 自动导出 600 DPI 超高分辨率图片 -------------------
output_filename = 'SVD_GNc_Unified_Analysis_3x3_600DPI.png';
exportgraphics(fig, output_filename, 'Resolution', 600);
fprintf('绘图完成！3x3 紧凑布局大图已按 600 DPI 保存至: %s\n', output_filename);

% =========================================================================
% 8. 算法子函数定义区
% =========================================================================
function A_hat = algo_gn_c(A, k)
    [~, n] = size(A);
    Omega = randn(n, k);
    Y1 = A * Omega;
    [Omega_r, ~] = qr(Y1, 0);
    Y2 = A' * Omega_r;
    [Omega_c, R_hat] = qr(Y2, 0);
    A_Om_c = A * Omega_c;
    W = pinv(R_hat') * Y2';
    A_hat = A_Om_c * W;
end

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
        W = pinv(R_hat') * Z';
        A_hat = (A * Psi) * W;
    else
        t = min(t, m);
        row_idx = randperm(m, t);
        As = A(row_idx, :);
        Omega = randn(t, k);
        X = As' * Omega;
        [Phi, ~] = qr(X, 0);
        Z = A * Phi;
        [Psi, R_hat] = qr(Z, 0);
        W = Z * pinv(R_hat);
        A_hat = W * (A' * Psi)';
    end
end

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
        W = pinv(R_hat') * Z';
        A_hat = (As * Psi) * W;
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
        W = Z * pinv(R_hat);
        V = As_rows' * Psi;
        A_hat = W * V';
    end
end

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
        W = pinv(R_hat') * Z';
        A_hat = (As * Psi) * W;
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
        W = Z * pinv(R_hat);
        V = As_rows' * Psi;
        A_hat = W * V';
    end
end
% 
% 
% 
% 
% % % =========================================================================
% % % 数值试验：对比 Optimal SVD、Classical rSVD 与多种 GN-c 变体算法
% % % 包含：定量报表、3x3 紧凑图像重建对比（含用时）、多秩收敛曲线、算法计算用时对比
% % % 适配环境：MATLAB 2022 (R2022a / R2022b 及更新版本)
% % % =========================================================================
% % 
% % clear; clc; close all;
% % 
% % % 1. 获取测试图像（从桌面加载机械差速器高频图像）
% % desktopPath = fullfile(getenv('HOME'), 'Desktop');
% % img_name = fullfile(desktopPath, 'Diff_gear-grayscale.jpg');
% % 
% % try
% %     A = imread(img_name);
% %     if size(A, 3) == 3
% %         A = rgb2gray(A); % 若为彩色则转为灰度图
% %     end
% %     A = im2double(A);
% %     fprintf('成功加载真实高频测试图像: %s (分辨率: %d x %d)\n', img_name, size(A,1), size(A,2));
% % catch
% %     % 降级兜底方案：若未找到则自动生成合成低秩矩阵
% %     m = 512; n = 512;
% %     [X, Y] = meshgrid(linspace(-3, 3, n), linspace(-3, 3, m));
% %     base = exp(-(X.^2 + Y.^2)/2) + 0.5 * cos(X) .* sin(Y);
% %     texture = 0.2 * sin(5 * X .* Y) + 0.05 * randn(m, n);
% %     A = base + texture;
% %     A = (A - min(A(:))) / (max(A(:)) - min(A(:)));
% %     disp('未在桌面找到该图片，已自动生成合成低秩测试矩阵。');
% % end
% % 
% % [m, n] = size(A);
% % 
% % % 2. 设定算法核心参数
% % k = 80;   % 目标低秩 (Target Rank)
% % l = 2;    % 过采样参数 (Oversampling Parameter for rSVD)
% % s = k + l;% 草图矩阵维数
% % t = 300;  % 子采样参数 (Subsampling Parameter for Subsampled GN-c)
% % 
% % fprintf('----------------------------------------------------\n');
% % fprintf('图像分辨率: %d x %d | 目标秩 k = %d | 子采样 t = %d\n', m, n, k, t);
% % fprintf('----------------------------------------------------\n\n');
% % 
% % % =========================================================================
% % % 3. 核心算法实现 (单次运行基准)
% % % =========================================================================
% % 
% % % [Algorithm 1] Optimal Truncated SVD (理论基准下界)
% % tic;
% % [U_opt, S_opt, V_opt] = svd(A, 'econ');
% % A_opt = U_opt(:, 1:k) * S_opt(1:k, 1:k) * V_opt(:, 1:k)';
% % time_opt = toc;
% % 
% % % [Algorithm 2] Classical rSVD (单边草图法)
% % tic;
% % Omega_c = randn(n, s);
% % Y = A * Omega_c;
% % [Q, ~] = qr(Y, 'econ');
% % B = Q' * A;
% % [U_tilde, S_tilde, V_tilde] = svd(B, 'econ');
% % U_rsvd = Q * U_tilde;
% % A_rsvd = U_rsvd(:, 1:k) * S_tilde(1:k, 1:k) * V_tilde(:, 1:k)';
% % time_rsvd = toc;
% % 
% % % [Algorithm 3] GN-c (Algorithm 3-2)
% % tic;
% % A_gnc = algo_gn_c(A, k);
% % time_gnc = toc;
% % 
% % % [Algorithm 4] Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % tic;
% % A_ps_gnc = algo_ps_gn_c(A, k, t);
% % time_ps_gnc = toc;
% % 
% % % [Algorithm 5] Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % tic;
% % A_ss_gnc = algo_ss_gn_c(A, k, t);
% % time_ss_gnc = toc;
% % 
% % % [Algorithm 6] Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % tic;
% % A_tps_gnc = algo_tps_gn_c(A, k, t);
% % time_tps_gnc = toc;
% % 
% % % =========================================================================
% % % 4. 评估指标计算 (使用行向量一次性构造结构体数组)
% % % =========================================================================
% % A_opt_clip     = max(min(A_opt, 1), 0);
% % A_rsvd_clip    = max(min(A_rsvd, 1), 0);
% % A_gnc_clip     = max(min(A_gnc, 1), 0);
% % A_ps_gnc_clip  = max(min(A_ps_gnc, 1), 0);
% % A_ss_gnc_clip  = max(min(A_ss_gnc, 1), 0);
% % A_tps_gnc_clip = max(min(A_tps_gnc, 1), 0);
% % 
% % results = [
% %     struct('Name', 'Optimal SVD',     'ErrF', norm(A - A_opt_clip, 'fro')/norm(A, 'fro'),     'PSNR', psnr(A_opt_clip, A, 1.0),     'SSIM', ssim(A_opt_clip, A),     'Time', time_opt,     'Img', A_opt_clip), ...
% %     struct('Name', 'Classical rSVD',  'ErrF', norm(A - A_rsvd_clip, 'fro')/norm(A, 'fro'),    'PSNR', psnr(A_rsvd_clip, A, 1.0),    'SSIM', ssim(A_rsvd_clip, A),    'Time', time_rsvd,    'Img', A_rsvd_clip), ...
% %     struct('Name', 'GN-c',            'ErrF', norm(A - A_gnc_clip, 'fro')/norm(A, 'fro'),     'PSNR', psnr(A_gnc_clip, A, 1.0),     'SSIM', ssim(A_gnc_clip, A),     'Time', time_gnc,     'Img', A_gnc_clip), ...
% %     struct('Name', 'PS-GN-c',         'ErrF', norm(A - A_ps_gnc_clip, 'fro')/norm(A, 'fro'),  'PSNR', psnr(A_ps_gnc_clip, A, 1.0),  'SSIM', ssim(A_ps_gnc_clip, A),  'Time', time_ps_gnc,  'Img', A_ps_gnc_clip), ...
% %     struct('Name', 'SS-GN-c',         'ErrF', norm(A - A_ss_gnc_clip, 'fro')/norm(A, 'fro'),  'PSNR', psnr(A_ss_gnc_clip, A, 1.0),  'SSIM', ssim(A_ss_gnc_clip, A),  'Time', time_ss_gnc,  'Img', A_ss_gnc_clip), ...
% %     struct('Name', 'TPS-GN-c',        'ErrF', norm(A - A_tps_gnc_clip, 'fro')/norm(A, 'fro'), 'PSNR', psnr(A_tps_gnc_clip, A, 1.0), 'SSIM', ssim(A_tps_gnc_clip, A), 'Time', time_tps_gnc, 'Img', A_tps_gnc_clip)
% % ];
% % 
% % % =========================================================================
% % % 5. 打印对比报表
% % % =========================================================================
% % fprintf('%-18s | %-14s | %-10s | %-8s | %-10s\n', 'Algorithm', 'Frobenius Err', 'PSNR (dB)', 'SSIM', 'Time (s)');
% % fprintf('--------------------------------------------------------------------\n');
% % for i = 1:length(results)
% %     fprintf('%-18s | %.4e     | %.2f       | %.4f   | %.4f\n', ...
% %         results(i).Name, results(i).ErrF, results(i).PSNR, results(i).SSIM, results(i).Time);
% % end
% % fprintf('--------------------------------------------------------------------\n');
% % 
% % % =========================================================================
% % % 6. 绘图展示 1：生成 3x3 紧凑图像重建效果对比窗口（含 PSNR、SSIM、用时、放大字号）
% % % =========================================================================
% % figure('Position', [50, 50, 1200, 1100], 'Color', 'white');
% % rows = 3; cols = 3;
% % margin_l = 0.04; margin_r = 0.04; margin_t = 0.04; margin_b = 0.04;
% % gap_x = 0.015; gap_y = 0.045; % 调节间距更紧凑
% % 
% % width = (1 - margin_l - margin_r - (cols-1)*gap_x) / cols;
% % height = (1 - margin_t - margin_b - (rows-1)*gap_y) / rows;
% % get_pos = @(r, c) [margin_l + (c-1)*(width + gap_x), ...
% %                    1 - margin_t - r*height - (r-1)*gap_y, ...
% %                    width, height];
% % 
% % for idx = 1:9
% %     r = floor((idx - 1) / cols) + 1;
% %     c = mod(idx - 1, cols) + 1;
% %     
% %     axes('Position', get_pos(r, c));
% %     
% %     if idx == 1
% %         imshow(A);
% %         title('Original Image', 'FontSize', 12, 'FontWeight', 'bold');
% %     elseif idx >= 2 && idx <= 7
% %         res_idx = idx - 1;
% %         imshow(results(res_idx).Img);
% %         % 将 PSNR、SSIM、Time 放在一起展示，字号加大并加粗
% %         title(sprintf('%s\nPSNR: %.2f dB  |  SSIM: %.4f  |  Time: %.4fs', ...
% %               results(res_idx).Name, results(res_idx).PSNR, results(res_idx).SSIM, results(res_idx).Time), ...
% %               'FontSize', 10, 'FontWeight', 'bold');
% %     elseif idx == 8
% %         axis off;
% %         text(0.05, 0.5, {'Reconstruction Summary:', ...
% %                         sprintf('• Target Rank k = %d', k), ...
% %                         sprintf('• Oversampling l = %d', l), ...
% %                         sprintf('• Subsampling t = %d', t)}, ...
% %                         'FontSize', 11, 'Interpreter', 'none', 'FontWeight', 'bold');
% %     elseif idx == 9
% %         axis off;
% %         text(0.05, 0.5, {'• Visual comparison of 6 algorithms', ...
% %                         sprintf('• Gear dataset (Res: %dx%d)', m, n), ...
% %                         '• Compact 3x3 layout with Timing'}, ...
% %                         'FontSize', 11, 'Interpreter', 'none', 'FontWeight', 'bold');
% %     end
% % end
% % 
% % % =========================================================================
% % % 7. 扩展分析 1：包含所有算法的不同目标秩 k 下的 PSNR 与 SSIM 收敛曲线
% % % =========================================================================
% % rank_list = 15 : 10 : 55;
% % num_ranks = length(rank_list);
% % alg_names = {'Optimal SVD', 'Classical rSVD', 'GN-c', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % num_algs  = length(alg_names);
% % 
% % psnr_matrix = zeros(num_algs, num_ranks);
% % ssim_matrix = zeros(num_algs, num_ranks);
% % 
% % for idx = 1:num_ranks
% %     rk = rank_list(idx);
% %     sk = rk + l;
% %     
% %     % 1. Optimal SVD
% %     [Ut, St, Vt] = svd(A, 'econ');
% %     A_approx_k{1} = max(min(Ut(:,1:rk) * St(1:rk,1:rk) * Vt(:,1:rk)', 1), 0);
% %     
% %     % 2. Classical rSVD
% %     Om_c = randn(n, sk); [Q_tmp, ~] = qr(A * Om_c, 'econ');
% %     [Ut, St, Vt] = svd(Q_tmp' * A, 'econ');
% %     A_approx_k{2} = max(min(Q_tmp * Ut(:,1:rk) * St(1:rk,1:rk) * Vt(:,1:rk)', 1), 0);
% %     
% %     % 3. GN-c
% %     A_approx_k{3} = max(min(algo_gn_c(A, rk), 1), 0);
% %     
% %     % 4. PS-GN-c
% %     A_approx_k{4} = max(min(algo_ps_gn_c(A, rk, t), 1), 0);
% %     
% %     % 5. SS-GN-c
% %     A_approx_k{5} = max(min(algo_ss_gn_c(A, rk, t), 1), 0);
% %     
% %     % 6. TPS-GN-c
% %     A_approx_k{6} = max(min(algo_tps_gn_c(A, rk, t), 1), 0);
% %     
% %     % 计算当前秩下所有算法的指标
% %     for i = 1:num_algs
% %         psnr_matrix(i, idx) = psnr(A_approx_k{i}, A, 1.0);
% %         ssim_matrix(i, idx) = ssim(A_approx_k{i}, A);
% %     end
% % end
% % 
% % figure('Position', [100, 100, 1300, 500], 'Color', 'white');
% % subplot(1, 2, 1);
% % plot(rank_list, psnr_matrix', '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
% % grid on; xlabel('Target Rank ($k$)', 'Interpreter', 'latex'); ylabel('PSNR (dB)');
% % legend(alg_names, 'Location', 'southeast', 'Interpreter', 'none');
% % title('Pixel Distortion (PSNR vs. Target Rank)');
% % 
% % subplot(1, 2, 2);
% % plot(rank_list, ssim_matrix', '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
% % grid on; xlabel('Target Rank ($k$)', 'Interpreter', 'latex'); ylabel('SSIM');
% % legend(alg_names, 'Location', 'southeast', 'Interpreter', 'none');
% % title('Structural Fidelity (SSIM vs. Target Rank)');
% % 
% % % =========================================================================
% % % 8. 扩展分析 2：各算法计算用时对比柱状图 (Execution Time Comparison)
% % % =========================================================================
% % % alg_names_time = {results.Name};
% % % alg_times = [results.Time];
% % % 
% % % figure('Position', [150, 150, 850, 480], 'Color', 'white');
% % % b = bar(alg_times, 'FaceColor', [0.2, 0.5, 0.7]);
% % % grid on;
% % % set(gca, 'XTickLabel', alg_names_time, 'XTickLabelRotation', 10, 'FontSize', 10);
% % % ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% % % title('Algorithm Computational Efficiency Comparison', 'FontSize', 12, 'FontWeight', 'bold');
% % 
% % % 在柱状图上方标注具体用时数值
% % % for i = 1:length(alg_times)
% % %     text(i, alg_times(i) + max(alg_times)*0.03, sprintf('%.4fs', alg_times(i)), ...
% % %         'HorizontalAlignment', 'center', 'FontSize', 9, 'FontWeight', 'bold');
% % % end
% % 
% % % =========================================================================
% % % 9. 算法子函数定义区
% % % =========================================================================
% % 
% % % 2. GN-c (Algorithm 3-2)
% % function A_hat = algo_gn_c(A, k)
% %     [~, n] = size(A);
% %     Omega = randn(n, k);
% %     Y1 = A * Omega;
% %     [Omega_r, ~] = qr(Y1, 0);
% %     Y2 = A' * Omega_r;
% %     [Omega_c, R_hat] = qr(Y2, 0);
% %     A_Om_c = A * Omega_c;
% %     W = pinv(R_hat') * Y2';
% %     A_hat = A_Om_c * W;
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
% %         W = pinv(R_hat') * Z';
% %         A_hat = (A * Psi) * W;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As = A(row_idx, :);
% %         Omega = randn(t, k);
% %         X = As' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Z = A * Phi;
% %         [Psi, R_hat] = qr(Z, 0);
% %         W = Z * pinv(R_hat);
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
% %         Z = A' * Phi;
% %         W = pinv(R_hat') * Z';
% %         A_hat = (As * Psi) * W;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As_rows = A(row_idx, :);
% %         Omega = randn(m, k);
% %         X = A' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As_rows * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi;
% %         W = Z * pinv(R_hat);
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
% %         Z = A' * Phi;
% %         W = pinv(R_hat') * Z';
% %         A_hat = (As * Psi) * W;
% %     else
% %         t = min(t, m);
% %         row_idx = randperm(m, t);
% %         As_rows = A(row_idx, :);
% %         Omega = randn(t, k);
% %         X = As_rows' * Omega;
% %         [Phi, ~] = qr(X, 0);
% %         Y = As_rows * Phi;
% %         [Psi, R_hat] = qr(Y, 0);
% %         Z = A * Phi;
% %         W = Z * pinv(R_hat);
% %         V = As_rows' * Psi;
% %         A_hat = W * V';
% %     end
% % end
% % 
% % 
% % 
% % 
% % % % =========================================================================
% % % % 数值试验：对比 Optimal SVD、Classical rSVD 与多种 GN-c 变体算法
% % % % 包含：定量报表、3x3 图像重建对比、多秩收敛曲线、算法计算用时对比
% % % % 适配环境：MATLAB 2022 (R2022a / R2022b 及更新版本)
% % % % =========================================================================
% % % 
% % % clear; clc; close all;
% % % 
% % % % 1. 获取测试图像（从桌面加载机械差速器高频图像）
% % % desktopPath = fullfile(getenv('HOME'), 'Desktop');
% % % img_name = fullfile(desktopPath, 'Diff_gear-grayscale.jpg');
% % % 
% % % try
% % %     A = imread(img_name);
% % %     if size(A, 3) == 3
% % %         A = rgb2gray(A); % 若为彩色则转为灰度图
% % %     end
% % %     A = im2double(A);
% % %     fprintf('成功加载真实高频测试图像: %s (分辨率: %d x %d)\n', img_name, size(A,1), size(A,2));
% % % catch
% % %     % 降级兜底方案：若未找到则自动生成合成低秩矩阵
% % %     m = 512; n = 512;
% % %     [X, Y] = meshgrid(linspace(-3, 3, n), linspace(-3, 3, m));
% % %     base = exp(-(X.^2 + Y.^2)/2) + 0.5 * cos(X) .* sin(Y);
% % %     texture = 0.2 * sin(5 * X .* Y) + 0.05 * randn(m, n);
% % %     A = base + texture;
% % %     A = (A - min(A(:))) / (max(A(:)) - min(A(:)));
% % %     disp('未在桌面找到该图片，已自动生成合成低秩测试矩阵。');
% % % end
% % % 
% % % [m, n] = size(A);
% % % 
% % % % 2. 设定算法核心参数
% % % k = 80;   % 目标低秩 (Target Rank)
% % % l = 2;    % 过采样参数 (Oversampling Parameter for rSVD)
% % % s = k + l;% 草图矩阵维数
% % % t = 300;  % 子采样参数 (Subsampling Parameter for Subsampled GN-c)
% % % 
% % % fprintf('----------------------------------------------------\n');
% % % fprintf('图像分辨率: %d x %d | 目标秩 k = %d | 子采样 t = %d\n', m, n, k, t);
% % % fprintf('----------------------------------------------------\n\n');
% % % 
% % % % =========================================================================
% % % % 3. 核心算法实现 (单次运行基准)
% % % % =========================================================================
% % % 
% % % % [Algorithm 1] Optimal Truncated SVD (理论基准下界)
% % % tic;
% % % [U_opt, S_opt, V_opt] = svd(A, 'econ');
% % % A_opt = U_opt(:, 1:k) * S_opt(1:k, 1:k) * V_opt(:, 1:k)';
% % % time_opt = toc;
% % % 
% % % % [Algorithm 2] Classical rSVD (单边草图法)
% % % tic;
% % % Omega_c = randn(n, s);
% % % Y = A * Omega_c;
% % % [Q, ~] = qr(Y, 'econ');
% % % B = Q' * A;
% % % [U_tilde, S_tilde, V_tilde] = svd(B, 'econ');
% % % U_rsvd = Q * U_tilde;
% % % A_rsvd = U_rsvd(:, 1:k) * S_tilde(1:k, 1:k) * V_tilde(:, 1:k)';
% % % time_rsvd = toc;
% % % 
% % % % [Algorithm 3] GN-c (Algorithm 3-2)
% % % tic;
% % % A_gnc = algo_gn_c(A, k);
% % % time_gnc = toc;
% % % 
% % % % [Algorithm 4] Primary-Subsampled One-Pass GN-c (PS-GN-c, Alg 4-1)
% % % tic;
% % % A_ps_gnc = algo_ps_gn_c(A, k, t);
% % % time_ps_gnc = toc;
% % % 
% % % % [Algorithm 5] Secondary-Subsampled One-Pass GN-c (SS-GN-c, Alg 4-2)
% % % tic;
% % % A_ss_gnc = algo_ss_gn_c(A, k, t);
% % % time_ss_gnc = toc;
% % % 
% % % % [Algorithm 6] Two-Pass Subsampling GN-c (TPS-GN-c, Alg 4-3)
% % % tic;
% % % A_tps_gnc = algo_tps_gn_c(A, k, t);
% % % time_tps_gnc = toc;
% % % 
% % % % =========================================================================
% % % % 4. 评估指标计算 (使用行向量一次性构造结构体数组)
% % % % =========================================================================
% % % A_opt_clip     = max(min(A_opt, 1), 0);
% % % A_rsvd_clip    = max(min(A_rsvd, 1), 0);
% % % A_gnc_clip     = max(min(A_gnc, 1), 0);
% % % A_ps_gnc_clip  = max(min(A_ps_gnc, 1), 0);
% % % A_ss_gnc_clip  = max(min(A_ss_gnc, 1), 0);
% % % A_tps_gnc_clip = max(min(A_tps_gnc, 1), 0);
% % % 
% % % results = [
% % %     struct('Name', 'Optimal SVD',     'ErrF', norm(A - A_opt_clip, 'fro')/norm(A, 'fro'),     'PSNR', psnr(A_opt_clip, A, 1.0),     'SSIM', ssim(A_opt_clip, A),     'Time', time_opt,     'Img', A_opt_clip), ...
% % %     struct('Name', 'Classical rSVD',  'ErrF', norm(A - A_rsvd_clip, 'fro')/norm(A, 'fro'),    'PSNR', psnr(A_rsvd_clip, A, 1.0),    'SSIM', ssim(A_rsvd_clip, A),    'Time', time_rsvd,    'Img', A_rsvd_clip), ...
% % %     struct('Name', 'GN-c',            'ErrF', norm(A - A_gnc_clip, 'fro')/norm(A, 'fro'),     'PSNR', psnr(A_gnc_clip, A, 1.0),     'SSIM', ssim(A_gnc_clip, A),     'Time', time_gnc,     'Img', A_gnc_clip), ...
% % %     struct('Name', 'PS-GN-c',         'ErrF', norm(A - A_ps_gnc_clip, 'fro')/norm(A, 'fro'),  'PSNR', psnr(A_ps_gnc_clip, A, 1.0),  'SSIM', ssim(A_ps_gnc_clip, A),  'Time', time_ps_gnc,  'Img', A_ps_gnc_clip), ...
% % %     struct('Name', 'SS-GN-c',         'ErrF', norm(A - A_ss_gnc_clip, 'fro')/norm(A, 'fro'),  'PSNR', psnr(A_ss_gnc_clip, A, 1.0),  'SSIM', ssim(A_ss_gnc_clip, A),  'Time', time_ss_gnc,  'Img', A_ss_gnc_clip), ...
% % %     struct('Name', 'TPS-GN-c',        'ErrF', norm(A - A_tps_gnc_clip, 'fro')/norm(A, 'fro'), 'PSNR', psnr(A_tps_gnc_clip, A, 1.0), 'SSIM', ssim(A_tps_gnc_clip, A), 'Time', time_tps_gnc, 'Img', A_tps_gnc_clip)
% % % ];
% % % 
% % % % =========================================================================
% % % % 5. 打印对比报表
% % % % =========================================================================
% % % fprintf('%-18s | %-14s | %-10s | %-8s | %-10s\n', 'Algorithm', 'Frobenius Err', 'PSNR (dB)', 'SSIM', 'Time (s)');
% % % fprintf('--------------------------------------------------------------------\n');
% % % for i = 1:length(results)
% % %     fprintf('%-18s | %.4e     | %.2f       | %.4f   | %.4f\n', ...
% % %         results(i).Name, results(i).ErrF, results(i).PSNR, results(i).SSIM, results(i).Time);
% % % end
% % % fprintf('--------------------------------------------------------------------\n');
% % % 
% % % % =========================================================================
% % % % 6. 绘图展示 1：生成 3x3 图像重建效果对比窗口（解决间隙过大问题）
% % % % =========================================================================
% % % figure('Position', [50, 50, 1400, 1200], 'Color', 'white');
% % % 
% % % subplot(3, 3, 1);
% % % imshow(A);
% % % title('Original Image', 'FontSize', 11, 'FontWeight', 'bold');
% % % 
% % % for i = 1:length(results)
% % %     subplot(3, 3, i+1);
% % %     imshow(results(i).Img);
% % %     title(sprintf('%s\nPSNR: %.2f dB | SSIM: %.4f', results(i).Name, results(i).PSNR, results(i).SSIM), ...
% % %           'FontSize', 9);
% % % end
% % % 
% % % % 利用 3x3 的剩余两个网格展示实验配置摘要
% % % subplot(3, 3, 8);
% % % axis off;
% % % text(0.1, 0.5, {'Reconstruction Summary:', ...
% % %                 sprintf('• Target Rank k = %d', k), ...
% % %                 sprintf('• Oversampling l = %d', l), ...
% % %                 sprintf('• Subsampling t = %d', t)}, ...
% % %                 'FontSize', 10, 'Interpreter', 'none');
% % % 
% % % subplot(3, 3, 9);
% % % axis off;
% % % text(0.1, 0.5, {'• Visual comparison of 6 algorithms', ...
% % %                 '• Evaluated on Gear dataset', ...
% % %                 '• Optimized 3x3 grid layout'}, ...
% % %                 'FontSize', 10, 'Interpreter', 'none');
% % % 
% % % % =========================================================================
% % % % 7. 扩展分析 1：包含所有算法的不同目标秩 k 下的 PSNR 与 SSIM 收敛曲线
% % % % =========================================================================
% % % rank_list = 15 : 10 : 55;
% % % num_ranks = length(rank_list);
% % % alg_names = {'Optimal SVD', 'Classical rSVD', 'GN-c', 'PS-GN-c', 'SS-GN-c', 'TPS-GN-c'};
% % % num_algs  = length(alg_names);
% % % 
% % % psnr_matrix = zeros(num_algs, num_ranks);
% % % ssim_matrix = zeros(num_algs, num_ranks);
% % % 
% % % for idx = 1:num_ranks
% % %     rk = rank_list(idx);
% % %     sk = rk + l;
% % %     
% % %     % 1. Optimal SVD
% % %     [Ut, St, Vt] = svd(A, 'econ');
% % %     A_approx_k{1} = max(min(Ut(:,1:rk) * St(1:rk,1:rk) * Vt(:,1:rk)', 1), 0);
% % %     
% % %     % 2. Classical rSVD
% % %     Om_c = randn(n, sk); [Q_tmp, ~] = qr(A * Om_c, 'econ');
% % %     [Ut, St, Vt] = svd(Q_tmp' * A, 'econ');
% % %     A_approx_k{2} = max(min(Q_tmp * Ut(:,1:rk) * St(1:rk,1:rk) * Vt(:,1:rk)', 1), 0);
% % %     
% % %     % 3. GN-c
% % %     A_approx_k{3} = max(min(algo_gn_c(A, rk), 1), 0);
% % %     
% % %     % 4. PS-GN-c
% % %     A_approx_k{4} = max(min(algo_ps_gn_c(A, rk, t), 1), 0);
% % %     
% % %     % 5. SS-GN-c
% % %     A_approx_k{5} = max(min(algo_ss_gn_c(A, rk, t), 1), 0);
% % %     
% % %     % 6. TPS-GN-c
% % %     A_approx_k{6} = max(min(algo_tps_gn_c(A, rk, t), 1), 0);
% % %     
% % %     % 计算当前秩下所有算法的指标
% % %     for i = 1:num_algs
% % %         psnr_matrix(i, idx) = psnr(A_approx_k{i}, A, 1.0);
% % %         ssim_matrix(i, idx) = ssim(A_approx_k{i}, A);
% % %     end
% % % end
% % % 
% % % figure('Position', [100, 100, 1300, 500], 'Color', 'white');
% % % subplot(1, 2, 1);
% % % plot(rank_list, psnr_matrix', '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
% % % grid on; xlabel('Target Rank ($k$)', 'Interpreter', 'latex'); ylabel('PSNR (dB)');
% % % legend(alg_names, 'Location', 'southeast', 'Interpreter', 'none');
% % % title('Pixel Distortion (PSNR vs. Target Rank)');
% % % 
% % % subplot(1, 2, 2);
% % % plot(rank_list, ssim_matrix', '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
% % % grid on; xlabel('Target Rank ($k$)', 'Interpreter', 'latex'); ylabel('SSIM');
% % % legend(alg_names, 'Location', 'southeast', 'Interpreter', 'none');
% % % title('Structural Fidelity (SSIM vs. Target Rank)');
% % % 
% % % % =========================================================================
% % % % 8. 扩展分析 2：各算法计算用时对比柱状图 (Execution Time Comparison)
% % % % =========================================================================
% % % alg_names_time = {results.Name};
% % % alg_times = [results.Time];
% % % 
% % % figure('Position', [150, 150, 850, 480], 'Color', 'white');
% % % b = bar(alg_times, 'FaceColor', [0.2, 0.5, 0.7]);
% % % grid on;
% % % set(gca, 'XTickLabel', alg_names_time, 'XTickLabelRotation', 10, 'FontSize', 10);
% % % ylabel('Execution Time (seconds)', 'FontSize', 11, 'FontWeight', 'bold');
% % % title('Algorithm Computational Efficiency Comparison', 'FontSize', 12, 'FontWeight', 'bold');
% % % 
% % % % 在柱状图上方标注具体用时数值
% % % for i = 1:length(alg_times)
% % %     text(i, alg_times(i) + max(alg_times)*0.03, sprintf('%.4fs', alg_times(i)), ...
% % %         'HorizontalAlignment', 'center', 'FontSize', 9, 'FontWeight', 'bold');
% % % end
% % % 
% % % 
% % % % =========================================================================
% % % % 9. 算法子函数定义区
% % % % =========================================================================
% % % 
% % % % 2. GN-c (Algorithm 3-2)
% % % function A_hat = algo_gn_c(A, k)
% % %     [~, n] = size(A);
% % %     Omega = randn(n, k);
% % %     Y1 = A * Omega;
% % %     [Omega_r, ~] = qr(Y1, 0);
% % %     Y2 = A' * Omega_r;
% % %     [Omega_c, R_hat] = qr(Y2, 0);
% % %     A_Om_c = A * Omega_c;
% % %     W = pinv(R_hat') * Y2';
% % %     A_hat = A_Om_c * W;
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
% % %         W = pinv(R_hat') * Z';
% % %         A_hat = (A * Psi) * W;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As = A(row_idx, :);
% % %         Omega = randn(t, k);
% % %         X = As' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Z = A * Phi;
% % %         [Psi, R_hat] = qr(Z, 0);
% % %         W = Z * pinv(R_hat);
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
% % %         Z = A' * Phi;
% % %         W = pinv(R_hat') * Z';
% % %         A_hat = (As * Psi) * W;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As_rows = A(row_idx, :);
% % %         Omega = randn(m, k);
% % %         X = A' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As_rows * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         Z = A * Phi;
% % %         W = Z * pinv(R_hat);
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
% % %         Z = A' * Phi;
% % %         W = pinv(R_hat') * Z';
% % %         A_hat = (As * Psi) * W;
% % %     else
% % %         t = min(t, m);
% % %         row_idx = randperm(m, t);
% % %         As_rows = A(row_idx, :);
% % %         Omega = randn(t, k);
% % %         X = As_rows' * Omega;
% % %         [Phi, ~] = qr(X, 0);
% % %         Y = As_rows * Phi;
% % %         [Psi, R_hat] = qr(Y, 0);
% % %         Z = A * Phi;
% % %         W = Z * pinv(R_hat);
% % %         V = As_rows' * Psi;
% % %         A_hat = W * V';
% % %     end
% % % end