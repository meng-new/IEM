clear; clc;

%% ================== 1. 参数设置 ==================
filename = 'F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_8_curr_0\wsp\wsp0.bin';      % 你的二进制文件名
grid_num = 1;               % 网格点数
min_k = 0.14;               % 起始波数
target_k_idx = 20;          % 你想观察第几个波数点的方向分布 (1~94)

% M4S 默认参数：24个方向，对应 0:15:345 度
theta_deg = 0:15:345;
theta_rad = deg2rad(theta_deg);
theta_plot = [theta_rad, theta_rad(1)]; % 闭合曲线

%% ================== 2. 读取二进制数据 ==================
if ~exist(filename, 'file')
    error('文件 %s 不存在，请检查路径。', filename);
end

fid = fopen(filename, 'rb');
data = fread(fid, 'single'); % M4S通常输出单精度浮点数
fclose(fid);

% 计算总波数点数 (总数 / 24方向 / 网格数)
wavenumber_num = length(data) / (24 * grid_num);
fprintf('检测到波数点数: %d\n', wavenumber_num);

% 重新调整数据维度 [网格, 波数, 方向]
% M4S 的存储顺序通常是：方向在最内层
data_reshaped = reshape(data, [24, wavenumber_num, grid_num]);

%% ================== 3. 提取并绘图 ==================
% 提取第一个网格点、指定波数下的 24 个方向值
all_dir_data = data_reshaped(:, target_k_idx, 1);
data_plot = [all_dir_data; all_dir_data(1)]; % 闭合曲线数据

% 计算当前波数大小
current_k = min_k * (1.1^(target_k_idx-1));

figure('Color', 'w', 'Position', [200, 200, 600, 500]);
polarplot(theta_plot, data_plot, '-o', 'LineWidth', 1.5, 'MarkerSize', 4);
title(['海浪方向谱能量分布 (波数 k = ', num2str(current_k, '%.2f'), ' rad/m)']);
ax = gca;
ax.ThetaDir = 'clockwise'; % 通常气象/海洋方位为顺时针
ax.ThetaZeroLocation = 'top'; % 0度指向正北（或主风向）
grid on;

% 输出最大能量方向
[max_val, max_idx] = max(all_dir_data);
fprintf('该波数下能量最大的方向为: %d 度 (数值: %e)\n', theta_deg(max_idx), max_val);