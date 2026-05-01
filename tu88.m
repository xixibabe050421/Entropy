clear; clc; close all;

%% ==================== 系统参数 ====================
h = 0.5;  % 采样时间
x0 = [1; -0.5; 0.5; 1.5; -0.5; 2];  % 系统初始状态 [x1(3x1); x2(3x1)]

% 系统矩阵
Phi1 = [0.6687, -0.0093, -0.0342; 
        0.8356, 0.9051, -0.0254;
        0.3425, 0.2542, 0.1008];       % 3×3
Phi2 = [-0.0342, 0.2287, -0.0342; 
        0.3425, 0.8965, 0.0254; 
        0.2542, -0.0674, 0.9901];     % 3×3
Gamma1 = [0.8367; 0.4273; 0.4437];    % 3×1
Gamma2 = [0.3425; 0.2542; 0.1008];    % 3×1
Psi3 = 0.5 * eye(3);                  % 3×3对角矩阵
C1 = 0.111 * eye(3);                  % 3×3
C2 = [0, 0, 0.1];                     % 1×3
I = eye(3);                           % 3×3单位矩阵
N = 10;

%% ==================== 控制器参数 ====================
% PI-P 控制器参数（主回路PI + 副回路P）
Kp_pi = [-0.9375, -0.1794, 0.0625];   % 主回路比例增益 (1×3)
Ki_pi = 1e-14 * [-0.4643, -0.3518, 0.5307];  % 主回路积分增益 (1×3)
K2_pi = [-0.3096, -1.3021, -0.3443];  % 副回路比例增益 (1×3)
n_integral = 10;                      % 积分窗口大小

% P-P 控制器参数（主回路P + 副回路P，无积分）
Kp_p = [-0.4582, -0.2, 0.05];         % 主P增益
K2_p = [-0.121, -0.85, -0.05];         % 副P增益

%% ==================== 仿真设置 ====================
T_end = 150;                          % 仿真时间
n_steps = round(T_end / h);           % 确保整数步数
time = (0:n_steps) * h;               % 时间向量
w = zeros(1, n_steps+1);              % 外部干扰（初始为零）

%% ==================== PI-P控制器仿真（主PI + 副P） ====================
fprintf('正在仿真PI-P控制器（主回路PI + 副回路P）...\n');
x_pi_p = zeros(6, n_steps+1);         % 总状态6维 (x1:3, x2:3)
x_pi_p(:, 1) = x0;
sum_x1 = zeros(3, 1);                 % x1是3维

for k = 1:n_steps
    x1_k = x_pi_p(1:3, k);            % 3维状态
    x2_k = x_pi_p(4:6, k);            % 3维状态
    
    % 计算积分项（历史状态累加）
    if k == 1
        sum_x1 = x1_k;
    else
        start_idx = max(k - n_integral, 1);
        sum_x1 = sum(x_pi_p(1:3, start_idx:k), 2);
    end
    
    % PI-P控制器：主回路PI + 副回路P
    u1_pi_temp = (Kp_pi + Ki_pi * h) * x1_k + Ki_pi * h * sum_x1;
    u1_pi = sum(u1_pi_temp);           % 转为标量
    u2_pi_temp = u1_pi + K2_pi * x2_k;
    u2_pi = sum(u2_pi_temp);           % 转为标量
    
    % 更新系统状态
    y2_k = C2 * x2_k;                  % 标量
    
    x1_next = Phi1 * x1_k + Gamma1 * y2_k + Psi3 * (w(k) * ones(3,1));
    x2_next = Phi2 * x2_k + Gamma2 * u2_pi + Psi3 * (w(k) * ones(3,1));
    
    % 确保结果是列向量
    x1_next = x1_next(:);
    x2_next = x2_next(:);
    
    x_pi_p(:, k+1) = [x1_next; x2_next];
end

state_norm_pi_p = sqrt(sum(x_pi_p.^2, 1));
fprintf('PI-P控制器仿真完成。\n');

%% ==================== P-P控制器仿真（主P + 副P） ====================
fprintf('正在仿真P-P控制器（主回路P + 副回路P）...\n');
x_p_p = zeros(6, n_steps+1);          % 总状态6维
x_p_p(:, 1) = x0;

for k = 1:n_steps
    x1_k = x_p_p(1:3, k);             % 3维状态
    x2_k = x_p_p(4:6, k);             % 3维状态
    
    % P-P控制器：主回路P + 副回路P（无积分）
    u1_p_temp = Kp_p * x1_k;
    u1_p = sum(u1_p_temp);             % 转为标量
    u2_p_temp = u1_p + K2_p * x2_k;
    u2_p = sum(u2_p_temp);             % 转为标量
    
    % 更新系统状态
    y2_k = C2 * x2_k;                  % 标量
    
    x1_next = Phi1 * x1_k + Gamma1 * y2_k + Psi3 * (w(k) * ones(3,1));
    x2_next = Phi2 * x2_k + Gamma2 * u2_p + Psi3 * (w(k) * ones(3,1));
    
    % 确保结果是列向量
    x1_next = x1_next(:);
    x2_next = x2_next(:);
    
    x_p_p(:, k+1) = [x1_next; x2_next];
end

state_norm_p_p = sqrt(sum(x_p_p.^2, 1));
fprintf('P-P控制器仿真完成。\n');

%% ==================== 计算性能指标 ====================
initial_norm = norm(x0);
fprintf('\n初始状态范数: %.4f\n', initial_norm);

% 计算收敛到1%的时间
threshold = initial_norm * 0.01;
fprintf('\n=== 收敛到1%%的时间 ===\n');

% PI-P控制器
idx_pi_p = find(state_norm_pi_p <= threshold, 1);
if ~isempty(idx_pi_p)
    pi_p_conv_time = time(idx_pi_p);
    fprintf('PI-P控制器: %.2f 秒 (k=%d)\n', pi_p_conv_time, idx_pi_p);
else
    pi_p_conv_time = NaN;
    fprintf('PI-P控制器: 未收敛到1%%\n');
end

% P-P控制器
idx_p_p = find(state_norm_p_p <= threshold, 1);
if ~isempty(idx_p_p)
    p_p_conv_time = time(idx_p_p);
    fprintf('P-P控制器: %.2f 秒 (k=%d)\n', p_p_conv_time, idx_p_p);
else
    p_p_conv_time = NaN;
    fprintf('P-P控制器: 未收敛到1%%\n');
end

%% ==================== 计算峰值时间与超调量 ====================
fprintf('\n=== 峰值时间与超调量 ===\n');

% PI-P控制器
[pi_p_max_val, pi_p_max_idx] = max(state_norm_pi_p);
pi_p_max_time = time(pi_p_max_idx);
if pi_p_max_idx > 1 && pi_p_max_val > initial_norm * 1.01
    pi_p_overshoot = (pi_p_max_val - initial_norm) / initial_norm * 100;
    fprintf('PI-P控制器:\n');
    fprintf('  峰值时间: %.2f 秒\n', pi_p_max_time);
    fprintf('  峰值范数: %.4f (超调 %.2f%%)\n', pi_p_max_val, pi_p_overshoot);
else
    pi_p_overshoot = 0;
    fprintf('PI-P控制器: 无显著超调\n');
end

% P-P控制器
[p_p_max_val, p_p_max_idx] = max(state_norm_p_p);
p_p_max_time = time(p_p_max_idx);
if p_p_max_idx > 1 && p_p_max_val > initial_norm * 1.01
    p_p_overshoot = (p_p_max_val - initial_norm) / initial_norm * 100;
    fprintf('P-P控制器:\n');
    fprintf('  峰值时间: %.2f 秒\n', p_p_max_time);
    fprintf('  峰值范数: %.4f (超调 %.2f%%)\n', p_p_max_val, p_p_overshoot);
else
    p_p_overshoot = 0;
    fprintf('P-P控制器: 无显著超调\n');
end

%% ==================== 计算衰减到10%的时间 ====================
fprintf('\n=== 衰减到10%%的时间 ===\n');

thresh_10_percent = initial_norm * 0.1;

% PI-P控制器
idx_10_pi_p = find(state_norm_pi_p <= thresh_10_percent, 1);
if ~isempty(idx_10_pi_p)
    pi_p_t10 = time(idx_10_pi_p);
    fprintf('PI-P控制器: %.2f 秒\n', pi_p_t10);
else
    pi_p_t10 = NaN;
    fprintf('PI-P控制器: 未衰减到10%%\n');
end

% P-P控制器
idx_10_p_p = find(state_norm_p_p <= thresh_10_percent, 1);
if ~isempty(idx_10_p_p)
    p_p_t10 = time(idx_10_p_p);
    fprintf('P-P控制器: %.2f 秒\n', p_p_t10);
else
    p_p_t10 = NaN;
    fprintf('P-P控制器: 未衰减到10%%\n');
end

%% ==================== 计算ISE和IAE性能指标 ====================
fprintf('\n=== ISE和IAE性能指标 ===\n');

% PI-P控制器
ise_pi_p = sum(state_norm_pi_p.^2) * h;
iae_pi_p = sum(abs(state_norm_pi_p)) * h;

% P-P控制器
ise_p_p = sum(state_norm_p_p.^2) * h;
iae_p_p = sum(abs(state_norm_p_p)) * h;

fprintf('PI-P控制器:\n');
fprintf('  ISE: %.4f\n', ise_pi_p);
fprintf('  IAE: %.4f\n', iae_pi_p);

fprintf('\nP-P控制器:\n');
fprintf('  ISE: %.4f\n', ise_p_p);
fprintf('  IAE: %.4f\n', iae_p_p);

% 计算相对改进（以P-P为基准）
fprintf('\n=== 相对于P-P控制器的改进（PI-P） ===\n');
fprintf('指标              ISE改进(%%)   IAE改进(%%)\n');
fprintf('-----------------------------------------\n');

ise_improve = (ise_p_p - ise_pi_p) / ise_p_p * 100;
iae_improve = (iae_p_p - iae_pi_p) / iae_p_p * 100;
fprintf('PI-P控制器        %8.2f      %8.2f\n', ise_improve, iae_improve);

%% ==================== 性能指标汇总表格 ====================
fprintf('\n================================================\n');
fprintf('              性能指标汇总表\n');
fprintf('================================================\n');
fprintf('指标                  PI-P控制器      P-P控制器\n');
fprintf('------------------------------------------------\n');
fprintf('峰值时间(s)            %7.2f          %7.2f\n', pi_p_max_time, p_p_max_time);
fprintf('范数峰值               %.4f          %.4f\n', pi_p_max_val, p_p_max_val);
fprintf('超调量(%%)              %7.2f          %7.2f\n', pi_p_overshoot, p_p_overshoot);
fprintf('衰减到10%%时间(s)        %7.2f          %7.2f\n', pi_p_t10, p_p_t10);
fprintf('收敛到1%%时间(s)         %7.2f          %7.2f\n', pi_p_conv_time, p_p_conv_time);
fprintf('ISE                    %.4f          %.4f\n', ise_pi_p, ise_p_p);
fprintf('IAE                    %.4f          %.4f\n', iae_pi_p, iae_p_p);
fprintf('================================================\n');

%% ==================== 绘制对比图（主图+内嵌局部放大图） ====================
figure;

% 主图
plot(time, state_norm_pi_p, 'b-', 'LineWidth', 1.5);
hold on;
plot(time, state_norm_p_p, 'r--', 'LineWidth', 1.5);

% 标记峰值点
[~, idx_peak1] = max(state_norm_pi_p);
[~, idx_peak2] = max(state_norm_p_p);
plot(time(idx_peak1), state_norm_pi_p(idx_peak1), 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(time(idx_peak2), state_norm_p_p(idx_peak2), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

xlabel('Time (s)');
ylabel('State norm||x(k)||_2');
legend({'PI-P controller', 'P-P controller', ...
        'PI-P peak point', 'P-P peak point'}, ...
       'FontSize', 10, 'Location', 'best');
grid on;

%% ==================== 内嵌局部放大图（前10秒，位置向中间移动） ====================
zoom_start = 0;  
zoom_end = min(10.0, time(end));   
zoom_idx = find(time >= zoom_start & time <= zoom_end);

if ~isempty(zoom_idx)
    % 创建内嵌坐标轴（位置：[左, 底, 宽, 高]）- 向中间移动
    % 原位置: [0.62, 0.20, 0.28, 0.35]
    % 新位置: [0.55, 0.25, 0.28, 0.35] - 向左移动，向上微调
    zoom_ax = axes('Position', [0.55, 0.25, 0.28, 0.35]); 
    plot(time(zoom_idx), state_norm_pi_p(zoom_idx), 'b-', 'LineWidth', 2);
    hold on;
    plot(time(zoom_idx), state_norm_p_p(zoom_idx), 'r--', 'LineWidth', 2);
    hold off;
    xlim([zoom_start, zoom_end]);
    ylim([2, max(max(state_norm_pi_p(zoom_idx)), max(state_norm_p_p(zoom_idx))) * 1.1]);
    legend({'PI-P', 'P-P'}, 'Location', 'best');
    grid on;
end

%% ==================== 稳态误差分析 ====================
fprintf('\n=== 稳态误差分析（最后10秒平均值） ===\n');

steady_start = round(n_steps * 0.9);  % 最后10%的数据
if steady_start < 1
    steady_start = 1;
end
steady_norm_pi_p = mean(state_norm_pi_p(steady_start:end));
steady_norm_p_p = mean(state_norm_p_p(steady_start:end));

fprintf('PI-P控制器稳态范数均值: %.6f\n', steady_norm_pi_p);
fprintf('P-P控制器稳态范数均值:  %.6f\n', steady_norm_p_p);

if steady_norm_pi_p < steady_norm_p_p
    fprintf('结论: PI-P控制器由于积分作用，稳态误差更小\n');
else
    fprintf('结论: P-P控制器稳态误差更大（无积分作用）\n');
end

fprintf('\n=== 仿真完成 ===\n');