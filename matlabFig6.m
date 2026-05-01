clear; clc; close all;

% 系统参数
h = 0.5;  % 采样时间（从代码中看到最后定义为0.5）

% 初始条件
x0 = [1; -0.5; 0.5; 1.5; -0.5; 2];  % 系统初始状态 (6×1)

% 系统矩阵
Phi1 = [0.6687, -0.0093, -0.0342; 
        0.8356, 0.9051, -0.0254;
        0.3425, 0.2542, 0.1008];       % 3×3
Phi2 = [-0.0342, 0.2287, -0.0342; 
        0.3425, 0.8965, 0.0254; 
        0.2542, -0.0674, 0.9901];      % 3×3
Gamma1 = [0.8367; 0.4273; 0.4437];      % 3×1
Gamma2 = [0.3425; 0.2542; 0.1008];      % 3×1
Gamma3 = [0.1; 0.1; 0.1];                % 添加Gamma3 (3×1)
Psi3 = 0.8 * eye(3);                     % 3×3对角矩阵
I = eye(3);                               % 3×3单位矩阵
N = 10;

% 输出矩阵 - 修正维数以匹配系统
C1 = [0, 0.0111, 0];  % 1×3 (用于x1的输出)
C2 = 0.1;             % 标量
C3 = [0, 0, 0.1];     % 1×3 (用于x2的输出)
C4 = 0.4;             % 标量

% 控制器参数
Kp_pid1 = [0.2562, -0.1151, -0.5072];        % 1×3
Ki_pid1 = 1e-5 * [-0.5652, 0.0326, -0.5072]; % 1×3
K2_pid1 = [-1.5246, -1.6521, -1.4895];       % 1×3

% 定义PI控制器增益（如果Kp和Ki未定义）
Kp = Kp_pid1;      % 使用已有的Kp_pid1
Ki = Ki_pid1;      % 使用已有的Ki_pid1
K2 = K2_pid1;      % 使用已有的K2_pid1

% 仿真参数
n_steps = 300;
time = (0:n_steps-1) * h;

% 初始状态分解
x1_0 = x0(1:3);  % x1的初始状态 (3×1)
x2_0 = x0(4:6);  % x2的初始状态 (3×1)

% 定义扰动存在的时间区间（前10秒）
disturbance_duration = 10; % 秒
disturbance_end_index = floor(disturbance_duration / h); % 前10秒对应的采样点索引

% 定义扰动函数（状态扰动）
% 情况0: 无扰动
w0 = zeros(3, n_steps);  % 3×n_steps矩阵

% 情况1: 高斯白噪声扰动（只在前10秒存在）
rng(42); % 设置随机种子以保证可重复性
sigma = 0.1;
w1_full = sigma * randn(3, n_steps); % 生成完整的3维白噪声序列
w1 = zeros(3, n_steps);
w1(:, 1:disturbance_end_index) = w1_full(:, 1:disturbance_end_index); % 只在前10秒施加扰动

% 情况2: 正弦扰动
w2 = zeros(3, n_steps);
for k = 1:n_steps
    w2(:, k) = 1.2 * exp(-0.8 * k) * sin(0.1 * k) * ones(3, 1);
end

% 情况3: 幂函数扰动
p = 1.8;
w3 = zeros(3, n_steps);
for k = 1:n_steps
    w3(:, k) = 0.15 / ((k)^p) * ones(3, 1);
end

% 将四种扰动情况组合在一起
w_cases = {w0, w1, w2, w3};
case_names = {'No disturbance', 'Gaussian white noise disturbance', 'Sinusoidal disturbance', 'Power function disturbance'};
colors = {'b', 'r', 'g', 'm'};
line_styles = {'-', '--', '-.', ':'};

% 存储每种情况的状态范数
state_norms = zeros(4, n_steps);

% 对每种扰动情况运行仿真
for case_idx = 1:4
    w = w_cases{case_idx};  % w是3×n_steps矩阵
    
    % 初始化状态变量
    x1 = zeros(3, n_steps);  % 3行
    x2 = zeros(3, n_steps);  % 3行
    
    x1(:, 1) = x1_0;
    x2(:, 1) = x2_0;
    x1_prev = x1_0;           % 用于微分项的历史状态
    
    % 初始化输出
    y1 = zeros(1, n_steps);   % 1维输出
    y2 = zeros(1, n_steps);   % 1维输出
    
    % 用于积分项的累加和
    integral_sum = zeros(3, 1);  % 3×1，与x1维数匹配
    
    % 主仿真循环
    for k = 1:n_steps-1
        % 获取当前扰动（三维）
        w_k = w(:, k);  % 3×1向量
        
        % 更新积分项（离散累加）
        integral_sum = integral_sum + x1(:, k);
        
        % 计算控制项（PI控制器，无微分项）
        proportional_term = (Kp .* x1(:, k)')';  % 比例项 (3×1)
        integral_term = (Ki .* (h * integral_sum)')';  % 积分项 (3×1)
        state_feedback_term = K2 * x2(:, k);     % 状态反馈项 (标量)
        
        % 组合控制项（将3×1的PI项求和得到标量，再加上状态反馈）
        control_term = sum(proportional_term + integral_term) + state_feedback_term;
        
        % 更新 x1 状态 - 添加状态扰动
        x1(:, k+1) = Phi1 * x1(:, k) + Gamma1 * (C3 * x2(:, k)) + w_k;
        
        % 更新 x2 状态 - 添加状态扰动
        x2(:, k+1) = Phi2 * x2(:, k) + Gamma2 * control_term + w_k;
        
        % 更新历史状态
        x1_prev = x1(:, k);
        
        % 计算输出
        y1(k) = C1 * x1(:, k);  % C1是1×3，x1是3×1，结果是标量
        y2(k) = C3 * x2(:, k) + C4 * w_k(1);  % 使用扰动的第一个分量
    end
    
    % 计算最后一个时间步的输出
    y1(n_steps) = C1 * x1(:, n_steps);
    y2(n_steps) = C3 * x2(:, n_steps) + C4 * w(1, n_steps);
    
    % 合并状态变量并计算状态向量2-范数
    x_total = [x1; x2];  % 6个状态变量 (3+3)
    state_norms(case_idx, :) = sqrt(sum(x_total.^2, 1));
end

%% ==================== 绘制状态2-范数对比曲线 ====================
% 图1：完整时间范围
figure(1);
clf; % 清除当前图形
hold on;

% 绘制四种情况的状态范数曲线
h_lines = zeros(1, 4); % 存储图形句柄
for case_idx = 1:4
    h_lines(case_idx) = plot(time, state_norms(case_idx, :), ...
         'Color', colors{case_idx}, 'LineStyle', line_styles{case_idx}, ...
         'LineWidth', 2, 'DisplayName', case_names{case_idx});
end

% 移除了绘制扰动结束时间垂直线的代码

xlabel('Time (s)');
ylabel('State norm||x(k)||_2');
legend(case_names, 'Location', 'best');
%set(gca, 'FontSize', 12);
xlim([0, max(time)]);
hold off;
box on;

%% ==================== 绘制控制量曲线（可选） ====================
%% ==================== 绘制状态2-范数对比曲线 ====================
% 图1：完整时间范围
figure(1);
clf; % 清除当前图形
hold on;

% 绘制四种情况的状态范数曲线
h_lines = zeros(1, 4); % 存储图形句柄
for case_idx = 1:4
    h_lines(case_idx) = plot(time, state_norms(case_idx, :), ...
         'Color', colors{case_idx}, 'LineStyle', line_styles{case_idx}, ...
         'LineWidth', 2, 'DisplayName', case_names{case_idx});
end

% 添加垂直线标记扰动结束时间（仅对情况2有用）
% xline(disturbance_duration, 'k--', 'LineWidth', 1.5, 'DisplayName', '扰动结束时间');

xlabel('Time (s)');
ylabel('State norm||x(k)||_2');
% title('系统状态向量2-范数在不同扰动下的响应对比', 'FontSize', 16);
legend(case_names, 'Location', 'best');
% grid on;
%set(gca, 'FontSize', 12);
xlim([0, max(time)]);
hold off;
box on;