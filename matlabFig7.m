%% ==================== 清理环境 ====================
clear; clc; close all;

%% ==================== 系统参数 ====================
h = 0.1; 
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
C2 = [0, 0, 0.1];                     % 1×3

%% ==================== PI控制器参数 ====================
Kp_pi = [0.2562, -0.1151, -0.5072];   % 1×3
Ki_pi = 1e-14 * [-0.5652, 0.0326, -0.5072];  % 1×3
K2_pi = [-1.5246, -1.6521, -1.4895];  % 1×3

T_end = 1000;  
n_steps = T_end / h;
time = (0:n_steps) * h;

%% ==================== 初始化状态 ====================
x1_pi = zeros(3, n_steps+1);
x2_pi = zeros(3, n_steps+1);
u1_pi = zeros(1, n_steps+1);
u2_pi = zeros(1, n_steps+1);
x1_pi(:,1) = x0(1:3);
x2_pi(:,1) = x0(4:6);

% 历史状态存储 x(k) 和 x(k-1)
x1_history = repmat(x0(1:3),1,2); % 3×2

%% ==================== PI控制器主循环 ====================
for k = 1:n_steps
    if k > 1
        x1_history(:,2) = x1_history(:,1); % x1(k-1)
    end
    x1_history(:,1) = x1_pi(:,k);         % x1(k)

    % 增量式PI: Δu = Kp*(x(k)-x(k-1)) + Ki*h*x(k)
    delta_u1 = Kp_pi * (x1_history(:,1)-x1_history(:,2)) + Ki_pi * h * x1_history(:,1); 
    % Kp_pi*3x1 + Ki_pi*3x1 -> scalar

    delta_u1 = sum(delta_u1); % 转成标量

    % 累积 u1
    if k == 1
        u1_pi(k) = delta_u1;
    else
        u1_pi(k) = u1_pi(k-1) + delta_u1;
    end

    % u2
    u2_pi(k) = delta_u1 + K2_pi * x2_pi(:,k);

    % 更新系统状态
    y2_k = C2 * x2_pi(:,k);
    x1_pi(:,k+1) = Phi1 * x1_pi(:,k) + Gamma1 * y2_k;
    x2_pi(:,k+1) = Phi2 * x2_pi(:,k) + Gamma2 * u2_pi(k);
end

% 完整状态向量
x_pi = [x1_pi; x2_pi];
state_norm_pi = sqrt(sum(x_pi.^2,1));

fprintf('增量式PI控制器仿真完成。\n');

%% ==================== 多参数摄动鲁棒性分析 ====================
fprintf('\n=== 多参数摄动鲁棒性分析（PI）===\n');
perturbation_level = 0.13;
n_monte_carlo = 200;
n_perturbation_samples = 200;
rng(100,'twister');

stability_results = zeros(1,n_monte_carlo);
convergence_times = zeros(1,n_monte_carlo);
perturbation_trajectories = zeros(n_perturbation_samples,length(time));
max_overshoots = zeros(1,n_monte_carlo);

for mc_idx = 1:n_monte_carlo
    % 随机摄动
    Phi1_pert = Phi1 .* (1 + perturbation_level*(2*rand(size(Phi1))-1));
    Phi2_pert = Phi2 .* (1 + perturbation_level*(2*rand(size(Phi2))-1));
    Gamma1_pert = Gamma1 .* (1 + perturbation_level*(2*rand(size(Gamma1))-1));
    Gamma2_pert = Gamma2 .* (1 + perturbation_level*(2*rand(size(Gamma2))-1));

    x1_pert = zeros(3,n_steps+1);
    x2_pert = zeros(3,n_steps+1);
    x1_pert(:,1) = x0(1:3);
    x2_pert(:,1) = x0(4:6);
    x1_history_pert = repmat(x0(1:3),1,2);

    stable = 1;
    for k = 1:n_steps
        if k > 1
            x1_history_pert(:,2) = x1_history_pert(:,1);
        end
        x1_history_pert(:,1) = x1_pert(:,k);

        delta_u1 = Kp_pi * (x1_history_pert(:,1)-x1_history_pert(:,2)) + Ki_pi * h * x1_history_pert(:,1);
        delta_u1 = sum(delta_u1);

        u2_pert = delta_u1 + K2_pi * x2_pert(:,k);

        y2_k = C2 * x2_pert(:,k);
        x1_pert(:,k+1) = Phi1_pert * x1_pert(:,k) + Gamma1_pert * y2_k;
        x2_pert(:,k+1) = Phi2_pert * x2_pert(:,k) + Gamma2_pert * u2_pert;

        if norm([x1_pert(:,k+1); x2_pert(:,k+1)]) > 100*norm(x0)
            stable = 0;
            break;
        end
    end

    stability_results(mc_idx) = stable;

    if stable
        x_pert = [x1_pert;x2_pert];
        state_norm_pert = sqrt(sum(x_pert.^2,1));
        max_overshoots(mc_idx) = (max(state_norm_pert)-state_norm_pert(1))/state_norm_pert(1)*100;

        idx_conv = find(state_norm_pert <= norm(x0)*0.01,1);
        if ~isempty(idx_conv)
            convergence_times(mc_idx) = time(idx_conv);
        else
            convergence_times(mc_idx) = T_end;
        end

        if mc_idx <= n_perturbation_samples
            perturbation_trajectories(mc_idx,:) = state_norm_pert;
        end
    else
        convergence_times(mc_idx) = NaN;
        max_overshoots(mc_idx) = NaN;
    end
end

%% ==================== 绘制轨迹簇 ====================
figure;
plot(time,state_norm_pi,'r-','LineWidth',3,'DisplayName','Benchmark System'); hold on;

for i = 1:min(n_perturbation_samples,sum(stability_results))
    if i==1
        plot(time,perturbation_trajectories(i,:),'Color',[0.2,0.5,0.8,0.4],'LineWidth',1.2,'DisplayName','Perturbation System');
    else
        plot(time,perturbation_trajectories(i,:),'Color',[0.2,0.5,0.8,0.4],'LineWidth',1.2,'HandleVisibility','off');
    end
end

xlabel('Time (s)','FontSize',12);
ylabel('State norm||x(k)||_2','FontSize',12);
legend('FontSize',11,'Location','best');
xlim([0,min(500,T_end)]);
grid on;
