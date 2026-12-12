
clear; clc;

%% 1. 定义教学模型
alpha = deg2rad([90; 90]);
beta  = deg2rad([60; 60]);

q = deg2rad([0; 90]);
r = 0.10;

% 有限差分步长，单位 rad
eps_q = 1e-5;

%% 2. 解析 Jacobian
[rc, J_analytic, w, residual] = ...
    spherical5r_B1(q, alpha, beta, r);

%% B1 虚拟质心的静态重力补偿

m = 0.30;           % kg，教学假设
g = 9.81;           % m/s^2

% 重力
Fg = [0; 0; -m*g];

% 重力产生的广义力矩
tau_g = J_analytic.' * Fg;

% 电机静态补偿力矩
tau_hold = -tau_g;

disp('重力广义力矩 (N·m):');
disp(tau_g);

disp('电机静态补偿力矩 (N·m):');
disp(tau_hold);

%% 3. 中心差分 Jacobian
J_numeric = zeros(3, 2);

for i = 1:2

    q_plus = q;
    q_minus = q;

    % 一次只扰动一个电机
    q_plus(i) = q_plus(i) + eps_q;
    q_minus(i) = q_minus(i) - eps_q;

    % 分别重新计算质心位置
    rc_plus = spherical5r_B1( ...
        q_plus, alpha, beta, r);

    rc_minus = spherical5r_B1( ...
        q_minus, alpha, beta, r);

    % Jacobian 的第 i 列
    J_numeric(:,i) = ...
        (rc_plus - rc_minus)/(2*eps_q);

end

%% 4. 比较结果
disp('B1 虚拟质心位置 (m):');
disp(rc);

disp('解析 Jacobian (m/rad):');
disp(J_analytic);

disp('数值 Jacobian (m/rad):');
disp(J_numeric);

error_matrix = J_analytic - J_numeric;

disp('误差矩阵:');
disp(error_matrix);

fprintf('最大绝对误差: %.3e m/rad\n', ...
    max(abs(error_matrix(:))));

fprintf('闭环约束最大残差: %.3e\n', residual);

%% ============ 局部函数 ============

function [rc, Jc, w, residual] = ...
    spherical5r_B1(q, alpha, beta, r)

    q1 = q(1);
    q2 = q(2);

    %% 计算两个中间关节轴方向
    v1 = [
        sin(alpha(1))*cos(q1);
        sin(alpha(1))*sin(q1);
        cos(alpha(1))
    ];

    v2 = [
        sin(alpha(2))*cos(q2);
        sin(alpha(2))*sin(q2);
        cos(alpha(2))
    ];

    %% 正运动学
    c = dot(v1,v2);

    if abs(1-c^2) < 1e-10
        error('两条中间轴接近平行，求解退化');
    end

    d = cos(beta);

    coeff = [1 c; c 1] \ d;

    w0 = coeff(1)*v1 + coeff(2)*v2;

    delta = 1 - dot(w0,w0);

    if delta < -1e-12
        error('当前输入没有实数装配解');
    end

    n = cross(v1,v2);
    n = n/norm(n);

    % 选择与此前 V1.5 一致的正分支
    w = w0 + sqrt(max(delta,0))*n;

    %% B1 虚拟质心
    rc = r/2*(v1+w);

    %% 中间轴对输入角的导数
    g1 = [
        -sin(alpha(1))*sin(q1);
         sin(alpha(1))*cos(q1);
         0
    ];

    g2 = [
        -sin(alpha(2))*sin(q2);
         sin(alpha(2))*cos(q2);
         0
    ];

    %% 利用闭环约束计算方向 Jacobian
    A = [
        v1.';
        v2.';
        w.'
    ];

    if rcond(A) < 1e-10
        error('当前姿态接近约束奇异位形');
    end

    B = [
        -dot(g1,w), 0;
         0, -dot(g2,w);
         0, 0
    ];

    Jw = A\B;

    %% B1 虚拟质心 Jacobian
    Jc = r/2 * (Jw + [g1, zeros(3,1)]);

    %% 闭环约束残差
    residual = max(abs([
        dot(v1,w)-cos(beta(1));
        dot(v2,w)-cos(beta(2));
        dot(w,w)-1
    ]));
end

%% 静态重力补偿力矩验证

m = 0.30;              % kg，虚拟 B1 教学质量
g = 9.81;              % m/s^2

% 方法 A：Jacobian + 虚功
Fg = [0; 0; -m*g];

tau_jacobian = -J_analytic.' * Fg;

% 方法 B：重力势能中心差分
tau_energy = zeros(2,1);

for i = 1:2

    q_plus = q;
    q_minus = q;

    q_plus(i)  = q_plus(i)  + eps_q;
    q_minus(i) = q_minus(i) - eps_q;

    % 通过正运动学重新计算质心位置
    rc_plus = spherical5r_B1( ...
        q_plus, alpha, beta, r);

    rc_minus = spherical5r_B1( ...
        q_minus, alpha, beta, r);

    % 计算重力势能
    U_plus  = m * g * rc_plus(3);
    U_minus = m * g * rc_minus(3);

    % 势能对第 i 个输入角的偏导数
    tau_energy(i) = ...
        (U_plus - U_minus) / (2 * eps_q);

end

%% 两种方法比较
disp('Jacobian 法补偿扭矩 (N*m):');
disp(tau_jacobian);

disp('势能有限差分法补偿扭矩 (N*m):');
disp(tau_energy);

error_tau = tau_jacobian - tau_energy;

fprintf('最大扭矩绝对误差: %.3e N*m\n', ...
    max(abs(error_tau)));
