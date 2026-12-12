
clear; clc;

%% 1. 球面 5R 教学参数
alpha = deg2rad([90; 90]);
beta  = deg2rad([60; 60]);
q     = deg2rad([0; 90]);

g = 9.81;

% 四根 Link 的教学质量，单位 kg
% 顺序：A1、B1、B2、A2
mass = [0.20; 0.30; 0.30; 0.20];

% 每一列为一根 Link 的局部质心坐标
% 单位 m，均以 O 为局部原点
rcLocal = [
    0.040  0.040  0.030  0.045;
    0.010  0.020 -0.015  0.010;
    0.020  0.010  0.015 -0.010
];

%% 2. 计算质心与势能
[U, rcWorld] = ...
    totalPotential(q, alpha, beta, mass, rcLocal, g);

disp('四根 Link 质心世界坐标 (m)：');
disp(rcWorld);

fprintf('总重力势能 U = %.6f J\n', U);

%% 3. 使用中心差分求静态补偿力矩
epsilon = 1e-5;
tauHold = zeros(2,1);

for i = 1:2
    qp = q;
    qm = q;

    qp(i) = qp(i) + epsilon;
    qm(i) = qm(i) - epsilon;

    Up = totalPotential( ...
        qp, alpha, beta, mass, rcLocal, g);

    Um = totalPotential( ...
        qm, alpha, beta, mass, rcLocal, g);

    tauHold(i) = (Up - Um)/(2*epsilon);
end

disp('两台电机的静态重力补偿力矩 (N*m)：');
disp(tauHold);

%% ========== 局部函数 ==========

function [U, rcWorld] = totalPotential( ...
        q, alpha, beta, mass, rcLocal, g)

    ez = [0;0;1];

    v1 = [
        sin(alpha(1))*cos(q(1));
        sin(alpha(1))*sin(q(1));
        cos(alpha(1))
    ];

    v2 = [
        sin(alpha(2))*cos(q(2));
        sin(alpha(2))*sin(q(2));
        cos(alpha(2))
    ];

    %% 球面 5R 正运动学
    c = dot(v1,v2);

    if abs(1-c^2) < 1e-10
        error('中间轴方向发生退化');
    end

    d = cos(beta);
    coeff = [1 c; c 1] \ d;

    w0 = coeff(1)*v1 + coeff(2)*v2;

    delta = 1 - dot(w0,w0);

    if delta < 1e-10
        error('当前姿态不可达或过于接近分支奇异');
    end

    n = cross(v1,v2);
    n = n/norm(n);

    % 正装配分支
    w = w0 + sqrt(delta)*n;

    %% 四根 Link 的姿态
    Q = zeros(3,3,4);

    Q(:,:,1) = makeFrame(ez,v1);  % A1
    Q(:,:,2) = makeFrame(v1,w);   % B1
    Q(:,:,3) = makeFrame(w,v2);   % B2
    Q(:,:,4) = makeFrame(v2,ez);  % A2

    %% 四根 Link 的世界质心位置
    rcWorld = zeros(3,4);

    for k = 1:4
        rcWorld(:,k) = Q(:,:,k)*rcLocal(:,k);
    end

    %% 总重力势能
    U = g * (mass.' * rcWorld(3,:).');
end

function Q = makeFrame(a,b)
    x = a/norm(a);

    y = b - dot(x,b)*x;

    if norm(y) < 1e-10
        error('两条轴线平行，无法构造姿态矩阵');
    end

    y = y/norm(y);
    z = cross(x,y);

    Q = [x y z];
end
