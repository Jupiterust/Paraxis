
clear; clc;

%% 1. 球面 5R 教学参数
alpha = deg2rad([90; 90]);
beta  = deg2rad([60; 60]);

q = deg2rad([0; 90]);

% 有限差分步长
eps_q = 1e-5;

%% 2. 当前姿态的旋转矩阵
Q0 = frameB1(q, alpha, beta);

%% 3. 数值计算角速度 Jacobian
Jomega_numeric = zeros(3,2);

for i = 1:2

    qp = q;
    qm = q;

    % 每次仅改变一个关节角
    qp(i) = qp(i) + eps_q;
    qm(i) = qm(i) - eps_q;

    % 重新计算 B1 姿态
    Qp = frameB1(qp, alpha, beta);
    Qm = frameB1(qm, alpha, beta);

    % 旋转矩阵对第 i 个输入角的偏导
    dQ = (Qp - Qm)/(2*eps_q);

    % 转换为角速度反对称矩阵
    S = dQ * Q0.';

    % 消除数值计算导致的微小对称部分
    S = 0.5*(S - S.');

    % 提取角速度 Jacobian 第 i 列
    Jomega_numeric(:,i) = [
        S(3,2);
        S(1,3);
        S(2,1)
    ];
end

%% 4. 与上一课的解析结果比较
Jomega_expected = [
    sqrt(0.5), -sqrt(0.5);
    0,          0;
    1,          0
];

disp('数值角速度 Jacobian:');
disp(Jomega_numeric);

disp('解析角速度 Jacobian:');
disp(Jomega_expected);

err = max(abs( ...
    Jomega_numeric - Jomega_expected), [], 'all');

fprintf('最大绝对误差 = %.3e\n', err);

%% 5. 两电机以相同速度旋转的例子
qdot = [1; 1];

omega = Jomega_numeric * qdot;

disp('B1 世界坐标系角速度 (rad/s):');
disp(omega);

fprintf('角速度模长 = %.6f rad/s\n', ...
    norm(omega));

%% ============ 局部函数 ============

function Q = frameB1(q, alpha, beta)

    % 两条中间关节轴方向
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

    % 球面 5R 正运动学
    c = dot(v1,v2);

    if abs(1-c^2) < 1e-10
        error('中间关节轴接近平行，模型退化');
    end

    d = cos(beta);

    coeff = [1,c; c,1] \ d;

    w0 = coeff(1)*v1 + coeff(2)*v2;

    delta = 1 - dot(w0,w0);

    if delta <= 1e-10
        error('不可达或接近装配分支奇异');
    end

    n = cross(v1,v2);
    n = n/norm(n);

    % 与此前 V1.5 一致的正分支
    w = w0 + sqrt(delta)*n;

    % 构造 B1 固连坐标系
    xB = v1;

    yB = w - dot(w,xB)*xB;
    yB = yB/norm(yB);

    zB = cross(xB,yB);

    Q = [xB,yB,zB];
end

%% B1 角速度与广义惯性矩阵的动能验证

% B1 绕固定公共球心 O 的局部惯量张量
% 教学假设，单位 kg*m^2
IO_local = diag([0.001, 0.0015, 0.002]);

% 转换到世界坐标系
IO_world = Q0 * IO_local * Q0.';

% B1 对两个输入关节的广义惯性矩阵贡献
M_B1 = Jomega_numeric.' * IO_world ...
    * Jomega_numeric;

disp('B1 广义惯性矩阵:');
disp(M_B1);

% 两个电机的角速度
qdot = [1; 1];

% 方法 A：先求 B1 的三维角速度
omega = Jomega_numeric * qdot;

T_direct = 0.5 * omega.' * IO_world * omega;

% 方法 B：使用广义惯性矩阵
T_joint = 0.5 * qdot.' * M_B1 * qdot;

fprintf('直接计算动能 = %.9f J\n', T_direct);
fprintf('广义矩阵动能 = %.9f J\n', T_joint);
fprintf('两种方法误差 = %.3e J\n', ...
    abs(T_direct - T_joint));

