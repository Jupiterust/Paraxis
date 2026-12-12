
clear; clc;

%% 1. 球面 5R 教学参数
alpha = deg2rad([90; 90]);
beta  = deg2rad([60; 60]);

% 输入角、角速度、角加速度
q    = deg2rad([10; 80]);
qdot = [1; -0.5];
qddot = [0.5; -0.2];

g = 9.81;

% 四根活动 Link：A1 B1 B2 A2
mass = [0.20; 0.30; 0.30; 0.20];

% 以固定球心 O 为原点的局部质心坐标，单位 m
rcLocal = [
    0.040  0.040  0.030  0.045;
    0.010  0.020 -0.015  0.010;
    0.020  0.010  0.015 -0.010
];

% 各 Link 绕质心的局部惯量张量
% 教学假设，单位 kg*m^2
IcLocal = zeros(3,3,4);

IcLocal(:,:,1) = diag([0.00012 0.00015 0.00017]);
IcLocal(:,:,2) = diag([0.00015 0.00020 0.00022]);
IcLocal(:,:,3) = diag([0.00016 0.00019 0.00023]);
IcLocal(:,:,4) = diag([0.00011 0.00014 0.00016]);

%% 2. 求当前惯性矩阵与势能
[M,U] = model5R(q,alpha,beta,mass,rcLocal,IcLocal,g);

%% 3. 求 M 和 U 对两个电机角的偏导
epsilon = 1e-4;

dM = zeros(2,2,2);
G = zeros(2,1);

for i = 1:2
    qp = q;
    qm = q;

    qp(i) = qp(i)+epsilon;
    qm(i) = qm(i)-epsilon;

    [Mp,Up] = model5R(qp,alpha,beta,mass,rcLocal,IcLocal,g);
    [Mm,Um] = model5R(qm,alpha,beta,mass,rcLocal,IcLocal,g);

    dM(:,:,i) = (Mp-Mm)/(2*epsilon);
    G(i) = (Up-Um)/(2*epsilon);
end

%% 4. 提取惯性矩阵偏导数
a1 = dM(1,1,1);
a2 = dM(1,1,2);
b1 = dM(1,2,1);
b2 = dM(1,2,2);
c1 = dM(2,2,1);
c2 = dM(2,2,2);

v1 = qdot(1);
v2 = qdot(2);

%% 5. 计算速度相关惯性力矩
h = [
    0.5*a1*v1^2 + a2*v1*v2 ...
        + (b2-0.5*c1)*v2^2;

    (b1-0.5*a2)*v1^2 + c1*v1*v2 ...
        + 0.5*c2*v2^2
];

%% 6. 计算三部分驱动力矩
tau_acc = M*qddot;
tau_vel = h;
tau_gravity = G;

tau = tau_acc + tau_vel + tau_gravity;

disp('广义惯性矩阵 M:');
disp(M);

disp('加速度惯性力矩:');
disp(tau_acc);

disp('速度相关惯性力矩:');
disp(tau_vel);

disp('重力补偿力矩:');
disp(tau_gravity);

disp('总驱动力矩 N*m:');
disp(tau);

%% 7. 检查惯性矩阵性质
fprintf('M 对称误差 = %.3e\n', norm(M-M.','fro'));

disp('M 的特征值:');
disp(eig(M));

%% 8. 动力学能量一致性检查
% 理想无耗散系统应满足：d(T+U)/dt = tau'*qdot

dt = 1e-4;

qp = q + qdot*dt + 0.5*qddot*dt^2;
qm = q - qdot*dt + 0.5*qddot*dt^2;

vp = qdot + qddot*dt;
vm = qdot - qddot*dt;

[Mp,Up] = model5R(qp,alpha,beta,mass,rcLocal,IcLocal,g);
[Mm,Um] = model5R(qm,alpha,beta,mass,rcLocal,IcLocal,g);

Ep = 0.5*vp.'*Mp*vp + Up;
Em = 0.5*vm.'*Mm*vm + Um;

energyRate = (Ep-Em)/(2*dt);
motorPower = tau.'*qdot;

fprintf('机械能变化率 = %.9f W\n', energyRate);
fprintf('电机机械功率 = %.9f W\n', motorPower);
fprintf('功率一致性误差 = %.3e W\n', ...
        abs(energyRate-motorPower));

%% ============ 局部函数 ============

function [M,U] = model5R(q,alpha,beta,mass,rcLocal,IcLocal,g)

    Q = frames5R(q,alpha,beta);

    % 用姿态中心差分求四根 Link 的角速度 Jacobian
    Jomega = zeros(3,2,4);
    delta = 1e-5;

    for j = 1:2
        qp = q;
        qm = q;
        qp(j) = qp(j)+delta;
        qm(j) = qm(j)-delta;

        Qp = frames5R(qp,alpha,beta);
        Qm = frames5R(qm,alpha,beta);

        for k = 1:4
            dQ = (Qp(:,:,k)-Qm(:,:,k))/(2*delta);
            S = dQ*Q(:,:,k).';
            S = 0.5*(S-S.');

            Jomega(:,j,k) = [
                S(3,2); S(1,3); S(2,1)
            ];
        end
    end

    M = zeros(2,2);
    U = 0;

    for k = 1:4
        R = Q(:,:,k);
        rc = rcLocal(:,k);

        % 局部质心变换到世界系
        rcWorld = R*rc;

        % 重力势能
        U = U + mass(k)*g*rcWorld(3);

        % 平行轴定理：质心惯量 -> 绕 O 的惯量
        IOlocal = IcLocal(:,:,k) + mass(k)*( ...
            dot(rc,rc)*eye(3) - rc*rc.');

        IOworld = R*IOlocal*R.';

        Jk = Jomega(:,:,k);

        % 累加广义惯性矩阵
        M = M + Jk.'*IOworld*Jk;
    end
end

function Q = frames5R(q,alpha,beta)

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

    c = dot(v1,v2);

    if abs(1-c^2) < 1e-10
        error('两条中间轴方向退化');
    end

    coeff = [1 c;c 1]\cos(beta);
    w0 = coeff(1)*v1+coeff(2)*v2;
    delta = 1-dot(w0,w0);

    if delta <= 1e-10
        error('不可达或接近分支奇异');
    end

    n = cross(v1,v2);
    n = n/norm(n);
    w = w0 + sqrt(delta)*n;

    Q = zeros(3,3,4);
    Q(:,:,1) = makeFrame(ez,v1);
    Q(:,:,2) = makeFrame(v1,w);
    Q(:,:,3) = makeFrame(w,v2);
    Q(:,:,4) = makeFrame(v2,ez);
end

function R = makeFrame(a,b)
    x = a/norm(a);
    y = b-dot(x,b)*x;
    y = y/norm(y);
    z = cross(x,y);
    R = [x y z];
end

%% ============ 第34课：四工况验证 ============

tests = {
    '静止保持', [0;0],    [0;0],       9.81;
    '瞬时匀速', [1;-0.5], [0;0],       9.81;
    '加速运动', [1;-0.5], [0.5;-0.2],  9.81;
    '零重力',   [1;-0.5], [0.5;-0.2],  0
};

dq = 1e-4;

for k = 1:size(tests,1)

    name = tests{k,1};
    v = tests{k,2};
    acc = tests{k,3};
    gravity = tests{k,4};

    % 计算当前姿态的 M、U
    [M,U] = model5R(q,alpha,beta,mass, ...
                    rcLocal,IcLocal,gravity);

    dM = zeros(2,2,2);
    G = zeros(2,1);

    % 计算 M 和 U 对两个输入角的偏导数
    for j = 1:2

        qp = q;
        qm = q;

        qp(j) = qp(j)+dq;
        qm(j) = qm(j)-dq;

        [Mp,Up] = model5R(qp,alpha,beta,mass, ...
                         rcLocal,IcLocal,gravity);

        [Mm,Um] = model5R(qm,alpha,beta,mass, ...
                         rcLocal,IcLocal,gravity);

        dM(:,:,j) = (Mp-Mm)/(2*dq);
        G(j) = (Up-Um)/(2*dq);
    end

    % M 的元素关于关节角的偏导数
    a1 = dM(1,1,1); a2 = dM(1,1,2);
    b1 = dM(1,2,1); b2 = dM(1,2,2);
    c1 = dM(2,2,1); c2 = dM(2,2,2);

    % 速度相关惯性力矩
    h = [
        0.5*a1*v(1)^2 + a2*v(1)*v(2) ...
           + (b2-0.5*c1)*v(2)^2;

        (b1-0.5*a2)*v(1)^2 ...
           + c1*v(1)*v(2) ...
           + 0.5*c2*v(2)^2
    ];

    % 三项力矩
    tauM = M*acc;
    tauH = h;
    tauG = G;

    tau = tauM+tauH+tauG;

    fprintf('\n===== %s =====\n', name);
    fprintf('加速度项: [% .6f, % .6f] Nm\n', tauM);
    fprintf('速度项:   [% .6f, % .6f] Nm\n', tauH);
    fprintf('重力项:   [% .6f, % .6f] Nm\n', tauG);
    fprintf('总力矩:   [% .6f, % .6f] Nm\n', tau);

    % 保留加速工况，用于后续能量验证
    if k == 3
        Mref = M;
        dMref = dM;
        href = h;
        tauref = tau;
        vref = v;
        accref = acc;
    end
end

%% ============ 能量一致性检查 ============

% 1. 根据速度计算惯性矩阵的时间导数
Mdot = dMref(:,:,1)*vref(1) ...
     + dMref(:,:,2)*vref(2);

Ph = vref.'*href;
Pm = 0.5*vref.'*Mdot*vref;

fprintf('\n===== 速度项功率检查 =====\n');
fprintf('v^T*h = %.9f W\n', Ph);
fprintf('0.5*v^T*Mdot*v = %.9f W\n', Pm);
fprintf('误差 = %.3e W\n', abs(Ph-Pm));

% 2. 用两个相邻时刻的机械能变化率检查总功率
dt = 1e-4;

qp = q+vref*dt+0.5*accref*dt^2;
qm = q-vref*dt+0.5*accref*dt^2;

vp = vref+accref*dt;
vm = vref-accref*dt;

[Mp,Up] = model5R(qp,alpha,beta,mass, ...
                 rcLocal,IcLocal,9.81);

[Mm,Um] = model5R(qm,alpha,beta,mass, ...
                 rcLocal,IcLocal,9.81);

Ep = 0.5*vp.'*Mp*vp+Up;
Em = 0.5*vm.'*Mm*vm+Um;

dEdt = (Ep-Em)/(2*dt);
Pmotor = tauref.'*vref;

fprintf('\n===== 总机械能检查 =====\n');
fprintf('机械能变化率 = %.9f W\n', dEdt);
fprintf('电机机械功率 = %.9f W\n', Pmotor);
fprintf('误差 = %.3e W\n', abs(dEdt-Pmotor));

fprintf('\nM 的对称误差 = %.3e\n', ...
        norm(Mref-Mref.','fro'));
fprintf('M 的最小特征值 = %.6e\n', ...
        min(eig(Mref)));
