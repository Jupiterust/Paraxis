
clear; clc; close all;

%% 1. 球面 5R 的几何参数（仅为教学示例）
r = 0.10;  % 参考球半径，单位 m

alpha1 = deg2rad(90);
alpha2 = deg2rad(90);

beta1 = deg2rad(60);
beta2 = deg2rad(60);

ez = [0; 0; 1];

%% 2. 建立三维画布
fig = figure('Color', 'w');
ax = axes(fig);

axis(ax, [-0.15 0.15 -0.15 0.15 -0.15 0.15]);
axis(ax, 'equal');
grid(ax, 'on');
view(ax, 35, 25);

xlabel(ax, 'X (m)');
ylabel(ax, 'Y (m)');
zlabel(ax, 'Z (m)');

%% 3. 两个电机的演示轨迹
tspan = linspace(0, 2*pi, 120);

maxResidual = 0;

for k = 1:length(tspan)

    t = tspan(k);

    q1 = deg2rad(15 * sin(t));
    q2 = deg2rad(90 + 15 * cos(t));

    %% 4. 求两个中间关节轴线方向
    v1 = [
        sin(alpha1)*cos(q1);
        sin(alpha1)*sin(q1);
        cos(alpha1)
    ];

    v2 = [
        sin(alpha2)*cos(q2);
        sin(alpha2)*sin(q2);
        cos(alpha2)
    ];

    %% 5. 单组球面 5R 正运动学
    c = dot(v1, v2);

    if abs(c) >= 1 - 1e-10
        continue;
    end

    d = [cos(beta1); cos(beta2)];

    coeff = [1, c; c, 1] \ d;

    w0 = coeff(1)*v1 + coeff(2)*v2;

    discriminant = 1 - dot(w0, w0);

    if discriminant < -1e-10
        continue;
    end

    n = cross(v1, v2);
    n = n / norm(n);

    % 在本例中保持同一个连续装配分支
    w = w0 + sqrt(max(discriminant, 0))*n;

    %% 6. 建立虚拟球面骨架
    P0 = r * ez;
    P1 = r * v1;
    P2 = r * w;
    P3 = r * v2;

    %% 7. 建立 B1 刚体的姿态矩阵
    xB = v1;

    yB = w - dot(v1, w)*v1;
    yB = yB / norm(yB);

    zB = cross(xB, yB);

    QB1 = [xB, yB, zB];

    % B1 虚拟弦线中点
    H = (P1 + P2)/2;


    %% B1 虚拟质心的 Jacobian

    % 两个中间关节轴方向对各自输入角的导数
    g1 = [
        -sin(alpha1)*sin(q1);
        sin(alpha1)*cos(q1);
        0
        ];

    g2 = [
        -sin(alpha2)*sin(q2);
        sin(alpha2)*cos(q2);
        0
        ];

    % 闭环方向约束矩阵
    A = [v1.'; v2.'; w.'];

    B = [
        -dot(g1,w), 0;
        0, -dot(g2,w);
        0, 0
        ];

    % 奇异区域不直接求解
    if rcond(A) < 1e-10
        continue;
    end

    % R3 方向 Jacobian：3×2
    Jw = A \ B;

    % B1 虚拟质心位置 Jacobian：3×2
    Jc = r/2 * (Jw + [g1, zeros(3,1)]);

    % 重力作用的广义力矩
    m = 0.30;                % kg，教学假设
    Fg = [0; 0; -m*9.81];

    tau_g = Jc.' * Fg;

    % 静止保持所需的电机补偿力矩
    tau_hold = -tau_g;

    % 固定在 B1 上的虚拟标记点
    markerLocal = [0; 0; 0.02];

    markerWorld = H + QB1*markerLocal;

    %% 8. 计算数学约束残差
    residual = max(abs([
        dot(v1,w) - cos(beta1);
        dot(v2,w) - cos(beta2);
        dot(w,w) - 1
    ]));

    maxResidual = max(maxResidual, residual);

    %% 9. 绘制机构
    cla(ax);
    hold(ax, 'on');

    %% B1 长方体实体可视化

    % 1. 定义长方体的长度、宽度、厚度
    L = norm(P2 - P1);  % 虚拟弦线长度
    W = 0.012;          % 12 mm
    T = 0.008;          % 8 mm

    % 2. 定义长方体的局部方向
    eL = (P2 - P1) / L;
    eT = cross(zB, eL);
    eT = eT / norm(eT);

    % 3. 长方体局部坐标到世界坐标的旋转矩阵
    Qbox = [eL, eT, zB];

    % 4. 在长方体自身坐标系中定义 8 个顶点
    Vlocal = [
        -1 -1 -1;
        1 -1 -1;
        1  1 -1;
        -1  1 -1;
        -1 -1  1;
        1 -1  1;
        1  1  1;
        -1  1  1
        ] .* [L/2, W/2, T/2];

    % 5. 批量进行刚体坐标变换
    Vworld = (Qbox * Vlocal.' + H).';

    % 6. 定义长方体的 6 个表面
    F = [
        1 2 3 4;
        5 6 7 8;
        1 2 6 5;
        2 3 7 6;
        3 4 8 7;
        4 1 5 8
        ];

    % 7. 绘制三维实体
    patch(ax, ...
        'Vertices', Vworld, ...
        'Faces', F, ...
        'FaceColor', [0.2 0.7 0.5], ...
        'FaceAlpha', 0.5, ...
        'EdgeColor', 'k');

    %% B1 质量及转动惯量

    rho = 2700;              % kg/m^3，示例铝合金
    m = rho * L * W * T;     % kg

    % 局部坐标系下，绕质心的惯量张量
    Ilocal = m / 12 * diag([
        W^2 + T^2;
        L^2 + T^2;
        L^2 + W^2
        ]);

    % 将惯量张量转到世界坐标系
    Iworld = Qbox * Ilocal * Qbox.';

    fprintf('B1 质量 = %.4f kg\n', m);
    disp('B1 局部惯量张量：');
    disp(Ilocal);

    % 四根活动 Link（虚拟弦线）
    links = {
        P0, P1;
        P1, P2;
        P2, P3;
        P3, P0
    };

    colors = [
        0.20 0.45 0.85;
        0.15 0.65 0.40;
        0.95 0.55 0.20;
        0.60 0.35 0.80
    ];

    for j = 1:4
        a = links{j,1};
        b = links{j,2};

        plot3(ax, [a(1), b(1)], ...
                  [a(2), b(2)], ...
                  [a(3), b(3)], ...
                  'LineWidth', 4, ...
                  'Color', colors(j,:));
    end

    % 五个转动副对应的四个参考点
    % R1 与 R5 共用 P0
    pts = [P0, P1, P2, P3];

    scatter3(ax, pts(1,:), pts(2,:), pts(3,:), ...
             45, 'k', 'filled');

    % B1 上固定的标记点
    scatter3(ax, markerWorld(1), ...
                 markerWorld(2), ...
                 markerWorld(3), ...
                 65, 'm', 'filled');

    % 绘制 B1 局部坐标轴
    Laxis = 0.025;

    quiver3(ax, H(1),H(2),H(3), ...
        Laxis*xB(1),Laxis*xB(2),Laxis*xB(3), ...
        0,'r','LineWidth',1.5);

    quiver3(ax, H(1),H(2),H(3), ...
        Laxis*yB(1),Laxis*yB(2),Laxis*yB(3), ...
        0,'g','LineWidth',1.5);

    quiver3(ax, H(1),H(2),H(3), ...
        Laxis*zB(1),Laxis*zB(2),Laxis*zB(3), ...
        0,'b','LineWidth',1.5);

    title(ax, sprintf( ...
        'q1 = %.1f deg, q2 = %.1f deg', ...
        rad2deg(q1), rad2deg(q2)));

    axis(ax, [-0.15 0.15 -0.15 0.15 -0.15 0.15]);
    axis(ax, 'equal');
    view(ax, 35, 25);
    grid(ax, 'on');

    drawnow;
    pause(0.03);
end

fprintf('最大闭环约束残差 = %.3e\n', maxResidual);
