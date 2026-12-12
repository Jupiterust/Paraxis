%% SFM_5R_V1.m
% Single spherical 5R linkage: forward kinematics, workspace and animation.
% MATLAB R2026b; relies on basic MATLAB functions only.
%
% IMPORTANT: This is an IDEALIZED AXIS-GEOMETRY MODEL, NOT a CAD or
% dynamic simulation. The plotted chords connect POINTS ON THE UNIT SPHERE
% representing JOINT AXIS DIRECTIONS, not real link centerlines.
% Joint axes R1 and R5 are both along the common motor axis z.
% Joint-axis directions R2=v1, R3=w, R4=v2.
% alpha1/alpha2/beta1/beta2 denote FIXED AXIS-TO-AXIS ANGLES.
% Replace these demonstration values only when actual axis geometry is known.
clear; clc; close all;

%% 1. USER-EDITABLE DESIGN PARAMETERS (DEMONSTRATION, NOT MEASURED)
p.alpha1_deg = 40;   % angle: motor axis z -> R2 axis
p.alpha2_deg = 40;   % angle: motor axis z -> R4 axis
p.beta1_deg  = 60;   % angle: R2 axis -> R3 axis
p.beta2_deg  = 60;   % angle: R4 axis -> R3 axis
p.zero1_deg  = 0;    % M1 input zero offset (not identified yet)
p.zero2_deg  = 0;    % M2 input zero offset (not identified yet)
p.motor1_sign = +1;  % change if M1 encoder convention is reversed
p.motor2_sign = +1;  % change if M2 encoder convention is reversed
p.q1_range_deg = [-75, 75]; % hypothetical allowed motor joint input range
p.q2_range_deg = [-75, 75]; % NOT known mechanical hard stops
p.nGrid = 91;            % grid resolution for workspace sweep
p.nearSingDet = 0.05;    % visualization threshold, NOT a safety limit

% Motor MASS information is tracked for later dynamics only.
motor.count_total = 8;
motor.mass_each_kg = [1.3, 1.6];
motor.mass_total_kg = motor.count_total .* motor.mass_each_kg;
motor.gear_ratio = 15;
motor.rated_motor_torque_Nm = 0.93;
motor.rated_output_torque_ideal_Nm = motor.gear_ratio * motor.rated_motor_torque_Nm;

fprintf('Eight motor units weigh %.1f to %.1f kg in total.\n', ...
    motor.mass_total_kg(1), motor.mass_total_kg(2));
fprintf('Ideal 15:1 rated joint torque = %.2f N*m (before reducer losses).\n', ...
    motor.rated_output_torque_ideal_Nm);
fprintf('Mass, link material, reducer efficiency and inertias are NOT used\n');
fprintf('in this pure kinematic simulation.\n\n');

%% 2. A SINGLE FORWARD-KINEMATICS EXAMPLE
q1 = -45; q2 = 45;
[W, s, v1, v2] = fk_spherical5r(q1, q2, p);
if ~s.isValid
    error('Initial demonstration input is not kinematically feasible.');
end
fprintf('Example q1=%.1f deg, q2=%.1f deg\n', q1, q2);
disp('Two candidate R3 joint-axis unit vectors [w_plus, w_minus]:');
disp(W);
fprintf('||w0|| = %.6f; det(A) for selected first solution = %.6f\n', ...
    s.w0norm, dot(cross(v1, v2), W(:, 1)));

% Verify closure for both roots.
for k = 1:size(W, 2)
    r = [dot(v1, W(:, k)) - cosd(p.beta1_deg); ...
         dot(v2, W(:, k)) - cosd(p.beta2_deg); ...
         dot(W(:, k), W(:, k)) - 1];
    assert(max(abs(r)) < 1e-8, 'FK closure residual is not small.');
end

%% 3. WORKSPACE SWEEP IN JOINT-ANGLE SPACE
q1List = linspace(p.q1_range_deg(1), p.q1_range_deg(2), p.nGrid);
q2List = linspace(p.q2_range_deg(1), p.q2_range_deg(2), p.nGrid);
workspacePoints = []; singularMeasure = [];
validJointSamples = 0; degenerateSamples = 0;
for i = 1:numel(q1List)
    for j = 1:numel(q2List)
        [Ws, st, v1s, v2s] = fk_spherical5r(q1List(i), q2List(j), p);
        if st.isDegenerate
            degenerateSamples = degenerateSamples + 1;
        end
        if ~st.isValid
            continue;
        end
        validJointSamples = validJointSamples + 1;
        for k = 1:size(Ws, 2)
            workspacePoints(:, end+1) = Ws(:, k); %#ok<SAGROW>
            singularMeasure(end+1) = abs(dot(cross(v1s,v2s), Ws(:, k))); %#ok<SAGROW>
        end
    end
end
fprintf('Workspace: %d nondegenerate feasible input-grid samples.\n', validJointSamples);
fprintf('Degenerate input samples (handled separately): %d.\n', degenerateSamples);

if isempty(workspacePoints)
    error('No valid directions in the selected input-angle ranges.');
end

fig1 = figure('Color','w','Name','SFM 5R V1 | Direction workspace');
ax1 = axes(fig1); hold(ax1,'on');
[Xs,Ys,Zs] = sphere(36);
surf(ax1, Xs,Ys,Zs, 'FaceAlpha',0.045,'EdgeAlpha',0.075, ...
    'FaceColor',[0.25,0.55,0.8], 'EdgeColor',[0.5,0.65,0.8]);
scatter3(ax1, workspacePoints(1,:),workspacePoints(2,:),workspacePoints(3,:), ...
    9,singularMeasure,'filled','MarkerFaceAlpha',0.65);
colormap(ax1,parula); cb=colorbar(ax1); cb.Label.String='|det(A)| (non-normalized)';
axis(ax1,'equal'); grid(ax1,'on'); view(ax1,35,23);
xlabel(ax1,'w_x'); ylabel(ax1,'w_y'); zlabel(ax1,'w_z');
title(ax1,'Reachable R3 AXIS DIRECTIONS (both mathematical FK branches)');

% Plot the same data in the polar angles of output direction.
wx = workspacePoints(1,:); wy = workspacePoints(2,:); wz = workspacePoints(3,:);
theta_deg = atan2d(sqrt(wx.^2+wy.^2), wz);
phi_deg = atan2d(wy, wx);
fig2 = figure('Color','w','Name','SFM 5R V1 | Angle workspace');
ax2 = axes(fig2);
scatter(ax2, phi_deg, theta_deg, 10, singularMeasure,'filled');
colormap(ax2,parula); colorbar(ax2); grid(ax2,'on');
xlabel(ax2,'Azimuth phi (deg)'); ylabel(ax2,'Polar angle theta (deg)');
title(ax2,'Reachable direction angles: phi versus theta');

% Plot candidate samples near A-matrix singularity for diagnosis.
flagNearSing = singularMeasure < p.nearSingDet;
fprintf('Candidate solutions with |det(A)| < %.3f: %d of %d.\n', ...
    p.nearSingDet,sum(flagNearSing),numel(singularMeasure));
fprintf('IMPORTANT: determinant threshold is a plotting heuristic,\n');
fprintf('not a full physical singularity or structural safety check.\n\n');

%% 4. ANIMATE A CONTINUOUS INPUT PATH
% Both inputs remain separated, avoiding the degenerate q1=q2 row.
t = linspace(0, 2*pi, 150);
q1Path = -45 + 15*sin(t);
q2Path =  45 + 15*cos(t);

fig3 = figure('Color','w','Name','SFM 5R V1 | Skeleton animation');
figure(fig3); ax3 = subplot(1,2,1); hold(ax3,'on');
surf(ax3, Xs,Ys,Zs, 'FaceAlpha',0.055,'EdgeAlpha',0.08, ...
    'FaceColor',[0.5,0.7,0.9], 'EdgeColor',[0.5,0.7,0.9]);
a = [0;0;1];
plot3(ax3,[0 0],[0 0],[0 1.15],'k--','LineWidth',1.3);
hLink = plot3(ax3,nan,nan,nan,'-','Color',[0.3 0.3 0.3],'LineWidth',2.0);
hV1 = plot3(ax3,nan,nan,nan,'-','Color',[0.1 0.45 0.9],'LineWidth',3);
hV2 = plot3(ax3,nan,nan,nan,'-','Color',[0.85 0.4 0.13],'LineWidth',3);
hW  = plot3(ax3,nan,nan,nan,'-','Color',[0.1 0.65 0.4],'LineWidth',4);
axis(ax3,'equal'); xlim(ax3,[-1.1,1.1]); ylim(ax3,[-1.1,1.1]); zlim(ax3,[-1.1,1.2]);
grid(ax3,'on'); view(ax3,36,25);
xlabel(ax3,'X'); ylabel(ax3,'Y'); zlabel(ax3,'Z');
title(ax3,'Axis-direction skeleton; not physical link rods');

ax4 = subplot(1,2,2); hold(ax4,'on');
plot(ax4, t, q1Path,'Color',[0.1,0.45,0.9],'LineWidth',1.4);
plot(ax4, t, q2Path,'Color',[0.85,0.4,0.13],'LineWidth',1.4);
hT1 = plot(ax4,t(1),q1Path(1),'o','MarkerFaceColor',[0.1,0.45,0.9]);
hT2 = plot(ax4,t(1),q2Path(1),'o','MarkerFaceColor',[0.85,0.4,0.13]);
xlabel(ax4,'Motion parameter (rad)'); ylabel(ax4,'Joint input angle (deg)');
legend(ax4,{'q1','q2'},'Location','best'); grid(ax4,'on');
title(ax4,'Prescribed input-angle path');

previousW = [];
for k = 1:numel(t)
    if ~isgraphics(fig3)
        break;
    end
    [Wk,sk,v1k,v2k] = fk_spherical5r(q1Path(k),q2Path(k),p);
    if ~sk.isValid
        continue;
    end
    if isempty(previousW)
        [~,selected] = max(Wk(3,:)); % demonstration: first choose upper hemisphere
    else
        [~,selected] = max(previousW.'*Wk); % track a continuous mathematical branch
    end
    wk = Wk(:,selected); previousW=wk;
    % Broken line a-v1-w-v2-a: CHORDS between directions on the unit sphere.
    nodes=[a, v1k, wk, v2k, a];
    set(hLink,'XData',nodes(1,:),'YData',nodes(2,:),'ZData',nodes(3,:));
    set(hV1,'XData',[0 v1k(1)],'YData',[0 v1k(2)],'ZData',[0 v1k(3)]);
    set(hV2,'XData',[0 v2k(1)],'YData',[0 v2k(2)],'ZData',[0 v2k(3)]);
    set(hW,'XData',[0 wk(1)],'YData',[0 wk(2)],'ZData',[0 wk(3)]);
    set(hT1,'XData',t(k),'YData',q1Path(k));
    set(hT2,'XData',t(k),'YData',q2Path(k));
    title(ax3,sprintf('q1 = %6.1f deg, q2 = %6.1f deg',q1Path(k),q2Path(k)));
    drawnow limitrate;
end

%% 5. LOCAL FUNCTION: TWO-BRANCH SPHERICAL 5R FORWARD KINEMATICS
function [W,status,v1,v2] = fk_spherical5r(q1_deg,q2_deg,p)
% Return W: 3-by-2 candidate R3 joint-axis unit vectors.
% v1: R2 joint-axis direction, v2: R4 joint-axis direction.
% Assumptions: R1/R5 share fixed z axis, ideal intersecting axes,
% fixed axis angles; encoder zero offsets are specified in p.
    q1 = p.motor1_sign*q1_deg + p.zero1_deg;
    q2 = p.motor2_sign*q2_deg + p.zero2_deg;
    v1 = [sind(p.alpha1_deg)*cosd(q1); ...
          sind(p.alpha1_deg)*sind(q1); ...
          cosd(p.alpha1_deg)];
    v2 = [sind(p.alpha2_deg)*cosd(q2); ...
          sind(p.alpha2_deg)*sind(q2); ...
          cosd(p.alpha2_deg)];
    cross12 = cross(v1,v2);
    cross2 = dot(cross12,cross12);
    status = struct('isValid',false,'isDegenerate',false,'w0norm',NaN);
    W=[];
    if cross2 < 1e-10
        status.isDegenerate=true; % requires a special, separate analysis
        return;
    end
    c = dot(v1,v2);
    d1 = cosd(p.beta1_deg);
    d2 = cosd(p.beta2_deg);
    a = (d1-c*d2)/cross2;
    b = (d2-c*d1)/cross2;
    w0 = a*v1+b*v2;
    status.w0norm = norm(w0);
    h2 = 1-dot(w0,w0);
    if h2 < -1e-9
        return; % line misses the unit sphere: no real FK solution
    end
    h = sqrt(max(h2,0));
    n = cross12/sqrt(cross2);
    W = [w0+h*n, w0-h*n];
    status.isValid=true;
end
