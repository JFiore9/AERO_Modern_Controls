%% makeSinusoidVideo
% Renders an MP4 of a joint-space controller tracking its command. The arm
% is drawn from cylinders sized by arm3Params (link lengths and radii of
% the dynamics model) with a two-finger gripper; a transparent copy shows
% the commanded pose, and the hand's path over the last few seconds is
% traced. Uses the nonlinear forward kinematics on the simulated angles.
%
% Writes results/animations/<ctrl>.mp4. Change ctrl to animate another
% joint-space controller (it must leave t, y and yCmd in its workspace,
% as the joint_sinusoid_* files do).
%
% Paths are found from this file's location, so it runs from any folder.

clear; clc; close all;
repo = fileparts(fileparts(mfilename("fullpath")));    % scripts -> repo
addpath(genpath(fullfile(repo, "functions")));

ctrl  = "joint_sinusoid_NZSP_3DOF";
fps   = 30;                     % video frame rate
speed = 1;                      % playback speed (2 = twice real time)
trail = 5;                      % [s] length of the hand path shown

% ---- Simulate (runs the controller file, which also saves its figure) ----
W = runAndCollect(fullfile(repo, "Joint Space Controllers", ctrl + ".m"));
close all

prm  = arm3Params();
L    = prm.l;
qe   = [0, 0.122803, -1.236478];                 % pick pose [rad]
q    = qe + deg2rad(W.y(:,1:3));                 % actual joint angles [rad]
qCmd = qe + deg2rad(W.yCmd);                     % commanded joint angles [rad]
t    = W.t;
dt   = t(2) - t(1);

% Frames: one per 1/fps of video time
tv = 0 : speed/fps : t(end);
kv = min(numel(t), round(tv/dt) + 1);

% Hand position at every frame, and axis limits from all points drawn
hand = zeros(numel(kv), 3);
allP = zeros(0, 3);
for i = 1:numel(kv)
    P = armPoints(q(kv(i),:), L);   Pc = armPoints(qCmd(kv(i),:), L);
    hand(i,:) = P(end,:);
    allP = [allP; P; Pc]; %#ok<AGROW>
end
lo = min([allP; 0 0 0]) - 0.12;   hi = max(allP) + 0.12;   % margin for link radii and gripper

% ---- Figure: cylinder arm built once, moved by hgtransforms ---------------
camView = [155 10];                          % [azimuth elevation] of the fixed camera
col.link  = [0.40 0.02 0.05];               % maroon links
col.joint = [0.55 0.55 0.58];               % gray joint housings
col.grip  = [0.25 0.25 0.27];               % dark gripper
col.base  = [0.30 0.30 0.32];
ghost = struct('link', [0.6 0.6 0.6], 'joint', [0.6 0.6 0.6], 'grip', [0.6 0.6 0.6]);

fig = figure("Color", "w", "Position", [100 100 960 720]);
ax  = axes(fig);  hold(ax, "on");  axis(ax, "equal");  axis(ax, "vis3d");
lo(3) = 0;                                  % ground at z = 0
xlim(ax, [lo(1) hi(1)]);  ylim(ax, [lo(2) hi(2)]);  zlim(ax, [lo(3) hi(3)]);
set(ax, "XColor", "none", "YColor", "none", "ZColor", "none", "Color", "none");
ax.Toolbar.Visible = "off";
view(ax, camView);

patch(ax, [lo(1) hi(1) hi(1) lo(1)], [lo(2) lo(2) hi(2) hi(2)], zeros(1,4), ...
      [0.93 0.93 0.93], "EdgeColor", "none");                            % ground
cylZ(ax, 2*prm.R(1), 0, 0.03, col.base, 1);                               % pedestal

Tg = buildArm(ax, L, prm.R, ghost, 0.20);   % commanded pose (transparent)
Ta = buildArm(ax, L, prm.R, col,   1.00);   % actual arm
hPath = plot3(ax, nan, nan, nan, "-", "Color", [0.85 0.325 0.098], "LineWidth", 2);

light(ax, "Position", [1 -1 1.5], "Style", "infinite");
light(ax, "Position", [-1 1 0.5], "Style", "infinite", "Color", [0.4 0.4 0.4]);

hL = [patch(ax, nan, nan, col.link, "EdgeColor", "none"), ...
      patch(ax, nan, nan, ghost.link, "EdgeColor", "none", "FaceAlpha", 0.3), hPath];
legend(ax, hL, ["arm", "command", sprintf("hand path (last %g s)", trail)], ...
       "Location", "northeast", "Interpreter", "latex");
hTtl = title(ax, "", "Interpreter", "latex");

% ---- Video -----------------------------------------------------------------
outDir = fullfile(repo, "results", "animations");
if ~isfolder(outDir), mkdir(outDir); end
outFile = fullfile(outDir, ctrl + ".mp4");
v = VideoWriter(outFile, "MPEG-4");
v.FrameRate = fps;  v.Quality = 95;
open(v);

nTrail = round(trail*fps/speed);
for i = 1:numel(kv)
    setArm(Ta, q(kv(i),:), L);
    setArm(Tg, qCmd(kv(i),:), L);
    j = max(1, i-nTrail) : i;
    set(hPath, "XData", hand(j,1), "YData", hand(j,2), "ZData", hand(j,3));
    hTtl.String = sprintf("%s, $t = %5.2f$ s", strrep(ctrl, "_", "\_"), t(kv(i)));
    drawnow;

    fr = getframe(fig);
    img = fr.cdata;
    if i == 1                                    % lock the frame size to the first frame
        sz = size(img, 1:2) - mod(size(img, 1:2), 2);                  % even, for MPEG-4
    end
    out = 255*ones([sz 3], "uint8");             % crop or pad (white) to that size, since
    h = min(sz(1), size(img,1));  w = min(sz(2), size(img,2));         % getframe can return
    out(1:h, 1:w, :) = img(1:h, 1:w, :);                               % a slightly different size
    writeVideo(v, out);
end
close(v);
fprintf("Video saved: %s (%d frames, %.1f s)\n", outFile, numel(kv), numel(kv)/fps);

% -------------------------------------------------------------------------
function P = armPoints(q, L)
% Shoulder, elbow and hand positions [m] (rows) for joint angles q [rad].
% Same kinematics as arm3Jacobian: rho = l2*c2 + l3*c23, h = l1 + l2*s2 + l3*s23.
    c1 = cos(q(1));  s1 = sin(q(1));
    rE = L(2)*cos(q(2));                    hE = L(1) + L(2)*sin(q(2));
    rH = rE + L(3)*cos(q(2) + q(3));        hH = hE + L(3)*sin(q(2) + q(3));
    P  = [0, 0, L(1);  rE*c1, rE*s1, hE;  rH*c1, rH*s1, hH];
end

function T = buildArm(ax, L, R, col, alpha)
% Cylinder arm on three nested transforms: yaw, shoulder pitch, elbow pitch.
% Link frames: x along the link, y along the pitch axis.
    T    = gobjects(1, 3);
    T(1) = hgtransform(ax);                                  % base yaw
    T(2) = hgtransform(T(1));                                % shoulder pitch
    T(3) = hgtransform(T(2));                                % elbow pitch
    cylZ(T(1), R(1), 0.03, L(1), col.link, alpha);           % column
    cylY(T(2), 1.1*R(1), 2.4*R(1), col.joint, alpha);        % shoulder housing
    cylX(T(2), R(2), 0, L(2), col.link, alpha);              % upper arm
    cylY(T(3), 1.1*R(2), 2.4*R(2), col.joint, alpha);        % elbow housing
    cylX(T(3), R(3), 0, L(3) - 0.06, col.link, alpha);       % forearm
    cylX(T(3), 1.25*R(3), L(3) - 0.06, L(3) - 0.045, col.joint, alpha);   % wrist
    box(T(3), [L(3) - 0.0375, 0, 0],      [0.015, 0.10, 0.03],  col.grip, alpha);   % palm
    box(T(3), [L(3) - 0.015,  0.035, 0],  [0.03, 0.012, 0.025], col.grip, alpha);   % fingers,
    box(T(3), [L(3) - 0.015, -0.035, 0],  [0.03, 0.012, 0.025], col.grip, alpha);   % tips at the hand point
end

function setArm(T, q, L)
% Pose the arm at joint angles q [rad]. Pitch is positive up, hence -q about y.
    T(1).Matrix = makehgtform("zrotate", q(1));
    T(2).Matrix = makehgtform("translate", [0 0 L(1)], "yrotate", -q(2));
    T(3).Matrix = makehgtform("translate", [L(2) 0 0], "yrotate", -q(3));
end

function cylX(parent, r, x0, x1, c, a)          % cylinder along local x, with end caps
    [Y, Z, X] = cylinder(r, 40);  X = x0 + (x1 - x0)*X;
    shade(surface(X, Y, Z, "Parent", parent), c, a);
    th = linspace(0, 2*pi, 41);
    shade(patch(x0 + 0*th, r*cos(th), r*sin(th), c, "Parent", parent), c, a);
    shade(patch(x1 + 0*th, r*cos(th), r*sin(th), c, "Parent", parent), c, a);
end

function cylY(parent, r, len, c, a)             % cylinder along local y, centered
    [X, Z, Y] = cylinder(r, 40);  Y = len*(Y - 0.5);
    shade(surface(X, Y, Z, "Parent", parent), c, a);
    th = linspace(0, 2*pi, 41);
    shade(patch(r*cos(th), -len/2 + 0*th, r*sin(th), c, "Parent", parent), c, a);
    shade(patch(r*cos(th),  len/2 + 0*th, r*sin(th), c, "Parent", parent), c, a);
end

function cylZ(parent, r, z0, z1, c, a)          % cylinder along local z, with top cap
    [X, Y, Z] = cylinder(r, 40);  Z = z0 + (z1 - z0)*Z;
    shade(surface(X, Y, Z, "Parent", parent), c, a);
    th = linspace(0, 2*pi, 41);
    shade(patch(r*cos(th), r*sin(th), z1 + 0*th, c, "Parent", parent), c, a);
end

function box(parent, ctr, sz, c, a)             % axis-aligned box in the parent frame
    V = (dec2bin(0:7) - '0' - 0.5) .* sz + ctr;
    F = [1 2 4 3; 5 6 8 7; 1 2 6 5; 3 4 8 7; 1 3 7 5; 2 4 8 6];
    shade(patch("Vertices", V, "Faces", F, "Parent", parent), c, a);
end

function shade(h, c, a)
    set(h, "FaceColor", c, "EdgeColor", "none", "FaceAlpha", a, "FaceLighting", "gouraud", ...
           "AmbientStrength", 0.45, "DiffuseStrength", 0.7, "SpecularStrength", 0.3);
end

function W__ = runAndCollect(scriptPath__)
% Runs a controller script in this function's workspace (the script starts
% with "clear", which only clears this workspace) and returns every
% variable it leaves behind as fields of a struct.
    run(scriptPath__);
    names__ = who;
    W__ = struct();
    for i__ = 1:numel(names__)
        W__.(names__{i__}) = eval(names__{i__});
    end
end
