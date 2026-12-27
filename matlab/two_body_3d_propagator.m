%% Orbital Mechanics Solver - Numerical Two-Body Propagation in 3D
% Dominic D'Aquin
%
% Units: mass [kg], distance [km], time [s]
% Fixed inertial Cartesian frame; all translated axes remain parallel.
% The relative orbit is planar but inclined to the inertial xy plane.
%
% State vector:
% Y = [r1; v1; r2; v2]  (12 components)
%
% Governing equations:
% r1_ddot =  G*m2*(r2-r1)/norm(r2-r1)^3
% r2_ddot = -G*m1*(r2-r1)/norm(r2-r1)^3

clear;
clc;
close all;

%% Constants and orbit selection

G  = 6.67430e-20;             % Gravity constant [km^3/(kg*s^2)]
m1 = 6.0e24;                 % Mass 1 [kg]
m2 = 3.0e24;                 % Mass 2 [kg]
M  = m1 + m2;                % Total mass [kg]
mu = G*M;                    % Relative gravitational parameter [km^3/s^2]

a = 20000;                   % Relative semimajor axis [km]
e = 0.40;                    % Relative eccentricity [-]

rp = a*(1-e);                % Periapsis separation [km]
vp = sqrt(mu*(1+e)/rp);       % Relative speed at periapsis [km/s]
T  = 2*pi*sqrt(a^3/mu);       % Orbital period [s]

%% Reference frame and all 12 initial conditions

% Rotate the orbital plane into the fixed inertial frame.
% C maps orbital-plane column vectors into inertial column vectors.
% Its columns are the periapsis, transverse, and normal unit vectors.

inc   = 35;                  % Inclination [deg]
Omega = 30;                  % Right ascension of ascending node [deg]
omega = 25;                  % Argument of periapsis [deg]

R3Omega = [cosd(Omega), -sind(Omega), 0; ...
           sind(Omega),  cosd(Omega), 0; ...
           0,            0,           1];

R1inc = [1, 0,          0; ...
         0, cosd(inc), -sind(inc); ...
         0, sind(inc),  cosd(inc)];

R3omega = [cosd(omega), -sind(omega), 0; ...
           sind(omega),  cosd(omega), 0; ...
           0,            0,           1];

C = R3Omega*R1inc*R3omega;

R0 = [10000; -5000; 2000];   % Initial CM position [km]
V0 = [0.6; 0.2; 0.15];      % Constant CM velocity [km/s]

r0 = C*[rp; 0; 0];          % Initial r2-r1 [km]
v0 = C*[0; vp; 0];          % Initial v2-v1 [km/s]

% Convert relative and CM states into individual body states.
% These four vectors specify all 12 scalar initial conditions.

r10 = R0 - (m2/M)*r0;        % Body 1 initial position [km]
v10 = V0 - (m2/M)*v0;        % Body 1 initial velocity [km/s]
r20 = R0 + (m1/M)*r0;        % Body 2 initial position [km]
v20 = V0 + (m1/M)*v0;        % Body 2 initial velocity [km/s]

Y0 = [r10; v10; r20; v20];

%% Integrate the full two-body equations for two periods

tspan = linspace(0,2*T,4001);

% Position and velocity absolute tolerances have different units.
absTol6 = [1e-9*ones(3,1); 1e-12*ones(3,1)];

options = odeset('RelTol',1e-11, ...
                 'AbsTol',[absTol6; absTol6], ...
                 'MaxStep',T/300);

[t,Y] = ode45(@(t,Y) twoBodyODE(t,Y,G,m1,m2), ...
              tspan,Y0,options);

r1 = Y(:,1:3);               % Body 1 position [km]
v1 = Y(:,4:6);               % Body 1 velocity [km/s]
r2 = Y(:,7:9);               % Body 2 position [km]
v2 = Y(:,10:12);             % Body 2 velocity [km/s]

%% Calculate relative and CM motions

Rcm = (m1*r1 + m2*r2)/M;     % CM position [km]
Vcm = (m1*v1 + m2*v2)/M;     % CM velocity [km/s]

r21  = r2 - r1;              % Body 2 relative to body 1 [km]
r12  = r1 - r2;              % Body 1 relative to body 2 [km]
r1cm = r1 - Rcm;             % Body 1 relative to CM [km]
r2cm = r2 - Rcm;             % Body 2 relative to CM [km]

%% Generate and save the six 3D plots

% Save results beside this script, regardless of the current folder.
scriptDir = fileparts(mfilename('fullpath'));
outDir = fullfile(scriptDir,'two_body_results');

if ~exist(outDir,'dir')
    mkdir(outDir);
end

paths = {r1, r2, r21, r12, r1cm, r2cm};

plotTitles = { ...
    'Motion 1: m_1 in the inertial frame', ...
    'Motion 2: m_2 in the inertial frame', ...
    'Motion 3: m_2 relative to m_1', ...
    'Motion 4: m_1 relative to m_2', ...
    'Motion 5: m_1 relative to the CM', ...
    'Motion 6: m_2 relative to the CM'};

fileNames = { ...
    '01_m1_Inertial.png', ...
    '02_m2_Inertial.png', ...
    '03_m2_relative_to_m1.png', ...
    '04_m1_relative_to_m2.png', ...
    '05_m1_relative_to_CM.png', ...
    '06_m2_relative_to_CM.png'};

for k = 1:6

    P = paths{k};

    fig = figure('Color','w','Position',[100 100 900 700]);

    plot3(P(:,1),P(:,2),P(:,3),'k-','LineWidth',1.3);
    hold on;

    plot3(P(1,1),P(1,2),P(1,3),'ko', ...
          'MarkerFaceColor','w','MarkerSize',7);

    if k >= 3
        plot3(0,0,0,'k+','MarkerSize',10,'LineWidth',1.3);
        legend('Trajectory','Initial position','Reference origin', ...
               'Location','southoutside','Orientation','horizontal');
    else
        plot3(P(end,1),P(end,2),P(end,3),'ks', ...
              'MarkerFaceColor','k','MarkerSize',6);
        legend('Trajectory','Initial position','Final position', ...
               'Location','southoutside','Orientation','horizontal');
    end

    xlabel('x (km)');
    ylabel('y (km)');
    zlabel('z (km)');
    title(plotTitles{k});

    axis equal;
    grid on;
    box on;
    view(40,25);

    set(gca,'FontName','Times New Roman','FontSize',11);
    ax = gca;
    ax.Toolbar.Visible = 'off';
    set(fig,'PaperPositionMode','auto');

    print(fig,fullfile(outDir,fileNames{k}),'-dpng','-r300');

end

%% Verify that motions 3-6 are ellipses in an inclined plane

% Transform the computed row vectors back into the orbital plane.
% For each path, P*C gives [x_orbit, y_orbit, z_orbit].
%
% Each ellipse satisfies:
% ((x_orbit-xc)/A)^2 + (y_orbit/B)^2 = 1, with z_orbit = 0.
% A = semimajor axis, B = semiminor axis, xc = ellipse center.
% The reference origin is a focus, not the geometric center.

relativePaths = {r21, r12, r1cm, r2cm};

A  = a*[1, 1, m2/M, m1/M];   % Semimajor axes [km]
B  = A*sqrt(1-e^2);           % Semiminor axes [km]
xc = A.*[-e, e, e, -e];       % Centers in orbital-plane coordinates [km]

ellipseResidual = zeros(1,4);
planeError = zeros(1,4);

for k = 1:4
    P = relativePaths{k}*C;
    residual = ((P(:,1)-xc(k))/A(k)).^2 ...
               + (P(:,2)/B(k)).^2 - 1;
    ellipseResidual(k) = max(abs(residual));
    planeError(k) = max(abs(P(:,3)));
end

h0 = cross(r0,v0);
eVector = cross(v0,h0)/mu - r0/norm(r0);
eCalculated = norm(eVector);

% The output grid contains t = T exactly to roundoff.
[~,periodIndex] = min(abs(t-T));
closureError = norm(r21(periodIndex,:) - r21(1,:));

%% Check conservation of energy, angular momentum, and CM motion

v21 = v2 - v1;
distance = sqrt(sum(r21.^2,2));

% Specific energy and angular momentum per unit reduced mass.
energy = 0.5*sum(v21.^2,2) - mu./distance;  % [km^2/s^2]
h = cross(r21,v21,2);                      % [km^2/s]

energyError = max(abs(energy-energy(1)))/abs(energy(1));
deltaH = h - repmat(h(1,:),numel(t),1);
hError = max(sqrt(sum(deltaH.^2,2)))/norm(h(1,:));

RcmExact = repmat(R0.',numel(t),1) + t*V0.';
VcmExact = repmat(V0.',numel(t),1);

cmError = max(sqrt(sum((Rcm-RcmExact).^2,2)));
cmVelocityError = max(sqrt(sum((Vcm-VcmExact).^2,2)));

%% Independent check - Independently propagate body 1 relative to the CM

% Let rho1 = r1-Rcm, r = r2-r1, and alpha = m2/M.
% Then rho1 = -alpha*r and norm(rho1) = alpha*norm(r).
%
% r_ddot = -mu*r/norm(r)^3 gives:
% rho1_ddot = -mu*alpha^3*rho1/norm(rho1)^3.
%
% Therefore muDoublePrime = G*m2^3/M^2.
% G*M applies to the separation vector r, not to rho1.

muDoublePrime = mu*(m2/M)^3;  % Effective parameter [km^3/s^2]

rho10 = r10 - R0;            % Independent-check initial position [km]
u10   = v10 - V0;            % Independent-check initial velocity [km/s]
Q0 = [rho10; u10];           % Six scalar initial conditions

checkOptions = odeset('RelTol',1e-11, ...
                      'AbsTol',absTol6, ...
                      'MaxStep',T/300);

[~,Q] = ode45(@(t,Q) cmBodyODE(t,Q,muDoublePrime), ...
              tspan,Q0,checkOptions);

rho1Check = Q(:,1:3);
checkError = max(sqrt(sum((rho1Check-r1cm).^2,2)));

%% Generate and save the independent-check 3D plot

fig = figure('Color','w','Position',[100 100 900 700]);

plot3(rho1Check(:,1),rho1Check(:,2),rho1Check(:,3), ...
      'k-','LineWidth',1.3);
hold on;

% Overlay samples from one period of the full 12-state solution.
idx = 1:100:periodIndex;
plot3(r1cm(idx,1),r1cm(idx,2),r1cm(idx,3),'ko', ...
      'MarkerSize',5,'MarkerFaceColor','w');

plot3(0,0,0,'k+','MarkerSize',10,'LineWidth',1.3);

xlabel('x (km)');
ylabel('y (km)');
zlabel('z (km)');
title('Independent propagation of m_1 relative to the CM');

legend('Independent ODE','Full two-body solution','CM', ...
       'Location','southoutside','Orientation','horizontal');

axis equal;
grid on;
box on;
view(40,25);

set(gca,'FontName','Times New Roman','FontSize',11);
ax = gca;
ax.Toolbar.Visible = 'off';
set(fig,'PaperPositionMode','auto');

print(fig,fullfile(outDir,'07_Independent_m1_relative_to_CM.png'), ...
      '-dpng','-r300');


%% Local functions

function dY = twoBodyODE(~,Y,G,m1,m2)

    r1 = Y(1:3);
    v1 = Y(4:6);
    r2 = Y(7:9);
    v2 = Y(10:12);

    r = r2-r1;
    distance = norm(r);

    a1 =  G*m2*r/distance^3;
    a2 = -G*m1*r/distance^3;

    dY = [v1; a1; v2; a2];

end

function dQ = cmBodyODE(~,Q,muDoublePrime)

    rho = Q(1:3);
    velocity = Q(4:6);

    acceleration = -muDoublePrime*rho/norm(rho)^3;

    dQ = [velocity; acceleration];

end
