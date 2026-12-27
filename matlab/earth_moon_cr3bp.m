%% Orbital Mechanics Solver - Earth-Moon CR3BP
% Author: Dominic J. D'Aquin
%
% Lagrange points, numerical root solving, and perturbed propagation.
%
% REFERENCE PARAMETERS
%   Earth mass      = 5.97e24 kg
%   Moon mass       = 7.35e22 kg
%   Earth-Moon dist = 384400 km
%
% MODEL AND COORDINATES
%   Circular restricted three-body problem: circular primary orbits, a
%   massless spacecraft, and no solar or other external perturbations.
%   Barycentric rotating frame: Earth at x = -mu, Moon at x = 1-mu.
%   Nondimensional separation = 1; angular rate = 1.
%   One primary-system orbital period = 2*pi nondimensional time units.
%   Dots in the ODE denote derivatives with respect to nondimensional time.
%
% OUTPUT ARTIFACTS
%   Five separate rotating-frame figures and five separate inertial figures.
%   Supplementary close-ups for L3-L5 and a root-convergence investigation.
% 
%
% REFERENCES - Howard D. Curtis, Orbital Mechanics for Engineering Students,
% 1st Edition (2005), printed page numbers:
%   p. 92, Eqs. (2.183a-c): dimensional rotating-frame equations of motion.
%   p. 94, Eq. (2.193): L4 and L5 coordinates.
%   p. 94, Eq. (2.195): absolute-value collinear equilibrium equation.
%   p. 96: stability discussion for the Earth-Moon Lagrange points.
%   p. 97, Eq. (2.203): energy-form Jacobi integral.
% Curtis uses pi_2 for the secondary mass fraction; this script uses mu.
% The polynomial coefficients below follow by clearing denominators in
% each signed region of Eq. (2.195). The trajectory comments describe this
% script's selected perturbation and its expected stability behavior.
clear;
clc;
close all;
%% CONSTANTS, OUTPUT DIRECTORY, AND NONDIMENSIONALIZATION
mE = 5.97e24;                 % Earth mass [kg]
mM = 7.35e22;                 % Moon mass [kg]
R = 384400;                   % Earth-Moon separation [km]
mu = mM/(mE + mM);            % Nondimensional secondary mass fraction
xE_nd = -mu;
xM_nd = 1 - mu;
pointNames = {'L1','L2','L3','L4','L5'};
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
outputDir = fullfile(scriptDir,'cr3bp_output');
if ~exist(outputDir,'dir')
    mkdir(outputDir);
end
% MATLAB appends to an existing diary when the script is run again.
diary(fullfile(outputDir,'cr3bp_results.txt'));
fprintf('\n====================================================\n');
fprintf('Orbital Mechanics Solver - EARTH-MOON CR3BP\n');
fprintf('====================================================\n\n');
fprintf('Mass parameter: mu = %.12f\n',mu);
fprintf('Earth: barycentric x = %.6f km\n',xE_nd*R);
fprintf('Moon : barycentric x = %.6f km\n\n',xM_nd*R);
%% COLLINEAR POINTS - POLYNOMIAL SOLUTION FOR L1, L2, AND L3
%
% Define xi = x_dimensional/R and u = xi + mu. Thus u measures the
% nondimensional x-coordinate from Earth. The physical regions are:
%   L3: u < 0;     L1: 0 < u < 1;     L2: u > 1.
%
% The equilibrium condition can be written as
%   u-mu - (1-mu)*sign(u)/u^2 - mu*sign(u-1)/(u-1)^2 = 0.
% Multiplying by u^2*(u-1)^2 yields a quintic in each region.
% Root selection must enforce the region used to derive that polynomial.
% L1: u^5 -(2+mu)u^4 +(1+2mu)u^3 -(1-mu)u^2
%     +2(1-mu)u -(1-mu) = 0.
pL1 = [1, -(2+mu), (1+2*mu), -(1-mu), 2*(1-mu), -(1-mu)];
% L2: u^5 -(2+mu)u^4 +(1+2mu)u^3 -(1+mu)u^2
%     +2(1-mu)u -(1-mu) = 0.
pL2 = [1, -(2+mu), (1+2*mu), -(1+mu), 2*(1-mu), -(1-mu)];
% L3: u^5 -(2+mu)u^4 +(1+2mu)u^3 +(1-mu)u^2
%     -2(1-mu)u +(1-mu) = 0.
pL3 = [1, -(2+mu), (1+2*mu), (1-mu), -2*(1-mu), (1-mu)];
tolRoot = 1e-10;
rootsL1 = roots(pL1);
rootsL2 = roots(pL2);
rootsL3 = roots(pL3);
realRootsL1 = real(rootsL1(abs(imag(rootsL1)) < tolRoot));
realRootsL2 = real(rootsL2(abs(imag(rootsL2)) < tolRoot));
realRootsL3 = real(rootsL3(abs(imag(rootsL3)) < tolRoot));
uL1 = realRootsL1(realRootsL1 > 0 & realRootsL1 < 1);
uL2 = realRootsL2(realRootsL2 > 1);
uL3 = realRootsL3(realRootsL3 < 0);
if numel(uL1) ~= 1 || numel(uL2) ~= 1 || numel(uL3) ~= 1
    error('Could not uniquely identify the physical polynomial roots.');
end
xiL1_poly = uL1 - mu;
xiL2_poly = uL2 - mu;
xiL3_poly = uL3 - mu;
xiPoly = [xiL1_poly; xiL2_poly; xiL3_poly];
% L4 and L5 form equilateral triangles with Earth and Moon.
xiL4 = 0.5 - mu;
etaL4 = sqrt(3)/2;
xiL5 = xiL4;
etaL5 = -sqrt(3)/2;
LPpoly = [xiL1_poly, 0, 0; ...
          xiL2_poly, 0, 0; ...
          xiL3_poly, 0, 0; ...
          xiL4, etaL4, 0; ...
          xiL5, etaL5, 0];
LP_km = R*LPpoly;
fprintf('====================================================\n');
fprintf('COLLINEAR POINTS - POLYNOMIAL / ANALYTICAL RESULTS\n');
fprintf('====================================================\n\n');
for k = 1:5
    fprintf('%s = (%14.6f, %14.6f, %8.3f) km\n', ...
        pointNames{k},LP_km(k,1),LP_km(k,2),LP_km(k,3));
end
fprintf('\nNondimensional collinear locations:\n');
for k = 1:3
    fprintf('%s xi = %.12f\n',pointNames{k},xiPoly(k));
end
%% COLLINEAR POINTS - ABSOLUTE-VALUE EQUATION AND NUMERICAL ROOT SOLVER
%
% Curtis Eq. (2.195), using mu for the secondary mass fraction:
%   f(xi) = (1-mu)(xi+mu)/|xi+mu|^3
%         + mu(xi+mu-1)/|xi+mu-1|^3 - xi.
%
% fzero uses the scalar initial guess to search for a bracket and then
% solve for a root. Its result can depend on that search; it is not a
% Newton iteration confined to the interval containing the starting guess.
% There are singularities at xi = -mu and xi = 1-mu.
f = @(xi) (1-mu).*(xi+mu)./abs(xi+mu).^3 + ...
    mu.*(xi+mu-1)./abs(xi+mu-1).^3 - xi;
rootOptions = optimset('Display','off','TolX',1e-12);
residualTolerance = 1e-8;
rootTolerance = 1e-7;           % Classification tolerance [nondimensional]
nearGuesses = xiPoly + [0.02; 0.02; -0.02];
xiNum = zeros(3,1);
nearResiduals = zeros(3,1);
fprintf('\n====================================================\n');
fprintf('COLLINEAR POINTS - NUMERICAL ROOT SOLUTION\n');
fprintf('====================================================\n\n');
for k = 1:3
    [xiNum(k),nearResiduals(k),exitflag] = ...
        fzero(f,nearGuesses(k),rootOptions);
    if exitflag <= 0 || ~isfinite(xiNum(k)) || ...
            ~isfinite(nearResiduals(k)) || ...
            abs(nearResiduals(k)) > residualTolerance || ...
            abs(xiNum(k)-xiPoly(k)) > rootTolerance
        error('Near-root solve did not validate for %s.',pointNames{k});
    end
    fprintf('%s: initial guess = %.12f\n',pointNames{k},nearGuesses(k));
    fprintf('    numerical xi = %.12f; x = %.6f km\n', ...
        xiNum(k),xiNum(k)*R);
    fprintf('    |f(xi)| = %.3e\n',abs(nearResiduals(k)));
    fprintf('    polynomial/numerical difference = %.3e km\n\n', ...
        abs(xiNum(k)-xiPoly(k))*R);
end
%% COLLINEAR POINTS - FINITE INITIAL-GUESS INVESTIGATION
%
% Sweep 801 scalar guesses on [-2,2], separated by 0.005.
% Report the farthest SUCCESSFUL TESTED guess for each root. These results
% are specific to this sample and this solver; they are not global limits.
% The smallest/largest successful guesses do not imply that every guess
% between them converges to the same root. The plot shows gaps and failures.
% No claim is made about untested guesses or guesses outside [-2,2].
guesses = linspace(-2,2,801);
rootReached = zeros(size(guesses));  % 1=L1, 2=L2, 3=L3; 0=not validated
skipped = false(size(guesses));
for k = 1:numel(guesses)
    g = guesses(k);
    if abs(g+mu) < 1e-4 || abs(g-(1-mu)) < 1e-4
        skipped(k) = true;
        continue
    end
    try
        [rootFound,fval,exitflag] = fzero(f,g,rootOptions);
        % A returned location alone is not proof of successful convergence.
        if exitflag <= 0 || ~isfinite(rootFound) || ~isfinite(fval) || ...
                abs(fval) > residualTolerance
            continue
        end
        [rootDistance,rootIndex] = min(abs(rootFound-xiNum));
        if rootDistance < rootTolerance
            rootReached(k) = rootIndex;
        end
    catch
        % Keep this sample classified as an unvalidated/failed return.
        rootReached(k) = 0;
    end
end
fprintf('INITIAL-GUESS INVESTIGATION\n');
fprintf('Sample: %d guesses from %.3f to %.3f, spacing %.6f.\n\n', ...
    numel(guesses),guesses(1),guesses(end),guesses(2)-guesses(1));
for k = 1:3
    successfulGuesses = guesses(rootReached == k);
    if isempty(successfulGuesses)
        fprintf('%s: no successful tested guesses.\n\n',pointNames{k});
        continue
    end
    [maxDistance,index] = max(abs(successfulGuesses-xiNum(k)));
    fprintf('%s: %d successful tested guesses.\n', ...
        pointNames{k},numel(successfulGuesses));
    fprintf('    Smallest/largest successful samples: %.6f, %.6f.\n', ...
        min(successfulGuesses),max(successfulGuesses));
    fprintf('    Farthest successful tested guess: %.6f.\n', ...
        successfulGuesses(index));
    fprintf('    Distance from root: %.6f nondimensional = %.3f km.\n\n', ...
        maxDistance,maxDistance*R);
end
fprintf('Unvalidated/failed samples: %d; skipped near primaries: %d.\n', ...
    sum(rootReached == 0 & ~skipped),sum(skipped));
fprintf(['Interpretation: these are sampled successes, not guaranteed\n', ...
    'continuous convergence intervals or global convergence limits.\n\n']);
fig = figure('Color','w','Name','Initial-guess investigation');
hold on;
colors = lines(3);
for k = 1:3
    selected = rootReached == k;
    plot(guesses(selected),k*ones(1,sum(selected)),'.', ...
        'MarkerSize',10,'Color',colors(k,:));
end
unvalidated = rootReached == 0;
plot(guesses(unvalidated),zeros(1,sum(unvalidated)),'.', ...
    'Color',[0.45 0.45 0.45],'MarkerSize',10);
xline(-mu,'--','Earth');
xline(1-mu,'--','Moon');
yticks(0:3);
yticklabels({'Unvalidated/skipped','L1','L2','L3'});
ylim([-0.4 3.5]);
xlim([guesses(1) guesses(end)]);
grid on;
xlabel('Initial guess \xi_0 [nondimensional]');
ylabel('Validated root reached');
title('fzero: sampled initial-guess convergence');
SaveFigure(fig,outputDir,'Collinear_InitialGuess_Investigation');
%% PERTURBED PROPAGATION - PERTURBED STATES FOR THREE PERIODS
%
% Since n = 1, three Earth-Moon orbital periods correspond to tf = 6*pi.
% Every initial state is displaced by +1e-4 in x (38.44 km) and has zero
% velocity in the ROTATING frame. This does not mean zero inertial velocity.
% The initial z and zdot are zero, so the motion remains planar in this model.
%
% TRAJECTORY INTERPRETATIONS FOR THE SELECTED PERTURBATION
% L1: The perturbation grows into large loops near the Moon. The spacecraft
%     leaves the immediate neighborhood of L1, consistent with instability.
%     Instability does not require monotonic departure or system escape.
% L2: The spacecraft leaves the local neighborhood and makes large
%     rotating-frame excursions, consistent with L2 being unstable.
% L3: The spacecraft drifts away more slowly than in the L1/L2 cases for
%     this perturbation. Its slower departure is still consistent with
%     instability; a modest displacement over a short time is not stability.
% L4: The trajectory oscillates near the equilibrium, consistent with local
%     stability in the ideal Earth-Moon CR3BP. There is no damping, so stable
%     motion need not settle back to equilibrium or close after three periods.
% L5: The trajectory likewise oscillates nearby, consistent with local
%     stability. The L4 and L5 forward-time traces need not be exact mirror
%     images for identical positive-x perturbations and zero rotating velocity.
%
% These finite-duration results illustrate the expected stability properties;
% a three-period numerical propagation alone does not prove stability.
tspan = [0,6*pi];
options = odeset('RelTol',1e-11,'AbsTol',1e-12);
deltaX = 1e-4;
LP = [xiNum(1), 0; ...
      xiNum(2), 0; ...
      xiNum(3), 0; ...
      xiL4, etaL4; ...
      xiL5, etaL5];
trajectoryComments = { ...
    ['The perturbation develops into large loops near the Moon. Departure ', ...
     'from the immediate neighborhood of L1 is consistent with instability. ', ...
     'The distance need not increase monotonically.']; ...
    ['The trajectory leaves the local equilibrium neighborhood and makes ', ...
     'large rotating-frame excursions. This is consistent with L2 being ', ...
     'unstable.']; ...
    ['The trajectory drifts away more slowly than the L1/L2 trajectories ', ...
     'for this perturbation. The growing departure still agrees with L3 ', ...
     'being unstable.']; ...
    ['The trajectory oscillates nearby over the three-period interval. ', ...
     'This is consistent with the expected local stability of L4 in the ', ...
     'ideal Earth-Moon CR3BP. There is no damping back to equilibrium.']; ...
    ['The trajectory also oscillates nearby over the three-period interval, ', ...
     'consistent with the expected local stability of L5. Stability does ', ...
     'not require the trajectory to close after three orbital periods.']};
Tsave = cell(5,1);
Ysave = cell(5,1);
maxDisplacement_km = zeros(5,1);
finalDisplacement_km = zeros(5,1);
maxJacobiDrift = zeros(5,1);
fprintf('====================================================\n');
fprintf('PERTURBED PROPAGATION - CR3BP PROPAGATION AND INTERPRETATION\n');
fprintf('====================================================\n\n');
fprintf('Time interval: 0 to %.12f nondimensional = 3 periods.\n',tspan(2));
fprintf('Initial x perturbation: %.3e nondimensional = %.3f km.\n', ...
    deltaX,deltaX*R);
fprintf('Initial rotating-frame velocity: zero.\n\n');
for k = 1:5
    % State ordering: [x; y; z; xdot; ydot; zdot], all nondimensional.
    y0 = [LP(k,1)+deltaX; LP(k,2); 0; 0; 0; 0];
    [t,Y] = ode45(@(t,y) CR3BP_EOM(t,y,mu),tspan,y0,options);
    if abs(t(end)-tspan(2)) > 1e-10 || any(~isfinite(Y(:)))
        error('Propagation did not complete successfully for %s.',pointNames{k});
    end
    Tsave{k} = t;
    Ysave{k} = Y;
    xkm = Y(:,1)*R;
    ykm = Y(:,2)*R;
    C = JacobiConstant(Y,mu);
    maxJacobiDrift(k) = max(abs(C-C(1)));
    displacement_km = R*sqrt((Y(:,1)-LP(k,1)).^2 + ...
        (Y(:,2)-LP(k,2)).^2 + Y(:,3).^2);
    maxDisplacement_km(k) = max(displacement_km);
    finalDisplacement_km(k) = displacement_km(end);
    fprintf('%s RESULTS\n',pointNames{k});
    fprintf('  Maximum sampled distance from equilibrium: %.3f km.\n', ...
        maxDisplacement_km(k));
    fprintf('  Final distance from equilibrium: %.3f km.\n', ...
        finalDisplacement_km(k));
    fprintf('  Maximum absolute Jacobi drift: %.6e (nondimensional).\n', ...
        maxJacobiDrift(k));
    fprintf('  Comment: %s\n\n',trajectoryComments{k});
    % One separate full-context rotating-frame figure for each point.
    fig = figure('Color','w','Name',[pointNames{k},' rotating frame']);
    plot(xkm,ykm,'LineWidth',1.4);
    hold on;
    plot(-mu*R,0,'bo','MarkerSize',8,'MarkerFaceColor','b');
    plot((1-mu)*R,0,'ko','MarkerSize',6,'MarkerFaceColor','k');
    plot(LP(k,1)*R,LP(k,2)*R,'r*','MarkerSize',10);
    plot(y0(1)*R,y0(2)*R,'gx','MarkerSize',9,'LineWidth',2);
    axis equal;
    grid on;
    xlabel('x [km]');
    ylabel('y [km]');
    title([pointNames{k},': barycentric rotating frame, three periods']);
    legend('Spacecraft trajectory','Earth','Moon', ...
        [pointNames{k},' equilibrium'],'Perturbed initial condition', ...
        'Location','best');
    SaveFigure(fig,outputDir,['Perturbed_',pointNames{k},'_Rotating']);
    % Supplemental zooms make the smaller trajectories visible. The axes
    % remain barycentric x/y coordinates in km; their origin is not shifted.
    % These supplement, rather than replace, the five full-context figures.
    if k >= 3
        fig = figure('Color','w','Name',[pointNames{k},' rotating close-up']);
        plot(xkm,ykm,'LineWidth',1.4);
        hold on;
        plot(LP(k,1)*R,LP(k,2)*R,'r*','MarkerSize',10);
        plot(y0(1)*R,y0(2)*R,'gx','MarkerSize',9,'LineWidth',2);
        plot(xkm(end),ykm(end),'ks','MarkerSize',6);
        axis equal;
        grid on;
        xlabel('Barycentric x [km]');
        ylabel('Barycentric y [km]');
        title([pointNames{k},': rotating-frame close-up, three periods']);
        legend('Spacecraft trajectory',[pointNames{k},' equilibrium'], ...
            'Initial condition','Final condition','Location','best');
        SaveFigure(fig,outputDir,['Perturbed_',pointNames{k},'_Rotating_CloseUp']);
    end
end
fprintf(['Stability interpretation: L1-L3 are unstable; the L4/L5 results\n', ...
    'are consistent with local stability in the ideal Earth-Moon model.\n', ...
    'Finite-duration integrations alone do not establish stability.\n\n']);
%% INERTIAL FRAME - TRANSFORM EACH TRAJECTORY TO THE INERTIAL FRAME
%
% Both frames have the barycenter as origin and the same z-axis.
% At t = 0 the rotating +x-axis points toward the Moon, so choosing the
% inertial +X-axis to coincide with it satisfies the requested alignment.
%
% Rotating-to-inertial position transformation:
%   X = x*cos(t) - y*sin(t)
%   Y = x*sin(t) + y*cos(t)
% since the nondimensional angular rate is 1 and theta = t.
%
% A particle exactly at a rotating-frame equilibrium would trace a circle
% about the barycenter in this inertial frame. The perturbed L4/L5 paths
% remain near their reference circles; departure from a collinear point
% appears as departure from its corresponding equilibrium circular motion.
% Frame rotation changes the plotted shape, not the underlying stability.
% No velocity transformation is needed because only positions are plotted.
for k = 1:5
    t = Tsave{k};
    Y = Ysave{k};
    theta = t;
    Xin = R*(Y(:,1).*cos(theta) - Y(:,2).*sin(theta));
    Yin = R*(Y(:,1).*sin(theta) + Y(:,2).*cos(theta));
    XE = -mu*R*cos(theta);
    YE = -mu*R*sin(theta);
    XM = (1-mu)*R*cos(theta);
    YM = (1-mu)*R*sin(theta);
    fig = figure('Color','w','Name',[pointNames{k},' inertial frame']);
    plot(Xin,Yin,'LineWidth',1.4);
    hold on;
    plot(XE,YE,'--','LineWidth',1);
    plot(XM,YM,'--','LineWidth',1);
    plot(-mu*R,0,'bo','MarkerFaceColor','b');
    plot((1-mu)*R,0,'ko','MarkerFaceColor','k');
    axis equal;
    grid on;
    xlabel('X inertial [km]');
    ylabel('Y inertial [km]');
    title([pointNames{k},': barycentric inertial frame, three periods']);
    legend('Spacecraft trajectory','Earth trajectory','Moon trajectory', ...
        'Earth at t = 0','Moon at t = 0','Location','best');
    SaveFigure(fig,outputDir,['Inertial_',pointNames{k}]);
end
fprintf('INERTIAL FRAME INTERPRETATION\n');
fprintf(['The transformation uses the same barycenter and z-axis, with the\n', ...
    'inertial X-axis pointing toward the Moon at t = 0. An unperturbed\n', ...
    'equilibrium would trace a circle; these plots show the perturbed motion.\n\n']);
save(fullfile(outputDir,'cr3bp_numerical_results.mat'), ...
    'mE','mM','R','mu','LP','LP_km','xiPoly','xiNum','nearGuesses', ...
    'nearResiduals','guesses','rootReached','skipped','deltaX','tspan', ...
    'Tsave','Ysave','maxDisplacement_km','finalDisplacement_km','maxJacobiDrift');

%% LOCAL FUNCTIONS
function dydt = CR3BP_EOM(~,y,mu)
% Nondimensional CR3BP equations in the barycentric rotating frame.
    x = y(1);
    yy = y(2);
    z = y(3);
    vx = y(4);
    vy = y(5);
    vz = y(6);
    r1 = sqrt((x+mu)^2 + yy^2 + z^2);
    r2 = sqrt((x-1+mu)^2 + yy^2 + z^2);
    ax = x + 2*vy - (1-mu)*(x+mu)/r1^3 - mu*(x-1+mu)/r2^3;
    ay = yy - 2*vx - (1-mu)*yy/r1^3 - mu*yy/r2^3;
    az = -(1-mu)*z/r1^3 - mu*z/r2^3;
    dydt = [vx; vy; vz; ax; ay; az];
end
function C = JacobiConstant(Y,mu)
% Standard nondimensional Jacobi constant:
%   C = x^2 + y^2 + 2(1-mu)/r1 + 2mu/r2 - v^2.
% Curtis Eq. (2.203) instead uses an energy-form constant. The conversion is
%   C_this_script = -2*C_Curtis_dimensional/(n_dimensional^2*R^2),
% with consistent dimensional units. This convention difference is intended.
    x = Y(:,1);
    yy = Y(:,2);
    z = Y(:,3);
    vx = Y(:,4);
    vy = Y(:,5);
    vz = Y(:,6);
    r1 = sqrt((x+mu).^2 + yy.^2 + z.^2);
    r2 = sqrt((x-1+mu).^2 + yy.^2 + z.^2);
    v2 = vx.^2 + vy.^2 + vz.^2;
    C = x.^2 + yy.^2 + 2*(1-mu)./r1 + 2*mu./r2 - v2;
end
function SaveFigure(fig,outputDir,baseName)
% Save each figure separately in raster and vector formats.
    drawnow;
    if exist('exportgraphics','file') ~= 0
        exportgraphics(fig,fullfile(outputDir,[baseName,'.png']), ...
            'Resolution',300);
        exportgraphics(fig,fullfile(outputDir,[baseName,'.pdf']), ...
            'ContentType','vector');
    else
        set(fig,'PaperPositionMode','auto');
        print(fig,fullfile(outputDir,[baseName,'.png']),'-dpng','-r300');
        print(fig,fullfile(outputDir,[baseName,'.pdf']),'-dpdf','-bestfit');
    end
end
