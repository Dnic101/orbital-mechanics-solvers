function j2_and_drag_propagator
%% Orbital Mechanics Solver - J2 PERTURBATIONS AND ATMOSPHERIC DRAG
% Author: Dominic J. D'Aquin
%
% Numerically integrate Cartesian states, recover osculating elements,
% verify J2 precession, and determine atmospheric-drag de-orbit times.
%
% MODEL AND COORDINATES
% Earth-centered inertial, equatorial XYZ frame; +Z is Earth's north pole.
% State = [x;y;z;vx;vy;vz], position [km], velocity [km/s], time [s].
% Elements = [a,e,i,Omega,omega,nu], angles entered in degrees.
% Problem 1 includes only central gravity and J2. Problems 2a/2b include
% only central gravity and drag. The spherical atmosphere is stationary
% in this inertial frame (no atmospheric rotation, winds, or lift).
% CD*A/m is constant. No solar/lunar gravity or other harmonics are used.
%
% REFERENCES (verified printed page/slide numbers)
% Curtis, Orbital Mechanics for Engineering Students, 1st ed., 2005:
%   pp. 159-161, Algorithm 4.1: Cartesian state to orbit elements.
%   pp. 172-175, Eqs. (4.35),(4.36),(4.44), Algorithm 4.2: reverse map.
%   pp. 177-180, especially p. 179, Eqs. (4.47),(4.48): J2 rates.
%   p. 553, Eq. (11.1): D = (1/2)*rho*v^2*CD*A.
% AE429, 7 Oct 2026, slides 3-5: J2 acceleration and precession rates.
% AE429, 12 Oct 2026, slide 2: exponential atmosphere and density table;
%   slides 3-5: circularization and orbital decay.
% Cartesian J2 components follow the Oct 7 lecture; atan2 versions of
% Curtis's angle formulas below preserve quadrants without acos ambiguity.
%
% OUTPUT AND USE
% Save as j2_and_drag_propagator.m, then press Run (or enter its filename).
% MATLAB R2016b or newer; no extra toolbox or external M-files required.
% Revision 2: all values are computed during YOUR MATLAB run.
% Each run creates AE429_HW3_Output/run_YYYYMMDD_HHMMSS beside this file.
% It saves PNG/PDF/FIG plots, four full histories (CSV), MAT data, initial
% conditions, rate and drag-search tables, validation checks, a numerical
% summary, console log, source-code appendix, and a ZIP to return for review.
% No prior Python result is inserted into the numerical output.
% The final written submission will be assembled after these results are
% reviewed. Retain the actual M-file and plot files as submission artifacts.
%
% COURSE CONVERTER
% A local copy of the supplied coe_from_sv.m is included and cross-checked
% against the atan2 element recovery used for continuous histories.
% Its output order is [h,e,RAAN,i,omega,nu,a], angles in radians.
% Only the local function name and roundoff guards on acos are changed.
% The reverse map is implemented from Curtis; sv_from_coe.m is not needed.

clc;
close all;

%% CONSTANTS, OUTPUT DIRECTORY, AND INTEGRATION SETTINGS

C.mu = 398600;                    % Earth gravity parameter [km^3/s^2]
C.R = 6378;                       % Assignment Earth radius [km]
C.J2 = 1.08263e-3;                % Curtis Table 4.3 [-]
C.gapTol = 1.0;                   % Circularization: ha-hp <= 1 km
C.deorbit = 80;                   % Actual satellite altitude [km]
C.gapCheck = 0.5;                 % Secondary near-circle check [km]
C.maxDays = 500;                  % Safety cap; not a predicted lifetime
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
sourcePath = [mfilename('fullpath') '.m'];
outputDir = newRunFolder(fullfile(scriptDir,'AE429_HW3_Output'));
copyfile(sourcePath,fullfile(outputDir,'j2_and_drag_propagator.m'));
writeText(fullfile(outputDir,'MATLAB_Code_Appendix.txt'), ...
    sprintf('APPENDIX A - MATLAB SOURCE CODE\n\n%s',fileread(sourcePath)));
writeText(fullfile(outputDir,'RUN_STATUS.txt'),'RUNNING - results not yet complete.');
logPath = fullfile(outputDir,'Console_Log.txt');
diary(logPath);
logCleanup = onCleanup(@() diary('off')); %#ok<NASGU>
Results = struct('revision',2,'run_started',datestr(now,31), ...
    'matlab_version',version,'computer',computer,'output_folder',outputDir);
fprintf('All outputs for this run: %s\n',outputDir);
runClock = tic;
try
opts = odeset('RelTol',1e-10, ...
    'AbsTol',[1e-8 1e-8 1e-8 1e-11 1e-11 1e-11], ...
    'MaxStep',240);
oldFont=get(0,'DefaultAxesFontSize'); oldWidth=get(0,'DefaultLineLineWidth');
styleCleanup=onCleanup(@() set(0,'DefaultAxesFontSize',oldFont, ...
    'DefaultLineLineWidth',oldWidth)); %#ok<NASGU>
set(0,'DefaultAxesFontSize',11,'DefaultLineLineWidth',1.3);
fprintf('Orbital Mechanics Solver - Dominic J. D''Aquin - revision 2\n');
fprintf('MATLAB %s; computer %s\n',version,computer);
fprintf('mu = %.0f km^3/s^2; R = %.0f km; J2 = %.8g\n', ...
    C.mu,C.R,C.J2);
fprintf('Circularization gap tolerance = %.1f km\n',C.gapTol);

%% PROBLEM 1 - INITIAL CONDITIONS AND ANALYTICAL PRECESSION
% Choose a = 8000 km, e = 0.1, i = 40 deg, Omega = 30 deg,
% omega = 30 deg, nu = 0 deg. Thus hp = 822 km and ha = 2422 km.
% These are initial osculating elements, rather than mean elements.
%
% Oct 7 slide 5 / Curtis p. 179:
% B = (3/2)*sqrt(mu)*J2*R^2 / ((1-e^2)^2*a^(7/2)) [rad/s]
% Omega_dot = -B*cos(i)
% omega_dot = -B*((5/2)*sin(i)^2 - 2).
% Equivalently: B = (3/2)*J2*n*(R/p)^2, p = a*(1-e^2).
% One rad/s = (180/pi)*86400 deg/day. For this prograde orbit the node
% regresses, while the argument of perigee advances.

coe1 = [8000 0.1 40 30 30 0];
fprintf('Stage 1/6: J2 initial conditions and analytical calculations.\n');
y01 = coeToState(coe1,C.mu);
T1 = 2*pi*sqrt(coe1(1)^3/C.mu);    % Initial Kepler period [s]
p1 = coe1(1)*(1-coe1(2)^2);        % Semilatus rectum [km]
n1 = sqrt(C.mu/coe1(1)^3);         % Mean motion [rad/s]
B = 1.5*C.J2*n1*(C.R/p1)^2;       % Common coefficient [rad/s]
rateTheory = [-B*cosd(coe1(3)), ...
    -B*(2.5*sind(coe1(3))^2-2)];  % [Omega_dot,omega_dot] [rad/s]
radToDegDay = (180/pi)*86400;
printInitial(coe1,C);
fprintf('p = %.6f km; n = %.12g rad/s; T = %.6f s\n',p1,n1,T1);
fprintf('B = %.12g rad/s\n',B);
fprintf('Theory nodal rate   = %.9g rad/s = %.6f deg/day\n', ...
    rateTheory(1),rateTheory(1)*radToDegDay);
fprintf('Theory perigee rate = %.9g rad/s = %.6f deg/day\n', ...
    rateTheory(2),rateTheory(2)*radToDegDay);

%% PROBLEM 1 - CARTESIAN PROPAGATION AND RATE VERIFICATION
% Forty initial orbital periods resolve many short-period cycles and give
% a robust secular slope. Unwrap angular histories before fitting them.
% First-four-period detail plots show at least three oscillation cycles.
% Linear fits estimate the secular rates directly from plotted histories.

t1 = linspace(0,40*T1,12001).';
fprintf('Stage 2/6: propagating 40 J2 orbital periods.\n');
[t1,y1] = ode113(@(t,y) rhs(t,y,C,'J2',0),t1,y01,opts);
E1 = stateHistory(y1,C.mu);
fitNode = polyfit(t1,E1(:,4),1);
fitPeri = polyfit(t1,E1(:,5),1);
rateFit = [fitNode(1),fitPeri(1)];
rateErrorPct = 100*(rateFit-rateTheory)./rateTheory;
nodeResidual = E1(:,4)-polyval(fitNode,t1);
periResidual = E1(:,5)-polyval(fitPeri,t1);
fprintf('Propagation: %.6f days = 40 initial periods\n',t1(end)/86400);
fprintf('Fitted nodal rate   = %.6f deg/day; difference = %.4f %%\n', ...
    rateFit(1)*radToDegDay,rateErrorPct(1));
fprintf('Fitted perigee rate = %.6f deg/day; difference = %.4f %%\n', ...
    rateFit(2)*radToDegDay,rateErrorPct(2));
% These are rounded endpoint estimates, separate from the numerical fits.
% Confirm the displayed readings against P1_Precession.png when reviewing.
graphAngles = round(E1([1 end],4:5)*180/pi,1);
graphDays = round((t1(end)-t1(1))/86400,2);
rateGraph = (graphAngles(2,:)-graphAngles(1,:))/graphDays;
fprintf('Rounded graph endpoints: node %.1f -> %.1f deg; ',graphAngles(:,1));
fprintf('perigee %.1f -> %.1f deg; time span %.2f days\n', ...
    graphAngles(:,2),graphDays);
fprintf('Rounded endpoint rates: node %.4f; perigee %.4f deg/day\n',rateGraph);
fprintf('Confirm these approximate readings visually; they are not fit slopes.\n');
assert(all(abs(rateErrorPct)<2),'Precession agreement exceeds 2 percent.');

% J2 is conservative and axisymmetric: total specific energy including
% the J2 potential and h_z should be constant (two-body energy need not).
r1 = sqrt(sum(y1(:,1:3).^2,2));
z1 = y1(:,3);
U1 = -C.mu./r1 + C.mu*C.J2*C.R^2./(2*r1.^3) ...
    .*(3*(z1./r1).^2-1);
energy1 = sum(y1(:,4:6).^2,2)/2 + U1;
h1 = cross(y1(:,1:3),y1(:,4:6),2);
energyDrift = max(abs((energy1-energy1(1))/energy1(1)));
hzDrift = max(abs((h1(:,3)-h1(1,3))/h1(1,3)));
fprintf('J2 relative energy/h_z drift = %.3g / %.3g\n', ...
    energyDrift,hzDrift);
assert(energyDrift<1e-6 && hzDrift<1e-6,'J2 invariants drift excessively.');

f=figure('Color','w','Position',[100 100 900 950]);
elementPlots(t1/86400,E1,'Time [days]');
saveFigure(f,outputDir,'P1_Elements');
captionFile(outputDir,1,'P1_Elements','All required osculating elements over 40 initial orbital periods.');

f=figure('Color','w','Position',[100 100 900 950]);
detail = t1<=4*T1;
D1 = E1;
D1(:,4)=nodeResidual; D1(:,5)=periResidual;
elementPlots(t1(detail)/T1,D1(detail,:),'Time / initial orbital period');
subplot(5,1,4); ylabel('\Omega residual [deg]');
subplot(5,1,5); ylabel('\omega residual [deg]');
saveFigure(f,outputDir,'P1_Oscillation_Detail');
peakCounts = countPeaks(D1(detail,:));
fprintf('First four periods: local maxima [a e i node-residual peri-residual] = ');
fprintf('%d ',peakCounts); fprintf('\n');
assert(all(peakCounts>=4),'Fewer than three complete oscillation cycles resolved.');
captionFile(outputDir,2,'P1_Oscillation_Detail', ...
    'First four periods; linear trends removed only from RAAN and argument of perigee.');

f=figure('Color','w','Position',[100 100 900 650]);
for k=1:2
    subplot(2,1,k); j=k+3;
    plot(t1/86400,E1(:,j)*180/pi); hold on;
    plot(t1/86400,(E1(1,j)+rateTheory(k)*t1)*180/pi,'--');
    plot(t1/86400,polyval(polyfit(t1,E1(:,j),1),t1)*180/pi,':');
    grid on; xlabel('Time [days]');
    if k==1, ylabel('\Omega [deg]'); else, ylabel('\omega [deg]'); end
    legend('Numerical osculating','Initial-element theory','Linear fit', ...
        'Location','best');
end
saveFigure(f,outputDir,'P1_Precession');
captionFile(outputDir,3,'P1_Precession', ...
    'Raw angular histories, first-order initial-element predictions, and linear fits.');
writeHistory(fullfile(outputDir,'P1_History.csv'),t1,y1,E1,C);

%% PROBLEM 2a - LOW-EARTH ORBIT AND EXPONENTIAL ATMOSPHERE
% Choose a 200 x 250 km ellipse. The six elements are
% a = 6603 km, e = 25/6603, i = 40 deg, Omega = 30 deg,
% omega = 30 deg, and nu = 0 deg. Choose beta = CD*A/m = 0.002 m^2/kg.
% For example CD=2, A=0.1 m^2, m=100 kg gives this beta.
%
% Density: rho = rho0*exp(-(h-h0)/H) [kg/m^3], with h,h0,H in km.
% The full piecewise table is transcribed from Oct 12 slide 2.
% Drag acceleration in SI is -(1/2)*beta*rho*|v_m|*v_m [m/s^2].
% Since v_m=1000*v_km, divide by 1000 to get:
% a_drag = -(1/2)*beta*rho*1000*|v_km|*v_km [km/s^2].
% The factor 1000 is essential; beta remains in m^2/kg.
%
% Circularization convention: ha-hp = 2*a*e <= 1 km. Exact equality
% is not a robust finite-time event for a dissipative inward spiral.
% The circularization event is recorded without stopping integration;
% the same baseline trajectory continues to actual altitude = 80 km.

coe2 = [6603 25/6603 40 30 30 0];
beta0 = 0.002;                    % CD*A/m [m^2/kg]
y02 = coeToState(coe2,C.mu);
printInitial(coe2,C);
fprintf('Baseline CD*A/m = %.8f m^2/kg\n',beta0);
fprintf('Stage 3/6: baseline drag propagation to actual 80 km altitude.\n');
S0 = dragRun(y02,beta0,C,opts);
assert(~isempty(S0.tc),'No circularization event before 80 km.');
tc = S0.tc(1);
yc = S0.yc(:,1);
Ec = stateHistory(yc.',C.mu);
hpC = Ec(1)*(1-Ec(2))-C.R;
haC = Ec(1)*(1+Ec(2))-C.R;
fprintf('First circularization event: %.6f days\n',tc/86400);
fprintf('At event: e=%.9g; hp=%.6f km; ha=%.6f km; gap=%.6f km\n', ...
    Ec(2),hpC,haC,haC-hpC);
if ~isempty(S0.tcCheck)
    fprintf('Secondary %.2f km gap reached at %.6f days (difference %.3f s).\n', ...
        C.gapCheck,S0.tcCheck(1)/86400,S0.tcCheck(1)-tc);
end

% Sample all of 2a to the interpolated circularization event, including
% that exact endpoint; use a denser final-two-orbit detail plot below.
t2a = linspace(0,tc,20001).';
y2a = deval(S0.sol,t2a).';
E2a = stateHistory(y2a,C.mu);
hp2a = E2a(:,1).*(1-E2a(:,2))-C.R;
ha2a = E2a(:,1).*(1+E2a(:,2))-C.R;
f=figure('Color','w','Position',[100 100 900 950]);
elementPlots(t2a/86400,E2a,'Time [days]');
% A stationary atmosphere gives drag exactly in the orbital plane.
% Fixed vertical scales prevent roundoff from resembling plane changes.
subplot(5,1,3); ylim(coe2(3)+[-0.001 0.001]);
set(gca,'YTick',coe2(3)+[-0.001 0 0.001]);
subplot(5,1,4); ylim(coe2(4)+[-0.001 0.001]);
set(gca,'YTick',coe2(4)+[-0.001 0 0.001]);
saveFigure(f,outputDir,'P2a_Elements');
captionFile(outputDir,4,'P2a_Elements', ...
    'Elements through first 1-km near-circle event; constant plane angles use fixed scales.');

f=figure('Color','w','Position',[100 100 900 650]);
subplot(2,1,1);
plot(t2a/86400,ha2a,t2a/86400,hp2a); grid on;
xlabel('Time [days]'); ylabel('Osculating altitude [km]');
legend('Apogee','Perigee','Location','best');
subplot(2,1,2);
Tcircle = 2*pi*sqrt(Ec(1)^3/C.mu);
tz = linspace(max(0,tc-2*Tcircle),tc,1201).';
Ez = stateHistory(deval(S0.sol,tz).',C.mu);
gapZ = 2*Ez(:,1).*Ez(:,2);
plot((tz-tc)/3600,gapZ); hold on;
plot((tz-tc)/3600,C.gapTol*ones(size(tz)),'--'); grid on;
xlabel('Hours before circularization event'); ylabel('h_a-h_p [km]');
legend('Altitude gap','1 km criterion','Location','best');
saveFigure(f,outputDir,'P2a_Apogee_Perigee');
captionFile(outputDir,5,'P2a_Apogee_Perigee', ...
    'Apogee/perigee decay and first descending crossing of the 1-km gap criterion.');
writeHistory(fullfile(outputDir,'P2a_History.csv'),t2a,y2a,E2a,C);

%% PROBLEM 2b - 80 KM EVENT AND HALF-LIFETIME DRAG PARAMETER
% De-orbit means ||r||-R=80 km on the first descending crossing.
% Do not stop when the osculating perigee first becomes 80 km.
% Orbit-averaged slow decay suggests t_deorbit is approximately 1/beta.
% Start with betaTrial=2*beta0, propagate it, and check the actual time.
% If this is outside 10% of the target, bracket and bisect in beta.
% The comparison error is normalized by (t_baseline/2), not t_baseline.

target = S0.t80/2;
betaHalf = 2*beta0;
fprintf('Stage 4/6: trial doubled CD*A/m for half-lifetime target.\n');
SH = dragRun(y02,betaHalf,C,opts);
trials = [betaHalf SH.t80 SH.t80/target-1];
if abs(SH.t80/target-1)>0.10
    betaLo=beta0; betaHi=betaHalf;
    bracketCount=0;
    while SH.t80>target
        bracketCount=bracketCount+1;
        assert(bracketCount<=20,'Could not bracket half-lifetime parameter.');
        betaLo=betaHi; betaHi=2*betaHi;
        SH=dragRun(y02,betaHi,C,opts);
        trials(end+1,:)=[betaHi SH.t80 SH.t80/target-1];
    end
    for k=1:20
        betaHalf=(betaLo+betaHi)/2;
        SH=dragRun(y02,betaHalf,C,opts);
        trials(end+1,:)=[betaHalf SH.t80 SH.t80/target-1];
        if abs(SH.t80/target-1)<=0.10, break; end
        if SH.t80>target, betaLo=betaHalf; else, betaHi=betaHalf; end
    end
end
halfError = 100*(SH.t80-target)/target;
assert(abs(halfError)<=10,'Half-lifetime requirement not met.');
fprintf('Baseline de-orbit time: %.6f s = %.6f days\n',S0.t80,S0.t80/86400);
fprintf('Target half-time: %.6f days\n',target/86400);
fprintf('Selected CD*A/m: %.8f m^2/kg\n',betaHalf);
fprintf('Selected de-orbit time: %.6f days; target error = %.6f %%\n', ...
    SH.t80/86400,halfError);

f=figure('Color','w','Position',[100 100 900 650]);
subplot(2,1,1);
for k=1:2
    if k==1, S=S0; else, S=SH; end
    tt=linspace(0,S.t80,30001).'; yy=deval(S.sol,tt).';
    alt=sqrt(sum(yy(:,1:3).^2,2))-C.R;
    plot(tt/86400,alt); hold on;
end
plot([0 S0.t80/86400],[80 80],'k--');
grid on; xlabel('Time [days]'); ylabel('Actual altitude [km]');
legend('Baseline beta','Selected beta','80 km','Location','best');
subplot(2,1,2);
tfinal=linspace(max(0,S0.t80-6*3600),S0.t80,2401).';
yfinal=deval(S0.sol,tfinal).';
Efinal=stateHistory(yfinal,C.mu);
plot((tfinal-S0.t80)/3600,sqrt(sum(yfinal(:,1:3).^2,2))-C.R);
hold on;
plot((tfinal-S0.t80)/3600,Efinal(:,1).*(1-Efinal(:,2))-C.R,'--');
plot((tfinal-S0.t80)/3600,Efinal(:,1).*(1+Efinal(:,2))-C.R,':');
plot([-6 0],[80 80],'k--'); grid on;
ylim([60 150]); % Resolve the actual crossing; osculating perigee exits below.
xlabel('Hours before baseline de-orbit'); ylabel('Altitude [km]');
legend('Actual','Osculating perigee','Osculating apogee','80 km', ...
    'Location','best');
saveFigure(f,outputDir,'P2b_Deorbit');
captionFile(outputDir,6,'P2b_Deorbit', ...
    'Actual altitude for baseline and selected beta; final panel is limited to 60-150 km.');

%% VALIDATION AND PHYSICAL INTERPRETATION
% J2 short-period changes in a,e,i oscillate; the nodal/perigee secular
% slopes agree with the first-order orbit-averaged equations. Small rate
% differences remain because initial osculating elements are substituted
% into averaged formulas, and direct integration retains higher-order
% effects. The short-period residuals must not be mistaken for secular drift.
%
% Drag dissipates specific energy: d(v^2/2-mu/r)/dt = v dot a_drag < 0.
% Its torque is parallel to angular momentum, so i and Omega stay fixed
% for this stationary spherical atmosphere. Apogee initially falls faster
% because drag is strongest near perigee. A nearly circular inward spiral
% follows. omega becomes sensitive as e becomes small; fast omega changes
% during the final spiral do not imply a physical plane rotation.
% Lifetimes here are deterministic outputs of the specified static model.

% Independent two-body control: all recovered elements must stay fixed.
fprintf('Stage 5/6: two-body control, course-helper comparison, and validation.\n');
[tv,yv]=ode113(@(t,y) rhs(t,y,C,'twoBody',0), ...
    linspace(0,4*T1,1201),y01,opts);
Ev=stateHistory(yv,C.mu);
twoBodyError=max(abs(Ev-Ev(1,:)),[],1);
fprintf('Two-body max |delta a|=%.3g km; |delta e|=%.3g\n', ...
    twoBodyError(1),twoBodyError(2));
fprintf('Two-body max angle deviations [deg]: %.3g %.3g %.3g\n', ...
    twoBodyError(3:5)*180/pi);
planeError=max(abs(E2a(:,3:4)-E2a(1,3:4)),[],1)*180/pi;
fprintf('Drag max i/Omega deviations [deg]: %.3g %.3g\n',planeError);
assert(twoBodyError(1)<1e-3 && twoBodyError(2)<1e-7, ...
    'Two-body control has excessive element drift.');
assert(all(planeError<1e-6),'Stationary-atmosphere orbital plane changed.');
assert(abs(norm(S0.y80(1:3))-C.R-C.deorbit)<1e-5, ...
    'Baseline actual-altitude event residual exceeds tolerance.');
assert(abs(norm(SH.y80(1:3))-C.R-C.deorbit)<1e-5, ...
    'Selected actual-altitude event residual exceeds tolerance.');

% Repeat both lifetimes with a smaller step cap and tighter tolerances.
% Repetition verifies the 80-km event time, not just sampled plot points.
optsFine=odeset(opts,'RelTol',2e-11,'AbsTol', ...
    [2e-9 2e-9 2e-9 2e-12 2e-12 2e-12],'MaxStep',120);
fprintf('Refining baseline drag run (smaller steps and tighter tolerances).\n');
S0fine=dragRun(y02,beta0,C,optsFine);
fprintf('Refining selected drag run.\n');
SHfine=dragRun(y02,betaHalf,C,optsFine);
fprintf('Fine-minus-baseline 80 km event time [s]: %.6f\n', ...
    S0fine.t80-S0.t80);
fprintf('Fine-minus-selected 80 km event time [s]: %.6f\n', ...
    SHfine.t80-SH.t80);
assert(abs(S0fine.t80-S0.t80)<60,'Baseline time not converged to 60 s.');
assert(abs(SHfine.t80-SH.t80)<60,'Selected time not converged to 60 s.');
% Cross-check the supplied course algorithm, with its different output order.
courseError1 = compareCourseHelper(y1,E1,C.mu);
courseError2 = compareCourseHelper(y2a,E2a,C.mu);
fprintf('Course-helper max errors [a(km),e,i(rad),RAAN(rad),omega(rad)]:\n');
fprintf('J2   : '); fprintf('%.3g ',courseError1); fprintf('\n');
fprintf('Drag : '); fprintf('%.3g ',courseError2); fprintf('\n');
assert(max([courseError1(1),courseError2(1)])<1e-5, ...
    'Course-helper semimajor-axis cross-check failed.');
assert(max([courseError1(2:5),courseError2(2:5)])<1e-7, ...
    'Course-helper angle/eccentricity cross-check failed.');

% Save full baseline and selected histories including Cartesian states.
t80Base=linspace(0,S0.t80,30001).';
y80Base=deval(S0.sol,t80Base).';
E80Base=stateHistory(y80Base,C.mu);
t80Half=linspace(0,SH.t80,30001).';
y80Half=deval(SH.sol,t80Half).';
E80Half=stateHistory(y80Half,C.mu);
writeHistory(fullfile(outputDir,'P2b_Baseline_History.csv'), ...
    t80Base,y80Base,E80Base,C);
writeHistory(fullfile(outputDir,'P2b_Selected_History.csv'), ...
    t80Half,y80Half,E80Half,C);
energyDrag=sum(y80Base(:,4:6).^2,2)/2 ...
    -C.mu./sqrt(sum(y80Base(:,1:3).^2,2));
maxEnergyIncrease=max(diff(energyDrag));
assert(maxEnergyIncrease<1e-8,'Drag energy unexpectedly increased.');
fineDelta=[S0fine.t80-S0.t80,SHfine.t80-SH.t80];
fineHalfError=100*(SHfine.t80/(S0fine.t80/2)-1);
assert(abs(fineHalfError)<=10,'Refined half-time requirement not met.');

Results.constants=C;
Results.coe1=coe1; Results.coe2=coe2;
Results.beta0=beta0; Results.betaHalf=betaHalf;
Results.T1_s=T1; Results.p1_km=p1; Results.n1_rad_s=n1;
Results.B_rad_s=B; Results.rateTheory_rad_s=rateTheory;
Results.rateTheory_deg_day=rateTheory*radToDegDay;
Results.rateFit_deg_day=rateFit*radToDegDay;
Results.rateGraph_deg_day=rateGraph;
Results.graphAngles_deg=graphAngles; Results.graphDays=graphDays;
Results.rateErrorPct=rateErrorPct; Results.peakCounts=peakCounts;
Results.tc_s=tc; Results.e_circle=Ec(2);
Results.hp_circle_km=hpC; Results.ha_circle_km=haC;
Results.tc_secondary_s=S0.tcCheck;
Results.t80_s=S0.t80; Results.tHalf_s=SH.t80;
Results.halfTarget_s=target; Results.halfErrorPct=halfError;
Results.trials=trials; Results.fineDelta_s=fineDelta;
Results.fineHalfErrorPct=fineHalfError;
Results.energyDrift=energyDrift; Results.hzDrift=hzDrift;
Results.twoBodyError=twoBodyError; Results.planeError_deg=planeError;
Results.courseError1=courseError1; Results.courseError2=courseError2;
Results.dragMaxEnergyIncrease=maxEnergyIncrease;
Results.eventResidual_km=[norm(S0.y80(1:3))-C.R-C.deorbit, ...
    norm(SH.y80(1:3))-C.R-C.deorbit];
Results.elapsed_s=toc(runClock); Results.run_finished=datestr(now,31);
Results.validation_passed=true;

fprintf('Stage 6/6: saving numerical summary, tables, data, and return ZIP.\n');
writeRunTables(outputDir,Results);
writeRunSummary(outputDir,Results);
% Store plain arrays/structs, without solver function handles, for review.
save(fullfile(outputDir,'AE429_HW3_Data.mat'), ...
    'Results','C','coe1','coe2','t1','y1','E1','t2a','y2a','E2a', ...
    't80Base','y80Base','E80Base','t80Half','y80Half','E80Half','-v7');
writeText(fullfile(outputDir,'RUN_STATUS.txt'), ...
    sprintf('COMPLETE - all programmed numerical checks passed.\n%s\n',datestr(now,31)));
fprintf('COMPLETE. Baseline %.8f days; selected %.8f days; target error %.6f %%.\n', ...
    S0.t80/86400,SH.t80/86400,halfError);
fprintf('Output folder: %s\n',outputDir);
fprintf('Review Run_Summary.txt and send AE429_HW3_Return.zip back for validation.\n');
diary off; % Flush the console log before putting it in the ZIP.
files=dir(outputDir); names={files(~[files.isdir]).name};
zipOK=true;
try
    zip(fullfile(outputDir,'AE429_HW3_Return.zip'),names,outputDir);
catch zipError
    % A ZIP error must not discard an otherwise complete numerical run.
    writeText(fullfile(outputDir,'ZIP_NOTE.txt'),zipError.message);
    zipOK=false;
    warning('AE429:ZipFailed','ZIP could not be created; send the output folder instead.');
end
if zipOK
    fprintf('Return bundle: %s\n',fullfile(outputDir,'AE429_HW3_Return.zip'));
else
    fprintf('Return the output folder: %s\n',outputDir);
end
catch ME
    Results.validation_passed=false;
    Results.error=getReport(ME,'extended','hyperlinks','off');
    partialNames={'Results','C'};
    candidates={'coe1','coe2','t1','y1','E1','t2a','y2a','E2a', ...
        't80Base','y80Base','E80Base','t80Half','y80Half','E80Half'};
    for j=1:numel(candidates)
        if exist(candidates{j},'var')==1
            partialNames{end+1}=candidates{j}; %#ok<AGROW>
        end
    end
    save(fullfile(outputDir,'Partial_Run.mat'),partialNames{:},'-v7');
    writeText(fullfile(outputDir,'RUN_STATUS.txt'), ...
        sprintf('INCOMPLETE - do not use as final results.\n\n%s',Results.error));
    fprintf(2,'Run incomplete. Error and partial results saved in %s\n',outputDir);
    diary off;
    rethrow(ME);
end
end % Main function; remaining functions are local and self-contained.

%% LOCAL FUNCTIONS - CARTESIAN EQUATIONS OF MOTION

function dy=rhs(~,y,C,model,beta)
% Inputs: state [km,km/s], beta [m^2/kg]. Output dy [km/s,km/s^2].
r=y(1:3); v=y(4:6); rn=norm(r);
acc=-C.mu*r/rn^3;
if strcmp(model,'J2')
    q=5*(r(3)/rn)^2;
    acc=acc+1.5*C.J2*C.mu*C.R^2/rn^5 ...
        *[r(1)*(q-1);r(2)*(q-1);r(3)*(q-3)];
elseif strcmp(model,'drag')
    rho=expAtmosphere(rn-C.R);
    acc=acc-0.5*beta*rho*1000*norm(v)*v;
end
dy=[v;acc];
end

%% LOCAL FUNCTIONS - EXPONENTIAL ATMOSPHERE

function rho=expAtmosphere(alt)
% Oct 12 slide 2, Table 8-4. Columns: h0 [km], rho0 [kg/m^3], H [km].
% Persistent table avoids rebuilding it at every ODE evaluation.
persistent atmosphere
if isempty(atmosphere)
    atmosphere=[ ...
       0  1.225      7.249;  25  3.899e-2   6.349; ...
      30  1.774e-2   6.682;  40  3.972e-3   7.554; ...
      50  1.057e-3   8.382;  60  3.206e-4   7.714; ...
      70  8.770e-5   6.549;  80  1.905e-5   5.799; ...
      90  3.396e-6   5.382; 100  5.297e-7   5.877; ...
     110  9.661e-8   7.263; 120  2.438e-8   9.473; ...
     130  8.484e-9  12.636; 140  3.845e-9  16.149; ...
     150  2.070e-9  22.523; 180  5.464e-10 29.740; ...
     200  2.789e-10 37.105; 250  7.248e-11 45.546; ...
     300  2.418e-11 53.628; 350  9.518e-12 53.298; ...
     400  3.725e-12 58.515; 450  1.585e-12 60.828; ...
     500  6.967e-13 63.822; 600  1.454e-13 71.835; ...
     700  3.614e-14 88.667; 800  1.170e-14 124.64; ...
     900  5.245e-15 181.05;1000  3.019e-15 268.00];
end
k=find(atmosphere(:,1)<=alt,1,'last');
if isempty(k), k=1; end
rho=atmosphere(k,2)*exp(-(alt-atmosphere(k,1))/atmosphere(k,3));
end

%% LOCAL FUNCTIONS - ELEMENT AND STATE TRANSFORMATIONS

function y=coeToState(E,mu)
% E=[a(km),e,i(deg),Omega(deg),omega(deg),nu(deg)].
% Curtis Eqs. (4.35),(4.36),(4.44); Q maps perifocal into ECI.
a=E(1); e=E(2); i=E(3)*pi/180; O=E(4)*pi/180;
w=E(5)*pi/180; nu=E(6)*pi/180;
assert(a>0 && e>=0 && e<1 && E(3)>0 && E(3)<180, ...
    'Require a positive elliptical, nonequatorial orbit.');
p=a*(1-e^2);
Q=[cos(O)*cos(w)-sin(O)*sin(w)*cos(i), ...
  -cos(O)*sin(w)-sin(O)*cos(w)*cos(i), sin(O)*sin(i); ...
   sin(O)*cos(w)+cos(O)*sin(w)*cos(i), ...
  -sin(O)*sin(w)+cos(O)*cos(w)*cos(i),-cos(O)*sin(i); ...
   sin(w)*sin(i),cos(w)*sin(i),cos(i)];
rpf=p/(1+e*cos(nu))*[cos(nu);sin(nu);0];
vpf=sqrt(mu/p)*[-sin(nu);e+cos(nu);0];
y=[Q*rpf;Q*vpf];
end

function E=stateHistory(Y,mu)
% Return [a(km),e,i(rad),Omega(rad),omega(rad)] at each row.
% atan2 uses oriented vector products to retain the correct quadrant.
N=size(Y,1); E=zeros(N,5);
for k=1:N
    r=Y(k,1:3); v=Y(k,4:6); rn=norm(r);
    h=cross(r,v); hn=norm(h); node=cross([0 0 1],h); nn=norm(node);
    ev=cross(v,h)/mu-r/rn; e=norm(ev);
    a=1/(2/rn-dot(v,v)/mu);
    i=acos(max(-1,min(1,h(3)/hn)));
    if nn/hn<1e-12, error('RAAN undefined: equatorial orbit.'); end
    O=atan2(node(2),node(1));
    if e<1e-10
        w=NaN; % Undefined argument of perigee in the circular limit.
    else
        w=atan2(dot(cross(node,ev),h)/(nn*e*hn),dot(node,ev)/(nn*e));
    end
    E(k,:)=[a e i O w];
end
E(:,4)=unwrap(E(:,4));
% None of the selected trajectories reaches e < 1e-10 before 80 km.
if all(isfinite(E(:,5))), E(:,5)=unwrap(E(:,5)); end
end

%% LOCAL FUNCTIONS - EVENT DETECTION AND DRAG PROPAGATION

function [value,isterminal,direction]=dragEvents(~,y,C)
r=y(1:3); v=y(4:6); rn=norm(r);
a=1/(2/rn-dot(v,v)/C.mu);
ev=cross(v,cross(r,v))/C.mu-r/rn;
value=[rn-C.R-C.deorbit;2*a*norm(ev)-C.gapTol; ...
    2*a*norm(ev)-C.gapCheck];
isterminal=[1;0;0]; % Stop at 80 km; record both near-circle criteria.
direction=[-1;-1;-1];
end

function S=dragRun(y0,beta,C,opts)
% Event roots are refined by the solver's continuous interpolation.
o=odeset(opts,'Events',@(t,y) dragEvents(t,y,C));
sol=ode113(@(t,y) rhs(t,y,C,'drag',beta), ...
    [0 C.maxDays*86400],y0,o);
j=find(sol.ie==1,1,'first');
assert(~isempty(j),'No 80 km event within propagation safety cap.');
S.sol=sol; S.t80=sol.xe(j); S.y80=sol.ye(:,j);
q=sol.ie==2; S.tc=sol.xe(q); S.yc=sol.ye(:,q); S.beta=beta;
S.tcCheck=sol.xe(sol.ie==3);
end

%% LOCAL FUNCTIONS - PLOTTING, LOGGING, AND FILE OUTPUT

function elementPlots(t,E,xname)
labels={'a [km]','e [-]','i [deg]','\Omega [deg]','\omega [deg]'};
P=E; P(:,3:5)=P(:,3:5)*180/pi;
for k=1:5
    subplot(5,1,k); plot(t,P(:,k)); grid on; ylabel(labels{k});
    if k==5, xlabel(xname); end
end
end

function printInitial(E,C)
fprintf('\n[a,e,i,Omega,omega,nu] = [%.6f %.10f %.4f %.4f %.4f %.4f]\n',E);
fprintf('Units: a [km], e [-], all input angles [deg]\n');
fprintf('hp = %.6f km; ha = %.6f km\n', ...
    E(1)*(1-E(2))-C.R,E(1)*(1+E(2))-C.R);
end

function saveFigure(f,out,name)
set(f,'PaperPositionMode','auto');
savefig(f,fullfile(out,[name '.fig']));
print(f,fullfile(out,[name '.png']),'-dpng','-r200');
print(f,fullfile(out,[name '.pdf']),'-dpdf','-bestfit');
end

function writeHistory(path,t,Y,E,C)
alt=sqrt(sum(Y(:,1:3).^2,2))-C.R;
hp=E(:,1).*(1-E(:,2))-C.R; ha=E(:,1).*(1+E(:,2))-C.R;
P=E; P(:,3:5)=P(:,3:5)*180/pi;
header=['t_s,a_km,e,i_deg,RAAN_deg,argper_deg,alt_km,hp_km,ha_km,' ...
    'x_km,y_km,z_km,vx_km_s,vy_km_s,vz_km_s'];
fid=fopen(path,'w'); assert(fid>=0,'Cannot open CSV output.');
fprintf(fid,'%s\n',header); fclose(fid);
dlmwrite(path,[t P alt hp ha Y],'-append','precision','%.12g');
end

%% LOCAL FUNCTIONS - OUTPUT ORGANIZATION AND CROSS-CHECKS

function folder=newRunFolder(parent)
if ~exist(parent,'dir'), mkdir(parent); end
base=fullfile(parent,['run_' datestr(now,'yyyymmdd_HHMMSS')]);
folder=base; k=1;
while exist(folder,'dir')
    folder=sprintf('%s_%02d',base,k); k=k+1;
end
[ok,msg]=mkdir(folder); assert(ok,msg);
end

function writeText(path,content)
fid=fopen(path,'w'); assert(fid>=0,'Cannot open text output: %s',path);
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',content);
end

function captionFile(out,number,name,text)
fid=fopen(fullfile(out,'Figure_Captions.txt'),'a');
assert(fid>=0,'Cannot write figure captions.');
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Figure %d - %s\n%s\n\n',number,name,text);
end

function counts=countPeaks(X)
% Count local maxima without a Signal Processing Toolbox dependency.
counts=sum(X(2:end-1,:)>X(1:end-2,:) & ...
    X(2:end-1,:)>=X(3:end,:),1);
end

function maxError=compareCourseHelper(Y,E,mu)
% Course output: [h,e,RAAN,i,omega,nu,a]. Main history: [a,e,i,RAAN,omega].
ix=unique(round(linspace(1,size(Y,1),80)));
maxError=zeros(1,5); used=0;
for k=ix
    if E(k,2)<=1e-6, continue; end % Course helper's circular convention.
    c=course_coe_from_sv(Y(k,1:3),Y(k,4:6),mu);
    mapped=c([7 2 4 3 5]); delta=mapped-E(k,:);
    delta(3:5)=atan2(sin(delta(3:5)),cos(delta(3:5)));
    assert(all(isfinite(delta)) && isreal(delta),'Nonfinite course-helper result.');
    maxError=max(maxError,abs(delta)); used=used+1;
end
assert(used>0,'No nonsingular states available for course-helper check.');
end

function writeRunTables(out,R)
caseName={'Problem 1 - J2';'Problems 2a/2b - drag'};
v=[R.coe1;R.coe2];
hp=v(:,1).*(1-v(:,2))-R.constants.R;
ha=v(:,1).*(1+v(:,2))-R.constants.R;
T=table(caseName,v(:,1),v(:,2),v(:,3),v(:,4),v(:,5),v(:,6), ...
    hp,ha,[NaN;R.beta0],'VariableNames',{'Case','a_km','e', ...
    'i_deg','RAAN_deg','argper_deg','nu_deg','hp_km','ha_km','CD_A_m_m2_kg'});
writetable(T,fullfile(out,'Initial_Conditions.csv'));
T=table({'RAAN';'Argument of perigee'},R.rateTheory_deg_day.', ...
    R.rateFit_deg_day.',R.rateGraph_deg_day.',R.rateErrorPct.', ...
    'VariableNames',{'Angle','Theory_deg_day','Fit_deg_day', ...
    'RoundedEndpoint_deg_day','FitDifference_percent'});
writetable(T,fullfile(out,'P1_Precession_Rates.csv'));
T=array2table([R.trials(:,1),R.trials(:,2),R.trials(:,2)/86400, ...
    100*R.trials(:,3)],'VariableNames', ...
    {'CD_A_m_m2_kg','Deorbit_s','Deorbit_days','HalfTargetError_percent'});
writetable(T,fullfile(out,'P2b_Search_Trials.csv'));
labels={'J2 nodal rate difference';'J2 perigee rate difference'; ...
    'J2 total energy drift';'J2 axial angular momentum drift'; ...
    'Two-body semimajor axis change';'Two-body eccentricity change'; ...
    'Drag inclination change';'Drag RAAN change'; ...
    'Baseline 80-km residual';'Selected 80-km residual'; ...
    'Baseline refinement time change';'Selected refinement time change'; ...
    'Nominal half-time error';'Refined half-time error'; ...
    'Course-helper semimajor-axis difference'; ...
    'Course-helper eccentricity/angle difference'; ...
    'Largest sampled drag energy increase'};
metric=[abs(R.rateErrorPct(:));R.energyDrift;R.hzDrift; ...
    R.twoBodyError(1:2).';R.planeError_deg(:);abs(R.eventResidual_km(:)); ...
    abs(R.fineDelta_s(:));abs(R.halfErrorPct);abs(R.fineHalfErrorPct); ...
    max([R.courseError1(1),R.courseError2(1)]); ...
    max([R.courseError1(2:5),R.courseError2(2:5)]); ...
    R.dragMaxEnergyIncrease];
limit=[2;2;1e-6;1e-6;1e-3;1e-7;1e-6;1e-6;1e-5;1e-5;60;60;10;10; ...
    1e-5;1e-7;1e-8];
units={'percent';'percent';'relative';'relative';'km';'dimensionless'; ...
    'deg';'deg';'km';'km';'s';'s';'percent';'percent';'km'; ...
    'dimensionless or rad';'km^2/s^2 per sampled increment'};
T=table(labels,metric,limit,units,metric<=limit, ...
    'VariableNames',{'Check','Value','UpperLimit','Units','Passed'});
writetable(T,fullfile(out,'Validation_Checks.csv'));
writeText(fullfile(out,'Results.json'),jsonencode(R));
end

function writeRunSummary(out,R)
fid=fopen(fullfile(out,'Run_Summary.txt'),'w');
assert(fid>=0,'Cannot open run summary.');
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Orbital Mechanics Solver - MATLAB COMPUTED RUN SUMMARY\n');
fprintf(fid,'Author: Dominic J. D''Aquin\nRevision: %d\n',R.revision);
fprintf(fid,'Run started: %s\nRun finished: %s\n',R.run_started,R.run_finished);
fprintf(fid,'MATLAB: %s\nComputer: %s\n',R.matlab_version,R.computer);
fprintf(fid,'Elapsed computation time: %.1f s\n\n',R.elapsed_s);
fprintf(fid,'MODEL, UNITS, AND ASSUMPTIONS\n');
fprintf(fid,'Earth-centered inertial equatorial XYZ; +Z north.\n');
fprintf(fid,'Position km, velocity km/s, integration time s, input angles deg.\n');
fprintf(fid,'mu = %.0f km^3/s^2; R = %.0f km; J2 = %.8g.\n', ...
    R.constants.mu,R.constants.R,R.constants.J2);
fprintf(fid,'P1: central gravity + J2 only. P2: central gravity + drag only.\n');
fprintf(fid,'Spherical exponential atmosphere stationary in the inertial frame.\n');
fprintf(fid,'No atmospheric rotation/winds/lift; constant CD*A/m [m^2/kg].\n');
fprintf(fid,'rho = rho0*exp(-(alt-h0)/H); alt,h0,H in km; rho in kg/m^3.\n');
fprintf(fid,'a_drag = -0.5*(CD*A/m)*rho*1000*norm(v_km)*v_km [km/s^2].\n');
fprintf(fid,'The factor 1000 converts the mixed SI/km quantities correctly.\n\n');

fprintf(fid,'PROBLEM 1 - INITIAL CONDITIONS AND PRECESSION CALCULATION\n');
writeSummaryInitial(fid,R.coe1,R.constants);
fprintf(fid,'p = a*(1-e^2) = %.6f km\n',R.p1_km);
fprintf(fid,'n = sqrt(mu/a^3) = %.12g rad/s\n',R.n1_rad_s);
fprintf(fid,'T = 2*pi/n = %.6f s = %.6f min\n',R.T1_s,R.T1_s/60);
fprintf(fid,'B = 1.5*J2*n*(R/p)^2 = %.12g rad/s\n',R.B_rad_s);
fprintf(fid,'Omega_dot = -B*cos(i); omega_dot = -B*(2.5*sin(i)^2-2).\n');
fprintf(fid,'cos(i)=%.9f; 2.5*sin(i)^2-2=%.9f\n', ...
    cosd(R.coe1(3)),2.5*sind(R.coe1(3))^2-2);
fprintf(fid,'Conversion: rad/s * (180/pi) * 86400 = deg/day.\n');
fprintf(fid,'Theory node/perigee rates [rad/s]: %.12g / %.12g\n', ...
    R.rateTheory_rad_s);
fprintf(fid,'Theory node/perigee rates [deg/day]: %.8f / %.8f\n', ...
    R.rateTheory_deg_day);
fprintf(fid,'Fitted node/perigee rates [deg/day]: %.8f / %.8f\n', ...
    R.rateFit_deg_day);
fprintf(fid,'Signed fit differences [percent]: %.6f / %.6f\n',R.rateErrorPct);
fprintf(fid,'Propagation duration: 40 initial periods = %.8f days.\n', ...
    40*R.T1_s/86400);
fprintf(fid,'First-four-period maxima counts [a,e,i,node-resid,peri-resid]: ');
fprintf(fid,'%d ',R.peakCounts); fprintf(fid,'\n');
fprintf(fid,'The angular residuals supplement the raw histories.\n\n');
fprintf(fid,'ROUNDED GRAPHICAL ESTIMATES - CONFIRM AGAINST FIGURE 3\n');
fprintf(fid,'Node endpoints %.1f -> %.1f deg; ',R.graphAngles_deg(:,1));
fprintf(fid,'perigee endpoints %.1f -> %.1f deg.\n',R.graphAngles_deg(:,2));
fprintf(fid,'Time span rounded to %.2f days.\n',R.graphDays);
fprintf(fid,'Node estimate = (%.1f - %.1f)/%.2f = %.4f deg/day.\n', ...
    R.graphAngles_deg(2,1),R.graphAngles_deg(1,1),R.graphDays,R.rateGraph_deg_day(1));
fprintf(fid,'Perigee estimate = (%.1f - %.1f)/%.2f = %.4f deg/day.\n', ...
    R.graphAngles_deg(2,2),R.graphAngles_deg(1,2),R.graphDays,R.rateGraph_deg_day(2));
fprintf(fid,'These are rounded endpoint estimates, not least-squares fit rates.\n');
fprintf(fid,'Small theory/fit differences are expected: initial osculating\n');
fprintf(fid,'elements enter first-order averaged formulas; direct integration\n');
fprintf(fid,'retains short-period and higher-order effects.\n\n');

fprintf(fid,'PROBLEM 2a - DRAG AND APPROXIMATE CIRCULARIZATION\n');
writeSummaryInitial(fid,R.coe2,R.constants);
fprintf(fid,'Baseline CD*A/m = %.8f m^2/kg.\n',R.beta0);
fprintf(fid,'For example CD=2, A=0.1 m^2, m=100 kg yields 0.002 m^2/kg.\n');
fprintf(fid,'Near-circle criterion: first descending crossing of ha-hp=%.3f km.\n', ...
    R.constants.gapTol);
fprintf(fid,'This is approximate circularization, not exact permanent equality.\n');
fprintf(fid,'Time = %.6f s = %.8f days.\n',R.tc_s,R.tc_s/86400);
fprintf(fid,'At event: a = %.6f km; e = %.10g.\n', ...
    (R.hp_circle_km+R.ha_circle_km)/2+R.constants.R,R.e_circle);
fprintf(fid,'hp = %.6f km; ha = %.6f km; gap = %.6f km.\n', ...
    R.hp_circle_km,R.ha_circle_km,R.ha_circle_km-R.hp_circle_km);
if ~isempty(R.tc_secondary_s)
    fprintf(fid,'Secondary %.3f km gap first reached at %.8f days; ', ...
        R.constants.gapCheck,R.tc_secondary_s(1)/86400);
    fprintf(fid,'time change %.3f s.\n',R.tc_secondary_s(1)-R.tc_s);
else
    fprintf(fid,'Secondary %.3f km gap was not reached before 80 km.\n',R.constants.gapCheck);
end
fprintf(fid,'Apogee initially falls faster because drag is strongest near perigee.\n');
fprintf(fid,'i and RAAN stay fixed for this stationary spherical atmosphere.\n');
fprintf(fid,'omega becomes sensitive as e decreases; this is not plane rotation.\n\n');

fprintf(fid,'PROBLEM 2b - FIRST ACTUAL 80 KM CROSSING AND HALF-TIME PARAMETER\n');
fprintf(fid,'Terminal event: norm(r)-6378-80=0, descending crossing.\n');
fprintf(fid,'Osculating perigee reaching 80 km does NOT terminate the run.\n');
fprintf(fid,'Baseline time = %.6f s = %.8f days, CD*A/m=%.8f m^2/kg.\n', ...
    R.t80_s,R.t80_s/86400,R.beta0);
fprintf(fid,'Half-time target = %.6f s = %.8f days.\n', ...
    R.halfTarget_s,R.halfTarget_s/86400);
fprintf(fid,'Selected CD*A/m = %.8f m^2/kg.\n',R.betaHalf);
fprintf(fid,'Selected time = %.6f s = %.8f days.\n',R.tHalf_s,R.tHalf_s/86400);
fprintf(fid,'Error = 100*(t_selected/(t_baseline/2)-1) = %.6f percent.\n', ...
    R.halfErrorPct);
fprintf(fid,'Required absolute error <= 10 percent of the HALF-TIME target.\n');
fprintf(fid,'Process: inverse-beta slow-decay scaling motivated a 2*beta trial.\n');
fprintf(fid,'Each trial is a new full Cartesian integration from the same state.\n');
if size(R.trials,1)==1
    fprintf(fid,'The first doubled-beta trial met the tolerance; no further search needed.\n');
else
    fprintf(fid,'Bracketing/bisection followed; %d trials recorded.\n',size(R.trials,1));
end
fprintf(fid,'All tested values and errors are in P2b_Search_Trials.csv.\n\n');

fprintf(fid,'VALIDATION RESULTS\n');
fprintf(fid,'All programmed checks passed during THIS MATLAB run.\n');
fprintf(fid,'J2 relative total energy / h_z drifts: %.3g / %.3g.\n', ...
    R.energyDrift,R.hzDrift);
fprintf(fid,'Two-body max delta a [km] / delta e: %.3g / %.3g.\n',R.twoBodyError(1:2));
fprintf(fid,'Drag max delta i / delta RAAN [deg]: %.3g / %.3g.\n',R.planeError_deg);
fprintf(fid,'Largest sampled drag-energy increment: %.8g km^2/s^2.\n', ...
    R.dragMaxEnergyIncrease);
fprintf(fid,'Baseline / selected 80-km residual [km]: %.3g / %.3g.\n', ...
    R.eventResidual_km);
fprintf(fid,'Refinement: RelTol 1e-10 -> 2e-11; AbsTol /5; MaxStep 240 -> 120 s.\n');
fprintf(fid,'Fine-minus-nominal baseline / selected time [s]: %.6f / %.6f.\n', ...
    R.fineDelta_s);
fprintf(fid,'Refined half-time error: %.6f percent.\n',R.fineHalfErrorPct);
fprintf(fid,'Course helper checked against 80 sampled nonsingular states per case.\n');
fprintf(fid,'J2 max differences [a(km),e,i(rad),RAAN(rad),omega(rad)]: ');
fprintf(fid,'%.3g ',R.courseError1);fprintf(fid,'\n');
fprintf(fid,'Drag max differences in same order: ');
fprintf(fid,'%.3g ',R.courseError2);fprintf(fid,'\n\n');
fprintf(fid,'SOURCES\n');
fprintf(fid,'Curtis, Orbital Mechanics for Engineering Students, 1st ed. (2005):\n');
fprintf(fid,'pp.159-161 Alg.4.1; pp.172-175 Eqs.4.35,4.36,4.44/Alg.4.2;\n');
fprintf(fid,'pp.177-180, especially p.179 Eqs.4.47-4.48; p.553 Eq.11.1.\n');
fprintf(fid,'AE429 Oct 7 slides 3-5; Oct 12 slide 2 and slides 3-5.\n');
fprintf(fid,'Instructor-supplied coe_from_sv.m (local copy, numeric acos guards).\n\n');
fprintf(fid,'FILES FOR REVIEW AND FINAL ASSEMBLY\n');
fprintf(fid,'Six figures: PNG, PDF, and editable FIG; see Figure_Captions.txt.\n');
fprintf(fid,'Four histories: elements, Cartesian states, actual/apsidal altitudes.\n');
fprintf(fid,'Summary tables, JSON, MAT data, console log, and validation CSV.\n');
fprintf(fid,'MATLAB_Code_Appendix.txt contains the exact source used for this run.\n');
fprintf(fid,'j2_and_drag_propagator.m is retained to meet the actual .m-file requirement.\n');
fprintf(fid,'A plain .txt alone cannot contain the required plotted histories.\n');
fprintf(fid,'Return AE429_HW3_Return.zip for validation before final assembly.\n');
end

function writeSummaryInitial(fid,E,C)
fprintf(fid,'[a,e,i,RAAN,omega,nu] = [%.6f %.10f %.6f %.6f %.6f %.6f]\n',E);
fprintf(fid,'Units: a km; e dimensionless; all input angles in deg.\n');
fprintf(fid,'Initial perigee / apogee altitudes = %.6f / %.6f km.\n', ...
    E(1)*(1-E(2))-C.R,E(1)*(1+E(2))-C.R);
end

function x=safeAcos(x)
% Numerical guard on the instructor routine's inverse-cosine arguments.
x=acos(max(-1,min(1,x)));
end

%% LOCAL COPY OF INSTRUCTOR-SUPPLIED COE_FROM_SV
% Source: supplied coe_from_sv.m, Curtis Algorithm 4.1.
% Adaptations: local function name, V units comment, and safeAcos guards.
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  function coe = course_coe_from_sv(R,V,mu)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
% This function computes the classical orbital elements (coe)
% from the state vector (R,V) using Algorithm 4.1.
%
  mu   - gravitational parameter (km^3/s^2)
  R    - position vector in the geocentric equatorial frame (km)
  V    - velocity vector in the geocentric equatorial frame (km/s)
  r, v - the magnitudes of R and V
  vr   - radial velocity component (km/s)
  H    - the angular momentum vector (km^2/s)
  h    - the magnitude of H (km^2/s)
  incl - inclination of the orbit (rad)
  N    - the node line vector (km^2/s)
  n    - the magnitude of N
  cp   - cross product of N and R
  RA   - right ascension of the ascending node (rad)
  E    - eccentricity vector
  e    - eccentricity (magnitude of E)
  eps  - a small number below which the eccentricity is considered
         to be zero
  w    - argument of perigee (rad)
  TA   - true anomaly (rad)
  a    - semimajor axis (km)
  pi   - 3.1415926...
  coe  - vector of orbital elements [h e RA incl w TA a]

  User M-functions required: None
%}
% ---------------------------------------------

%eps = 0;
eps = 1.e-6;

r    = norm(R);
v    = norm(V);

vr   = dot(R,V)/r;

H    = cross(R,V);
h    = norm(H);

%...Equation 4.7:
incl = safeAcos(H(3)/h);

%...Equation 4.8:
N    = cross([0 0 1],H);
n    = norm(N);

%...Equation 4.9 (incorporating the case incl = 0):
if incl ~= 0 %Inclined orbit
    RA = safeAcos(N(1)/n);
    if N(2) < 0
        RA = 2*pi - RA;
    end
else %Equatorial orbit
    RA = 0;
end

%...Equation 4.10:
E = 1/mu*((v^2 - mu/r)*R - r*vr*V);
e = norm(E);

%...Equation 4.12 (incorporating the cases incl = 0 and e = 0):
if incl ~= 0   %Inclined orbit
    if e > eps %Non-circular orbit
        w = safeAcos(dot(N,E)/n/e);
        if E(3) < 0
            w = 2*pi - w;
        end
    else       %Circular orbit
        w = 0;
    end 
else %Equatorial orbit
    if e > eps %Non-circular orbit
        w = safeAcos(E(1)/e);
        if E(2) <0
            w = 2*pi - w;
        end
    else       %Circular orbit 
        w = 0;
    end
end

%...Equation 4.13a (incorporating the cases incl = 0 and e = 0):
if incl ~= 0   %Inclined orbit
    if e > eps %Non-circular orbit
        TA = safeAcos(dot(E,R)/e/r);
        if vr < 0
            TA = 2*pi - TA;
        end 
    else       %Circular orbit
        TA = safeAcos(dot(N,R)/n/r);
        if R(3) < 0
            TA = 2*pi - TA;
        end
    end
else           %Equatorial orbit
    if e > eps %Non-circular orbit
        TA = safeAcos(dot(E,R)/e/r);
        if vr < 0
            TA = 2*pi - TA;
        end 
    else       %Circular orbit
        TA = safeAcos(R(1)/r);
        if R(2) < 0
            TA = 2*pi - TA;
        end
    end
end

%...Equation 4.62 (a < 0 for a hyperbola):
a = h^2/mu/(1 - e^2);

coe = [h e RA incl w TA a];

end  %coe_from_sv
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

