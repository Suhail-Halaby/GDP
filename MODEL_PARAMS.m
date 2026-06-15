%% Inertial Parameters
mass = 24e3;                 % Aircraft total mass [kg]

Ixx = 1.8e5;                 % Roll inertia [kg m^2]
Iyy = 9.0e5;                 % Pitch inertia [kg m^2]
Izz = 1.0e6;                 % Yaw inertia [kg m^2]
Ixz = -2.0e4;                % Cross inertia [kg m^2]

%% Geometry
sRef = 80.0;                 % Wing reference area [m^2]
sH = 18.0;                   % Horizontal tail area [m^2]
sV = 12.0;                   % Vertical tail area [m^2]

aspectRatioWing = 9.5;       % Wing aspect ratio [-]
aspectRatioHTail = 4.0;      % Horizontal tail aspect ratio [-]

cBar = 3.2;                  % Mean aerodynamic chord [m]
b = 28.0;                    % Wingspan [m]

xCG = 13.5;                  % Center of gravity [m]
xW = 14.3;                   % Wing aerodynamic center [m]
xH = 27.0;                   % Horizontal tail aerodynamic center [m]

lT = -0.8;                   % Engine vertical offset from CG [m]

%% Wing Aerodynamics
aW = 5.5;                    % Wing lift curve slope [1/rad]
cL0W = 0.30;                 % Wing zero-AoA lift coefficient [-]
iW = deg2rad(2.0);           % Wing incidence angle [rad]

eW = 0.82;                   % Wing Oswald efficiency factor [-]

%% Horizontal Tail Aerodynamics
aH = 4.0;                    % Tail lift curve slope [1/rad]
cL0H = 0.0;                  % Tail zero-AoA lift coefficient [-]

eH = 0.85;                   % Tail Oswald efficiency factor [-]

dEpsilonAlpha = 0.35;        % Downwash gradient dε/dα [-]

%% Vertical Tail Aerodynamics
aV = 2.6;                    % Vertical tail lift curve slope [1/rad]

%% Elevator Effectiveness
aE = 0.9;                    % Elevator effectiveness [1/rad]

%% Rudder Effectiveness
aR = 1.0;                    % Rudder effectiveness [1/rad]

%% Drag
cD0 = 0.022;                 % Zero-lift drag coefficient [-]

%% Pitching Moments
cM0W = -0.08;                % Wing zero-lift pitching moment coefficient [-]

%% Propulsion
engineTiltAngle = deg2rad(0);

%% Roll Stability / Control
cLBeta = -0.06;              % Dihedral effect [1/rad]
cLdA = 0.10;                 % Aileron effectiveness [1/rad]

%% Directional Stability / Control
cNBeta = 0.12;               % Directional static stability [1/rad]
cNdR = -0.08;                % Rudder yaw effectiveness [1/rad]

%% Actuator Dynamics
elevatorTimeConst = 0.05;
aileronTimeConst = 0.05;
rudderTimeConst = 0.1;
trimTimeConst = 0.8;
engineTimeConst = 0.35;





%% ================ LINEARIZATION ================ %%
%% ===================== Environment (NOT in your param block) ===========
g   = 9.81;          % gravity [m/s^2]
rho = 1.0;           % air density [kg/m^3]  <-- SET for your altitude

%% ===================== Pack params into a struct =======================
P.m=mass; P.g=g;
P.I = [Ixx 0 -Ixz; 0 Iyy 0; -Ixz 0 Izz];   % tensor; Ixz = product of inertia ∫xz dm
                                            % (flip the two -Ixz signs if your convention differs)
P.iH = 0;            % stabilizer incidence; overwritten by trim, then frozen
P.rho=rho; P.engineTiltAngle=engineTiltAngle;
P.sRef=sRef; P.sH=sH; P.sV=sV; P.cBar=cBar;
P.aW=aW; P.aH=aH; P.aV=aV; P.cL0W=cL0W; P.cL0H=cL0H;
P.aspectRatioWing=aspectRatioWing; P.aspectRatioHTail=aspectRatioHTail;
P.eW=eW; P.eH=eH; P.iW=iW; P.dEpsilonAlpha=dEpsilonAlpha;
P.aE=aE; P.aR=aR; P.cD0=cD0; P.cM0W=cM0W;
P.xCG=xCG; P.xW=xW; P.xH=xH; P.lT=lT;
P.b=b; P.cLBeta=cLBeta; P.cLdA=cLdA; P.cNBeta=cNBeta; P.cNdR=cNdR;

%% ===================== Trim: steady wings-level flight ==================
U0trim = 120;        % trim body-x speed [m/s]  <-- SET
% Unknowns z = [w; iH; thrust]; dE=dA=dR=0, gamma=0 (stabilizer trim).
z = [2; 0; 2e4];                         % guess [w, iH, thrust]
for k = 1:50
    R = trimResidual(z, P, U0trim);
    if norm(R) < 1e-10, break; end
    J = fdJac(@(zz) trimResidual(zz, P, U0trim), z);
    z = z - J\R;
end
wTrim = z(1);  P.iH = z(2);  thrustTrim = z(3);
thetaTrim = atan2(wTrim, U0trim);        % gamma = 0

x0 = [U0trim; wTrim; 0; thetaTrim; 0; 0; 0; 0; 0];   % [U W q theta V p r phi psi]
u0 = [0; 0; 0; thrustTrim];                          % [dE dA dR thrust]

fprintf('Trim: U=%.1f, alpha=%.2f deg, iH=%.2f deg, thrust=%.0f N | resid=%.1e\n', ...
    U0trim, rad2deg(atan2(wTrim,U0trim)), rad2deg(P.iH), thrustTrim, ...
    norm(trimResidual(z,P,U0trim)));

%% ===================== Linearise =======================================
A = fdJac(@(x) stateDerivative(x, u0, P), x0);   % 9x9
B = fdJac(@(u) stateDerivative(x0, u, P), u0);   % 9x4


%% ===================== Mass Matrix =====================================

% Aerodynamic acceleration derivatives
XuDot = 0;
XwDot = 0;
ZwDot = 0;
MwDot = 0;

% Descriptor-form mass matrix
M = [
    mass - XuDot,   -XwDot,        0,      0,      0,      0,      0, 0, 0;
    0,              mass-ZwDot,    0,      0,      0,      0,      0, 0, 0;
    0,              -MwDot,        Iyy,    0,      0,      0,      0, 0, 0;
    0,              0,             0,      1,      0,      0,      0, 0, 0;

    0,              0,             0,      0,      mass,   0,      0, 0, 0;
    0,              0,             0,      0,      0,      Ixx,   -Ixz,0, 0;
    0,              0,             0,      0,      0,     -Ixz,    Izz,0, 0;
    0,              0,             0,      0,      0,      0,      0, 1, 0;
    0,              0,             0,      0,      0,      0,      0, 0, 1
];

%% ===================== Inverse Mass Matrix =============================

Minv = M \ eye(size(M));

disp('Mass Matrix M =');
disp(M);

disp('Inverse Mass Matrix M^{-1} =');
disp(Minv);

%% ===================== Slices for the pitch axis =======================
lonIdx = [1 2 3 4];                      % U W q theta
Alon = A(lonIdx, lonIdx);
Blon = B(lonIdx, [1 4]);                 % elevator, thrust
Asp  = A([2 3],[2 3]);                   % short period [W q]

disp('A ='); disp(A);  disp('B ='); disp(B);
Arr = A;
Br = B;
Mrr = M;
save('rigidMatricies.mat','Arr','Br','Mrr')


fprintf('Longitudinal eigenvalues:\n');  disp(eig(Alon));
fprintf('Short-period [W q] eigenvalues:\n'); disp(eig(Asp));
fprintf('Natural Frequencies (Long):\n'); disp(1/(2*pi)*unique(abs(eig(Alon))));

%% ===================== Local functions =================================
function xdot = stateDerivative(x, ctrl, P)
    u=x(1); w=x(2); qPitch=x(3); theta=x(4);
    v=x(5); pRoll=x(6); rYaw=x(7); phi=x(8);    % psi=x(9) inert

    dE=ctrl(1); dA=ctrl(2); dR=ctrl(3); thrust=ctrl(4);
    velBody=[u;v;w];  Omega=[pRoll;qPitch;rYaw];  act=[dE;dA;dR;P.iH;thrust];

    [F,M] = ForceTorqueModel(velBody, Omega, act, ...
        P.rho, P.engineTiltAngle, P.sRef, P.sH, P.sV, P.cBar, ...
        P.aW, P.aH, P.aV, P.cL0W, P.cL0H, ...
        P.aspectRatioWing, P.aspectRatioHTail, P.eW, P.eH, ...
        P.iW, P.dEpsilonAlpha, P.aE, P.aR, P.cD0, P.cM0W, ...
        P.xCG, P.xW, P.xH, P.lT, P.b, P.cLBeta, P.cLdA, P.cNBeta, P.cNdR);

    m=P.m; g=P.g;
    gx=-g*sin(theta); gy=g*cos(theta)*sin(phi); gz=g*cos(theta)*cos(phi);

    udot = F(1)/m + gx - (qPitch*w - rYaw*v);
    vdot = F(2)/m + gy - (rYaw*u  - pRoll*w);
    wdot = F(3)/m + gz - (pRoll*v - qPitch*u);

    OmegaDot = P.I \ (M - cross(Omega, P.I*Omega));
    pdot=OmegaDot(1); qdot=OmegaDot(2); rdot=OmegaDot(3);

    phidot   = pRoll + (qPitch*sin(phi)+rYaw*cos(phi))*tan(theta);
    thetadot = qPitch*cos(phi) - rYaw*sin(phi);
    psidot   = (qPitch*sin(phi)+rYaw*cos(phi))/cos(theta);

    xdot = [udot; wdot; qdot; thetadot; vdot; pdot; rdot; phidot; psidot];
end

function R = trimResidual(z, P, U0)
    w=z(1); P.iH=z(2); thrust=z(3);
    theta=atan2(w,U0);
    x=[U0; w; 0; theta; 0;0;0;0;0];
    xdot=stateDerivative(x,[0;0;0;thrust],P);
    R=xdot(1:3);                          % udot, wdot, qdot
end

function J = fdJac(fun, z)
    f0=fun(z); n=numel(z); J=zeros(numel(f0),n);
    for i=1:n
        h=1e-6*max(1,abs(z(i)));
        zp=z; zp(i)=zp(i)+h;  zm=z; zm(i)=zm(i)-h;
        J(:,i)=(fun(zp)-fun(zm))/(2*h);
    end
end

function [F, M] = ForceTorqueModel(U, Omega,...
    actuatorPositions, ...
    rho, ...
    engineTiltAngle, sRef, sH, sV, cBar, ...
    aW, aH, aV, ...
    cL0W, cL0H, ...
    aspectRatioWing, aspectRatioHTail, ...
    eW, eH, ...
    iW, dEpsilonAlpha, ...
    aE, aR, ...
    cD0, cM0W, ...
    xCG, xW, xH, lT, ...
    b, cLBeta, cLdA, cNBeta, cNdR)

    dE = actuatorPositions(1);
    dA = actuatorPositions(2);
    dR = actuatorPositions(3);
    iH = actuatorPositions(4);
    thrust = actuatorPositions(5);
    
    q = 0.5*rho*dot(U, U);
    
    alpha = atan2(U(3), U(1));
    
    Vxz = sqrt(U(1)^2 + U(3)^2);
    beta = atan2(U(2), Vxz);
    
    % Aerodynamic Coefficients
    cLW = cL0W + aW * (alpha + iW);
    
    cLH = cL0H ...
        + aH * (1 - dEpsilonAlpha) * (alpha + iH) ...
        - aE * dE;
    
    cL = cLW + sH / sRef * cLH;
    
    cD = cD0 ...
        + cLW^2 / (pi * aspectRatioWing * eW) ...
        + sH / sRef * (cLH^2 / (pi * aspectRatioHTail * eH));
    
    cY = sV / sRef * (-aV * beta + aR * dR);
    
    % Forces
    Fx = thrust * cos(engineTiltAngle) ...
        - q * sRef * (cD * cos(alpha) - cL * sin(alpha));
    
    Fy = q * sRef * cY;
    
    Fz = -thrust * sin(engineTiltAngle) ...
        - q * sRef * (cL * cos(alpha) + cD * sin(alpha));
    
    F = [Fx; Fy; Fz];
    
    % Moments
    cM = cM0W ...
        + (xCG - xW) / cBar * cLW ...
        + sH * (xCG - xH) / (sRef * cBar) * cLH;
    My = thrust * lT ...
        + q * sRef * cBar * cM;
    
    cL_roll = cLBeta * beta + cLdA * dA;
    Mx = q * sRef * b * cL_roll;
    
    cN = cNBeta * beta + cNdR * dR;
    Mz = q * sRef * b * cN;
    
    M = [Mx; My; Mz];

end