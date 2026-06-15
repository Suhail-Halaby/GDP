clc
close all
clear

load('externalInfo.mat')

syms x y z u v w p q r real
syms phi theta psi
syms u_dot v_dot w_dot p_dot q_dot r_dot real
syms U_inf a b rho Cl_alpha Cl_beta alpha_0 real

% define orientation of the panel
syms Twist Gamma Sweep
[cHat,sHat,nHat,R_nb] = panelFrame(Sweep,Gamma,Twist);

% alpha_0 is zero lift angle of attack in radians
X = [u; v; w; p; q; r];
X_dot = [u_dot;v_dot;w_dot;p_dot;q_dot;r_dot];

V = [u; v; w];

omega = [p;q;r];
omega_dot = [p_dot;q_dot;r_dot];
pos = [x;y;z];
accel = [u_dot;v_dot;w_dot];


vLocal = V + cross(omega,pos);
aLocal = accel + cross(omega_dot,pos) + cross(omega,cross(omega,pos));

% all params:
allParams = [U_inf; a; b; rho; Cl_alpha; alpha_0 ; x ; y ; z ; Sweep ; Gamma ; Twist];
disp('Step 1 Complete: symbolic initialization')
%% Aerodynamic forces stemming from body rotations

% projected element velocities
V2D = vLocal - dot(vLocal,sHat)*sHat; % gets rid of spanwise flow component

Vc = dot(V2D,-cHat);
Vn = dot(V2D,nHat);

Vc_dot = dot(aLocal,-cHat);
Vn_dot = dot(aLocal,nHat);

% angles and plunge velocities

alpha = atan2(dot(V2D,nHat), dot(V2D,-cHat));
alpha_dot = ( Vc*Vn_dot - Vc_dot*Vn ) / ( Vc^2 + Vn^2 ) ;
h_dot = Vn;

disp('Step 2 Complete: symbolic expression of pitch and plunge due to r-states')

%% lift expression:
% recall that lift acts perpendicular to direction of the flow

L_scalar  = (rho*(U_inf^2)*b*Cl_alpha) * ...
    ( alpha + (h_dot / U_inf) + (alpha_dot*b*(0.5-a) / U_inf) - alpha_0 );

M_scalar  = (rho*(U_inf^2)*b^2*Cl_alpha*(0.5+a)) * ...
    ( alpha + (h_dot / U_inf) + (alpha_dot*b*(0.5-a) / U_inf) - alpha_0 );

% transform into body frame:

L_vec = L_scalar * ( nHat );
M_vec = M_scalar * ( sHat );

% double check:

% X0 = [100;0;0;0;0;0];
% X_dot0 = [0;0;0;0;0;0;];
% L_try = subs(L_vec, [X;X_dot], [X0;X_dot0]);
% M_try = subs(M_vec, [X;X_dot], [X0;X_dot0]);

disp('Step 3 Complete: symbolic expression of forcing vectors due to r-states')

%% Jacobians

% order of states
% [u v w p q r]
% [u_dot v_dot w_dot p_dot q_dot r_dot]

X0 = [100;0;0;0;0;0];
X_dot0 = [0;0;0;0;0;0];

Lift_Jac = jacobian(L_vec,X);
Lift_Jac = subs(Lift_Jac,[X;X_dot],[X0;X_dot0]);

Lift_Jac_SO = jacobian(L_vec,X_dot);
Lift_Jac_SO = subs(Lift_Jac_SO,[X;X_dot],[X0;X_dot0]);

Moment_Jac = jacobian(M_vec,X);
Moment_Jac = subs(Moment_Jac,[X;X_dot],[X0;X_dot0]);

Moment_Jac_SO = jacobian(M_vec,X_dot);
Moment_Jac_SO = subs(Moment_Jac_SO,[X;X_dot],[X0;X_dot0]);

Faero_node_lin = [ [Lift_Jac,zeros(3)] ; [Moment_Jac,zeros(3)] ];
Faero_node_lin_SO = [ [Lift_Jac_SO,zeros(3)] ; [Moment_Jac_SO,zeros(3)] ];

F_aero = matlabFunction(Faero_node_lin, 'Vars', {allParams});
F_aero_SO = matlabFunction(Faero_node_lin_SO, 'Vars', {allParams});

% next sub in physical constants 

disp('Step 4 Complete: linearization of forcing vectors due to r-states')
%% Graviational and Inertial Forces

% symbolic rotation matricies
Rz = [ cos(phi) -sin(phi) 0;
       sin(phi)  cos(phi) 0;
            0         0    1];
Ry = [ cos(theta) 0 sin(theta);
            0     1     0;
      -sin(theta) 0 cos(theta)];
Rx = [1      0           0;
      0 cos(psi) -sin(psi);
      0 sin(psi)  cos(psi)];

% Body -> Earth rotation
R_be = Rz * Ry * Rx;

% Earth gravity vector
g_e = [0;0;-9.81];

% Gravity expressed in body frame
g_b = simplify(R_be.' * g_e);

% don't forget mass matrix
net_trans_accel = aLocal + g_b;

Eul_eq = [0 deg2rad(0) 0]';

% note that gravity is the only first order force
Inert_Jac_GRV = jacobian(net_trans_accel, [X;phi;theta;psi]);
Inert_Jac_GRV = subs(Inert_Jac_GRV, [X;X_dot;phi;theta;psi] , [X0;X_dot0;Eul_eq]);

Inert_Jac_SO = jacobian(net_trans_accel, X_dot);
Inert_Jac_SO = subs(Inert_Jac_SO, [X;X_dot;phi;theta;psi] , [X0;X_dot0;Eul_eq]);



disp('Step 5 Complete: linearization of gravitational and inertial forces')



%% Structural Interactions
syms U1 U2 U3 UR1 UR2 UR3 real
syms U1_dot U2_dot U3_dot UR1_dot UR2_dot UR3_dot real
% resolve node rotations into wind frame
    % 1.
    % find the effective change in alpha due to change in rotations and
    % positions of the nodes

    % 2.
    % same, but now with rates, change in alpha 

% need to go from global frame (in which the dofs are represnted)
% to local space (frame defined by nHat,cHat,sHat)

% R_nb = [cHat sHat nHat]
R_bn = R_nb';

% global frame deflections in element frame
U_elem = R_bn * [U1;U2;U3];
UR_elem = R_bn * [UR1;UR2;UR3];

Udot_elem = R_bn * [U1_dot;U2_dot;U3_dot];
URdot_elem = R_bn * [UR1_dot;UR2_dot;UR3_dot];

% impact on angle of attack and plunge

% Aerodynamic interpretations (only valid in element frame)
delta_Alpha    =  UR_elem(2);       % rotation about span axis
delta_Hdot     = -Udot_elem(3);     % normal velocity (plunge)
delta_Alphadot =  URdot_elem(2);    % rotation rate about span axis


% use prev. forcing func (adjusted)
L_scalar  = (rho*(U_inf^2)*b*Cl_alpha) * ...
    ( delta_Alpha + (delta_Hdot / U_inf) + (delta_Alphadot*b*(0.5-a) / U_inf));
% moment
M_scalar  = (rho*(U_inf^2)*b^2*Cl_alpha*(0.5+a)) * ...
    ( delta_Alpha + (delta_Hdot / U_inf) + (delta_Alphadot*b*(0.5-a) / U_inf));
% vectors
L_vec = L_scalar * (nHat);
M_vec = M_scalar * (sHat);

disp('Step 6 Complete: symbolic exrpessions for aero forces due to s-states')

%% 
% take jacobians -- only for one node (note that cross elem influence is
% minimal)
Xs = [U1;U2;U3;UR1;UR2;UR3];
Xs_dot = [U1_dot;U2_dot;U3_dot;UR1_dot;UR2_dot;UR3_dot];

Xs0 = zeros(6,1);
Xs_dot0 = zeros(6,1);

Lift_Jac = jacobian(L_vec,Xs);
Lift_Jac = subs(Lift_Jac,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

Lift_Jac_SO = jacobian(L_vec,Xs_dot);
Lift_Jac_SO = subs(Lift_Jac_SO,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

Moment_Jac = jacobian(M_vec,Xs);
Moment_Jac = subs(Moment_Jac,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

Moment_Jac_SO = jacobian(M_vec,Xs_dot);
Moment_Jac_SO = subs(Moment_Jac_SO,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);
% forcing funcs (6x6)
Fstruct_node_lin = [ Lift_Jac ; Moment_Jac ];
Fstruct_node_lin_SO = [ Lift_Jac_SO ; Moment_Jac_SO ];

disp('Step 7 Complete: linearized aero/structural forces due to s-states')

%% Impact on rigid body dynamics Ars

syms x_cg y_cg z_cg

% Longitudinal Derivatives 

% X - force derivatives
X_i_exp =  L_vec(1);
X_i =  jacobian(X_i_exp,Xs);
X_i =  subs(X_i,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

% Z - force derivatives
Z_i_exp =  L_vec(3);
Z_i =  jacobian(Z_i_exp,Xs);
Z_i =  subs(Z_i,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

% Q - moment bout aircraft y derivatives
Q_i_exp  = M_vec(1) - (x-x_cg)*L_vec(3) - (z-z_cg)*L_vec(1);
Q_i =  jacobian(Q_i_exp,Xs);
Q_i =  subs(Q_i,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

% Lateral Derivatives

% Y - side force
Y_i_exp =  L_vec(2);
Y_i =  jacobian(Y_i_exp,Xs);
Y_i =  subs(Y_i,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

% L - rolling moment
L_i_exp = M_vec(2) - (y-y_cg)*L_vec(3) - (z-z_cg)*L_vec(2);
L_i =  jacobian(L_i_exp,Xs);
L_i =  subs(L_i,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

% N - yawing moment
N_i_exp = M_vec(3) - (x-x_cg)*L_vec(2) - (y-y_cg)*L_vec(1);
N_i =  jacobian(N_i_exp,Xs);
N_i =  subs(N_i,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

% cols. of A_rs for a single element

Ars_i = [X_i;Y_i;Z_i;L_i;Q_i;N_i];

Ars_ifunc = matlabFunction(Ars_i, 'Vars', {allParams});


disp('Step 8 Complete: linearized rigid body forcing due to s-states')
%% Assembly

Ars_FO = zeros( 9, 6*size(Coords,1) );

Asr_FO = zeros( 6*size(Coords,1) , 9 );
Asr_SO = zeros( 6*size(Coords,1) , 9 );

Ass_FO = zeros( 6*size(Coords,1) , 6*size(Coords,1) );
Ass_SO = zeros( 6*size(Coords,1) , 6*size(Coords,1) );

allGRV = zeros(6*size(Coords,1) , 9);
allTransAccel = zeros(6*size(Coords,1) , 9);

inputParams = [100; 0.25 ;0.5 ; 1.225 ; 2*pi ; deg2rad(2)];

%% Inertial and Graviational Acceleration Populated
for i = 1:size(Coords,1)

    nodePos = Coords(i,2:4)';
    allGRV( 6*(i-1) + (1:3)' , : ) = Inert_Jac_GRV;
    allTransAccel( 6*(i-1) + (1:3)' , : ) =  [subs(Inert_Jac_SO,[x;y;z],nodePos), zeros(3)];
end

%% Populate Aeronodes
xcg = 5;
ycg = 0;
zcg = 0;

disp('Populating Matricies ... Please Hold ...')

for i = 1:size(aeroData,1)
    if ~isempty(aeroData{i})
        node_Ids = aeroData{i}(1,:);
        for j = 1:length(node_Ids)
            fprintf('\rProgress for structural component %d: %d / %d', i,j,length(node_Ids));
            % node coords
            nodePos = aeroData{i}(3:5,j);
            % panel length
            L = aeroData{i}(2,j);
            % populate values
            inputParams = aeroData{i}(6:11,j);
            % placholders
            Swp = 0;
            Gam = 0;
            Tws = 0;
            
            % all param values:
            allParVals = [inputParams;nodePos; Swp; Gam;Tws];

            % do the subs
            Faero_node = F_aero(allParVals);
            Faero_node_SO = F_aero_SO(allParVals);
    
            Fstruct_node = subs(Fstruct_node_lin, allParams , allParVals );
            Fstruct_node_SO = subs(Fstruct_node_lin_SO, allParams , allParVals );
            
            Ars_i_sub = Ars_ifunc(allParvals);
            % find the node entry

            row_idx = find(Coords(:,1) == node_Ids(j), 1);

            % populate force matrix
            

            Ars_FO(1:6, 6*(row_idx-1) + (1:6)') = Ars_i_sub;   

            Asr_FO( 6*(row_idx-1) + (1:6)' , : ) = Asr_FO( 6*(row_idx-1) + (1:6)' , : )  + L*Faero_node;
            Asr_SO( 6*(row_idx-1) + (1:6)' , : ) = Asr_SO( 6*(row_idx-1) + (1:6)' , : ) + L*Faero_node_SO ;

            Ass_FO( 6*(row_idx-1) + (1:6)' , 6*(row_idx-1) + (1:6)' ) = ...
                         Ass_FO( 6*(row_idx-1) + (1:6)' , 6*(row_idx-1) + (1:6)' )  + L*Fstruct_node;
            Ass_SO( 6*(row_idx-1) + (1:6)' , 6*(row_idx-1) + (1:6)' ) = ...
                         Ass_SO( 6*(row_idx-1) + (1:6)' , 6*(row_idx-1) + (1:6)' )  + L*Fstruct_node_SO;
        end
    end
end


Asr_FO = Asr_FO + massMatrix*allGRV;
Asr_SO = Asr_SO + massMatrix*allTransAccel;

save('stripMatricies','Ars_FO','Ass_FO','Asr_FO','Ass_SO','Asr_SO')



%% Helper Functions
function [cHat,sHat,nHat,R] = panelFrame(sweep,dihedral,twist)

% Body axes:
% x forward
% y spanwise
% z upward

% Initial frame
cHat = [1;0;0];
sHat = [0;1;0];
nHat = [0;0;1];

% Sweep about body z
R1 = axang([0;0;1], sweep);

cHat = R1*cHat;
sHat = R1*sHat;
nHat = R1*nHat;

% Dihedral about LOCAL chord axis
R2 = axang(cHat, dihedral);

cHat = R2*cHat;
sHat = R2*sHat;
nHat = R2*nHat;

% Twist about LOCAL span axis
R3 = axang(sHat, twist);

cHat = R3*cHat;
sHat = R3*sHat;
nHat = R3*nHat;

% Final rotation matrix
R = [cHat sHat nHat];

end


function R = axang(axis,theta)

axis = axis/norm(axis);

x = axis(1);
y = axis(2);
z = axis(3);

c = cos(theta);
s = sin(theta);
C = 1-c;

R = [ ...
x*x*C+c     x*y*C-z*s   x*z*C+y*s;
y*x*C+z*s   y*y*C+c     y*z*C-x*s;
z*x*C-y*s   z*y*C+x*s   z*z*C+c ];

end

