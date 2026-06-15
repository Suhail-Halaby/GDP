clc
close all
clear

load('externalInfo.mat')

syms x y z u v w p q r real
syms phi theta psi
syms u_dot v_dot w_dot p_dot q_dot r_dot real
syms U_inf a b rho Cl_alpha Cl_beta alpha_0 real

% define orientation of the panel
syms twist dihedral sweep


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

%% Aerodynamic forces stemming from body rotations

% angles and plunge velocities

alpha = atan2(vLocal(3),vLocal(1));

beta = atan2(vLocal(2),vLocal(1));

alpha_dot = ( vLocal(1)*aLocal(3) - vLocal(3)*aLocal(1) ) / ( vLocal(1)^2 + vLocal(3)^2 );

h_dot= vLocal(3);

% lift expression:
% recall that lift acts perpendicular to direction of the flow

L_scalar  = (rho*(U_inf^2)*b*Cl_alpha) * ...
    ( alpha + (h_dot / U_inf) + (alpha_dot*b*(0.5-a) / U_inf) - alpha_0 );

M_scalar  = (rho*(U_inf^2)*b^2*Cl_alpha*(0.5+a)) * ...
    ( alpha + (h_dot / U_inf) + (alpha_dot*b*(0.5-a) / U_inf) - alpha_0 );

% transform into body frame:

e1 = vLocal / norm(vLocal);
e3 = cross(e1,[0;1;0]);
e3 = e3 / norm(e3);
e2 = cross(e3,e1);

R = [e1 e2 e3];
R = simplify(R);

L_vec = R * [0 ; 0  ; L_scalar];
M_vec = R * [M_scalar ; 0  ; 0];

% double check:

X0 = [100;0;50;0;0;0];
X_dot0 = [0;0;0;0;0;0;];
L_try = subs(L_vec, [X;X_dot], [X0;X_dot0]);
M_try = subs(M_vec, [X;X_dot], [X0;X_dot0]);


% Jacobians

% order of states
% [u v w p q r]
% [u_dot v_dot w_dot p_dot q_dot r_dot]

X0 = [100;0;0;0;0;0];
X_dot0 = [0;0;0;0;0;0];


Lift_Jac_ALL = jacobian(L_vec,[X;X_dot]);
Lift_Jac_ALL = subs(Lift_Jac_ALL,[X;X_dot],[X0;X_dot0]);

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

% sub in physical constants 
% [U_inf a b rho Cl_alpha alpha_0]
% just to check
inputParams = [100; 0.25 ;0.5 ; 1.225 ; 2*pi ; deg2rad(2)];
Faero_node = subs(Faero_node_lin, [U_inf; a; b; rho; Cl_alpha; alpha_0] , inputParams );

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

%% Structural Interactions
syms U1 U2 U3 UR1 UR2 UR3 real
syms U1_dot U2_dot U3_dot UR1_dot UR2_dot UR3_dot real
% resolve node rotations into wind frame
    % 1.
    % find the effective change in alpha due to change in rotations and
    % positions of the nodes

    % 2.
    % same, but now with rates, change in alpha 

% rot matrix (transpose to go from node to wind frame)
R_wn = R';

% note that the influence of UR on alpha is:
UR_w = R_wn * [UR1;UR2;UR3];
delta_Alpha = UR_w(1,:);

% note that the influence of U_dot on plunge is:
U_dot_w = R_wn * [U1_dot;U2_dot;U3_dot];
delta_Hdot = -U_dot_w(3,:);

% note that the influence of U_dot on plunge is:
UR_dot_w = R_wn * [UR1_dot;UR2_dot;UR3_dot];
delta_Alphadot = UR_dot_w(1,:);

% use prev. forcing func (adjusted)
L_scalar  = (rho*(U_inf^2)*b*Cl_alpha) * ...
    ( delta_Alpha + (delta_Hdot / U_inf) + (delta_Alphadot*b*(0.5-a) / U_inf));
% moment
M_scalar  = (rho*(U_inf^2)*b^2*Cl_alpha*(0.5+a)) * ...
    ( delta_Alpha + (delta_Hdot / U_inf) + (delta_Alphadot*b*(0.5-a) / U_inf));
% vectors
L_vec = R * [0 ; 0  ; L_scalar];
M_vec = R * [M_scalar ; 0  ; 0];

% take jacobians -- only for one node (note that cross elem influence is
% minimal)
Xs = [U1;U2;U3;UR1;UR2;UR3];
Xs_dot = [U1_dot;U2_dot;U3_dot;UR1_dot;UR2_dot;UR3_dot];

Xs0 = zeros(6,1);
Xs_dot0 = zeros(6,1);

Lift_Jac_ALL = jacobian(L_vec,[Xs;Xs_dot]);
Lift_Jac_ALL = subs(Lift_Jac_ALL,[X;X_dot;Xs;Xs_dot],[X0;X_dot0;Xs0;Xs_dot0]);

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

Ars_i = [X_i;Y_i;Z_i;L_i;Q_i;N_i]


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

%% Horz. Aeronodes
xcg = 5;
ycg = 0;
zcg = 0;

for i = 1:size(aeroData,1)
    if ~isempty(aeroData{i})
        node_Ids = aeroData{i}(1,:);
        for j = 1:length(node_Ids)
            % node coords
            nodePos = aeroData{i}(3:5,j);
            % panel length
            L = aeroData{i}(2,j);
            % populate values
            inputParams = aeroData{i}(6:11,j);
            
            % do the subs
            Faero_node = subs(Faero_node_lin, [U_inf; a; b; rho; Cl_alpha; alpha_0 ; x ; y ;z ] , [inputParams;nodePos] );
            Faero_node_SO = subs(Faero_node_lin_SO, [U_inf; a; b; rho; Cl_alpha; alpha_0 ; x ; y ;z ] , [inputParams;nodePos] );
    
            Fstruct_node = subs(Fstruct_node_lin, [U_inf; a; b; rho; Cl_alpha; alpha_0 ; x ; y ;z ] , [inputParams;nodePos] );
            Fstruct_node_SO = subs(Fstruct_node_lin_SO, [U_inf; a; b; rho; Cl_alpha; alpha_0 ; x ; y ;z ] , [inputParams;nodePos] );
            
            Ars_i_sub = subs(Ars_i, [U_inf; a; b; rho; Cl_alpha; alpha_0 ; x ; y ;z;x_cg;y_cg;z_cg] , [inputParams;nodePos;xcg;ycg;zcg] );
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





