clc
close all
clear


%% Segment 1: Initialization
tic
load('externalInfo.mat')

% note, these states are perturbation quantities
syms x y z u v w p q r real
syms phi theta psi real
syms u_dot v_dot w_dot p_dot q_dot r_dot real

% geometric and aerodynamic props, at linearization point
syms U_e real
syms a b rho Cl_alpha Cl_delta CCF real
syms Twist Gamma Sweep real


% define orientation of the  panel

[cHat,sHat,nHat,R_nb] = panelFrame(Sweep,Gamma,Twist);

% rigid body state vector
X = [u; v; w; p; q; r];
X_dot = [u_dot;v_dot;w_dot;p_dot;q_dot;r_dot];

X0 = [0;0;0;0;0;0];

X_dot0 = zeros(6,1);

Eul_eq = [0;0;0];

% body positions, velocities, accelerations
pos = [x;y;z];

V = [U_e+u; v; w];
omega = [p;q;r];

accel = [u_dot;v_dot;w_dot];
omega_dot = [p_dot;q_dot;r_dot];

% local perturbation velocities and acceleration
vLocal = V + cross(omega,pos);
aLocal = accel + cross(omega_dot,pos) + cross(omega,cross(omega,pos));

U_inf = sqrt( (u+U_e)^2 + v^2 +w^2);

% [U_e; a; b; rho; Cl_alpha; Sweep; Gamma; Twist; Control_Chord_Frac Cl_delta];
% all params: % remember to remove unnecessary
allParams = [U_e; a; b; rho; Cl_alpha; x; y; z; Sweep; Gamma; Twist; CCF ; Cl_delta];

disp('Step 1 Complete: symbolic initialization')
toc


%% Segment 2: Aerodynamic forces stemming from body rotations
tic
V2D = vLocal - dot(vLocal,sHat)*sHat;

Vc = dot(V2D,cHat);
Vn = dot(V2D,nHat);

Vc_dot = dot(aLocal,cHat);
Vn_dot = dot(aLocal,nHat);

% verf
% subs(Vn,[Sweep ; Gamma ; Twist],[0;pi/2;0])
% subs(Vc,[Sweep ; Gamma ; Twist],[0;pi/2;0])

alpha = Vn / Vc;
alpha_dot = (Vc*Vn_dot - Vc_dot*Vn) / (Vc^2 + Vn^2);
h_dot = Vn;

% verf
% subs(alpha,[Sweep ; Gamma ; Twist],[0;pi/2;0])
% subs(h_dot,[Sweep ; Gamma ; Twist],[0;pi/2;0])

disp('Step 2 Complete: symbolic expression of pitch and plunge due to r-states')
toc

%% Segment 3: Lift / moment expressions

tic 
L_scalar = (rho*(U_inf^2)*b*Cl_alpha) * ...
    (alpha  + (alpha_dot*b*(0.5-a) / U_inf) );

M_scalar = (rho*(U_inf^2)*b^2*Cl_alpha*(0.5+a)) * ...
    (alpha + (alpha_dot*b*(0.5-a) / U_inf)  );

% note, states are in the body NED frame
L_vec = L_scalar * nHat;
M_vec = M_scalar * sHat;

% % verf
% subs(L_vec,[Sweep ; Gamma ; Twist],[0;pi/2;0])
% subs(M_vec,[Sweep ; Gamma ; Twist],[0;pi/2;0])


state = [X; X_dot];
state0 = [X0; X_dot0];


disp('Step 3 Complete: symbolic expression of forcing vectors due to r-states')
toc 

%% Segment 4: RGB--> Structural Jacobians
tic

Lift_Jac    = jacobian(L_vec, X);
Lift_Jac_SO = jacobian(L_vec, X_dot);

Moment_Jac    = jacobian(M_vec, X);
Moment_Jac_SO = jacobian(M_vec, X_dot);

Faero_node_lin = [ [Lift_Jac,zeros(3)] ; [Moment_Jac,zeros(3)] ];
Faero_node_lin_SO = [ [Lift_Jac_SO,zeros(3)] ; [Moment_Jac_SO,zeros(3)] ];

% verf
subs(Faero_node_lin, [Sweep ; Gamma ; Twist ; X ; X_dot],[0; 0 ;0 ; X0 ; X_dot0])
% hey, don't forget the conventions for XYZ
% pls

% FIX: consistent function handles

% do substitutions
Faero_node_lin = subs(Faero_node_lin,[X;X_dot],[X0;X_dot0]);
F_aero = matlabFunction(Faero_node_lin, 'Vars', {allParams});

Faero_node_lin_SO = subs(Faero_node_lin_SO,[X;X_dot],[X0;X_dot0]);
F_aero_SO = matlabFunction(Faero_node_lin_SO, 'Vars', {allParams});


disp('Step 4 Complete: linearization of forcing vectors due to r-states')
toc

%% Segment 5:  Gravity / inertia

tic 

% again, note the conventions of X Y and Z

% rotations
Rz = [ cos(phi) -sin(phi) 0;
       sin(phi)  cos(phi) 0;
       0 0 1];
Ry = [ cos(theta) 0 sin(theta);
       0 1 0;
      -sin(theta) 0 cos(theta)];
Rx = [1 0 0;
      0 cos(psi) -sin(psi);
      0 sin(psi) cos(psi)];

R_be = Rz * Ry * Rx;
g_e = [0;0;9.81];
g_b = simplify(R_be.' * g_e);

net_trans_accel = aLocal + g_b;

Inert_Jac_GRV = subs(jacobian(net_trans_accel, [X;phi;theta;psi]), ...
    [X;X_dot;phi;theta;psi], [X0;X_dot0;Eul_eq]);
GRV_func = double(Inert_Jac_GRV);


Inert_Jac_SO = subs(jacobian(net_trans_accel, X_dot), ...
    [X;X_dot;phi;theta;psi], [X0;X_dot0;Eul_eq]);
Inert_func = matlabFunction(Inert_Jac_SO, 'Vars', {[x; y; z]});

disp('Step 5 Complete: linearization of gravitational and inertial forces')
toc

%% Segment 6: Structural interactions with lifting forces

tic
syms U1 U2 U3 UR1 UR2 UR3 real
syms U1_dot U2_dot U3_dot UR1_dot UR2_dot UR3_dot real

R_bn = R_nb';

U_elem = R_bn * [U1;U2;U3];
UR_elem = R_bn * [UR1;UR2;UR3];

Udot_elem = R_bn * [U1_dot;U2_dot;U3_dot];
URdot_elem = R_bn * [UR1_dot;UR2_dot;UR3_dot];

delta_Alpha    =  UR_elem(2);
delta_Hdot     = -Udot_elem(3);
delta_Alphadot =  URdot_elem(2);

L_scalar = (rho*(U_inf^2)*b*Cl_alpha) * ...
    (delta_Alpha + delta_Hdot/U_inf + delta_Alphadot*b*(0.5-a)/U_inf);

M_scalar = (rho*(U_inf^2)*b^2*Cl_alpha*(0.5+a)) * ...
    (delta_Alpha + delta_Hdot/U_inf + delta_Alphadot*b*(0.5-a)/U_inf);

L_vec = L_scalar * nHat;
M_vec = M_scalar * sHat;

% verf
% subs(L_vec,[Sweep;Gamma;Twist;X],[0;0;0;X0])

disp('Step 6 Complete: symbolic expressions for aero forces due to s-states')
toc

%% Segment 7: Structural --> Structural

tic 

Xs = [U1;U2;U3;UR1;UR2;UR3];
Xs_dot = [U1_dot;U2_dot;U3_dot;UR1_dot;UR2_dot;UR3_dot];

Xs0 = zeros(6,1);
Xs_dot0 = zeros(6,1);

Lift_Jac = subs(jacobian(L_vec,Xs), [X;X_dot;Xs;Xs_dot], [X0;X_dot0;Xs0;Xs_dot0]);
Lift_Jac_SO = subs(jacobian(L_vec,Xs_dot), [X;X_dot;Xs;Xs_dot], [X0;X_dot0;Xs0;Xs_dot0]);

L_Jac_All = subs(jacobian(L_vec,[Xs;Xs_dot]), [X;X_dot;Xs;Xs_dot], [X0;X_dot0;Xs0;Xs_dot0]);

Moment_Jac = subs(jacobian(M_vec,Xs), [X;X_dot;Xs;Xs_dot], [X0;X_dot0;Xs0;Xs_dot0]);
Moment_Jac_SO = subs(jacobian(M_vec,Xs_dot), [X;X_dot;Xs;Xs_dot], [X0;X_dot0;Xs0;Xs_dot0]);

Fstruct_node_lin = [Lift_Jac; Moment_Jac];
Fstruct_node_lin_SO = [Lift_Jac_SO; Moment_Jac_SO];

% FIX: function handles instead of subs in loop


F_struct = matlabFunction(Fstruct_node_lin, 'Vars', {allParams});
F_struct_SO = matlabFunction(Fstruct_node_lin_SO, 'Vars', {allParams});

% verf
% subs(L_Jac_All,[Sweep;Gamma;Twist],[0;0;0])


disp('Step 7 Complete: structural forcing jacobians due to node deflections')
toc 

%% Segment 8 : Structural --> RBD

tic

Ars_i = jacobian([L_vec(1);L_vec(2);L_vec(3);M_vec(1);M_vec(2);M_vec(3)],Xs);
Ars_i = subs(Ars_i,[Xs;Xs_dot;X;X_dot],[Xs0;Xs_dot0;X0;X_dot0]);

Ars_ifunc = matlabFunction( Ars_i, 'Vars', {allParams});

disp('Step 8 Complete: structural forcing on rigid body modes')
toc




%% Segment 9: Control Terms
tic 

syms delta real

L_scalar_delta = rho*(U_inf^2)*(b*CCF)*Cl_delta*delta;
M_scalar_delta = L_scalar_delta* ( b*(2-a) - 3*(b*CCF)/2 ) ;

L_vec_delta = L_scalar_delta * nHat;
M_vec_delta = M_scalar_delta * sHat;

delta_0 = 0;

L_Jac_delta = subs(jacobian(L_vec_delta,delta), [X;X_dot;delta], [X0;X_dot0;delta_0]);
M_Jac_delta = subs(jacobian(M_vec_delta,delta), [X;X_dot;delta], [X0;X_dot0;delta_0]);

Fdelta_node_lin = [L_Jac_delta; M_Jac_delta];

% verf
% subs(Fdelta_node_lin,[Sweep;Gamma;Twist],[0;0;0])

F_delta = matlabFunction(Fdelta_node_lin, 'Vars', {allParams});


disp('Step 9 Complete: control terms')
toc
%% Segment 9: Populate matricies


% this is being done incorrectly
tic 

% Logical mask of empty cells
emptyMask = cellfun(@isempty, aeroData);


Ars_FO = zeros( 9, 6*size(Coords,1) );

Asr_FO = zeros( 6*size(Coords,1) , 9 );
Asr_SO = zeros( 6*size(Coords,1) , 9 );

Ass_FO = zeros( 6*size(Coords,1) , 6*size(Coords,1) );
Ass_SO = zeros( 6*size(Coords,1) , 6*size(Coords,1) );

allGRV = zeros(6*size(Coords,1) , 9);
allTransAccel = zeros(6*size(Coords,1) , 9);

Bs = zeros( 6*size(Coords,1) , size(aeroData,1) - size(nonzeros(emptyMask),1) );

% Inertial and Graviational Acceleration Populated
for i = 1:size(Coords,1)
    fprintf('\rProgress Grv and Init: %d/%d', i, size(Coords,1));
    nodePos = Coords(i,2:4)';
    allGRV( 6*(i-1) + (1:3)' , : ) = GRV_func;
    % substitutes in nodal positions
    allTransAccel( 6*(i-1) + (1:3)' , : ) =  [Inert_func(nodePos), zeros(3)];
end

% Aero node assembly 
Bk = 0;
for i = 1:size(aeroData,1)
    if ~isempty(aeroData{i})
        Bk = Bk+1
        node_Ids = aeroData{i}(1,:);
        sumL = 0;
        for j = 1:length(node_Ids)

            fprintf('\rProgress %d: %d/%d', i, j, length(node_Ids));

            % use this
            cg_pos = [10;0;0];

            nodePos = aeroData{i}(3:5,j) - cg_pos;
            nodePos = [-1;1;-1].*nodePos;



            % fix this:
            % take relative to Cg
            % reverse z
            % reverse x


            L = aeroData{i}(2,j);
            sumL = sumL+L;
            inputParams = aeroData{i}(6:10,j);

            Swp = aeroData{i}(11,j); 
            Gam = aeroData{i}(12,j);
            Tws = aeroData{i}(13,j);

            ControlFrac = aeroData{i}(14,j);
            Cl_delta = aeroData{i}(15,j);

            % start and end lengths of the control surf.
            startL = aeroData{i}(16,j);
            endL = aeroData{i}(17,j);

            % parameters:
            % [U_e; a; b; rho; Cl_alpha; x; y; z; Sweep; Gamma; Twist];

            allParVals = [inputParams; nodePos; Swp; Gam; Tws ; ControlFrac ; Cl_delta];


            % disp. param vals

            if (size(allParVals,1) < 11) || (size(allParVals,2) ~= 1)
                error('Incorrect number of input params')
            end

            Faero_node = F_aero(allParVals);
            Faero_node_SO = F_aero_SO(allParVals);

            Fstruct_node = F_struct(allParVals);
            Fstruct_node_SO = F_struct_SO(allParVals);

            Ars_i_sub = Ars_ifunc(allParVals);   %% FIXED NAME

            row_idx = find(Coords(:,1) == node_Ids(j), 1);

            Ars_FO(1:6, 6*(row_idx-1)+(1:6)) = Ars_i_sub;

            Asr_FO(6*(row_idx-1)+(1:6), :) = Asr_FO(6*(row_idx-1)+(1:6), :) + L*Faero_node;
            Asr_SO(6*(row_idx-1)+(1:6), :) = Asr_SO(6*(row_idx-1)+(1:6), :) + L*Faero_node_SO;

            Ass_FO(6*(row_idx-1)+(1:6), 6*(row_idx-1)+(1:6)) = ...
                Ass_FO(6*(row_idx-1)+(1:6), 6*(row_idx-1)+(1:6)) + L*Fstruct_node;

            Ass_SO(6*(row_idx-1)+(1:6), 6*(row_idx-1)+(1:6)) = ...
                Ass_SO(6*(row_idx-1)+(1:6), 6*(row_idx-1)+(1:6)) + L*Fstruct_node_SO;

            if (sumL >= startL) && (sumL <= endL)
                Bs(6*(row_idx-1)+(1:6),Bk) = Bs( 6*(row_idx-1)+(1:6), Bk ) + L*F_delta(allParVals);
            end 
        end
    end
end

Asr_FO = Asr_FO + massMatrix*allGRV;
Asr_SO = Asr_SO + massMatrix*allTransAccel;

fprintf('\n')
toc
disp('Step 10 Complete: successfully populated dynamics matricies')
save('stripMatricies','Ars_FO','Ass_FO','Asr_FO','Ass_SO','Asr_SO','Bs')

%% Helper Functions -- fix with quaternions later
function [cHat,sHat,nHat,R] = panelFrame(sweep,dihedral,twist)

% -----------------------------
% Fixed axis rotation matrices
% -----------------------------

Rz = rotz(sweep);      % sweep about z
Rx = rotx(dihedral);   % dihedral about x
Ry = roty(twist);      % twist about y

% -----------------------------
% Combined DCM (body -> panel)
% -----------------------------
R = Rz * Rx * Ry;

% Extract basis vectors
cHat = R(:,1);   % chord direction
sHat = R(:,2);   % span direction
nHat = R(:,3);   % normal direction

end

function R = rotx(theta)
c = cos(theta); s = sin(theta);

R = [1 0 0;
     0 c -s;
     0 s c];
end

function R = roty(theta)
c = cos(theta); s = sin(theta);

R = [c 0 s;
     0 1 0;
    -s 0 c];
end

function R = rotz(theta)
c = cos(theta); s = sin(theta);

R = [c -s 0;
     s  c 0;
     0  0 1];
end