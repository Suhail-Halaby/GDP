clc
close all
clear 

% Rational function approx. of C(s_bar)

A_rat = [ -1.158, -0.3052, -0.02028, -2.32e-4 ; ...
           1,           0,        0,        0 ; ...
           0,           1,        0,        0 ; ...
           0,           0,        1,        0 ];

B_rat = [ 1 ; 0 ; 0 ; 0];
C_rat = [0.124 , 0.08667 , 0.008805 , 1.156e-4];
D_rat = 0.5;

TheoC = ss(A_rat,B_rat,C_rat,D_rat);

% lifting model 
C1 = 1;
C2 = 1;

syms a alpha_e alpha_dot alpha_ddot h_ddot real
syms theo_x [4 1] real

A_dyn  = simplify([A_rat, B_rat*C2, B_rat*C2*(1-2*a)/2 ;... 
          zeros(1,size(A_rat,2)), 0 , 1; ...
          zeros(1,size(A_rat,2)), 0 , 0]);


B_dyn = [0,0;1,0;0,1];


Cl_dyn = [C_rat, D_rat*C2, C1+D_rat*C2*(1-2*a)/2]*[theo_x;alpha_e;alpha_dot]... % QS term
            + [C1,-C1*a]*[h_ddot;alpha_ddot] % added mass





%% Test Fit --------------------------------------
% w = logspace(-2,3,1000);
% s = 1i*w;
% G = besselk(1,s) ./ (besselk(0,s) + besselk(1,s));
% TheoBessel = frd(G,w);
% 
% hold on
% bode(TheoC)
% bode(TheoBessel)
%% -----------------------------------------------