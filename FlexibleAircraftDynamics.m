clc
clear
close all

%% MAKE SURE YOU RUN BOTH SCRIPTS TO HAVE BOTH AERO AND STRUCTURES %%
load('externalInfo.mat')
load('stripMatricies.mat')
load('rigidMatricies.mat')

%% Dynamics Matricies: 

newArr = Arr([1 5 2 6 3 7 8 4 9], [1 5 2 6 3 7 8 4 9]);
newBr = Br([1 5 2 6 3 7 8 4 9], :);
newMr = Mrr([1 5 2 6 3 7 8 4 9], [1 5 2 6 3 7 8 4 9]);


% right ail, left ail, right elv, left elv, rudder thr
%newBr2 = [ newBr(:,2)/2 -newBr(:,2)/2 newBr(:,1)/2 newBr(:,1)/2 newBr(:,3) newBr(:,4)];

newBr2 = [ newBr(:,2)/2 -newBr(:,2)/2 newBr(:,1)/2 newBr(:,1)/2];

% M = sparse(massMatrix(freeDofs,freeDofs));
% K = sparse(stiffnessMatrix(freeDofs,freeDofs));


Ars_FO = sparse(Ars_FO(:,freeDofs));
Ars_FO_mass = newMr \ Ars_FO;

% Ars_SO = sparse(Ars_SO(:,freeDofs));
% Ars_SO_massNrom = newMr \ Ars_SO;

Ass_FO = sparse(Ass_FO(freeDofs,freeDofs));
Asr_FO = sparse(Asr_FO(freeDofs,:));

Ass_SO = sparse(Ass_SO(freeDofs,freeDofs));
Asr_SO = sparse(Asr_SO(freeDofs,:));

%% More processing

V = eigShape;
numEigs = size(V,2);
numCtrl = size(newBr2,2);
 
% modal transformation

% M_modal = V'*M*V;
% K_modal = V'*K*V;

M_modal = modalM;
K_modal = modalK;
C_rayl = rayleighC;

Ars_FO_modal = Ars_FO_mass*V;

Ass_FO_modal = V'*Ass_FO*V;
Asr_FO_modal = V'*Asr_FO;

Ass_SO_modal = V'*Ass_SO*V;
Asr_SO_modal = V'*Asr_SO;

%Bs_modal = V'*[ Bs(freeDofs,:) , zeros(size(Bs(freeDofs,:),1),2)];

Bs_modal = V'*[ Bs(freeDofs,:) ];

% remember to change this if required



%% Simple QS Model

% divergence estimates
% U = 10:5:70;
% 
% detFun = @(u) det(K_modal - (0.5*1.225*u^2)*Ass_FO_modal);
% 
% y = arrayfun(detFun, U);
% 
% hold on
% title('Torsional Divergence Check: Aeroelastic Stiffness Matrix')
% xlabel('Indicated Airspeed (m/s)')
% ylabel('det( K_{ss} - q_{inf}A_{ss} )')
% plot(U, y)
% xline(0)
% yline(0)
% hold off



%% Structural Dynamics Model

% H - infintiy synthesis

% system P of the form 

% P = [ A  | B1 B2  ]
    % [ ------------]
    % [ C1 | 0  D12 ]
    % [ C2 | D21 0  ]

% structural dynamics system

% A_FO --> F
% A_SO --> S
%    B --> G


% general tuning knobs
W_zxs = 0.02;
W_zu = 0.01;
W_yxs = 1;
W_yxr = 1;
%W_yex = 1;
K_t = 0.05;
W_int = 0.001;

% number of structural states
ns = size(K_modal,1);
% number of controls
nu = size(Bs_modal,2);
% additional disturbances (if needed)
nw = 0;
Bs1 = zeros( size(Asr_FO_modal,1),nw);
Br1 = zeros( 9 , nw);


% effective matricies
F_ss = (Ass_FO_modal - K_modal) + Asr_SO_modal*Ars_FO_modal;
S_ss = (Ass_SO_modal - C_rayl); %+Asr_SO_modal*Ars_SO_modal;

% disturbances and controls
G_sr = (Asr_FO_modal) + Asr_SO_modal*newArr;
G_sw = (Bs1) +  Asr_SO_modal*Br1;
B_su = (Bs_modal) + Asr_SO_modal*newBr2;

% state space system formulation:

% system matrix
A_sys = [ zeros(ns) , eye(ns) ; F_ss , S_ss];
% disturbance control matrix
B1_sys = [ zeros(ns,9) , zeros(ns,nw) ; G_sr , G_sw ];
% control matrix
B2_sys = [ zeros(ns,nu) ; B_su];

% with actuator dynamics
A_sys_ad =  [ A_sys , B2_sys ; zeros(nu,2*ns) , -eye(nu)/K_t ];
B1_sys_ad = [ B1_sys ; zeros(nu,9+nw)];
B2_sys_ad = [ zeros(2*ns,nu) ; -eye(nu)/K_t];

A_sys_to_plt = A_sys;
A_sys = A_sys_ad;
B1_sys = B1_sys_ad;
B2_sys = B2_sys_ad;

% regulated outputs matricies (z) --------------------
    % z contains the states Xs (size ns x 1) 
    % z also containscontrol states ( size nu x 1 )
    % z is size (ns+nu x 1)
    % z = [xs;u]  

% displacement terms 
    % C1 is size (ns+nu x 2ns+nu )
C1_sys = W_zxs*[ eye(ns) ,  zeros(ns) , zeros(ns,nu) ; zeros(nu,ns) , zeros(nu,ns) , zeros(nu)] ;
% control terms (energy expenditure)
    % D12 is size (ns+nu x nu)
D12_sys = W_zu*[ zeros(ns,nu) ; eye(nu)];

nz = size(C1_sys,1);

% measured outputs matricies (y) --------------------
    % y contains structual states Xs, Xs_dot (size 2ns x 1)
    % y contains the rigid body states Xr (size 9 x 1)
    % y contains misc distrubances (size nw x 1)
    % y is size ( ns+9+nw x 1 )
    % y = [Xs;Xr;w]

% all structural terms read
    % C2 is size ( ns+9+nw x 2ns + nu)
C2_sys  = W_yxs*[ eye(ns) , zeros(ns) , zeros(ns,nu); ...
            zeros(9 , 2*ns) , zeros(9,nu); ...
            zeros(nw , 2*ns), zeros(nw,nu)];
% disturbances
    % D21 is size ( ns+9+nw  x 9+nw )
D21_sys = [ zeros(ns,9+nw) ; W_yxr*eye(9) , zeros(9,nw) ; zeros(nw,9) , W_yex*eye(nw) ];

ny = size(C2_sys,1);

% system for Hinf synthesis

P = ss( A_sys , [B1_sys,B2_sys] ,...
        [C1_sys;C2_sys] , ...
        [ zeros(nz,9+nw), D12_sys; D21_sys , zeros(ny,nu)]);

[K,CL,gamma] = hinfsyn(P,ny,nu);

size(K)

%% H-inf with integrator  =================================================
% Integral augmentation

epsLeak = 1e-2;

% integrate structural displacement q
C_int = [-eye(ns), zeros(ns) , zeros(ns,nu)];

A_aug = [ A_sys,   zeros(2*ns+nu,ns);...
          C_int,   -epsLeak*eye(ns) ];

B1_aug = [ B1_sys; ...
           zeros(ns,size(B1_sys,2)) ];

B2_aug = [ B2_sys; ...
           zeros(ns,size(B2_sys,2)) ];

C1_aug = [ C1_sys, zeros(nz,ns); ...
           zeros(ns,2*ns), W_int*eye(ns,ns+nu) ];

D12_aug = [ D12_sys; ...
            zeros(ns,nu) ];

C2_aug = [ C2_sys, zeros(ny,ns); ...
           zeros(ns,2*ns), eye(ns,ns+nu) ];

D21_aug = [ D21_sys; ...
            zeros(ns,size(D21_sys,2)) ];

new_nz = size(C1_aug,1);
new_ny = size(C2_aug,1);

P2 = ss( ...
    A_aug, ...
    [B1_aug B2_aug], ...
    [C1_aug; C2_aug], ...
    [ zeros(new_nz,size(B1_aug,2)), D12_aug;
      D21_aug, zeros(new_ny,size(B2_aug,2)) ] );

[K2,CL2,gamma2] = hinfsyn(P2,new_ny,nu);

size(K2)

%% Convert to discrete time: 
Ts = 0.005;

P2d = c2d(P2,Ts,'foh');
K2d = c2d(K2,Ts,'foh');

%% H-inf Controller Evaluation  ++++++++++++++++++++++================================================================




%% --- Global figure styling (place once, before plotting) ---
set(groot, ...
    'defaultAxesFontName','CMU Serif', ...
    'defaultTextFontName','CMU Serif', ...
    'defaultAxesFontSize',15, ...
    'defaultAxesLineWidth',1, ...
    'defaultAxesGridAlpha',0.15, ...
    'defaultAxesTickDir','out', ...
    'defaultTextInterpreter','latex', ...
    'defaultAxesTickLabelInterpreter','latex', ...
    'defaultLegendInterpreter','latex')

%% --- Loop sensitivities ---
G  = ss(A_aug,B2_aug,C2_aug,zeros(new_ny,nu));
LS = loopsens(G,K2);
LS.Si;   % input sensitivity
LS.So;   % output sensitivity
LS.Ti;   % input complementary sensitivity
LS.To;   % output complementary sensitivity
LS.Li;   % input loop transfer function
LS.Lo;   % output loop transfer function

[svSi,wSi] = sigma(LS.Si,{1e-1 1e4});
[svTi,wTi] = sigma(LS.Ti,{1e-1 1e4});
MxSi = squeeze(svSi(1,:));
MxTi = squeeze(svTi(1,:));

figure('Color','w')
semilogx(wSi, 20*log10(MxSi), 'LineWidth', 1.5)
hold on; grid on; box on
semilogx(wTi, 20*log10(MxTi), 'LineWidth', 1.5)
yline(0)
xlabel('Frequency (rad/s)')
ylabel('Magnitude (dB)')
%title('Input Sensitivity')
legend('$S_i$', '$T_i$', 'Location', 'best')

%% --- Output transfer functions ---
[svSo,wSo] = sigma(1e-2*LS.So,{1e-1 1e4});
[svTo,wTo] = sigma(1e-1*LS.To,{1e-1 1e4});
MxSo = squeeze(svSo(1,:));
MxTo = squeeze(svTo(1,:));

figure('Color','w')
semilogx(wSo, 20*log10(MxSo), 'LineWidth', 1.5)
hold on; grid on; box on
semilogx(wTo, 20*log10(MxTo), 'LineWidth', 1.5)
yline(0)
xlabel('Frequency (rad/s)')
ylabel('Magnitude (dB)')
%title('Output Sensitivity')
legend('$S_o$', '$T_o$', 'Location', 'best')

%% --- Disturbance input to regulated output ---
Tzw         = lft(P2,K2);
Tzw_modal   = Tzw(1:ns,:);
Tzw_control = Tzw(ns+1:ns+nu,:);
Tzw_int     = Tzw(ns+nu+1:end,:);

[Szw,w_zw]        = sigma(Tzw);
[Szw_modal,w_modal] = sigma(Tzw_modal);
[Szw_ctrl,w_ctrl]   = sigma(Tzw_control);
[Szw_int,w_int]     = sigma(Tzw_int);
SSzw       = squeeze(Szw(1,:));
SSzw_modal = squeeze(Szw_modal(1,:));
SSzw_ctrl  = squeeze(Szw_ctrl(1,:));
SSzw_int   = squeeze(Szw_int(1,:));

figure('Color','w')
semilogx(w_zw, 20*log10(SSzw), 'LineWidth', 1.5)
hold on; grid on; box on
semilogx(w_modal, 20*log10(SSzw_modal),'-.' ,'LineWidth', 1.5)
semilogx(w_ctrl,  20*log10(SSzw_ctrl), '--', 'LineWidth', 1.5)
semilogx(w_int,   20*log10(SSzw_int),  ':','LineWidth', 1.5)
yline(0)
xlabel('Frequency (rad/s)')
ylabel('Magnitude (dB)')
%title('Disturbance Input to Regulated Output Tf')
legend('All', 'Modal States', 'Actuator States', 'Integrator States', 'Location', 'best')
axis([min(w_zw) max(w_zw) -40 20])















%% Stability Check + Useful Eigenvalue Plot
% FAR damping ratio
dampRat = 0.015;
dampRatOL = 0.03;
% eigendecomposition
[G,D] = eig(A_sys_to_plt);
lambda = diag(D);

tol = 1e-8;
realPart = real(lambda);
imagPart = imag(lambda);

%% ---------- classify modes ----------
stable_idx    = realPart < -tol;
marginal_idx  = abs(realPart) <= tol;
unstable_idx  = realPart > tol;

%% ---------- summary ----------
fprintf('\n===== Stability Summary =====\n')

fprintf('Stable modes    : %d\n',sum(stable_idx))
fprintf('Marginal modes  : %d\n',sum(marginal_idx))
fprintf('Unstable modes  : %d\n',sum(unstable_idx))

[maxReal,maxIdx] = max(realPart);

fprintf('\nLargest Real Eigenvalue:\n')
fprintf('lambda_max = %.6e %+ .6ei\n', ...
    real(lambda(maxIdx)), imag(lambda(maxIdx)))

%% ---------- eigenvalue plot (tall aspect: |Im| >> |Re|) ----------
dampRat   = 0.015;
dampRatOL = 0.03;

fig = figure('Color','w','Position',[100 100 560 420]);
ax  = axes(fig); hold(ax,'on'); box(ax,'on');
set(ax,'Layer','top','FontSize',11,'TickLabelInterpreter','latex');

reMin = 1.15*min(realPart);
reMax = 0.10*abs(reMin);
imLim = 1.10*max(abs(imagPart));

% ---- constant-zeta grid rays (grey) + inside labels ----
% ---- constant-zeta grid rays (grey) + inside labels ----
zetaGrid = [0.01 0.015 0.02 0.03 0.04 0.06 0.10];
yRay = linspace(0, imLim, 50);

% split into "exits top" vs "exits left" based on geometry
exitsTop = arrayfun(@(z) reMin/(-tan(asin(z))) > 0.9*imLim, zetaGrid);

nLeft = 0;  nLeftTot = sum(~exitsTop);
for k = 1:numel(zetaGrid)
    z = zetaGrid(k);
    slope = -tan(asin(z));
    plot(ax, slope*yRay,  yRay, '-','Color',[0.82 0.82 0.82],'LineWidth',0.5,'HandleVisibility','off');
    plot(ax, slope*yRay, -yRay, '-','Color',[0.82 0.82 0.82],'LineWidth',0.5,'HandleVisibility','off');

    if exitsTop(k)
        yl = 0.93*imLim;
        xl = slope*yl - 0.012*(reMax-reMin);
        ha = 'right';
    else
        % ray exits the LEFT edge -> label exactly at that crossing
        yl = reMin / slope;                 % y where ray meets x = reMin
        xl = reMin + 0.015*(reMax-reMin);   % nudge just inside
        ha = 'left';
    end

    text(xl, yl, sprintf('$\\zeta=%.3f$',z), ...
        'Color',[0.45 0.45 0.45],'FontSize',8,'Interpreter','latex',...
        'HandleVisibility','off','HorizontalAlignment',ha,'VerticalAlignment','middle');
end

% ---- damping requirement rays (creates hReqCL / hReqOL) ----
slope_CL = -tan(asin(dampRat));
slope_OL = -tan(asin(dampRatOL));
hReqCL = plot(ax, slope_CL*yRay,  yRay, '-.','Color',[0 0.45 0.74],'LineWidth',1.5);
         plot(ax, slope_CL*yRay, -yRay, '-.','Color',[0 0.45 0.74],'LineWidth',1.5,'HandleVisibility','off');
hReqOL = plot(ax, slope_OL*yRay,  yRay, '--','Color',[0.85 0.33 0.10],'LineWidth',1.5);
         plot(ax, slope_OL*yRay, -yRay, '--','Color',[0.85 0.33 0.10],'LineWidth',1.5,'HandleVisibility','off');

% ---- eigenvalues ----
hSt = plot(ax, realPart(stable_idx),   imagPart(stable_idx),   'x','MarkerSize',9 ,'LineWidth',1.6,'Color',[0.10 0.45 0.10]);
hMg = plot(ax, realPart(marginal_idx), imagPart(marginal_idx), '+','MarkerSize',10,'LineWidth',1.6,'Color',[0.49 0.18 0.56]);
hUn = plot(ax, realPart(unstable_idx), imagPart(unstable_idx), 's','MarkerSize',9 ,'LineWidth',1.6,'Color',[0.85 0.10 0.10],'MarkerFaceColor',[0.85 0.10 0.10]);

xline(ax,0,'k-','LineWidth',1.0,'HandleVisibility','off');
yline(ax,0,'k-','LineWidth',0.75,'HandleVisibility','off');
xlabel(ax,'$\mathrm{Re}(\lambda)$ (rad/s)','Interpreter','latex');
ylabel(ax,'$\mathrm{Im}(\lambda)$ (rad/s)','Interpreter','latex');
xlim(ax,[reMin reMax]); ylim(ax,[-imLim imLim]);

lg = legend([hSt hMg hUn hReqCL hReqOL], ...
    {'Open Loop Eigenvalues','FAR - Damping Req.','FAR - Special Cond.',...
     sprintf('$\\zeta_{\\min}=%.3f$ (closed loop)',dampRat),...
     sprintf('$\\zeta_{\\min}=%.3f$ (open loop)',dampRatOL)}, ...
    'Interpreter','latex','Location','northeast');
set(lg,'Box','on','Color','w','EdgeColor',[0.15 0.15 0.15],'LineWidth',0.8);
%% ---------- zoom on important region ----------
% removes huge stable poles that hide the important dynamics

focus = abs(realPart) < 10 & abs(imagPart) < 400;

D2 = eig(CL);

focus_D2 = abs(real(D2)) < 10 & abs(imag(D2)) < 400;

figure
hold on
grid on
box on

plot(realPart(focus),imagPart(focus), ...
    'xk','LineWidth',1.5,'MarkerSize',8)

plot(real(D2(focus_D2)),imag(D2(focus_D2)), ...
    'xr','LineWidth',1.5,'MarkerSize',8)

xline(0,'k--','LineWidth',1.2)
yline(0,'k--','LineWidth',1.2)

xlabel('Real(\lambda)')
ylabel('Imag(\lambda)')

title('Critical Eigenvalues (Zoomed)')

axis padded


