clc
clear
close all

beam = BeamFEA();

%% Order of Inputs

% 1. Define the assembly

    % place the main structural elements, by deciding the location of the
    % endpoint nodes

    % specify the number of subdivisions per major structural element

% 2. Specify inertial and material property distributions over componens

    % specified in the order of A,E,G,Iv,Iw,J,rho,r_g

% 3. Specify boundary conditions
    
    % input coordinates of the precise node at which they will be applied

% 4. Specify loading conditions

    % similar to boundary condition definitions
    
    
%% Neccessary for handover
load structuresData.mat 
load structuresDataStrut.mat

%% Assembly Matrix

% fuselage:
fusLength = 24;
wingMountLoc = [12,0,0];
fusNumElem = 20;

% wings:
wingRootLoc = [12,0,1.6];
wingTipLocR = [12,16,1.6];
wingTipLocL = [12,-16,1.6];
wingNumElem = 16;


wingGamma = atan2( wingTipLocR(3) - wingRootLoc(3) , wingTipLocR(2) - wingRootLoc(2) );
wingSweep = atan2( wingTipLocR(1) - wingRootLoc(1) , wingTipLocR(2) - wingRootLoc(2) );
wingTwist = 0;

% V-tail:
vStabRootLoc = [24,0,0];
vStabTipLoc = [25,0,5];
vStabNumElem = 6;

vGamma = pi/2;
vSweep = atan2( vStabTipLoc(1) - vStabRootLoc(1) , vStabTipLoc(3) - vStabRootLoc(3) );
vTwist = 0;

% H-tail:
hStabRootLoc = [25,0,5];
hStabTipLocR = [25,4.5,5];
hStabTipLocL = [25,-4.5,5];
hStabNumElem = 6;

hGamma = atan2( hStabTipLocR(3) - hStabRootLoc(3) , hStabTipLocR(2) - hStabRootLoc(2) );
hSweep = atan2( hStabTipLocR(1) - hStabRootLoc(1) , hStabTipLocR(2) - hStabRootLoc(2) );
hTwist = 0;

% truss
trussRootLocR = [12,1.5,-1.3];
trussRootLocL = [12,-1.5,-1.3];
trussTipLocR = [12,11,1.6];
trussTipLocL = [12,-11,1.6];
trussNumElem = 8;

% connective elements must have high stiffness, beware of location

numConElem = 2;

% coordinates of meganode 1, coordinates of meganode 2, number of elements
assMat = [0,0,0,fusLength,0,0,fusNumElem; ... % fuselage
          wingRootLoc,wingTipLocR,wingNumElem; ... % right wing
          wingRootLoc,wingTipLocL,wingNumElem;... % left wing
          vStabRootLoc,vStabTipLoc,vStabNumElem;... % vertical tail
          hStabRootLoc,hStabTipLocR,hStabNumElem;... % right horizontal tail 
          hStabRootLoc,hStabTipLocL,hStabNumElem; ... % left horizontal tail
          trussRootLocR,trussTipLocR,trussNumElem;... % right truss
          trussRootLocL,trussTipLocL,trussNumElem; ... % left truss
          wingMountLoc,wingRootLoc,numConElem;...
          wingMountLoc,trussRootLocR,numConElem;...
          wingMountLoc,trussRootLocL,numConElem ... 
          ];


%% Physical Constants
% ========================================================================
% USER-DEFINED STRUCTURAL CONSTANTS
%
% order:
% 1 - fuselage
% 2 - right wing
% 3 - left wing
% 4 - Vtail
% 5 - right Htail
% 6 - left Htail
%
% columns:
% 1 = A     [mm^2]
% 2 = E     [MPa]
% 3 = G     [MPa]
% 4 = Iy    [mm^4]
% 5 = Iz    [mm^4]
% 6 = J     [mm^4]
% 7 = m     [kg/mm]
% 8 = rg    [mm]
%
% each entry is distributed over 4 beam elements
% ========================================================================

constCell = cell(size(assMat,1),8);

% global material control :)
E = 70e9;
G = 28e9;

%% ========================= 1) FUSELAGE ================================

A_fuse  = 0.032;
E_fuse  = 7.31e10;
G_fuse  = 2.8e10;
Iy_fuse = 0.2;
Iz_fuse = 0.2;
J_fuse  = 0.14;
m_fuse  = 673.41;
rg_fuse = 1.069;

constCell{1,1} = A_fuse  * ones(1,4);
constCell{1,2} = E_fuse  * ones(1,4);
constCell{1,3} = G_fuse  * ones(1,4);
constCell{1,4} = Iy_fuse * ones(1,4);
constCell{1,5} = Iz_fuse * ones(1,4);
constCell{1,6} = J_fuse  * ones(1,4);
constCell{1,7} = m_fuse  * ones(1,4);
constCell{1,8} = rg_fuse * ones(1,4);

%% ========================= 2) RIGHT WING ==============================


constCell{2,1} = WNG_dist.A;
constCell{2,2} = WNG_dist.E;
constCell{2,3} = WNG_dist.G;
constCell{2,4} = WNG_dist.Iv;
constCell{2,5} = WNG_dist.Iw;
constCell{2,6} = WNG_dist.J;
constCell{2,7} = WNG_dist.m;
constCell{2,8} = WNG_dist.rg;

%% ========================= 3) LEFT WING ===============================


constCell{3,1} = WNG_dist.A;
constCell{3,2} = WNG_dist.E;
constCell{3,3} = WNG_dist.G;
constCell{3,4} = WNG_dist.Iv;
constCell{3,5} = WNG_dist.Iw;
constCell{3,6} = WNG_dist.J;
constCell{3,7} = WNG_dist.m;
constCell{3,8} = WNG_dist.rg;

%% ========================= 4) VTAIL ==================================

A_vt  = 1;
E_vt  = E;
G_vt  = G;
Iy_vt = 1e-4;
Iz_vt = 1e-4;
J_vt  = 1e-2;
m_vt  = 1;
rg_vt = 1;

constCell{4,1} = A_vt  * ones(1,4);
constCell{4,2} = E_vt  * ones(1,4);
constCell{4,3} = G_vt  * ones(1,4);
constCell{4,4} = Iy_vt * ones(1,4);
constCell{4,5} = Iz_vt * ones(1,4);
constCell{4,6} = J_vt  * ones(1,4);
constCell{4,7} = m_vt  * ones(1,4);
constCell{4,8} = rg_vt * ones(1,4);

%% ========================= 5) RIGHT HTAIL =============================

A_ht  = 1;
E_ht  = E;
G_ht  = G;
Iy_ht = 1e-4;
Iz_ht = 1e-4;
J_ht  = 1e-3;
m_ht  = 1;
rg_ht = 1;

constCell{5,1} = A_ht  * ones(1,4);
constCell{5,2} = E_ht  * ones(1,4);
constCell{5,3} = G_ht  * ones(1,4);
constCell{5,4} = Iy_ht * ones(1,4);
constCell{5,5} = Iz_ht * ones(1,4);
constCell{5,6} = J_ht  * ones(1,4);
constCell{5,7} = m_ht  * ones(1,4);
constCell{5,8} = rg_ht * ones(1,4);

%% ========================= 6) LEFT HTAIL ==============================


constCell{6,1} = A_ht  * ones(1,4);
constCell{6,2} = E_ht  * ones(1,4);
constCell{6,3} = G_ht  * ones(1,4);
constCell{6,4} = Iy_ht * ones(1,4);
constCell{6,5} = Iz_ht * ones(1,4);
constCell{6,6} = J_ht  * ones(1,4);
constCell{6,7} = m_ht  * ones(1,4);
constCell{6,8} = rg_ht * ones(1,4);


%% ========================= 7) Right Truss Elements ==============================

% A_truss  = STR_dist.A;
% E_truss  = STR_dist.E;
% G_truss  = STR_dist.G;
% Iy_truss = STR_dist.Iw;
% Iz_truss = STR_dist.Iv;
% J_truss  = STR_dist.J;
% m_truss  = STR_dist.m;
% rg_truss = STR_dist.rg;

constCell{7,1} = STR_dist.A;
constCell{7,2} = STR_dist.E;
constCell{7,3} = STR_dist.G;
constCell{7,4} = STR_dist.Iw;
constCell{7,5} = STR_dist.Iv;
constCell{7,6} = STR_dist.J;
constCell{7,7} = STR_dist.m;
constCell{7,8} = STR_dist.rg;

%% ========================= 7) Left Truss Elements ==============================

constCell{8,1} = STR_dist.A;
constCell{8,2} = STR_dist.E;
constCell{8,3} = STR_dist.G;
constCell{8,4} = STR_dist.Iw;
constCell{8,5} = STR_dist.Iv;
constCell{8,6} = STR_dist.J;
constCell{8,7} = STR_dist.m;
constCell{8,8} = STR_dist.rg;

%% ========================= 9) Wing Connective Element ==============================

% find maximum area value across all entries in constCell(:,1)
% each entry may be a scalar or a vector; ignore empty cells


% scaling factor:
sigmaCon = 1e4; 
% extreme params
maxA  = max(cellfun(@(v) max(v(:)), constCell(1:8,1)));
maxE  = max(cellfun(@(v) max(v(:)), constCell(1:8,2)));
maxG  = max(cellfun(@(v) max(v(:)), constCell(1:8,3)));
maxIy = max(cellfun(@(v) max(v(:)), constCell(1:8,4)));
maxIz = max(cellfun(@(v) max(v(:)), constCell(1:8,5)));
maxJ  = max(cellfun(@(v) max(v(:)), constCell(1:8,6)));

minm  = min(cellfun(@(v) min(v(:)), constCell(1:8,7)));
minrg = min(cellfun(@(v) min(v(:)), constCell(1:8,8)));

%max(constCell{:,1})

constCell{9,1} = maxA * sigmaCon * ones(1,2);
constCell{9,2} = maxE * sigmaCon * ones(1,2);
constCell{9,3} = maxG * sigmaCon * ones(1,2);
constCell{9,4} = maxIy * sigmaCon * ones(1,2);
constCell{9,5} = maxIz * sigmaCon * ones(1,2);
constCell{9,6} = maxJ  * sigmaCon * ones(1,2);
constCell{9,7} = minm  * ones(1,2);
constCell{9,8} = minrg * ones(1,2);

constCell{10,1} = maxA * sigmaCon * ones(1,2);
constCell{10,2} = maxE * sigmaCon * ones(1,2);
constCell{10,3} = maxG * sigmaCon * ones(1,2);
constCell{10,4} = maxIy * sigmaCon * ones(1,2);
constCell{10,5} = maxIz * sigmaCon * ones(1,2);
constCell{10,6} = maxJ  * sigmaCon * ones(1,2);
constCell{10,7} = minm  * ones(1,2);
constCell{10,8} = minrg * ones(1,2);

constCell{11,1} = maxA * sigmaCon * ones(1,2);
constCell{11,2} = maxE * sigmaCon * ones(1,2);
constCell{11,3} = maxG * sigmaCon * ones(1,2);
constCell{11,4} = maxIy * sigmaCon * ones(1,2);
constCell{11,5} = maxIz * sigmaCon * ones(1,2);
constCell{11,6} = maxJ  * sigmaCon * ones(1,2);
constCell{11,7} = minm  * ones(1,2);
constCell{11,8} = minrg * ones(1,2);



%% Boundary Conditions


% boundary conditions cell, first entry --> node coords
% seond entry --> restrictions on U1,U2,U3,R1,R2,R3
nBoundaryConditions = 1;
boundaryCell = cell(nBoundaryConditions,2);
boundaryCell{1,1} = [12,0,0];
boundaryCell{1,2} = [1,1,1,1,1,1];

% 1s indicate active boundary condition

%% Loading Conditions

% loads cell, identical structure to boundaryCell
nLoads = 1;
loadCell = cell(nLoads,2);
loadCell{1,1} = [24,0,0];
loadCell{1,2} = [0,0,-1,0,0,0];
loadCell{2,1} = [12,15,2];
loadCell{2,2} = [0,0,1e4,0,0,0];
loadCell{3,1} = [12,-15,2];
loadCell{3,2} = [0,0,1e4,0,0,0];

loadCell{4,1} = [0,0,0];
loadCell{4,2} = [0,0,-1,0,0,0];
% this entry indicates the applied loads (direction and magnitude)




%% Main sequence

beam.defineAssembly(assMat);

constMat = beam.findConstMat(assMat,constCell);

beam.gloabalMatrixAssembly(constMat);

beam.applyLoads(loadCell)

beam.boundaryConditionElim(boundaryCell)

beam.solveFEA()

beam.dispResult(1)

%% Modal Solution

beam.modalSolver(20)

beam.dispMode(200,1,5)

beam.dispMode(200,6,10)

beam.dispMode(200,11,15)

beam.dispMode(200,16,20)


beam.dampingSolver(0.05,100)


%% Aero Input Data -- Only for relevant surfaces

% horz data
aeroData = cell(size(constCell,1),1);

U_e = 150;
a_wing_root = WNG_dist.roota; 
a_wing_tip = WNG_dist.tipa; 
a_vtail = 0.3;
a_htail = 0.3;

b_wing_root = WNG_dist.rootChord / 2 ; 
b_vtail_root = 0.3;
b_htail_root = 0.3;

b_wing_tip = WNG_dist.tipChord  / 2; 
b_vtail_tip = 0.3;
b_htail_tip = 0.3;

rho = 1.225;

CCF_ail = 0.2;
CCF_elv = 0.2;
CCF_rud = 0.2;

Lstart_ail = 10;
Lend_ail = 14;

Lstart_elv = 1;
Lend_elv = 3;

Lstart_rud = 1;
Lend_rud = 3;



Cl_delta = 2*pi;

% aerodynamic parameters
% [U_e; a; b; rho; Cl_alpha; Sweep; Gamma; Twist; Control_Chord_Frac Cl_delta];

% wing
aeroData{2} = aeroPopulate(wingRootLoc,wingTipLocR,wingNumElem,beam.nodeCoords,...
              [U_e a_wing_root  b_wing_root rho  2*pi wingSweep wingGamma wingTwist CCF_ail Cl_delta Lstart_ail Lend_ail],...
              [U_e a_wing_tip  b_wing_tip rho 2*pi wingSweep wingGamma wingTwist CCF_ail Cl_delta Lstart_ail Lend_ail]);

aeroData{3} = aeroPopulate(wingRootLoc,wingTipLocL,wingNumElem,beam.nodeCoords,...
              [U_e a_wing_root  b_wing_root rho  2*pi -wingSweep -wingGamma wingTwist CCF_ail Cl_delta Lstart_ail Lend_ail],...
              [U_e a_wing_tip  b_wing_tip rho 2*pi -wingSweep -wingGamma wingTwist CCF_ail Cl_delta Lstart_ail Lend_ail]);


% vtail
% aeroData{4} = aeroPopulate(vStabRootLoc,vStabTipLoc,vStabNumElem,beam.nodeCoords,...
%               [U_e a_vtail  b_vtail_root rho  2*pi vSweep vGamma vTwist CCF_rud Cl_delta  Lstart_rud Lend_rud],...
%               [U_e a_vtail  b_vtail_tip rho 2*pi vSweep vGamma vTwist CCF_rud Cl_delta  Lstart_rud Lend_rud]);


% htail
aeroData{5} = aeroPopulate(hStabRootLoc,hStabTipLocR,hStabNumElem,beam.nodeCoords,...
              [U_e a_htail  b_htail_root rho  2*pi hSweep hGamma hTwist CCF_elv Cl_delta Lstart_elv Lend_elv],...
              [U_e a_htail  b_htail_tip rho 2*pi hSweep hGamma hTwist CCF_elv Cl_delta Lstart_elv Lend_elv]);

aeroData{6} = aeroPopulate(hStabRootLoc,hStabTipLocL,hStabNumElem,beam.nodeCoords,...
              [U_e a_htail  b_htail_root rho  2*pi -hSweep -hGamma hTwist CCF_elv Cl_delta Lstart_elv Lend_elv],...
              [U_e a_htail  b_htail_tip rho 2*pi -hSweep -hGamma hTwist CCF_elv Cl_delta Lstart_elv Lend_elv]);



%% Data Export
Coords = beam.nodeCoords;
massMatrix = beam.globalM;
stiffnessMatrix = beam.globalK;


modalM = beam.modalM;
modalK = beam.modalK;
rayleighC = beam.rayleighC;

elemDetailsCell = beam.elemDetails;
freeDofs = beam.freeNodalDofs;
eigShape = beam.eigShape;
inAssemblyId = beam.inAssemblyId;



save('externalInfo.mat', 'Coords' , 'inAssemblyId' , 'aeroData', 'massMatrix','stiffnessMatrix','freeDofs','eigShape' , 'modalK' , 'rayleighC' , 'modalM' )



%% Aero Data function

function nodeParams = aeroPopulate(startNode, endNode, nElem, nodeCoords, startParams, endParams)

    % --- Generate node locations ---
    nodeLoc = zeros(nElem+1, 3);
    for i = 1:3
        nodeLoc(:, i) = linspace(startNode(i), endNode(i), nElem + 1);
    end

    % --- Arc-length coordinate ---
    ds = vecnorm(diff(nodeLoc, 1, 1), 2, 2);   % segment lengths
    s = [0; cumsum(ds)];                      % cumulative arc length
    s_end = s(end);

    % Typical element length (for convenience)
    L = mean(ds);

    % --- Preallocate ---
    nParams = length(startParams);
    nodeParams = zeros(nParams + 2, nElem + 1);
    % row 1: node IDs
    % row 2: segment spacing info
    % row 3-5: node positions
    % row 5+: interpolated parameters

    % --- Map node locations to IDs ---
    tol = 1e-9;
    for i = 1:nElem+1
        diffs = vecnorm(nodeCoords(:,2:4) - nodeLoc(i,:), 2, 2);
        [minDiff, row_idx] = min(diffs);
        if minDiff > tol
            error('No matching node found for nodeLoc(%d)', i);
        end

        nodeParams(1, i) = nodeCoords(row_idx, 1);
        nodeParams(3:5,i) =  nodeCoords(row_idx, 2:4);
    end
    % --- Segment length info ---
    nodeParams(2, :) = L;
    nodeParams(2, 1)     = L/2;
    nodeParams(2, end)   = L/2;
    % --- Interpolate parameters along arc length ---
    for j = 1:nParams
        nodeParams(j+5, :) = interp1([0, s_end], ...
                                     [startParams(j), endParams(j)], ...
                                     s);
    end

end