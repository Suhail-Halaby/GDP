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

    % specified in the order of A,E,G,Iv,Iw,J

% 3. Specify boundary conditions
    
    % input coordinates of the precise node at which they will be applied

% 4. Specify loading conditions

    % similar to boundary condition definitions
    
    

%% Assembly Matrix

% beam definition:
nElem = 16;

beamLength = 2;
% coordinates of meganode 1, coordinates of meganode 2, number of elements
assMat = [0,0,0,beamLength,0,0,nElem];

%% Cantilever Wing
U = 10;
rho = 1;

flowInfo = [U;rho];

chord = 0.1;
e = 0.25;
elemLength = beamLength / nElem;

wingInfo = [chord;e;elemLength];

%% Physical Constants

A_scale = 0.1;
E_scale = 70e9;
G_scale = 28e9;
Iv_scale = 10;
Iw_scale = 10;
J_scale = 1;
M_scale = 10;

constCell = cell(size(assMat,1),7);
% input distribtions for A,E,G,Iv,Iw, sectional mass

constCell{1,1} = A_scale*ones(1,10);
constCell{1,2} = E_scale*ones(1,10);
constCell{1,3} = G_scale*ones(1,10);
constCell{1,4} = Iv_scale*ones(1,10);
constCell{1,5} = Iw_scale*ones(1,10);
constCell{1,6} = J_scale*ones(1,10);
constCell{1,7} = M_scale*ones(1,10);


%% Boundary Conditions

% boundary conditions cell, first entry --> node coords
% seond entry --> restrictions on U1,U2,U3,R1,R2,R3
nBoundaryConditions = 1;
boundaryCell = cell(nBoundaryConditions,2);
boundaryCell{1,1} = [0,0,0];
boundaryCell{1,2} = [1,1,1,1,1,1];
boundaryCell{2,1} = [2,0,0];
boundaryCell{2,2} = [1,1,1,1,1,1];

% 1s indicate active boundary condition

%% Loading Conditions

% loads cell, identical structure to boundaryCell
nLoads = 1;
loadCell = cell(nLoads,2);
loadCell{1,1} = [1,0,0];
loadCell{1,2} = [0,1,0,0,0,0];


% this entry indicates the applied loads (direction and magnitude)

%


%% Main sequence

beam.defineAssembly(assMat);

constMat = beam.findConstMat(assMat,constCell);

beam.gloabalMatrixAssembly(constMat);

beam.applyLoads(loadCell)

beam.boundaryConditionElim(boundaryCell)

beam.solveFEA()

beam.dispResult(1)


%% Modal Solution

beam.modalSolver(5)

beam.freqList
beam.modalM
beam.modalK

beam.dispMode(100,3)


%% Seperate Rotational and 
%nDof = size(beam.reducedK,1);

%stateSpaceMass = [eye(nDof,nDof) zeros(nDof,nDof) ; zeros(nDof,nDof) beam.reducedM] ;
%stateSpaceStiffness = [ zeros(nDof,nDof) eye(nDof,nDof) ; beam.reducedK zeros(nDof,nDof)] ;
