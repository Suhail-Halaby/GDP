classdef BeamFEA < handle

    %% BEAMELEMENT3D
    %
    % 3D Euler-Bernoulli beam element system builder

    %% PROPERTIES
    properties

        nodeCoords     % [nNodes x 3]

        elemProps      % struct of material/section properties

        inAssemblyId   % cell array: nodes per structural component

        meganodeId     % [nComponents x 2] start/end node IDs

        globalK        % we aint fucking serious (n x 6dofs )^2 

        sparseFormK    % global K, in sparse from expression (noice)

        reducedK            % global K, reduced through applying the boundary conditions

        sparseReducedK      % global K, in sparse from expression

        loadsF              % column vector of all forces and torques

        reducedF            % reduced with the application of boundary conditions

        freeNodalDofs       % list of the indicies of all free DOFs of the disp. vector

        solutionU           % computed nodal displacements and rotations

        disU                % solution node displacements

        rotU                % solution node rotations

        defNodeCoords       % deformed nodal coordiantes

        globalM             % global mass matrix

        nodeMasses          % equivalent nodal masses

        reducedM            % mass matrix for free Dofs

        sparseReducedM      % mass matrix, sparse form

        eigShape            % mode shape from eigenvectors 

        modalM              % modal M

        modalK              % modal K

        freqList            % natural frequencies

        freqListHz

        elemDetails

        rayleighC

    end

    %% PUBLIC METHODS
    methods

        function obj = BeamFEA()
            % Constructor

            obj.nodeCoords = zeros(0,3);

            obj.inAssemblyId = {};

            obj.meganodeId = zeros(0,2);

            obj.elemProps = struct( ...
                'L',  [], ...
                'A',  [], ...
                'E',  [], ...
                'G',  [], ...
                'Iy', [], ...
                'Iz', [], ...
                'J',  []);
        end

        function defineAssembly(obj,assemblyMatrix)
            % define main structural elements, such as wings, or struts
            % define a set of endpoints for each major element
            % this function works out the connectivity matrix
            % specify boundary conditionns

            % assemblymbly matrix structure: 
            %   cols 1-3 --> XYZ of meganode 1
            %   cols 4-6 --> XYZ of meganode 2
            %   col 7 --> no. elements
           

            % comb through the assembly matrix, do linear interpolation to
            % create nodes between the meganodes to correspond with the
            % number of elements

            % record node ids of all the nodes on this structural element
            %inAssemblyId = % each row should correspond to a structural element, each column a node

            % record all node ids corresponding to the meganodes themselves
            %meganodeId = % each row has two columns, with the start and
            %end meganodes

            % highlight connectivities

            % implementation
            nComponents = size(assemblyMatrix,1);
            allNodeCoords = zeros(0,3);
            obj.inAssemblyId = cell(nComponents,1);
            obj.meganodeId   = zeros(nComponents,2);

            for i = 1:nComponents
                firstID = size(allNodeCoords,1) + 1;
                subAssembly = assemblyMatrix(i,:);
                nElements = subAssembly(7);
                newNodeCoords = zeros(nElements+1,3);
                for j = 1:3
                    newNodeCoords(:,j) = linspace(subAssembly(j), subAssembly(j+3), ...
                        nElements + 1);
                end
                allNodeCoords = [allNodeCoords; newNodeCoords];
                obj.inAssemblyId{i} = firstID : firstID + nElements;
                obj.meganodeId(i,:) = [firstID, firstID + nElements];
            end

            % now, I have a list of all the coordinates of all of the
            % nodes, find duplicates/multiples, and identify their indicies.

            tol = 1e-9;
            nNodes = size(allNodeCoords,1);
            nodeMap = cell(nComponents,1);
            
            for i = 1:nNodes
                currentNode = allNodeCoords(i,:);
                linkedId = i;
                for j = 1:nNodes
                    if (i ~= j) && (norm(allNodeCoords(j,:) - currentNode) < tol)
                        linkedId = [linkedId,j]; % j corresponds to the node index of the connected node
                    end
                end
                nodeMap{i} = linkedId;
            end
            
            % take the lower of the two indicies, now:
                    % store this index in a connectivity matrix, store the
                    % index as well as the indicies of all nodes connected
                    % to it

            % allNode Coords transformed to include node ID

           allNodeCoords = [ (1:size(allNodeCoords,1))' , allNodeCoords];

           for i = 1:size(nodeMap,1)
               if length(nodeMap{i}) > 1
                   reassignedId = min(nodeMap{i});
                   if reassignedId ~= i
                       overwrittenId = nodeMap{i}(nodeMap{i} ~= reassignedId);
                       for k = 1:length(overwrittenId)
                           idx = overwrittenId(k);
                           % replace occurrences of idx in inAssemblyId with reassignedId
                           for comp = 1:numel(obj.inAssemblyId)
                               obj.inAssemblyId{comp}(obj.inAssemblyId{comp} == idx) = reassignedId;
                           end
                           % replace occurrences in meganodeId
                           obj.meganodeId(obj.meganodeId == idx) = reassignedId;
                           % replace instances in allNodeId
                           allNodeCoords(allNodeCoords(:,1) == idx, 1) = reassignedId;
                           % mark nodeMap entry as reassigned (optional cleanup)
                           nodeMap{idx} = reassignedId;
                       end
                   end
               end
           end

            % finally produce a unique list of point coordiantes, each
            % labeled with the node Id
            obj.nodeCoords = unique(allNodeCoords,'rows','stable');

        end

        function gloabalMatrixAssembly(obj,constantsMatrix)


            % constantsMatrix
            % constants matrix possesese the values of:
            % A, E, G, Iy, Iz, J 
            % in that order

            % ascend through assembly components 

            idxList = obj.nodeCoords(:,1);
            nComponents = size(obj.inAssemblyId,1);
            % prep the global matrix
            nGlobalDOFs = 6*length(idxList);
            obj.globalK = zeros(nGlobalDOFs);
            obj.globalM = zeros(nGlobalDOFs);
            obj.elemDetails = cell(nComponents,1);

            for i = 1:nComponents
                nSubNodes = length(obj.inAssemblyId{i});
                SubNodes = obj.inAssemblyId{i};
                for j = 1:nSubNodes-1
                    % now we have to create the elements :)
                    idx1 = SubNodes(j);
                    idx2 = SubNodes(j+1);
                    % 1. find the coords corresponding to the two nodes

                    row1 = find(idxList == idx1,1);
                    row2 = find(idxList == idx2,1);
                    if isempty(row1) || isempty(row2)
                        error('Node index not found in obj.nodeCoords.');
                    end
                    coord1 = obj.nodeCoords(row1,2:end);
                    coord2 = obj.nodeCoords(row2,2:end);

                    % 2. find the length between them
                    d = coord2-coord1;
                    L = norm(d);

                    % record nodes:
                    obj.elemDetails{i}(j,:) = [idx1,idx2,L];

                    % 3. fill in the remaining constants
                    [A,E,G,Iv,Iw,J,rho,r_g] = obj.setElemProperties(constantsMatrix,j);

                    % 4. populate the local stiffness matrix
                    localK = obj.localStiffness(L,A,E,G,Iv,Iw,J);
                    localM = obj.localMasses(L,rho,r_g);

                    % 5. apply rotations

                    % local beam frame --> U1,U2,U3 and UR1,UR2,UR3
                        % directions of local basis axes
                    e1 = d / L;

                    ref = [0 0 1];
                    if abs(dot(ref,e1)) > 0.9
                        ref = [0 1 0];
                        disp('Caution! Reference Direction Switched');
                    end

                    e2 = cross(ref,e1);
                    e2 = e2 / norm(e2);
                    e3 = cross(e1,e2);
                    e3 = e3 / norm(e3);
                    
                    R = [e1(:),e2(:),e3(:)];
                    
                    [Q,~] = qr(R);
                    R = Q;

                    T = zeros(12,12);
                    T(1:3,1:3)     = R;
                    T(4:6,4:6)     = R;
                    T(7:9,7:9)     = R;
                    T(10:12,10:12) = R;

                    elemGlobalK = T' * localK * T;
                    elemGlobalM = T' * localM * T;

                    elemSymErr = norm(elemGlobalK - elemGlobalK','fro') /  norm(elemGlobalK,'fro');

                    if elemSymErr > 1e-10
                        warning('Element stiffness matrix lost symmetry')
                    end

                    % 6. assembly
                    
                    dofs1 = 6*(row1-1) + (1:6);
                    dofs2 = 6*(row2-1) + (1:6);
                    
                    dofs = [dofs1 dofs2];
                    obj.globalK(dofs,dofs) = obj.globalK(dofs,dofs) + elemGlobalK;
                    obj.globalM(dofs,dofs) = obj.globalM(dofs,dofs) + elemGlobalM;

                    % diagnostics
                    % norm(localK - localK','fro')
                    % norm(localM - localM','fro')
                    % norm(elemGlobalK - elemGlobalK','fro')
                    % norm(obj.globalK - obj.globalK','fro')
                    % norm(obj.globalM - obj.globalM','fro')

                    % fill in the entries for the second node

                    % go through the idxList, each node there has
                    % contributes 6 states
                end
            end

            % Put the stiffness matrix into MATLAB sparse form
            obj.sparseFormK = sparse(obj.globalK);
        end         
        
        function applyLoads(obj,loadCell)

            coordList = obj.nodeCoords(:,2:4);
            nLoads = size(loadCell,1);
            F = zeros(size(obj.globalK,1),1);

            for i = 1:nLoads
                loadCoords = loadCell{i,1};
                listRow = find( all(coordList == loadCoords,2) ,1);
                if isempty(listRow)
                    warning('CAUTION! Load applied to non-nodal coordinate! Please Revise!')
                    break 
                end
                g = 6*(listRow-1) + (1:6);
                F(g) = loadCell{i,2};
            end
            obj.loadsF = F;
        end

        function boundaryConditionElim(obj,boundaryCell)
            % the boundary matrix will consist of:
            coordList = obj.nodeCoords(:,2:4);
            nBoundaryConditions = size(boundaryCell,1);
            freeDofs = 1:size(obj.globalK,1);

            for i = 1:nBoundaryConditions

                boundaryCoords = boundaryCell{i,1};
                listRow = find( all(coordList == boundaryCoords,2) ,1);
                if isempty(listRow)
                    warning('CAUTION! Boundary condition applied to non-nodal coordinate! Please Revise!')
                    break 
                end
                
                % process boundary condition
                bcToggle = boundaryCell{i,2};
                bcToggle = nonzeros( [1,2,3,4,5,6].* bcToggle )';
                % entry indicies of all constrained Dofs
                constDofs = (bcToggle) + 6*(listRow-1);
                % find free Dofs
                freeDofs = setdiff(freeDofs,constDofs);
            end  
            % resize K and F 
            obj.reducedK = obj.globalK(freeDofs,freeDofs);
            obj.sparseReducedK = sparse(obj.reducedK);

            obj.reducedM = obj.globalM(freeDofs,freeDofs);
            obj.sparseReducedM = sparse(obj.reducedM);

            obj.reducedF = obj.loadsF(freeDofs);
            obj.freeNodalDofs = freeDofs;
        end

        function solveFEA(obj)
            % solve the system
            % K*U = F

            Kff = obj.sparseReducedK;
            Ff = obj.reducedF;

            % 1. Check Symmetry 
            symErr = norm(Kff-Kff','fro') / norm(Kff,'fro');
            if symErr > 1e-10
                warning('Global stiffness matrix is not symmetric.');
                disp(['Symmetric normalized error:   ',symErr])
            end
            % 2. Check Rank
            [~,p] = chol(Kff);
            if p > 0
                error('Structure is singular. Rigid body modes or mechanism detected.');
            end

            % 3. Check conditioning
            condEst = condest(Kff);
            if condEst > 1e12
                warning('Matrix is badly conditioned.');
            end

            % 4. Solve by inversion
            try
                Uf = Kff \ Ff;
            catch ME
                error("Solver failed: %s", ME.message);
            end

            % 5. validate solution
            if any(isnan(Uf)) || any(isinf(Uf))
                error('Invalid displacement solution.');
            end
            
            % 6. store solution
            solU = zeros(size(obj.globalK,1),1);
            solU(obj.freeNodalDofs) = Uf;
            obj.solutionU = solU;

            % just translational displacements
            obj.disU = [solU(1:6:end),solU(2:6:end),solU(3:6:end)];
            % just rotations
            obj.rotU = [solU(4:6:end),solU(5:6:end),solU(6:6:end)];
            % deformed structure
            obj.defNodeCoords = obj.nodeCoords(:,2:4) + obj.disU;
        end

        function [constMatrix] = findConstMat(obj,assemblyMatrix,constCell)

            nComponenets = size(constCell,1); 
            nCompElements = assemblyMatrix(:,7);
            constMatrix = zeros(0,6);

            idxList = obj.nodeCoords(:,1);

            obj.nodeMasses = zeros(length(idxList),2); 
            obj.nodeMasses(:,1) = idxList;



            for i = 1:nComponenets 

                % A,E,G,Iy,Iz,J

                A_dist = constCell{i,1};
                A_len = length(A_dist);
                xCanA = linspace(1,nCompElements(i),A_len);
                A = interp1(xCanA,A_dist, 1:nCompElements(i));

                E_dist = constCell{i,2};
                E_len = length(E_dist);
                xCanE = linspace(1,nCompElements(i),E_len);
                E = interp1(xCanE,E_dist, 1:nCompElements(i));

                G_dist = constCell{i,3};
                G_len = length(G_dist);
                xCanG = linspace(1,nCompElements(i),G_len);
                G = interp1(xCanG,G_dist, 1:nCompElements(i));

                Iv_dist = constCell{i,4};
                Iv_len = length(Iv_dist);
                xCanIv = linspace(1,nCompElements(i),Iv_len);
                Iv = interp1(xCanIv,Iv_dist, 1:nCompElements(i));

                Iw_dist = constCell{i,5};
                Iw_len = length(Iw_dist);
                xCanIw = linspace(1,nCompElements(i),Iw_len);
                Iw = interp1(xCanIw,Iw_dist, 1:nCompElements(i));

                J_dist = constCell{i,6};
                J_len = length(J_dist);
                xCanJ = linspace(1,nCompElements(i),J_len);
                J = interp1(xCanJ, J_dist, 1:nCompElements(i));
                
                % masses:
                
                rho_dist = constCell{i,7};
                rho_len = length(rho_dist);
                xCanRho = linspace(1,nCompElements(i),rho_len);
                rho = interp1(xCanRho, rho_dist, 1:nCompElements(i));

                % radii of gyration

                rg_dist = constCell{i,8};
                rg_len = length(rg_dist);
                xCanRg = linspace(1,nCompElements(i),rg_len);
                r_g = interp1(xCanRg, rg_dist, 1:nCompElements(i));

                % concat
                constMatrix = [constMatrix ; [A',E',G',Iv',Iw',J',rho',r_g'] ];

            end
        end

        function dispResult(obj,scaleFactor)
            figure
            hold on
            %grid on
            axis equal padded
            xlabel('X')
            ylabel('Y')
            zlabel('Z')
            
            % set a front view: looking along negative Y axis (X to right, Z up)
            view([-90 0]) % sets azimuth=0, elevation=0 -> front in many conventions
            % ensure camera orientation matches typical front view
            camva('manual');
            camproj('perspective');
            % optionally adjust camera up vector so Z is up
            set(gca,'CameraUpVector',[0 0 1]);

            title('Deformed Structure')
            % undeformed nodal coordinates
            unDeform = obj.nodeCoords(:,2:4);
            % deformed nodal coordinates
            visDeform = unDeform + scaleFactor * obj.disU;
            nAssemblies = length(obj.inAssemblyId);
            % loop through each structural component
            for i = 1:nAssemblies
                assemblyIds = obj.inAssemblyId{i};
                nNodes = length(assemblyIds);
                undeformedCoords = zeros(nNodes,3);
                deformedCoords   = zeros(nNodes,3);
                % recover coordinates corresponding to node IDs
                for j = 1:nNodes
                    nodeId = assemblyIds(j);
                    rowIdx = find(obj.nodeCoords(:,1) == nodeId,1);
                    undeformedCoords(j,:) = unDeform(rowIdx,:);
                    deformedCoords(j,:)   = visDeform(rowIdx,:);
                end
                % undeformed structure
                plot3( ...
                    undeformedCoords(:,1), ...
                    undeformedCoords(:,2), ...
                    undeformedCoords(:,3), ...
                    '--k', ...
                    'LineWidth',1);
        
                % deformed structure
                plot3( ...
                    deformedCoords(:,1), ...
                    deformedCoords(:,2), ...
                    deformedCoords(:,3), ...
                    '-r', ...
                    'LineWidth',2);
        
                % deformed nodes
                plot3( ...
                    deformedCoords(:,1), ...
                    deformedCoords(:,2), ...
                    deformedCoords(:,3), ...
                    '.r', ...
                    'MarkerSize',12);
        
            end
        
            legend('Undeformed','Deformed')
        
        end

        function dispMode(obj, scaleFactor, minMode, maxMode)
            figure('Color','w')
            hold on
            grid on
            box on
            axis equal
            set(gca,'FontName','CMU Serif','FontSize',15,'LineWidth',1, ...
                    'GridAlpha',0.15,'TickDir','out')
            xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)')
            %title('Mode Shapes')
        
            % undeformed coordinates
            unDeform = obj.nodeCoords(:,2:4);
            nDOF = size(obj.globalK,1);
            colors = lines(maxMode);
            styles = {'-','--',':','-.'};   % cycles if more modes than styles
        
            % natural frequencies (Hz) --- ADJUST property name if needed
            freqHz = obj.freqListHz(:);
        
            % graphics handles
            hUndeformed = gobjects(1,1);
            hModes = gobjects(maxMode-minMode,1);
        
            %% ---------------------------------
            % Plot undeformed geometry ONCE
            % ----------------------------------
            firstPlot = true;
            for i = 1:length(obj.inAssemblyId)
                assemblyIds = obj.inAssemblyId{i};
                nA = length(assemblyIds);
                undeformedCoords = zeros(nA,3);
                for j = 1:nA
                    nodeId = assemblyIds(j);
                    rowIdx = find(obj.nodeCoords(:,1) == nodeId,1);
                    undeformedCoords(j,:) = unDeform(rowIdx,:);
                end
                h = plot3(undeformedCoords(:,1), ...
                          undeformedCoords(:,2), ...
                          undeformedCoords(:,3), ...
                          '--', ...
                          'Color',[0.6 0.6 0.6], ...
                          'LineWidth',1);
                if firstPlot
                    hUndeformed = h;
                    firstPlot = false;
                end
            end
        
            %% ---------------------------------
            % Plot mode shapes
            % ----------------------------------
            for mode = minMode:maxMode
                fullMode = zeros(nDOF,1);
                fullMode(obj.freeNodalDofs) = obj.eigShape(:,mode);
                modeDOFs = reshape(fullMode,6,[])';
                modeDisp = modeDOFs(:,1:3);
                visDeform = unDeform + scaleFactor * (modeDisp);
        
                firstPlot = true;
                for i = 1:length(obj.inAssemblyId)
                    assemblyIds = obj.inAssemblyId{i};
                    nA = length(assemblyIds);
                    deformedCoords = zeros(nA,3);
                    for j = 1:nA
                        nodeId = assemblyIds(j);
                        rowIdx = find(obj.nodeCoords(:,1) == nodeId,1);
                        deformedCoords(j,:) = visDeform(rowIdx,:);
                    end
                    h = plot3(deformedCoords(:,1), ...
                              deformedCoords(:,2), ...
                              deformedCoords(:,3), ...
                              '-', ...
                              'Color', colors(mode,:), ...
                              'LineWidth',2);
                    if firstPlot
                        hModes(mode) = h;
                        firstPlot = false;
                    end
                end
            end

            %% ---------------------------------
            % Legend
            % ----------------------------------
            legendHandles = [hUndeformed; hModes(minMode:maxMode)];
            legendLabels = [{'Undeformed'}, ...
                arrayfun(@(x) sprintf('Mode %d (%.2f Hz)', x, freqHz(x)), ...
                         minMode:maxMode, 'UniformOutput', false)];
            legend(legendHandles, legendLabels, ...
                   'Location','northeastoutside','Box','on','FontName','CMU Serif')
        
            view([-50 10])
        end

        function K = stiffness(obj)

            p = obj.elemProps;

            K = obj.localStiffness( ...
                p.L, p.A, p.E, p.G, p.Iy, p.Iz, p.J);

        end
        
        function modalSolver(obj,nModes)
        
            M = obj.sparseReducedM;
            K = obj.sparseReducedK;

            K = (K + K')/2;
            M = (M + M')/2;

            % generalized eigenvalue solve
            [V,D] = eigs(K,M,nModes,0);
        
            % sort eigenvalues
            [lambda,idx] = sort(real(diag(D)));
        
            D = diag(lambda);
            V = V(:,idx);
        
            % mass normalize
            for i = 1:size(V,2)
                V(:,i) = V(:,i) / sqrt(V(:,i)' * M * V(:,i));
            end
        
            % store modal data
            obj.eigShape = V;
        
            obj.modalM = V' * M * V;
            obj.modalK = V' * K * V;
        
            obj.freqList   = sqrt(diag(D));          % rad/s
            obj.freqListHz  = obj.freqList/(2*pi);       % Hz
        
            % diagnostics
            fprintf('Mass orthogonality error: %e\n', ...
                norm(obj.modalM - eye(size(obj.modalM))));
        
            fprintf('Stiffness orthogonality error: %e\n', ...
                norm(obj.modalK - diag(diag(obj.modalK))));      
        end

        function dampingSolver(obj,targetRatio,cutOffFreq)

            % first mode frequency
            w1 = obj.freqList(1);
            % cutoff frequency
            w2 = 2*pi*cutOffFreq;
            
            alpha = 2*targetRatio*w1*w2/(w1+w2);
            beta  = 2*targetRatio/(w1+w2);
            
            obj.rayleighC = alpha*obj.modalM + beta*obj.modalK;
            
            w = obj.freqList;
            zeta = alpha./(2*w) + beta*w/2;
            
            fprintf('Minimum damping ratio = %.4f at %.2f Hz\n', ...
                    2*sqrt(w1*w2)/(w1+w2)*targetRatio, ...
                    sqrt(w1*w2)/(2*pi));

        end

    end

    

    %% PRIVATE METHODS
    methods (Access = private)
       function [A,E,G,Iy,Iz,J,rho,r_g] = setElemProperties(~,constantsMatrix,j)
           
            A = constantsMatrix(j,1);
            E = constantsMatrix(j,2);
            G = constantsMatrix(j,3);

            Iy = constantsMatrix(j,4);
            Iz = constantsMatrix(j,5);
            J  = constantsMatrix(j,6);

            rho = constantsMatrix(j,7);
            r_g = constantsMatrix(j,8);

        end

        function K = localStiffness(~,L,A,E,G,Iy,Iz,J)

            K = [ ...

                 E*A/L,            0,              0,            0,              0,              0,    -E*A/L,            0,              0,            0,              0,              0;

                       0,   12*E*Iz/L^3,          0,            0,              0,    6*E*Iz/L^2,          0,  -12*E*Iz/L^3,          0,            0,              0,    6*E*Iz/L^2;

                       0,            0,   12*E*Iy/L^3,         0,   -6*E*Iy/L^2,              0,          0,            0,  -12*E*Iy/L^3,         0,   -6*E*Iy/L^2,              0;

                       0,            0,              0,      G*J/L,             0,              0,          0,            0,              0,     -G*J/L,             0,              0;

                       0,            0,   -6*E*Iy/L^2,         0,    4*E*Iy/L,              0,          0,            0,    6*E*Iy/L^2,         0,    2*E*Iy/L,              0;

                       0,    6*E*Iz/L^2,          0,            0,              0,     4*E*Iz/L,          0,   -6*E*Iz/L^2,          0,            0,              0,     2*E*Iz/L;

                -E*A/L,            0,              0,            0,              0,              0,     E*A/L,            0,              0,            0,              0,              0;

                       0,  -12*E*Iz/L^3,          0,            0,              0,   -6*E*Iz/L^2,         0,   12*E*Iz/L^3,          0,            0,              0,   -6*E*Iz/L^2;

                       0,            0,  -12*E*Iy/L^3,         0,    6*E*Iy/L^2,              0,         0,            0,   12*E*Iy/L^3,         0,    6*E*Iy/L^2,              0;

                       0,            0,              0,     -G*J/L,             0,              0,         0,            0,              0,      G*J/L,             0,              0;

                       0,            0,   -6*E*Iy/L^2,         0,    2*E*Iy/L,              0,         0,            0,    6*E*Iy/L^2,         0,    4*E*Iy/L,              0;

                       0,    6*E*Iz/L^2,          0,            0,              0,     2*E*Iz/L,         0,   -6*E*Iz/L^2,          0,            0,              0,     4*E*Iz/L

            ];

        end

        function M = localMasses(~,L,rho,r_g)

            M = rho*L * [ ...

                            1/3   0     0     0     0           0 ...
                            1/6   0     0     0     0           0 ;
                            
                            0     13/35 0     0     0           11*L/210 ...
                            0     9/70  0     0     0          -13*L/420 ;
                            
                            0     0     13/35 0    -11*L/210    0 ...
                            0     0     9/70  0     13*L/420    0 ;
                            
                            0     0     0     0     0           0 ...
                            0     0     0     0     0           0 ;
                            
                            0     0    -11*L/210 0   L^2/105    0 ...
                            0     0    -13*L/420 0  -L^2/140    0 ;
                            
                            0     11*L/210 0     0   0           L^2/105 ...
                            0     13*L/420 0     0   0          -L^2/140 ;
                            
                            1/6   0     0     0     0           0 ...
                            1/3   0     0     0     0           0 ;
                            
                            0     9/70  0     0     0           13*L/420 ...
                            0     13/35 0     0     0          -11*L/210 ;
                            
                            0     0     9/70  0    -13*L/420    0 ...
                            0     0     13/35 0     11*L/210    0 ;
                            
                            0     0     0     0     0           0 ...
                            0     0     0     0     0           0 ;
                            
                            0     0     13*L/420 0  -L^2/140    0 ...
                            0     0     11*L/210 0   L^2/105    0 ;
                            
                            0    -13*L/420 0     0   0          -L^2/140 ...
                            0    -11*L/210 0     0   0           L^2/105 ];

            % Torsional inertia
            Ip = rho * L * r_g^2;   % or m*r_g^2 depending on your definition

            Mt = (Ip/6) * [2 1;
                             1 2];
            
            M(4,4)   = M(4,4)   + Mt(1,1);
            M(4,10)  = M(4,10)  + Mt(1,2);
            M(10,4)  = M(10,4)  + Mt(2,1);
            M(10,10) = M(10,10) + Mt(2,2);


        end

    end

end