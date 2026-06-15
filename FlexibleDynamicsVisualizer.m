close all


load('externalInfo.mat')
load('stripMatricies.mat')

% run the simulink vis.


% save simout (convention)
% t = out.simout.Time;
% q = out.simout.Data;
% q_OL = out.simout1.Data;
% u = out.simout2.Data;

% save simout (combine)
t = out.simout.Time;
q = squeeze(out.simout.Data)';
q_OL = squeeze(out.simout1.Data)';
u = squeeze(out.simout2.Data)';


r = zeros(size(V,1),size(t,1));

for i = 1:size(q,1)
    q_temp = q(i,:)';
    q_OL_temp = q_OL(i,:)';
    r(:,i) = V * q_temp;
    r_OL(:,i) = V * q_OL_temp;
end

r_transx = r(1:6:end,:) ;
r_transy = r(2:6:end,:) ;
r_transz = r(3:6:end,:) ;

r_OL_transx = r_OL(1:6:end,:) ;
r_OL_transy = r_OL(2:6:end,:) ;
r_OL_transz = r_OL(3:6:end,:) ;

attx = norm(r_transx) / norm(r_OL_transx)
atty = norm(r_transy) / norm(r_OL_transy)
attz = norm(r_transz) / norm(r_OL_transz)

[~,wingTipR_IDX] =  max(Coords(:,3));  % largest y coord;
[~,wingTipL_IDX] =  min(Coords(:,3));  % smallest y coord;

tipDefR_OL = r_OL_transz(wingTipR_IDX,:);
tipDefL_OL = r_OL_transz(wingTipL_IDX,:);

tipDefR_CL = r_transz(wingTipR_IDX,:);
tipDefL_CL = r_transz(wingTipL_IDX,:);

strain_energy_att = norm(tipDefR_CL)/norm(tipDefR_OL);

disp(['Wingtip strain energy attenuation: ', num2str(strain_energy_att)])

save('timeHistory.mat','t','r','r_transx','r_transy','r_transz')

disp('Aileron Means, Standard Deviations')

std2R = 2*std(u(:,1))
std2L = 2*std(u(:,2))
meanR = mean(u(:,1))
meanL = mean(u(:,2))



% Coords:
% [nodeID x y z]
%
% r_transx, r_transy, r_transz:
% [nFreeNodes x nFrames]

close all

scaleFactor = 1;
% or use this instead
%scaleFactor = 1 / max(max(r_transz));

% ------------------------------
% Plot Tip deflections
% ------------------------------

% --- Global figure styling (place once, before plotting) ---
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

% figure('Color','w')
% 
% % subplot(3,1,1)
% % hold on; grid on; box on
% % plot(t, tipDefR_CL, 'r',   'LineWidth', 1.5)
% % plot(t, tipDefR_OL, '-.k', 'LineWidth', 1.5)
% % ylabel('Tip Deflection (m)')
% % xlabel('Simulation Time (s)')
% % legend('Closed Loop Deflection','Open Loop Deflection','Location','best')
% 
% subplot(2,1,1)
% hold on; grid on; box on
% plot(t, 2*tipDefL_CL, 'r',   'LineWidth', 1.5)
% plot(t, 2*tipDefL_OL, '-.k', 'LineWidth', 1.5)
% ylabel('Tip Deflection (m)')
% xlabel('Simulation Time (s)')
% legend('Closed Loop Deflection','Open Loop Deflection','Location','best')
% 
% subplot(2,1,2)
% hold on; grid on; box on
% elv = (u(:,3) + u(:,4)) / 2;
% plot(t, u(:,1), 'LineWidth', 1.5)
% plot(t, u(:,2), 'LineWidth', 1.5)
% %plot(t, elv,    'LineWidth', 1.5)
% ylabel('Control Surface Actuation (deg)')
% xlabel('Simulation Time (s)')
% legend('$\mathrm{Ail}_R$','$\mathrm{Ail}_L$','Elv','Location','best')
% 
% 
% % ------------------------------
% % Aileron actuation distributions
% % ------------------------------
% figure('Color','w')
% hold on; grid on; box on
% 
% cR = [0.85 0.10 0.10];   % right aileron
% cL = [0.10 0.30 0.85];   % left aileron
% 
% % normalised histograms (probability density)
% histogram(u(:,1), 'Normalization','pdf', ...
%     'FaceColor',cR, 'FaceAlpha',0.30, 'EdgeColor','none')
% histogram(u(:,2), 'Normalization','pdf', ...
%     'FaceColor',cL, 'FaceAlpha',0.30, 'EdgeColor','none')
% 
% % kernel density estimates
% [fR,xR] = ksdensity(u(:,1));
% [fL,xL] = ksdensity(u(:,2));
% plot(xR, fR, 'Color',cR, 'LineWidth',1.8)
% plot(xL, fL, 'Color',cL, 'LineWidth',1.8)
% 
% % mean markers
% xline(meanR, '--', 'Color',cR, 'LineWidth',1.2, 'Alpha',0.8)
% xline(meanL, '--', 'Color',cL, 'LineWidth',1.2, 'Alpha',0.8)
% 
% xlabel('Control Surface Actuation (deg)')
% ylabel('Probability Density')
% legend('$\mathrm{Ail}_R$ histogram','$\mathrm{Ail}_L$ histogram', ...
%        '$\mathrm{Ail}_R$ KDE','$\mathrm{Ail}_L$ KDE', ...
%        'Location','best')



% special plots
AIL_R = out.simout3.Data(:,1);
AIL_L = out.simout3.Data(:,6);
roll = out.simout4.Data(:,1);

% ------------------------------
% Aileron actuation and roll rate
% ------------------------------
figure('Color','w')

subplot(2,1,1)
hold on; grid on; box on
plot(t, AIL_R, '-','LineWidth', 1.5)
plot(t, AIL_L,'-.','LineWidth', 1.5)
ylabel('Control Actuation (deg)')
xlabel('Simulation Time (s)')
legend('$\mathrm{Ail}_R$','$\mathrm{Ail}_L$','Location','best')

subplot(2,1,2)
hold on; grid on; box on
plot(t, roll, 'LineWidth', 1.5)
ylabel('Roll Rate (rad/s)')
xlabel('Simulation Time (s)')
legend('Roll Rate','Location','best')


%% --------------------------------------------------------
% VIDEO SETUP
% ---------------------------------------------------------

desiredFPS = 30;

video = VideoWriter('FEAAnimation.mp4','MPEG-4');
video.FrameRate = desiredFPS;

open(video)

%% --------------------------------------------------------
% FRAME SAMPLING
% ---------------------------------------------------------

dt = mean(diff(t));          % simulation timestep
simFPS = 1/dt;               % effective simulation sampling rate

frameStep = max(1, round(simFPS / desiredFPS));

frameIndices = 1:frameStep:length(t);

%% --------------------------------------------------------
% FIGURE SETUP
% ---------------------------------------------------------

fig = figure( ...
    'Color','w', ...
    'Position',[200 150 700 600]);

%% --------------------------------------------------------
% CUSTOM AXES LAYOUT
% ---------------------------------------------------------

% Large isometric view (top)

ax1 = axes( ...
    'Position',[0.07 0.38 0.86 0.5]);

hold(ax1,'on')
grid(ax1,'on')
axis(ax1,'equal')

view(ax1,3)

xlabel(ax1,'X')
ylabel(ax1,'Y')
zlabel(ax1,'Z')

title(ax1,'Isometric View')

%% Front view (bottom left)

ax2 = axes( ...
    'Position',[0.07 0.07 0.40 0.22]);

hold(ax2,'on')
grid(ax2,'on')
axis(ax2,'equal')

view(ax2,[1 0 0])

xlabel(ax2,'Y')
ylabel(ax2,'Z')

title(ax2,'Front View')

%% Side view (bottom right)

ax3 = axes( ...
    'Position',[0.53 0.07 0.40 0.22]);

hold(ax3,'on')
grid(ax3,'on')
axis(ax3,'equal')

view(ax3,[0 1 0])

xlabel(ax3,'X')
ylabel(ax3,'Z')

title(ax3,'Side View')

%% --------------------------------------------------------
% FREE NODES
% ---------------------------------------------------------

freeNodeRows = ((freeDofs(1:6:end)-1)/6)' + 1;

baseCoords = Coords(freeNodeRows,2:4);

freeNodeIds = Coords(freeNodeRows,1);

%% --------------------------------------------------------
% NODE LOOKUP MAPS
% ---------------------------------------------------------

% Fast lookup for free nodes
freeNodeMap = containers.Map( ...
    num2cell(freeNodeIds), ...
    num2cell(1:length(freeNodeIds)));

% Fast lookup for all nodes
allNodeIds = Coords(:,1);

coordMap = containers.Map( ...
    num2cell(allNodeIds), ...
    num2cell(1:length(allNodeIds)));

%% --------------------------------------------------------
% GRAPHICS OBJECTS
% ---------------------------------------------------------

nAssemblies = length(inAssemblyId);

colors = lines(nAssemblies);

hLines1 = gobjects(nAssemblies,1);
hLines2 = gobjects(nAssemblies,1);
hLines3 = gobjects(nAssemblies,1);

for i = 1:nAssemblies

    hLines1(i) = plot3( ...
        ax1,nan,nan,nan, ...
        '-', ...
        'LineWidth',2, ...
        'Color',colors(i,:));

    hLines2(i) = plot3( ...
        ax2,nan,nan,nan, ...
        '-', ...
        'LineWidth',2, ...
        'Color',colors(i,:));

    hLines3(i) = plot3( ...
        ax3,nan,nan,nan, ...
        '-', ...
        'LineWidth',2, ...
        'Color',colors(i,:));

end

%% --------------------------------------------------------
% AXIS LIMITS (INCLUDING MAX DEFORMATION)
% ---------------------------------------------------------

allCoords = Coords(:,2:4);

%% Maximum deformation magnitude over entire simulation

maxDefX = 1;%scaleFactor * max(abs(r_transx(:)));
maxDefY = 1;%scaleFactor * max(abs(r_transy(:)));
maxDefZ = 1;%scaleFactor * max(abs(r_transz(:)));

%% Raw geometry bounds

xmin = min(allCoords(:,1)) - maxDefX;
xmax = max(allCoords(:,1)) + maxDefX;

ymin = min(allCoords(:,2)) - maxDefY;
ymax = max(allCoords(:,2)) + maxDefY;

zmin = min(allCoords(:,3)) - maxDefZ;
zmax = max(allCoords(:,3)) + maxDefZ;

%% Extra visual padding

xrange = xmax - xmin;
yrange = ymax - ymin;
zrange = zmax - zmin;

xpad = 0.10 * max(xrange,1e-6);
ypad = 0.10 * max(yrange,1e-6);
zpad = 0.10 * max(zrange,1e-6);

xlims = [xmin - xpad, xmax + xpad];
ylims = [ymin - ypad, ymax + ypad];
zlims = [zmin - zpad, zmax + zpad];

%% Apply limits

axesList = [ax1 ax2 ax3];

for ax = axesList

    xlim(ax,xlims)
    ylim(ax,ylims)
    zlim(ax,zlims)

end

%% --------------------------------------------------------
% ANIMATION LOOP
% ---------------------------------------------------------

for k = frameIndices

    %% Current deformation

    deform = [ ...
        r_transx(:,k), ...
        r_transy(:,k), ...
        r_transz(:,k)];

    %% Deformed free-node coordinates

    visCoords = baseCoords + scaleFactor * deform;

    %% Update each assembly

    for i = 1:nAssemblies

        assemblyIds = inAssemblyId{i};

        nNodes = length(assemblyIds);

        assemblyCoords = zeros(nNodes,3);

        for j = 1:nNodes

            nodeId = assemblyIds(j);

            %% Free node

            if isKey(freeNodeMap,nodeId)

                freeIdx = freeNodeMap(nodeId);

                assemblyCoords(j,:) = visCoords(freeIdx,:);

            %% Constrained/fixed node

            else

                rowIdx = coordMap(nodeId);

                assemblyCoords(j,:) = Coords(rowIdx,2:4);

            end

        end

        %% Update all views

        set(hLines1(i), ...
            'XData',assemblyCoords(:,1), ...
            'YData',assemblyCoords(:,2), ...
            'ZData',assemblyCoords(:,3));

        set(hLines2(i), ...
            'XData',assemblyCoords(:,1), ...
            'YData',assemblyCoords(:,2), ...
            'ZData',assemblyCoords(:,3));

        set(hLines3(i), ...
            'XData',assemblyCoords(:,1), ...
            'YData',assemblyCoords(:,2), ...
            'ZData',assemblyCoords(:,3));

    end

    %% Global title

    sgtitle(sprintf('Time = %.3f s',t(k)))

    %% Render efficiently

    drawnow limitrate

    %% Capture frame

    frame = getframe(fig);

    writeVideo(video,frame);

end

%% --------------------------------------------------------
% CLOSE VIDEO
% ---------------------------------------------------------

close(video)

disp('Video saved: FEAAnimation.mp4')