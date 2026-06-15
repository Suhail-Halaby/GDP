clear
clc
close 

WNG = readmatrix('wing_properties_v1.csv');
WNG = WNG(2:end,:);


WNG_dist = struct(); 

WNG_dist.rootChord = WNG(1,2);
WNG_dist.tipChord = WNG(end,2);
WNG_dist.roota =  2*( 0.15*WNG(1,2) + WNG(1,3)/2 + WNG(1,7) ) / WNG(1,2);
WNG_dist.tipa =  2*( 0.15*WNG(end,2) + WNG(end,3)/2 + WNG(1,7) ) / WNG(end,2);

WNG_dist.A = WNG(:,9);
WNG_dist.E = WNG(:,12);
WNG_dist.G = WNG(:,13);
% double check!
WNG_dist.Iv = WNG(:,15);
WNG_dist.Iw = WNG(:,14);
WNG_dist.J = WNG(:,16);
% unceartain
WNG_dist.rg = WNG(:,18);
WNG_dist.m = WNG(:,20);

save('structuresData.mat',"WNG_dist")


%% Trusses:

STR = readmatrix('control_input_ver3.csv');
STR = STR(2:end,:);


STR_dist = struct(); 

STR_dist.rootChord = STR(1,2);
STR_dist.tipChord = STR(end,2);
STR_dist.roota =  2*( 0.15*STR(1,2) + STR(1,3)/2 + STR(1,7) ) / STR(1,2);
STR_dist.tipa =  2*( 0.15*STR(end,2) + STR(end,3)/2 + STR(1,7) ) / STR(end,2);

STR_dist.A = STR(:,8);
STR_dist.E = STR(:,9);
STR_dist.G = STR(:,10);
% double check!
STR_dist.Iv = STR(:,11);
STR_dist.Iw = STR(:,12);
STR_dist.J = STR(:,14);
% unceartain
STR_dist.rg = STR(:,16);
STR_dist.m = STR(:,18);

save('structuresDataStrut.mat',"STR_dist")



