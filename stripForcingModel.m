function [F] =  stripForcingModel(freeNodeCoords,freeNodeDerivatives,flowInfo,wingInfo)
   F = zeros(size(freeNodeCoords));
   % for each node, uses displacement, and position derivatives
   h = freeNodeCoords(:,2:6:end);
   alpha = freeNodeCoords(:,4:6:end);
   D_h = freeNodeDerivatives(:,2:6:end);
   D_alpha = freeNodeDerivatives(:,4:6:end);
   % flow constants
   U = flowInfo(1);
   rho = flowInfo(2);
   % wing constants
   chord = wingInfo(1);
   e = wingInfo(2);
   elemLength = wingInfo(3);
   % sectional lift and moment
   [L,M] = quasiSteadyStripTheory(e,U,alpha,D_alpha,D_h,rho,chord,Cl_alpha);
   % forcing vector
   F(:,2:6:end) = elemLength*L;
   F(:,4:6:end) = elemLength*M;
end