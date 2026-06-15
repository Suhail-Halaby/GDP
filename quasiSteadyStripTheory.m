function [L_sec,M_sec] = quasiSteadyStripTheory(e,U,alpha,D_alpha,D_h,rho,chord,Cl_alpha)
    % input contains alpha, h and their first order derivatives
    % U is the streamwise component of the freestream velocity
    % Sectional lift coeff.

    % e -- distance of elastix axis nondimensionalized:
    % e = X_ea/b

    b = chord/2;

    alpha_eff =  alpha + (D_h/U) + (b*D_alpha/U)*(0.5-e); 
    q = (rho * b * U^2);
    L_sec = q * Cl_alpha * alpha_eff ;
    M_sec = -(q*Cl_alpha*alpha_eff)*(b*(a+0.5));

end