function [COMP] = fixed_cfl(GEO,CON,COMP)

%--------------------------------------------------------------------------
% Controlled by CFL input parameter
%--------------------------------------------------------------------------
hmin                      = min(GEO.h);
COMP.dt                   = CON.CFL * hmin / COMP.upmax;

end