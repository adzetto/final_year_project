%--------------------------------------------------------------------------
% Evaluates the energy for material type 5.
%--------------------------------------------------------------------------
function Energy = Energy5(kinematics,properties,dimension)
mu              = properties(2);  
J               = kinematics.J;
b               = kinematics.b;

Energy     =  mu/2*(J^(-2/3)*trace(b) - dimension);


end