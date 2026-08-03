%--------------------------------------------------------------------------
% Evaluates the energy for material type 6.
%--------------------------------------------------------------------------
function Energy = Energy6(kinematics,properties)
mu              = properties(2);  
j               = kinematics.J;              
b               = kinematics.b;
Energy          = mu/2*(trace(b) + 1/j^2 - 3); 

end