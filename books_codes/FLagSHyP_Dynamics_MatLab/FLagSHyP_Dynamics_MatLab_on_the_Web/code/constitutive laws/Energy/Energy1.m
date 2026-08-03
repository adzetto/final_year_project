%--------------------------------------------------------------------------
% Evaluates the energy for material type 1.
%--------------------------------------------------------------------------
function Energy = Energy1(kinematics,properties)

mu              = properties(2);
lambda          = properties(3);
J               = kinematics.J;
b               = kinematics.b;
dim             =  size(b,1);

Energy          =  mu/2*(trace(b) - dim) - mu*log(J) + lambda/2*(log(J))^2;
end