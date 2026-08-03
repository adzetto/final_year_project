%--------------------------------------------------------------------------
% Evaluates the energy for material type 3.
%--------------------------------------------------------------------------
function Energy = Energy3(kinematics,properties,dim)
mu              = properties(2);
lambda          = properties(3);
J               = kinematics.J;
lambda_princ    = kinematics.lambda;

Energy  =  0;
for idim=1:dim    
    Energy      =  Energy + mu*(log(lambda_princ(idim)))^2;    
end

Energy  =  Energy + lambda/2*(log(J))^2;