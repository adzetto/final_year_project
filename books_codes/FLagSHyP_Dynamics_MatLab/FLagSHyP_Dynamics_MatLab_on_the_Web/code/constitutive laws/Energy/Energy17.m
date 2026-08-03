%--------------------------------------------------------------------------
% Computes the energy for material 17. 
%--------------------------------------------------------------------------
function Energy = Energy17(kinematics,properties,dim)

mu              = properties(2);
J               = kinematics.J;
lambda_princ    = kinematics.lambda;

for idim=1:dim    
    Energy      = Energy + mu*log(lambda_princ(idim))^2;                  
end
Energy          = Energy - mu/3*(log(J))^2;