%--------------------------------------------------------------------------
% Evaluates the energy for material type 4.
%--------------------------------------------------------------------------
function Energy = Energy4(kinematics,properties)
mu              = properties(2);
lambda          = properties(3);
j               = kinematics.J;
lambda_princ    = kinematics.lambda;
gamma           = 2*mu/(lambda + 2*mu); 
lambda          = gamma*lambda;

Energy      =  mu*((log(lambda_princ(1)))^2 + (log(lambda_princ(2)))^2) + ...
               lambda/2*(log(j))^2;    


end