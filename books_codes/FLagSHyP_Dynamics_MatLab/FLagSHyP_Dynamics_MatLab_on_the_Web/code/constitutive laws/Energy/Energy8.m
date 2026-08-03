%--------------------------------------------------------------------------
% Evaluates the energy for material type 8.
%--------------------------------------------------------------------------
function Energy = Energy8(kinematics,properties)

mu              =  properties(2);
lambda_princ    =  kinematics.lambda;
lambda33        =  1/(lambda_princ(1)*lambda_princ(2));

Energy          = mu*(log(lambda_princ(1))^2 + log(lambda_princ(2))^2 + 1/lambda33);                  


