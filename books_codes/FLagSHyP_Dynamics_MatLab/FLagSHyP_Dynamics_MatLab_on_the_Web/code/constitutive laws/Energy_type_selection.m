%--------------------------------------------------------------------------
% Obtain energy (for incompressible or nearly incompressible, 
% only deviatoric component) and internal variables in plasticity.
%--------------------------------------------------------------------------
function Energy = Energy_type_selection(kinematics,properties,dim,matyp)

switch matyp
    case 1
         Energy = Energy1(kinematics,properties);
    case 3
         Energy = Energy3(kinematics,properties,dim);
    case 4
         Energy = Energy4(kinematics,properties);
    case 5
         Energy = Energy5(kinematics,properties,dim);
    case 6
         Energy = Energy6(kinematics,properties);
    case 7
         Energy = Energy7(kinematics,properties,dim);
    case 8
         Energy = Energy8(kinematics,properties,dim);
    case 17
         Energy  = Energy17(kinematics,properties,dim);
end



