%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%
%  Compute lumped mass matrix and its inverse for leap-frog algorithm
%
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------

function [Lumped_Mass,Inv_Lumped_Mass]   =  lump_mass_matrix(Consistent_Mass,n_dofs)

Lumped_Mass      =  zeros(n_dofs,1);

for i=1:n_dofs
    Lumped_Mass(i)  =  sum(Consistent_Mass(i,:)); 
end
Inv_Lumped_Mass  =  1./Lumped_Mass;

end