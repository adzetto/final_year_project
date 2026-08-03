%--------------------------------------------------------------------------
% This function reads initial conditions for velocity
%--------------------------------------------------------------------------
function GEOM = initialvelocity(GEOM,fid)

GEOM.velocity  =  zeros(GEOM.ndime,GEOM.npoin);

format = ['%d ' repmat('%g ',1,GEOM.ndime)];
info = (fscanf(fid,format,[1+GEOM.ndime,GEOM.npoin]))';
GEOM.velocity = info(:,2:end)';     

if isempty(GEOM.velocity)
   GEOM.velocity  =  zeros(GEOM.ndime,GEOM.npoin);
end
