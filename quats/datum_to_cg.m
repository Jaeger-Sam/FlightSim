% datum_to_cg.fcn translates the body fixed force coefficients and moments
% evaluated to body fixed moments at the CG. This is effectivly a cross
% product with nondimsional length.
%
% C_lmn_cg = datum_to_cg(C_XYZ,C_lmn_d,aircraft)
%
% INPUTS: 
%   C_XYZ: vector of body fixed force coefficients [C_X,C_Y,C_Z]
%   C_lmn_d: vector of body fixed moment coefficients at a datum
%   aircraft: data structure
%
% OUTPUTS:
%   C_lmn: moment coefficients evaluated at the CG
%
% Sam Jaeger
% jaege246@umn.edu
% 12/22/2025

function C_lmn_cg = datum_to_cg(C_XYZ,C_lmn_d,aircraft)
    C_lmn_cg(1,1) = C_lmn_d(1) + aircraft.mass.zcg/aircraft.geom.b_w*C_XYZ(2)...
        - aircraft.mass.ycg/aircraft.geom.b_w*C_XYZ(3);

    C_lmn_cg(2,1) = C_lmn_d(2) + aircraft.mass.xcg/aircraft.geom.c_b_w*C_XYZ(3)...
        - aircraft.mass.zcg/aircraft.geom.c_b_w*C_XYZ(1);

    C_lmn_cg(3,1) = C_lmn_d(3) + aircraft.mass.ycg/aircraft.geom.b_w*C_XYZ(1)...
        - aircraft.mass.xcg/aircraft.geom.b_w*C_XYZ(2);

   % C_lmn_cg(1,1) = C_lmn_d(1) - aircraft.mass.zcg/aircraft.geom.b_w*C_XYZ(2)...
   %      + aircraft.mass.ycg/aircraft.geom.c_b_w*C_XYZ(3);
   % 
   %  C_lmn_cg(2,1) = C_lmn_d(2) - aircraft.mass.xcg/aircraft.geom.c_b_w*C_XYZ(3)...
   %      + aircraft.mass.zcg/aircraft.geom.c_b_w*C_XYZ(1);
   % 
   %  C_lmn_cg(3,1) = C_lmn_d(3) - aircraft.mass.ycg/aircraft.geom.c_b_w*C_XYZ(1)...
   %      + aircraft.mass.xcg/aircraft.geom.b_w*C_XYZ(2);
end