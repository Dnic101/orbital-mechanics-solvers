function [r_eci, v_eci] = sv_from_coe(coe, mu)
%SV_FROM_COE Convert classical orbital elements to ECI Cartesian state vector.
%   [r_eci, v_eci] = SV_FROM_COE(coe, mu)
%
%   Inputs:
%     coe - [h, e, raan, inc, argp, nu] where angles are in radians,
%           h is specific angular momentum [km^2/s], e is eccentricity [-].
%     mu  - Central body gravitational parameter [km^3/s^2].
%
%   Outputs:
%     r_eci - Position vector in ECI frame [km] (1x3 row vector)
%     v_eci - Velocity vector in ECI frame [km/s] (1x3 row vector)
%
%   Reference:
%     H. D. Curtis, Orbital Mechanics for Engineering Students, Algorithm 4.5
%     (Eqs. 4.45-4.49).
%
%   Author: Dominic J. D'Aquin

h    = coe(1);
e    = coe(2);
raan = coe(3);
inc  = coe(4);
argp = coe(5);
nu   = coe(6);

% Perifocal state vectors
p_factor = h^2 / mu;
r_pqw = (p_factor / (1 + e * cos(nu))) * [cos(nu); sin(nu); 0];
v_pqw = (mu / h) * [-sin(nu); e + cos(nu); 0];

% 3-1-3 Euler rotation from perifocal (PQW) to ECI
cO = cos(raan); sO = sin(raan);
ci = cos(inc);  si = sin(inc);
cw = cos(argp); sw = sin(argp);

Q_pqw_to_eci = [ ...
    cO*cw - sO*sw*ci,  -cO*sw - sO*cw*ci,  sO*si; ...
    sO*cw + cO*sw*ci,  -sO*sw + cO*cw*ci, -cO*si; ...
    sw*si,              cw*si,             ci];

r_eci = (Q_pqw_to_eci * r_pqw).';
v_eci = (Q_pqw_to_eci * v_pqw).';
end
