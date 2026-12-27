function coe = coe_from_sv(r_vec, v_vec, mu)
%COE_FROM_SV Convert ECI Cartesian state vector to classical orbital elements.
%   coe = COE_FROM_SV(r_vec, v_vec, mu)
%
%   Inputs:
%     r_vec - Position vector in ECI frame [km] (1x3 or 3x1)
%     v_vec - Velocity vector in ECI frame [km/s] (1x3 or 3x1)
%     mu    - Central body gravitational parameter [km^3/s^2]
%
%   Output:
%     coe   - [h, e, raan, inc, argp, nu, a] where:
%               h    : specific angular momentum magnitude [km^2/s]
%               e    : eccentricity [-]
%               raan : right ascension of ascending node [rad]
%               inc  : inclination [rad]
%               argp : argument of perigee [rad]
%               nu   : true anomaly [rad]
%               a    : semi-major axis [km]
%
%   Reference:
%     H. D. Curtis, Orbital Mechanics for Engineering Students, Algorithm 4.1.
%
%   Author: Dominic J. D'Aquin

r = r_vec(:);
v = v_vec(:);
r_mag = norm(r);
v_mag = norm(v);
vr = dot(r, v) / r_mag;

h_vec = cross(r, v);
h = norm(h_vec);

inc = acos(max(-1, min(1, h_vec(3) / h)));

n_vec = cross([0; 0; 1], h_vec);
n_mag = norm(n_vec);

tol = 1e-10;
if n_mag > tol
    raan = mod(atan2(n_vec(2), n_vec(1)), 2*pi);
else
    raan = 0;
end

e_vec = ((v_mag^2 - mu / r_mag) * r - r_mag * vr * v) / mu;
e = norm(e_vec);

if n_mag > tol && e > tol
    argp = acos(max(-1, min(1, dot(n_vec, e_vec) / (n_mag * e))));
    if e_vec(3) < 0
        argp = 2*pi - argp;
    end
elseif e > tol
    argp = mod(atan2(e_vec(2), e_vec(1)), 2*pi);
else
    argp = 0;
end

if e > tol
    nu = acos(max(-1, min(1, dot(e_vec, r) / (e * r_mag))));
    if vr < 0
        nu = 2*pi - nu;
    end
elseif n_mag > tol
    cp = cross(n_vec, r);
    nu = acos(max(-1, min(1, dot(n_vec, r) / (n_mag * r_mag))));
    if cp(3) < 0
        nu = 2*pi - nu;
    end
else
    nu = mod(atan2(r(2), r(1)), 2*pi);
end

a = h^2 / (mu * (1 - e^2));
coe = [h, e, raan, inc, argp, nu, a];
end
