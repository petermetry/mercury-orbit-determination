function d = orbit_rates(y, c)
%ORBIT_RATES  Time derivative of the state and, if present, of its transition matrix.
%
% y = [x; y; vx; vy; GM; Cs], optionally followed by the 36 entries of the
% state transition matrix. Forces: point-mass gravity of Mercury and solar
% radiation pressure along the fixed direction Sun to Mercury.

r  = y(1:2);   v = y(3:4);   GM = y(5);   Cs = y(6);
r2 = r' * r;   r3 = r2 * sqrt(r2);

q    = r - c.sun;                                % Sun to spacecraft
push = c.srp * c.AU^2 / (q' * q);                % pressure acceleration without (1 + Cs)
if c.eclipse && behind_planet(r, c.sun, c.R)
    push = 0;
end

d = zeros(size(y));
d(1:2) = v;
d(3:4) = -GM * r / r3 + push * (1 + Cs) * c.s;   % GM and Cs are constant

if numel(y) > 6
    A = zeros(6);
    A(1:2, 3:4) = eye(2);
    A(3:4, 1:2) = GM/r3 * (3*(r*r')/r2 - eye(2)) - 2*push*(1 + Cs)/(q'*q) * (c.s*q');
    A(3:4, 5)   = -r / r3;
    A(3:4, 6)   = push * c.s;
    d(7:42) = reshape(A * reshape(y(7:42), 6, 6), 36, 1);
end
end
