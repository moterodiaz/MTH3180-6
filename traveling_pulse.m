function [u, state, ut] = traveling_pulse(x, t, p)
%TRAVELING_PULSE Exact fixed-end wave on a rope, with x in m and t in s.
%   [U,STATE,UT] = TRAVELING_PULSE(X,T,P) evaluates the displacement and
%   optionally its time derivative at the positions X and scalar time T.
%   Omitting P uses L=T=mu=1 in SI units. Use TRAVELING_PULSE_PARAMETERS
%   to obtain a parameter struct. STATE describes the predicted center,
%   which is not the displacement peak during a reflection.
if nargin < 3
    p = traveling_pulse_parameters();
end
v = sqrt(p.T/p.mu);
s = p.x0 + v*t;
phase = mod(s,2*p.L);

% Each periodic bump is the sum of images spaced by 2L. The nearest
% image suffices because the bump is zero outside its support. Subtract
% the counter-propagating image to make the field odd at both walls.
[right, dright] = periodic_bump(x-phase,p);
[left, dleft] = periodic_bump(x+phase,p);
u = right-left;
if nargout > 1
    state.speed = v;
    state.center = min(phase,2*p.L-phase);
    state.direction = 1-2*(phase > p.L);
    if phase == 0 || phase == p.L
        state.direction = 0;
    end
    state.reflecting = min(state.center,p.L-state.center) < p.width;
end
if nargout > 2
    ut = -v*(dright+dleft);
end
end

function [b, db] = periodic_bump(z, p)
r = (mod(z+p.L,2*p.L)-p.L)/p.width;
inside = abs(r) < 1;
q = 1-r(inside).^2;
b = zeros(size(z));
b(inside) = p.amplitude*exp(1-1./q);
db = zeros(size(z));
db(inside) = b(inside).*(-2/p.width).*r(inside)./q.^2;
end
