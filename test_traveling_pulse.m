function test_traveling_pulse()
%TEST_TRAVELING_PULSE Check the continuous solution without video rendering.
p = traveling_pulse_parameters();
assert(isequal([p.L p.T p.mu p.x0],[1 1 1 0.25]));
x = linspace(0,1,4001);
r = (x-p.x0)/p.width;
inside = abs(r) < 1;
f = zeros(size(x));
f(inside) = p.amplitude*exp(-r(inside).^2./(1-r(inside).^2));
g = zeros(size(x));
g(inside) = 2/p.width*r(inside).*f(inside)./(1-r(inside).^2).^2;
[u,state,ut] = traveling_pulse(x,0);
assert(state.speed == 1 && state.center == 0.25 && state.direction == 1);
assert(norm(u-f,inf) < 1e-13 && norm(ut-g,inf) < 1e-12);
h = 1e-5;
assert(norm((traveling_pulse(x,h)-traveling_pulse(x,-h))/(2*h)-g,inf) < 2e-6);

for t = linspace(0,8,481)
    [u,~,ut] = traveling_pulse([0;1],t);
    assert(norm(u,inf) < 1e-13 && norm(ut,inf) < 1e-12);
end
for j = 0:7
    t = 0.75+j;
    wall = mod(j+1,2);
    incoming = (-1)^j;
    [u,at] = traveling_pulse(x,t);
    [before,pre] = traveling_pulse(x,t-0.2);
    [after,post] = traveling_pulse(x,t+0.2);
    assert(at.center == wall && at.direction == 0 && at.reflecting);
    assert(pre.direction == incoming && post.direction == -incoming);
    assert(~pre.reflecting && ~post.reflecting);
    assert(abs(pre.center-wall+0.2*incoming) < 1e-13);
    assert(abs(post.center-wall+0.2*incoming) < 1e-13);
    assert(norm(u,inf) < 1e-13 && norm(before+after,inf) < 1e-13);
    assert(abs(max(incoming*before)-p.amplitude) < 1e-13);
    [~,overlap] = traveling_pulse(x,t-0.06);
    assert(overlap.reflecting);
end
for t = [0.15 1.05 2.05 6.05 7.05]
    [u,a] = traveling_pulse(x,t);
    [w,b] = traveling_pulse(x,t+0.25);
    assert(~a.reflecting && ~b.reflecting && a.direction == b.direction);
    [~,i] = max(abs(u));
    [~,j] = max(abs(w));
    assert(abs((x(j)-x(i))/0.25-a.direction) < 1e-12);
end

% Independent continuous sine series via quadrature of the initial bump.
% Integrate the initial velocity coefficient by parts using g=-v*f'.
t = [0 0.31 0.69 0.75 0.8 1.72 4.2 7.83 8];
k = (1:1024)'*pi;
c = 2*trapz(x,f.*sin(k*x),2);
d = 2*trapz(x,f.*cos(k*x),2);
reference = (cos(t'*k').*c'+sin(t'*k').*d')*sin(k*x);
exact = zeros(size(reference));
for i = 1:numel(t)
    exact(i,:) = traveling_pulse(x,t(i));
end
modal_error = max(abs(exact-reference),[],'all');
assert(modal_error < 2e-9);

% Refining the sampled display grid should reduce interpolation error.
% Compare against the modal reference, not another image evaluation.
errors = zeros(1,4);
for j = 1:numel(errors)
    x_sample = linspace(0,1,100*2^(j-1)+1);
    for i = 1:numel(t)
        sampled = interp1(x_sample,traveling_pulse(x_sample,t(i)),x);
        errors(j) = max(errors(j),max(abs(sampled-reference(i,:))));
    end
end
assert(all(errors(1:end-1)./errors(2:end) > 3.5) && errors(end) < 8e-5);
fprintf('Traveling pulse checks passed. Modal error %.3g m; spatial errors %.3g, %.3g, %.3g, %.3g m.\n', ...
    modal_error,errors);
end
