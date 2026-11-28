function test_string()
for n = [1 2 3 7 20]
    p = struct('n',n,'M',1.3,'Tf',2,'L',0.9,'c',0.007);
    p.dx = p.L/(n+1);
    p.Uf_func = @(t) 0.002*sin(3*t)+0.001*t^2;
    p.dUfdt_func = @(t) 0.006*cos(3*t)+0.002*t;
    U = (1:n)'*0.001;
    W = -(1:n)'*0.002;
    t = 0.37;
    actual = string_rate_func01(t,[U;W],p);
    expected = zeros(n,1);
    for i = 1:n
        left = 0; right = p.Uf_func(t);
        vl = 0; vr = p.dUfdt_func(t);
        if i > 1
            left = U(i-1); vl = W(i-1);
        end
        if i < n
            right = U(i+1); vr = W(i+1);
        end
        expected(i) = (p.Tf*(left-2*U(i)+right)+p.c*(vl-2*W(i)+vr))/(p.dx*p.M/n);
    end
    assert(norm(actual-[W;expected],inf) < 1e-10);
    [M_mat,K_mat] = construct_2nd_order_matrices(p);
    Q = -laplacian(n);
    assert(norm(Q*U-diff([0;U;0],2),inf) < 1e-12);
    forcing = zeros(n,1);
    forcing(end) = (p.Tf*p.Uf_func(t)+p.c*p.dUfdt_func(t))/p.dx;
    matrix_accel = M_mat \ (forcing-K_mat*U-(p.c/p.dx)*laplacian(n)*W);
    assert(norm(matrix_accel-expected,inf) < 1e-10);
    [ts,Vs] = string_simulation_template01(p,U,W,[0 0.5],1/2000);
    assert(all(isfinite(Vs),'all') && ts(end) == 0.5);
end
fprintf('Boundary equations and arbitrary forcing: passed (n=1,2,3,7,20)\n');

p = struct('n',3,'M',1,'Tf',1,'L',1,'c',0);
p.Uf_func = @(t) 0*t;
p.dUfdt_func = @(t) 0*t;
errors = zeros(1,3);
for j = 1:3
    h = 0.04/2^(j-1);
    shape = sin((1:3)'*3*pi/4);
    omega = 2*sqrt(12)*sin(3*pi/8);
    [t,V] = string_simulation_template01(p,shape,zeros(3,1),[0 4],h);
    exact = cos(omega*t)*shape';
    errors(j) = max(abs(V(:,1:3)-exact),[],'all');
end
assert(all(errors(1:2)./errors(2:3) > 12));
fprintf('RK4 undamped analytical mode errors: %.3g, %.3g, %.3g\n',errors);

a = string_modes(1/600);
b = string_modes(1/1200);
for k = 1:numel(a)
    s = a(k);
    assert(all(s.V(1,:) == 0),'Each mode must start at rest.');
    assert(s.p.c > 0 && numel(a) == 3 && s.p.n == 3);
    assert(abs(max(abs(s.q))-0.02) < 1e-12);
    analytic_omega = 2*sqrt(s.p.Tf/(s.p.dx*(s.p.M/s.p.n))) * ...
        sin(s.mode*pi/(2*(s.p.n+1)));
    assert(abs(s.omega-analytic_omega) < 1e-6);
    % Independent closed-form solution of the damped, forced modal equations.
    basis = sqrt(2/(s.p.n+1))*sin((1:s.p.n)'*(1:s.p.n)*pi/(s.p.n+1));
    frequencies = 2*sqrt(s.p.Tf/(s.p.dx*(s.p.M/s.p.n))) * ...
        sin((1:s.p.n)*pi/(2*(s.p.n+1)));
    gamma = (s.p.c/s.p.Tf)*frequencies.^2;
    alpha = gamma/2;
    wd = sqrt(frequencies.^2-alpha.^2);
    force = (s.p.Tf+1i*s.omega*s.p.c)*s.A/(s.p.dx*(s.p.M/s.p.n))*basis(end,:);
    response = force./(frequencies.^2-s.omega^2+1i*gamma*s.omega);
    z0 = -real(response);
    dz0 = -real(1i*s.omega*response);
    exact_modal = real(exp(1i*s.omega*s.t)*response) + ...
        exp(-s.t*alpha).*(cos(s.t*wd).*z0 + sin(s.t*wd).*((dz0+alpha.*z0)./wd));
    exact = exact_modal*basis';
    err = max(abs(s.V(:,1:s.p.n)-exact),[],'all');
    fine = b(k).V(1:2:end,:);
    change = max(abs(s.V(:,1:s.p.n)-fine(:,1:s.p.n)),[],'all');
    modal_u = s.V(:,1:s.p.n)*basis;
    modal_v = s.V(:,s.p.n+1:end)*basis;
    modal_energy = modal_v.^2+modal_u.^2.*frequencies.^2;
    late_energy = sum(modal_energy(s.t >= 6,:),1);
    dominance = late_energy(s.mode)/sum(late_energy);
    final_u = s.V(end,1:s.p.n)';
    % Shape correlation is the sign-independent cosine of the two vectors.
    correlation = abs(final_u'*s.q)/(norm(final_u)*norm(s.q));
    peak = max(abs(s.V(:,1:s.p.n)),[],'all');
    assert(err < 1e-8 && change < 1e-8);
    assert(dominance > 0.9 && correlation > 0.95);
    assert(peak < 0.17*s.p.L && peak > s.A);
    fprintf('mode=%d: omega=%.6f, exact error=%.3g m, half-step change=%.3g m, dominance=%.4f, shape correlation=%.4f\n', ...
        s.mode,s.omega,err,change,dominance,correlation);
end
fprintf('All tests passed.\n');
end
