function cases = string_modes(h)
%STRING_MODES  Simulate the n=3 discrete vibrating string at each natural mode.
%   cases = string_modes(h) computes three cases (j = 1,2,3 modes), each a
%   struct with fields:
%     t, V       - time vector and state matrix (V rows = [U; dUdt])
%     p          - string parameters struct (n, M, Tf, L, c, dx, Uf_func, dUfdt_func)
%     mode       - mode index j (1..3)
%     omega      - resonant frequency (rad/s) from the generalized eigenvalue problem
%     A          - forcing amplitude and mode-shape scale (max |q| = 0.02 m)
%     q          - normalized mode shape vector (max |q| = 0.02 m)
%
%   Initial conditions: zero displacement and zero velocity (rest).
%   Right end driven by uf(t) = A*cos(omega*t) so that the forcing resonates
%   with the selected mode.
%
%   Analytic resonant frequencies for n=3, Tf=1, M=1, L=1, dx=1/4:
%     omega_j = sqrt(48)*sin(j*pi/8),  j = 1,2,3
%   giving omega = [2.6513, 4.89898, 6.40083] rad/s, which match the eigenvalues
%   of the generalized problem to ~1e-6.

if nargin == 0
    h = 1/600;
end

p = struct('n',3,'M',1,'Tf',1,'L',1,'c',0.004);
p.dx = p.L/(p.n+1);

[M_mat,K_mat] = construct_2nd_order_matrices(p);

% Generalized eigenvalue problem: K q = lambda M q.
[q_mat,lambda_mat] = eig(K_mat,M_mat);
lambda_mat = diag(lambda_mat);

[lambda_sorted,sort_idx] = sort(lambda_mat);
cases = struct([]);
for j = 1:3
    lam_j = lambda_sorted(j);
    omega = sqrt(lam_j);
    q_raw = q_mat(:,sort_idx(j));
    % Fix eig's arbitrary length and sign for reproducible forcing amplitudes.
    q_raw = q_raw / norm(q_raw);
    if q_raw(1) < 0
        q_raw = -q_raw;
    end
    % Normalize so that max |q| = 0.02 m (mode-shape amplitude)
    A = 0.02 / max(abs(q_raw));
    q = A * q_raw;
    % Forcing that resonates with this mode
    p_j = p;
    p_j.Uf_func = @(t) A*cos(omega*t);
    p_j.dUfdt_func = @(t) -A*omega*sin(omega*t);
    p_j.q = q;
    % Zero initial conditions (rest)
    V0 = zeros(2*p.n,1);
    [t,V] = rk4_fixed(@(t,y) string_rate_func01(t,y,p_j),[0 8],V0,h);
    cases(j) = struct('t',t,'V',V,'p',p_j,'mode',j,'omega',omega,'A',A,'q',q);
end
end
