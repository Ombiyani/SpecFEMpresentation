close all; clear;

% Parameters
rho = 1;
mu = 1;
L = 2*pi;       % Domain length
N = 30;       % Number of LGL points - 1 (i.e., N+1 nodes)


% Get LGL nodes and weights on [-1,1]
[x_ref, w, ~] = lglnodes(N);
x = (x_ref + 1) * (L / 2);       % Map to [-3, 3]
w = w * (L / 2);    

% Spectral first derivative matrix on [-1,1]
D = compute_LGL_Dmatrix(x_ref);
D2 = D^2 * (4 / L^2);        % Apply chain rule for second derivative

% Mass and stiffness matrices
M = diag(rho * w);           % Mass matrix (diagonal)
K = mu * D2;                 % Stiffness matrix from spectral method

% Forcing
f = @(x) ones(size(x));
F = f(x(:));                 % Right-hand side

% Time stepping setup
u_old = zeros(N+1, 1);
u =  zeros(N+1, 1); 
dt = 0.0001;
T_steps = 5000;
    
% Visualization
figure;
h = plot(x, u, 'LineWidth', 2);
ylim([-0.1, 0.1]);
xlabel('x'); ylabel('u(x,t)');
title('Spectral Wave Equation (LGL Nodes)');
drawnow;


A = M \ K;
eigs_A = eig(A);
max_eig = max(eigs_A);
dt_critical = 2 / sqrt(max_eig);
fprintf('Max eigenvalue = %.3e, Suggested dt < %.3e\n', max_eig, dt_critical);
% Time-stepping loop
for t = 1:T_steps
    % Update solution using central difference
    u_new = dt^2 * (M \ (F - K * u)) + 2 * u - u_old;

    % Enforce Dirichlet BCs: u = 0 at x = -L/2 and x = L/2
    u_new(1) = 0;
    u_new(end) = 0;

    % Update solution states
    u_old = u;
    u = u_new;

    % Plot update
    set(h, 'YData', u);
    drawnow;
end
