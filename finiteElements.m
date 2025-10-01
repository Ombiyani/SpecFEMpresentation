clear all; close all;

 

% Domain setup

L = pi;                % Domain size: -pi to pi

N = 200;               % Number of spatial points

x = linspace(-L, L, N+2)'; % Include boundary points

dx = x(2) - x(1);

dt = 0.4 * dx;         % Time step (CFL condition)

T = 5;                 % Final time

Tsteps = round(T/dt);

rho = 5;

 

% Initial conditions

u = zeros(N+2, 1);     % u^0

u_prev = u;            % u^{-1} = u^0 - dt * u_t^0 = 0 for zero initial vel.

 

% Laplacian with Dirichlet BCs

D2 = diag(ones(N,1)*-2) + diag(ones(N-1,1),1) + diag(ones(N-1,1),-1);

D2 = rho * D2 / dx^2;

 

% Force term (constant)

f = ones(N,1);         % Right-hand side: f = 1

 

% Plot setup

figure;

h = plot(x, u, 'LineWidth', 2);

axis([-L L -1 2]);

xlabel('x'); ylabel('u');

title('Wave Equation: u_{tt} + u_{xx} = 1');

grid on;

 

% Time stepping

for t = 1:Tsteps

    % Interior update using central difference in time and space

    u_interior = u(2:end-1);

    u_prev_interior = u_prev(2:end-1);

    u_next = 2*u_interior - u_prev_interior + dt^2 * (D2 * u_interior + f);

 

    % Update with boundary conditions

    u_new = zeros(N+2,1);

    u_new(2:end-1) = u_next;

 

    % Shift in time

    u_prev = u;

    u = u_new;

 

    % Update plot

    set(h, 'YData', u);

    drawnow;

end