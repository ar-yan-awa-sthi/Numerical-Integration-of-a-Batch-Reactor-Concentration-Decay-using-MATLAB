%% Batch Reactor: First-Order Reaction Decay A -> products
% dC/dt = -k*C
% Compares Euler's method and ode45 against the analytical solution.

clear; clc; close all;

%% --- Parameters ---
C0 = 2;         % initial concentration [mol/L]
k  = 0.35;      % rate constant [1/min]
tspan = [0, 15];% time span [min]

%% --- Analytical solution ---
t_exact = linspace(tspan(1), tspan(2), 200);
C_exact = C0*exp(-k*t_exact);

%% --- Euler's method ---
dt = 0.5;                          % step size [min]
t_euler = tspan(1):dt:tspan(2);
C_euler = zeros(size(t_euler));
C_euler(1) = C0;

for i = 1:length(t_euler)-1
    C_euler(i+1) = C_euler(i) + dt*(-k*C_euler(i));
end

%% --- ode45 (built-in) ---
odefun = @(t, C) -k*C;
[t_ode45, C_ode45] = ode45(odefun, tspan, C0);

%% --- Plot comparison ---
figure;
plot(t_exact, C_exact, 'k-', 'LineWidth', 1.5); hold on;
plot(t_euler, C_euler, 'ro--', 'LineWidth', 1.2, 'MarkerSize', 4);
plot(t_ode45, C_ode45, 'b*-', 'LineWidth', 1);
xlabel('Time (min)'); ylabel('Concentration C (mol/L)');
legend('Analytical', sprintf('Euler (dt=%.1f)', dt), 'ode45', 'Location', 'northeast');
title('Batch Reactor Concentration Decay: Method Comparison');
grid on;

%% --- Error comparison at final time ---
C_exact_final = C0*exp(-k*tspan(2));
C_euler_final = C_euler(end);
C_ode45_final = C_ode45(end);

fprintf('Analytical C at t=%.1f: %.5f mol/L\n', tspan(2), C_exact_final);
fprintf('Euler      C at t=%.1f: %.5f mol/L  (error: %.2e)\n', tspan(2), C_euler_final, abs(C_euler_final-C_exact_final));
fprintf('ode45      C at t=%.1f: %.5f mol/L  (error: %.2e)\n', tspan(2), C_ode45_final, abs(C_ode45_final-C_exact_final));