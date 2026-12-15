%% Honeybee SIRS-type model: hive bees (H_S, H_I, H_R)
%  Numerical simulation with ode45 (all curves on one plot)
clear; clc; close all;

%% ---------- Parameters (from the table) ----------
p.piS   = 10;       % Immigration of susceptible bees   [bees/day]
p.piI   = 0.1;      % Immigration of infected bees      [bees/day]
p.theta = 1500;     % Recruitment rate (susceptible)    [bees/day]
p.omega = 0.001;    % Waning immunity rate              [1/day]
p.muS   = 0.04;     % Natural death, susceptible        [1/day]
p.muI   = 0.06;     % Natural death, infected           [1/day]
p.muR   = 0.04;     % Natural death, recovered          [1/day]
p.mud   = 0.02;     % Disease-induced death             [1/day]
p.delta = 0.05;     % Recovery rate                     [1/day]
p.beta  = 0.3;      % Effective transmission rate       [1/day]

%% ---------- Initial conditions ----------
HS0 = 29700;   % Susceptible hive bees
HI0 = 300;     % Infected hive bees
HR0 = 0;       % Recovered hive bees
y0  = [HS0; HI0; HR0];

%% ---------- Time span ----------
tspan = [0 200];   % days

%% ---------- Solve with ode45 ----------
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'NonNegative', 1:3);
[t, y] = ode45(@(t, y) honeybee_rhs(t, y, p), tspan, y0, opts);

HS = y(:,1);
HI = y(:,2);
HR = y(:,3);
N  = HS + HI + HR;

%% ---------- Plot all curves on one axes ----------
figure('Color', 'w', 'Position', [100 100 900 550]);
plot(t, HS, 'b', 'LineWidth', 1.8, 'DisplayName', 'H_S(t) susceptible');
hold on
plot(t, HI, 'r', 'LineWidth', 1.8, 'DisplayName', 'H_I(t) infected');
plot(t, HR, 'g', 'LineWidth', 1.8, 'DisplayName', 'H_R(t) recovered');
%plot(t, N,  'k', 'LineWidth', 1.8, 'DisplayName', 'N(t) total');
hold off

xlabel('Time (days)');
ylabel('Number of hive bees');
title('Honeybee SIRS-type model: ode45 simulation');
legend('Location', 'best');
grid on;

%% ---------- Summary ----------
fprintf('Final state at t = %g days:\n', t(end));
fprintf('  H_S = %.2f\n  H_I = %.2f\n  H_R = %.2f\n  N   = %.2f\n', ...
    HS(end), HI(end), HR(end), N(end));

%% =====================================================================
%  Local function: right-hand side of the system
%  =====================================================================
function dydt = honeybee_rhs(~, y, p)
HS = y(1);
HI = y(2);
HR = y(3);

N      = HS + HI + HR;          % Total population
lambda = p.beta * HI / N;       % Force of infection (assumed form)

dHS = p.piS + p.theta + p.omega*HR - (lambda + p.muS)*HS;
dHI = p.piI + lambda*HS - (p.muI + p.mud + p.delta)*HI;
dHR = p.delta*HI - (p.omega + p.muR)*HR;

dydt = [dHS; dHI; dHR];
end