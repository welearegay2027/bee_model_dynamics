clear; clc; close all;

%% ---------- Parameters ----------
% order: piS, theta, omega, pi_i, muS, muI, muR, mud, delta, beta
p0 = [10; 1500; 0.001; 0.1; 0.04; 0.06; 0.04; 0.02; 0.05; 0.3];
ind_beta = 10;

%% ---------- Initial conditions and steady state ----------
x_init = [29700; 300; 0];        % [H_S; H_I; H_R]
[~, X] = ode45(@(t,x) honeybee_rhs(t,x,p0), [0 5000], x_init);

opts_fs = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12);
[x_eq, ~, flag0] = fsolve(@(x) honeybee_rhs(0,x,p0), X(end,:)', opts_fs);
if flag0 <= 0
    error('Baseline equilibrium did not converge.');
end

fprintf('Baseline equilibrium (beta = %.3f):\n', p0(ind_beta));
fprintf('  HS = %.4f, HI = %.4f, HR = %.4f\n', x_eq);
fprintf('  Residual norm: %.3e\n', norm(honeybee_rhs(0,x_eq,p0)));

%% ---------- Sweep beta, tracking the equilibrium ----------
beta_vals = linspace(0.01, 0.6, 400);
nB = numel(beta_vals);
Xeq  = nan(3, nB);
detJ = nan(1, nB);

x_guess = x_eq;
for k = 1:nB
    p = p0;
    p(ind_beta) = beta_vals(k);
    [xs, ~, flag] = fsolve(@(x) honeybee_rhs(0,x,p), x_guess, opts_fs);
    if flag > 0 && all(xs >= -1e-8)
        Xeq(:,k) = xs;
        x_guess = xs;                              % warm start for next beta
        detJ(k) = det(numjac(@(x) honeybee_rhs(0,x,p), xs));
    end
end

%% ---------- Detect folds (sign changes of det J) ----------
valid = find(~isnan(detJ));
flip_idx = [];
if numel(valid) > 1
    sgn = sign(detJ(valid));
    flip_idx = valid(find(diff(sgn) ~= 0));
end

%% ---------- Plot H_I against beta ----------
Blue = [0.20 0.50 0.80];

fig = figure('Color','w');
plot(beta_vals, Xeq(2,:), 'Color', Blue, 'LineWidth', 1.5); hold on;
for k = flip_idx
    plot(beta_vals(k), Xeq(2,k), 'o', 'MarkerFaceColor', Blue, 'MarkerEdgeColor', Blue);
    text(beta_vals(k), Xeq(2,k), '  fold', 'FontSize', 9);
end

% Label the DFE (H_I = 0) and the EEP (endemic branch, H_I > 0)
[~, kmax] = max(Xeq(2,:));
text(beta_vals(1), 0, '  DFE', 'FontSize', 11, 'VerticalAlignment', 'bottom');
text(beta_vals(kmax), Xeq(2,kmax), 'EEP  ', 'FontSize', 11, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

xlabel('\beta (effective transmission rate)');
ylabel('H_I (infected hive bees)');
title('Honeybee model: equilibrium branch in \beta');
grid on;

fprintf('\nEquilibria found: %d of %d beta values\n', sum(~isnan(Xeq(1,:))), nB);
fprintf('Fold points detected: %d\n', numel(flip_idx));

%% ---------- Save ----------
print(fig, '-dpng', '-r300', 'Fig2.png');
print(fig, '-depsc', '-painters', 'Fig2.eps');
print(fig, '-dtiff', '-r300', 'Fig2.tif');

%% ================= Local functions =================
function f = honeybee_rhs(~, x, p)
% Right-hand side of the honeybee model
piS   = p(1);  theta = p(2);  omega = p(3);  piI = p(4);
muS   = p(5);  muI   = p(6);  muR   = p(7);  mud = p(8);
delta = p(9);  beta  = p(10);

HS = x(1);  HI = x(2);  HR = x(3);
N   = HS + HI + HR;
lam = beta * HI / N;

f = [ piS + theta + omega*HR - (lam + muS)*HS;
      piI + lam*HS - (muI + mud + delta)*HI;
      delta*HI - (omega + muR)*HR ];
end

function J = numjac(f, x)
% Forward-difference Jacobian
n = numel(x);
h = 1e-7;
f0 = f(x);
J = zeros(n);
for j = 1:n
    xp = x;
    xp(j) = xp(j) + h;
    J(:,j) = (f(xp) - f0) / h;
end
end