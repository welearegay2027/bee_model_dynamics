clear; clc; close all;

% Baseline parameter values (from the table)
beta  = 0.3;
mu_I  = 0.06;
mu_d  = 0.02;
delta = 0.05;

R0 = @(b, mI, md, d) b ./ (mI + md + d);
R0_base = R0(beta, mu_I, mu_d, delta);
fprintf('Baseline R0 = %.4f\n', R0_base);

% Normalized forward sensitivity indices S_p = (dR0/dp) * (p / R0), at baseline
denom = mu_I + mu_d + delta;
S_beta  = 1;
S_muI   = -mu_I  / denom;
S_mud   = -mu_d  / denom;
S_delta = -delta / denom;

fprintf('S_beta  = %+.4f\n', S_beta);
fprintf('S_muI   = %+.4f\n', S_muI);
fprintf('S_mud   = %+.4f\n', S_mud);
fprintf('S_delta = %+.4f\n', S_delta);

% Colors
Red  = [0.85 0.10 0.10];   % transmission (beta)
Blue = [0.20 0.50 0.80];   % other parameters

% Bar chart of sensitivity indices
fig = figure('Color','w','Position',[100 100 700 450]);
vals = [S_beta, S_muI, S_mud, S_delta];
hb = bar(vals, 'FaceColor', 'flat');
hb.CData = repmat(Blue, numel(vals), 1);
hb.CData(1,:) = Red;

set(gca, 'XTick', 1:4, 'TickLabelInterpreter', 'tex', ...
    'XTickLabel', {'\beta','\mu_I','\mu_d','\delta'}, 'FontSize', 11);
ylabel('Sensitivity index');
title('Normalized forward sensitivity indices of $\mathcal{R}_0$', 'Interpreter', 'latex');
yline(0, 'k-');
grid on;

for k = 1:numel(vals)
    text(k, vals(k) + sign(vals(k))*0.04, sprintf('%.4f', vals(k)), ...
        'HorizontalAlignment', 'center');
end

% Save
print(fig, '-dpng', '-r300', 'Sensitivity.png');
print(fig, '-depsc', '-painters', 'Sensitivity.eps');
print(fig, '-dtiff', '-r300', 'Sensitivity.tif');