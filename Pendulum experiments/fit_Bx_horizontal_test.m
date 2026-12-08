%% Estimate Bx from the horizontal rail travel-time experiment
% Assumptions: fixed horizontal rail, hanging loads, ideal pulley,
% and motor/lead screw mechanically disconnected.
% The transient model assumes release from rest and constant sliding
% resistance Fc in the direction opposite to motion.
clear; clc; close all
%% Inputs
mb = 5.540;       % Combined block + slider mass in kg, excluding hanging load
L = 0.3855;       % Measured travel distance [m]
g = 9.81;         % Gravitational acceleration [m/s^2]

mass_g = [1456.6; 1823.3; 2152.3; 2499.1; 2765.5];
times_s = [
    16.643  16.194  16.237
    10.571  10.442  10.486
     7.796   7.637   7.813
     6.443   6.398   6.439
     5.414   5.313   5.292
];

hangingMass = mass_g/1000;
force = g*hangingMass;

%% Preliminary fit: force = Fc + Bx * average speed
meanTime = mean(times_s, 2);
averageSpeed = L./meanTime;
apparentBx = force./averageSpeed;

coefficients = polyfit(averageSpeed, force, 1);
Bx_steady = coefficients(1);
Fc_steady = coefficients(2);
forceFit = polyval(coefficients, averageSpeed);
R2_steady = 1 - sum((force-forceFit).^2)/sum((force-mean(force)).^2);

results = table(hangingMass, meanTime, averageSpeed, apparentBx, ...
    'VariableNames', {'Mass_kg', 'MeanTime_s', 'AverageSpeed_m_s', 'ApparentBx_Ns_m'});
disp(results)
fprintf('Steady-speed estimate: Bx = %.2f N*s/m, Fc = %.2f N, R^2 = %.4f\n', ...
    Bx_steady, Fc_steady, R2_steady);

%% Transient fit: (mb + hangingMass)*xddot = force - Bx*xdot - Fc
% Fit all 15 times in seconds. The prediction is the time to reach L.
validateattributes(mb, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
effectiveMass = mb + hangingMass;
minForce = min(force);

% Parameter transformations enforce Bx > 0 and 0 < Fc < min(force).
initialFraction = min(max(Fc_steady/minForce, 0.01), 0.99);
initialParameters = [log(max(Bx_steady, 1)), log(initialFraction/(1-initialFraction))];
options = optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-10);

[parameters, ~, exitFlag] = fminsearch(@(p) travelTimeLoss( ...
    p, effectiveMass, force, L, minForce, times_s), initialParameters, options);
if exitFlag ~= 1
    warning('The transient fit did not converge. Treat its results as provisional.');
end

[~, predictedTimes, Bx_transient, Fc_transient] = travelTimeLoss( ...
    parameters, effectiveMass, force, L, minForce, times_s);
residuals_s = times_s - repmat(predictedTimes, 1, size(times_s, 2));
RMSE_transient = sqrt(mean(residuals_s.^2, 'all'));

results.PredictedTime_s = predictedTimes;
disp(results)
fprintf('Transient estimate: Bx = %.2f N*s/m, Fc = %.2f N\n', ...
    Bx_transient, Fc_transient);
fprintf('Travel-time RMSE over all 15 runs: %.3f s\n', RMSE_transient);

%% Pure-viscous transient comparison (Fc = 0)
[pvParam, ~, pvFlag] = fminsearch(@(p) travelTimeLoss( ...
    p, effectiveMass, force, L, minForce, times_s), log(max(Bx_steady, 1)), options);
if pvFlag ~= 1
    warning('The pure-viscous fit did not converge. Treat its results as provisional.');
end
[~, pvPredictedTimes, Bx_viscous] = travelTimeLoss( ...
    pvParam, effectiveMass, force, L, minForce, times_s);
RMSE_viscous = sqrt(mean((repmat(pvPredictedTimes, 1, size(times_s, 2)) - times_s).^2, 'all'));
fprintf('Pure-viscous fit (Fc = 0): Bx = %.2f N*s/m, RMSE = %.2f s\n', ...
    Bx_viscous, RMSE_viscous);

%% Percentage contribution of each resistance term (transient fit)
F_viscous = Bx_transient .* averageSpeed;
F_constant = Fc_transient * ones(size(averageSpeed));
F_total = F_viscous + F_constant;

pct_viscous = 100 * F_viscous ./ F_total;
pct_constant = 100 * F_constant ./ F_total;

resistanceBreakdown = table(hangingMass, averageSpeed, ...
    F_viscous, F_constant, pct_viscous, pct_constant, ...
    'VariableNames', {'HangingMass_kg', 'AverageSpeed_m_s', ...
    'ViscousForce_N', 'ConstantForce_N', 'Viscous_pct', 'Constant_pct'});

disp(resistanceBreakdown)

v_equal = Fc_transient / Bx_transient;
fprintf('Both terms contribute 50%% at v = %.4f m/s.\n', v_equal);

%% Plot two-panel travel-time fit and residuals, and export vector PDF
loadGrid = linspace(1.38, 2.85, 250).';
tGridTransient = predictTravelTimes(mb + loadGrid, g*loadGrid, L, Bx_transient, Fc_transient);
tGridViscous = predictTravelTimes(mb + loadGrid, g*loadGrid, L, Bx_viscous, 0);

jitter = [-0.012, 0, 0.012];
loadMeasured = repmat(hangingMass, 1, size(times_s, 2)) + repmat(jitter, numel(hangingMass), 1);

fig = figure('Name', 'Horizontal-rail travel-time fit and residuals', ...
    'Color', 'w', 'Position', [100, 100, 1120, 420]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Travel-time fit
ax1 = nexttile(tl);
hold(ax1, 'on');
plot(ax1, loadMeasured(:), times_s(:), 'o', ...
    'MarkerSize', 5.5, 'MarkerFaceColor', [0.129, 0.102, 0.322], ...
    'MarkerEdgeColor', 'w', 'LineWidth', 0.6, ...
    'DisplayName', 'Measured runs (n = 15)');
plot(ax1, loadGrid, tGridTransient, '-', ...
    'Color', [0.106, 0.310, 0.612], 'LineWidth', 1.8, ...
    'DisplayName', sprintf('Transient fit: B_x = %.1f N\\cdots/m, F_c = %.2f N', Bx_transient, Fc_transient));
plot(ax1, loadGrid, tGridViscous, '--', ...
    'Color', [0.788, 0.357, 0.169], 'LineWidth', 1.5, ...
    'DisplayName', sprintf('Pure viscous (F_c = 0): B_x = %.1f N\\cdots/m', Bx_viscous));
grid(ax1, 'on');
xlim(ax1, [1.35, 2.90]);
ylim(ax1, [4, 18.5]);
xlabel(ax1, 'Suspended test load m_t [kg]');
ylabel(ax1, 'Travel time t [s]');
title(ax1, '(a) Horizontal-rail travel-time fit');
legend(ax1, 'Location', 'northeast');
hold(ax1, 'off');

% Panel (b): Transient-fit residuals
ax2 = nexttile(tl);
hold(ax2, 'on');
fill(ax2, [1.35, 2.90, 2.90, 1.35], ...
    [-RMSE_transient, -RMSE_transient, RMSE_transient, RMSE_transient], ...
    [0.129, 0.373, 0.706], 'FaceAlpha', 0.14, 'EdgeColor', 'none', ...
    'DisplayName', sprintf('\\pmRMSE (\\pm%.3f s)', RMSE_transient));
yline(ax2, 0, '--', 'Color', [0.43, 0.46, 0.51], 'LineWidth', 1.1, ...
    'HandleVisibility', 'off');
plot(ax2, loadMeasured(:), residuals_s(:), 'o', ...
    'MarkerSize', 5.5, 'MarkerFaceColor', [0.129, 0.102, 0.322], ...
    'MarkerEdgeColor', 'w', 'LineWidth', 0.6, ...
    'DisplayName', 'Residuals (n = 15)');
grid(ax2, 'on');
xlim(ax2, [1.35, 2.90]);
ylim(ax2, [-0.35, 0.35]);
xlabel(ax2, 'Suspended test load m_t [kg]');
ylabel(ax2, 'Residual t_{meas} - t_{pred} [s]');
title(ax2, '(b) Transient-fit residuals');
legend(ax2, 'Location', 'northeast');
hold(ax2, 'off');

scriptDir = fileparts(mfilename('fullpath'));
outPdfPath = fullfile(scriptDir, 'translational_damping_fit.pdf');
exportgraphics(fig, outPdfPath, 'ContentType', 'vector');
fprintf('Exported figure to %s\n', outPdfPath);

%% Local functions
function predictedTimes = predictTravelTimes(effectiveMass, force, L, Bx, Fc)
    predictedTimes = NaN(size(force));
    for i = 1:numel(force)
        tau = effectiveMass(i)/Bx;
        steadySpeed = (force(i)-Fc)/Bx;
        if ~isfinite(steadySpeed) || steadySpeed <= 0
            return
        end
        % Closed-form distance from rest. expm1 evaluates exp(z)-1.
        distanceError = @(t) steadySpeed*(t + tau*expm1(-t/tau)) - L;
        upperTime = 2*(L/steadySpeed + tau);
        if ~isfinite(upperTime)
            return
        end
        predictedTimes(i) = fzero(distanceError, [0, upperTime]);
    end
end

function [loss, predictedTimes, Bx, Fc] = travelTimeLoss( ...
        parameters, effectiveMass, force, L, minForce, measuredTimes)
    Bx = exp(parameters(1));
    if numel(parameters) >= 2
        Fc = minForce/(1 + exp(-parameters(2)));
    else
        Fc = 0;
    end
    if ~isfinite(Bx) || Bx <= 0 || Fc >= minForce
        loss = Inf;
        predictedTimes = NaN(size(force));
        return
    end

    predictedTimes = predictTravelTimes(effectiveMass, force, L, Bx, Fc);
    if any(~isfinite(predictedTimes))
        loss = Inf;
        return
    end
    residuals = repmat(predictedTimes, 1, size(measuredTimes, 2)) - measuredTimes;
    loss = sum(residuals(:).^2);
end
