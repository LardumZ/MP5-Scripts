%% Estimate Bx from the horizontal rail travel-time experiment
% Assumptions: fixed horizontal rail, hanging loads, ideal pulley,
% and motor/lead screw mechanically disconnected.
% The transient model assumes release from rest and constant sliding
% resistance Fc in the direction opposite to motion.
clear; clc; close all
%% Inputs
mb = 5.540;       % Enter combined block + slider mass in kg, excluding hanging load
L = 0.3855;    % Measured travel distance [m]
g = 9.81;      % Gravitational acceleration [m/s^2]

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

figure('Name', 'Horizontal rail damping fit')
plot(averageSpeed, force, 'o', 'DisplayName', 'Mean of three runs')
hold on
speedLine = linspace(0, max(averageSpeed), 100);
plot(speedLine, polyval(coefficients, speedLine), '-', 'DisplayName', 'Linear fit')
xlabel('Average speed [m/s]')
ylabel('Hanging weight force [N]')
grid on
legend('Location', 'best')
hold off

%% Transient fit: (mb + hangingMass)*xddot = force - Bx*xdot - Fc
% Fit all 15 times in seconds. The prediction is the time to reach L.
if isempty(mb)
    fprintf('Enter mb in kg at the top to run the fit including startup acceleration.\n');
else
    validateattributes(mb, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    effectiveMass = mb + hangingMass;
    minForce = min(force);

    % These parameter transformations enforce Bx > 0 and 0 < Fc < min(force).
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
    results.PredictedTime_s = predictedTimes;
    disp(results)
    fprintf('Transient estimate: Bx = %.2f N*s/m, Fc = %.2f N\n', ...
        Bx_transient, Fc_transient);
    fprintf('Travel-time RMSE over all 15 runs: %.3f s\n', ...
        sqrt(mean((repmat(predictedTimes, 1, size(times_s, 2))-times_s).^2, 'all')));
end

function [loss, predictedTimes, Bx, Fc] = travelTimeLoss( ...
        parameters, effectiveMass, force, L, minForce, measuredTimes)
    Bx = exp(parameters(1));
    Fc = minForce/(1 + exp(-parameters(2)));
    if ~isfinite(Bx) || Bx <= 0 || Fc >= minForce
        loss = Inf;
        predictedTimes = NaN(size(force));
        return
    end

    predictedTimes = zeros(size(force));
    for i = 1:numel(force)
        tau = effectiveMass(i)/Bx;
        steadySpeed = (force(i)-Fc)/Bx;
        % Closed-form distance from rest. expm1 evaluates exp(z)-1.
        distanceError = @(t) steadySpeed*(t + tau*expm1(-t/tau)) - L;
        upperTime = 2*(L/steadySpeed + tau);
        if ~isfinite(upperTime)
            loss = Inf;
            predictedTimes = NaN(size(force));
            return
        end
        predictedTimes(i) = fzero(distanceError, [0, upperTime]);
    end
    residuals = repmat(predictedTimes, 1, size(measuredTimes, 2)) - measuredTimes;
    loss = sum(residuals(:).^2);
end

%% Percentage contribution of each resistance term

F_viscous = Bx_steady .* averageSpeed;          % Bx*v [N]
F_constant = Fc_steady * ones(size(averageSpeed));
F_total = F_viscous + F_constant;               % Total fitted resistance [N]

pct_viscous = 100 * F_viscous ./ F_total;
pct_constant = 100 * F_constant ./ F_total;

resistanceBreakdown = table(hangingMass, averageSpeed, ...
    F_viscous, F_constant, pct_viscous, pct_constant, ...
    'VariableNames', {'HangingMass_kg', 'AverageSpeed_m_s', ...
    'ViscousForce_N', 'ConstantForce_N', 'Viscous_pct', 'Constant_pct'});

disp(resistanceBreakdown)

v_equal = Fc_steady / Bx_steady;
fprintf('Both terms contribute 50%% at v = %.4f m/s.\n', v_equal);
%% Plot the friction functions

v_plot = linspace(0, max(averageSpeed), 300);  % Speed [m/s]

F_constant_plot = Fc_steady * ones(size(v_plot));
F_viscous_plot  = Bx_steady .* v_plot;
F_total_plot    = F_constant_plot + F_viscous_plot;

v_equal = Fc_steady / Bx_steady;

figure('Name', 'Translational friction functions')
hold on
plot(v_plot, F_constant_plot, '--', 'LineWidth', 2, ...
    'DisplayName', 'Constant friction: F_c')
plot(v_plot, F_viscous_plot, '-.', 'LineWidth', 2, ...
    'DisplayName', 'Viscous friction: B_x v')
plot(v_plot, F_total_plot, '-', 'LineWidth', 2, ...
    'DisplayName', 'Total fitted resistance')
plot(averageSpeed, 9.81 * hangingMass, 'ko', ...
    'DisplayName', 'Experimental points')

% Mark where constant and viscous friction are equal
plot(v_equal, Fc_steady, 'kx', 'MarkerSize', 10, 'LineWidth', 2, ...
    'DisplayName', sprintf('Equal contributions at %.4f m/s', v_equal))

xlabel('Slider speed [m/s]')
ylabel('Force magnitude [N]')
title('Translational friction on the horizontal rail')
legend('Location', 'best')
grid on
ylim([0, 1.05 * max([F_total_plot(:); 9.81 * hangingMass(:)])])
hold off