clc; clear; close all;
% Estimate the motor back-EMF / torque constant K_b from steady-state speeds
% across multiple applied motor voltages (8 V to 24 V).
%
% Uses only base MATLAB (no toolboxes required).

R = 0.9;                % Armature resistance, ohm
P = 2.5e-3;             % Lead screw pitch (lead), m/rev
Bx = 267.78;            % Translational viscous damping coefficient, N*s/m
mb = 5.54;              % Combined block + sled mass, kg
plateauFraction = 0.90; % Steady-state window threshold relative to peak speed

scriptDir = fileparts(mfilename('fullpath'));
dataFolder = scriptDir;
if ~isfile(fullfile(dataFolder, 'Forsog_1_24v.csv'))
    dataFolder = uigetdir(pwd, 'Select the folder with the five motor experiment CSV files');
    if isequal(dataFolder, 0), return; end
end
assert(isfolder(dataFolder), 'Data folder does not exist: %s', dataFolder);

voltages = [8, 12, 16, 20, 24];
experimentIDs = [3, 5, 2, 4, 1];
runs = struct('U', {}, 'runID', {}, 't', {}, 'x', {}, ...
              'tMid', {}, 'vInst', {}, 'iStart', {}, 'iEnd', {}, 'vss', {});

for i = 1:numel(voltages)
    voltageV = voltages(i);
    csvName = sprintf('Forsog_%d_%dv.csv', experimentIDs(i), voltageV);
    csvPath = fullfile(dataFolder, csvName);
    assert(isfile(csvPath), 'Missing expected CSV file: %s', csvPath);
    data = readtable(csvPath);
    assert(~isempty(data), 'No motor samples found in %s.', csvName);

    runIDs = unique(data.run, 'stable').';
    for runID = runIDs
        rows = data.run == runID;
        deviceTime = data.device_time_ms(rows);
        travel = data.travel_mm(rows);
        voltage = data.voltage_V(rows);

        % Collapse repeated samples while preserving the original time order.
        [~, keep] = unique([deviceTime, travel, voltage], 'rows', 'stable');
        deviceTime = deviceTime(keep);
        travel = travel(keep);
        voltage = voltage(keep);

        assert(all(isfinite([deviceTime; travel; voltage])) && all(diff(deviceTime) > 0) ...
            && all(voltage == voltage(1)) && voltage(1) > 0, ...
            'Invalid timestamps, travel or voltage in %s, run %g.', csvName, runID);

        t = (deviceTime - deviceTime(1)) / 1000; % s
        x = (travel - travel(1)) / 1000;         % m
        polarity = sign(median(x(max(1, end-4):end)));
        assert(polarity ~= 0, 'No net travel in %s, run %g.', csvName, runID);
        x = polarity * x;

        % Instantaneous interval velocities and robust peak speed (median of top 5).
        vInst = diff(x) ./ diff(t);
        tMid = 0.5 * (t(1:end-1) + t(2:end));
        vSorted = sort(vInst);
        topK = vSorted(max(1, end-4):end);
        vPeak = median(topK);

        % Longest contiguous interval where speed stays >= 90% of peak speed.
        mask = (vInst >= plateauFraction * vPeak).';
        [iStart, iEnd] = longestTrueRun(mask);
        assert(iEnd >= iStart + 2, ...
            'Steady-state plateau too short in %s, run %g.', csvName, runID);

        % Linear regression of position x(t) over the plateau gives v_ss.
        tSeg = t(iStart:iEnd+1);
        xSeg = x(iStart:iEnd+1);
        pRun = polyfit(tSeg, xSeg, 1);
        vss = pRun(1);

        runs(end+1) = struct('U', voltage(1), 'runID', runID, 't', t, 'x', x, ...
            'tMid', tMid, 'vInst', vInst, 'iStart', iStart, 'iEnd', iEnd, 'vss', vss); %#ok<AGROW>
    end
end

% Linear fit of steady-state speed v_ss(U) = S*U + b across all runs.
Uall = [runs.U].';
Vall = [runs.vss].';
pFit = polyfit(Uall, Vall, 1);
S = pFit(1);         % m/(s*V)
intercept = pFit(2); % m/s
Vhat = polyval(pFit, Uall);
res = Vall - Vhat;
R2 = 1 - sum(res.^2) / sum((Vall - mean(Vall)).^2);
rmseV = sqrt(mean(res.^2));

% Solve Chapter 3 steady-state equation: S*alpha^2 - alpha + S*R*Bx = 0,
% where alpha = 2*pi*K_b / P. Take the back-EMF-dominated root (+ sqrt).
disc = 1 - 4 * (S^2) * R * Bx;
assert(disc >= 0, 'No real solution for K_b with Bx = %g and S = %g.', Bx, S);
alpha = (1 + sqrt(disc)) / (2 * S);
Kb = alpha * P / (2 * pi);
Kb_emf = (1 / S) * P / (2 * pi); % Pure back-EMF approximation (Bx = 0)

% Total effective translational damping (viscous + back-EMF).
Btot = Bx + (4 * pi^2 * Kb^2) / (P^2 * R);

% Fit one shared startup time constant tau across each run's startup + plateau
% (1:iEnd+1, excluding end-of-stroke braking):
%   x(t) = v_ss * (t + tau * (exp(-t/tau) - 1))
[tau, sseMin] = fminbnd(@(tauVal) startupLoss(tauVal, runs), 1e-3, 0.5, ...
    optimset('TolX', 1e-7));
nStartup = sum(arrayfun(@(r) r.iEnd + 1, runs));
posRMSE = sqrt(sseMin / nStartup);

% Effective translational mass and reflected rotor/screw inertia.
m_eff = tau * Btot;
Jm = (m_eff - mb) * (P / (2 * pi))^2;

% Chapter 3 state-space entries including reflected rotor/screw inertia.
A22 = -Btot / m_eff;
B2 = (2 * pi * Kb) / (m_eff * P * R);
B = [0; B2; 0; 0];

fprintf('--- Steady-State & Startup Inertia Identification (%d runs) ---\n', numel(runs));
for v = voltages
    idx = Uall == v;
    fprintf('  %2d V: v_ss = %6.2f +/- %4.2f mm/s (n = %d)\n', ...
        v, 1000*mean(Vall(idx)), 1000*std(Vall(idx)), nnz(idx));
end
fprintf('Linear fit: v_ss = %.4f * U %+.3f mm/s (R^2 = %.4f, RMSE = %.2f mm/s)\n', ...
    1000*S, 1000*intercept, R2, 1000*rmseV);
fprintf('Estimated K_b (with Bx = %.2f, R = %.2f) = %.5f V*s/rad (N*m/A)\n', Bx, R, Kb);
fprintf('Pure back-EMF limit (Bx = 0)             = %.5f V*s/rad (N*m/A)\n', Kb_emf);
fprintf('Startup transient: tau = %.2f ms (position RMSE = %.2f mm, n = %d samples)\n', ...
    1000*tau, 1000*posRMSE, nStartup);
fprintf('Effective mass m_eff = %.1f kg (implies effective J_m = %.4e kg*m^2)\n', m_eff, Jm);
fprintf('Note: effective J_m also absorbs unmodelled lead-screw efficiency and supply limits.\n');
fprintf('Chapter 3 parameters: A22 = %.4f s^-1, B2 = %.4f m/(s^2*V)\n', A22, B2);
disp('B =');
disp(B);

% Plot 1: Steady-state speed vs. applied voltage.
figure('Name', 'Steady-State Velocity vs. Voltage');
hold on; grid on;
plot(Uall, 1000*Vall, 'o', 'MarkerSize', 7, 'LineWidth', 1.5, 'DisplayName', 'Measured run v_{ss}');
uGrid = linspace(min(Uall)-1, max(Uall)+1, 100);
plot(uGrid, 1000*polyval(pFit, uGrid), '-', 'LineWidth', 1.6, ...
    'DisplayName', sprintf('Linear fit (R^2 = %.4f, K_b = %.4f V\\cdot s/rad)', R2, Kb));
xlabel('Applied motor voltage U (V)');
ylabel('Steady-state block speed v_{ss} (mm/s)');
title('Steady-State Block Speed vs. Applied Voltage');
legend('Location', 'northwest');

% Plot 2: Velocity profiles and selected steady-state plateau windows.
figure('Name', 'Velocity Profiles and Steady-State Windows');
tl = tiledlayout('flow');
title(tl, 'Instantaneous Block Velocity and Steady-State Plateau Windows');
xlabel(tl, 'Time since stroke start (s)');
ylabel(tl, 'Block speed (mm/s)');
for v = voltages
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
    idx = find(Uall == v).';
    cols = lines(numel(idx));
    for k = 1:numel(idx)
        r = runs(idx(k));
        plot(ax, r.tMid, 1000*r.vInst, '-', 'Color', cols(k,:), 'LineWidth', 1.0);
        w = r.iStart:r.iEnd;
        plot(ax, r.tMid(w), 1000*r.vInst(w), 'o', 'Color', cols(k,:), 'MarkerSize', 3.5);
    end
    title(ax, sprintf('%d V (mean v_{ss} = %.1f mm/s)', v, 1000*mean(Vall(idx))));
end

% Plot 3: Startup + plateau position fits for effective mass / time constant.
figure('Name', 'Startup Displacement Fits');
tlPos = tiledlayout('flow');
title(tlPos, sprintf('Startup + Plateau Displacement Fits (\\tau = %.1f ms, RMSE = %.2f mm)', ...
    1000*tau, 1000*posRMSE));
xlabel(tlPos, 'Time since stroke start (s)');
ylabel(tlPos, 'Block displacement (mm)');
for v = voltages
    ax = nexttile(tlPos); hold(ax, 'on'); grid(ax, 'on');
    idx = find(Uall == v).';
    cols = lines(numel(idx));
    for k = 1:numel(idx)
        r = runs(idx(k));
        w = 1:(r.iEnd + 1);
        tSeg = r.t(w);
        xMeas = r.x(w);
        xFit = r.vss * (tSeg + tau * (exp(-tSeg / tau) - 1));
        hMeas = plot(ax, tSeg, 1000*xMeas, '.', 'Color', cols(k,:), 'MarkerSize', 8);
        hFit = plot(ax, tSeg, 1000*xFit, '-', 'Color', cols(k,:), 'LineWidth', 1.3);
    end
    if v == voltages(1)
        legend(ax, [hMeas, hFit], {'Measured', 'Fitted'}, 'Location', 'northwest');
    end
    title(ax, sprintf('%d V', v));
end

function sse = startupLoss(tauVal, runs)
    sse = 0;
    for k = 1:numel(runs)
        r = runs(k);
        w = 1:(r.iEnd + 1);
        tSeg = r.t(w);
        xSeg = r.x(w);
        xHat = r.vss * (tSeg + tauVal * (exp(-tSeg / tauVal) - 1));
        sse = sse + sum((xSeg - xHat).^2);
    end
end

function [bestStart, bestEnd] = longestTrueRun(mask)
    padded = [false, logical(mask(:)).', false];
    d = diff(padded);
    starts = find(d == 1);
    ends = find(d == -1) - 1;
    if isempty(starts)
        bestStart = 1;
        bestEnd = 0;
        return;
    end
    [~, idx] = max(ends - starts);
    bestStart = starts(idx);
    bestEnd = ends(idx);
end
