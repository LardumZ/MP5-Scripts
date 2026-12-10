clc; clear; close all;
% Estimate the motor torque constant from the startup travel.
% Set the data folder below, or leave it empty to open a folder picker.

dataFolder = 'C:\Users\Jon\Documents\Gemini\MP5-Project\Pendulum experiments\Voltage experiment';
fitEndSec = 0.10;          % Fit the first 100 ms of each recorded stroke.
R = 0.9;                   % Measured motor resistance, ohms.

P = 2.5e-3;               % Screw lead, m/rev.
m_b = 5.54;               % Block mass, kg.
validateattributes(fitEndSec, {'numeric'}, {'scalar','real','finite','positive'});

if strlength(dataFolder) == 0
    dataFolder = uigetdir(pwd, 'Select the folder with the five motor experiment logs');
    if isequal(dataFolder, 0), return; end
end
assert(isfolder(dataFolder), 'Data folder does not exist: %s', dataFolder);

voltages = [8, 12, 16, 20, 24];
experimentIDs = [3, 5, 2, 4, 1];
strokes = struct('run', {}, 'u', {}, 't', {}, 'x', {});
for i = 1:numel(voltages)
    voltageV = voltages(i);
    csvName = sprintf('Forsog_%d_%dv.csv', experimentIDs(i), voltageV);
    csvPath = fullfile(dataFolder, csvName);
    fileName = csvName;
    if isfile(csvPath)
        data = readtable(csvPath);
    else
        logs = dir(fullfile(dataFolder, sprintf('* %d %dv.txt', experimentIDs(i), voltageV)));
        assert(numel(logs) == 1, ...
            'Expected %s or one original %g V TXT log directly inside %s.', ...
            csvName, voltageV, dataFolder);
        fileName = logs.name;
        data = readMotorLog(fullfile(dataFolder, fileName), voltageV);
    end
    assert(~isempty(data), 'No motor samples found in %s.', fileName);
    for runID = unique(data.run, 'stable').'
        rows = data.run == runID;
        deviceTime = data.device_time_ms(rows);
        travel = data.travel_mm(rows);
        voltage = data.voltage_V(rows);
        % Collapse repeated samples while preserving the original time order.
        % Repeated timestamps with conflicting values still fail validation.
        [~, keep] = unique([deviceTime, travel, voltage], 'rows', 'stable');
        deviceTime = deviceTime(keep);
        travel = travel(keep);
        voltage = voltage(keep);
        assert(all(isfinite([deviceTime; travel; voltage])) && all(diff(deviceTime) > 0) ...
            && all(voltage == voltage(1)) && voltage(1) > 0, ...
            'Invalid timestamps, travel or voltage in %s, run %g.', fileName, runID);
        t = (deviceTime - deviceTime(1)) / 1000;
        x = (travel - travel(1)) / 1000;
        % The CSV voltage is a magnitude. Assume positive voltage drives
        % positive logged travel and infer the polarity of each stroke.
        polarity = sign(median(x(max(1, end-4):end)));
        assert(polarity ~= 0, 'No net travel in %s, run %g.', fileName, runID);
        strokes(end+1) = struct('run', runID, 'u', polarity*voltage(1), 't', t, 'x', x);
    end
end

% Remove each stroke's initial-velocity term v0*t by projection.
% The remaining displacement is linear in the single unknown k_b.
design = cell(numel(strokes),1);
travelResidual = cell(numel(strokes),1);
for i = 1:numel(strokes)
    s = strokes(i);
    keep = s.t <= fitEndSec;
    t = s.t(keep);
    x = s.x(keep);
    assert(numel(t) >= 4, 'Insufficient startup samples.');
    q = pi*s.u*t.^2/(P*R*m_b);
    design{i} = q - t*((t'*q)/(t'*t));
    travelResidual{i} = x - t*((t'*x)/(t'*t));
end
k_b = vertcat(design{:}) \ vertcat(travelResidual{:});
fprintf('k_b = %.6g N*m/A\n', k_b);

%% Compare fitted model with measured data

figure('Name', 'Model vs Measured Data', 'Color', 'w');
tiledlayout('flow');

for i = 1:numel(strokes)

    s = strokes(i);

    % Extract data within fitting interval
    keep = s.t <= fitEndSec;
    t = s.t(keep);
    x = s.x(keep);

    % Calculate model contribution from motor
    q = pi*s.u*t.^2/(P*R*m_b);

    % Recover initial velocity for each stroke
    v0 = (t'*(x - k_b*q))/(t'*t);

    % Calculate fitted displacement
    x_fit = v0*t + k_b*q;

    % Calculate root mean square error
    RMSE = sqrt(mean((x - x_fit).^2));

    % Plot measured and fitted displacement
    nexttile;
    hold on;
    grid on;
    box on;

    plot(t, x*1000, 'b.', 'MarkerSize', 10);
    plot(t, x_fit*1000, 'r-', 'LineWidth', 1.5);

    xlabel('Time [s]');
    ylabel('Displacement [mm]');

    title(sprintf('%g V | Run %d | RMSE = %.3f mm', ...
        s.u, s.run, RMSE*1000));

    legend('Measured data', 'Fitted model', ...
        'Location', 'best');

end

sgtitle(sprintf('Motor constant: k_b = %.6g Nm/A', k_b));

B = [0; 2*pi*k_b/(P*R*m_b); 0; 0];
disp('B =');
disp(B);

function data = readMotorLog(filePath, voltageV)
    lines = splitlines(string(fileread(filePath)));
    samples = zeros(numel(lines), 3);
    n = 0;
    runID = 0;
    for line = lines.'
        line = strtrim(line);
        if strlength(line) == 0, continue; end
        if ~contains(line, '->')
            assert(~isempty(regexpi(line, '\d\s*v\s*$', 'once')), ...
                'Unexpected header in %s: %s', filePath, line);
            runID = runID + 1;
            continue;
        end
        payload = extractAfter(line, '->');
        if contains(payload, ';')
            payload = replace(replace(payload, ',', '.'), ';', ',');
        end
        values = sscanf(char(payload), '%f,%f,%f,%f,%f');
        assert(runID > 0 && numel(values) == 5, 'Invalid sample in %s: %s', filePath, line);
        n = n + 1;
        samples(n,:) = [runID, values(1), values(4)];
    end
    samples = samples(1:n,:);
    data = array2table([samples, repmat(voltageV,n,1)], 'VariableNames', ...
        {'run','device_time_ms','travel_mm','voltage_V'});
end