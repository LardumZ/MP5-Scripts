clc; clear; close all;
% Model: m_eff*xddot = k_F*u - (B_x + R*k_F^2)*xdot (MATLAB R2019b+).
% Estimate k_F from steady speed: 0 = k_F*u - (B_x+R*k_F^2)*v.
% Constant voltage is assumed throughout each fitting window. Time zero is
% the first recorded sample, which need not be the voltage application time.
% B_x is mechanical damping measured with the motor disconnected.
% Add electrical damping assuming equal torque/back-EMF constants in SI.
% Coulomb/static friction, driver voltage drops and delays are not modelled.
% k_b=k_F*P*R/(2*pi) assumes direct drive, ideal screw, k_t=k_e,
% negligible inductance and I=(u-k_e*omega)/R. u is motor terminal voltage.
% Raw-log timing, calibration and damping uncertainty must be checked; no
% confidence interval is inferred here. Small residuals alone do not validate the physics.
% Set the data folder below, or leave it empty to open a folder picker.

dataFolder = 'C:\Users\Jon\Documents\Gemini\MP5-Project\Pendulum experiments\Voltage experiment';
steadyWindowSec = [0.30 0.40]; % Inspect each run: exclude startup and braking.
R = 0.9;                   % Measured motor resistance, ohms.

P = 2.5e-3;               % Screw lead, m/rev.
m_b = 5.54;               % Block mass, kg.
B_x = 267.78;             % Mechanical damping measured without motor, N*s/m.
m_eff = [];               % Enter effective mass [kg] when known.
% Direct drive: m_eff = m_b + J_rot*(2*pi/P)^2; J_rot in kg*m^2.
% J_rot includes rotor, screw and coupling inertia referred to the screw.
gainBranch = 'lower';     % 'lower' or 'upper': steady speed permits TWO roots.
if isempty(m_eff)
    m_eff = m_b;
    warning('MotorFit:AssumedMass', ...
        'm_eff unknown: assuming m_eff=m_b=%g kg. B and tau are provisional.',m_b);
end
validateattributes(m_eff,{'numeric'},{'scalar','real','finite','positive'});
assert(m_eff>=m_b,'Effective mass must include the translating block mass.');
validateattributes(steadyWindowSec, {'numeric'}, {'vector','numel',2,'real','finite','nonnegative','increasing'});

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


%% Estimate force gain from the zero-acceleration limit of the damped model.
% This does not claim that a first-order damped model fits the startup.
% Fit a line x = c_i + v_i*t per run within the selected plateau, then
% fit v_i=c*u_i, then solve c=k_F/(B_x+R*k_F^2). Equal sample counts and time
% grids give equal velocity-estimate precision; each run has equal weight.
validateattributes(B_x,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(m_b,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(P,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(R,{'numeric'},{'scalar','real','finite','positive'});
n = numel(strokes);
assert(n > 0,'No strokes imported.');
speed = zeros(n,1); speedFirstHalf = speed; speedSecondHalf = speed;
steadyTimes = cell(n,1); steadyTravel = steadyTimes;
midpoint = mean(steadyWindowSec);
for i = 1:n
    s = strokes(i);
    keep = s.t >= steadyWindowSec(1)-1e-10 & s.t <= steadyWindowSec(2)+1e-10;
    t = s.t(keep); x = s.x(keep);
    assert(numel(t)>=6 && t(end)-t(1)>=0.8*diff(steadyWindowSec), ...
        'Insufficient plateau data for %g V, run %g. Adjust steadyWindowSec.',s.u,s.run);
    beta = [ones(size(t)), t-mean(t)]\x;
    speed(i) = beta(2);
    early = t <= midpoint; late = t > midpoint;
    assert(sum(early)>=2 && sum(late)>=2,'Need samples in both halves of plateau.');
    a = [ones(sum(early),1),t(early)-mean(t(early))]\x(early);
    b = [ones(sum(late),1),t(late)-mean(t(late))]\x(late);
    speedFirstHalf(i) = a(2); speedSecondHalf(i) = b(2);
    steadyTimes{i} = t; steadyTravel{i} = x;
end
u = [strokes.u].';
c = (u'*speed)/(u'*u);
assert(c>0,'Expected positive speed/voltage ratio. Check polarity.');
[gainLower,gainUpper] = gainFromSpeed(c,B_x,R);
assert(isfinite(gainLower), ...
    'No real motor gain matches the measured speed with the given B_x and R.');
gainBranch = validatestring(gainBranch,{'lower','upper'});
kFPerRun = NaN(n,1);
for i=1:n
    [low,high] = gainFromSpeed(speed(i)/u(i),B_x,R);
    if strcmp(gainBranch,'lower'), kFPerRun(i)=low; else, kFPerRun(i)=high; end
end
if strcmp(gainBranch,'lower'), k_F=gainLower; else, k_F=gainUpper; end
B_electrical = R*k_F^2;
B_total = B_x+B_electrical;
k_b = k_F*P*R/(2*pi);
B = [0; k_F/m_eff; 0; 0];
A22 = -B_total/m_eff;
tau = m_eff/B_total;
halfSpeedChange = abs(speedSecondHalf-speedFirstHalf)./max(abs(speed),1e-9);
if any(halfSpeedChange>0.1) || any(speed.*u<=0)
    warning('MotorFit:Plateau', ...
        'Some runs change speed by >10%% between window halves or have unexpected polarity. Inspect the window.');
end
predictedSpeed = k_F*u/B_total;
residuals = cell(n,1); predictedTravel = residuals;
rmse = zeros(n,1);
for i = 1:n
    t = steadyTimes{i}; x = steadyTravel{i};
    % Independent position intercepts; shared motor gain determines slopes.
    predictedTravel{i} = mean(x)+predictedSpeed(i)*(t-mean(t));
    residuals{i} = x-predictedTravel{i};
    rmse(i) = sqrt(mean(residuals{i}.^2));
end
fitSummary = table(u,[strokes.run].',speed,kFPerRun,100*halfSpeedChange,1000*rmse, ...
    'VariableNames',{'Voltage_V','Run','Speed_m_s','GainPerRun_N_V','HalfSpeedChange_percent','RMSE_mm'});
disp(fitSummary);
fprintf('\nSteady-speed window: %.3f to %.3f s\n',steadyWindowSec);
fprintf('k_F = %.8g N/V\nB_x = %.8g N*s/m (fixed)\n',k_F,B_x);
fprintf('Electrical damping = %.8g; total damping = %.8g N*s/m\n',B_electrical,B_total);
fprintf('m_eff = %.8g kg; A(2,2) = %.8g 1/s\n',m_eff,A22);
fprintf('Steady-speed gain roots: lower=%.8g, upper=%.8g N/V; selected %s.\n', ...
    gainLower,gainUpper,gainBranch);
fprintf('Equivalent k_b = %.8g N*m/A\n',k_b);
fprintf('Implied tau = %.6g s; startup agreement has NOT been established.\n',tau);
disp('B (voltage input, translational approximation) ='); disp(B);
fprintf(['Steady speed alone cannot distinguish the two gain roots; use independent motor information.\n' ...
    'B_x is fixed mechanical damping; electrical damping has been added once.\n' ...
    'The steady-speed gain does not depend on m_eff; B and tau do.\n' ...
    'Coulomb friction, voltage scaling and damping uncertainty can bias this estimate.\n' ...
    'Small residuals are in-sample agreement, not independent validation.\n' ...
    'Repeat with nearby plateau windows to check robustness.\n']);
figure('Name','Measured displacement and steady-speed fit','Color','w');
travelLayout = tiledlayout(2,3,'TileSpacing','compact');
title(travelLayout,sprintf('Steady-speed fit only: k_F=%.4g N/V, B_x=%.4g N s/m',k_F,B_x));
figure('Name','Steady-speed displacement residuals','Color','w');
errorLayout = tiledlayout(2,3,'TileSpacing','compact');
title(errorLayout,'Measured minus shared-gain steady-speed fit (selected window only)');
for j = 1:numel(voltages)
    ax = nexttile(travelLayout); hold(ax,'on'); grid(ax,'on');
    er = nexttile(errorLayout); hold(er,'on'); grid(er,'on');
    indices = find(abs(u)==voltages(j)); colors = lines(numel(indices));
    for r = 1:numel(indices)
        i = indices(r); s = strokes(i);
        % Include startup context without extrapolating the fitted line there.
        context = s.t <= steadyWindowSec(2)+0.1;
        plot(ax,1000*s.t(context),1000*s.x(context),'.','Color',colors(r,:), ...
            'DisplayName',sprintf('Run %g measured',s.run));
        plot(ax,1000*steadyTimes{i},1000*predictedTravel{i},'-','LineWidth',1.8, ...
            'Color',colors(r,:),'DisplayName',sprintf('Run %g plateau fit',s.run));
        plot(er,1000*steadyTimes{i},1000*residuals{i},'.-','Color',colors(r,:), ...
            'DisplayName',sprintf('Run %g: RMSE %.3g mm',s.run,1000*rmse(i)));
    end
    xline(ax,1000*steadyWindowSec(1),'k:','HandleVisibility','off');
    xline(ax,1000*steadyWindowSec(2),'k:','HandleVisibility','off');
    yline(er,0,'k:','HandleVisibility','off');
    title(ax,sprintf('%g V',voltages(j))); title(er,sprintf('%g V',voltages(j)));
    xlabel(ax,'Time from first sample (ms)'); ylabel(ax,'Displacement (mm)');
    xlabel(er,'Time from first sample (ms)'); ylabel(er,'Residual (mm)');
    legend(ax,'show','Location','best'); legend(er,'show','Location','best');
end

function [low,high] = gainFromSpeed(c,Bx,R)
    low=NaN; high=NaN;
    discriminant=1-4*R*Bx*c^2;
    if c<=0 || discriminant<0, return; end
    % Stable quadratic roots of R*c*kF^2-kF+Bx*c=0.
    low=2*Bx*c/(1+sqrt(discriminant));
    high=(1+sqrt(discriminant))/(2*R*c);
end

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




