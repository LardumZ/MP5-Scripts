% Fit the continuous-time A matrix from fixed-position pendulum ringdown tests.
% Rebuilt from the ground up using base MATLAB only (no toolboxes required).
%
% Physical model (small-angle linearization around local equilibrium at each x):
%   I(x) = I_min + m_b * (x - x_pivot)^2
%   theta_eq(x) = theta_off(session) + atan2(m_b * (x - x0), Y)
%   K_theta(x)  = g * sqrt((m_b * (x - x0))^2 + Y^2)
%   d(x)        = B_theta / (2 * I(x))
%   w(x)        = sqrt(K_theta(x) / I(x) - d(x)^2)
%
% State order: x_state = [x; x_dot; theta; theta_dot], linearized at (x = x0, theta = 0).

if ~exist('cfgOverride', 'var')
    clc;
    close all;
end
clearvars -except cfgOverride;

%% Configuration
cfg = struct();

% System constants (SI units)
cfg.positionSign = +1;        % Motor on the left, positive filename x points right
cfg.g            = 9.81;      % Gravitational acceleration [m/s^2]
cfg.mb           = 5.54;      % Combined block + sled mass [kg]
cfg.kb           = 0.0569537; % Motor back-EMF / torque constant [V*s/rad]
cfg.R            = 0.9;       % Motor armature resistance [Ohm]
cfg.P            = 0.0025;    % Lead screw pitch [m/rev]
cfg.m_eff        = 1868.93;   % Effective translational mass [kg]
cfg.Bx           = 267.78;    % Translational viscous damping [N*s/m]

% Model options
cfg.xPivot                 = NaN;     % NaN = estimate pivot x [m]; numeric scalar = fix xPivot [m]
cfg.estimateRefAngleOffset = true;    % Estimate sensor-zero offset of reference session via atan curvature
cfg.sessionMode            = 'auto';  % 'auto' | 'folder' | 'single'
cfg.useMeasuredPosition    = true;    % Prefer column 5 encoder x [mm] when present and finite
cfg.maxMeasuredPosDiffM    = 0.005;   % Sanity limit [m] before trusting column 5 over filename x
cfg.concatenatedRunMode    = 'last';  % 'last' | 'all' for files with timestamp resets (diff(t) <= 0)

% Automatic release & fit-window options
cfg.startMode              = 'first_peak'; % 'first_peak' | 'release_delay' | 'fixed'
cfg.postPeakSkipSeconds    = 0.0;          % Extra skip after first turnaround peak ('first_peak' mode)
cfg.postReleaseDelaySeconds = 1.0;         % Delay after detected release ('release_delay' mode)
cfg.fitStartSeconds        = 1.0;          % Fixed start time from recording start ('fixed' mode)
cfg.fitDurationSeconds     = 2.5;          % Window length after tStart [s]; Inf to fit until end of file
cfg.minFitSamples          = 15;           % Minimum samples required inside the fit window

% Estimation, validation & plotting
cfg.weightMode             = 'uniform'; % 'uniform' | 'position' (equal weight per position)
cfg.robustHuberDeg         = Inf;       % Finite Huber threshold [deg] enables IRLS; Inf = ordinary LS
cfg.runCrossValidation     = true;      % Enable out-of-sample cross-validation suite
cfg.cvMode                 = 'both';    % 'position' | 'trial' | 'both' | 'none'
cfg.makePlots              = true;      % Generate diagnostic figures
cfg.folder                 = '';        % Empty = auto-detect script directory or prompt via uigetdir

% Apply optional caller overrides (useful for scripted verification)
if exist('cfgOverride', 'var') && isstruct(cfgOverride)
    overrideFields = fieldnames(cfgOverride);
    for k = 1:numel(overrideFields)
        cfg.(overrideFields{k}) = cfgOverride.(overrideFields{k});
    end
end

%% Locate dataset folder and run pipeline
folder = cfg.folder;
if isempty(folder)
    scriptDir = fileparts(mfilename('fullpath'));
    if ~isempty(scriptDir) && hasValidRingdownPositions(scriptDir)
        folder = scriptDir;
    else
        startDir = pwd;
        if ~isempty(scriptDir) && isfolder(scriptDir)
            startDir = scriptDir;
        end
        folder = uigetdir(startDir, 'Select the extracted pendulum release folder');
        if isequal(folder, 0)
            return;
        end
    end
end
assert(isfolder(folder), 'Selected folder does not exist: %s', folder);
cfg.folder = folder;

[A, fit] = fitReleaseFolder(folder, cfg);

%% ==================== Local Functions ====================

function [ok, trial, xNomMM] = parseReleaseFilename(fname)
    % Pattern 1 (wet convention): Forsøg_<trial>.<pos>mm.csv (dot or comma decimal)
    tok = regexpi(fname, '^.+?_(\d+)\.([+-]?\d+(?:[.,]\d+)?)mm\.csv$', 'tokens', 'once');
    if ~isempty(tok)
        trial = str2double(tok{1});
        xNomMM = str2double(strrep(tok{2}, ',', '.'));
        ok = isfinite(trial) && isfinite(xNomMM);
        return;
    end
    % Pattern 2 (reversed dry convention): Forsøg_<pos>[mm]_<trial>.csv
    tok = regexpi(fname, '^.+?_([+-]?\d+(?:[.,]\d+)?)(?:mm)?_(\d+)\.csv$', 'tokens', 'once');
    if ~isempty(tok)
        xNomMM = str2double(strrep(tok{1}, ',', '.'));
        trial = str2double(tok{2});
        ok = isfinite(trial) && isfinite(xNomMM);
        return;
    end
    ok = false;
    trial = NaN;
    xNomMM = NaN;
end

function tf = hasValidRingdownPositions(folder)
    files = dir(fullfile(folder, '**', '*.csv'));
    xVals = [];
    for k = 1:numel(files)
        [ok, ~, xNomMM] = parseReleaseFilename(files(k).name);
        if ok
            xVals(end+1) = xNomMM; %#ok<AGROW>
        end
    end
    tf = numel(unique(xVals)) >= 2;
end

function [A, fit] = fitReleaseFolder(folder, cfg)
    [runs, sessions] = loadReleaseFolder(folder, cfg);
    runs = detectReleaseAndWindows(runs, cfg);
    perPos = fitPerPositionDiagnostics(runs, sessions, cfg);
    model = fitJointPhysicalModel(runs, sessions, perPos, cfg);

    cv = runCrossValidationSuite(runs, sessions, model, cfg);

    % Assemble continuous-time A matrix linearized at x = x0, theta = 0
    I0 = model.Imin + cfg.mb * (model.x0 - model.xPivot)^2;
    a41 = cfg.g * cfg.mb / I0;
    a43 = -cfg.g * model.Y / I0;
    a44 = -model.Btheta / I0;
    a22 = -(cfg.Bx + 4 * pi^2 * cfg.kb^2 / (cfg.P^2 * cfg.R)) / cfg.m_eff;
    A = [0 1 0 0; 0 a22 0 0; 0 0 0 1; a41 0 a43 a44];

    assert(a41 > 0, 'Expected positive A(4,1) for right-positive x and clockwise-positive theta.');

    % Propagate parameter covariance to I0, a41, a43, a44 via delta method
    [Io_ci95, a41_ci95, a43_ci95, a44_ci95] = propagateLinearizedCI(model, cfg);

    % Populate fit struct
    fit = struct();
    fit.Io                = I0;
    fit.Io_ci95           = Io_ci95;
    fit.Imin              = model.Imin;
    fit.Imin_ci95         = model.Imin_ci95;
    fit.xPivot            = model.xPivot;
    fit.xPivot_ci95       = model.xPivot_ci95;
    fit.xPivotEstimated   = model.xPivotEstimated;
    fit.Btheta            = model.Btheta;
    fit.Btheta_ci95       = model.Btheta_ci95;
    fit.massMoment        = model.Y;
    fit.massMoment_ci95   = model.Y_ci95;
    fit.x0                = model.x0;
    fit.x0_ci95           = model.x0_ci95;
    fit.sessionOffsetsDeg = rad2deg(model.sessionOffsets);
    fit.sessionOffsets_ci95 = rad2deg(model.sessionOffsets_ci95);
    fit.estimateRefAngleOffset = model.useRefOffset;
    fit.a41_ci95          = a41_ci95;
    fit.a43_ci95          = a43_ci95;
    fit.a44_ci95          = a44_ci95;
    fit.rmseDeg           = model.rmseDeg;
    fit.angleOffsetDeg    = rad2deg(model.sessionOffsets(1)); % Legacy alias (ref session)
    fit.numReleases       = numel(runs);
    fit.numSessions       = numel(sessions);
    fit.sessions          = sessions;
    fit.perPos            = perPos;
    fit.runs              = model.runsWithFit;
    fit.cv                = cv;
    fit.lopo              = cv.position;
    fit.cfg               = cfg;

    printSummary(A, fit);
    if cfg.makePlots
        plotDiagnostics(fit.runs, sessions, perPos, fit);
    end
end

function [runs, sessions] = loadReleaseFolder(folder, cfg)
    files = dir(fullfile(folder, '**', '*.csv'));
    rawRuns = struct('name', {}, 'relFolder', {}, 'trial', {}, 'xNomMM', {}, ...
        'xNom', {}, 'xMeas', {}, 'x', {}, 'nCols', {}, 'fullTime', {}, ...
        'fullAngle', {}, 'voltage', {}, 'vSlope', {}, 'vIntercept', {}, ...
        'sessionSig', {}, 'sessionId', {});

    rootLen = strlength(string(folder));
    nSkippedConcatSegments = 0;
    nIgnoredMeasPos = 0;
    for k = 1:numel(files)
        [okName, trial, xNomMM] = parseReleaseFilename(files(k).name);
        if ~okName
            continue;
        end
        xNom = cfg.positionSign * xNomMM / 1000;

        fullPath = fullfile(files(k).folder, files(k).name);
        rows = strip(readlines(fullPath));
        rows = rows(rows ~= "");
        assert(~isempty(rows), 'Empty file: %s', files(k).name);

        if contains(rows(1), ';')
            fields = split(replace(rows, ',', '.'), ';', 2);
        else
            fields = split(rows, ',', 2);
        end
        nCols = size(fields, 2);
        assert(nCols >= 2, 'Expected at least time and angle columns in %s', files(k).name);

        M = str2double(fields);
        if all(isnan(M(1, 1:2)))
            M(1, :) = [];
        end
        assert(size(M, 1) >= cfg.minFitSamples && all(isfinite(M(:, 1:2)), 'all'), ...
            'Invalid time or angle in %s', files(k).name);

        % Split concatenated runs inside one CSV when timestamps reset (diff(t) <= 0)
        resetIdx = find(diff(M(:, 1)) <= 0);
        segStarts = [1; resetIdx + 1];
        segEnds = [resetIdx; size(M, 1)];
        validSegIdx = find((segEnds - segStarts + 1) >= cfg.minFitSamples);
        assert(~isempty(validSegIdx), 'No valid segments with >= %d samples in %s', ...
            cfg.minFitSamples, files(k).name);

        nSegs = numel(segStarts);
        switch lower(cfg.concatenatedRunMode)
            case 'last'
                if numel(validSegIdx) > 1
                    nSkippedConcatSegments = nSkippedConcatSegments + (numel(validSegIdx) - 1);
                end
                useSegs = validSegIdx(end);
            case 'all'
                useSegs = validSegIdx.';
            otherwise
                error('Unknown cfg.concatenatedRunMode: %s', cfg.concatenatedRunMode);
        end

        fStr = string(files(k).folder);
        if strlength(fStr) > rootLen
            relFolder = char(extractAfter(fStr, rootLen));
            if startsWith(relFolder, filesep)
                relFolder = relFolder(2:end);
            end
        else
            relFolder = '.';
        end

        for sIdx = useSegs
            segM = M(segStarts(sIdx):segEnds(sIdx), :);
            assert(all(diff(segM(:, 1)) > 0), 'Non-monotonic timestamps in %s', files(k).name);

            fullTime = segM(:, 1) - segM(1, 1);
            fullAngle = deg2rad(segM(:, 2));

            voltage = [];
            vSlope = NaN;
            vIntercept = NaN;
            if nCols >= 3 && all(isfinite(segM(:, 3)))
                voltage = segM(:, 3);
                if std(voltage) > 1e-9
                    pCal = polyfit(voltage, segM(:, 2), 1);
                    vSlope = pCal(1);
                    vIntercept = pCal(2);
                end
            end

            xMeas = NaN;
            if nCols >= 5 && all(isfinite(segM(:, 5)))
                xMeas = cfg.positionSign * mean(segM(:, 5)) / 1000;
            end
            if cfg.useMeasuredPosition && isfinite(xMeas)
                if abs(xMeas - xNom) <= cfg.maxMeasuredPosDiffM
                    xUse = xMeas;
                else
                    xUse = xNom;
                    nIgnoredMeasPos = nIgnoredMeasPos + 1;
                end
            else
                xUse = xNom;
            end

            switch lower(cfg.sessionMode)
                case 'auto'
                    if isfinite(vSlope) && isfinite(vIntercept)
                        sig = sprintf('%s|c%d|s%.1f|b%.1f', relFolder, nCols, ...
                            round(vSlope, 1), round(vIntercept, 1));
                    else
                        sig = sprintf('%s|c%d', relFolder, nCols);
                    end
                case 'folder'
                    sig = relFolder;
                case 'single'
                    sig = 'all';
                otherwise
                    error('Unknown cfg.sessionMode: %s', cfg.sessionMode);
            end

            if nSegs > 1 && strcmpi(cfg.concatenatedRunMode, 'all')
                runName = sprintf('%s [seg %d/%d]', files(k).name, sIdx, nSegs);
            else
                runName = files(k).name;
            end

            rawRuns(end+1) = struct( ... %#ok<AGROW>
                'name', runName, ...
                'relFolder', relFolder, ...
                'trial', trial, ...
                'xNomMM', xNomMM, ...
                'xNom', xNom, ...
                'xMeas', xMeas, ...
                'x', xUse, ...
                'nCols', nCols, ...
                'fullTime', fullTime, ...
                'fullAngle', fullAngle, ...
                'voltage', voltage, ...
                'vSlope', vSlope, ...
                'vIntercept', vIntercept, ...
                'sessionSig', sig, ...
                'sessionId', 0);
        end
    end

    if nSkippedConcatSegments > 0
        fprintf('Note: %d earlier concatenated segment(s) skipped (cfg.concatenatedRunMode = ''%s'').\n', ...
            nSkippedConcatSegments, cfg.concatenatedRunMode);
    end
    if nIgnoredMeasPos > 0
        fprintf('Note: %d run(s) fell back to filename position because column 5 differed by > %.1f mm.\n', ...
            nIgnoredMeasPos, 1000 * cfg.maxMeasuredPosDiffM);
    end

    assert(~isempty(rawRuns), 'No matching ringdown CSV files found in %s.', folder);
    assert(numel(unique([rawRuns.xNomMM])) >= 2, ...
        'Need at least two unique block positions in %s.', folder);

    % Sort sessions deterministically: highest nCols first, then most runs, then signature
    sigs = {rawRuns.sessionSig};
    [uniqueSigs, ~, rawIdx] = unique(sigs, 'stable');
    nSess = numel(uniqueSigs);
    sessMeta = zeros(nSess, 2);
    for s = 1:nSess
        mask = (rawIdx == s);
        sessMeta(s, 1) = -max([rawRuns(mask).nCols]);
        sessMeta(s, 2) = -nnz(mask);
    end
    [~, order] = sortrows(sessMeta, [1 2]);
    sortedSigs = uniqueSigs(order);

    sessions = struct('id', {}, 'signature', {}, 'nCols', {}, 'numRuns', {}, ...
        'vSlopeMean', {}, 'vInterceptMean', {}, 'relFolder', {});
    for s = 1:nSess
        mask = strcmp(sigs, sortedSigs{s});
        idxList = find(mask);
        for ii = idxList
            rawRuns(ii).sessionId = s;
        end
        slopes = [rawRuns(mask).vSlope];
        icps = [rawRuns(mask).vIntercept];
        sessions(s) = struct( ...
            'id', s, ...
            'signature', sortedSigs{s}, ...
            'nCols', max([rawRuns(mask).nCols]), ...
            'numRuns', nnz(mask), ...
            'vSlopeMean', mean(slopes, 'omitnan'), ...
            'vInterceptMean', mean(icps, 'omitnan'), ...
            'relFolder', rawRuns(idxList(1)).relFolder);
    end

    % Sort runs by sessionId, xNomMM, trial for clean diagnostics
    sortMat = [[rawRuns.sessionId].', [rawRuns.xNomMM].', [rawRuns.trial].'];
    [~, rOrd] = sortrows(sortMat, [1 2 3]);
    runs = rawRuns(rOrd);
end

function runs = detectReleaseAndWindows(runs, cfg)
    nRuns = numel(runs);
    initSigns = zeros(nRuns, 1);

    for k = 1:nRuns
        tFull = runs(k).fullTime;
        angDeg = rad2deg(runs(k).fullAngle);
        nPts = numel(tFull);

        % Lightly smooth only for velocity / turning-point detection
        angSmooth = movmean(angDeg, 3);
        velDeg = gradient(angSmooth, tFull);

        % 1) Release onset detection within early trace
        searchLimit = min(2.5, 0.5 * tFull(end));
        earlyMask = tFull <= searchLimit;
        maxV = max(abs(velDeg(earlyMask)));
        vThresh = max(5.0, 0.08 * maxV);

        iRel = [];
        for i = 1:(nPts - 2)
            if all(abs(velDeg(i:i+2)) > vThresh)
                iRel = i;
                break;
            end
        end
        if isempty(iRel)
            idxMove = find(abs(angDeg - angDeg(1)) > 0.5, 1, 'first');
            if isempty(idxMove)
                iRel = 1;
            else
                iRel = idxMove;
            end
        end
        tRelease = tFull(iRel);
        isLateStart = (iRel == 1) && (abs(velDeg(1)) > 15.0);

        % 2) First turnaround peak detection after release
        scanEnd = min(nPts - 1, find(tFull <= tRelease + 1.5, 1, 'last'));
        iPeakSpeed = iRel;
        peakSpeedVal = abs(velDeg(iRel));
        swingSign = sign(velDeg(iRel));
        if swingSign == 0
            [~, iPeakSpeed] = max(abs(velDeg(iRel:scanEnd)));
            iPeakSpeed = iPeakSpeed + iRel - 1;
            swingSign = sign(velDeg(iPeakSpeed));
        else
            for i = (iRel + 1):scanEnd
                if abs(velDeg(i)) > peakSpeedVal
                    peakSpeedVal = abs(velDeg(i));
                    iPeakSpeed = i;
                elseif peakSpeedVal > 0.35 * maxV && velDeg(i) * swingSign <= 0
                    break;
                end
            end
            swingSign = sign(velDeg(iPeakSpeed));
        end
        if swingSign == 0
            swingSign = 1;
        end

        iCross = [];
        for i = (iPeakSpeed + 1):nPts
            if velDeg(i) * swingSign <= 0
                iCross = i;
                break;
            end
        end
        if isempty(iCross)
            iPk1 = iPeakSpeed;
        else
            lo = max(iPeakSpeed, iCross - 2);
            hi = min(nPts, iCross + 2);
            if swingSign > 0
                [~, relIdx] = max(runs(k).fullAngle(lo:hi));
            else
                [~, relIdx] = min(runs(k).fullAngle(lo:hi));
            end
            iPk1 = lo + relIdx - 1;
        end
        tPeak1 = tFull(iPk1);

        % 3) Determine fit window [tStart, tEnd]
        switch lower(cfg.startMode)
            case 'first_peak'
                tStart = tPeak1 + cfg.postPeakSkipSeconds;
            case 'release_delay'
                tStart = tRelease + cfg.postReleaseDelaySeconds;
            case 'fixed'
                tStart = cfg.fitStartSeconds;
            otherwise
                error('Unknown cfg.startMode: %s', cfg.startMode);
        end
        if isfinite(cfg.fitDurationSeconds)
            tEnd = tStart + cfg.fitDurationSeconds;
        else
            tEnd = tFull(end);
        end

        keep = (tFull >= tStart) & (tFull <= tEnd);
        assert(nnz(keep) >= cfg.minFitSamples, ...
            'Fit window too short (%d samples) in %s (tStart=%.3f, tEnd=%.3f).', ...
            nnz(keep), runs(k).name, tStart, tEnd);

        firstIdx = find(keep, 1, 'first');
        lastIdx = find(keep, 1, 'last');
        actualStart = tFull(firstIdx);
        actualEnd = tFull(lastIdx);

        runs(k).tRelease = tRelease;
        runs(k).tPeak1 = tPeak1;
        runs(k).isLateStart = isLateStart;
        runs(k).initVelDegS = velDeg(1);
        runs(k).initSwingSign = swingSign;
        runs(k).start = actualStart;
        runs(k).fitEnd = actualEnd;
        runs(k).t = tFull(keep) - actualStart;
        runs(k).y = runs(k).fullAngle(keep);
        initSigns(k) = swingSign;
    end

    majoritySign = sign(sum(initSigns));
    if majoritySign == 0
        majoritySign = 1;
    end
    for k = 1:nRuns
        runs(k).isOppositeRelease = (runs(k).initSwingSign ~= majoritySign);
    end
end

function perPos = fitPerPositionDiagnostics(runs, sessions, cfg) %#ok<INUSD>
    groupKeys = [[runs.sessionId].', [runs.xNomMM].'];
    [uniqueKeys, ~, grpIdx] = unique(groupKeys, 'rows', 'stable');
    nGroups = size(uniqueKeys, 1);

    % Wide coarse grid supporting both wet (d ~ 0.6..1.5) and dry (d ~ 0.02..0.1) runs
    dGrid = [0.02 0.06 0.15 0.35 0.65 1.0 1.6 2.5];
    wGrid = 1.0:0.4:15.0;
    [D, W] = ndgrid(dGrid, wGrid);
    logGrid = [log(D(:)), log(W(:))];

    perPos = struct('sessionId', {}, 'xNomMM', {}, 'xMean', {}, 'd', {}, 'w', {}, ...
        'wn', {}, 'zeta', {}, 'eq', {}, 'rmseDeg', {}, 'numRuns', {}, 'runIndices', {});

    opts = optimset('Display', 'off', 'TolX', 1e-7, 'TolFun', 1e-9, 'MaxIter', 400);

    for gIdx = 1:nGroups
        idx = find(grpIdx == gIdx);
        subRuns = runs(idx);

        bestCost = inf;
        bestQ = logGrid(1, :);
        for m = 1:size(logGrid, 1)
            c = perPosLoss(logGrid(m, :), subRuns);
            if c < bestCost
                bestCost = c;
                bestQ = logGrid(m, :);
            end
        end

        qOpt = fminsearch(@(q) perPosLoss(q, subRuns), bestQ, opts);
        [sse, eq] = perPosLoss(qOpt, subRuns);
        d = exp(qOpt(1));
        w = exp(qOpt(2));
        wn = hypot(d, w);
        nPts = sum(arrayfun(@(r) numel(r.t), subRuns));

        perPos(gIdx) = struct( ...
            'sessionId', uniqueKeys(gIdx, 1), ...
            'xNomMM', uniqueKeys(gIdx, 2), ...
            'xMean', mean([subRuns.x]), ...
            'd', d, ...
            'w', w, ...
            'wn', wn, ...
            'zeta', d / wn, ...
            'eq', eq, ...
            'rmseDeg', rad2deg(sqrt(sse / nPts)), ...
            'numRuns', numel(subRuns), ...
            'runIndices', idx);
    end
end

function [sse, eq] = perPosLoss(q, subRuns)
    d = exp(q(1));
    w = exp(q(2));
    if ~isfinite(d) || ~isfinite(w) || d <= 1e-5 || w <= 0.1
        sse = inf;
        eq = 0;
        return;
    end
    hh = 0;
    hy = 0;
    yy = 0;
    for k = 1:numel(subRuns)
        t = subRuns(k).t;
        y = subRuns(k).y;
        F = exp(-d * t) .* [cos(w * t), sin(w * t)];
        [Q, ~] = qr(F, 0);
        h = ones(size(t)) - Q * sum(Q, 1).';
        yr = y - Q * (Q.' * y);
        hh = hh + (h.' * h);
        hy = hy + (h.' * yr);
        yy = yy + (yr.' * yr);
    end
    if hh <= 1e-12
        sse = inf;
        eq = 0;
        return;
    end
    eq = hy / hh;
    sse = max(0, yy - eq * hy);
end

function model = fitJointPhysicalModel(runs, sessions, perPos, cfg)
    nSess = numel(sessions);
    nUniqueX = numel(unique([runs.xNomMM]));
    eqSpanDeg = rad2deg(max([perPos.eq]) - min([perPos.eq]));

    useRefOffset = cfg.estimateRefAngleOffset && (nUniqueX >= 3) && (eqSpanDeg >= 15.0);
    if cfg.estimateRefAngleOffset && ~useRefOffset
        warning(['Reference sensor angle offset cannot be reliably identified ', ...
            '(unique positions = %d, equilibrium span = %.1f deg). Fixing theta_off(1) = 0.'], ...
            nUniqueX, eqSpanDeg);
    end

    estimatePivot = isnan(cfg.xPivot);

    % Physics-informed initialization from Stage-1 per-position fits
    [Y0, x0_0, offs0] = estimateInitialEquilibrium(perPos, nSess, useRefOffset, cfg);
    xPosAll = [perPos.xMean];
    wnAll = [perPos.wn];
    dAll = [perPos.d];
    KxAll = cfg.g * hypot(cfg.mb * (xPosAll - x0_0), Y0);
    IxEst = KxAll ./ (wnAll.^2);
    Imin0 = max(0.05, median(IxEst));
    B0 = max(0.005, median(2 * dAll .* IxEst));
    if estimatePivot
        xPivot0 = min(max(0.0, min(xPosAll)), max(xPosAll));
    else
        xPivot0 = cfg.xPivot;
    end

    spec = struct();
    spec.nSess = nSess;
    spec.activeSessions = 1:nSess;
    spec.estimatePivot = estimatePivot;
    spec.fixedPivot = cfg.xPivot;
    spec.useRefOffset = useRefOffset;
    spec.minX = min([runs.x]);
    spec.maxX = max([runs.x]);

    q0 = packParameters(Imin0, B0, Y0, x0_0, xPivot0, offs0, spec);
    model = solveJointLM(runs, q0, spec, cfg, true);
end

function [Y0, x0_0, offs0] = estimateInitialEquilibrium(perPos, nSess, useRefOffset, cfg)
    refMask = ([perPos.sessionId] == 1);
    if nnz(refMask) < 2
        refMask = true(size(perPos));
    end
    xRef = [perPos(refMask).xMean].';
    eqRef = [perPos(refMask).eq].';

    if useRefOffset
        offCandidates = linspace(-0.25, 0.25, 101);
    else
        offCandidates = 0.0;
    end

    bestErr = inf;
    bestOff = 0.0;
    bestSlope = 3.0;
    bestX0 = 0.0;
    for off = offCandidates
        delta = eqRef - off;
        if any(abs(delta) >= 1.35)
            continue;
        end
        tVal = tan(delta);
        p = polyfit(xRef, tVal, 1);
        if p(1) <= 0.1
            continue;
        end
        x0Try = -p(2) / p(1);
        pred = off + atan(p(1) * (xRef - x0Try));
        err = sum((eqRef - pred).^2);
        if err < bestErr
            bestErr = err;
            bestOff = off;
            bestSlope = p(1);
            bestX0 = x0Try;
        end
    end

    Y0 = max(0.2, cfg.mb / bestSlope);
    x0_0 = bestX0;
    offs0 = zeros(nSess, 1);
    offs0(1) = bestOff;
    for s = 2:nSess
        sm = ([perPos.sessionId] == s);
        if any(sm)
            xs = [perPos(sm).xMean].';
            eqs = [perPos(sm).eq].';
            offs0(s) = median(eqs - atan2(cfg.mb * (xs - x0_0), Y0));
        end
    end
end

function q = packParameters(Imin, Btheta, Y, x0, xPivot, offs, spec)
    q = [log(Imin); log(Btheta); log(Y); x0];
    if spec.estimatePivot
        q(end+1, 1) = xPivot;
    end
    if spec.useRefOffset
        q = [q; offs(:)];
    elseif numel(offs) > 1
        q = [q; offs(2:end)];
    end
end

function [Imin, Btheta, Y, x0, xPivot, offs] = unpackParameters(q, spec)
    Imin = exp(q(1));
    Btheta = exp(q(2));
    Y = exp(q(3));
    x0 = q(4);
    idx = 5;
    if spec.estimatePivot
        xPivot = q(idx);
        idx = idx + 1;
    else
        xPivot = spec.fixedPivot;
    end
    offs = zeros(spec.nSess, 1);
    if spec.useRefOffset
        offs(:) = q(idx:idx + spec.nSess - 1);
    elseif spec.nSess > 1
        offs(2:end) = q(idx:idx + spec.nSess - 2);
    end
end

function model = solveJointLM(runs, qInit, spec, cfg, computeCI)
    weights = computeRunWeights(runs, cfg);
    [qOpt, rOpt, evalOut] = runLevenbergMarquardt(runs, qInit, spec, cfg, weights);

    % Optional IRLS Huber reweighting
    if isfinite(cfg.robustHuberDeg) && cfg.robustHuberDeg > 0
        huberThresh = deg2rad(cfg.robustHuberDeg);
        for irlsIter = 1:5
            rUnw = evalOut.rUnweighted;
            absR = abs(rUnw);
            robW = ones(size(absR));
            over = absR > huberThresh;
            robW(over) = sqrt(huberThresh ./ absR(over));
            wCombined = applyPerSampleWeights(runs, weights, robW);
            [qNew, rNew, evalNew] = runLevenbergMarquardt(runs, qOpt, spec, cfg, wCombined);
            if max(abs(qNew - qOpt)) < 1e-6
                qOpt = qNew;
                rOpt = rNew; %#ok<NASGU>
                evalOut = evalNew;
                break;
            end
            qOpt = qNew;
            rOpt = rNew; %#ok<NASGU>
            evalOut = evalNew;
        end
    end

    [Imin, Btheta, Y, x0, xPivot, offs] = unpackParameters(qOpt, spec);
    sseUnw = sum(evalOut.rUnweighted.^2);
    nPts = numel(evalOut.rUnweighted);
    rmseDeg = rad2deg(sqrt(sseUnw / nPts));

    model = struct();
    model.qOpt = qOpt;
    model.spec = spec;
    model.Imin = Imin;
    model.Btheta = Btheta;
    model.Y = Y;
    model.x0 = x0;
    model.xPivot = xPivot;
    model.xPivotEstimated = spec.estimatePivot;
    model.useRefOffset = spec.useRefOffset;
    model.sessionOffsets = offs;
    model.rmseDeg = rmseDeg;
    model.sseUnweighted = sseUnw;
    model.nPts = nPts;
    model.runsWithFit = evalOut.runsWithFit;

    if computeCI
        [ciPhys, covPhys, physIdx] = computePhysicalCI(runs, qOpt, spec, cfg, sseUnw, nPts);
        model.covPhys = covPhys;
        model.physIdx = physIdx;
        model.Imin_ci95 = ciPhys(1);
        model.Btheta_ci95 = ciPhys(2);
        model.Y_ci95 = ciPhys(3);
        model.x0_ci95 = ciPhys(4);
        if spec.estimatePivot
            model.xPivot_ci95 = ciPhys(5);
            offStart = 6;
        else
            model.xPivot_ci95 = 0.0;
            offStart = 5;
        end
        model.sessionOffsets_ci95 = zeros(spec.nSess, 1);
        if spec.useRefOffset
            model.sessionOffsets_ci95(:) = ciPhys(offStart:offStart + spec.nSess - 1);
        elseif spec.nSess > 1
            model.sessionOffsets_ci95(2:end) = ciPhys(offStart:offStart + spec.nSess - 2);
        end
    end
end

function runW = computeRunWeights(runs, cfg)
    nRuns = numel(runs);
    runW = cell(nRuns, 1);
    switch lower(cfg.weightMode)
        case 'uniform'
            for k = 1:nRuns
                runW{k} = ones(numel(runs(k).t), 1);
            end
        case 'position'
            keys = [[runs.sessionId].', [runs.xNomMM].'];
            [~, ~, gIdx] = unique(keys, 'rows');
            nGroups = max(gIdx);
            for k = 1:nRuns
                g = gIdx(k);
                nPtsGrp = sum(arrayfun(@(r) numel(r.t), runs(gIdx == g)));
                wVal = sqrt(1.0 / (nGroups * nPtsGrp));
                runW{k} = wVal * ones(numel(runs(k).t), 1);
            end
            % Normalize average weight to 1 for stable LM damping scale
            allW = vertcat(runW{:});
            scale = 1.0 / sqrt(mean(allW.^2));
            for k = 1:nRuns
                runW{k} = runW{k} * scale;
            end
        otherwise
            error('Unknown cfg.weightMode: %s', cfg.weightMode);
    end
end

function wOut = applyPerSampleWeights(runs, baseRunW, robSampleW)
    nRuns = numel(runs);
    wOut = cell(nRuns, 1);
    pos = 1;
    for k = 1:nRuns
        m = numel(runs(k).t);
        wOut{k} = baseRunW{k} .* robSampleW(pos:pos + m - 1);
        pos = pos + m;
    end
end

function [q, r, out] = runLevenbergMarquardt(runs, q, spec, cfg, runW)
    np = numel(q);
    lam = 1e-3;
    [ok, r, out] = evalModelResiduals(q, runs, spec, cfg, runW, false);
    assert(ok, 'Initial parameter guess is physically invalid.');
    cost = sum(r.^2);

    for iter = 1:60
        m = numel(r);
        J = zeros(m, np);
        for j = 1:np
            epsJ = 1e-6 * max(1.0, abs(q(j)));
            qp = q; qp(j) = qp(j) + epsJ;
            qm = q; qm(j) = qm(j) - epsJ;
            [okP, rp] = evalModelResiduals(qp, runs, spec, cfg, runW, false);
            [okM, rm] = evalModelResiduals(qm, runs, spec, cfg, runW, false);
            if okP && okM
                J(:, j) = (rp - rm) / (2 * epsJ);
            elseif okP
                J(:, j) = (rp - r) / epsJ;
            elseif okM
                J(:, j) = (r - rm) / epsJ;
            end
        end

        JtJ = J.' * J;
        gVec = -(J.' * r);
        accepted = false;

        for tryStep = 1:10
            diagScale = max(diag(JtJ), 1e-9);
            A_lm = JtJ + lam * diag(diagScale);
            if rcond(A_lm) < 1e-14
                dq = pinv(A_lm) * gVec;
            else
                dq = A_lm \ gVec;
            end

            % Keep xPivot within sane physical neighborhood of the rail during unconstrained steps
            qTry = q + dq;
            if spec.estimatePivot
                pIdx = 5;
                maxSpan = max(0.5, 2.0 * (spec.maxX - spec.minX));
                qTry(pIdx) = min(max(qTry(pIdx), spec.minX - maxSpan), spec.maxX + maxSpan);
            end

            [okTry, rTry, outTry] = evalModelResiduals(qTry, runs, spec, cfg, runW, false);
            if okTry
                cTry = sum(rTry.^2);
                if cTry < cost
                    relImprove = (cost - cTry) / (cost + 1e-12);
                    stepNorm = max(abs(dq));
                    q = qTry;
                    r = rTry;
                    out = outTry;
                    cost = cTry;
                    lam = max(1e-7, lam * 0.3);
                    accepted = true;
                    if relImprove < 1e-10 && stepNorm < 1e-8
                        [~, r, out] = evalModelResiduals(q, runs, spec, cfg, runW, true);
                        return;
                    end
                    break;
                end
            end
            lam = lam * 5.0;
        end

        if ~accepted
            break;
        end
    end

    [~, r, out] = evalModelResiduals(q, runs, spec, cfg, runW, true);
end

function [ok, rWeighted, out] = evalModelResiduals(q, runs, spec, cfg, runW, populateRuns)
    [Imin, Btheta, Y, x0, xPivot, offs] = unpackParameters(q, spec);
    if ~isfinite(Imin) || ~isfinite(Btheta) || ~isfinite(Y) || ~isfinite(x0) || ~isfinite(xPivot) ...
            || Imin <= 0.02 || Btheta <= 0 || Y <= 0.05
        ok = false;
        rWeighted = [];
        out = struct();
        return;
    end

    nRuns = numel(runs);
    rUnwCell = cell(nRuns, 1);
    rWCell = cell(nRuns, 1);
    if populateRuns
        runsOut = runs;
    end

    for k = 1:nRuns
        rk = runs(k);
        x = rk.x;
        Ix = Imin + cfg.mb * (x - xPivot)^2;
        X = cfg.mb * (x - x0);
        Kx = cfg.g * hypot(X, Y);
        d = Btheta / (2 * Ix);
        wn2 = Kx / Ix;
        if wn2 <= d^2 + 0.05
            ok = false;
            rWeighted = [];
            out = struct();
            return;
        end
        w = sqrt(wn2 - d^2);
        eq = offs(rk.sessionId) + atan2(X, Y);

        t = rk.t;
        F = exp(-d * t) .* [cos(w * t), sin(w * t)];
        dy = rk.y - eq;
        [Q, R_qr] = qr(F, 0);
        cs = R_qr \ (Q.' * dy);
        yhat = eq + F * cs;
        res = rk.y - yhat;

        rUnwCell{k} = res;
        rWCell{k} = runW{k} .* res;

        if populateRuns
            runsOut(k).fitIx = Ix;
            runsOut(k).fitD = d;
            runsOut(k).fitW = w;
            runsOut(k).fitWn = sqrt(wn2);
            runsOut(k).fitEq = eq;
            runsOut(k).fitCS = cs;
            runsOut(k).yhat = yhat;
            runsOut(k).residual = res;
            runsOut(k).rmseDeg = rad2deg(sqrt(mean(res.^2)));
        end
    end

    ok = true;
    rWeighted = vertcat(rWCell{:});
    out = struct();
    out.rUnweighted = vertcat(rUnwCell{:});
    if populateRuns
        out.runsWithFit = runsOut;
    end
end

function [ci95, covPhys, physIdx] = computePhysicalCI(runs, qOpt, spec, cfg, sseUnw, nPts)
    [Imin, Btheta, Y, x0, xPivot, offs] = unpackParameters(qOpt, spec);
    pPhys = [Imin; Btheta; Y; x0];
    if spec.estimatePivot
        pPhys(end+1, 1) = xPivot;
    end
    if spec.useRefOffset
        pPhys = [pPhys; offs(:)];
    elseif spec.nSess > 1
        pPhys = [pPhys; offs(2:end)];
    end

    np = numel(pPhys);
    unitW = cell(numel(runs), 1);
    for k = 1:numel(runs)
        unitW{k} = ones(numel(runs(k).t), 1);
    end

    J = zeros(nPts, np);
    [~, r0] = evalPhysicalResiduals(pPhys, runs, spec, cfg, unitW);
    for j = 1:np
        epsP = 1e-6 * max(1.0, abs(pPhys(j)));
        pp = pPhys; pp(j) = pp(j) + epsP;
        pm = pPhys; pm(j) = pm(j) - epsP;
        [okP, rp] = evalPhysicalResiduals(pp, runs, spec, cfg, unitW);
        [okM, rm] = evalPhysicalResiduals(pm, runs, spec, cfg, unitW);
        if okP && okM
            J(:, j) = (rp - rm) / (2 * epsP);
        elseif okP
            J(:, j) = (rp - r0) / epsP;
        elseif okM
            J(:, j) = (r0 - rm) / epsP;
        end
    end

    dof = max(1, nPts - np - 2 * numel(runs));
    s2 = sseUnw / dof;
    JtJ = J.' * J;
    if rcond(JtJ) < 1e-12
        covPhys = s2 * pinv(JtJ);
    else
        covPhys = s2 * inv(JtJ); %#ok<MINV>
    end
    ci95 = 1.96 * sqrt(max(0, diag(covPhys)));

    physIdx = struct('Imin', 1, 'Btheta', 2, 'Y', 3, 'x0', 4, 'xPivot', NaN);
    if spec.estimatePivot
        physIdx.xPivot = 5;
    end
end

function [ok, r] = evalPhysicalResiduals(pPhys, runs, spec, cfg, unitW)
    qTmp = [log(pPhys(1)); log(pPhys(2)); log(pPhys(3)); pPhys(4:end)];
    [ok, r] = evalModelResiduals(qTmp, runs, spec, cfg, unitW, false);
end

function [Io_ci95, a41_ci95, a43_ci95, a44_ci95] = propagateLinearizedCI(model, cfg)
    covP = model.covPhys;
    np = size(covP, 1);
    dx = model.x0 - model.xPivot;
    I0 = model.Imin + cfg.mb * dx^2;

    % Gradient of I0 w.r.t. [Imin, Btheta, Y, x0, (xPivot), ...]
    gI0 = zeros(np, 1);
    gI0(1) = 1.0;
    gI0(4) = 2 * cfg.mb * dx;
    if model.xPivotEstimated
        gI0(5) = -2 * cfg.mb * dx;
    end

    % a41 = g * mb / I0
    ga41 = -(cfg.g * cfg.mb / I0^2) * gI0;

    % a43 = -g * Y / I0
    ga43 = (cfg.g * model.Y / I0^2) * gI0;
    ga43(3) = -cfg.g / I0;

    % a44 = -Btheta / I0
    ga44 = (model.Btheta / I0^2) * gI0;
    ga44(2) = -1.0 / I0;

    Io_ci95  = 1.96 * sqrt(max(0, gI0.'  * covP * gI0));
    a41_ci95 = 1.96 * sqrt(max(0, ga41.' * covP * ga41));
    a43_ci95 = 1.96 * sqrt(max(0, ga43.' * covP * ga43));
    a44_ci95 = 1.96 * sqrt(max(0, ga44.' * covP * ga44));
end

function cv = runCrossValidationSuite(runs, sessions, model, cfg)
    emptyRes = struct('enabled', false, 'mode', '', 'folds', struct([]), 'summary', struct());
    cv = struct('position', emptyRes, 'trial', emptyRes);
    cv.position.mode = 'position';
    cv.trial.mode = 'trial';

    if ~cfg.runCrossValidation
        return;
    end

    mode = lower(string(cfg.cvMode));
    switch mode
        case "none"
            return;
        case "position"
            cv.position = runLeaveGroupOutCV(runs, sessions, model, cfg, 'position');
        case "trial"
            cv.trial = runLeaveGroupOutCV(runs, sessions, model, cfg, 'trial');
        case "both"
            cv.position = runLeaveGroupOutCV(runs, sessions, model, cfg, 'position');
            cv.trial = runLeaveGroupOutCV(runs, sessions, model, cfg, 'trial');
        otherwise
            error('Unknown cfg.cvMode: %s', cfg.cvMode);
    end
end

function res = runLeaveGroupOutCV(runs, sessions, model, cfg, mode)
    nRuns = numel(runs);
    if strcmp(mode, 'position')
        groupKeys = [[runs.sessionId].', [runs.xNomMM].'];
        uniqueGroups = unique(groupKeys, 'rows', 'stable');
        nGroups = size(uniqueGroups, 1);
    else
        nGroups = nRuns;
    end

    folds = struct('label', {}, 'sessionId', {}, 'xNomMM', {}, ...
        'I0', {}, 'Imin', {}, 'Btheta', {}, 'Y', {}, 'xPivot', {}, 'x0', {}, ...
        'a41', {}, 'a43', {}, 'a44', {}, ...
        'trainRmseDeg', {}, 'inSampleRmseDeg', {}, 'cvRmseDeg', {}, ...
        'cvSse', {}, 'cvNumPts', {});

    for g = 1:nGroups
        if strcmp(mode, 'position')
            sDrop = uniqueGroups(g, 1);
            xDrop = uniqueGroups(g, 2);
            holdMask = ([runs.sessionId].' == sDrop) & ([runs.xNomMM].' == xDrop);
            label = sprintf('S%d %+g mm', sDrop, xDrop);
        else
            holdMask = false(nRuns, 1);
            holdMask(g) = true;
            sDrop = runs(g).sessionId;
            xDrop = runs(g).xNomMM;
            label = runs(g).name;
        end

        trainRuns = runs(~holdMask);
        testRuns  = runs(holdMask);

        if numel(unique([trainRuns.xNomMM])) < 2
            continue;
        end

        % Re-index active sessions in training fold so no empty session remains
        presentSess = unique([trainRuns.sessionId], 'stable');
        sessMap = zeros(numel(sessions), 1);
        for ii = 1:numel(presentSess)
            sessMap(presentSess(ii)) = ii;
        end
        for r = 1:numel(trainRuns)
            trainRuns(r).sessionId = sessMap(trainRuns(r).sessionId);
        end

        foldSpec = model.spec;
        foldSpec.nSess = numel(presentSess);
        foldSpec.activeSessions = presentSess;
        foldOffs = model.sessionOffsets(presentSess);
        if ~foldSpec.useRefOffset && foldSpec.nSess >= 1
            foldOffs = foldOffs - foldOffs(1);
        end

        qFold0 = packParameters(model.Imin, model.Btheta, model.Y, model.x0, ...
            model.xPivot, foldOffs, foldSpec);
        foldModel = solveJointLM(trainRuns, qFold0, foldSpec, cfg, false);

        % True out-of-sample evaluation on held-out run(s)
        testSessIds = [testRuns.sessionId];
        if all(sessMap(testSessIds) > 0)
            mappedTest = testRuns;
            unitW = cell(numel(mappedTest), 1);
            for r = 1:numel(mappedTest)
                mappedTest(r).sessionId = sessMap(mappedTest(r).sessionId);
                unitW{r} = ones(numel(mappedTest(r).t), 1);
            end
            [okTest, ~, testOut] = evalModelResiduals(foldModel.qOpt, mappedTest, foldSpec, cfg, unitW, false);
            if okTest
                cvSse = sum(testOut.rUnweighted.^2);
                cvNumPts = numel(testOut.rUnweighted);
                cvRmseDeg = rad2deg(sqrt(cvSse / cvNumPts));
            else
                cvSse = NaN;
                cvNumPts = 0;
                cvRmseDeg = NaN;
            end
        else
            cvSse = NaN;
            cvNumPts = 0;
            cvRmseDeg = NaN;
        end

        inRes = vertcat(model.runsWithFit(holdMask).residual);
        inSampleRmseDeg = rad2deg(sqrt(mean(inRes.^2)));

        I0_fold = foldModel.Imin + cfg.mb * (foldModel.x0 - foldModel.xPivot)^2;
        folds(end+1) = struct( ... %#ok<AGROW>
            'label', label, ...
            'sessionId', sDrop, ...
            'xNomMM', xDrop, ...
            'I0', I0_fold, ...
            'Imin', foldModel.Imin, ...
            'Btheta', foldModel.Btheta, ...
            'Y', foldModel.Y, ...
            'xPivot', foldModel.xPivot, ...
            'x0', foldModel.x0, ...
            'a41', cfg.g * cfg.mb / I0_fold, ...
            'a43', -cfg.g * foldModel.Y / I0_fold, ...
            'a44', -foldModel.Btheta / I0_fold, ...
            'trainRmseDeg', foldModel.rmseDeg, ...
            'inSampleRmseDeg', inSampleRmseDeg, ...
            'cvRmseDeg', cvRmseDeg, ...
            'cvSse', cvSse, ...
            'cvNumPts', cvNumPts);
    end

    res = struct();
    res.mode = mode;
    res.enabled = ~isempty(folds);
    res.folds = folds;

    if res.enabled
        M = numel(folds);
        jackScale = 0;
        if M >= 2
            jackScale = 1.96 * (M - 1) / sqrt(M);
        end

        validMask = isfinite([folds.cvRmseDeg]) & ([folds.cvNumPts] > 0);
        if any(validMask)
            cvRmsePooled = rad2deg(sqrt(sum([folds(validMask).cvSse]) / sum([folds(validMask).cvNumPts])));
            [worstVal, wLocal] = max([folds(validMask).cvRmseDeg]);
            validIdx = find(validMask);
            worstLabel = folds(validIdx(wLocal)).label;
        else
            cvRmsePooled = NaN;
            worstVal = NaN;
            worstLabel = '';
        end

        I0s = [folds.I0];
        Bs  = [folds.Btheta];
        Ys  = [folds.Y];
        xPs = [folds.xPivot];
        x0s = [folds.x0];
        a41s = [folds.a41];
        a43s = [folds.a43];
        a44s = [folds.a44];

        res.summary = struct( ...
            'I0_range', [min(I0s), max(I0s)], ...
            'I0_std', std(I0s), ...
            'I0_jackCI95', jackScale * std(I0s), ...
            'Btheta_range', [min(Bs), max(Bs)], ...
            'Btheta_std', std(Bs), ...
            'Btheta_jackCI95', jackScale * std(Bs), ...
            'Y_range', [min(Ys), max(Ys)], ...
            'Y_std', std(Ys), ...
            'Y_jackCI95', jackScale * std(Ys), ...
            'xPivot_range_mm', 1000 * [min(xPs), max(xPs)], ...
            'xPivot_jackCI95_mm', 1000 * jackScale * std(xPs), ...
            'x0_range_mm', 1000 * [min(x0s), max(x0s)], ...
            'x0_jackCI95_mm', 1000 * jackScale * std(x0s), ...
            'a41_jackCI95', jackScale * std(a41s), ...
            'a43_jackCI95', jackScale * std(a43s), ...
            'a44_jackCI95', jackScale * std(a44s), ...
            'cvRmseDeg', cvRmsePooled, ...
            'inSampleRmseDeg', model.rmseDeg, ...
            'rmseGapDeg', cvRmsePooled - model.rmseDeg, ...
            'worstFoldLabel', worstLabel, ...
            'worstFoldCvRmseDeg', worstVal);
    else
        res.summary = struct();
    end
end

function printSummary(A, fit)
    fprintf('\n==================== Ringdown Identification Summary ====================\n');
    fprintf('Folder: %s\n', fit.cfg.folder);
    fprintf('Releases: %d across %d session(s) | Start mode: %s | Window duration: %g s\n', ...
        fit.numReleases, fit.numSessions, fit.cfg.startMode, fit.cfg.fitDurationSeconds);

    nLate = sum([fit.runs.isLateStart]);
    nOpp  = sum([fit.runs.isOppositeRelease]);
    tRels = [fit.runs.tRelease];
    tPks  = [fit.runs.tPeak1];
    fprintf('Release detection: t_rel in [%.3f, %.3f] s (%d late starts), t_peak1 in [%.3f, %.3f] s', ...
        min(tRels), max(tRels), nLate, min(tPks), max(tPks));
    if nOpp > 0
        fprintf(', %d opposite-direction release(s)', nOpp);
    end
    fprintf('\n');

    fprintf('\nDetected Sessions:\n');
    for s = 1:numel(fit.sessions)
        ss = fit.sessions(s);
        fprintf('  Session %d: %2d runs | %d cols | cal = %.3f*V + %.3f deg | offset = %+.3f +/- %.3f deg\n', ...
            ss.id, ss.numRuns, ss.nCols, ss.vSlopeMean, ss.vInterceptMean, ...
            fit.sessionOffsetsDeg(s), fit.sessionOffsets_ci95(s));
    end

    fprintf('\nEstimated Physical Parameters (+/- 95%% CI):\n');
    fprintf('  I_min       = %.5f +/- %.5f kg*m^2\n', fit.Imin, fit.Imin_ci95);
    if fit.xPivotEstimated
        fprintf('  x_pivot     = %+.2f +/- %.2f mm (estimated)\n', 1000*fit.xPivot, 1000*fit.xPivot_ci95);
    else
        fprintf('  x_pivot     = %+.2f mm (fixed)\n', 1000*fit.xPivot);
    end
    fprintf('  I_0 (at x0) = %.5f +/- %.5f kg*m^2\n', fit.Io, fit.Io_ci95);
    fprintf('  B_theta     = %.5f +/- %.5f N*m*s/rad\n', fit.Btheta, fit.Btheta_ci95);
    fprintf('  mb*yb+mp*yp = %.5f +/- %.5f kg*m\n', fit.massMoment, fit.massMoment_ci95);
    fprintf('  x_0 (eq=0)  = %+.2f +/- %.2f mm\n', 1000*fit.x0, 1000*fit.x0_ci95);
    fprintf('  Pooled RMSE = %.3f deg (unweighted over fit window)\n', fit.rmseDeg);

    if fit.cv.position.enabled
        sm = fit.cv.position.summary;
        foldsP = fit.cv.position.folds;
        fprintf('\nLeave-One-Position-Out Cross-Validation (%d folds):\n', numel(foldsP));
        fprintf('  Pooled RMSE: in-sample %.3f deg -> out-of-sample CV %.3f deg (gap %+.3f deg / %+.1f%%)\n', ...
            sm.inSampleRmseDeg, sm.cvRmseDeg, sm.rmseGapDeg, 100 * sm.rmseGapDeg / sm.inSampleRmseDeg);
        fprintf('  Worst held-out position: %s (%.3f deg)\n', sm.worstFoldLabel, sm.worstFoldCvRmseDeg);
        fprintf('  Jackknife 95%% CI (vs. parametric CI) & fold ranges:\n');
        fprintf('    I_0         : +/- %.4f kg*m^2  | range [%.4f, %.4f]\n', ...
            sm.I0_jackCI95, sm.I0_range(1), sm.I0_range(2));
        fprintf('    B_theta     : +/- %.4f N*m*s/rad | range [%.4f, %.4f]\n', ...
            sm.Btheta_jackCI95, sm.Btheta_range(1), sm.Btheta_range(2));
        fprintf('    mb*yb+mp*yp : +/- %.4f kg*m    | range [%.4f, %.4f]\n', ...
            sm.Y_jackCI95, sm.Y_range(1), sm.Y_range(2));
        fprintf('    x_pivot     : +/- %.2f mm      | range [%+.1f, %+.1f] mm\n', ...
            sm.xPivot_jackCI95_mm, sm.xPivot_range_mm(1), sm.xPivot_range_mm(2));
        fprintf('    x_0         : +/- %.2f mm      | range [%+.1f, %+.1f] mm\n', ...
            sm.x0_jackCI95_mm, sm.x0_range_mm(1), sm.x0_range_mm(2));
        fprintf('    A(4,[1 3 4]): +/- [%.3f, %.3f, %.4f] (jackknife 95%% CI)\n', ...
            sm.a41_jackCI95, sm.a43_jackCI95, sm.a44_jackCI95);
        fprintf('  Per-position held-out folds:\n');
        fprintf('    %-13s | In-samp | Held-out CV |   I_0   | B_theta |    Y\n', 'Fold');
        for g = 1:numel(foldsP)
            fp = foldsP(g);
            fprintf('    %-13s |  %5.3f  |    %5.3f    | %.4f  | %.4f  | %.4f\n', ...
                fp.label, fp.inSampleRmseDeg, fp.cvRmseDeg, fp.I0, fp.Btheta, fp.Y);
        end
    end

    if fit.cv.trial.enabled
        st = fit.cv.trial.summary;
        foldsT = fit.cv.trial.folds;
        fprintf('\nLeave-One-Trial-Out Cross-Validation (%d folds):\n', numel(foldsT));
        fprintf('  Pooled RMSE: in-sample %.3f deg -> out-of-sample CV %.3f deg (gap %+.3f deg)\n', ...
            st.inSampleRmseDeg, st.cvRmseDeg, st.rmseGapDeg);
        tRmses = [foldsT.cvRmseDeg];
        fprintf('  Held-out trial RMSE: median %.3f deg, max %.3f deg (%s)\n', ...
            median(tRmses, 'omitnan'), st.worstFoldCvRmseDeg, st.worstFoldLabel);
        [~, ordT] = sort(tRmses, 'descend');
        nTop = min(3, numel(ordT));
        fprintf('  Highest-error held-out trials:\n');
        for j = 1:nTop
            ft = foldsT(ordT(j));
            fprintf('    %s: held-out CV %.3f deg (in-sample %.3f deg)\n', ...
                ft.label, ft.cvRmseDeg, ft.inSampleRmseDeg);
        end
    end

    fprintf('\nLinearized A matrix at x = x0 (95%% CI on A(4,[1 3 4]): +/- [%.3f, %.3f, %.4f]):\n', ...
        fit.a41_ci95, fit.a43_ci95, fit.a44_ci95);
    disp(A);
end

function plotDiagnostics(runs, sessions, perPos, fit)
    nPosGroups = numel(perPos);

    % Figure 1 & 2: Measured vs Fitted Traces and Residuals per (session, x)
    figure('Name', 'Pendulum angle fits');
    tlFits = tiledlayout('flow');
    title(tlFits, sprintf('Measured and fitted sensor angles (%s, pooled RMSE %.3f deg)', ...
        strrep(fit.cfg.startMode, '_', ' '), fit.rmseDeg));
    xlabel(tlFits, 'Time since recording start (s)');
    ylabel(tlFits, 'Sensor angle (deg)');

    figure('Name', 'Pendulum angle residuals');
    tlRes = tiledlayout('flow');
    title(tlRes, 'Fit-window residuals (measured minus fitted)');
    xlabel(tlRes, 'Time since recording start (s)');
    ylabel(tlRes, 'Angle error (deg)');

    for g = 1:nPosGroups
        pp = perPos(g);
        ids = pp.runIndices;
        colors = lines(numel(ids));

        ax = nexttile(tlFits); hold(ax, 'on'); grid(ax, 'on');
        er = nexttile(tlRes); hold(er, 'on'); grid(er, 'on');

        ssSq = 0; nPts = 0;
        hMeas = []; hFit = []; hStart = [];
        for j = 1:numel(ids)
            r = runs(ids(j));
            c = colors(j, :);
            hMeas = plot(ax, r.fullTime, rad2deg(r.fullAngle), '.', 'Color', c, 'MarkerSize', 5);
            hFit  = plot(ax, r.t + r.start, rad2deg(r.yhat), '-', 'Color', c, 'LineWidth', 1.4);
            hStart = plot(ax, r.start, rad2deg(r.y(1)), 'o', 'Color', c, 'MarkerSize', 5, 'LineWidth', 1.1);
            xline(ax, r.fitEnd, ':', 'Color', [0.5 0.5 0.5]);

            resDeg = rad2deg(r.residual);
            plot(er, r.t + r.start, resDeg, 'Color', c, 'LineWidth', 1.1);
            ssSq = ssSq + sum(resDeg.^2);
            nPts = nPts + numel(resDeg);
        end
        if g == 1
            legend(ax, [hMeas, hFit, hStart], {'Measured', 'Fitted', 'Fit start'}, 'Location', 'best');
        end
        yline(er, 0, 'k:');
        title(ax, sprintf('S%d | %+g mm (x=%.1f)', pp.sessionId, pp.xNomMM, 1000 * pp.xMean / fit.cfg.positionSign));
        title(er, sprintf('S%d | %+g mm | RMSE %.2f deg', pp.sessionId, pp.xNomMM, sqrt(ssSq / nPts)));
    end

    % Figure 3: Physics Validation (theta_eq(x), wn(x), d(x))
    figure('Name', 'Ringdown physics validation');
    tlPhys = tiledlayout(1, 3);
    title(tlPhys, 'Position-dependent physics vs. Stage-1 per-position estimates');

    xGrid = linspace(min([runs.x]) - 0.01, max([runs.x]) + 0.01, 200);
    IxGrid = fit.Imin + fit.cfg.mb * (xGrid - fit.xPivot).^2;
    KxGrid = fit.cfg.g * hypot(fit.cfg.mb * (xGrid - fit.x0), fit.massMoment);
    wnGrid = sqrt(KxGrid ./ IxGrid);
    dGrid  = fit.Btheta ./ (2 * IxGrid);

    sessColors = lines(numel(sessions));

    % 3a) Equilibrium curve by session
    axEq = nexttile(tlPhys); hold(axEq, 'on'); grid(axEq, 'on');
    for s = 1:numel(sessions)
        sm = ([perPos.sessionId] == s);
        eqCurve = rad2deg(deg2rad(fit.sessionOffsetsDeg(s)) + atan2(fit.cfg.mb * (xGrid - fit.x0), fit.massMoment));
        plot(axEq, 1000 * xGrid, eqCurve, '-', 'Color', sessColors(s, :), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('Model S%d', s));
        plot(axEq, 1000 * [perPos(sm).xMean], rad2deg([perPos(sm).eq]), 'o', ...
            'Color', sessColors(s, :), 'MarkerFaceColor', sessColors(s, :), ...
            'DisplayName', sprintf('Empirical S%d', s));
    end
    xlabel(axEq, 'Block position x (mm)');
    ylabel(axEq, 'Equilibrium angle (deg)');
    title(axEq, 'Static equilibrium (arctan)');
    legend(axEq, 'Location', 'best');

    % 3b) Natural frequency wn(x)
    axWn = nexttile(tlPhys); hold(axWn, 'on'); grid(axWn, 'on');
    plot(axWn, 1000 * xGrid, wnGrid, 'k-', 'LineWidth', 1.6, 'DisplayName', 'Model \omega_n(x)');
    for s = 1:numel(sessions)
        sm = ([perPos.sessionId] == s);
        plot(axWn, 1000 * [perPos(sm).xMean], [perPos(sm).wn], 'o', ...
            'Color', sessColors(s, :), 'MarkerFaceColor', sessColors(s, :), ...
            'DisplayName', sprintf('Empirical S%d', s));
    end
    xline(axWn, 1000 * fit.xPivot, '--', 'Color', [0.4 0.4 0.4], 'DisplayName', 'x_{pivot}');
    xlabel(axWn, 'Block position x (mm)');
    ylabel(axWn, '\omega_n (rad/s)');
    title(axWn, 'Natural frequency variation');
    legend(axWn, 'Location', 'best');

    % 3c) Decay rate d(x)
    axD = nexttile(tlPhys); hold(axD, 'on'); grid(axD, 'on');
    plot(axD, 1000 * xGrid, dGrid, 'k-', 'LineWidth', 1.6, 'DisplayName', 'Model d(x)');
    for s = 1:numel(sessions)
        sm = ([perPos.sessionId] == s);
        plot(axD, 1000 * [perPos(sm).xMean], [perPos(sm).d], 'o', ...
            'Color', sessColors(s, :), 'MarkerFaceColor', sessColors(s, :), ...
            'DisplayName', sprintf('Empirical S%d', s));
    end
    xlabel(axD, 'Block position x (mm)');
    ylabel(axD, 'Decay rate d (1/s)');
    title(axD, 'Decay rate variation');
    legend(axD, 'Location', 'best');

    % Figure 4: Peak-to-peak wave-onset and amplitude-decay diagnostics
    figure('Name', 'Peak-to-peak wave & amplitude diagnostics');
    tlPk = tiledlayout(1, 2);
    title(tlPk, 'Half-cycle diagnostics across all runs');

    axFreq = nexttile(tlPk); hold(axFreq, 'on'); grid(axFreq, 'on');
    axAmp  = nexttile(tlPk); hold(axAmp, 'on'); grid(axAmp, 'on');

    for k = 1:numel(runs)
        r = runs(k);
        tFull = r.fullTime;
        yDeg = rad2deg(r.fullAngle - r.fitEq);
        idxPeak = findLocalExtremaAfter(tFull, yDeg, r.tPeak1);
        if numel(idxPeak) < 3
            continue;
        end
        tPk = tFull(idxPeak);
        aPk = abs(yDeg(idxPeak));
        dtHalf = diff(tPk);
        wInst = pi ./ dtHalf;
        tMid = 0.5 * (tPk(1:end-1) + tPk(2:end)) - r.tPeak1;
        c = sessColors(r.sessionId, :);
        plot(axFreq, tMid, wInst, '.-', 'Color', [c 0.35]);

        % Half-cycle log decrement decay rate: d_inst = ln(A_i / A_{i+1}) / dt_half
        validAmp = (aPk(1:end-1) > 0.2) & (aPk(2:end) > 0.1) & (dtHalf > 0.1);
        if any(validAmp)
            dInst = log(aPk(1:end-1) ./ aPk(2:end)) ./ dtHalf;
            aMean = 0.5 * (aPk(1:end-1) + aPk(2:end));
            plot(axAmp, aMean(validAmp), dInst(validAmp), '.', 'Color', c, 'MarkerSize', 7);
        end
    end
    if isfinite(fit.cfg.fitDurationSeconds)
        xline(axFreq, fit.cfg.fitDurationSeconds, 'r--', 'LineWidth', 1.3);
    end
    xlabel(axFreq, 'Time since first peak (s)');
    ylabel(axFreq, 'Instantaneous \pi / \Delta t_{half} (rad/s)');
    title(axFreq, 'Frequency vs. time (reflected-wave onset check)');

    yline(axAmp, mean([perPos.d]), 'k--', 'LineWidth', 1.2);
    xlabel(axAmp, 'Half-cycle mean amplitude |\theta - \theta_{eq}| (deg)');
    ylabel(axAmp, 'Half-cycle decay rate d_{inst} (1/s)');
    title(axAmp, 'Decay rate vs. amplitude (linear vs. nonlinear drag)');

    % Figure 5: Out-of-sample Cross-Validation Diagnostics
    hasPosCV = fit.cv.position.enabled;
    hasTrialCV = fit.cv.trial.enabled;
    if hasPosCV || hasTrialCV
        nPanels = double(hasPosCV) + double(hasTrialCV);
        figure('Name', 'Cross-validation diagnostics');
        tlCV = tiledlayout(1, nPanels);
        title(tlCV, 'Out-of-sample Leave-One-Out Cross-Validation');

        if hasPosCV
            axP = nexttile(tlCV); hold(axP, 'on'); grid(axP, 'on');
            foldsP = fit.cv.position.folds;
            smP = fit.cv.position.summary;
            yBars = [[foldsP.inSampleRmseDeg].', [foldsP.cvRmseDeg].'];
            bar(axP, 1:numel(foldsP), yBars, 'grouped');
            yline(axP, smP.inSampleRmseDeg, 'b--', 'LineWidth', 1.1, 'DisplayName', 'Pooled in-sample');
            yline(axP, smP.cvRmseDeg, 'r--', 'LineWidth', 1.2, 'DisplayName', 'Pooled LOPO CV');
            set(axP, 'XTick', 1:numel(foldsP), 'XTickLabel', {foldsP.label}, 'XTickLabelRotation', 35);
            ylabel(axP, 'RMSE (deg)');
            title(axP, sprintf('Leave-One-Position-Out (CV %.3f vs. In %.3f deg)', ...
                smP.cvRmseDeg, smP.inSampleRmseDeg));
            legend(axP, {'In-sample', 'Held-out CV', 'Pooled in-sample', 'Pooled LOPO CV'}, 'Location', 'best');
        end

        if hasTrialCV
            axT = nexttile(tlCV); hold(axT, 'on'); grid(axT, 'on');
            foldsT = fit.cv.trial.folds;
            stT = fit.cv.trial.summary;
            tVals = [foldsT.cvRmseDeg];
            tSess = [foldsT.sessionId];
            for s = 1:numel(sessions)
                sm = (tSess == s);
                if any(sm)
                    idxS = find(sm);
                    stem(axT, idxS, tVals(sm), 'filled', 'Color', sessColors(s, :), ...
                        'MarkerFaceColor', sessColors(s, :), 'DisplayName', sprintf('Session %d', s));
                end
            end
            outThresh = mean(tVals, 'omitnan') + 2 * std(tVals, 'omitnan');
            yline(axT, stT.cvRmseDeg, 'r--', 'LineWidth', 1.2, 'DisplayName', 'Pooled trial CV');
            yline(axT, outThresh, 'k:', 'LineWidth', 1.2, 'DisplayName', 'Mean + 2 SD');
            [~, ordT] = sort(tVals, 'descend');
            for j = 1:min(3, numel(ordT))
                idxTop = ordT(j);
                if isfinite(tVals(idxTop))
                    text(axT, idxTop, tVals(idxTop), ['  ' foldsT(idxTop).label], ...
                        'FontSize', 8, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
                end
            end
            xlabel(axT, 'Trial index');
            ylabel(axT, 'Held-out CV RMSE (deg)');
            title(axT, sprintf('Leave-One-Trial-Out (CV %.3f vs. In %.3f deg)', ...
                stT.cvRmseDeg, stT.inSampleRmseDeg));
            legend(axT, 'Location', 'best');
        end
    end
end

function idxList = findLocalExtremaAfter(t, y, tMin)
    n = numel(t);
    idxList = [];
    for i = 5:(n - 4)
        if t(i) < tMin - 0.05
            continue;
        end
        win = y(i-4:i+4);
        if all(y(i) >= win) || all(y(i) <= win)
            if isempty(idxList) || (t(i) - t(idxList(end)) > 0.25)
                idxList(end+1) = i; %#ok<AGROW>
            end
        end
    end
end
