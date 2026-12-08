clc;clear;close all
% Fit the continuous-time A matrix from fixed-position pendulum releases.
% Run this script and select the extracted folder. Angles in radians internally.
% The recorded angle increases with filename position. Model-positive x is
% to filename-positive x to match A(4,1) = g*mb/Io, with Io > 0.
positionSign = +1;  % Motor on the left, positive filename x points right
fitStartSeconds = 1.0; % Set to zero to fit the complete release.
folder = uigetdir(pwd,'Select the extracted pendulum release folder');
if isequal(folder,0), return; end
[A,fit] = fitReleaseFolder(folder,positionSign,fitStartSeconds);

function [A,fit] = fitReleaseFolder(folder,positionSign,fitStartSeconds)
    files = dir(fullfile(folder,'**','*.csv'));
    runs = struct('t',{},'y',{},'x',{},'fullTime',{},'fullAngle',{},'start',{});
    for k = 1:numel(files)
        % Forsog_1.-76.5mm.csv means trial 1 at -76.5 mm.
        token = regexpi(files(k).name,'^.+?_\d+\.([+-]?\d+(?:\.\d+)?)mm\.csv$','tokens','once');
        if isempty(token), continue; end
        x = str2double(token{1})/1000;
        rows = strip(readlines(fullfile(files(k).folder,files(k).name)));
        rows = rows(rows ~= "");
        assert(~isempty(rows),'Empty file: %s',files(k).name);
        if contains(rows(1), ';')
            fields = split(replace(rows, ',', '.'), ';', 2);
        else
            fields = split(rows, ',', 2);
        end
        assert(size(fields,2)>=2,'Expected time and angle in %s',files(k).name);
        M = str2double(fields(:,1:2));
        if all(isnan(M(1,:))), M(1,:)=[]; end
        assert(size(M,1)>=5 && all(isfinite(M(:))) && all(diff(M(:,1))>0), ...
            'Invalid time or angle in %s',files(k).name);
        fullTime = M(:,1)-M(1,1);
        fullAngle = deg2rad(M(:,2));
        keep = fullTime >= fitStartSeconds;
        assert(nnz(keep)>=5,'Fit window too short in %s',files(k).name);
        start = fullTime(find(keep,1));
        runs(end+1) = struct('t',fullTime(keep)-start,'y',fullAngle(keep), ...
            'x',positionSign*x,'fullTime',fullTime,'fullAngle',fullAngle,'start',start);
    end
    assert(numel(unique([runs.x]))>=2, ...
        'Select an extracted folder with at least two positions, e.g. Forsog_1.-76.5mm.csv and Forsog_1.0mm.csv.');
    % Select a starting frequency before refining decay rate and frequency.
    frequencies = 0.5:0.25:25;
    [decay,freq] = ndgrid([0.3 0.8 1.5 2.5 4],frequencies);
    cost = arrayfun(@(d,w) releaseLoss(log([d,w]),runs),decay,freq);
    [~,i] = min(cost(:));
    p = fminsearch(@(q) releaseLoss(q,runs),log([decay(i),freq(i)]), ...
        optimset('TolX',1e-8,'TolFun',1e-9));
    [sse,beta] = releaseLoss(p,runs);
    d = exp(p(1)); w = exp(p(2));
    a43 = -(d^2+w^2);
    a41 = -a43*beta(2);
    a44 = -2*d;
    kb = 0.05690; R = 0.9; P = 0.0025; mb = 5.54; Bx = 267.78;
    a22 = -(Bx+4*pi^2*kb^2/(P^2*R))/mb;
    A = [0 1 0 0; 0 a22 0 0; 0 0 0 1; a41 0 a43 a44];
    disp('Estimated A'); disp(A);
    n = sum(arrayfun(@(r) numel(r.t),runs));
    fprintf('%d releases, fit-window angle RMSE %.3f degrees\n',numel(runs),rad2deg(sqrt(sse/n)));
    fprintf('Zero-position equilibrium in sensor coordinates: %.2f degrees\n',rad2deg(beta(1)));
    assert(a41 > 0, 'Expected positive A(4,1) for right-positive x and clockwise-positive theta.');
    fit.Io = 9.81*mb/a41;fprintf('I_0 = %.6g kg m^2\n', fit.Io);
    fit.Btheta = -a44*fit.Io; fprintf('B_theta = %.6g N·m·s/rad\n', fit.Btheta);
    fit.massMoment = a43*fit.Io/9.81; % mb*yb + mp*yp in kg*m
    fit.angleOffsetDeg = rad2deg(beta(1));
    fit.rmseDeg = rad2deg(sqrt(sse/n));
    fit.numReleases = numel(runs);
    plotReleaseFits(runs,positionSign,d,w,beta);
end

function plotReleaseFits(runs,positionSign,d,w,beta)
    nominalMM = 1000*[runs.x]/positionSign;
    positions = unique(nominalMM);
    figure('Name','Pendulum angle fits');
    angles = tiledlayout('flow');
    title(angles,'Measured and fitted sensor angles');
    xlabel(angles,'Time since recording start (s)'); ylabel(angles,'Sensor angle (deg)');
    figure('Name','Pendulum angle residuals');
    errors = tiledlayout('flow');
    title(errors,'Measured minus fitted angle');
    xlabel(errors,'Time since recording start (s)'); ylabel(errors,'Angle error (deg)');
    for pos = positions
        ax = nexttile(angles); hold(ax,'on'); grid(ax,'on');
        er = nexttile(errors); hold(er,'on'); grid(er,'on');
        ids = find(nominalMM==pos); colors = lines(numel(ids));
        sumSquares = 0; count = 0;
        for j = 1:numel(ids)
            r = runs(ids(j)); t = r.t;
            F = exp(-d*t).*[cos(w*t),sin(w*t)];
            equilibrium = beta(1)+beta(2)*r.x;
            yhat = equilibrium + F*(F\(r.y-equilibrium));
            residual = rad2deg(r.y-yhat);
            measured = plot(ax,r.fullTime,rad2deg(r.fullAngle),'.','Color',colors(j,:));
            fitted = plot(ax,t+r.start,rad2deg(yhat),'-','Color',colors(j,:),'LineWidth',1.3);
            plot(er,t+r.start,residual,'Color',colors(j,:));
            sumSquares = sumSquares + sum(residual.^2); count = count + numel(t);
        end
        if pos==positions(1)
            legend(ax,[measured fitted],{'Measured','Fitted'},'Location','best');
        end
        yline(er,0,'k:'); title(ax,sprintf('%+g mm',pos));
        title(er,sprintf('%+g mm | RMSE %.2f deg',pos,sqrt(sumSquares/count)));
    end
end

function [sse,beta] = releaseLoss(p,runs)
    % Sensor angle = offset + slope*x + exp(-d*t)*(c*cos(w*t)+s*sin(w*t)).
    % Each trace has its own transient coefficients to handle late starts.
    d = exp(p(1)); w = exp(p(2));
    H = cell(numel(runs),1); Y = H;
    for k = 1:numel(runs)
        t = runs(k).t;
        F = exp(-d*t).*[cos(w*t),sin(w*t)];
        % Remove the two trial-specific transient columns by QR projection.
        [Q,~] = qr(F,0);
        cols = ones(size(t))*[1,runs(k).x];
        H{k} = cols-Q*(Q'*cols);
        y = runs(k).y;
        Y{k} = y-Q*(Q'*y);
    end
    H = vertcat(H{:}); Y = vertcat(Y{:});
    beta = H\Y;
    sse = sum((Y-H*beta).^2);
end


