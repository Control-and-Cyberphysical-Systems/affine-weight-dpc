clc
clear
close all

addpath('C:\Casadi')
import casadi.*

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'bin')));
addpath(genpath(fullfile(projectRoot, 'bincontrol')));

% Colors for plots
redRGB = [213 94 0]/255; 
orangeRGB = [230 159 0]/255; 

%% Tuned parameters for alpha = 1
WeightDPCparam.p = 5;
WeightDPCparam.f = 15;
WeightDPCparam.lambdasigma = 1e4;
WeightDPCparam.LambdaWeight = 600;
WeightDPCparam.gWeight = 1.1;
AffineWeightDPCparam.lambdaU = 1;
AffineWeightDPCparam.lambdaY = 1;
WeightDPCparam.alpha = 1;
WeightDPCparam.projFlag = 0;

AffineWeightDPCparam.p = 5;
AffineWeightDPCparam.f = 15; 
AffineWeightDPCparam.lambdasigma = 1e4; 
AffineWeightDPCparam.LambdaWeight = 3500; 
AffineWeightDPCparam.gWeight = 1.1; 
AffineWeightDPCparam.lambdaU = 0.2;
AffineWeightDPCparam.lambdaY = 0.8;
AffineWeightDPCparam.alpha = 1; 
AffineWeightDPCparam.projFlag = 3;

%% Controllers set-up
params = {WeightDPCparam, AffineWeightDPCparam};
solverFunctions = {@solverWeightDPC, @solverAffineWeightDPC};
controllerFunctions = {@WeightDPC, @AffineWeightDPC};
controllerNames = {'weight-DPC', 'affine-weight DPC'};

%% Simulate
predictedY = cell(2,1);
plannedU = cell(2,1);
trueOpenLoopY = cell(2,1);
openLoopError = cell(2,1);
rmse = zeros(2,1);

for m = 1:2
    param = setParam(params{m});
    N = param.Nt - param.f;

    % Reset the system for each controller
    xp = [1e-6; 1e-6];
    yp = repmat(1e-6, param.p, 1);
    up = repmat(1e-6, param.p, 1);

    predictedY{m} = zeros(param.f, N);
    trueOpenLoopY{m} = zeros(param.f, N);
    openLoopError{m} = zeros(param.f, N);
    plannedU{m} = zeros(param.f, N);

    makeSolver = solverFunctions{m};
    solver = makeSolver(param);
    controller = controllerFunctions{m};

    upHist = cell(1,N); ypHist = cell(1,N);

    for ti = 1:N
        weights = calcWeights(up, yp, param);
        
        [uNow, yNow] = controller(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);

        uNow = uNow(:);
        yNow = yNow(:);

        plannedU{m}(:,ti) = uNow;
        predictedY{m}(:,ti) = yNow;

        % True-system rollout using all planned inputs
        xTest = xp;
        for j = 1:param.f
            xTest = simTanks(uNow(j), xTest);
            trueOpenLoopY{m}(j,ti) = xTest(2);
        end
        openLoopError{m}(:,ti) = predictedY{m}(:,ti) - trueOpenLoopY{m}(:,ti);

        % Advance the actual system using only the first input
        xp = simTanks(uNow(1), xp);
        yActual = xp(2);

        up = [up(param.nu+1:end); uNow(1)];
        yp = [yp(param.ny+1:end); yActual];

        upHist{ti} = up;         
        ypHist{ti} = yp;
    end

    % RMSE across all iterations
    rmse(m) = sqrt(mean(openLoopError{m}(:).^2));
    fprintf('%s full-horizon RMSE = %.6f\n', controllerNames{m}, rmse(m));
end

%% Results for one iteration
iterationsToPlot = 60;

fontName = 'Times New Roman';
fontSize = 10;

fig = figure('Color', 'w', 'Units', 'pixels');
fig.Position = [100 100 400 185];

ti = iterationsToPlot;
upVec = upHist{ti};
ypVec = ypHist{ti};

horizon = 0:param.f-1; % horizon = 1:size(predictedY{1}, 1);
yref_horizon = param.yref(ti+1:ti+param.f);

subplot(1,1,1);
hold on;
plot(horizon, yref_horizon, ':k', 'LineWidth', 2);
plot(horizon, predictedY{1}(:,ti), '--', 'LineWidth', 2, 'Color', orangeRGB);
plot(horizon, trueOpenLoopY{1}(:,ti), '-', 'LineWidth', 2, 'Color', orangeRGB);
plot(horizon, predictedY{2}(:,ti), '--', 'LineWidth', 2, 'Color', redRGB);
plot(horizon, trueOpenLoopY{2}(:,ti), '-', 'LineWidth', 2, 'Color', redRGB);
grid on;

ax = gca;
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
ax.FontName = fontName;
ax.FontSize = fontSize;
ax.LineWidth = 0.8;
ax.Box = 'on';
ax.BoxStyle = 'full';

xlim([0 param.f-1]);

xlabel('Step in prediction horizon', ...
'FontName', fontName, 'FontSize', fontSize, 'Color', 'k');
ylabel('Output', ...
'FontName', fontName, 'FontSize', fontSize, 'Color', 'k');
lgd = legend({'reference', ...
    'wt-DPC pred.', ...
    'wt-DPC true', ...
    'aff‑wt DPC pred.', ...
    'aff‑wt DPC true'}, ...
    'Location', 'best', 'Box', 'off', ...
    'FontName', fontName, 'FontSize', fontSize);
lgd.TextColor = 'k';

% exportgraphics(fig, 'ol-pred_error.pdf', 'ContentType', 'vector');