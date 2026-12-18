clc
clear
close all

addpath('C:\Casadi')
import casadi.*

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'bin')));
addpath(genpath(fullfile(projectRoot, 'bincontrol')));

% Colors for plots
blueRGB = [0 114 178]/255;  
greenRGB = [0 158 115]/255;

%% Plot alpha VS cost
load('results/bestPerAlpha.mat');

x = [bestPerAlpha.alpha];
y = [bestPerAlpha.bestCost];

% Plot only alpha = 1:10
idx = ismember(x, 1:10);
x = x(idx);
y = y(idx);

fontName = 'Times New Roman';
fontSize = 10;

fig = figure('Color', 'w', 'Units', 'pixels');
fig.Position = [100 100 400 120];

plot(x, y, '-', 'LineWidth', 2, 'Color', greenRGB);
hold on;
plot(x, y, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
grid on;

ax = gca;
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
ax.FontName = fontName;
ax.FontSize = fontSize;
ax.LineWidth = 0.8;

xticks(1:1:10);
xlim([1, max(x)]);

xlabel('Parameter $p$', ...
    'Interpreter', 'latex', ...
    'FontName', fontName, 'FontSize', fontSize);
ylabel('Stage cost', 'FontName', fontName, 'FontSize', fontSize);

% exportgraphics(fig, 'cumulative_cost.pdf', 'ContentType', 'vector');

%% Plot lambdaU VS cost
load("results/bestPerLambdaU.mat");

x = [bestPerLambdaU.lambdaU];
y    = [bestPerLambdaU.bestCost];

% Plot only lambdaU = 0:0.1:1
idx = ismembertol(x, 0:0.1:1, 1e-10);
x = x(idx);
y = y(idx);

fig = figure('Color', 'w', 'Units', 'pixels');
fig.Position = [100 100 400 120];

plot(x, y, '-', 'LineWidth', 2, 'Color', blueRGB);
hold on;
plot(x, y, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
grid on;

ax = gca;
ax.Color = 'w';
ax.XColor = 'k';
ax.YColor = 'k';
ax.FontName = fontName;
ax.FontSize = fontSize;
ax.LineWidth = 0.8;
ax.YScale = 'log';

xticks(0:0.1:1);
xlim([min(x) 1]);
yticks([100 1000]);
yticklabels({'10^2', '10^3'});
ylim([50 2500]);

xlabel('Parameter $\lambda_u\;(\lambda_y = 1 - \lambda_u)$', ...
    'Interpreter', 'latex', ...
    'FontName', fontName, 'FontSize', fontSize, 'Color', 'k');
ylabel('Stage cost',...
    'FontName', fontName, 'FontSize', fontSize, 'Color', 'k');

% exportgraphics(fig, 'cost_vs_lambdaU.pdf', 'ContentType', 'vector');