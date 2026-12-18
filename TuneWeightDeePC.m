clc
clear 
close all

addpath('C:\Casadi')
import casadi.*

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'bin')));
addpath(genpath(fullfile(projectRoot, 'bincontrol')));

%% Hyperparameter grid
alpha = 1;

projFlag = 0; 
% 0: standard
% 1-2-3: PI-PIperp-weighted combination of PI and PIperp (robust)
% 4: direct trajectory-specific regularization effect
% 5-6-7: PI-PIperp-weighted combination of PI and PIperp

pvec = 5; % fixed
fvec = 15; % fixed

lambdasigmavec = logspace(3, 4, 2); % logspace(2, 6, 5);
LambdaWeightvec = [500:100:5000];
gWeightvec = [1e-3 1e-2 1e-1:1e-1:4.1];

iter = numel(gWeightvec) * numel(lambdasigmavec) ...
     * numel(LambdaWeightvec);

%% Store results
results = [];
bestCost = inf;
count = 0;
for p = pvec
    for f = fvec
        for lambdasigma = lambdasigmavec
            for LambdaWeight = LambdaWeightvec
                for gWeight = gWeightvec
                    count = count + 1;
                    disp(['Weight-DPC: ', + num2str(count), '/',+ num2str(iter)])
                    WeightDPCparam.p = p;
                    WeightDPCparam.f = f;
                    WeightDPCparam.lambdasigma = lambdasigma;
                    WeightDPCparam.LambdaWeight = LambdaWeight;
                    WeightDPCparam.gWeight = gWeight;
                    WeightDPCparam.alpha = alpha;
                    WeightDPCparam.projFlag = projFlag;
                    param = setParam(WeightDPCparam);

                    fprintf('p = %d\n', p);
                    fprintf('f = %d\n', f);
                    fprintf('lambdasigma = %.1f\n', lambdasigma);
                    fprintf('lambdaW = %.1f\n', LambdaWeight);
                    fprintf('lambda g = %.4f\n', gWeight);
                    fprintf('alpha = %d\n', alpha);
                    fprintf('projFlag = %d\n', projFlag);
                    fprintf('best cost = %.1f\n', bestCost);

                    % Initialize system
                    leq0 = 1e-6;
                    xp = [leq0;leq0];
                    yp = repmat(leq0,param.p,1);
                    up = repmat(leq0,param.p,1);
                    usol = zeros(param.Nt*param.nu,1);
                    ysol = zeros(param.Nt*param.ny,1);
                    Jsol = zeros(param.Nt,1);
                    gsol = zeros(param.NrCol,param.Nt);

                    solver = solverWeightDPC(param);

                    % Receding-horizon simulation
                    for ti = 1:param.Nt-param.f
                        weights = calcWeights(up,yp,param);
                        [uopt, yopt, gsol(:,ti)] = WeightDPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
                        % Apply the first input
                        usol(ti) = uopt(1);
                        % Simulate one system step
                        xp = simTanks(usol(ti),xp);
                        ysol(ti) = xp(2);        
                        % Update past IO histories
                        up = [up(param.nu+1:end);usol(ti)];
                        yp = [yp(param.ny+1:end);ysol(ti)];
                        % Stage cost
                        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                        if sum(Jsol)>bestCost
                            break
                        end
                    end
                    CostWeightDPC = sum(Jsol);
                    fprintf('Current accumulated cost = %.1f\n', CostWeightDPC);
                    if CostWeightDPC < bestCost
                        bestCost = CostWeightDPC;
                        bestParam.p = p;
                        bestParam.f = f;
                        bestParam.lambdasigma = lambdasigma;
                        bestParam.LambdaWeight = LambdaWeight;
                        bestParam.gWeight = gWeight;
                        bestParam.alpha = alpha;
                        bestParam.projFlag = projFlag;
                        fprintf('\nNEW BEST:\n');
                        fprintf('cost = %.4f\n\n', bestCost);
                    end
                end
            end
        end
    end
end

%% Display best hyperparameters
disp('-----------------------------------')
disp('Best Hyperparameters:')
disp(bestParam)
disp(['Best Cost = ', num2str(bestCost)])

% -----------------------------------
% Best Hyperparameters:
% p: 5
% f: 15
% lambdasigma: 10000
% LambdaWeight: 600
% gWeight: 1.1000
% lambdaU: 1
% lambdaY: 1
% alpha: 1
% projFlag: 0
% Best Cost = 84.2299