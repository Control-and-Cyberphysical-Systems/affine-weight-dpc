clc
clear
close all

addpath('C:\Casadi')
import casadi.*

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'bin')));
addpath(genpath(fullfile(projectRoot, 'bincontrol')));

tic;

%% Hyperparameter grid
alphavec = 1:1:10;

projFlag = 3;
% 0: standard
% 1-2-3: PI-PIperp-weighted combination of PI and PIperp (robust)
% 4: direct trajectory-specific regularization effect
% 5-6-7: PI-PIperp-weighted combination of PI and PIperp
lambdaUvec = 0:0.1:1;
% lambdaYvec = 1 - lambdaUvec;

pvec = 5; % fixed
fvec = 15; % fixed

lambdasigmavec = logspace(3, 4, 2); % logspace(2, 6, 5);
LambdaWeightvec = [500:500:5000];
gWeightvec = [1e-3 1e-2 1e-1:1e-1:4.1];

iter = numel(gWeightvec) * numel(lambdasigmavec) ...
     * numel(LambdaWeightvec) * numel(lambdaUvec) ...
     * numel(alphavec);

%% Store results
% bestCost = inf;
% bestParam = struct();
bestPerLambdaU = struct('lambdaU', {}, 'bestCost', {}, 'bestParam', {});
% bestPerAlpha = struct('alpha', {}, 'bestCost', {}, 'bestParam', {});
count = 0;

for lambdaU = lambdaUvec
    lambdaY = 1 - lambdaU;
    bestCost = inf;
    bestParam = struct();
    for alpha = alphavec
        for p = pvec
            for f = fvec
                for lambdasigma = lambdasigmavec
                    for LambdaWeight = LambdaWeightvec
                        for gWeight = gWeightvec
                            count = count + 1;
                            disp(['Affine Weight-DPC: ', num2str(count), '/', num2str(iter)])
                            AffineWeightDPCparam.p = p;
                            AffineWeightDPCparam.f = f;
                            AffineWeightDPCparam.lambdasigma = lambdasigma;
                            AffineWeightDPCparam.LambdaWeight = LambdaWeight;
                            AffineWeightDPCparam.gWeight = gWeight;
                            AffineWeightDPCparam.lambdaU = lambdaU;
                            AffineWeightDPCparam.lambdaY = lambdaY;
                            AffineWeightDPCparam.alpha = alpha;
                            AffineWeightDPCparam.projFlag = projFlag;
                            param = setParam(AffineWeightDPCparam);
       
                            fprintf('p = %d\n', p);
                            fprintf('f = %d\n', f);
                            fprintf('lambdasigma = %.1f\n', lambdasigma);
                            fprintf('lambdaW = %.1f\n', LambdaWeight);
                            fprintf('lambda g = %.4f\n', gWeight);
                            fprintf('lambdaU = %.4f\n', lambdaU);
                            fprintf('lambdaY = %.4f\n', lambdaY);
                            fprintf('alpha = %d\n', alpha);
                            fprintf('projFlag = %d\n', projFlag);
                            fprintf('best cost = %.1f\n', bestCost);
                            
                            % Initialize system 
                            leq0 = 1e-6;
                            xp = [leq0; leq0];
                            yp = repmat(leq0, param.p, 1);
                            up = repmat(leq0, param.p, 1);
                            usol = zeros(param.Nt * param.nu, 1);
                            ysol = zeros(param.Nt * param.ny, 1);
                            Jsol = zeros(param.Nt, 1);
                            gsol = zeros(param.NrCol, param.Nt);
    
                            solver = solverAffineWeightDPC(param);
        
                            % Receding-horizon simulation
                            for ti = 1:param.Nt-param.f
                                weights = calcWeights(up, yp, param);
                                [uopt, yopt, gsol(:,ti)] = AffineWeightDPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
                                % Apply the first input
                                usol(ti) = uopt(1);
                                % Simulate one system step
                                xp = simTanks(usol(ti), xp);
                                ysol(ti) = xp(2);
                                % Update past IO histories
                                up = [up(param.nu+1:end); usol(ti)];
                                yp = [yp(param.ny+1:end); ysol(ti)];
                                % Stage cost
                                Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2 * param.Q(1,1) + usol(ti)^2 * param.R(1,1);
                                if sum(Jsol(1:ti))>bestCost
                                    break
                                end
                            end
                            CostAffineWeightDPC = sum(Jsol);
                            fprintf('Current accumulated cost = %.1f\n', CostAffineWeightDPC);
                            if CostAffineWeightDPC < bestCost
                                bestCost = CostAffineWeightDPC;
                                bestParam.p = p;
                                bestParam.f = f;
                                bestParam.lambdasigma = lambdasigma;
                                bestParam.LambdaWeight = LambdaWeight;
                                bestParam.gWeight = gWeight;
                                bestParam.lambdaU = lambdaU;
                                bestParam.lambdaY = lambdaY;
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
        bestPerLambdaU(end+1).lambdaU = lambdaU;      
        bestPerLambdaU(end).bestCost = bestCost;
        bestPerLambdaU(end).bestParam = bestParam;
    end
    fprintf('\nFinished lambdaU = %.4f; best cost = %.4f\n', ...
        lambdaU, bestCost);
end

%% Display best hyperparameters
disp('-----------------------------------')
disp('Best Hyperparameters:')
disp(bestParam)
disp(['Best Cost = ', num2str(bestCost)])

% Save results
save('results/bestPerLambdaU.mat', 'bestPerLambdaU');

elapsed = toc;          
fprintf('Total runtime: %.2f seconds (%.2f minutes)\n', ...
    elapsed, elapsed/60);