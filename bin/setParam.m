function param = setParam(setting)
    param.p = setting.p;
    param.f = setting.f;

    if isfield(setting, 'lambdag')
    param.lambdag = setting.lambdag;
    else
        param.lambdag = 0;
    end
    
    if isfield(setting, 'lambdasigma')
        param.lambdasigma = setting.lambdasigma;
    else
        param.lambdasigma = 0;
    end

    if isfield(setting, 'selectNr')
        param.selectNr = setting.selectNr;
    else
        param.selectNr = 0;
    end

    if isfield(setting, 'LambdaWeight')
        param.LambdaWeight = setting.LambdaWeight;
    else
        param.LambdaWeight = 0;
    end

    if isfield(setting, 'gWeight')
        param.gWeight = setting.gWeight;
    else
        param.gWeight = 0;
    end

    if isfield(setting, 'lambdaU')
        param.lambdaU = setting.lambdaU;
    else
        param.lambdaU = 0;
    end

    if isfield(setting, 'lambdaY')
        param.lambdaY = setting.lambdaY;
    else
        param.lambdaY = 0;
    end

    if isfield(setting, 'alpha')
        param.alpha = setting.alpha;
    else
        param.alpha = 1;
    end

    if isfield(setting, 'projFlag')
        param.projFlag = setting.projFlag;
    else
        param.projFlag = 0;
    end

    load('IOData.mat');
    nData = 500;
    param.udata = udata(1:nData);
    param.ydata = ydata(1:nData);
    param.l = param.p+param.f; % number of columns in the data equation
    param.nu = 1;
    param.ny = 1;
    param.ymin = 0;
    param.ymax = 100;
    param.umin = 0;
    param.umax = 22;
    param.Tdata = length(param.udata)/param.nu;
    param.opts.ipopt = struct('print_level', 0, ...
        'nlp_scaling_method', 'gradient-based', ...
        'tol', 1e-6, ...
        'warm_start_init_point', 'yes', ...
        'jac_c_constant', 'yes', ...
        'jac_d_constant', 'yes', ...
        'hessian_constant', 'yes', ...
        'mehrotra_algorithm', 'yes', ...
        'max_iter', 100);
    param.opts.print_time = 0;
    param.h = 1; % sample rate
    param.L = 100*param.h;  % final time simulation
    
    param.NrCol = param.Tdata-param.l+1;
    param.Q = 1e1*eye(param.f);
    param.R = 1e-5*eye(param.f);

    param.t = 0:param.h:(param.L+param.f*param.h); % initial time vector
    param.Nt = length(param.t); % total simulation time steps

    %% Reference output
    param.yref = zeros(param.Nt,1);
    for i=1:10
        param.yref(i) = 4.5 - 4.5*cos(2*pi*(i-1)/20);
    end
    for i=11:40
        param.yref(i) = 4*cos(2*pi*(i-11)/30)+5;
    end
    for i = 41:65
        param.yref(i) = 19 - 10*cos(2*pi*(i-41)/50);
    end
    for i = 66:param.Nt
        param.yref(i) = 4*cos(2*pi*(i-66)/30)+25;
    end