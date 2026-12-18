function solver = solverAffineWeightDPC(param)
    Hu = haenkel(param.udata, param.l, param.nu);
    Hy = haenkel(param.ydata, param.l, param.ny);
    H  = [Hu; Hy];
    
    N = size(H, 2);
    Hup = Hu(1:param.p*param.nu, :);
    Huf = Hu(param.p*param.nu + 1:end, :);
    Hyp = Hy(1:param.p*param.ny, :);
    Hyf = Hy(param.p*param.ny + 1:end, :);
    
    p = casadi.MX.sym('p', 2*param.p + param.f + N, 1);
    uf = casadi.MX.sym('uf', param.f, 1);
    yf = casadi.MX.sym('yf', param.f, 1);
    g = casadi.MX.sym('g', N, 1);
    sigma = casadi.MX.sym('sigma', param.p, 1);
    
    %% Constraints
    q = H*g - [p(1:param.p*param.nu);
               uf;
               p(param.p*param.nu + 1:(param.nu+param.ny)*param.p) + sigma;
               yf];
    % Affine constraint
    q = [q; sum1(g)-1];
    
    %% Reference and weights
    yref = p(2*param.p + 1:2*param.p + param.f);
    lambda = p(2*param.p + param.f + 1:end);
    Lambda = diag(lambda);
    sqrtLambda = diag(sqrt(lambda));
    invSqrtLambda = diag(1 ./ sqrt(lambda));
    invLambda = diag(1 ./ lambda);

    Zaff = [ones(1, N); Hup; Hyp; Huf];
    Z_w = Zaff * invSqrtLambda;
    
    %% Regularization terms
    % 1. Standard quadratic regularizer
    if param.projFlag == 0
        reg = g' * Lambda * g;
        
    % 2. PI and PIperp and combination (robust)
    elseif param.projFlag == 1 || param.projFlag == 2 || param.projFlag == 3
        % Orthonormal row-space basis
        [~, S, V] = svd(Zaff, 'econ');
        singularValues = diag(S);
        tol = max(size(Zaff)) * eps(max(singularValues));
        r = sum(singularValues > tol);
        Rbasis = V(:, 1:r)';

        weightedGram = Rbasis * invLambda * Rbasis';
        d = Rbasis * g;
        t = weightedGram \ d;
    
        regPI = d' * t;
        regPIperp = g' * Lambda * g - regPI;
    
        if param.projFlag == 1
            reg = regPI;
        elseif param.projFlag == 2
            reg = regPIperp;
        elseif param.projFlag == 3
            reg = param.lambdaU * regPI + param.lambdaY * regPIperp;
        end

    % 3. Trajectory-specific effect
    elseif param.projFlag == 4
        % xi = p(1:(param.nu + param.ny)*param.p); % xi = [up; yp]
        upSym = p(1:param.p); ypSym = p(param.p+1:2*param.p);
        xi = [upSym; ypSym];
        xi_aff = [1; xi];
        z_aff = [xi_aff; uf];

        % Full weighted matrices
        Waff = [ones(1, N); Hup; Hyp];
        W_w = Waff * invSqrtLambda;
        Uf_w = Huf * invSqrtLambda;
        Yf_w = Hyf * invSqrtLambda;

        % ALS estimates
        gramZ = Z_w * Z_w'; gramW = W_w * W_w';
        coeffY = Z_w' * (gramZ \ z_aff); coeffU = W_w' * (gramW \ xi_aff);
        yhat_ALS = Yf_w * coeffY; uhat_ALS = Uf_w * coeffU;

        % Weighting matrices
        Pz = Z_w' * (gramZ \ Z_w); Pw = W_w' * (gramW \ W_w);
        Ey = Yf_w - Yf_w * Pz;  Eu = Uf_w - Uf_w * Pw;
        % Q_reg = inv(Ey * Ey');
        % R_reg = inv(Eu * Eu');
        % Q_xi = inv(W_w * W_w');
        Q_reg = (Ey * Ey.') \ eye(size(Ey,1));
        R_reg = (Eu * Eu.') \ eye(size(Eu,1));
        Q_xi = (W_w * W_w.') \ eye(size(W_w,1));

        reg = param.lambdaY * (yf - yhat_ALS)' * Q_reg * (yf - yhat_ALS) ...
            + param.lambdaU * (uf - uhat_ALS)' * R_reg * (uf - uhat_ALS) ...
            + param.lambdaU * xi_aff' * Q_xi * xi_aff;
    
    % 4. PI and PIperp and combination
    elseif param.projFlag == 5 || param.projFlag == 6 || param.projFlag == 7
        G = Z_w * Z_w.';                       
        G_inv  = G \ casadi.MX.eye(size(G,1)); % (Z_w*Z_w')^{-1}
        Z_w_pinv = Z_w.' * G_inv;

        if param.projFlag == 5
            reg = g' * sqrtLambda * (Z_w_pinv * Z_w) * sqrtLambda * g;
        elseif param.projFlag == 6
            reg = g' * sqrtLambda * (casadi.MX.eye(N) - Z_w_pinv * Z_w) * sqrtLambda * g;
        else
            reg = param.lambdaY * g' * sqrtLambda * ...
                (casadi.MX.eye(N) - Z_w_pinv * Z_w) * sqrtLambda * g ...
                + param.lambdaU * g' * sqrtLambda * ...
                (Z_w_pinv * Z_w) * sqrtLambda * g;
        end
    end

    %% Cost
    J = (yf - yref)' * param.Q * (yf - yref) ...
        + uf' * param.R * uf ...
        + reg ...
        + param.lambdasigma * (sigma' * sigma);

    %% Decision variables
    if param.projFlag == 4
        X = [uf; yf; sigma];
        prob = struct('f', J, 'x', X, 'p', p);
    else
        X = [g; uf; yf; sigma];
        prob = struct('f', J, 'x', X, 'g', q, 'p', p);
    end

    solver = casadi.nlpsol('solver', 'ipopt', prob, param.opts);
end