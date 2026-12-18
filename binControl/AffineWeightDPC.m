function [uopt, yopt, gopt] = AffineWeightDPC(solver, yref, up, yp, weights, param)
    if param.projFlag == 4
        nX = 2*param.f + param.p;
        lb = [param.umin*ones(param.f, 1); 
              param.ymin*ones(param.f, 1); 
              -inf*ones(param.p, 1)];
        ub = [param.umax*ones(param.f, 1);
              param.ymax*ones(param.f, 1); 
              inf*ones(param.p, 1)];
        lbg = []; ubg = [];
        X0 = zeros(nX, 1);
    else
        nX = param.NrCol + 2*param.f + param.p;
        lb = [-inf*ones(param.NrCol, 1); 
              param.umin*ones(param.f, 1); 
              param.ymin*ones(param.f, 1); 
              -inf*ones(param.p, 1)];
        ub = [inf*ones(param.NrCol, 1); 
              param.umax*ones(param.f, 1); 
              param.ymax*ones(param.f, 1); 
              inf*ones(param.p, 1)];
        lbg = zeros(2*(param.f+param.p) + 1, 1);
        ubg = zeros(2*(param.f+param.p) + 1, 1);
        X0 = zeros(nX, 1);
    end
    
    p_vec = [up(:); yp(:); yref(:); weights(:)];
    sol = solver('x0', X0, 'lbx', lb, 'ubx', ub, 'lbg', lbg, 'ubg', ubg, 'p', p_vec);
    Xopt = full(sol.x);
    
    if param.projFlag == 4
        uopt = Xopt(1:param.f);
        yopt = Xopt(param.f+1:2*param.f);
        gopt = zeros(param.NrCol, 1);
    else
        uopt = Xopt(param.NrCol+1:param.NrCol+param.f);
        yopt = Xopt(param.NrCol+param.f+1:param.NrCol+2*param.f);
        gopt = Xopt(1:param.NrCol);
    end
end