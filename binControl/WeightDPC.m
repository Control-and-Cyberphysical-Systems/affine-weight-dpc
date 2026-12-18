function [uopt,yopt, gopt] = WeightDPC(solver, yref, up, yp, weights, param)
    lbu = [-inf*ones(param.NrCol, 1); param.umin*ones(param.f, 1); param.ymin*ones(param.f, 1);-inf*ones(param.p, 1)];  
    ubu = [inf*ones(param.NrCol, 1);   param.umax*ones(param.f, 1);  param.ymax*ones(param.f, 1);inf*ones(param.p, 1)];
    lbg = [zeros(2*(param.f+param.p), 1)];
    ubg = [zeros(2*(param.f+param.p), 1)];
 
    X0 = zeros(param.NrCol + 2*param.f + param.p, 1);
    output = solver('x0', X0, 'lbx', lbu, 'ubx', ubu,'lbg', lbg, 'ubg', ubg,'p', [up; yp; yref; weights]);
    
    Xopt = full(output.x);
    gopt = Xopt(1:param.Tdata - param.l+1);
    uopt = Xopt(end - 2*param.f + 1 - param.p:end - param.f - param.p);
    yopt = Xopt(end - param.f + 1 - param.p:end - param.p);
end