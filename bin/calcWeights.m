function w = calcWeights(up, yp, param)
    Hu = haenkel(param.udata, param.l, param.nu);
    Hy = haenkel(param.ydata, param.l, param.ny);

    Hup = Hu(1:param.p, :);
    Hyp = Hy(1:param.p, :);
    Hp = [Hup; Hyp];
    
    w = zeros(param.NrCol,1);

    for i = 1: size(Hu,2)
        w(i) = norm([up;yp]-Hp(:,i));
    end
    w = w.^param.alpha;
    w = (param.LambdaWeight*w/norm(w) + param.gWeight*ones(param.NrCol,1));
end