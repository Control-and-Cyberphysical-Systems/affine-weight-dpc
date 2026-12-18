function H = haenkel(data,l,n)
    T = length(data)/n;
    H = zeros(l*n,T-l+1);

    for i = 1:l
        % Extract block corresponding to time shift i-1
        % Each block row is n×(T-l+1)
        rows = (i-1)*n + (1:n);
        cols = i : i + T - l;
        H(rows, :) = reshape(data((cols-1)*n + (1:n)'), n, []); 
    end
end
