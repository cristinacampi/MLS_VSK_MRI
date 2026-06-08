function Pf_MLS = MLSStable(epoints, stencil, rhs, rbf, ep,degree, regularization)
    
    % Constructing Vandermond-like matrix;
    n = size(stencil,1);
    P = VandermondMatrix(stencil, epoints, degree);

    DM = pdist2(epoints, stencil);
    
    % Compute the weight matrix W using the RBF function
    W = diag(rbf(ep, DM)); W = W + regularization*eye(n);

    % Solve fthe normal equation using QR factorization
    [Q,R] = qr(sqrt(W)*P); 
    c = R\(Q'*sqrt(W)*rhs);
    
    % Return the first coefficient
    Pf_MLS = c(1);

end 