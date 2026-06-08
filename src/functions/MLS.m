function Pf_MLS = MLS(epoints, stencil, rhs, rbf, ep,degree, regularization, solver)
    
    % Constructing Vandermond-like matrix;
    n = size(stencil,1);
    P = VandermondMatrix(stencil, epoints, degree);

    DM = pdist2(epoints, stencil);
    
    % Compute the weight matrix W using the RBF function plus possible
    % regularization values
    W = diag(rbf(ep, DM)) + regularization * eye(n);

    if strcmp(solver, 'normal')
        c = (P' * W * P) \ (P' * W * rhs); % Solve the normal equation
    elseif strcmp(solver, 'qr')
        [Q,R] = qr(sqrt(W)*P); 
        c = R\(Q'*sqrt(W)*rhs);
    end

    % Return the first coefficient
    Pf_MLS = c(1);

end