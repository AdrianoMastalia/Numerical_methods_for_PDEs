function [err] = evalErr(Nelem, xcoord, elem, uh, ureal)

    sum_err = 0;
    
    for k = 1:Nelem
        
        node_1 = elem(1, k);
        node_2 = elem(2, k);

        x1 = xcoord(node_1);
        x2 = xcoord(node_2);

        h = x2 - x1;
        
        % calculation of the error with the trapezoidal method
        % Observe that uh is a vector containing in the node_i-th position 
        % the value of the approximated solution at the i-th node.
        
        err_1 = (ureal(x1) - uh(node_1))^2;
        err_2 = (ureal(x2) - uh(node_2))^2;
        sum_err = sum_err + (h / 2) * (err_1 + err_2);
    end

    err = sqrt(sum_err);

end