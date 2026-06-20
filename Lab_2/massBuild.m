function [massMat] = massBuild(Nodes, Nelem, xcoord, elem, BasisCoeffA, BasisCoeffB, L)
    massMat = zeros(Nodes, Nodes);
    
    for i = 1:1:Nelem

        node1 = elem(1,i);
        node2 = elem(2,i);
        
        x1 = xcoord(node1);
        x2 = xcoord(node2);

        h = x2-x1;

        Mat_loc = zeros(2,2);

        % Construction of the mass matrix, approximating each element using
        % trapezoidal method.

        for j =1:2

            Aj = BasisCoeffA(j,i);
            Bj = BasisCoeffB(j,i);

            for k = 1:2

            Ak = BasisCoeffA(k,i);
            Bk = BasisCoeffB(k,i);

            % This is the function used in the trapezoidal method, which is
            % the one defined in the integral 

            g = @(x) (Aj.*x+Bj).*(Ak.*x+Bk);

            Mat_loc(j,k) = L(i) * (h/2) * (g(x1) + g(x2));

            end
        end

        % Update of the mass matrix
        massMat([node1, node2], [node1, node2]) = massMat([node1, node2], ...
            [node1, node2]) + Mat_loc;

    end
end
