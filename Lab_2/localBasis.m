function [BasisCoefA, BasisCoefB] = localBasis(Nelem,xcoord,elem)

    % Here, we calculate the derivatives of the function f, according to
    % the formula seen in the theory
    BasisCoefA = zeros(2,Nelem);
    BasisCoefB = zeros(2,Nelem);

    for i = 1:1:Nelem
        
        % Find the IDs of the nodes
        node_1 = elem(1,i);
        node_2 = elem(2,i);
        
        %Get coordinates associated to the IDs
        x1 = xcoord(node_1);
        x2 = xcoord(node_2);

        %Calculate derivative of the basis function phi
        BasisCoefA(1,i) = -1/(x2-x1);
        BasisCoefA(2,i) = 1/(x2-x1);

        BasisCoefB(1,i) = x2/(x2-x1);
        BasisCoefB(2,i) = -x1/(x2-x1);
       
    end
    
end