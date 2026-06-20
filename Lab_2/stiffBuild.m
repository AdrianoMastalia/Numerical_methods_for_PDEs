function [stiffMat] = stiffBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, Diff)

    stiffMat = zeros(Nodes,Nodes);
    for k = 1:Nelem

        node_1 = elem(1, k);
        node_2 = elem(2, k);
        
        % this has to be done only for non homogeneus mesh
        h = xcoord(node_2) - xcoord(node_1);
        
        % we find the coefficients in the matrix A
        dphi_neg = BasisCoefA(1, k); 
        dphi_pos = BasisCoefA(2, k); 
        
        % local matrix, used to construct the stiffness matrix associated
        % to an element
        localK = zeros(2,2);
        localK(1,1) = Diff(k) * (dphi_neg * dphi_neg) * h;
        localK(1,2) = Diff(k) * (dphi_neg * dphi_pos) * h;
        localK(2,1) = Diff(k) * (dphi_pos * dphi_neg) * h;
        localK(2,2) = Diff(k) * (dphi_pos * dphi_pos) * h;
        
        % construct the stiffness matrix here
        stiffMat(node_1, node_1) = stiffMat(node_1, node_1) + localK(1, 1);
        stiffMat(node_1, node_2) = stiffMat(node_1, node_2) + localK(1, 2);
        stiffMat(node_2, node_1) = stiffMat(node_2, node_1) + localK(2, 1);
        stiffMat(node_2, node_2) = stiffMat(node_2, node_2) + localK(2, 2);
        
    end

end