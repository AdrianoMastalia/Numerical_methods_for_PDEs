function [sysMat, rhs] = imposeBC(Nelem, Nodes, triang, coord, NDir, ...
    DirNod, DirVal, sysMat, rhs)

    % Now we use Dirichlet boundary conditions with the penalty method
    R_max = 1e15;
    
    for i = 1:NDir
        idx = DirNod(i);
        val = DirVal(i);
        
        % We put the penalty where we have a Dirichlet node on the diagonal
        % of the stiffness matrix
        sysMat(idx, idx) = R_max;
        
        % update the right hand side
        rhs(idx) = R_max * val;
    end

end