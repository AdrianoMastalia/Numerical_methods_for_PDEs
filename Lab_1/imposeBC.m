function [stiffMat, rhs] = imposeBC(NDir, DirNod, DirVal, stiffMat, rhs)
    
    %set up the pensalty as the inverse of the machine precision
    penalty = 1/eps;

    for i = 1:NDir
        Dir_Node_Id = DirNod(i);
        
        %let us change the diagonal value in the stiffness matrix on the
        %diagonal associated to the dirichlet node
        stiffMat(Dir_Node_Id, Dir_Node_Id) = penalty;
        
        %we now modify the value of the right hand side of the equation
        rhs(Dir_Node_Id) = penalty * DirVal(i);

    end
    
end