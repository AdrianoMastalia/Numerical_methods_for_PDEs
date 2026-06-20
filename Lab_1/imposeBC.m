function [stiffMat, rhs] = imposeBC(DirNod, DirVal, stiffMat, rhs)

    R_max = 1e15; 


    DirNod = DirNod(:);
    DirVal = DirVal(:);

    for i = 1:length(DirNod)
        idx = DirNod(i);
        
     
        stiffMat(idx, idx) = R_max;
        rhs(idx) = R_max * DirVal(i);
    end
end