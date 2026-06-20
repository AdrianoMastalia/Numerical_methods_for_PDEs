function [stiffMat, massMat, rhs] = imposeBC(stiffMat, massMat, rhs, bc_type, NDir, DirNod, DirVal, varargin)
    
    Nodes = size(stiffMat, 1);

    switch bc_type
        case 'Dirichlet'

            % Here, we use the lifting method
            
            psi = zeros(Nodes, 1);
            psi(DirNod) = DirVal;
            
            rhs = rhs - stiffMat * psi - massMat * psi;
            
            for i = 1:NDir

                % Update stiffness matrix, because the new problem has 
                % u_psi that takes the zero value at the boundary, so we 
                % need to encode this in the problem

                stiffMat(DirNod(i), :) = 0;
                stiffMat(:, DirNod(i)) = 0;

                % Update mass Matrix

                massMat(DirNod(i), :) = 0;
                massMat(:, DirNod(i)) = 0;

                stiffMat(DirNod(i), DirNod(i)) = 1;
                rhs(DirNod(i)) = DirVal(i);
            end
            
        case 'Robin'
            
            % For Robin type BCs, gamma is the constant multiplying u at
            % the boundary, while varagin{2} is the value of the normal 
            % derivative at the boundary.

            gamma = varargin{1};
            g_Robin   = varargin{2};
            
            massMat(1, 1) = massMat(1, 1) + gamma;
            rhs(1) = rhs(1) + g_Robin(1);
    
            massMat(Nodes, Nodes) = massMat(Nodes, Nodes) + gamma;
            rhs(Nodes) = rhs(Nodes) + g_Robin(2);
            
        case 'Neumann'
            
            % varagin{1} is the value of the normal derivative of u at
            % the boundary. 

            g_Neumann = varargin{1};
            rhs(1) = rhs(1) + g_Neumann(1);
            rhs(Nodes) = rhs(Nodes) + g_Neumann(2);

    end
end