function [sysMat, rhs] = imposeBC(Nelem, Nodes, triang, coord, NDir,NNeu, ...
    DirNod, NeuNod, DirVal, sysMat, rhs)
    
    % isNeu is a vector that has 1 in every position in which there is a
    % Neumann node, while it has 0 if the node is not Neumann.   
    isNeu = zeros(Nodes,1);
    for i = 1:NNeu
        isNeu(NeuNod(i)) = 1;
    end

    % Observe that the corners are counted as Dirichlet nodes, but will be
    % needed in the computation of the boundary integrals for Neumann
    % conditions, so we must track them inside the isNeu vector
     for i = 1:NDir
        idx = DirNod(i);
        x = coord(idx,1);
        y = coord(idx,2);

        if abs(x) == 1 && abs(y) == 1
            isNeu(DirNod(i)) = 1;
        end
    end
    
    for i = 1:NNeu

        % get ID of Neumann Node
        idx = NeuNod(i);
        li = 0;
        
        % for any element, we take the three nodes and check if there is an
        % edge containing the current Neumann node
        for e = 1:Nelem
            nodes_element = triang(e,1:3);
            for j = 1:3
                n_a = nodes_element(j);
                if j < 3
                    n_b = nodes_element(j+1);
                else
                    n_b = nodes_element(1);

                end

                % If there is an edge containing the current Neumann node,
                % then we calculate its length, and then compute li
                if (n_a == idx && isNeu(n_b) == 1) || (n_b == idx && isNeu(n_a) == 1)
                    xa = coord(n_a,1);
                    xb = coord(n_b,1);
                    ya = coord(n_a,2);
                    yb = coord(n_b,2);
                    li = li + 0.5 * sqrt((xa-xb)^2 + (ya-yb)^2);
                end
            end
        end
        
        xi = coord(idx,1);
        yi = coord(idx,2);

        % Evaluation of the flux at the neumann node
        b_i = -pi*sign(xi)*cos(pi*yi/2)*li;
        
        % updating the right hand side
        rhs(idx) = rhs(idx) + b_i;
    end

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