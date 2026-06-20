function stiffMat=stiffBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,D)

%This function generates the stiffness matrix given the local basis
%coefficients. StiffMat is a Nodes x Nodes matrix containing the scalar
%products of the elements of the basis

    stiffMat = zeros(Nodes, Nodes);

    for i = 1:Nelem

        %as before, get the IDs of the nodes of the element

        nodes = triang(i, :); 

        %we start by calculating the local matrix, containing the scalar
        %products of the basis functions phi_j and phi_k, associated to the
        %nodes j and k of the i-th element

        local_matrix = zeros(3, 3);
        for j = 1:3
            for k = 1:3

                %calculation of the scalar product between the weak
                %gradients

                %If there are diffusion values, here we need to compute 
                
                %local_matrix(j,k) = Diff * Area(i) * grad_dot_product;

                grad_dot_product = Bloc(j,i) * Bloc(k,i) + Cloc(j,i) * Cloc(k,i);
                local_matrix(j,k) = D * Area(i) * grad_dot_product;
            end
        end

        %now, we put the values of this scalar product in the global matrix
        %we have to be careful to put the scalar product in the right
        %position in such matrix, otherwise the method will not work

        for j = 1:3
            row_index = nodes(j);
            for k = 1:3
                column_index = nodes(k);
                
                stiffMat(row_index, column_index) = ...
                    stiffMat(row_index, column_index) + local_matrix(j,k);
            end
        end
    end

end