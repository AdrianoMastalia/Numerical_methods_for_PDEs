function massMat = massBuild(Nelem, Nodes, triang, Area)
%This function generates the mass matrix for P1 FEM elements.
%massMat is a Nodes x Nodes matrix containing the scalar
%products of the elements of the basis

    massMat = zeros(Nodes, Nodes);
    
    M_ref = [2, 1, 1; 
             1, 2, 1; 
             1, 1, 2] / 12;

    for i = 1:Nelem
        
        %as before, get the IDs of the nodes of the element
        nodes = triang(i, :); 
        
        %we start by calculating the local matrix, containing the scalar
        %products of the basis functions phi_j and phi_k, associated to the
        %nodes j and k of the i-th element
        local_matrix = zeros(3, 3);
        for j = 1:3
            for k = 1:3
                %calculation of the scalar product between the basis functions
                %For P1 elements, the integral of phi_j * phi_k over the element
                %is given by Area * M_ref(j,k)
                local_matrix(j,k) = Area(i) * M_ref(j,k);
            end
        end
        
        %now, we put the values of this scalar product in the global matrix
        %we have to be careful to put the scalar product in the right
        %position in such matrix, otherwise the method will not work
        for j = 1:3
            row_index = nodes(j);
            for k = 1:3
                column_index = nodes(k);
                
                massMat(row_index, column_index) = ...
                    massMat(row_index, column_index) + local_matrix(j,k);
            end
        end
    end
end