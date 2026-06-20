function rhs = forcing(Nelem, Nodes, triang, Area, coord, force)

%rhs is a Nodes x 1 vector containing the approximations of the integrals
%on the right hand side of the qeak formulation, calculated via trapezoidal
%rule 

    rhs = zeros(Nodes, 1);
    
    for i = 1:Nelem
        nodes = triang(i, :);
        
        for j = 1:3

            %get the id of the node and its coordinates 
            node_id = nodes(j);
            x = coord(node_id, 1);
            y = coord(node_id, 2);
            
            %approximate the force by evaluating it at the point, and then
            %multiplying by a factor of 1/3 * area of the element, obtained
            %by elementary trapezoidal formula
            
            f_val = force(x, y);
            rhs(node_id) = rhs(node_id) + (Area(i) / 3) * f_val;
        end
    end