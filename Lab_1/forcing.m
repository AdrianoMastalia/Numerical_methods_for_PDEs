function [rhs] = forcing(Nodes, Nelem, xcoord, elem, ffunc)

    rhs = zeros(Nodes,1);
    for k=1:1:Nelem

        %these are the indexes of starting and endpoints of the element
        node_1 = elem(1,k); 
        node_2 = elem(2,k);
        
        %these are the coordinates of the nodes in the element
        x1 = xcoord(node_1); 
        x2 = xcoord(node_2);

        %in the following, we apply trapezoid method to calculate rhs in 
        %i-th position
        rhs(node_1) = rhs(node_1) + (x2-x1)/2 * ffunc(x1); 
        rhs(node_2) = rhs(node_2) + (x2-x1)/2 * ffunc(x2);

    end
