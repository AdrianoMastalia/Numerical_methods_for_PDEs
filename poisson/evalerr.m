function errL2 = evalerr(Nelem, triang, coord, Area, uh, u_real)
    
    total_integral = 0;

    for i = 1:Nelem
        
        %get nodes IDs
        nodes = triang(i, :);
        
        %get coordinates of the nodes
        x = coord(nodes, 1);
        y = coord(nodes, 2);
       
        %calculation of the values of the exact solution at the nodes
        u_exact= [u_real(x(1), y(1)); ...
                            u_real(x(2), y(2)); ...
                            u_real(x(3), y(3))];
        
        %Calculation the integral via trapezoidal method
        diff_sq = (uh(nodes) - u_exact).^2;
        element_integral = (Area(i) / 3) * sum(diff_sq);
        
        %Calculation of total error
        total_integral = total_integral + element_integral;
    end

    errL2 = sqrt(total_integral);
    
end