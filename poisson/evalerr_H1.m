function errH1 = evalerr_H1(Nelem, triang, coord, Area, uh, u_real, Bloc, Cloc)

    grad_x = @(x,y) pi.*cos(pi.*x).*cos(pi/2.*y);
    grad_y = @(x,y) -(pi/2).*sin(pi/2.*y).*sin(pi.*x);
    
    total_integral = 0;
    
    for i = 1:Nelem
 
        nodes = triang(i, :);
        x = coord(nodes, 1);
        y = coord(nodes, 2);
        
   
        u_exact = [u_real(x(1), y(1)); u_real(x(2), y(2)); u_real(x(3), y(3))];
        diff_sq_L2 = (uh(nodes) - u_exact).^2;
        int_L2 = (Area(i) / 3) * sum(diff_sq_L2);
        

        gh_x = Bloc(:, i)' * uh(nodes);
        gh_y = Cloc(:, i)' * uh(nodes);
        

        sum_grad_diff = 0;
        

        for j = 1:3
          
            ge_x = grad_x(x(j), y(j));
            ge_y = grad_y(x(j), y(j));
            
      
            diff_grad_sq = (gh_x - ge_x)^2 + (gh_y - ge_y)^2;
            
            sum_grad_diff = sum_grad_diff + diff_grad_sq;
        end
        
        
        int_H1_semi = (Area(i) / 3) * sum_grad_diff;
        
     
        total_integral = total_integral + int_L2 + int_H1_semi;
    end
    
    errH1 = sqrt(total_integral);
end