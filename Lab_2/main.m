function main()
    
    a = 0; b = 1;

    N_refinements = 5;

    h_values = zeros(N_refinements, 1);
    err_values_dirichlet = zeros(N_refinements, 1);

    err_values_neumann = zeros(N_refinements, 1);

    err_values_robin = zeros(N_refinements, 1);

    g_neumann = [-1;cos(1)-sin(1)];

    for r = 1:N_refinements
     
         Nelem = 2^r;
     
         [Nodes, NDir, xcoord, elem, DirNod, DirVal, Diff, L, source, ureal] = input_data(a, b, Nelem);
     
         [BasisCoefA, BasisCoefB] = localBasis(Nelem,xcoord,elem);
     
         stiffMat = stiffBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, Diff);
     
         massMat = massBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, BasisCoefB, L);
     
         rhs = forcing(Nodes, Nelem, xcoord, elem, source);
    
         [stiffMat, massMat, rhs] = imposeBC(stiffMat, massMat, rhs, 'Neumann', NDir, DirNod, DirVal, g_neumann);
     
         uh = (stiffMat + massMat) \ rhs;
     
         h_values(r) = (b-a)/Nelem;
         err_values_neumann(r) = evalErr(Nelem, xcoord, elem, uh, ureal);
     
     end
     
     for r = 1:N_refinements
     
         Nelem = 2^r;
     
         [Nodes, NDir, xcoord, elem, DirNod, DirVal, Diff, L, source, ureal] = input_data(a, b, Nelem);
     
         [BasisCoefA, BasisCoefB] = localBasis(Nelem,xcoord,elem);
     
         stiffMat = stiffBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, Diff);
     
         massMat = massBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, BasisCoefB, L);
     
         rhs = forcing(Nodes, Nelem, xcoord, elem, source);
     
         [stiffMat, massMat, rhs] = imposeBC(stiffMat, massMat, rhs, 'Robin', NDir, DirNod, DirVal, 1, [0;2*cos(1)]);
     
         uh = (stiffMat + massMat) \ rhs;
     
         err_values_robin(r) = evalErr(Nelem, xcoord, elem, uh, ureal);
     
     end

     for r = 1:N_refinements
    
        Nelem = 2^r;
        
        [Nodes, NDir, xcoord, elem, DirNod, DirVal, Diff, L, source, ureal] = input_data(a, b, Nelem);
        
        [BasisCoefA, BasisCoefB] = localBasis(Nelem,xcoord,elem);
        
        stiffMat = stiffBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, Diff);

        massMat = massBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, BasisCoefB, L);
        
        rhs = forcing(Nodes, Nelem, xcoord, elem, source);
    
        [stiffMat, massMat, rhs] = imposeBC(stiffMat, massMat, rhs, 'Dirichlet', NDir, DirNod, DirVal, []);

        uh = (stiffMat + massMat) \ rhs;

        err_values_dirichlet(r) = evalErr(Nelem, xcoord, elem, uh, ureal);

    end

    c_n = polyfit(log(h_values),log(err_values_neumann),1);
    c_r = polyfit(log(h_values),log(err_values_robin),1);
    c_d = polyfit(log(h_values),log(err_values_dirichlet),1);
    
    fprintf('Slope of the line Neumann type: %d \n', c_n(1));
    fprintf('Slope of the line Robin type: %d \n', c_r(1));
    fprintf('Slope of the line Dirichlet type: %d \n', c_d(1))
    y_n = polyval(c_n, log(h_values));
    y_r = polyval(c_r, log(h_values));
    y_d = polyval(c_d, log(h_values));

    figure;
    plot(log(h_values),y_n, '-*b', 'LineWidth', 2);
    hold on;
    plot(log(h_values),y_r, '-*r', 'LineWidth', 2);
    hold on;
    plot(log(h_values),y_d, '-*g', 'LineWidth', 2);
    grid on;
    xlabel('logarithm of Mesh Parameter'); ylabel('logarithm of L2 Error');
    title('Comparison of error with increments: ');
    legend('Neumann BCs','Robin BCs','Dirichlet BCs');

end
