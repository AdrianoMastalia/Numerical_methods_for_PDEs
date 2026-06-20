function main()
    
    % We put ourselves in the interval (0,1)
    a = 0; b = 1; 

    % This is the number of refinements of the mesh
    N_refinements = 5;

    %These vectors only keep track of the values of h and associated error
    h_values = zeros(N_refinements, 1);
    err_values = zeros(N_refinements, 1);

    for r = 1:N_refinements

        % At each step, we double the number of elements
        Nelem = 2^r; 
        
        [Nodes, NDir, xcoord, elem, DirNod, DirVal, Diff, source, ureal] = input_data(a, b, Nelem);
        
        BasisCoefA = localBasis(Nelem, xcoord, elem);
        
        stiffMat = stiffBuild(Nodes, Nelem, xcoord, elem, BasisCoefA, Diff);
        
        rhs = forcing(Nodes, Nelem, xcoord, elem, source);
        
        [stiffMat, rhs] = imposeBC(NDir, DirNod, DirVal, stiffMat, rhs);
        
        %Solve the system we have constructed using FEM method
        uh = stiffMat \ rhs;
        
        %Here, we assume the mesh is uniform.
        h_values(r) = (b-a)/Nelem;
        err_values(r) = evalErr(Nelem, xcoord, elem, uh, ureal);
        
        %This part is not needed, only to plot also the approximation and 
        %the solution on the points of the final refinement of the mesh.
    %     if r == N_refinements
    % 
    %         figure; 
    %         hold on; 
    %         grid on;
    % 
    %         plot(xcoord, uh, 'ro-', 'DisplayName', 'Solution FEM', 'LineWidth', 1.5);
    % 
    %         u_esatta_punti = ureal(xcoord); 
    %         plot(xcoord, u_esatta_punti, 'b--', 'DisplayName', 'Exact Solution (u)', 'LineWidth', 1.5);
    % 
    %         xlabel('x'); ylabel('u(x)');
    %         title(['Comparison of solutions - Number of elements = ', num2str(Nelem)]);
    %         legend('show', 'Location', 'best');
    %     end
    % 
    %     fprintf('Refinement %d: h = %f, Error = %e\n', r, h_values(r), err_values(r));
    end

    % Fitting the errors and the values of h using polyfit and polyval

    c = polyfit(log(h_values),log(err_values),1);
    fprintf('Slope of the line: %d', c(1));
    y = polyval(c, linspace(a,b,Nelem+1));
    
    figure;
    plot(linspace(a,b,Nelem+1),y, '-*b', 'LineWidth', 2);
    grid on;
    xlabel('Mesh Parameter'); ylabel('L2 Error');
    title('Comparison of error with increments: ');
    


end