function stabMat = stabBuild(Nelem, Nodes, triang, Bloc, Cloc, Area, delta)

    stabMat = zeros(Nodes, Nodes);
    
    bx = 1;
    by = 3;
    
    for i = 1:Nelem
        nodes = triang(i, :);

        beta_grad = bx * Bloc(:,i) + by * Cloc(:,i); 
        
        for j = 1:3    
            for k = 1:3 
  
                val = delta * beta_grad(k) * beta_grad(j) * Area(i);
 
                row = nodes(k);
                col = nodes(j);
                stabMat(row, col) = stabMat(row, col) + val;
            end
        end
    end
end