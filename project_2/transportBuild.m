function convMat = transportBuild(Nelem, Nodes, triang, Bloc, Cloc, Area)

    convMat = zeros(Nodes, Nodes);

    for i = 1:Nelem
        nodes = triang(i, :); 

        for j = 1:3 
            conv_term = (1 * Bloc(j,i) + 3 * Cloc(j,i)) * (Area(i) / 3);
            
            for k = 1:3 

                row = nodes(k);
                col = nodes(j);
                
                convMat(row, col) = convMat(row, col) + conv_term;
            end
        end
    end
end