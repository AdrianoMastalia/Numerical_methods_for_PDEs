function [Aloc, Bloc,Cloc,Area]=localBasis(Nelem,triang,coord)

%Aloc, Bloc and Cloc are 3 x Nelem matrices, containing the coefficients of
%Lagrange polynomials, we have that Bloc and Cloc contain the weak
%gradients of the basis functions, will be used to compute the stiffness
%matrix. Area is a vector containing the area of each element, used to
%compute the forcing terms with trapezoidal rule
    
    Aloc = zeros(3, Nelem);
    Bloc = zeros(3, Nelem);
    Cloc = zeros(3, Nelem);
    Area = zeros(1, Nelem);
    
    %V is the Vandermonde matrix, used to calculate the coefficients of 
    %Lagrange polynomials associated to each element. 

    V = ones(3,3);
    
    for i = 1:Nelem
        
        %Get the nodes of the element, and their coordinates
        nodes = triang(i,:);
        x = coord(nodes,1);
        y = coord(nodes,2);
        
        %Build Vandermonde matrix
        V(:,2) = x;
        V(:,3) = y;
        
        %Calculate area of the element
        Area(i) = 0.5 * abs(det(V));

        %C contains, in each row, the coefficients of the degree one
        %polynomials
        C = V \ eye(3);
        
        %Construct the three matrices Aloc, Bloc, Cloc
        Aloc(:,i) = C(1, :);
        Bloc(:,i) = C(2,:);
        Cloc(:,i) = C(3,:);

    end 
end