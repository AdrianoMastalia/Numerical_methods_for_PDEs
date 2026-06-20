function [Nodes, NDir, xcoord, elem, DirNod, DirVal, Diff, L, source, ureal] = input_data(a, b, Nelem)

    %Source and real solution (used to test) 
    source = @(x) 3.*(cos(x)+sin(x));
    ureal = @(x) sin(x) + cos(x);

    %Function lambda: 
    lambda = @(x) 2;
    
    %xcoord contains the coordinates of each element
    Nodes = Nelem + 1;
    NDir = 2;
    xcoord = linspace(a,b,Nelem+1); 
    L = zeros(Nelem,1);
    
    %elem contains the IDs of the nodes in the mesh (1D case here)
    elem = [1:Nodes-1;2:Nodes];
    
    %These are Dirichlet nodes, in this case we take only first and last node
    DirNod = zeros(1,NDir); 
    DirNod(1) = 1;
    DirNod(2) = Nelem + 1;

    %This is the boundary data
    boundary_function = @(x)sin(x)+cos(x);
    
    %These are the Dirichlet Values 
    DirVal = boundary_function(xcoord(DirNod));

    %Diffusion coefficient
    Diff = ones(1,Nelem);

    %Approximation of lambda using trapezoidal method
    for i = 1:1:Nelem
        node1 = elem(1,i);
        node2 = elem(2,i);
        L(i) = (lambda(xcoord(node1))+lambda(xcoord(node2)))/2;
    end

end