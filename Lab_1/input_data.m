function [Nodes, NDir, xcoord, elem, DirNod, DirVal, Diff, source, ureal] = input_data(a, b, Nelem)
    
    %xcoord contains the coordinates of each element
    Nodes = Nelem + 1;
    NDir = 2;
    xcoord = linspace(a,b,Nelem+1); 
    
    %elem contains the IDs of the nodes in the mesh (1D case here)
    elem = [1:Nodes-1;2:Nodes];
    
    %These are Dirichlet nodes, in this case we take only first and last node
    DirNod = zeros(1,NDir); 
    DirNod(1) = 1;
    DirNod(2) = Nelem + 1;

    %These are the Dirichlet values
    DirVal = zeros(1,NDir);

    %Diffusion coefficient
    Diff = ones(1,Nelem);

    %Source and real solution (used to test) 
    source = @(x) pi.^2.*sin(pi.*x);
    ureal = @(x) sin(pi.*x);
    
end