clear all; close all; clc;

meshdir = "mesh-conv-diff";

[Nelem,Nodes,triang,coord,NDir,DirNod,DirVal]=input_data(meshdir);

[Aloc,Bloc,Cloc,Area]=localBasis(Nelem,triang,coord);

D = 1;

delta = 5;

    stiffMat=stiffBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,D);

    convMat = transportBuild(Nelem, Nodes, triang, Bloc, Cloc, Area);

    stabMat=stabBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,delta);

    sysMat = stiffMat + convMat + stabMat;

    rhs = zeros(Nodes,1);

    [sysMat, rhs] = imposeBC(NDir, DirNod, DirVal, sysMat, rhs);
    
    uh=sysMat\rhs;

    figure;
    trisurf(triang, coord(:,1), coord(:,2), uh);
    title(['D = ', num2str(D), ' | \delta = ', num2str(delta)]);
    xlabel('x'); ylabel('y'); zlabel('z');
    colormap('winter')

