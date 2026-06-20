clear all; close all; clc;

format short e


    % Define the 2D mesh and equation BC's and coefficients
    meshdir = "mesh1";
    [Nelem,Nodes,triang,coord,NDir,DirNod,DirVal,NNeu,NeuNod,ureal,force]=input_data(meshdir);

    % calculate element area and elemental coefficients of basis functions
    % (b,c) (phi(x,y)=a+bx+cy)

    [Aloc,Bloc,Cloc,Area]=localBasis(Nelem,triang,coord);

    h_values(i) = max(sqrt(2.*Area));

    % build stiffness matrix (without BCs)
    stiffMat=stiffBuild(Nelem,Nodes,triang,Bloc,Cloc,Area);

    % build convection matrix (without BCs)
    % convMat=convBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,beta);

    % build stabilization matrix (without BCs)
    % stabMat=stabBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,delta);

    sysMat=stiffMat;

    rhs = forcing(Nelem, Nodes, triang, Area, coord, force);

    % impose BCs
    [sysMat,rhs]=imposeBC(Nelem, Nodes, triang, coord, NDir,NNeu,DirNod, NeuNod, DirVal, sysMat, rhs);

    uh=sysMat\rhs;
    ur=ureal(coord(:,1),coord(:,2));


hold off;