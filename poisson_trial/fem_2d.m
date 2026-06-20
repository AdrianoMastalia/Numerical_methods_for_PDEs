%%% Finite element code for 2D piecewise linear Galekrin 
%%% -div(Diff grad u)(x)=f(x) with Dirichlet BC 

clear all; close all; clc;

err_vec = zeros(4,1);

% Define the 2D mesh and equation BC's and coefficients

meshes = ["mesh1", "mesh2", "mesh3", "mesh4"];

for i = 1:4

    meshdir=meshes(4);
    [Nelem,Nodes,triang,coord,NDir,DirNod,ureal,force]=input_data(meshdir);

    %calculate the Dirichlet values, done here because it hadn't been done
    %in the function input_data

    x = coord(DirNod,1);
    y = coord(DirNod,2);
    DirVal = ureal(x,y);

    %calculate element area and elemental coefficients of basis functions
    %(b,c)

    [Aloc,Bloc,Cloc,Area]=localBasis(Nelem,triang,coord);

    % build stiffness matrix (without BCs) (add here Diff in the end)

    stiffMat=stiffBuild(Nelem,Nodes,triang,Bloc,Cloc,Area);

    %build right hand side of the equation 

    rhs = forcing(Nelem, Nodes, triang, Area, coord, force);

%NO NEED TO USE THIS CONVMAT

% build convection matrix (without BCs)
%convMat=convBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,beta);

% build stabilization matrix (without BCs)
%stabMat=stabBuild(Nelem,Nodes,triang,Bloc,Cloc,Area,delta);

%From here, use

    sysMat = stiffMat;

    % impose BCs

    [sysMat,rhs]=imposeBC(Nodes,NDir,DirNod,DirVal,sysMat, rhs);

    uh=sysMat\rhs;
    ur=ureal(coord(:,1),coord(:,2));
    
    err_vec(i) = evalerr(Nelem, triang, coord, Area, uh, ureal);

end

err_vec;

figure(1);

subplot(1,2,1);
trisurf(triang, coord(:,1), coord(:,2), ur);
colormap('winter'); 

title('Exact solution');
subplot(1,2,2);
trisurf(triang, coord(:,1), coord(:,2), uh);
zlim([-inf, 1])
title('Approximated solution (uh)');

figure(2)
trisurf(triang, coord(:,1), coord(:,2), ur-uh);
colormap('winter')
title('Difference between real and approximated solution');

% plot_tri(coord,triang,1,'node_index_l')
% plot_tri(coord,triang,1,'edges')
% plot_tri(coord,triang,1,'face_index')

