clear all; close all; clc;

format short e

    % Define the 2D mesh and equation BC's and coefficients
    meshdir = "mesh3";
    [Nelem,Nodes,triang,coord,NDir,DirNod,DirVal,ureal,force]=input_data(meshdir);
    T = 1;

    % calculate element area and elemental coefficients of basis functions
    % (b,c) (phi(x,y)=a+bx+cy)

    [Aloc,Bloc,Cloc,Area]=localBasis(Nelem,triang,coord);

    h_value = max(sqrt(2.*Area));

    delta_t = h_value;
    % set parameter theta
    theta = 1;

    % build stiffness matrix (without BCs)
    stiffMat=stiffBuild(Nelem,Nodes,triang,Bloc,Cloc,Area);

    % build mass matrix (without BCs)
    massMat = massBuild(Nelem, Nodes, triang, Area);

    time = 0;

    N_max = round(T/delta_t); 

    u_n = ureal(coord(:,1), coord(:,2), 0); 

    err = zeros(N_max,1);

    % use theta - method

for step = 1:N_max
    
    rhs0 = (massMat - (1 - theta) * delta_t * stiffMat) * u_n;
    
    rhs1 = (1 - theta) * forcing(Nelem, Nodes, triang, Area, coord, @(x,y) force(x,y,time));

    time = time + delta_t;

    rhs = rhs1 + theta * forcing(Nelem, Nodes, triang, Area, coord, @(x,y) force(x,y,time));
    
    rhs_sys = rhs0 + delta_t * rhs;
    
    sysMat = massMat + (theta * delta_t * stiffMat);
    
    [sysMat, rhs_sys] = imposeBC(Nelem, Nodes, triang, coord, NDir, DirNod, DirVal, sysMat, rhs_sys);
    
    u_next = sysMat \ rhs_sys;

    err(step) = evalerr(Nelem,triang,coord,Area,u_next, @(x,y) ureal(x,y,time));
    
    u_n = u_next;
end

    ur=ureal(coord(:,1),coord(:,2),T);

    total_L2_error = sqrt(sum(err.^2) * delta_t);
    
    subplot(1,2,1);
    trisurf(triang, coord(:,1), coord(:,2), ur);
    colormap('winter')
    title('Exact solution');

    subplot(1,2,2);
    trisurf(triang, coord(:,1), coord(:,2), u_n);
    colormap('winter')
    title('Approximate solution');
  