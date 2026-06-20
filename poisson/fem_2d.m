%%% Finite element code for 2D piecewise linear Galekrin 
%%% -div(Diff grad u)(x)=f(x) with Dirichlet BC 
clear all; close all; clc;

format short e

err_vec = zeros(5,1);
err_vec_H1 = zeros(5,1);
h_values = zeros(5,1);
pcg_err = zeros(5,1);
meshes = ["mesh0", "mesh1", "mesh2", "mesh3", "mesh4"];
res_history = cell(5,1);

figure(1);
figure(2);

for i = 1:5

    % Define the 2D mesh and equation BC's and coefficients
    meshdir = meshes(i);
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
    err_vec(i) = evalerr(Nelem, triang, coord, Area, uh, ureal);
    err_vec_H1(i) = evalerr_H1(Nelem, triang, coord, Area, uh, ureal, Bloc, Cloc);

    figure(1);
    clf; 
    
    subplot(1,2,1);
    trisurf(triang, coord(:,1), coord(:,2), ur);
    colormap('winter')
    title(['Exact solution, mesh: ', num2str(i-1)]);

    subplot(1,2,2);
    trisurf(triang, coord(:,1), coord(:,2), uh);
    colormap('winter')
    zlim([-inf, 1])
    title(['Approximate solution, mesh: ', num2str(i-1)]);

    figure(2);
    clf;
    trisurf(triang, coord(:,1), coord(:,2), ur-uh);
    colormap('winter')
    title(['Difference between exact and approximated solution, mesh: ', num2str(i-1)]);
    
    drawnow; 
    waitforbuttonpress; 
    
     [uh_pcg, flag, relres, iter, resvec] = pcg(sysMat, rhs, 1e-10, 1000, diag(diag(sysMat)));
     pcg_err(i) = evalerr(Nelem, triang, coord, Area, uh_pcg, ureal);
     res_history{i} = resvec/norm(rhs);

end

figure(3);
c = polyfit(log(h_values),log(err_vec),1);
plot(log(h_values),log(err_vec), 'b*', linewidth = 2);
hold on;
plot(linspace(-3.5,-0.5),polyval(c,linspace(-3.5,-0.5)), 'r', linewidth = 2);

grid on;
xlabel('log(h)');
ylabel('log(L_2 error)');
title('Convergence analysis');
legend('Calculated values', 'regression line');

hold off;

figure(4);
c_1 = polyfit(log(h_values),log(pcg_err),1);
plot(log(h_values),log(pcg_err), 'b*', linewidth = 2);
hold on;
plot(linspace(-3.5,-0.5),polyval(c,linspace(-3.5,-0.5)), 'r', linewidth = 2);
 
grid on;
xlabel('log(h)');
ylabel('log(L_2 error)');
title('Convergence analysis, PCG method');
legend('Calculated values', 'regression line');

hold off;
 
figure(5); clf;
hold on;
for i = 1:5
 
    semilogy(0:length(res_history{i})-1, res_history{i}, 'LineWidth', 1.5, ...
              'DisplayName', ['Mesh ', num2str(i-1)]);
end
 
set(gca, 'YScale', 'log'); 
grid on;
xlabel('Iteration number k');
ylabel('Relative residual norm ||r_k||/||b||');
title('PCG Convergence History (Semi-log scale)');
legend('show');
hold off;

figure(6);
c = polyfit(log(h_values),log(err_vec_H1),1);
plot(log(h_values),log(err_vec_H1), 'b*', linewidth = 2);
hold on;
plot(linspace(-3.5,-0.5),polyval(c,linspace(-3.5,-0.5)), 'r', linewidth = 2);

grid on;
xlabel('log(h)');
ylabel('log(H_1 error)');
title('Convergence analysis');
legend('Calculated values', 'regression line');

hold off;


% ur=ureal(coord(:,1),coord(:,2));
 