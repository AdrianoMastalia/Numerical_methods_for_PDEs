function [Nelem,Nodes,triang,coord,NDir,DirNod,DirVal,ureal,force]=...
    input_data(meshdir)

meshtriang=strcat(meshdir, '/triang.dat');
meshcoord=strcat(meshdir, '/xy.dat');
meshDirNod=strcat(meshdir, '/dirtot.dat');
% meshNeuNod=strcat(meshdir, '/neunod.dat');

%meshDirVal=strcat(meshdir, '/dirval.dat');
load(meshtriang);
load(meshcoord);
load(meshDirNod);
% load(meshNeuNod);
%load(meshDirVal);

DirVal=0;
triang=triang(:,1:3);
coord=xy(:,1:2);
DirNod=dirtot;
%DirVal=dirval';

Nelem=size(triang,1);
Nodes=size(coord,1);
NDir=size(DirNod,1);

% NeuNod=neunod;
% NNeu = size(NeuNod,1);

ureal=@(x,y,t) exp(-t) .* sin(pi.*x) .* cos(pi.*y./2);
    
force=@(x,y,t) ((5*(pi^2)/4) - 1) .* exp(-t) .* sin(pi.*x) .* cos(pi.*y./2);

DirVal = zeros(NDir, 1);
end