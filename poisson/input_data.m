function [Nelem,Nodes,triang,coord,NDir,DirNod,DirVal,NNeu,NeuNod,ureal,force]=...
    input_data(meshdir)

meshtriang=strcat(meshdir, '/triang.dat');
meshcoord=strcat(meshdir, '/xy.dat');
meshDirNod=strcat(meshdir, '/dirnod.dat');
meshNeuNod=strcat(meshdir, '/neunod.dat');

%meshDirVal=strcat(meshdir, '/dirval.dat');
load(meshtriang);
load(meshcoord);
load(meshDirNod);
load(meshNeuNod);
%load(meshDirVal);

DirVal=0;
triang=triang(:,1:3);
coord=xy(:,1:2);
DirNod=dirnod;
%DirVal=dirval';

Nelem=size(triang,1);
Nodes=size(coord,1);
NDir=size(DirNod,1);

NeuNod=neunod;
NNeu = size(NeuNod,1);

ureal=@(x,y) sin(pi.*x).*cos(pi.*y/2);
force=@(x,y) 5*(pi^2)*ureal(x,y)/4;

x = coord(DirNod,1);
y = coord(DirNod,2);
DirVal = ureal(x,y);
end
