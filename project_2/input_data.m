function [Nelem,Nodes,triang,coord,NDir,DirNod,DirVal]=...
    input_data(meshdir)

meshtriang=strcat(meshdir, '/triang.dat');
meshcoord=strcat(meshdir, '/xy.dat');
meshDirNod=strcat(meshdir, '/dirnod.dat');
meshDirVal=strcat(meshdir, '/dirval.dat');

load(meshtriang);
load(meshcoord);
load(meshDirNod);
load(meshDirVal);

triang=triang(:,1:3);
coord=xy(:,1:2);
DirNod=dirnod;
DirVal=dirval';

Nelem=size(triang,1);
Nodes=size(coord,1);
NDir=size(DirNod,1);

end
