function [Nelem,Nodes,triang,coord,NDir,DirNod,ureal,force]=...
    input_data(meshdir)

meshtriang=strcat(meshdir, '/triang.dat');
meshcoord=strcat(meshdir, '/xy.dat');
meshDirNod=strcat(meshdir, '/dirtot.dat');
%meshDirVal=strcat(meshdir, '/dirval.dat');

load(meshtriang);
load(meshcoord);
load(meshDirNod);

triang=triang(:,1:3);
coord=xy(:,1:2);
DirNod=dirtot';

Nelem=size(triang,1);
Nodes=size(coord,1);
NDir=size(DirNod,2);

ureal=@(x,y) sin(pi.*x).*cos(pi.*y/2);
force=@(x,y) (5*(pi.^2)*ureal(x,y))/4;

end
