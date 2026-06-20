function DirVal = getDirVal(DirNod, coord, ureal)

    % Assicura vettore colonna
    DirNod = DirNod(:);
    
    % Estrai coordinate dei nodi di Dirichlet
    x = coord(DirNod, 1);
    y = coord(DirNod, 2);
    
    % Valuta la soluzione esatta
    DirVal = ureal(x, y);

end
