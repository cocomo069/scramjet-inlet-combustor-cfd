%TEST_MSH_WRITER 4x3 single-block quad box to validate the .msh format.
clear; clc;
Nx = 5; Ny = 4;                       % nodes
[X, Y] = ndgrid(linspace(0,4,Nx), linspace(0,3,Ny));
nid = reshape(1:Nx*Ny, Nx, Ny);
nodes = [X(:) Y(:)];

cid = @(i,j) (j-1)*(Nx-1) + i;        % cell ids
nCells = (Nx-1)*(Ny-1);

% Interior + boundary faces. Convention attempt: walking n1->n2, c1 = LEFT.
intF = []; wallF = []; inF = []; outF = [];
% vertical faces (constant i lines)
for i = 1:Nx
    for j = 1:Ny-1
        n1 = nid(i,j); n2 = nid(i,j+1);         % walking upward
        cL = 0; cR = 0;
        if i > 1,  cL = cid(i-1,j); end          % left cell exists
        if i < Nx, cR = cid(i,j);   end          % right cell exists
        if cL > 0 && cR > 0
            intF(end+1,:) = [n1 n2 cL cR];       %#ok<SAGROW>
        elseif cL == 0                           % inflow (x=0): only right cell
            inF(end+1,:) = [n2 n1 cR 0];         %#ok<SAGROW> % reversed so cell on left
        else                                     % outlet (x=4)
            outF(end+1,:) = [n1 n2 cL 0];        %#ok<SAGROW>
        end
    end
end
% horizontal faces (constant j lines)
for j = 1:Ny
    for i = 1:Nx-1
        n1 = nid(i,j); n2 = nid(i+1,j);          % walking +x
        cB = 0; cT = 0;
        if j > 1,  cB = cid(i,j-1); end          % below
        if j < Ny, cT = cid(i,j);   end          % above
        if cB > 0 && cT > 0
            intF(end+1,:) = [n1 n2 cT cB];       %#ok<SAGROW> % left cell = above
        elseif cB == 0                           % bottom wall: cell above = left
            wallF(end+1,:) = [n1 n2 cT 0];       %#ok<SAGROW>
        else                                     % top wall: cell below = left if reversed
            wallF(end+1,:) = [n2 n1 cB 0];       %#ok<SAGROW>
        end
    end
end

zones = struct( ...
    'name', {'int-fluid','wall-bottom-top','inlet','outlet'}, ...
    'bctype', {2, 3, 10, 5}, ...
    'faces', {intF, wallF, inF, outF});
write_fluent_msh(fullfile('..','cases','mesh','test_box.msh'), nodes, nCells, zones);
