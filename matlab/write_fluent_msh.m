function write_fluent_msh(fname, nodes, nCells, zones)
%WRITE_FLUENT_MSH Write a 2D quad mesh in ANSYS Fluent ASCII .msh format.
%   nodes  : N x 2 array of coordinates
%   nCells : total number of quad cells
%   zones  : struct array with fields
%              .name   zone name (string)
%              .bctype Fluent BC type id (2 interior, 3 wall, 5 p-outlet,
%                      7 symmetry, 9 p-far-field, 20 mass-flow-inlet)
%              .faces  M x 4 [n1 n2 c1 c2] (c2 = 0 for boundary faces)
%
%   Convention used here: walking n1 -> n2, c1 is the cell on the LEFT
%   (right-hand rule with z out of plane). Validated against Fluent 2021 R1
%   mesh checker.

nN = size(nodes,1);
nF = sum(arrayfun(@(z) size(z.faces,1), zones));

fid = fopen(fname,'w');
assert(fid > 0, 'Cannot open %s', fname);
fprintf(fid,'(0 "Scramjet 2D structured mesh, MATLAB generator")\n');
fprintf(fid,'(2 2)\n');

% ---- nodes
fprintf(fid,'(10 (0 1 %x 0))\n', nN);
fprintf(fid,'(10 (1 1 %x 1 2)(\n', nN);
fprintf(fid,'%.12e %.12e\n', nodes.');
fprintf(fid,'))\n');

% ---- cells (single fluid zone, id 2, all quads)
fprintf(fid,'(12 (0 1 %x 0))\n', nCells);
fprintf(fid,'(12 (2 1 %x 1 3))\n', nCells);

% ---- faces
fprintf(fid,'(13 (0 1 %x 0))\n', nF);
first = 1; zid = 3;
zoneRecords = {};
for k = 1:numel(zones)
    z = zones(k);
    m = size(z.faces,1);
    last = first + m - 1;
    fprintf(fid,'(13 (%x %x %x %x 2)(\n', zid, first, last, z.bctype);
    fprintf(fid,'%x %x %x %x\n', z.faces.');
    fprintf(fid,'))\n');
    zoneRecords{end+1} = {zid, z.bctype, z.name}; %#ok<AGROW>
    first = last + 1; zid = zid + 1;
end

% ---- zone sections
fprintf(fid,'(45 (2 fluid fluid)())\n');
typeName = containers.Map([2 3 4 5 7 9 10 20 36], ...
    {'interior','wall','pressure-inlet','pressure-outlet','symmetry', ...
     'pressure-far-field','velocity-inlet','mass-flow-inlet','outflow'});
for k = 1:numel(zoneRecords)
    r = zoneRecords{k};
    fprintf(fid,'(45 (%d %s %s)())\n', r{1}, typeName(r{2}), r{3});
end
fclose(fid);
fprintf('Wrote %s: %d nodes, %d cells, %d faces, %d zones\n', ...
    fname, nN, nCells, nF, numel(zones));
end
