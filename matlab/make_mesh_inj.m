%MAKE_MESH Structured multiblock mesh generator for the scramjet flowpath.
%
% Topology (5 conformal blocks):
%   A  : external compression region, inflow to cowl lip, body to lip line
%   B  : external region above the lip line, inflow to lip station
%   C1 : internal duct, lip to injector station (converging + isolator)
%   C2 : combustor + nozzle, injector station to outlet (includes H2 slot
%        at the backward-facing step, Burrows-Kurkov style)
%   D  : external flow over the cowl, lip to outlet
%
% Wall-normal spacing targets y+ ~ 1 (first cell 4 microns internal).
% Writes Fluent ASCII .msh (validated writer) for three refinement levels.

clear; clc;
load('design_point.mat','design');
meshDir = fullfile('..','cases','mesh');
figDir  = fullfile('..','figures');

levels = struct('name', {'medium_inj'}, 'f', {1.0});
for L = 1:numel(levels)
    build_level(design, levels(L), meshDir, figDir);
end

function build_level(design, lev, meshDir, figDir)
f = lev.f;
fprintf('\n=== Building %s mesh (factor %.2f) ===\n', lev.name, f);

% ---------------- geometry shorthand
xIn  = -0.050;  yTop = 0.300;
x1 = design.x1;  y1 = design.y1;
xLip = design.xLip; yLip = design.yLip;
xSh = design.xSh;  ySh = design.ySh;
xIso = design.xIsoEnd; xCmb = design.xCombEnd; xNoz = design.xNozEnd;
hJet = design.hJet; d1 = design.d1; d12 = design.d12;
dive = design.divAng; noza = design.nozAng;

ybA = @(x) (x<=0).*0 + (x>0 & x<=x1).*(tan(d1)*x) + ...
           (x>x1).*(y1 + tan(d12)*(x - x1));
ybC1 = @(x) (x<=xSh).*(y1 + tan(d12)*(x - x1)) + (x>xSh).*ySh;
ybC2 = @(x) (x<=xCmb).*(ySh - hJet - tan(dive)*(x - xIso)) + ...
            (x>xCmb).*(ySh - hJet - tan(dive)*(xCmb - xIso) - tan(noza)*(x - xCmb));
xKink = xLip + 0.040; yKink = yLip + 0.040*tan(deg2rad(8));
ycOut = @(x) (x<=xKink).*(yLip + tan(deg2rad(8))*(x - xLip)) + (x>xKink).*yKink;

% ---------------- distributions
dxA = 1.4e-3/f; dxC = 1.0e-3/f;
xiA  = segline({[xIn 0 2.0e-3/f], [0 x1 dxA], [x1 xLip 1.2e-3/f]});
xiC1 = segline({[xLip xSh dxC], [xSh xIso 0.9e-3/f]});
xiC2 = segline({[xIso xCmb dxC], [xCmb xNoz 1.3e-3/f]});
xiD  = [xiC1, xiC2(2:end)];

Nac  = max(60, round(118*sqrt(f)));            % A and C wall-normal nodes
Nbd  = max(40, round(66*sqrt(f)));             % B and D wall-normal nodes
s1AC = 4e-6/0.026;                             % normalized first spacing
etaAC = tanh2side(Nac, s1AC);
etaBD = tanh1side(Nbd, 1e-5/0.2);
% Step face split: bottom 0.5 mm = sonic H2 slot, upper 2.0 mm = wall.
% Sizing: at phi = 0.4 the H2 flow needs P0 ~ 123 kPa through 0.5 mm,
% about 2.5x the local duct static pressure (healthy injection margin).
hInj  = 0.5e-3;
fInj  = hInj/hJet;
etaI  = tanh2side(11, 1e-5/hInj);
etaW  = tanh2side(11, 2e-5/(hJet-hInj));
etaSlot = [etaI*fInj, fInj + etaW(2:end)*(1-fInj)];
Nslot = numel(etaSlot);                        % 21 nodes, 20 cells
nInj  = 10;                                    % slot cells (j = 1..10)

% C2 normalized column: slot occupies [0, fs], rest maps etaAC
colH = hJet + (yLip - ySh);
fs   = hJet/colH;
etaC2 = [etaSlot*fs, fs + etaAC(2:end)*(1-fs)];
NxA = numel(xiA); NxC1 = numel(xiC1); NxC2 = numel(xiC2); NxD = numel(xiD);
Nc2 = numel(etaC2);

% ---------------- nodes (block by block with shared edges)
nodes = zeros(2e6, 2); nn = 0;

% Block A
nidA = zeros(NxA, Nac);
for i = 1:NxA
    yb = ybA(xiA(i));
    ids = nn + (1:Nac); nn = nn + Nac;
    nodes(ids,:) = [repmat(xiA(i),Nac,1), (yb + etaAC'*(yLip - yb))];
    nidA(i,:) = ids;
end
% Block B (shares j=1 with A top row)
nidB = zeros(NxA, Nbd);
nidB(:,1) = nidA(:,Nac);
for i = 1:NxA
    ids = nn + (1:Nbd-1); nn = nn + Nbd - 1;
    nodes(ids,:) = [repmat(xiA(i),Nbd-1,1), (yLip + etaBD(2:end)'*(yTop - yLip))];
    nidB(i,2:end) = ids;
end
% Block C1 (shares i=1 with A right column)
nidC1 = zeros(NxC1, Nac);
nidC1(1,:) = nidA(NxA,:);
for i = 2:NxC1
    yb = ybC1(xiC1(i));
    ids = nn + (1:Nac); nn = nn + Nac;
    nodes(ids,:) = [repmat(xiC1(i),Nac,1), (yb + etaAC'*(yLip - yb))];
    nidC1(i,:) = ids;
end
% Block C2 (left column: new slot nodes + C1 right column)
nidC2 = zeros(NxC2, Nc2);
ids = nn + (1:Nslot-1); nn = nn + Nslot - 1;
nodes(ids,:) = [repmat(xIso,Nslot-1,1), (ySh - hJet) + etaSlot(1:end-1)'*hJet];
nidC2(1,:) = [ids, nidC1(NxC1,:)];
for i = 2:NxC2
    yb = ybC2(xiC2(i));
    ids = nn + (1:Nc2); nn = nn + Nc2;
    nodes(ids,:) = [repmat(xiC2(i),Nc2,1), (yb + etaC2'*(yLip - yb))];
    nidC2(i,:) = ids;
end
% Block D (shares i=1 with B right column)
nidD = zeros(NxD, Nbd);
nidD(1,:) = nidB(NxA,:);
for i = 2:NxD
    yc = ycOut(xiD(i));
    ids = nn + (1:Nbd); nn = nn + Nbd;
    nodes(ids,:) = [repmat(xiD(i),Nbd,1), (yc + etaBD'*(yTop - yc))];
    nidD(i,:) = ids;
end
nodes = nodes(1:nn,:);

% ---------------- cells
mkcid = @(Nx,Ny,off) reshape(off + (1:(Nx-1)*(Ny-1)), Nx-1, Ny-1);
nc = 0;
cidA  = mkcid(NxA, Nac, nc);  nc = nc + (NxA-1)*(Nac-1);
cidB  = mkcid(NxA, Nbd, nc);  nc = nc + (NxA-1)*(Nbd-1);
cidC1 = mkcid(NxC1, Nac, nc); nc = nc + (NxC1-1)*(Nac-1);
cidC2 = mkcid(NxC2, Nc2, nc); nc = nc + (NxC2-1)*(Nc2-1);
cidD  = mkcid(NxD, Nbd, nc);  nc = nc + (NxD-1)*(Nbd-1);
nCells = nc;

% ---------------- faces
% Convention (validated): [n1 n2 cLeft cRight]; walking n1->n2, left cell
% in position 3; boundary faces oriented so the fluid cell is on the left.
intF = cell(9,1);
intF{1} = blockInterior(nidA, cidA);
intF{2} = blockInterior(nidB, cidB);
intF{3} = blockInterior(nidC1, cidC1);
intF{4} = blockInterior(nidC2, cidC2);
intF{5} = blockInterior(nidD, cidD);
c_ = @(v) reshape(v, [], 1);
% interface A|B (horizontal, walking +x, left cell = above = B)
i = (1:NxA-1)';
intF{6} = [c_(nidA(i,Nac)), c_(nidA(i+1,Nac)), c_(cidB(i,1)), c_(cidA(i,Nac-1))];
% interface A|C1 (vertical, walking up, left = A)
j = (1:Nac-1)';
intF{7} = [c_(nidA(NxA,j)), c_(nidA(NxA,j+1)), c_(cidA(NxA-1,j)), c_(cidC1(1,j))];
% interface C1|C2 (vertical, upper part of C2 left edge)
j = (1:Nac-1)';
intF{8} = [c_(nidC1(NxC1,j)), c_(nidC1(NxC1,j+1)), c_(cidC1(NxC1-1,j)), c_(cidC2(1,j+Nslot-1))];
% interface B|D (vertical)
j = (1:Nbd-1)';
intF{9} = [c_(nidB(NxA,j)), c_(nidB(NxA,j+1)), c_(cidB(NxA-1,j)), c_(cidD(1,j))];
interior = vertcat(intF{:});

% inflow: A left + B left (walking DOWN so fluid on +x side is left)
j = (1:Nac-1)';  inA = [c_(nidA(1,j+1)), c_(nidA(1,j)), c_(cidA(1,j)), zeros(Nac-1,1)];
j = (1:Nbd-1)';  inB = [c_(nidB(1,j+1)), c_(nidB(1,j)), c_(cidB(1,j)), zeros(Nbd-1,1)];
inflow = [inA; inB];
% top farfield: B top + D top (walking -x so fluid below is left)
i = (1:NxA-1)';  tB = [c_(nidB(i+1,Nbd)), c_(nidB(i,Nbd)), c_(cidB(i,Nbd-1)), zeros(NxA-1,1)];
i = (1:NxD-1)';  tD = [c_(nidD(i+1,Nbd)), c_(nidD(i,Nbd)), c_(cidD(i,Nbd-1)), zeros(NxD-1,1)];
topfar = [tB; tD];
% outlet: C2 right + D right (walking up, fluid on -x side is left)
j = (1:Nc2-1)';  oC = [c_(nidC2(NxC2,j)), c_(nidC2(NxC2,j+1)), c_(cidC2(NxC2-1,j)), zeros(Nc2-1,1)];
j = (1:Nbd-1)';  oD = [c_(nidD(NxD,j)), c_(nidD(NxD,j+1)), c_(cidD(NxD-1,j)), zeros(Nbd-1,1)];
outlet = [oC; oD];
% A bottom: symmetry (x<0) then body wall (walking +x, fluid above = left)
i = (1:NxA-1)';
botA = [nidA(i,1), nidA(i+1,1), cidA(i,1), zeros(NxA-1,1)];
isSym = xiA(1:end-1)' < -1e-12;
symm  = botA(isSym,:);
wBody = [botA(~isSym,:); ...
         [nidC1((1:NxC1-1)',1), nidC1((2:NxC1)',1), cidC1((1:NxC1-1)',1), zeros(NxC1-1,1)]];
% combustor wall: C2 bottom
i = (1:NxC2-1)';
wComb = [nidC2(i,1), nidC2(i+1,1), cidC2(i,1), zeros(NxC2-1,1)];
% cowl inner wall: C1 top + C2 top (walking -x, fluid below = left)
i = (1:NxC1-1)';
wCin1 = [nidC1(i+1,Nac), nidC1(i,Nac), cidC1(i,Nac-1), zeros(NxC1-1,1)];
i = (1:NxC2-1)';
wCin2 = [nidC2(i+1,Nc2), nidC2(i,Nc2), cidC2(i,Nc2-1), zeros(NxC2-1,1)];
wCowlIn = [wCin1; wCin2];
% cowl outer wall: D bottom (walking +x, fluid above = left)
i = (1:NxD-1)';
wCowlOut = [nidD(i,1), nidD(i+1,1), cidD(i,1), zeros(NxD-1,1)];
% H2 slot: C2 left, bottom nInj cells; wall-step above (walking DOWN)
j = (1:nInj)';
h2in = [c_(nidC2(1,j+1)), c_(nidC2(1,j)), c_(cidC2(1,j)), zeros(nInj,1)];
j = (nInj+1:Nslot-1)';
wStep = [c_(nidC2(1,j+1)), c_(nidC2(1,j)), c_(cidC2(1,j)), zeros(numel(j),1)];

zones = struct( ...
    'name',  {'int-fluid','inflow','farfield-top','outlet','symmetry-upstream', ...
              'wall-body','wall-combustor','wall-cowl-inner','wall-cowl-outer', ...
              'wall-step','h2-inlet'}, ...
    'bctype',{2, 9, 9, 5, 7, 3, 3, 3, 3, 3, 20}, ...
    'faces', {interior, inflow, topfar, outlet, symm, wBody, wComb, wCowlIn, wCowlOut, wStep, h2in});

fname = fullfile(meshDir, sprintf('scramjet_%s.msh', lev.name));
write_fluent_msh(fname, nodes, nCells, zones);

% mesh preview figure (medium only)
if false % previews already generated by make_mesh.m
    fg = figure('Position',[50 50 1250 560],'Color','w');
    try, fg.Theme = 'light'; catch, end %#ok<TRYNC>
    hold on; axis equal; box on;
    st = 4;   % plot every 4th line
    plotgrid(nodes, nidA, st); plotgrid(nodes, nidB, st);
    plotgrid(nodes, nidC1, st); plotgrid(nodes, nidC2, st);
    plotgrid(nodes, nidD, st);
    xlabel('x [m]'); ylabel('y [m]');
    title(sprintf('Structured multiblock mesh, %s level: %d cells (every %dth line shown)', ...
        lev.name, nCells, st));
    exportgraphics(fg, fullfile(figDir,'fig_mesh_overview.png'), 'Resolution', 300);
    % closeup near lip
    xlim([xLip-0.05 xLip+0.08]); ylim([yLip-0.05 yLip+0.03]);
    title('Mesh near cowl lip');
    exportgraphics(fg, fullfile(figDir,'fig_mesh_lip_closeup.png'), 'Resolution', 300);
    % closeup near injector
    xlim([xIso-0.02 xIso+0.05]); ylim([ySh-hJet-0.015 yLip+0.005]);
    title('Mesh near H_2 injection slot');
    exportgraphics(fg, fullfile(figDir,'fig_mesh_injector_closeup.png'), 'Resolution', 300);
    close(fg);
    fprintf('Saved mesh preview figures.\n');
end
end

% ---------------- helpers
function F = blockInterior(nid, cid)
[Nx, Ny] = size(nid);
Fv = []; Fh = [];
if Nx > 2
    [ii, jj] = ndgrid(2:Nx-1, 1:Ny-1);
    ii = ii(:); jj = jj(:);
    Fv = [nid(sub2ind([Nx Ny],ii,jj)), nid(sub2ind([Nx Ny],ii,jj+1)), ...
          cid(sub2ind(size(cid),ii-1,jj)), cid(sub2ind(size(cid),ii,jj))];
end
if Ny > 2
    [ii, jj] = ndgrid(1:Nx-1, 2:Ny-1);
    ii = ii(:); jj = jj(:);
    Fh = [nid(sub2ind([Nx Ny],ii,jj)), nid(sub2ind([Nx Ny],ii+1,jj)), ...
          cid(sub2ind(size(cid),ii,jj)), cid(sub2ind(size(cid),ii,jj-1))];
end
F = [Fv; Fh];
end

function x = segline(segs)
% segs: cell of [x0 x1 dx]; concatenated with exact breakpoints
x = segs{1}(1);
for k = 1:numel(segs)
    s = segs{k};
    n = max(4, round((s(2)-s(1))/s(3)));
    x = [x, linspace(s(1), s(2), n+1)]; %#ok<AGROW>
end
x = unique(x, 'stable'); x = sort(x);
x(diff([x, inf]) < 1e-12) = [];
end

function s = tanh2side(N, s1)
% two-sided tanh clustering on [0,1], end spacing ~ s1
u = linspace(0,1,N);
fun = @(d) (0.5*(1+tanh(d*(2*u(2)-1))/tanh(d))) - s1;
d = fzero(fun, [0.5 20]);
s = 0.5*(1+tanh(d*(2*u-1))/tanh(d));
s = (s - s(1))/(s(end)-s(1));
end

function s = tanh1side(N, s1)
% one-sided tanh clustering at 0, first spacing ~ s1
u = linspace(0,1,N);
fun = @(d) (1+tanh(d*(u(2)-1))/tanh(d)) - s1;
d = fzero(fun, [0.5 20]);
s = 1 + tanh(d*(u-1))/tanh(d);
s = (s - s(1))/(s(end)-s(1));
end

function plotgrid(nodes, nid, st)
[Nx, Ny] = size(nid);
for i = [1:st:Nx, Nx]
    plot(nodes(nid(i,:),1), nodes(nid(i,:),2), '-', 'Color', [0 0 0 0.35], 'LineWidth', 0.25);
end
for j = [1:st:Ny, Ny]
    plot(nodes(nid(:,j),1), nodes(nid(:,j),2), '-', 'Color', [0 0 0 0.35], 'LineWidth', 0.25);
end
end
