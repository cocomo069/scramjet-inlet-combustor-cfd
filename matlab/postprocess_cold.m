%POSTPROCESS_COLD Render cold-flow CFD fields and compare against theory.
%
% Inputs (exported from Fluent):
%   ../results/cold_field.csv   cell-centered full field
%   ../results/cold_wall.csv    wall zone data (body + combustor)
% Outputs: contour figures, wall pressure plot, shock angle measurement,
%   theory vs CFD comparison table.

if ~exist('prefix','var'), clear; prefix = 'cold'; end
close all; clc;
load('design_point.mat','design');
figDir = fullfile('..','figures');
resDir = fullfile('..','results');
tag = ''; if ~strcmp(prefix,'cold'), tag = ['_' prefix]; end

set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');

%% Read field export (Fluent ASCII, comma separated, header line)
T = readtable(fullfile(resDir,[prefix '_field.csv']), 'VariableNamingRule','preserve');
vn = lower(strtrim(T.Properties.VariableNames));
getx = @(name) T{:, strcmp(vn, name)};          % exact column match
x  = getx('x-coordinate'); y = getx('y-coordinate');
p  = getx('pressure');
Ts = getx('temperature');
Ma = getx('mach-number');
rho = getx('density');
u  = getx('x-velocity'); v = getx('y-velocity');
p0f = getx('total-pressure');
fprintf('Field: %d cells\n', numel(x));

%% Interpolants and solid mask
FMa = scatteredInterpolant(x, y, Ma, 'linear', 'none');
Fp  = scatteredInterpolant(x, y, p,  'linear', 'none');
FT  = scatteredInterpolant(x, y, Ts, 'linear', 'none');
dx = 5e-4;
[Xg, Yg] = meshgrid(-0.05:dx:design.xNozEnd, 0:dx:0.30);

% solid regions: body wedge below wall, cowl between inner and outer
bx = design.bodyX; [~, iu] = unique(bx);          % step gives duplicate x
bx = bx + (0:numel(bx)-1)*1e-9;                    % strictly increasing
ybody = interp1(bx, design.bodyY, Xg(1,:), 'linear', -1);
maskBody = Yg < repmat(ybody, size(Yg,1), 1) & Xg > 0;
xc = [design.cowlOutX, fliplr(design.cowlInX)];
yc = [design.cowlOutY, fliplr(design.cowlInY)];
maskCowl = inpolygon(Xg, Yg, xc, yc);
mask = maskBody | maskCowl;

drawfield = @(F, cmap, ttl, clim_) draw_one(F, Xg, Yg, mask, design, cmap, ttl, clim_);

f1 = drawfield(FMa, turbo, 'Mach number', [0 6.5]);
exportgraphics(f1, fullfile(figDir,['fig_cfd_mach_full' tag '.png']), 'Resolution', 300);
f2 = drawfield(@(a,b) Fp(a,b)/1000, turbo, 'Static pressure [kPa]', [0 70]);
exportgraphics(f2, fullfile(figDir,['fig_cfd_pressure_full' tag '.png']), 'Resolution', 300);
f3 = drawfield(FT, hot, 'Static temperature [K]', [200 900]);
exportgraphics(f3, fullfile(figDir,['fig_cfd_temperature_full' tag '.png']), 'Resolution', 300);

% zoom on inlet/isolator
f4 = drawfield(FMa, turbo, 'Mach number, inlet and isolator', [0 6.5]);
figure(f4); xlim([0.15 0.55]*1000); ylim([0 140]);
title('Mach number, inlet and isolator region');
exportgraphics(f4, fullfile(figDir,['fig_cfd_mach_inlet_zoom' tag '.png']), 'Resolution', 300);

%% Wall pressure distribution (body side)
W = readtable(fullfile(resDir,[prefix '_wall.csv']), 'VariableNamingRule','preserve');
wn = lower(strtrim(W.Properties.VariableNames));
xw = W{:, strcmp(wn,'x-coordinate')}; pw = W{:, strcmp(wn,'pressure')};
yw = W{:, strcmp(wn,'y-coordinate')};
% keep body-side wall only (reject cowl points by distance to body polyline)
onBody = abs(yw - interp1(bx, design.bodyY, xw, 'linear', 0)) < 5e-4;
xw = xw(onBody); pw = pw(onBody);
[xw, is] = sort(xw); pw = pw(is);

f5 = figure('Position',[70 70 950 460],'Color','w');
try, f5.Theme = 'light'; catch, end %#ok<TRYNC>
semilogy(xw*1000, pw/design.atm.P, 'k-', 'LineWidth', 1.3); hold on; grid on;
% theory steps
pr1 = design.s1.pRatio; pr2 = pr1*design.s2.pRatio; pr3 = pr2*design.s3.pRatio;
plot([0 design.x1]*1000, [pr1 pr1], 'r--', 'LineWidth', 1.2);
plot([design.x1 design.xSh]*1000, [pr2 pr2], 'r--', 'LineWidth', 1.2);
plot([design.xSh design.xIsoEnd]*1000, [pr3 pr3], 'r--', 'LineWidth', 1.2);
xlabel('x [mm]'); ylabel('p_w / p_0');
legend({'CFD wall pressure','Oblique shock theory'}, 'Location','northwest');
title('Body-side wall pressure vs inviscid shock theory');
exportgraphics(f5, fullfile(figDir,['fig_wall_pressure_theory' tag '.png']), 'Resolution', 300);

%% Shock angle measurement (pressure threshold along vertical lines)
xs1 = 0.06:0.02:0.20;                 % sample stations for shock 1
ys1 = nan(size(xs1));
for i = 1:numel(xs1)
    yv = (interp1(bx, design.bodyY, xs1(i)) + 0.004):2e-4:0.25;
    pv = Fp(xs1(i)*ones(size(yv)), yv);
    j = find(pv > 1.6*design.atm.P, 1, 'last');
    if ~isempty(j), ys1(i) = yv(j); end
end
c1 = polyfit(xs1(~isnan(ys1)), ys1(~isnan(ys1)), 1);
beta1_cfd = atand(c1(1));

xs2 = 0.24:0.015:0.33;                % shock 2 stations
ys2 = nan(size(xs2));
p1 = design.atm.P*design.s1.pRatio;
for i = 1:numel(xs2)
    yv = (interp1(bx, design.bodyY, xs2(i)) + 0.004):2e-4:0.25;
    pv = Fp(xs2(i)*ones(size(yv)), yv);
    j = find(pv > 1.6*p1, 1, 'last');
    if ~isempty(j), ys2(i) = yv(j); end
end
c2 = polyfit(xs2(~isnan(ys2)), ys2(~isnan(ys2)), 1);
beta2_cfd = atand(c2(1)) ;            % angle from x-axis = d1 + beta2

%% Throat station metrics (mass-weighted)
xq = design.xSh + 0.002;
yv = (design.ySh+2e-5):2e-5:(design.yLip-2e-5);
Fu = scatteredInterpolant(x, y, u, 'linear', 'none');
Frho = scatteredInterpolant(x, y, rho, 'linear', 'none');
Fp0 = scatteredInterpolant(x, y, p0f, 'linear', 'none');
uq = Fu(xq*ones(size(yv)), yv); rq = Frho(xq*ones(size(yv)), yv);
p0q = Fp0(xq*ones(size(yv)), yv); Mq = FMa(xq*ones(size(yv)), yv);
w = rq.*uq; w(isnan(w)) = 0;
TPR_cfd = nansum(p0q.*w)/nansum(w) / (design.atm.P*(1+0.2*36)^3.5);
M3_cfd  = nansum(Mq.*w)/nansum(w);
mdot_cfd = nansum(w)*2e-5;

cmp = table( ...
    {'beta1 [deg]'; 'beta2+d1 [deg]'; 'TPR'; 'M throat'; 'mdot captured [kg/s/m]'}, ...
    [rad2deg(design.s1.beta); rad2deg(design.d1+design.s2.beta); design.TPR; ...
     design.M3; design.atm.rho*design.V0*design.Hcap], ...
    [beta1_cfd; beta2_cfd; TPR_cfd; M3_cfd; mdot_cfd], ...
    'VariableNames', {'Quantity','Theory','CFD'});
cmp.PctDiff = 100*(cmp.CFD - cmp.Theory)./cmp.Theory;
disp(cmp);
writetable(cmp, fullfile(resDir,['theory_vs_cfd' tag '.csv']));
fprintf('Saved comparison table and figures (%s).\n', prefix);

%% local
function f = draw_one(F, Xg, Yg, mask, design, cmap, ttl, clim_)
    if isa(F,'function_handle'), Z = F(Xg, Yg); else, Z = F(Xg, Yg); end
    Z(mask) = NaN;
    f = figure('Position',[60 60 1250 480],'Color','w');
    try, f.Theme = 'light'; catch, end %#ok<TRYNC>
    contourf(Xg*1000, Yg*1000, Z, 48, 'LineColor','none'); hold on;
    colormap(f, cmap); cb = colorbar; cb.Label.String = ttl;
    if ~isempty(clim_), clim(clim_); end
    plot(design.bodyX*1000, design.bodyY*1000, 'k-', 'LineWidth', 1.2);
    fill([design.cowlOutX fliplr(design.cowlInX)]*1000, ...
         [design.cowlOutY fliplr(design.cowlInY)]*1000, [0.5 0.5 0.5], 'EdgeColor','k');
    axis equal; xlim([-30 950]); ylim([0 220]);
    xlabel('x [mm]'); ylabel('y [mm]'); title(ttl);
end
