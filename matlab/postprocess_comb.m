%POSTPROCESS_COMB Render reacting-flow CFD fields (H2 combustion case).
clear; close all; clc;
load('design_point.mat','design');
figDir = fullfile('..','figures');
resDir = fullfile('..','results');
set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');

T = readtable(fullfile(resDir,'combR_field.csv'), 'VariableNamingRule','preserve');
vn = lower(strtrim(T.Properties.VariableNames));
getx = @(name) T{:, strcmp(vn, name)};
x  = getx('x-coordinate'); y = getx('y-coordinate');
p  = getx('pressure');  Ts = getx('temperature');  Ma = getx('mach-number');
h2 = getx('h2'); o2 = getx('o2'); h2o = getx('h2o');
fprintf('Combustion field: %d cells. T range %.0f-%.0f K, max H2O %.3f\n', ...
    numel(x), min(Ts), max(Ts), max(h2o));

FMa = scatteredInterpolant(x, y, Ma, 'linear', 'none');
Fp  = scatteredInterpolant(x, y, p,  'linear', 'none');
FT  = scatteredInterpolant(x, y, Ts, 'linear', 'none');
Fh2 = scatteredInterpolant(x, y, h2, 'linear', 'none');
Fh2o= scatteredInterpolant(x, y, h2o,'linear', 'none');
dx = 5e-4;
[Xg, Yg] = meshgrid(-0.05:dx:design.xNozEnd, 0:dx:0.30);
bx = design.bodyX; bx = bx + (0:numel(bx)-1)*1e-9;
ybody = interp1(bx, design.bodyY, Xg(1,:), 'linear', -1);
maskBody = Yg < repmat(ybody, size(Yg,1), 1) & Xg > 0;
xc = [design.cowlOutX, fliplr(design.cowlInX)];
yc = [design.cowlOutY, fliplr(design.cowlInY)];
mask = maskBody | inpolygon(Xg, Yg, xc, yc);

figs = { ...
  {FT,  hot,   'Static temperature [K], reacting case', [200 2600], 'fig_comb_temperature.png', [0 950 0 220]}, ...
  {Fh2o,turbo, 'H_2O mass fraction', [0 0.25], 'fig_comb_h2o.png', [380 950 40 110]}, ...
  {Fh2, turbo, 'H_2 mass fraction', [0 0.5], 'fig_comb_h2.png', [430 750 60 105]}, ...
  {FMa, turbo, 'Mach number, reacting case', [0 6.5], 'fig_comb_mach.png', [0 950 0 220]}};
for k = 1:numel(figs)
    F = figs{k}{1}; cmap = figs{k}{2}; ttl = figs{k}{3};
    cl = figs{k}{4}; fn = figs{k}{5}; ax_ = figs{k}{6};
    Z = F(Xg, Yg); Z(mask) = NaN;
    f = figure('Position',[60 60 1250 480],'Color','w');
    try, f.Theme = 'light'; catch, end %#ok<TRYNC>
    contourf(Xg*1000, Yg*1000, Z, 48, 'LineColor','none'); hold on;
    colormap(f, cmap); cb = colorbar; cb.Label.String = ttl;
    clim(cl);
    plot(design.bodyX*1000, design.bodyY*1000, 'k-', 'LineWidth', 1.2);
    fill([design.cowlOutX fliplr(design.cowlInX)]*1000, ...
         [design.cowlOutY fliplr(design.cowlInY)]*1000, [0.5 0.5 0.5], 'EdgeColor','k');
    axis equal; xlim(ax_(1:2)); ylim(ax_(3:4));
    xlabel('x [mm]'); ylabel('y [mm]'); title(ttl);
    exportgraphics(f, fullfile(figDir, fn), 'Resolution', 300);
end
fprintf('Saved combustion contour figures.\n');

% wall pressure: reacting vs cold
W = readtable(fullfile(resDir,'combR_wall.csv'), 'VariableNamingRule','preserve');
wn = lower(strtrim(W.Properties.VariableNames));
xw = W{:, strcmp(wn,'x-coordinate')}; pw = W{:, strcmp(wn,'pressure')};
yw = W{:, strcmp(wn,'y-coordinate')};
onBody = abs(yw - interp1(bx, design.bodyY, xw, 'linear', 0)) < 5e-4;
xw = xw(onBody); pw = pw(onBody); [xw, is] = sort(xw); pw = pw(is);
Wc = readtable(fullfile(resDir,'coldinj2_wall.csv'), 'VariableNamingRule','preserve');
wnc = lower(strtrim(Wc.Properties.VariableNames));
xwc = Wc{:, strcmp(wnc,'x-coordinate')}; pwc = Wc{:, strcmp(wnc,'pressure')};
ywc = Wc{:, strcmp(wnc,'y-coordinate')};
onB = abs(ywc - interp1(bx, design.bodyY, xwc, 'linear', 0)) < 5e-4;
xwc = xwc(onB); pwc = pwc(onB); [xwc, is] = sort(xwc); pwc = pwc(is);

f5 = figure('Position',[70 70 950 460],'Color','w');
try, f5.Theme = 'light'; catch, end %#ok<TRYNC>
plot(xwc*1000, pwc/1000, 'k-', 'LineWidth', 1.2); hold on; grid on;
plot(xw*1000, pw/1000, 'r-', 'LineWidth', 1.2);
xline(design.xIsoEnd*1000, ':', 'injector');
xlabel('x [mm]'); ylabel('p_w [kPa]');
legend({'Cold flow','Reacting, \phi = 0.4'}, 'Location','northwest');
title('Body-side wall pressure: effect of heat release');
exportgraphics(f5, fullfile(figDir,'fig_comb_wall_pressure.png'), 'Resolution', 300);
fprintf('Saved combustion wall pressure comparison.\n');
