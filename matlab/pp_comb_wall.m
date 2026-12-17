%PP_COMB_WALL Wall pressure comparison: cold (started, inj mesh) vs reacting.
clear; close all;
load('design_point.mat','design');
figDir = fullfile('..','figures');
resDir = fullfile('..','results');
set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');
bx = design.bodyX; bx = bx + (0:numel(bx)-1)*1e-9;

getwall = @(fn) deal();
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
legend({'Cold flow (started)','Reacting, \phi = 0.4'}, 'Location','northwest');
title('Body-side wall pressure: effect of heat release (same mesh, started state)');
exportgraphics(f5, fullfile(figDir,'fig_comb_wall_pressure.png'), 'Resolution', 300);
fprintf('saved wall comparison\n');
