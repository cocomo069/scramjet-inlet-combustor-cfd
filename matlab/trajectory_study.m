%TRAJECTORY_STUDY Flight corridor placement and altitude sensitivity.
%
% Part 1: hypersonic flight corridor (dynamic pressure bounds 20-95 kPa)
% on an altitude vs Mach map with the design point marked.
% Part 2: altitude sweep at M0 = 6 (24-36 km): dynamic pressure, captured
% mass flow, combustor entry pressure/temperature, unit Reynolds number,
% and quasi-1D thrust scaling.

clear; close all; clc;
load('design_point.mat','design');
g = 1.4; R = 287.0531;
figDir = fullfile('..','figures');

%% Part 1: flight corridor
Mv = linspace(3, 10, 200);
qLo = 20e3; qHi = 95e3;
hLo = zeros(size(Mv)); hHi = zeros(size(Mv));
for i = 1:numel(Mv)
    pLo = 2*qLo/(g*Mv(i)^2);   % static pressure needed for q = 20 kPa
    pHi = 2*qHi/(g*Mv(i)^2);
    hLo(i) = fzero(@(h) std_atm_p(h) - pLo, [10e3 60e3]);
    hHi(i) = fzero(@(h) std_atm_p(h) - pHi, [5e3 50e3]);
end

set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');
f1 = figure('Position',[70 70 850 520],'Color','w');
try, f1.Theme = 'light'; catch, end %#ok<TRYNC>
hold on; grid on; box on;
fill([Mv fliplr(Mv)], [hHi fliplr(hLo)]/1000, [0.85 0.9 1], ...
    'EdgeColor','none', 'FaceAlpha', 0.9);
plot(Mv, hLo/1000, 'b-', 'LineWidth', 1.4);
plot(Mv, hHi/1000, 'b-', 'LineWidth', 1.4);
plot(design.M0, design.alt/1000, 'rp', 'MarkerSize', 16, 'MarkerFaceColor','r');
text(design.M0+0.15, design.alt/1000, sprintf('  Design point (q = %.1f kPa)', ...
    design.q0/1000), 'FontSize', 11);
text(7.5, 38.5, 'q = 20 kPa', 'Color','b', 'Rotation', 8);
text(7.5, 26.5, 'q = 95 kPa', 'Color','b', 'Rotation', 8);
xlabel('Flight Mach number'); ylabel('Altitude [km]');
title('Hypersonic flight corridor (constant dynamic pressure bounds)');
exportgraphics(f1, fullfile(figDir,'fig_flight_corridor.png'), 'Resolution', 300);
fprintf('Saved fig_flight_corridor.png\n');

%% Part 2: altitude sweep at M0 = 6
hv = (24:0.5:36)*1000;  n = numel(hv);
q  = nan(1,n); md = nan(1,n); P3 = nan(1,n); T3 = nan(1,n); Re1 = nan(1,n);
for i = 1:n
    a = std_atm(hv(i));
    V = design.M0*a.a;
    q(i)  = 0.5*a.rho*V^2;
    md(i) = a.rho*V*design.Hcap;            % per unit width
    P3(i) = a.P*design.pr;                  % ratios fixed at M0 = 6
    T3(i) = a.T*design.Tr;
    Re1(i) = a.rho*V/a.mu;
end
% Thrust scales with captured mass flow at fixed M0 and ratios
Fdes = 923.5;                                % from quasi1d at 30 km [N/m]
mdDes = interp1(hv, md, 30000);
Fsc = Fdes*md/mdDes;

resT = table(hv'/1000, q'/1000, md', P3'/1000, T3', Re1', Fsc', ...
    'VariableNames', {'alt_km','q_kPa','mdot_kg_s_m','P3_kPa','T3_K', ...
    'Re_per_m','thrust_N_m'});
writetable(resT, 'trajectory_results.csv');
fprintf('Altitude sweep at M6: q %.1f-%.1f kPa, P3 %.1f-%.1f kPa\n', ...
    min(q)/1000, max(q)/1000, min(P3)/1000, max(P3)/1000);

f2 = figure('Position',[70 70 1150 620],'Color','w');
try, f2.Theme = 'light'; catch, end %#ok<TRYNC>
tl = tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
nexttile; plot(hv/1000, q/1000, 'k-', 'LineWidth', 1.6); grid on; hold on;
yline(20,'b--','q = 20 kPa'); yline(95,'b--','q = 95 kPa');
plot(30, design.q0/1000, 'ro', 'MarkerFaceColor','r');
xlabel('Altitude [km]'); ylabel('q [kPa]'); title('Dynamic pressure');
nexttile; plot(hv/1000, md, 'k-', 'LineWidth', 1.6); grid on; hold on;
plot(30, mdDes, 'ro', 'MarkerFaceColor','r');
xlabel('Altitude [km]'); ylabel('mdot [kg/s per m]'); title('Captured mass flow');
nexttile; plot(hv/1000, P3/1000, 'k-', 'LineWidth', 1.6); grid on; hold on;
yline(25,'r--','combustion stability floor \approx 25 kPa');
plot(30, interp1(hv,P3,30000)/1000, 'ro', 'MarkerFaceColor','r');
xlabel('Altitude [km]'); ylabel('P_3 [kPa]'); title('Combustor entry pressure');
nexttile; plot(hv/1000, Fsc, 'k-', 'LineWidth', 1.6); grid on; hold on;
plot(30, Fdes, 'ro', 'MarkerFaceColor','r');
xlabel('Altitude [km]'); ylabel('F [N per m width]'); title('Thrust (mass flow scaling)');
title(tl, 'Altitude sensitivity at M_0 = 6 (fixed geometry)', ...
    'FontName','Times New Roman');
exportgraphics(f2, fullfile(figDir,'fig_altitude_sensitivity.png'), 'Resolution', 300);
fprintf('Saved fig_altitude_sensitivity.png\n');

function p = std_atm_p(h)
    a = std_atm(h); p = a.P;
end
