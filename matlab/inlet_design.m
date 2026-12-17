%INLET_DESIGN Two-ramp mixed-compression scramjet inlet design at Mach 6.
%
% Design methodology:
%   - Flight condition: M0 = 6.0 at 30 km (US Standard Atmosphere 1976).
%   - Two external ramp shocks plus one internal cowl shock.
%   - Ramp angles from the Oswatitsch criterion (equal normal Mach number
%     across all oblique shocks -> maximum total pressure recovery).
%   - Shock-on-lip: both ramp shocks focused on the cowl lip at design Mach.
%   - Cowl shock cancelled at the body-side shoulder (shock cancellation).
%   - Isolator sized with the Waltrup-Billig shock train correlation.
%   - Combustor: backward-facing step wall slot (Burrows-Kurkov style H2
%     injection) followed by a diverging section, then a SERN-style nozzle.
%
% Outputs: design_point.mat, flowpath CSVs for mesh generation, schematic
% figure, and a printed design table.

clear; close all; clc;
g   = 1.4;                 % ratio of specific heats
R   = 287.0531;            % J/kg-K
figDir = fullfile('..','figures');
outDir = fullfile('..','cases','geometry');

%% 1. Flight condition
M0  = 6.0;
alt = 30000;                       % m
atm = std_atm(alt);
V0  = M0*atm.a;
q0  = 0.5*atm.rho*V0^2;
Re1 = atm.rho*V0/atm.mu;           % unit Reynolds number [1/m]

fprintf('--- Flight condition ---\n');
fprintf('M0 = %.2f  alt = %.0f km  T = %.2f K  P = %.1f Pa  rho = %.5f kg/m^3\n', ...
    M0, alt/1000, atm.T, atm.P, atm.rho);
fprintf('V0 = %.1f m/s  q0 = %.2f kPa  Re/m = %.3e\n\n', V0, q0/1000, Re1);

%% 2. Ramp angles: Oswatitsch on the external shocks + target throat Mach
% A pure three-shock Oswatitsch optimum at M6 over-compresses (throat Mach
% 1.30, CR 13, fails Kantrowitz). Following Heiser & Pratt the burner entry
% Mach is held near M0/3 with margin, so the design system is:
%   (1) equal normal Mach across the two ramp shocks (Oswatitsch),
%   (2) Mach after the cowl shock equals the target throat Mach.
Mtarget = 2.70;
resid = @(d) design_residual(d, M0, Mtarget, g);
opts  = optimoptions('fsolve','Display','off','FunctionTolerance',1e-12);
dSol  = fsolve(resid, deg2rad([8 11]), opts);
d1 = dSol(1); d2 = dSol(2); d12 = d1 + d2;

s1 = oblique_shock(M0, d1, g);
s2 = oblique_shock(s1.M2, d2, g);
s3 = oblique_shock(s2.M2, d12, g);        % cowl shock, turns flow axial

TPR  = s1.p0Ratio*s2.p0Ratio*s3.p0Ratio;  % total pressure recovery
pr   = s1.pRatio*s2.pRatio*s3.pRatio;     % static pressure ratio
Tr   = s1.TRatio*s2.TRatio*s3.TRatio;     % static temperature ratio
M3   = s3.M2;                             % Mach entering isolator
T3   = atm.T*Tr;  P3 = atm.P*pr;

fprintf('--- Oswatitsch design (equal normal Mach) ---\n');
fprintf('delta1 = %.3f deg   delta2 = %.3f deg   cowl turn = %.3f deg\n', ...
    rad2deg(d1), rad2deg(d2), rad2deg(d12));
fprintf('beta1 = %.3f deg  beta2 = %.3f deg  beta3 = %.3f deg\n', ...
    rad2deg(s1.beta), rad2deg(s2.beta), rad2deg(s3.beta));
fprintf('Normal Mach numbers: %.4f  %.4f  %.4f\n', s1.Mn1, s2.Mn1, s3.Mn1);
fprintf('M after each shock:  %.4f  %.4f  %.4f\n', s1.M2, s2.M2, s3.M2);
fprintf('TPR = %.4f   p3/p0 = %.2f   T3/T0 = %.3f   M3 = %.3f\n', TPR, pr, Tr, M3);
fprintf('T3 = %.1f K   P3 = %.1f kPa\n\n', T3, P3/1000);

% Kinetic energy efficiency (numerical re-expansion to freestream pressure)
Tt0 = atm.T*(1 + 0.5*(g-1)*M0^2);
p03 = P3*(1 + 0.5*(g-1)*M3^2)^(g/(g-1));
Mre = sqrt(2/(g-1)*((p03/atm.P)^((g-1)/g) - 1));
Tre = Tt0/(1 + 0.5*(g-1)*Mre^2);
etaKE = (Mre^2*g*R*Tre)/(V0^2);
fprintf('Kinetic energy efficiency eta_KE = %.4f\n\n', etaKE);

%% 3. Geometry construction (shock-on-lip)
Hcap = 0.100;                              % capture height [m]
xLip = Hcap/tan(s1.beta);  yLip = Hcap;    % cowl lip on shock 1

% Ramp break point: shock 2 (angle d1+beta2 from x-axis) passes through lip
a2 = tan(d1 + s2.beta);
x1 = (Hcap - a2*xLip)/(tan(d1) - a2);
y1 = x1*tan(d1);

% Shoulder: cowl shock from lip (angle d12-beta3, negative slope) meets ramp 2
a3 = tan(d12 - s3.beta);
xSh = (y1 - yLip + a3*xLip - tan(d12)*x1)/(a3 - tan(d12));
ySh = yLip + a3*(xSh - xLip);
hTh = yLip - ySh;                          % throat height

CR  = Hcap/hTh;                            % overall contraction ratio
hLipEntry = yLip - (y1 + tan(d12)*(xLip - x1));  % duct height at lip station
ICR = hLipEntry/hTh;                       % internal contraction ratio

% Kantrowitz limit at cowl-entry Mach (self-starting check)
Mc = s2.M2;
[AstarA] = kantrowitz_limit(Mc, g);
fprintf('--- Geometry ---\n');
fprintf('Capture height = %.1f mm  Lip at x = %.1f mm\n', Hcap*1000, xLip*1000);
fprintf('Ramp break at x = %.1f mm  Shoulder at x = %.1f mm\n', x1*1000, xSh*1000);
fprintf('Throat height = %.2f mm  CR = %.3f  ICR = %.3f\n', hTh*1000, CR, ICR);
fprintf('Kantrowitz max ICR at Mc=%.2f: %.3f  ->  %s\n\n', Mc, 1/AstarA, ...
    string(ICR < 1/AstarA)+" (self-starting if true)");

%% 4. Isolator sizing (Waltrup-Billig, rectangular duct form)
theta  = 0.02*hTh;                         % momentum thickness estimate
Re3    = P3/(R*T3) * M3*sqrt(g*R*T3) / (1.458e-6*T3^1.5/(T3+110.4));
ReTh   = Re3*theta;
pRise  = 2.5;                              % design backpressure ratio p_b/p3
x      = pRise - 1;
Lwb    = hTh*sqrt(theta/hTh)*(50*x + 170*x^2)/((M3^2 - 1)*ReTh^0.25);
Liso   = max(0.008*round(1000*1.3*Lwb/8), 6*hTh);   % rounded, with margin
Liso   = max(Liso, 8*hTh);                 % at least 8 throat heights
fprintf('--- Isolator ---\n');
fprintf('Waltrup-Billig shock train length = %.1f mm (p ratio %.1f)\n', Lwb*1000, pRise);
fprintf('Selected isolator length = %.1f mm (%.1f throat heights)\n\n', Liso*1000, Liso/hTh);

%% 5. Combustor and nozzle geometry
hJet   = 0.0025;                           % H2 slot height (backward step) [m]
Lcomb  = 0.300;                            % combustor length [m]
divAng = deg2rad(3);                       % body-side divergence
Lnoz   = 0.150;                            % nozzle length [m]
nozAng = deg2rad(15);                      % body-side expansion angle

xIsoEnd  = xSh + Liso;
xCombEnd = xIsoEnd + Lcomb;
xNozEnd  = xCombEnd + Lnoz;

% Body (lower) wall polyline: LE -> ramp1 -> ramp2 -> shoulder -> isolator
% -> step down (H2 slot) -> diverging combustor -> nozzle
bodyX = [0, x1, xSh, xIsoEnd, xIsoEnd, ...
         xCombEnd, xNozEnd];
bodyY = [0, y1, ySh, ySh, ySh - hJet, ...
         ySh - hJet - Lcomb*tan(divAng), ...
         ySh - hJet - Lcomb*tan(divAng) - Lnoz*tan(nozAng)];

% Cowl inner (upper duct) wall: horizontal from lip to nozzle end
cowlInX = [xLip, xNozEnd];
cowlInY = [yLip, yLip];

% Cowl outer surface: 8 deg wedge for 40 mm, then horizontal
tCowl = 0.040*tan(deg2rad(8));
cowlOutX = [xLip, xLip + 0.040, xNozEnd];
cowlOutY = [yLip, yLip + tCowl, yLip + tCowl];

%% 6. Save design data
design = struct('M0',M0,'alt',alt,'atm',atm,'V0',V0,'q0',q0, ...
    'd1',d1,'d2',d2,'d12',d12,'s1',s1,'s2',s2,'s3',s3, ...
    'TPR',TPR,'pr',pr,'Tr',Tr,'M3',M3,'T3',T3,'P3',P3,'etaKE',etaKE, ...
    'Hcap',Hcap,'xLip',xLip,'yLip',yLip,'x1',x1,'y1',y1, ...
    'xSh',xSh,'ySh',ySh,'hTh',hTh,'CR',CR,'ICR',ICR, ...
    'theta',theta,'Lwb',Lwb,'Liso',Liso,'hJet',hJet, ...
    'Lcomb',Lcomb,'divAng',divAng,'Lnoz',Lnoz,'nozAng',nozAng, ...
    'xIsoEnd',xIsoEnd,'xCombEnd',xCombEnd,'xNozEnd',xNozEnd, ...
    'bodyX',bodyX,'bodyY',bodyY,'cowlInX',cowlInX,'cowlInY',cowlInY, ...
    'cowlOutX',cowlOutX,'cowlOutY',cowlOutY);
save('design_point.mat','design');
writematrix([bodyX(:) bodyY(:)], fullfile(outDir,'flowpath_body.csv'));
writematrix([cowlInX(:) cowlInY(:)], fullfile(outDir,'flowpath_cowl_inner.csv'));
writematrix([cowlOutX(:) cowlOutY(:)], fullfile(outDir,'flowpath_cowl_outer.csv'));

%% 7. Schematic figure
set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');
f = figure('Position',[80 80 1200 500],'Color','w');
try, f.Theme = 'light'; catch, end %#ok<TRYNC>
hold on; box on; axis equal;
mm = 1000;
% walls
plot(bodyX*mm, bodyY*mm, 'k-', 'LineWidth', 2);
plot(cowlInX*mm, cowlInY*mm, 'k-', 'LineWidth', 2);
fill([cowlOutX fliplr(cowlInX)]*mm, [cowlOutY fliplr(cowlInY)]*mm, ...
     [0.75 0.75 0.75], 'EdgeColor','k');
% shocks
hS1 = plot([0 xLip]*mm, [0 yLip]*mm, 'r--', 'LineWidth', 1.4);
plot([x1 xLip]*mm, [y1 yLip]*mm, 'r--', 'LineWidth', 1.4);
hS3 = plot([xLip xSh]*mm, [yLip ySh]*mm, 'b--', 'LineWidth', 1.4);
% ramp angle labels (clear space inside the wedge, rotated with the walls)
text(120*1000/1000, 6, sprintf('\\delta_1 = %.1f\\circ', rad2deg(d1)), ...
    'Rotation', rad2deg(d1), 'FontSize', 10, 'VerticalAlignment','top');
text(275, 34, sprintf('\\delta_2 = %.1f\\circ', rad2deg(d2)), ...
    'Rotation', rad2deg(d12), 'FontSize', 10, 'VerticalAlignment','top');
% design summary block in the empty upper-left region
info = {sprintf('M_0 = %.1f, 30 km  (q_0 = %.1f kPa)', M0, q0/1000), ...
        sprintf('\\beta_1 = %.1f\\circ   \\beta_2 = %.1f\\circ   \\beta_3 = %.1f\\circ', ...
            rad2deg(s1.beta), rad2deg(s2.beta), rad2deg(s3.beta)), ...
        sprintf('TPR = %.3f   CR = %.2f   M_{th} = %.2f', TPR, CR, M3)};
text(15, 262, info, 'FontSize', 10.5, 'VerticalAlignment','top');
% station lines (no inline labels) + labels in a clean row below the axis
xline(xSh*mm, ':'); xline(xIsoEnd*mm, ':'); xline(xCombEnd*mm, ':');
text(xSh*mm, -12, 'throat', 'HorizontalAlignment','center', 'FontSize', 9.5);
text(xIsoEnd*mm, -12, 'injector', 'HorizontalAlignment','center', 'FontSize', 9.5);
text(xCombEnd*mm, -12, 'nozzle inlet', 'HorizontalAlignment','center', 'FontSize', 9.5);
legend([hS1 hS3], {'Ramp shocks','Cowl shock'}, 'Location','northeast', 'Box','off');
xlim([-25 955]); ylim([-28 285]);
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('Mach %.0f mixed-compression scramjet flowpath (shock-on-lip design)', M0));
exportgraphics(f, fullfile(figDir,'fig_inlet_schematic.png'), 'Resolution', 300);
fprintf('Saved schematic to figures/fig_inlet_schematic.png\n');

%% Local functions
function r = design_residual(d, M0, Mtarget, g)
    d = abs(d);
    try
        t1 = oblique_shock(M0, d(1), g);
        t2 = oblique_shock(t1.M2, d(2), g);
        t3 = oblique_shock(t2.M2, d(1)+d(2), g);
        r = [t1.Mn1 - t2.Mn1; t3.M2 - Mtarget];
    catch
        r = [10; 10] + 100*d(:);   % penalize infeasible (detached) regions
    end
end

function AstarA = kantrowitz_limit(M, g)
    % Kantrowitz: normal shock at entry then choke; returns A*/A_entry
    [M2k,~,~,~,p0R] = normal_shock(M, g);
    AoAstar = 1/M2k*((2/(g+1))*(1+0.5*(g-1)*M2k^2))^((g+1)/(2*(g-1)));
    AstarA = 1/AoAstar*p0R^0; %#ok<NASGU>
    AstarA = 1/AoAstar;
end
