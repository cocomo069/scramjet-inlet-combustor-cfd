%QUASI1D_FLOWPATH Quasi-one-dimensional cycle model of the full scramjet.
%
% Stations: 0 freestream, 3 inlet throat / isolator entry, 3i isolator
% exit / injector, 4 combustor exit, 9 nozzle exit.
% Physics: Shapiro influence-coefficient ODE with simultaneous area change,
% wall friction (Fanno-type) and heat addition (Rayleigh-type). Heat
% release follows an exponential mixing-controlled schedule. Calorically
% perfect gas (gamma = 1.4) is retained for consistency with the shock
% analysis; this is recorded as a model limitation.
%
% Outputs: station table, thrust/Isp estimate, property distribution
% figure, and an equivalence-ratio sweep animation approaching thermal
% choking.

clear; close all; clc;
load('design_point.mat','design');
g = 1.4; R = 287.0531; cp = g*R/(g-1);
figDir  = fullfile('..','figures');
animDir = fullfile('..','animations');

%% Model inputs
cf    = 0.0020;           % skin friction coefficient (both walls)
etaB  = 0.90;             % combustion efficiency
hPR   = 119.95e6;         % H2 lower heating value [J/kg]
fst   = 0.0291;           % stoichiometric fuel/air ratio for H2
phi   = 0.40;             % design equivalence ratio (checked below)

atm = design.atm; M0 = design.M0;
V0  = M0*atm.a;
mdot = atm.rho*V0*design.Hcap;      % captured air per unit width [kg/s/m]

% Station 3 (throat) from inlet design
M3 = design.M3; T3 = design.T3; P3 = design.P3;
Tt3 = T3*(1 + 0.5*(g-1)*M3^2);
Tt0 = atm.T*(1 + 0.5*(g-1)*M0^2);

% Duct height distribution h(x), x measured from throat (shoulder)
hTh  = design.hTh; hJet = design.hJet;
Liso = design.Liso; Lcomb = design.Lcomb; Lnoz = design.Lnoz;
dive = design.divAng; noza = design.nozAng;
hFun = @(x) (x <= Liso).*hTh + ...
    (x > Liso & x <= Liso+Lcomb).*(hTh + hJet + tan(dive)*(x - Liso)) + ...
    (x > Liso+Lcomb).*(hTh + hJet + tan(dive)*Lcomb + tan(noza)*(x - Liso - Lcomb));
dhFun = @(x) (x > Liso & x <= Liso+Lcomb).*tan(dive) + (x > Liso+Lcomb).*tan(noza);
L = Liso + Lcomb + Lnoz;

%% Heat release schedule (mixing controlled, exponential)
f     = fst*phi;                        % fuel/air ratio
dTtTot = etaB*f*hPR/cp/(1+f);           % total temperature rise if fully burned
kMix  = 3.0;                            % mixing rate constant
etaC  = @(x) (x > Liso).*(1 - exp(-kMix*min(max((x-Liso)/Lcomb,0),1))) ...
             ./ (1 - exp(-kMix));
% Tt(x) = Tt3 + dTtTot * etaC(x); release only within combustor
dTtFun = @(x) (x > Liso & x <= Liso+Lcomb) .* ...
    dTtTot * kMix/Lcomb .* exp(-kMix*(x-Liso)/Lcomb) ./ (1 - exp(-kMix));

%% Quasi-1D ODE (Shapiro influence coefficients), state y = [M^2; Tt]
odef = @(x,y) shapiro_rhs(x, y, g, cf, hFun, dhFun, dTtFun);
opts = odeset('RelTol',1e-8,'AbsTol',1e-10,'Events',@(x,y) choke_event(x,y));
sol  = ode45(odef, [0 L], [M3^2; Tt3], opts);

if sol.x(end) < L - 1e-9
    error('Thermal choking at x = %.1f mm. Reduce phi (currently %.2f).', ...
        sol.x(end)*1000, phi);
end

x  = linspace(0, L, 800);
Y  = deval(sol, x);
M  = sqrt(Y(1,:)); Tt = Y(2,:);
T  = Tt./(1 + 0.5*(g-1)*M.^2);
h  = hFun(x);
mflow = mdot*(1 + f*etaC(x));                     % fuel mass added
P  = mflow./(h.*M).*sqrt(R*T/g);                  % from continuity
V  = M.*sqrt(g*R*T);

% Exit / performance
Ve = V(end); Pe = P(end); he = h(end);
F  = mflow(end)*Ve - mdot*V0 + (Pe - atm.P)*he;   % thrust per unit width [N/m]
mdotF = mdot*f;
Isp  = F/(mdotF*9.80665);
fprintf('--- Quasi-1D flowpath (phi = %.2f) ---\n', phi);
fprintf('mdot air = %.3f kg/s per m width, fuel = %.4f kg/s/m\n', mdot, mdotF);
fprintf('Isolator exit: M = %.3f, p = %.1f kPa, T = %.0f K\n', ...
    M(find(x<=Liso,1,'last')), P(find(x<=Liso,1,'last'))/1000, T(find(x<=Liso,1,'last')));
fprintf('Combustor exit: M = %.3f, p = %.1f kPa, T = %.0f K, Tt = %.0f K\n', ...
    M(find(x<=Liso+Lcomb,1,'last')), P(find(x<=Liso+Lcomb,1,'last'))/1000, ...
    T(find(x<=Liso+Lcomb,1,'last')), Tt(find(x<=Liso+Lcomb,1,'last')));
fprintf('Nozzle exit: M = %.3f, p = %.1f kPa, T = %.0f K, V = %.0f m/s\n', ...
    M(end), Pe/1000, T(end), Ve);
fprintf('Minimum Mach in duct = %.3f (thermal choking margin)\n', min(M));
fprintf('Thrust = %.1f N per m width   Isp = %.0f s   f = %.5f\n\n', F, Isp, f);

% Station summary table
stations = {'3 throat'; '3i injector'; '4 combustor exit'; '9 nozzle exit'};
idx = [1, find(x<=Liso,1,'last'), find(x<=Liso+Lcomb,1,'last'), numel(x)];
stTab = table(stations, x(idx)'*1000, M(idx)', P(idx)'/1000, T(idx)', Tt(idx)', ...
    'VariableNames', {'Station','x_mm','Mach','p_kPa','T_K','Tt_K'});
disp(stTab);
writetable(stTab, 'quasi1d_stations.csv');
save('quasi1d_results.mat','x','M','P','T','Tt','h','V','F','Isp','phi','f','mdot');

%% Property distribution figure
set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');
fg = figure('Position',[60 60 1150 700],'Color','w');
try, fg.Theme = 'light'; catch, end %#ok<TRYNC>
tl = tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
xmm = x*1000;
shade = @(ax) arrayfun(@(a,b,c) patch(ax,[a b b a]*1000,[ax.YLim(1) ax.YLim(1) ...
    ax.YLim(2) ax.YLim(2)], c*[1 1 1], 'FaceAlpha',0.08,'EdgeColor','none'), ...
    [0 Liso Liso+Lcomb],[Liso Liso+Lcomb L],[0 0.5 0]);

ax1 = nexttile; plot(xmm, M, 'k-', 'LineWidth', 1.6); grid on; hold on;
xlabel('x from throat [mm]'); ylabel('M'); title('Mach number'); yline(1,'r--');
ax2 = nexttile; plot(xmm, P/1000, 'k-', 'LineWidth', 1.6); grid on; hold on;
xlabel('x from throat [mm]'); ylabel('p [kPa]'); title('Static pressure');
ax3 = nexttile; hT = plot(xmm, T, 'k-', 'LineWidth', 1.6); grid on; hold on;
hTt = plot(xmm, Tt, 'k--', 'LineWidth', 1.2);
legend([hT hTt], {'T','T_t'}, 'Location','southeast', 'Box','off', 'AutoUpdate','off');
xlabel('x from throat [mm]'); ylabel('T [K]'); title('Temperature');
ax4 = nexttile; plot(xmm, h*1000, 'k-', 'LineWidth', 1.6); grid on; hold on;
xlabel('x from throat [mm]'); ylabel('h [mm]'); title('Duct height');
% station lines: label only once (top-left tile), plain lines elsewhere
xline(ax1, Liso*1000, ':', 'injector', 'FontSize', 9, 'FontName','Times New Roman', ...
    'LabelVerticalAlignment','bottom', 'LabelHorizontalAlignment','right');
xline(ax1, (Liso+Lcomb)*1000, ':', 'nozzle', 'FontSize', 9, 'FontName','Times New Roman', ...
    'LabelVerticalAlignment','bottom', 'LabelHorizontalAlignment','right');
for ax = [ax2 ax3 ax4]
    xline(ax, Liso*1000, ':'); xline(ax, (Liso+Lcomb)*1000, ':');
end
title(tl, sprintf('Quasi-1D flowpath at M_0 = %.0f, \\phi = %.2f', M0, phi), ...
    'FontName','Times New Roman');
exportgraphics(fg, fullfile(figDir,'fig_quasi1d_distributions.png'), 'Resolution', 300);
fprintf('Saved fig_quasi1d_distributions.png\n');

%% Equivalence ratio sweep + thermal choking animation
phiSweep = 0.05:0.05:1.0;
Fsw = nan(size(phiSweep)); IspSw = nan(size(phiSweep));
Mmin = nan(size(phiSweep)); phiChoke = NaN;
gifFile = fullfile(animDir,'anim_thermal_choking.gif');
vidFile = fullfile(animDir,'anim_thermal_choking.mp4');
v = VideoWriter(vidFile,'MPEG-4'); v.FrameRate = 4; v.Quality = 95; open(v);
fa = figure('Position',[60 60 950 460],'Color','w');
try, fa.Theme = 'light'; catch, end %#ok<TRYNC>

for k = 1:numel(phiSweep)
    fk = fst*phiSweep(k);
    dTtk = etaB*fk*hPR/cp/(1+fk);
    dTtFk = @(x) (x > Liso & x <= Liso+Lcomb) .* ...
        dTtk * kMix/Lcomb .* exp(-kMix*(x-Liso)/Lcomb) ./ (1 - exp(-kMix));
    odek = @(xx,yy) shapiro_rhs(xx, yy, g, cf, hFun, dhFun, dTtFk);
    solk = ode45(odek, [0 L], [M3^2; Tt3], opts);
    choked = solk.x(end) < L - 1e-9;
    xk = linspace(0, solk.x(end), 500);  Yk = deval(solk, xk);
    Mk = sqrt(Yk(1,:));
    Mmin(k) = min(Mk);
    if ~choked
        Tk = Yk(2,:)./(1 + 0.5*(g-1)*Mk.^2);
        mfk = mdot*(1 + fk*etaC(xk));
        Pk = mfk./(hFun(xk).*Mk).*sqrt(R*Tk/g);
        Vk = Mk.*sqrt(g*R*Tk);
        Fsw(k) = mfk(end)*Vk(end) - mdot*V0 + (Pk(end)-atm.P)*hFun(xk(end));
        IspSw(k) = Fsw(k)/(mdot*fk*9.80665);
    elseif isnan(phiChoke)
        phiChoke = phiSweep(k);
    end
    % animation frame
    clf(fa); ax = axes(fa); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    plot(ax, xk*1000, Mk, 'k-', 'LineWidth', 1.8);
    yline(ax, 1, 'r--', 'M = 1', 'LineWidth', 1.2);
    xline(ax, Liso*1000, ':', 'injector'); xline(ax, (Liso+Lcomb)*1000, ':', 'nozzle');
    xlim(ax, [0 L*1000]); ylim(ax, [0 4.2]);
    xlabel(ax, 'x from throat [mm]'); ylabel(ax, 'M');
    if choked
        title(ax, sprintf('\\phi = %.2f  THERMALLY CHOKED at x = %.0f mm', ...
            phiSweep(k), solk.x(end)*1000), 'Color', [0.7 0 0]);
    else
        title(ax, sprintf('\\phi = %.2f  min M = %.2f  thrust = %.0f N/m', ...
            phiSweep(k), Mmin(k), Fsw(k)));
    end
    drawnow; fr = getframe(fa); writeVideo(v, fr);
    [A, map] = rgb2ind(frame2im(fr), 256);
    if k == 1
        imwrite(A, map, gifFile, 'gif', 'LoopCount', Inf, 'DelayTime', 0.4);
    else
        imwrite(A, map, gifFile, 'gif', 'WriteMode','append', 'DelayTime', 0.4);
    end
end
close(v);
fprintf('phi sweep done. Thermal choking first occurs at phi = %.2f\n', phiChoke);

fg2 = figure('Position',[60 60 900 420],'Color','w');
try, fg2.Theme = 'light'; catch, end %#ok<TRYNC>
yyaxis left; plot(phiSweep, Fsw, 'o-', 'LineWidth', 1.4); ylabel('Thrust [N per m width]');
yyaxis right; plot(phiSweep, Mmin, 's-', 'LineWidth', 1.4); ylabel('Minimum duct Mach');
yline(1,'r--');
xlabel('\phi'); grid on;
title('Thrust and thermal choking margin vs equivalence ratio');
if ~isnan(phiChoke), xline(phiChoke,'r:','choked','LineWidth',1.2); end
exportgraphics(fg2, fullfile(figDir,'fig_phi_sweep.png'), 'Resolution', 300);
fprintf('Saved fig_phi_sweep.png and animations.\n');

%% Local functions
function dy = shapiro_rhs(x, y, g, cf, hFun, dhFun, dTtFun)
    M2 = max(y(1), 1e-6); Tt = y(2);
    h  = hFun(x); dh = dhFun(x); dTt = dTtFun(x);
    Dh = 2*h;                                   % hydraulic diameter, 2D duct
    psi = 1 + 0.5*(g-1)*M2;
    dM2 = M2 * ( -2*psi/(1-M2) * dh/h ...
                 + (1+g*M2)*psi/(1-M2) * dTt/Tt ...
                 + g*M2*psi/(1-M2) * 4*cf/Dh );
    dy = [dM2; dTt];
end

function [val, isterm, dir_] = choke_event(~, y)
    val = y(1) - 1.02;    % stop just above M = 1 (thermal choking)
    isterm = 1; dir_ = -1;
end
