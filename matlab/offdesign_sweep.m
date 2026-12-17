%OFFDESIGN_SWEEP Off-design performance of the fixed-geometry Mach 6 inlet.
%
% Sweeps freestream Mach 4.0 to 7.0 with the geometry frozen at the design
% values from inlet_design.m. Computes shock angles, total pressure
% recovery, static ratios, throat Mach, kinetic energy efficiency and the
% geometric mass capture ratio (spillage below design Mach). Produces
% publication figures and a shock-structure animation (GIF + MP4).

clear; close all; clc;
load('design_point.mat','design');
g = 1.4; R = 287.0531;
figDir  = fullfile('..','figures');
animDir = fullfile('..','animations');

d1 = design.d1; d2 = design.d2; d12 = design.d12;
xLip = design.xLip; yLip = design.yLip;
x1 = design.x1; y1 = design.y1;

Msw = 4.0:0.05:7.0;  n = numel(Msw);
TPR = nan(1,n); PR = nan(1,n); TRv = nan(1,n); M3 = nan(1,n);
etaKE = nan(1,n); cap = nan(1,n);
B1 = nan(1,n); B2 = nan(1,n); B3 = nan(1,n);

atm = design.atm;  % altitude fixed at 30 km for the sweep
for i = 1:n
    M = Msw(i);
    try
        t1 = oblique_shock(M, d1, g);
        t2 = oblique_shock(t1.M2, d2, g);
        t3 = oblique_shock(t2.M2, d12, g);
    catch
        continue;   % detached somewhere: leave NaN
    end
    B1(i) = t1.beta; B2(i) = t2.beta; B3(i) = t3.beta;
    TPR(i) = t1.p0Ratio*t2.p0Ratio*t3.p0Ratio;
    PR(i)  = t1.pRatio*t2.pRatio*t3.pRatio;
    TRv(i) = t1.TRatio*t2.TRatio*t3.TRatio;
    M3(i)  = t3.M2;

    % kinetic energy efficiency
    V0  = M*atm.a;
    Tt0 = atm.T*(1 + 0.5*(g-1)*M^2);
    P3  = atm.P*PR(i);
    p03 = P3*(1 + 0.5*(g-1)*M3(i)^2)^(g/(g-1));
    Mre = sqrt(2/(g-1)*((p03/atm.P)^((g-1)/g) - 1));
    Tre = Tt0/(1 + 0.5*(g-1)*Mre^2);
    etaKE(i) = (Mre^2*g*R*Tre)/(V0^2);

    % geometric capture ratio
    y1shock = tan(B1(i))*xLip;              % shock 1 height at lip station
    if y1shock <= yLip + 1e-12
        cap(i) = 1.0;                       % shock at/below lip: full capture
    else
        % backtrace lip streamline: region 2 (angle d12) -> shock 2 ->
        % region 1 (angle d1) -> shock 1 -> freestream (horizontal)
        a2 = tan(d1 + B2(i));               % shock 2 slope (from ramp break)
        xA = (y1 - yLip + tan(d12)*xLip - a2*x1)/(tan(d12) - a2);
        yA = yLip + tan(d12)*(xA - xLip);
        xB = (yA - tan(d1)*xA)/(tan(B1(i)) - tan(d1));
        yB = tan(B1(i))*xB;
        cap(i) = max(min(yB/yLip, 1), 0);
    end
end

results = table(Msw', B1'*180/pi, B2'*180/pi, B3'*180/pi, TPR', PR', ...
    TRv', M3', etaKE', cap', 'VariableNames', {'M0','beta1_deg', ...
    'beta2_deg','beta3_deg','TPR','p_ratio','T_ratio','M_throat', ...
    'eta_KE','capture_ratio'});
writetable(results, 'offdesign_results.csv');
save('offdesign_results.mat','results');

iDes = find(abs(Msw-6)<1e-9);
fprintf('Sweep complete: %d points, %d valid.\n', n, nnz(~isnan(TPR)));
fprintf('At design M=6: TPR=%.4f  capture=%.3f  M3=%.3f (check vs %.3f)\n', ...
    TPR(iDes), cap(iDes), M3(iDes), design.M3);
fprintf('At M=4: TPR=%.4f  capture=%.3f  M3=%.3f\n', TPR(Msw==4), cap(Msw==4), M3(Msw==4));
fprintf('At M=7: TPR=%.4f  capture=%.3f  M3=%.3f\n', TPR(Msw==7), cap(Msw==7), M3(Msw==7));

%% Performance figure (2x3)
set(groot,'defaultAxesFontName','Times New Roman','defaultAxesFontSize',11, ...
          'defaultTextFontName','Times New Roman');
f = figure('Position',[60 60 1250 640],'Color','w');
try, f.Theme = 'light'; catch, end %#ok<TRYNC>
tl = tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

nexttile; plot(Msw, TPR, 'k-', 'LineWidth', 1.6); grid on;
xlabel('M_0'); ylabel('\pi_c = p_{0,3}/p_{0,0}'); title('Total pressure recovery');
hold on; plot(6, TPR(iDes), 'ro', 'MarkerFaceColor','r');

nexttile; plot(Msw, cap, 'k-', 'LineWidth', 1.6); grid on;
xlabel('M_0'); ylabel('A_0/A_c'); title('Mass capture ratio'); ylim([0.5 1.05]);
hold on; plot(6, cap(iDes), 'ro', 'MarkerFaceColor','r');

nexttile; plot(Msw, M3, 'k-', 'LineWidth', 1.6); grid on;
xlabel('M_0'); ylabel('M_3'); title('Throat Mach number');
hold on; plot(6, M3(iDes), 'ro', 'MarkerFaceColor','r');
yline(1,'r--','choking limit');

nexttile; plot(Msw, PR, 'k-', 'LineWidth', 1.6); grid on;
xlabel('M_0'); ylabel('p_3/p_0'); title('Static pressure ratio');
hold on; plot(6, PR(iDes), 'ro', 'MarkerFaceColor','r');

nexttile; plot(Msw, TRv, 'k-', 'LineWidth', 1.6); grid on;
xlabel('M_0'); ylabel('T_3/T_0'); title('Static temperature ratio');
hold on; plot(6, TRv(iDes), 'ro', 'MarkerFaceColor','r');

nexttile; plot(Msw, etaKE, 'k-', 'LineWidth', 1.6); grid on;
xlabel('M_0'); ylabel('\eta_{KE}'); title('Kinetic energy efficiency');
hold on; plot(6, etaKE(iDes), 'ro', 'MarkerFaceColor','r');

title(tl, 'Fixed-geometry inlet performance, Mach 4-7 at 30 km', ...
    'FontName','Times New Roman');
exportgraphics(f, fullfile(figDir,'fig_offdesign_performance.png'), 'Resolution', 300);
fprintf('Saved fig_offdesign_performance.png\n');

%% Shock-on-lip drift figure
f2 = figure('Position',[80 80 700 480],'Color','w');
try, f2.Theme = 'light'; catch, end %#ok<TRYNC>
plot(Msw, tan(B1)*xLip*1000, 'k-', 'LineWidth', 1.6); hold on; grid on;
yline(yLip*1000, 'r--', 'cowl lip height', 'LineWidth', 1.2);
xlabel('M_0'); ylabel('Shock 1 height at lip station [mm]');
title('Shock-on-lip condition drift with flight Mach number');
exportgraphics(f2, fullfile(figDir,'fig_shock_on_lip_drift.png'), 'Resolution', 300);
fprintf('Saved fig_shock_on_lip_drift.png\n');

%% Shock structure animation (GIF + MP4)
Manim = 4.0:0.05:7.0;
gifFile = fullfile(animDir,'anim_shock_structure.gif');
vidFile = fullfile(animDir,'anim_shock_structure.mp4');
v = VideoWriter(vidFile,'MPEG-4'); v.FrameRate = 12; v.Quality = 95; open(v);

fa = figure('Position',[60 60 1100 480],'Color','w');
try, fa.Theme = 'light'; catch, end %#ok<TRYNC>
mm = 1000;
for k = 1:numel(Manim)
    M = Manim(k);
    clf(fa); ax = axes(fa); hold(ax,'on'); box(ax,'on'); axis(ax,'equal');
    % geometry
    plot(ax, design.bodyX*mm, design.bodyY*mm, 'k-', 'LineWidth', 2);
    plot(ax, design.cowlInX*mm, design.cowlInY*mm, 'k-', 'LineWidth', 2);
    fill(ax, [design.cowlOutX fliplr(design.cowlInX)]*mm, ...
        [design.cowlOutY fliplr(design.cowlInY)]*mm, [0.75 0.75 0.75], 'EdgeColor','k');
    try
        t1 = oblique_shock(M, d1, g);
        t2 = oblique_shock(t1.M2, d2, g);
        t3 = oblique_shock(t2.M2, d12, g);
        % shock 1 from LE
        xs1 = min(yLip*1.35/tan(t1.beta), xLip*1.2);
        plot(ax, [0 xs1]*mm, [0 xs1*tan(t1.beta)]*mm, 'r-', 'LineWidth', 1.5);
        % shock 2 from ramp break
        a2 = tan(d1 + t2.beta);
        xs2 = min(x1 + (yLip*1.35 - y1)/a2, xLip*1.2);
        plot(ax, [x1 xs2]*mm, [y1, y1 + a2*(xs2-x1)]*mm, 'r-', 'LineWidth', 1.5);
        % cowl shock from lip down to body
        a3 = tan(d12 - t3.beta);
        xsh = (y1 - yLip + a3*xLip - tan(d12)*x1)/(a3 - tan(d12));
        ysh = yLip + a3*(xsh - xLip);
        if xsh > design.xSh, xsh = design.xSh*1.02; ysh = design.ySh; end
        plot(ax, [xLip xsh]*mm, [yLip ysh]*mm, 'b-', 'LineWidth', 1.5);
        tpr = t1.p0Ratio*t2.p0Ratio*t3.p0Ratio;
        txt = sprintf('M_0 = %.2f   \\pi_c = %.3f   M_3 = %.2f', M, tpr, t3.M2);
    catch
        txt = sprintf('M_0 = %.2f   (shock detached)', M);
    end
    text(ax, 30, 230, txt, 'FontSize', 13, 'FontName','Times New Roman');
    xlim(ax, [0 620]); ylim(ax, [-20 260]);
    xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]');
    title(ax, 'Shock structure vs flight Mach number (fixed geometry)');
    drawnow;
    fr = getframe(fa);
    writeVideo(v, fr);
    [A, map] = rgb2ind(frame2im(fr), 256);
    if k == 1
        imwrite(A, map, gifFile, 'gif', 'LoopCount', Inf, 'DelayTime', 1/12);
    else
        imwrite(A, map, gifFile, 'gif', 'WriteMode', 'append', 'DelayTime', 1/12);
    end
end
close(v);
fprintf('Saved animation GIF and MP4 to animations.\n');
