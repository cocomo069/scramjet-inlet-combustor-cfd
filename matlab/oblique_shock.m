function s = oblique_shock(M1, delta, g)
%OBLIQUE_SHOCK Weak-branch oblique shock relations.
%   s = OBLIQUE_SHOCK(M1, delta, g) returns a struct with the shock angle
%   and property ratios for an upstream Mach number M1, flow deflection
%   angle delta (radians) and ratio of specific heats g.
%
%   Fields: beta, Mn1, Mn2, M2, pRatio, TRatio, rhoRatio, p0Ratio

if nargin < 3, g = 1.4; end
if delta <= 0
    error('oblique_shock:badDelta', 'Deflection must be positive.');
end

% Maximum deflection for this Mach number (weak/strong boundary)
betaMin = asin(1/M1) + 1e-9;
thetaOf = @(b) atan(2*cot(b) .* (M1^2*sin(b).^2 - 1) ./ ...
                    (M1^2*(g + cos(2*b)) + 2));
betaMaxSearch = fminbnd(@(b) -thetaOf(b), betaMin, pi/2 - 1e-9);
deltaMax = thetaOf(betaMaxSearch);
if delta >= deltaMax
    error('oblique_shock:detached', ...
        'Deflection %.2f deg exceeds max %.2f deg at M = %.3f (detached shock).', ...
        rad2deg(delta), rad2deg(deltaMax), M1);
end

% Weak solution: root between betaMin and beta at deltaMax
f = @(b) thetaOf(b) - delta;
beta = fzero(f, [betaMin, betaMaxSearch]);

Mn1 = M1*sin(beta);
[Mn2, pR, TR, rhoR, p0R] = normal_shock(Mn1, g);
M2  = Mn2/sin(beta - delta);

s = struct('beta', beta, 'Mn1', Mn1, 'Mn2', Mn2, 'M2', M2, ...
           'pRatio', pR, 'TRatio', TR, 'rhoRatio', rhoR, ...
           'p0Ratio', p0R, 'deltaMax', deltaMax);
end
