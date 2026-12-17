function [M2, pR, TR, rhoR, p0R] = normal_shock(M1, g)
%NORMAL_SHOCK Normal shock property ratios for upstream Mach M1.
if nargin < 2, g = 1.4; end
M2   = sqrt((1 + 0.5*(g-1)*M1^2) / (g*M1^2 - 0.5*(g-1)));
pR   = 1 + 2*g/(g+1)*(M1^2 - 1);
rhoR = (g+1)*M1^2 / ((g-1)*M1^2 + 2);
TR   = pR/rhoR;
p0R  = ((g+1)*M1^2/((g-1)*M1^2 + 2))^(g/(g-1)) * ...
       ((g+1)/(2*g*M1^2 - (g-1)))^(1/(g-1));
end
