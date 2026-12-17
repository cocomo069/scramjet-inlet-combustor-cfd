function atm = std_atm(h)
%STD_ATM US Standard Atmosphere 1976 properties at geometric altitude h [m].
%   Uses the Aerospace Toolbox when available, manual layers otherwise.
try
    [T, a, P, rho] = atmosisa(h);
catch
    % Manual ISA up to 47 km
    g0 = 9.80665; R = 287.0531;
    hb = [0 11000 20000 32000 47000];
    Lb = [-0.0065 0 0.001 0.0028];
    Tb = 288.15; Pb = 101325;
    T = Tb; P = Pb;
    for i = 1:numel(Lb)
        hTop = min(h, hb(i+1));
        dh = hTop - hb(i);
        if Lb(i) == 0
            P = P*exp(-g0*dh/(R*T));
        else
            Tnew = T + Lb(i)*dh;
            P = P*(Tnew/T)^(-g0/(Lb(i)*R));
            T = Tnew;
        end
        if h <= hb(i+1), break; end
    end
    rho = P/(R*T); a = sqrt(1.4*R*T);
end
atm = struct('h', h, 'T', T, 'P', P, 'rho', rho, 'a', a, ...
             'mu', 1.458e-6*T^1.5/(T + 110.4));  % Sutherland
end
