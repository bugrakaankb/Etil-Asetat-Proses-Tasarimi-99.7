function V = td_vliq(i, T, P, p)
% TD_VLIQ  Sivi molar hacmi V(T,P), cm3/mol. P: bar
ps = td_psat(i, T, p);
switch p.vmod(i)
    case 1   % Tait, referans EOS'a uydurulmus
        t  = T - 298.15;
        Vs = polyval(p.taitA{i}, t);
        B  = polyval(p.taitB{i}, t);
        Pe = max(P, ps);
        V  = Vs .* (1 - p.taitC*log((B + Pe)./(B + ps)));
    case 2   % DIPPR + Tait (Gardas 2007), P0 = 0.1 MPa
        g  = p.gardas; Bt = g(2) + g(3)/T;
        V  = td_dippr(i, T, p) .* (1 - g(1)*log((Bt + P/10)./(Bt + 0.1)));
    case 3   % DIPPR + COSTALD sikistirilmis sivi
        Vs = td_dippr(i, T, p);
        tau = 1 - T/p.Tc(i); w = p.w(i);
        e  = exp(4.79594 + 0.250047*w + 1.14188*w^2);
        beta = p.Pc(i)*(-1 - 9.070217*tau^(1/3) + 62.45326*tau^(2/3) - 135.1102*tau + e*tau^(4/3));
        C  = 0.0861488 + 0.0344483*w;
        Pe = max(P, ps);
        V  = Vs .* (1 - C*log((beta + Pe)./(beta + ps)));
end
end
