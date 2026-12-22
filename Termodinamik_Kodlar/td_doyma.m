function s = td_doyma(i, T, p)
% TD_DOYMA  Doyma ozellikleri: Psat, phisat, Z buhar, H^R buhar, Clapeyron dHbuh
s.Psat = td_psat(i, T, p);
[s.Zv, s.phisat, s.HRv] = td_buhar(i, s.Psat, T, p);
s.Vv = s.Zv*p.Rv*T/s.Psat;
s.Vl = td_vliq(i, T, s.Psat, p);
dPdT = (td_psat(i,T+1e-3,p) - td_psat(i,T-1e-3,p))/2e-3;
s.dHbuh = 0.1*T*(s.Vv - s.Vl)*dPdT;                 % J/mol (Clapeyron)
B = td_virial(i, T, p);
s.phisat_pitzer = exp(B*s.Psat/(p.Rv*T));
s.B = B;
end
