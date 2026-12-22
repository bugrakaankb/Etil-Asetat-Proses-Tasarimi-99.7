function [lnphi, GR, HR, SR, poyn] = td_sivi(i, P, T, p)
% TD_SIVI  Sikistirilmis sivinin artik ozellikleri (iki adimli yol, SVNA)
% f = phisat*Psat*exp(int V dP/RT);  H^R = H^R(doymus buhar) - dHbuh + int(V - T dV/dT)dP
s  = td_doyma(i, T, p);
IV = integral(@(x) td_vliq(i,T,x,p), s.Psat, P, 'ArrayValued', true);
IH = integral(@(x) td_vliq(i,T,x,p) - T*td_turev(i,T,x,p), s.Psat, P, 'ArrayValued', true);
lnphi = log(s.phisat*s.Psat/P) + IV/(p.Rv*T);
GR = p.R*T*lnphi;
HR = s.HRv - s.dHbuh + 0.1*IH;
SR = (HR - GR)/T;
poyn = exp(IV/(p.Rv*T));
end
