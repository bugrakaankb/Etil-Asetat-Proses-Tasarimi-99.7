function [B, dB, d2B] = td_virial(i, T, p)
% TD_VIRIAL  Pitzer genellestirilmis ikinci virial katsayisi (SVNA), cm3/mol
f = @(TT) p.Rv*p.Tc(i)/p.Pc(i) * ((0.083 - 0.422./(TT/p.Tc(i)).^1.6) + p.w(i)*(0.139 - 0.172./(TT/p.Tc(i)).^4.2));
B = f(T);
dB  = (f(T+0.01) - f(T-0.01))/0.02;
d2B = (f(T+0.5) - 2*f(T) + f(T-0.5))/0.25;
end
