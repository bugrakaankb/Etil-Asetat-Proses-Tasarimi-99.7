function [Z, V, phi, HR, SR] = td_pr(i, P, T, sivi, p)
% [12] Peng-Robinson doi:10.1021/i160057a011.
% TD_PR  Peng-Robinson hal denklemi (SVNA Tablo 3.1); sivi = true -> en kucuk kok
Tr = T/p.Tc(i); Pr = P/p.Pc(i); w = p.w(i);
k  = 0.37464 + 1.54226*w - 0.26992*w^2;
a  = (1 + k*(1 - sqrt(Tr)))^2;
Om = 0.07780; Ps = 0.45724; sg = 1 + sqrt(2); ep = 1 - sqrt(2);
b  = Om*Pr/Tr; q = Ps*a/(Om*Tr); A = q*b; B = b;
r  = roots([1, -(1-B), A - 3*B^2 - 2*B, -(A*B - B^2 - B^3)]);
r  = real(r(abs(imag(r)) < 1e-9)); r = r(r > B);
if sivi, Z = min(r); else, Z = max(r); end
I  = log((Z + sg*b)/(Z + ep*b))/(sg - ep);
dlna = -k*sqrt(Tr)/sqrt(a);
GRr = Z - 1 - log(Z - b) - q*I;
HRr = Z - 1 + (dlna - 1)*q*I;
V  = Z*p.Rv*T/P; phi = exp(GRr);
HR = HRr*p.R*T; SR = (HRr - GRr)*p.R;
end
