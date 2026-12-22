function [Z, phi, HR, ydim] = td_asit(P, T, p)
% TD_ASIT  Asetik asit buhari: Marek kimyasal teorisi (ideal monomer + dimer karisimi)
% Z gorunur mol basina; phi = p1/P (fugasite = monomer kismi basinci); HR J/mol
K   = 10^(p.marekA + p.marekB/T) * 750.062;        % bar^-1
dHd = -p.R*log(10)*p.marekB;                       % J/mol dimer (van't Hoff)
p1  = (-1 + sqrt(1 + 4*K*P))/(2*K); p2 = K*p1^2;
Z   = P/(p1 + 2*p2);
phi = p1/P;
HR  = dHd*p2/(p1 + 2*p2);
ydim = p2/(p1 + p2);
end
