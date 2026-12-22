function [Fout, Q, X, Xeq, K] = ea_denge_reaktor(Fin, T_C, yak)
% EA_DENGE_REAKTOR  Izotermal sivi faz DENGE reaktoru (v3, ChemCAD EREA ile ayni tanim).
%  HAc + EtOH <-> EtOAc + H2O,  Keq = exp(A + B/T)  (T, K; mol kesri bazli, Keq = Kx)
%   A = 0,129364, B = 437,6 K  ->  K(75 C) = 4,00 (Kirbaslar 2001, Kc = 4).
%   B, termodinamik Ka(25 C) = 6,524 ve Ka(75 C) = 5,284'ten van't Hoff ile bulundu
%   (reaktor_7b_log.txt): B = -dHr/R, dHr = -3,64 kJ/mol.
%  Dn = 0 oldugu icin ideal sivida Kc = Kx; ea_reactor (Kc = 4) ile ayni denge verilir.
%  Donusum dengeye yaklasimla verilir: X = yak*Xeq (yak = 0,95; ChemCAD "frac approach").
%  Girdi : Fin (kmol/h, [HAc; EtOH; EtOAc; H2O]), T_C (C, varsayilan 75), yak (varsayilan 0,95)
%  Cikti : Fout (kmol/h), Q = tepkime isisi yuku (kW, - : isi cekilmeli), X, Xeq, K
if nargin < 2 || isempty(T_C), T_C = 75; end
if nargin < 3 || isempty(yak), yak = 0.95; end
A = 0.129364; B = 437.6; dHr = -3640;          % dHr: kJ/kmol
Fin = double(Fin(:)); nu = [-1; -1; 1; 1];
T = T_C + 273.15; K = exp(A + B/T);
lim = 2; if Fin(1) < Fin(2), lim = 1; end      % sinirlayici reaktan (normalde EtOH)
xmax = Fin(lim)*(1 - 1e-12);
f = @(xi) (Fin(3) + xi).*(Fin(4) + xi) - K*(Fin(1) - xi).*(Fin(2) - xi);
xieq = fzero(f, [0 xmax]);
xi = yak*xieq;
Fout = Fin + nu*xi;
Xeq = xieq/Fin(lim); X = xi/Fin(lim);
Q = xi*dHr/3600;                               % kW
end
