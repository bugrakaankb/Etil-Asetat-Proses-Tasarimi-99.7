function R = ea_kinetik_reaktor(Fin, kin)
% EA_KINETIK_REAKTOR  Izotermal sivi faz KINETIK reaktor (PFR), ChemCAD V6 KREA (U6) ile ayni tanim.
%  HAc + EtOH <-> EtOAc + H2O   (1 HAc, 2 EtOH, 3 EtOAc, 4 H2O)
%  ChemCAD V6 U6 KREA ayarlari (VBServer ile okundu, 20.12.2026):
%   reaktor tipi PFR (param 2 = 2), izotermal (param 4 = 1), T = 75 C (626,67 R),
%   V = 529,72 ft3 = 15,00 m3, dP = 1,25313 psi = 8,64 kPa, 2 tepkime (ileri + geri),
%   sivi tepkime isisi 441 236 Btu/h -> dHr = -3640 kJ/kmol (ea_denge_reaktor ile ayni).
%
%  Hiz ifadesi (hacim bazli, us yasasi, her tepkime 1. mertebe her reaktana gore):
%     r = k1 C_HAc C_EtOH - k2 C_EtOAc C_H2O          [kmol/(m3 h)]
%     k1 = A1 exp(-E1/RT),  k2 = A2 exp(-E2/RT)
%  kin.mod = 'us'   : yukaridaki us yasasi
%  kin.mod = 'lhhw' : Kirbaslar 2001 LH ifadesi r = k (CA CB - CE CW/K)/(CB + KW CW)
%  Derisimler C_i = F_i / Qv, Qv = sum(F_i Vm_i(T)) (ideal karisim, DIPPR 105 molar hacim; su TSD).
%
%  KALIBRASYON NOTU (KB-V6-1, onay bekliyor): ChemCAD V6'daki A ve E degerleri VBServer ile
%  okunamiyor (param 501/511 > 250). Varsayilan k1, V6 cikisini (EtOH 162,36 -> 34,47 kmol/h)
%  veren degere ayarlandi; k2 = k1/Kc, Kc = 4,0 (Kirbaslar 2001); E1 = E2 = 104 129 J/mol (Kirbaslar).
%  ChemCAD'e girilen A1/E1/A2/E2 bilinirse kin alanlarina yazilarak dogrudan kullanilir.
%
%  Girdi : Fin (kmol/h), kin (opsiyonel struct: T_C, V, mod, A1, E1, A2, E2, Tin_C, dHr, nadim)
%  Cikti : R.Fout, R.xi, R.X (EtOH donusumu), R.Xeq, R.yak (dengeye yaklasim), R.Qrx/R.Qduy/R.Q (kW),
%          R.Qv, R.tau_dk, R.prof (V, F, C, r) ...
if nargin < 2, kin = struct(); end
kin = varsay(kin);
Fin = double(Fin(:)); nu = [-1; -1; 1; 1];
T = kin.T_C + 273.15; Rg = 8.314;
k1 = kin.A1*exp(-kin.E1/(Rg*T)); k2 = kin.A2*exp(-kin.E2/(Rg*T));
Vm = molhacim(T);                                    % m3/kmol
hiz = @(F) hizf(F, Vm, k1, k2, kin);
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-10, 'NonNegative', 1:4);
Vgrid = linspace(0, kin.V, kin.nadim);
[Vp, Fp] = ode15s(@(V, F) nu*hiz(F), Vgrid, Fin, opts);
R.Fout = Fp(end, :).';
R.xi = R.Fout(3) - Fin(3);
lim = 2; if Fin(1) < Fin(2), lim = 1; end
R.X = R.xi/Fin(lim); R.lim = lim;
% denge (ayni hiz ifadesinin r = 0 kosulu)
fx = @(xi) hiz(Fin + nu*xi);
R.xieq = fzero(fx, [0 Fin(lim)*(1 - 1e-12)]); R.Xeq = R.xieq/Fin(lim); R.yak = R.xi/R.xieq;
R.k1 = k1; R.k2 = k2; R.Kc = k1/k2; R.kin = kin; R.T_C = kin.T_C; R.V = kin.V;
R.Qv = Fin.'*Vm; R.Qv_out = R.Fout.'*Vm;            % m3/h
R.tau_dk = kin.V/R.Qv*60;
R.Kx_out = R.Fout(3)*R.Fout(4)/(R.Fout(1)*R.Fout(2));
% isi yukleri (kW): tepkime + giris akiminin Tin -> T sogutulmasi (izotermal reaktor)
R.Qrx = R.xi*kin.dHr/3600;                           % kJ/kmol * kmol/h / 3600 = kW
R.Qduy = Fin.'*kin.Cpl(:)*(T - (kin.Tin_C + 273.15))/3600;   % J/(mol K)=kJ/(kmol K)
R.Q = R.Qrx + R.Qduy;                                % - : isi cekilmeli
R.Pout_kPa = kin.Pin_kPa - kin.dP_kPa;
% profil
C = Fp./(Fp*Vm); r = zeros(numel(Vp), 1);
for j = 1:numel(Vp), r(j) = hiz(Fp(j, :).'); end
R.prof.V = Vp; R.prof.F = Fp; R.prof.C = C; R.prof.r = r;
R.prof.X = (Fin(lim) - Fp(:, lim))/Fin(lim);
R.Vm = Vm;
end

% ----------------------------------------------------------------------
function kin = varsay(kin)
d.T_C = 75;                 % C, ChemCAD U6 param 7
d.V = 529.72*0.3048^3;      % m3, ChemCAD U6 param 9 (15,00 m3)
d.mod = 'us';
d.E1 = 104129; d.E2 = 104129;              % J/mol, Kirbaslar 2001
d.k1_75 = 0.640176;                         % m3/(kmol h), V6 cikisina kalibre (KB-V6-1)
d.Kc = 4.0;                                 % Kirbaslar 2001
d.Tin_C = 82;               % C, reaktor girisi (ChemCAD S8; on isitici U9 MATLAB'da yok)
d.Pin_kPa = 321; d.dP_kPa = 1.25313*6.894757;
d.dHr = -3640;              % kJ/kmol (ChemCAD U6 param 41 / xi)
d.Cpl = [123.1 112.3 170.7 75.3];           % J/(mol K), ea_props
d.KW = 3.7; d.k_lhhw = [];  % LHHW secenegi icin
d.nadim = 201;
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(kin, f{i}) || isempty(kin.(f{i})), kin.(f{i}) = d.(f{i}); end, end
Tr = 75 + 273.15; Rg = 8.314;
if ~isfield(kin, 'A1') || isempty(kin.A1), kin.A1 = kin.k1_75*exp(kin.E1/(Rg*Tr)); end
if ~isfield(kin, 'A2') || isempty(kin.A2), kin.A2 = kin.A1/kin.Kc*exp((kin.E2 - kin.E1)/(Rg*Tr)); end
end

function r = hizf(F, Vm, k1, k2, kin)
F = max(F, 0); C = F/(F.'*Vm);
switch kin.mod
    case 'us'
        r = k1*C(1)*C(2) - k2*C(3)*C(4);
    case 'lhhw'   % Kirbaslar 2001 (k: 1/dk, 27 g/L) -> hacim bazli 1/h
        k = kin.k_lhhw; r = 60*k*(C(1)*C(2) - C(3)*C(4)/kin.Kc)/(C(2) + kin.KW*C(4));
end
end

function Vm = molhacim(T)
% sivi molar hacimleri (m3/kmol): HAc, EtOH, EtOAc DIPPR 105 (td_veri, Perry 8. baski); su Thiesen-Scheel-Diesselhorst
q = td_veri(); idx = [2 1 3]; Vm = zeros(4, 1);
for k = 1:3, Vm(k) = td_dippr(idx(k), T, q)/1000; end
t = T - 273.15; rw = 1000*(1 - (t + 288.9414)/(508929.2*(t + 68.12963))*(t - 3.9863)^2);
Vm(4) = 18.015/rw;
end
