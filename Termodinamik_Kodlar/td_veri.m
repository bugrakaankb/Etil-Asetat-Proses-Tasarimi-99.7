function p = td_veri()
% TD_VERI  Tum sabitler, parametreler ve kaynaklari.
% Bilesen sirasi: 1 Etanol, 2 Asetik asit, 3 Etil asetat, 4 Su
% SVNA = Smith, Van Ness, Abbott, Introduction to Chemical Engineering Thermodynamics
p.T   = 298.15;          % K
p.R   = 8.314;           % J/mol/K
p.Rv  = 83.14;           % cm3 bar/mol/K
p.ATM = 1.01325;         % bar
p.Patm = [0.1:0.1:1.0, 2:10, 20];      % hesap basinclari, atm
p.ad   = {'Etanol','Asetik asit','Etil asetat','Su'};
p.dosya= {'Etanol','Asetik_asit','Etil_asetat','Su'};
p.nu   = [-1 -1 1 1];    % AcOH + EtOH -> EtOAc + H2O

% --- Kritik sabitler: SVNA Ek B, Tablo B.1 ---
% [1,6] Critical and molecular constants: compare doi:10.18434/T4D303. See KAYNAKLAR.md.
p.M  = [46.069 60.052 88.106 18.015];     % g/mol
p.Tc = [513.9 592.0 523.3 647.1];         % K
p.Pc = [61.48 57.86 38.80 220.55];        % bar
p.w  = [0.645 0.467 0.366 0.345];         % asentrik faktor
p.Zc = [0.240 0.211 0.255 0.229];
p.Vc = [167.0 179.7 286.0 55.9];          % cm3/mol

% --- Antoine ---
% tip 1: ln(P/kPa) = A - B/(t/C + C)    SVNA Tablo B.2
% tip 2: log10(P/bar) = A - B/(T/K + C) NIST WebBook (Polak & Mertl 1965)
% [1] EtOAc: doi:10.18434/T4D303, 288.73 to 348.98 K. Other three sets from SVNA.
p.antA = [16.8958 15.0717 4.22809 16.3872];
p.antB = [3795.17 3580.80 1245.702 3885.70];
p.antC = [230.918 224.650 -55.189 230.170];
p.antTip = [1 1 2 1];

% --- Sivi Cp (1 atm, 298.15 K) ---
% EtOH, H2O: SVNA Tablo C.3, Cp/R = A + B*T + C*T^2
% AcOH: NIST (Martin & Andon 1982) 123.1; EtOAc: NIST (1985-88 olcumleri) 169.3 J/mol/K
% [1,6] Auxiliary data, not the process Cp set. See KAYNAKLAR.md.
p.CpL3 = [33.866 -172.60e-3 349.17e-6; NaN NaN NaN; NaN NaN NaN; 8.712 1.25e-3 -0.18e-6];
p.CpLsabit = [NaN 123.1 169.3 NaN];
% Ideal gaz Cp, 298.15 K (thermo kutuphanesi, TRC/Poling korelasyonlari)
p.Cpig = [65.2042 63.4568 113.6557 33.5873];

% --- Olusum ozellikleri, sivi, 298.15 K: SVNA Tablo C.4; EtOAc: SVNA esterlesme ornegi ---
p.dHf = [-277690 -484500 -480000 -285830];   % J/mol
p.dGf = [-174780 -389900 -332200 -237129];   % J/mol

% --- Sivi hacmi modelleri ---
% vmod 1: Tait, referans hal denklemine uydurulmus (Su: IAPWS-95; Etanol: Schroeder 2014)
%         Vs(T) = polyval(a, T-298.15); B(T) = polyval(b, T-298.15) [bar]; C = 0.0894
%         (288-308 K, 0-25 bar araliginda en buyuk bagil hata ~1e-6)
% vmod 2: DIPPR 105 doymus yogunluk (Perry 8. baski) + Tait (Gardas ve ark. 2007, JCED 52, 737)
% vmod 3: DIPPR 105 doymus yogunluk (Perry 8. baski) + COSTALD (Thomson ve ark. 1982)
p.vmod = [1 3 2 1];
% [9] Fitted to EOS doi:10.1063/1.4895394 and doi:10.1063/1.1461829.
p.taitA = {[6.835347539699295e-07 1.0851522924821178e-04 0.0642937941154123 58.682335021972655], [], [], ...
           [-5.132685506655843e-07 8.812591767168142e-05 0.004645717454110896 18.06940979301163]};
p.taitB = {[0.011006937263928365 -5.217066872976387 767.8731025233831], [], [], ...
           [-0.1347181933831965 4.920674756757005 1971.4335076712748]};
p.taitC = 0.0894;
% DIPPR 105: rho [mol/m3] = C1 / C2^(1+(1-T/C3)^C4)
% [10] DIPPR 801 method doi:10.1016/S0378-3812(98)00341-0. Parameters per Perry.
p.dippr = [1628.8 0.27469 514.0 0.23178; 1448.6 0.25892 591.95 0.2529; 899.6 0.25856 523.3 0.278; NaN NaN NaN NaN];
% [11] doi:10.1021/je060339m and COSTALD doi:10.1002/aic.690280420.
p.gardas = [0.105 -179.70 82534.5];   % C, b1 [MPa], b2 [MPa K]; B = b1 + b2/T, P0 = 0.1 MPa

% --- Asetik asit buhar dimerlesmesi (Marek-Standart; Perry Bolum 13) ---
% log10 KD [mmHg^-1] = A + B/T
p.marekA = -10.421; p.marekB = 3166;

% --- Orijinal UNIFAC (Hansen ve ark. 1991) ---
% alt gruplar: CH3, CH2, OH, H2O, CH3COO, COOH
% [12] UNIFAC doi:10.1021/ie00058a017.
p.uR    = [0.9011 0.6744 1.0000 0.9200 1.9031 1.3013];
p.uQ    = [0.848  0.540  1.200  1.400  1.728  1.224 ];
p.uAna  = [1 1 2 3 4 5];   % ana grup indeksi: 1 CH2, 2 OH, 3 H2O, 4 CCOO, 5 COOH
p.uNu   = [1 1 1 0 0 0;    % Etanol
           1 0 0 0 0 1;    % Asetik asit
           1 1 0 0 1 0;    % Etil asetat
           0 0 0 1 0 0];   % Su
% a_mn (K): satir m, sutun n; sira CH2, OH, H2O, CCOO, COOH
p.uA = [  0.0    986.5  1318.0  232.1  663.5;
        156.4      0.0   353.5  101.1  199.0;
        300.0   -229.1     0.0   72.87 -14.09;
        114.8    245.4   200.8    0.0  660.2;
        315.3   -151.0   -66.17 -256.3   0.0];
end
