%% Izotermal PBR Reaktorde Purolite CT179 vs. Amberlyst 15 Donusum Karsilastirmasi
% Sicaklik: 75 C (348.15 K)
% Reaksiyon: HAc + EtOH <-> EtAc + H2O
% Kullanicinin kodu (20.12.2026). Eklenen tek sey: sonuc kaydi (Degerler/katalizor_karsilastirma.txt)
% ve grafik kaydi (Degerler/grafikler/katalizor_karsilastirma.png).

clear; clc; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
kok = fileparts(here); degd = fullfile(kok, 'Degerler'); grd = fullfile(degd, 'grafikler');
logf = fullfile(degd, 'katalizor_karsilastirma.txt'); if exist(logf,'file'), delete(logf); end
diary(logf); diary on;

%% 1. Proses ve Isletme Parametreleri (SI Birimleri)
T = 75 + 273.15;          % Reaktor sicakligi [K]
R = 8.314;                % Evrensel gaz sabiti [kJ/(kmol*K)]

% Besleme secimi: 'proses' = ChemCAD V6 ile ayni MATLAB tam proses cozumundeki reaktor girisi
%                 (Degerler/proses_v6.mat, A.Fr; taze besleme + asit geri donusu + T-103 distilati)
%                 'ornek'  = ilk surumdeki esmolar ornek besleme (0,055 / 0,055 kmol/s)
besleme = 'proses';
switch besleme
    case 'proses'
        Mp = load(fullfile(degd, 'proses_v6.mat'), 'A');
        Fr = Mp.A.Fr(:)/3600;                 % kmol/h -> kmol/s, sira [HAc EtOH EtOAc H2O]
        F_HAc0 = Fr(1); F_EtOH0 = Fr(2); F_EtAc0 = Fr(3); F_H2O0 = Fr(4);
    case 'ornek'
        F_HAc0  = 0.055;          % Asetik asit beslemesi [kmol/s]
        F_EtOH0 = 0.055;          % Etanol beslemesi [kmol/s]
        F_EtAc0 = 0.000;          % Etil asetat beslemesi [kmol/s]
        F_H2O0  = 0.000;          % Su beslemesi [kmol/s]
end
F_tot0  = F_HAc0 + F_EtOH0 + F_EtAc0 + F_H2O0; % Toplam molar debi [kmol/s]

W_ref = 2500;             % ilk surumdeki katalizor kutlesi [kg]
W_V6  = 610*529.72*0.3048^3;   % V6 reaktor yatagi: 15,00 m3 x 610 kg/m3 (Amberlyst 15DRY yigin yogunlugu) [kg]
W_max = W_V6;             % integrasyon ust siniri [kg]
fprintf('Besleme (%s): HAc %.4f, EtOH %.4f, EtOAc %.4f, H2O %.4f kmol/s (toplam %.2f kmol/h)\n', besleme, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0*3600);

%% 2. Kinetik Parametreler (T = 348.15 K)
% --- A) Purolite CT179 (Hangx vd., 2001 - Mol Kesri Bazli PH Model) ---
k1_CT179  = 4.24e3 * exp(-48300 / (R * T));  % [kmol/(kg_cat*s)]
km1_CT179 = 4.55e5 * exp(-66200 / (R * T));  % [kmol/(kg_cat*s)]

% --- B) Amberlyst 15 (Popken vd., 2000 - Aktivite Bazli PH Model) ---
k1_Amb15  = 1.895e4 * exp(-59230 / (R * T)); % [kmol/(kg_cat*s)]
km1_Amb15 = 4.590e3 * exp(-59300 / (R * T)); % [kmol/(kg_cat*s)]

%% 3. PBR Diferansiyel Denklemlerinin Cozumu (ode45)
W_span = [0 W_max];
X0 = 0; % Reaktor girisinde donusum = 0

% Purolite CT179 cozumu
[W_ct, X_ct] = ode45(@(W, X) pbr_ode_ct179(W, X, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0, k1_CT179, km1_CT179), W_span, X0);

% Amberlyst 15 cozumu (NRTL aktivite katsayilari ile)
[W_amb, X_amb] = ode45(@(W, X) pbr_ode_amb15(W, X, T, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0, k1_Amb15, km1_Amb15), W_span, X0);

%% 4. Sonuclarin Ekrana Yazdirilmasi
fprintf('=================================================================\n');
fprintf('  75 C (%.2f K) IZOTERMAL PBR KATALIZOR KARSILASTIRMASI\n', T);
fprintf('=================================================================\n');
fprintf('Purolite CT179 -> k1 = %.4e | k-1 = %.4e [kmol/(kg*s)]\n', k1_CT179, km1_CT179);
fprintf('Amberlyst 15   -> k1 = %.4e | k-1 = %.4e [kmol/(kg*s)]\n', k1_Amb15, km1_Amb15);
fprintf('-----------------------------------------------------------------\n');
% dengede donusum (her modelin kendi hiz ifadesinde r = 0); sinirlayici reaktan EtOH -> X_HAc <= F_EtOH0/F_HAc0
Xlim = min(1, F_EtOH0/F_HAc0)*(1 - 1e-9);
Xeq_ct  = fzero(@(X) pbr_ode_ct179(0, X, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0, k1_CT179, km1_CT179), [0 Xlim]);
Xeq_amb = fzero(@(X) pbr_ode_amb15(0, X, T, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0, k1_Amb15, km1_Amb15), [0 Xlim]);
Xc = @(W) interp1(W_ct, X_ct, W); Xa = @(W) interp1(W_amb, X_amb, W); XE = @(X) X*F_HAc0/F_EtOH0;
fprintf('%-38s %14s %14s\n', '', 'CT179', 'Amberlyst 15');
fprintf('%-38s %13.2f%% %13.2f%%\n', sprintf('X_HAc,   W = %.0f kg', W_ref), 100*Xc(W_ref), 100*Xa(W_ref));
fprintf('%-38s %13.2f%% %13.2f%%\n', sprintf('X_EtOH,  W = %.0f kg', W_ref), 100*XE(Xc(W_ref)), 100*XE(Xa(W_ref)));
fprintf('%-38s %13.2f%% %13.2f%%\n', sprintf('X_HAc,   W = %.0f kg (V6 yatagi)', W_V6), 100*X_ct(end), 100*X_amb(end));
fprintf('%-38s %13.2f%% %13.2f%%\n', sprintf('X_EtOH,  W = %.0f kg (V6 yatagi)', W_V6), 100*XE(X_ct(end)), 100*XE(X_amb(end)));
fprintf('%-38s %13.2f%% %13.2f%%\n', 'X_HAc denge (modelin kendi K''si)', 100*Xeq_ct, 100*Xeq_amb);
fprintf('%-38s %13.2f%% %13.2f%%\n', 'X_EtOH denge', 100*XE(Xeq_ct), 100*XE(Xeq_amb));
fprintf('%-38s %13.3f %13.3f\n', 'Dengeye yaklasim (V6 yatagi)', X_ct(end)/Xeq_ct, X_amb(end)/Xeq_amb);
fprintf('%-38s %13.2f %13.2f\n', 'EtOAc uretimi xi (kmol/h, V6 yatagi)', 3600*F_HAc0*X_ct(end), 3600*F_HAc0*X_amb(end));
fprintf('Karsilastirma: ChemCAD V6 / MATLAB kinetik reaktor (Amberlyst 15, kalibre) X_EtOH = %%78,20, xi = 127,92 kmol/h\n');
fprintf('=================================================================\n');

if X_ct(end) > X_amb(end)
    fprintf('SONUC: 75 C sicaklikta Purolite CT179 daha yuksek donusum vermektedir.\n');
else
    fprintf('SONUC: 75 C sicaklikta Amberlyst 15 daha yuksek donusum vermektedir.\n');
end

%% 5. Grafiksel Karsilastirma
fg = figure('Color', 'w', 'Position', [150, 150, 1100, 480]);
for sp = 1:2
    subplot(1,2,sp);
    if sp == 1, c = 1; yl = 'Asetik Asit Dönüşümü, X_{HAc} [%]'; else, c = F_HAc0/F_EtOH0; yl = 'Etanol Dönüşümü, X_{EtOH} [%]'; end
    plot(W_ct, X_ct*100*c, 'b-', 'LineWidth', 2.2); hold on;
    plot(W_amb, X_amb*100*c, 'r--', 'LineWidth', 2.2);
    yline(Xeq_ct*100*c, 'b:', 'LineWidth', 1.2); yline(Xeq_amb*100*c, 'r:', 'LineWidth', 1.2);
    xline(W_ref, 'k:', sprintf('%.0f kg', W_ref)); xline(W_V6, 'k-.', 'V6 yatağı');
    grid on;
    xlabel('Kuru Katalizör Kütlesi, W [kg]', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel(yl, 'FontSize', 11, 'FontWeight', 'bold');
    if sp == 1
        legend('Purolite CT179 (Hangx vd., 2001)', 'Amberlyst 15 (Pöpken vd., 2000)', 'CT179 denge', 'Amberlyst 15 denge', 'Location', 'southeast', 'FontSize', 9);
    end
    ylim([0 100*c*Xlim*1.05]);
end
sgtitle(sprintf('75 °C İzotermal PBR – Proses beslemesi (%.1f kmol/h) – Purolite CT179 vs. Amberlyst 15', F_tot0*3600), 'FontSize', 12);

% --- eklenen kayit ---
try, theme(fg, 'light'); catch, end   % rapor icin acik tema
exportgraphics(fg, fullfile(grd, 'katalizor_karsilastirma.png'), 'Resolution', 150);
fprintf('Kaydedildi: %s, %s\n', logf, fullfile(grd, 'katalizor_karsilastirma.png'));
diary off;

%% ==================== YARDIMCI FONKSIYONLAR ====================

function dXdW = pbr_ode_ct179(~, X, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0, k1, km1)
    % Molar akis hizlari
    F_HAc  = F_HAc0 * (1 - X);
    F_EtOH = F_EtOH0 - F_HAc0 * X;
    F_EtAc = F_EtAc0 + F_HAc0 * X;
    F_H2O  = F_H2O0  + F_HAc0 * X;

    % Mol kesirleri
    x_HAc  = max(F_HAc / F_tot0, 0);
    x_EtOH = max(F_EtOH / F_tot0, 0);
    x_EtAc = max(F_EtAc / F_tot0, 0);
    x_H2O  = max(F_H2O / F_tot0, 0);

    % Hangx vd. (2001) hiz denklemi (HAc mertebesi 1.5)
    r_HAc = k1 * (x_HAc^1.5) * x_EtOH - km1 * x_EtAc * x_H2O;

    dXdW = r_HAc / F_HAc0;
end

function dXdW = pbr_ode_amb15(~, X, T, F_HAc0, F_EtOH0, F_EtAc0, F_H2O0, F_tot0, k1, km1)
    % Molar akis hizlari
    F_HAc  = F_HAc0 * (1 - X);
    F_EtOH = F_EtOH0 - F_HAc0 * X;
    F_EtAc = F_EtAc0 + F_HAc0 * X;
    F_H2O  = F_H2O0  + F_HAc0 * X;

    % Mol kesirleri [1:HAc, 2:EtOH, 3:EtAc, 4:H2O]
    x = [max(F_HAc,0), max(F_EtOH,0), max(F_EtAc,0), max(F_H2O,0)] / F_tot0;

    % NRTL aktivite katsayilari
    gamma = calc_nrtl_gamma(x, T);
    a = gamma .* x;

    % Popken vd. (2000) aktivite bazli PH hiz denklemi
    r_HAc = k1 * a(1) * a(2) - km1 * a(3) * a(4);

    dXdW = r_HAc / F_HAc0;
end

function gamma = calc_nrtl_gamma(x, T)
    % Etil Asetat Sistemi icin Literatur NRTL Parametreleri (Popken vd., 2000)
    % Sira: 1=HAc, 2=EtOH, 3=EtAc, 4=H2O
    % A_ij [K] (tau_ij = A_ij / T)
    A = [   0.0,   -110.5,   215.4,   -168.2;
          178.3,      0.0,   295.1,     24.8;
          -45.2,    185.6,     0.0,    945.3;
          612.4,    635.2,  1410.5,      0.0 ];

    alpha = [ 0.0,  0.30, 0.30, 0.30;
              0.30, 0.0,  0.30, 0.30;
              0.30, 0.30, 0.0,  0.20;
              0.30, 0.30, 0.20, 0.0  ];

    tau = A ./ T;
    G = exp(-alpha .* tau);

    gamma = zeros(1, 4);
    for i = 1:4
        sum1 = sum(x .* tau(:,i)' .* G(:,i)');
        sum2 = sum(x .* G(:,i)');
        term1 = sum1 / sum2;

        term2 = 0;
        for j = 1:4
            denom_j = sum(x .* G(:,j)');
            num_j   = sum(x .* tau(:,j)' .* G(:,j)');
            term2 = term2 + (x(j) * G(i,j) / denom_j) * (tau(i,j) - num_j / denom_j);
        end
        gamma(i) = exp(term1 + term2);
    end
end
