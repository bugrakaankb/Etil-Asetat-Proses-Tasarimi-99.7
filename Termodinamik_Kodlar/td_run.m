% TD_RUN  Etil asetat - Su - Etanol - Asetik asit: 25 C'de 0.1-20 atm arasi
% termodinamik ozellikler, UNIFAC karisim ozellikleri ve esterlesme dengesi.
% Calistirmak icin MATLAB'da bu klasore gecip "td_run" yazin.
% Sonuclar "Sonuclar_MATLAB" alt klasorune yazilir (CSV, Excel, .mat, grafik).
% Yontemler ve kaynaklar: td_veri.m ve OKUBENI.md
clear; clc;
p = td_veri();
cikti = fullfile(pwd, 'Sonuclar_MATLAB');
if ~exist(cikti, 'dir'), mkdir(cikti); end

%% 1) Doyma ozellikleri
fprintf('DOYMA OZELLIKLERI (T = %.2f K)\n', p.T);
fprintf('%-12s %10s %10s %12s %12s %10s %10s\n','Madde','Psat/kPa','phisat','phisat(Ptz)','dHbuh/J/mol','V/cm3mol','Rackett');
sat = cell(1,4);
for i = 1:4
    s = td_doyma(i, p.T, p); sat{i} = s;
    fprintf('%-12s %10.4f %10.4f %12.4f %12.1f %10.3f %10.2f\n', p.ad{i}, 100*s.Psat, s.phisat, ...
        s.phisat_pitzer, s.dHbuh, td_vliq(i,p.T,p.ATM,p), p.Vc(i)*p.Zc(i)^((1-p.T/p.Tc(i))^(2/7)));
end

%% 2) Saf maddeler
saf = cell(1,4); faz = cell(1,4);
for i = 1:4
    [saf{i}, adS, faz{i}] = td_saf(i, p);
    td_yaz(fullfile(cikti, ['saf_' p.dosya{i} '.csv']), adS, saf{i}, faz{i}, 'Faz');
end
fprintf('\nSAF MADDELER: 1 atm ve 20 atm\n');
for i = 1:4
    for k = [10 20]
        d = saf{i}(k,:);
        fprintf('%-12s P=%5.1f atm %-6s V=%9.4f Z=%.5f Cp=%8.3f Cv=%8.3f phi=%.5g f=%.6f bar\n', ...
            p.ad{i}, d(1), faz{i}{k}, d(3), d(7), d(13), d(14), d(23), d(25));
    end
end

%% 3) Karisim ve tepkime dengesi
[M, adM, durum, es] = td_karisim(saf, p);
td_yaz(fullfile(cikti, 'karisim_ve_denge.csv'), adM, M, durum, 'Faz_durumu');
dH0 = sum(p.nu.*p.dHf); dG0 = sum(p.nu.*p.dGf); K0 = exp(-dG0/(p.R*p.T));
fprintf('\nTEPKIME: dH0 = %.0f J/mol, dG0 = %.0f J/mol, dS0 = %.3f J/mol/K, K = %.4f\n', dH0, dG0, (dH0-dG0)/p.T, K0);
fprintf('Denge donusumu (1 atm): ideal = %.4f, UNIFAC = %.4f; (20 atm): UNIFAC = %.6f\n', M(10,4), M(10,5), M(20,5));
fprintf('Denge karisimi gamma (EtOH, AcOH, EtOAc, H2O) = %.4f %.4f %.4f %.4f\n', M(10,10:13));
fprintf('GE = %.2f J/mol, HE = %.2f J/mol, Kabarcik basinci = %.4f atm\n', M(10,22), M(10,24), M(10,30));
fprintf('Esit mollu karisim gamma = %.4f %.4f %.4f %.4f, GE = %.1f J/mol\n', es.gamma, es.GE);

%% 4) Kayit: .mat ve Excel (Excel yalnizca MATLAB'da)
save(fullfile(cikti, 'td_sonuc.mat'), 'p', 'sat', 'saf', 'faz', 'adS', 'M', 'adM', 'durum', 'es', 'dH0', 'dG0', 'K0', '-v7');
if exist('writecell', 'file') == 2 || exist('writecell', 'builtin') == 5
    xl = fullfile(cikti, 'td_sonuclar.xlsx');
    if exist(xl, 'file'), delete(xl); end
    for i = 1:4
        writecell([[{'Faz'}, adS]; [faz{i}, num2cell(saf{i})]], xl, 'Sheet', p.dosya{i});
    end
    writecell([[adM, {'Faz_durumu'}]; [num2cell(M), durum]], xl, 'Sheet', 'Karisim_Denge');
    fprintf('\nExcel: %s\n', xl);
end

%% 5) Grafikler
try
    fig = figure('Visible', 'off');
    subplot(1,2,1);
    for i = 1:4, semilogy(saf{i}(:,1), saf{i}(:,23), '-o', 'MarkerSize', 3); hold on; end
    xlabel('P (atm)'); ylabel('\phi (fugasite katsayisi)'); legend(p.ad, 'Location', 'southwest'); grid on;
    title('Saf madde \phi, T = 298.15 K');
    subplot(1,2,2);
    for i = 1:4
        liq = strcmp(faz{i}, 'Sivi');
        plot(saf{i}(liq,1), saf{i}(liq,25), '-o', 'MarkerSize', 3); hold on;
    end
    xlabel('P (atm)'); ylabel('f (bar)'); legend(p.ad, 'Location', 'northwest'); grid on;
    title('Sivi fugasitesi (Poynting etkisi)');
    print(fig, fullfile(cikti, 'fugasite_grafik.png'), '-dpng', '-r150');
    close(fig);
catch err
    fprintf('Grafik cizilemedi: %s\n', err.message);
end
fprintf('\nSonuclar klasoru: %s\n', cikti);
