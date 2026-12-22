function c = ea_ct171_veri()
% Purolite CT171, R-101. Ortak V7 ve V6 girdi noktasi.
% Parra vd. (1998), Tablo 1, https://doi.org/10.1021/ie980007d
% MTBE calismasindan yalniz recine karakterizasyonu alinmistir.
% dp yaklasik ortalamadir. Proses ortaminda sismis tane olcumu degildir.
c.name = "Purolite CT171";
c.capacity_eq_kg = 4.94;     % meq/g = eq/kg
c.BET_m2_g = 31;
c.pore_volume_mL_g = 0.47;
c.pore_diameter_A = 597;
c.dp_reference_mm = 0.40;

% Olculen etkin cap ve taneler arasi bosluk varsa buraya girin.
% NaN iken yalniz referans cap ve varsayimsal bosluk taramasi yapilir.
c.dp_wet_mm = NaN;
c.void_fraction = NaN;
c.void_sweep = [0.40 0.45 0.50];
c.D_m = 1.90;
% Isletmedeki yatak hacmi basina kuru recine kutlesi.
c.dry_kg_per_bed_m3 = NaN;
% SADECE kuru dolum on tahmini. CT171 iskelet yogunlugu bulunamadi.
% Bringué vd., Study of the oligomerization of 1-octene..., Tablo 1:
% CT175 icin He piknometrisi 1.4984 g/cm3, Vg=0.48 mL/g, BET=29 m2/g.
% https://diposit.ub.edu/server/api/core/bitstreams/e4316bab-4c88-4c9c-8568-77e76f2373b0/content#page=4
% CT171 icin benzer gozenek hacmi ve BET nedeniyle yalniz iskelet
% yogunluguna vekil. CT175 hiz sabiti veya sevkiyat yogunlugu kullanilmaz.
c.proxy_skeletal_kg_m3 = 1498.4;
% S = isletmedeki tane hacmi / kuru tane hacmi. 1 kuru referans.
% Digerleri duyarlilik varsayimlaridir, CT171 olcumu degildir.
c.volume_ratios = [1 1.25 1.50 2];
% Dogrulanmis esterlesme modeli: @(x,T_K) net hiz [kmol/(kg_kuru*s)].
% x sutun vektoru [HAc; EtOH; EtOAc; H2O]. Sabit T'de ilk ileri
% denge kokune kadar surekli, pozitif hiz veren baginti beklenir.
c.rate = [];
end
