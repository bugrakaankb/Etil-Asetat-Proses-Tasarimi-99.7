# Kimyasalların Termodinamik Hesapları ve Sonuçları

Etil asetat, su, etanol ve asetik asit için 25 °C'de (298,15 K) ve 0,1–1,0 atm (0,1 adım), 1–10 atm (1 adım) ile 20 atm basınçlarında termodinamik özellikler; UNIFAC karışım özellikleri ve esterleşme dengesi.

## Çalıştırma

MATLAB'de bu klasöre geçip komut penceresine `td_run` yazın. Ek araç kutusu gerekmez (yalnızca `integral`, `fzero`, `roots`, `writecell` kullanılır; `writecell` R2019a ve sonrasında var). Çalışma yaklaşık 15–30 saniye sürer.

Sonuçlar `Sonuclar_MATLAB/` alt klasörüne yazılır:

- `saf_Etanol.csv`, `saf_Asetik_asit.csv`, `saf_Etil_asetat.csv`, `saf_Su.csv`: her basınçta saf madde özellikleri
- `karisim_ve_denge.csv`: denge karışımı ve tepkime dengesi
- `td_sonuclar.xlsx`: aynı tablolar Excel'de (yalnızca MATLAB üretir)
- `td_sonuc.mat`: tüm değişkenler (`saf`, `M`, `p` …)
- `fugasite_grafik.png`: φ ve f'nin basınçla değişimi

Klasördeki hazır `Sonuclar_MATLAB/` dosyaları, kodun Octave 8 ile yapılmış doğrulama çalıştırmasından gelir (Excel hariç). MATLAB'de `td_run` çalıştırıldığında bu dosyaların üzerine yazılır.

`Termodinamik_25C_EtOAc_Su_EtOH_AcOH.xlsx`: Python ile hazırlanan, açıklamalı, formüllü ve kaynaklı ana sonuç dosyası. Su ve etanol için referans hal denklemi sütunları da bu dosyada.

## Dosyalar

| Dosya | İçerik |
|---|---|
| `td_run.m` | Ana betik: hesaplar, ekrana özet, dosyalar, grafik |
| `td_veri.m` | Tüm sabitler, parametreler ve kaynakları |
| `td_psat.m` | Antoine denklemi (Psat, bar) |
| `td_dippr.m` | DIPPR 105 doymuş sıvı hacmi (Perry 8. baskı) |
| `td_vliq.m` | Sıvı hacmi V(T,P): Tait / COSTALD |
| `td_virial.m` | Pitzer virial korelasyonu, B ve türevleri |
| `td_asit.m` | Asetik asit buharı: Marek kimyasal teorisi (dimerleşme) |
| `td_buhar.m` | Buhar fazının artık özellikleri |
| `td_doyma.m` | Doyma özellikleri: φsat, Clapeyron ΔH_buh |
| `td_turev.m` | ∂V/∂T, ∂²V/∂T², ∂V/∂P (sayısal) |
| `td_sivi.m` | Sıvının artık özellikleri, fugasite, Poynting |
| `td_pr.m` | Peng–Robinson hal denklemi |
| `td_cpl.m` | Sıvı Cp (1 atm) |
| `td_saf.m` | Bir saf madde için tüm basınçlarda tablo |
| `td_unifac.m` | Orijinal UNIFAC aktivite katsayıları |
| `td_karisim.m` | Esterleşme dengesi ve karışım özellikleri |
| `td_yaz.m` | CSV yazıcı |

## Tablo sütunları (saf maddeler)

P_atm, P_bar, V (cm³/mol), V_Rackett (doymuş), V_PR, V_idealgaz = RT/P, Z = PV/RT, Z_PR, V_artik = V − RT/P, rho (g/cm³), beta (1/K), kappa (1/bar), Cp, Cv, Cp_PR, Cp_idealgaz, Cp_artik (J/mol·K), HR, GR (J/mol), SR (J/mol·K), HR_PR, SR_PR, phi, phi_PR, f, f_PR (bar), Poynting, dH, dS, dG, dU (1 atm'deki hâle göre).

## Yöntemler (SVNA = Smith, Van Ness, Abbott, *Introduction to Chemical Engineering Thermodynamics*)

1. Psat: Antoine (SVNA Tablo B.2; etil asetat NIST).
2. Sıvı hacmi: su ve etanol için referans hal denklemlerine (IAPWS-95; Schroeder ve ark. 2014) uydurulmuş Tait denklemi. Uyum 288–308 K ve 0–25 bar arasında, en büyük bağıl hata ≈10⁻⁶. Etil asetat: DIPPR + Tait (Gardas ve ark. 2007). Asetik asit: DIPPR + COSTALD.
3. β, κ: V(T,P)'nin sayısal türevleri. Cp(P) = Cp(1 atm) − T∫(∂²V/∂T²)dP; Cv = Cp − TVβ²/κ.
4. Fugasite: f = φsat·Psat·exp(∫V dP/RT). φsat için Pitzer virial korelasyonu; asetik asit için Marek kimyasal teorisi (log₁₀K_D[mmHg⁻¹] = −10,421 + 3166/T).
5. Artık entalpi: H^R = H^R(doymuş buhar) − ΔH_buh(Clapeyron) + ∫(V − T∂V/∂T)dP.
6. Peng–Robinson karşılaştırma için hesaplanır (SVNA Tablo 3.1).
7. Karışım: orijinal UNIFAC (Hansen ve ark. 1991 parametreleri). Hᴱ ve Cpᴱ, Gᴱ/T'nin sayısal sıcaklık türevinden.
8. Tepkime: K = exp(−ΔG°/RT); ΔGf° ve ΔHf° SVNA Tablo C.4 (etil asetat: SVNA esterleşme örneği). Basınç etkisi saf sıvıların Poynting faktörleriyle hesaplanır.

## Doğrulama

Octave 8 ile çalıştırılan bu kod, Python sürümüyle karşılaştırıldı. Saf madde özelliklerinde en büyük bağıl fark 3×10⁻⁴ (etanolün Cv değeri: Tait uyumu ile referans hal denklemi arasındaki fark). Karışım ve denge sonuçlarında fark 10⁻⁴'ten küçük.

## Uyarılar

- Etil asetat 0,1 atm'de saf hâlde buhar fazındadır (Psat = 12,6 kPa).
- Asetik asidin κ değeri COSTALD tahminidir (≈5,4×10⁻⁵ 1/bar); gerçek değer büyük olasılıkla daha yüksektir, bu yüzden asetik asidin Cv değeri belirsizdir.
- Kabarcık basıncı hesabında asetik asidin buhar fazındaki dimerleşmesi ihmal edilmiştir.
- Kitap tablolarındaki değerler baskıdan baskıya son basamaklarda farklı olabilir; `td_veri.m` içinden kendi baskınıza göre düzeltebilirsiniz.

## Ana sonuçlar (25 °C)

- φsat: etanol 0,9957; asetik asit 0,1826 (dimerleşme); etil asetat 0,9911; su 0,9991
- Su, 1 atm: V = 18,069 cm³/mol, φ = 0,03146, f = 0,03187 bar
- Tepkime: ΔH° = −3640 J/mol, ΔG° = −4649 J/mol, K = 6,524
- 1:1 beslemede denge dönüşümü: ideal çözelti 0,7186; UNIFAC 0,5563. 20 atm'de 0,5562 (basınç etkisi ihmal edilebilir).
- Kabarcık basıncı ≈ 0,1036 atm: karışım 0,1 atm'de kısmen buharlaşır.
