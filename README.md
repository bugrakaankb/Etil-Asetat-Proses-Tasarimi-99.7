# %99,7 Yüksek Saflıkta Etil Asetat Üretim Prosesi Tasarımı

Etanol ve asetik asidin esterleşmesiyle yılda **90.000 ton saf etil asetat** üretimi için geliştirilen prosesin MATLAB hesapları, termodinamik verileri ve Simulink modelleri.

**Asetik asit + Etanol ⇌ Etil asetat + Su**

## Tasarım girdileri ve veri kaynakları

[Fiziksel sabitler, DOI kayıtları ve doğrulama durumu](KAYNAKLAR.md) · [Kaynak paketi](Etil_Asetat.zip)

Beslemeler %99,99 proses dönüşümü hedefiyle, kolon çalışma koşulları ise azeotrop verileriyle tasarımcı tarafından seçilmiştir. Dip ürün koşulları tasarım kabulleridir. Kayıtlı çözümde toplam etanol dönüşümü %99,9448’dir. Aşağıdaki tek geçiş dönüşümü yalnız reaktör içindir.

Hesap, dış simülatör verisi okumadan geri dönüşleri sıfırdan çözer. CHEMCAD ile kıyaslama yalnız hesap bittikten sonra, dışarıda yapılır. Eski kalibrasyonlar güncel paketten çıkarıldı. CSV dosyaları önceki doğrulanmış CT179 çalışmasının çıktılarıdır.

## R-101 · Purolite CT179

### Geri dönüşler dahil proses sonuçları

MATLAB R2026b ile 90 dış iterasyonda yakınsama sağlandı. Üretim hedefi aşıldı. Ürün saflığı %99,7000 alt sınırının 0,0263 yüzde puan altında kaldı.

| Gösterge | Sonuç |
|---|---:|
| Saf etil asetat (8.000 saat/yıl) | 90.170,69 ton/yıl |
| Ürün saflığı (kütlece) | %99,6737 |
| R-101 tek geçiş etanol dönüşümü | %77,4909 |
| Bu giriş bileşiminde sıfır net hız sınırı | %77,5467 |
| Reaktör ısı yükü | −224,42 kW |
| Ergun basınç kaybı (boşluk 0,45) | 4,914 kPa |
| MATLAB kütle dengesi farkı | −0,000153267 kg/h |
| Simulink kütle dengesi farkı | −0,000153271 kg/h |

[Performans](Kinetik_Veriler/kpi.csv) · [Akımlar](Kinetik_Veriler/Akimlar_MATLAB.csv) · [R-101](Kinetik_Veriler/ct179_v7.csv) · [Simulink modeli](Simulink/EA_V7_MATLAB_Kutle.slx)

MATLAB testleri geçti. Simulink modeli MATLAB akımlarını kullanarak iki bölüm ve tesis geneli için kütle denkliklerini kontrol eder. [Simulink çıktısındaki](Kinetik_Veriler/simcheck.csv) üç değer bu sırayla kg/h cinsindendir. Sonuçlar model tahminidir. Kern tablolarındaki NaN değerleri hesaplanmamış basınç kayıplarını gösterir.

R-101 izotermal dolgulu yatak modelinde her geri dönüş adımında mol kesirleri güncellenir. İlerleme hızı dξ/dW = 3600 (k₊ xHAc^1,5 xEtOH − k₋ xEtOAc xH₂O) ile hesaplanır. Debiler kmol/h, W kg katalizör, T kelvin ve k birimi kmol/(kg katalizör·s) olarak kullanılır.

- k₊ = 4240 exp(−48300/(8,314 T))
- k₋ = 455000 exp(−66200/(8,314 T))
- [Hangx vd., INTINT D22 (2001), Tablo 1](https://www.scribd.com/document/191532370/22) deneyleri 55 ve 65 °C'dedir. 75 °C sonucu ekstrapolasyondur.

### Sabit besleme kontrolü

Girişte sırasıyla 386,330 kmol/h asetik asit, 164,553 etanol, 25,704 etil asetat ve 52,951 su alınır. Yatak 15 m³, çap 1,90 m ve giriş basıncı 321 kPa'dır. [Dolum senaryoları](Kinetik_Veriler/CT179_sabit_besleme.csv) aynı besleme için hesaplanmıştır.

| Varsayılan yükleme (kg/m³) | Katalizör (kg) | Etanol dönüşümü (%) |
|---:|---:|---:|
|385|5.775|75,788|
|577,5|8.662,5|77,244|
|770|11.550|77,499|

Bu beslemede sıfır net hız sınırı %77,554'tür. Geri dönüşler değiştikçe sınır da değişir. 770 kg/m³, 1 mm tane çapı ve 0,40–0,50 boşluk ön tasarım varsayımlarıdır. Islak/kuru kütle bazı ve işletme koşullarındaki dolum doğrulanmalıdır. Parametreler Simulink/Hesaplar/Kod/Reaktor/ea_ct179_veri.m içindedir.

Bağımsız doğrulama için ana klasörde `python Kinetik_Kodlar/ct179_test.py` çalıştırılır. Bu test sabit beslemede üç referans kütleyi ve 18 hacim–dolum kombinasyonunu denetler.

## Dosyalar

Tam kaynak ağacını ve bağımlılıkları [Etil_Asetat.zip](Etil_Asetat.zip) dosyasından çıkarın.

| Klasör | İçerik |
|---|---|
| Termodinamik_Kodlar | Saf madde özellikleri, fugasite, UNIFAC ve esterleşme dengesi |
| Termodinamik_Veriler | 25 °C ve 0,1–20 atm için tablolar, NIST karşılaştırmaları ve enerji verileri |
| Kinetik_Kodlar | Reaktör, katalizör, denge ve kinetik hesapları |
| Kinetik_Veriler | CT179 sabit besleme sonuçları ve CT179 proses sonuçları |
| Simulink | CT179 hesap kodları ve Simulink kütle dengesi modeli |

## MATLAB ile çalıştırma

Her örneği arşivden çıkardığınız ana klasörden, ayrı MATLAB oturumunda başlatın. Aynı isimli işlevler bulunduğundan tüm alt klasörleri topluca MATLAB yoluna eklemeyin.

### Termodinamik özellikler

~~~matlab
cd Termodinamik_Kodlar
td_run
~~~

Sonuçlar Sonuclar_MATLAB dizinine yazılır. Yöntemler ve kaynaklar aynı kod klasöründeki OKUBENI.md dosyasındadır.

### Güncel proses hesabı ve Simulink kütle denkliği

~~~matlab
cd Simulink/Hesaplar
bagimsiz
~~~

Bu komut Kod dizinindeki uyumlu reaktör ve kolon fonksiyonlarını kullanır. Sonuclar/Eslesik altında sonuçları ve EA_V7_MATLAB_Kutle.slx dosyasını oluşturur. Son adım Simulink gerektirir. MATLAB kontrolleri için aynı klasörde `addpath("Kod/V7"); M=ea_v7_test();` çalıştırılır.
