# %99,7 Yüksek Saflıkta Etil Asetat Üretim Prosesi Tasarımı

Etanol ve asetik asidin esterleşmesiyle yılda **90.000 ton saf etil asetat** üretimi için geliştirilen prosesin MATLAB hesapları, termodinamik verileri ve Simulink modelleri.

**Asetik asit + Etanol ⇌ Etil asetat + Su**

## Tasarım sonuçları

| Gösterge | MATLAB | CHEMCAD |
|---|---:|---:|
| Kütlece etil asetat (%) | 99,6715 | 99,7178 |
| Saf etil asetat (ton/yıl) | 90.172,04 | 90.156,09 |
| Etanol dönüşümü (%) | 77,74 | 78,71 |

Başlıktaki %99,7 bir ondalığa yuvarlanmıştır. MATLAB sonucu kesin bir %99,7000 alt sınırının 0,0285 yüzde puan altındadır. Değerler kayıtlı simülasyon sonuçlarıdır.

**R-101 modelinin sınırı** — CT171 için hız verisi bulunmadığından 75 °C ve 321 kPa giriş basıncıyla modellenen 15 m³ yatakta denge dönüşümünün %95’ine ulaşıldığı varsayılmıştır. CT179 senaryosu ayrı tutulmuştur.

## Dosyalar

Tam kaynak ağacını ve bağımlılıkları [Etil_Asetat.zip](Etil_Asetat.zip) dosyasından çıkarın.

| Klasör | İçerik |
|---|---|
| Termodinamik_Kodlar | Saf madde özellikleri, fugasite, UNIFAC ve esterleşme dengesi |
| Termodinamik_Veriler | 25 °C ve 0,1–20 atm için tablolar, NIST karşılaştırmaları ve enerji verileri |
| Kinetik_Kodlar | Reaktör, katalizör, denge ve kinetik hesapları |
| Kinetik_Veriler | CT171 ve CT179 sonuçları, Ergun taraması, akımlar ve kpi.csv |
| Simulink | Güncel kütle denkliği modeli, hesap kodları ve önceki üç model |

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

Bu komut Kod dizinindeki uyumlu reaktör ve kolon fonksiyonlarını kullanır. Sonuclar/Eslesik altında sonuçları ve EA_V7_MATLAB_Kutle.slx dosyasını oluşturur. Son adım Simulink gerektirir. Kayıtlı karşılaştırma tabloları ayrıca Kinetik_Veriler dizinindedir.

### Önceki modeller

Simulink/Onceki altında Simulink_1_Kisim, Simulink_2_Kisim ve Simulink_Tam modelleri kendi yardımcı dosyalarıyla saklanır. Tam proses modelini yeniden kurmak için aşağıdaki komutları bir çalışma kopyasında yürütün.

~~~matlab
cd Simulink/Onceki/Simulink_Tam
ea_simulink_tam_kur
~~~

Bu eski modellerin parametreleri güncel tasarımdan farklı olabilir.
