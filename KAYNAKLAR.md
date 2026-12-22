# Fiziksel sabitler ve tasarım dayanakları

Bu dizin CT179 proses hesabı ile ayrı termodinamik çalışmanın kaynaklarını ayırır. MATLAB dosyalarındaki köşeli numaralar aşağıdaki başlıklara karşılık gelir. **Doğrulandı** ifadesi sayısal eşleşme için kullanılır. **Yöntem** denklemi, **karşılaştırma** bağımsız başvuru kaynağını gösterir. Bu iki etiket katsayıların yayından birebir alındığı anlamına gelmez.

## Tasarımcının seçtiği koşullar

Besleme debileri %99,99 toplam proses dönüşümü hedefiyle tasarımcı tarafından belirlenmiştir. Hedef tek başına iki beslemeyi belirlemez. Taze etanol 128, taze asetik asit 131,217415046393 ve yıkama suyu 1.000 kmol/h alınmıştır. Asit tasfiye oranı %1’dir. Kolon işletme değerleri azeotrop verileri dikkate alınarak seçilmiştir. Dip ürün koşulları ve debi kabulleri korunmuştur.

| Kolon | Model kademesi | Besleme kademesi | İşletme koşulu | Toplam basınç kaybı |
|---|---:|---:|---|---:|
| T-101 | 29 | 21 | R = 2,5 ve dipte asetik asit mol kesri 0,997 | 21,7 kPa |
| T-102 | 13 | 1 | V/B = 2,57 | 9,1 kPa |
| T-103 | 13 | 4 | R = 0,564 ve dipte etanol mol kesri 0,0001 | 9,8 kPa |

Son ayarlar `ea_son_girdi.m` içinde temel ayarların üzerine uygulanır. T-102’de kaynatma oranı denklemi etkin olduğundan ikinci bir dip bileşimi kısıtı uygulanmaz. Fenske ve uygun kolonlarda Underwood ile Gilliland hesapları kontrol amaçlıdır. MESH denklemlerinin girdilerini değiştirmezler.

Tesis sınırında reaksiyona girmeyen etanol 24, 30 ve 33 numaralı akımlarla çıkar. S35 debisi sıfırdır. Kayıtlı akımlarla 100 × [1 − (0,0576761 + 0,0127986 + 0,0001842)/128] = **%99,9448** toplam etanol dönüşümü bulunur. Hedefle fark yaklaşık 0,0452 yüzde puandır. R-101’deki %77,4909 tek geçiş dönüşümü ve üründeki %99,6737 kütlece saflık ayrı göstergelerdir.

## 1. Saf bileşenler ve enerji dengesi

[NIST Chemistry WebBook, SRD 69](https://doi.org/10.18434/T4D303) sayfalarındaki sıvı faz verileriyle doğrulandı. Değerler `ea_props.m` ve `ea_ct179.m` sırasındadır. Oluşum entalpileri kJ/mol, sıvı ısı kapasiteleri J/(mol K), sıcaklık 298,15 K’dir.

| Madde ve veri sayfası | ΔfH° | Cp | Ölçüm veya derleme |
|---|---:|---:|---|
| [Asetik asit](https://webbook.nist.gov/cgi/cbook.cgi?ID=C64197&Mask=2) | −483,52 | 123,1 | Steele vd. (1997) ve Martin & Andon (1982) |
| [Etanol](https://webbook.nist.gov/cgi/cbook.cgi?ID=C64175&Mask=2) | −276 | 112,4 | Altı değerin NIST ortalaması ve Petrov vd. (1989) |
| [Etil asetat](https://webbook.nist.gov/cgi/cbook.cgi?ID=C141786&Mask=2) | −480,57 | 168,94 | Wiberg vd. (1991) ve Pintos vd. (1988) |
| [Su](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=2) | −285,83 | 75,37492869 | CODATA ve NIST Shomate bağıntısı |

Su için t = 0,29815 ile Cp = −203,606 + 1523,290t − 3196,413t² + 2474,455t³ + 3,855326/t². Bu dört oluşum entalpisinden ΔrH° = −6,88 kJ/mol çıkar. Proses kodu sıcaklık düzeltmesinde sabit Cp kullanır.

| Kod alanı | HAc / EtOH / EtOAc / H₂O | Kanıt ve sınır |
|---|---|---|
| MW (g/mol) | 60,052 / 46,069 / 88,106 / 18,015 | NIST karşılaştırma değerleri 60,0520 / 46,0684 / 88,1051 / 18,0153. Proje değerleri aynen korundu. |
| Tb (K) | 391,05 / 351,44 / 350,25 / 373,15 | NIST kaynama sıcaklığı aralıklarıyla uyumlu. |
| Tc (K) | 591,95 / 513,92 / 523,30 / 647,10 | NIST karşılaştırması. Veri setleri arasında küçük farklar vardır. |
| ΔHvap (kJ/mol) | 23,70 / 38,56 / 31,94 / 40,66 | İlk üçü NIST, Majer & Svoboda (1985) kayıtlarıyla eşleşti. Su için IAPWS-95 karşılaştırma kaynağıdır. |
| ρ (g/mL) | 1,049 / 0,789 / 0,902 / 0,997 | Yaklaşık molar hacim hesabı. Dört değerin aynı sıcaklıkta birebir kaynağı teyit edilmedi. |

Faz verileri için [asit](https://webbook.nist.gov/cgi/cbook.cgi?ID=C64197&Mask=4), [etanol](https://webbook.nist.gov/cgi/cbook.cgi?ID=C64175&Mask=4), [ester](https://webbook.nist.gov/cgi/cbook.cgi?ID=C141786&Mask=4) ve [su](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=4) kayıtları kullanılabilir.

## 2. NRTL ve Antoine katsayıları

[NRTL yöntemi, Renon & Prausnitz (1968)](https://doi.org/10.1002/aic.690140124). Sayısal kaynak [Mariz, Ek A, Tablo 4, s. 45](https://repositorio.ufpb.br/jspui/bitstream/123456789/21946/1/PauloRomeroDeAra%C3%BAjoMariz_Dissert.pdf#page=45) ve orada gösterilen [Hu vd. (2011)](https://doi.org/10.1016/j.cep.2011.07.012). Altı çiftin Aij, Aji, Bij, Bji ve α değerleri Mariz tablosu ile doğrulandı. τij = Aij + Bij/T, T kelvin. Bu kontrol deneysel sıvı–sıvı denge doğrulaması sağlamaz.

Proses Antoine bağıntısı log₁₀(P/mmHg) = A − B/(t/°C + C). NIST’in bar ve kelvin kullanan katsayıları bu denkleme doğrudan konulamaz.

| Madde | A / B / C | Kaynak durumu |
|---|---|---|
| Asetik asit | 7,38782 / 1533,313 / 222,309 | [Tablo B.4](https://cache.org/sites/default/files/winter10%20Cutlip-Shacham%20slides.pdf#page=8) ile eşleşti. |
| Etanol | 8,20417 / 1642,89 / 230,300 | [Laboratuvar el kitabı](https://www.fkkt.um.si/egradiva/fajli/english/laboratory_manual_for_thermodynamics.pdf#page=8) ve [ön baskı](https://doi.org/10.26434/chemrxiv-2025-4mp6g) ile eşleşti. |
| Etil asetat | 7,10179 / 1244,95 / 217,88 | Aynı ön baskıda C = 217,9. Tam hassasiyette kaynak açık. |
| Su | 8,07131 / 1730,63 / 233,426 | Aynı el kitabıyla eşleşti. 1–100 °C dışında ekstrapolasyon. |

Etanol için el kitabının üst sınırı 80 °C’dir. Kolonların daha sıcak kademelerinde ekstrapolasyon yapılır. NIST SRD 69 bu dört set için bağımsız karşılaştırma kaynağıdır.

## 3–8. Termal ve taşınım özellikleri

| No | Değişken ve kullanım | DOI ve kanıt |
|---|---|---|
| 3 | Asetik asit dimerleşmesi, −14,64 kcal/mol ve −35,50 cal/(mol K) | [JACS, buhar fazında birleşme](https://doi.org/10.1021/ja00528a015). İki sayı doğrulandı. |
| 4 | R = 8,314 J/(mol K) | [CODATA 2022](https://doi.org/10.1103/RevModPhys.97.025002), yuvarlanmış. |
| 5 | Buharlaşma entalpisi sıcaklık düzeltmesi | [Watson](https://doi.org/10.1021/ie50400a004), yöntem. |
| 6 | Organik sıvılarda 20 °C yüzey gerilimi ve 25/75 °C viskozite girişleri | [CRC Handbook, 97. baskı](https://doi.org/10.1201/9781315380476) ve [Jasper](https://doi.org/10.1063/1.3253106), karşılaştırma. 27,59 / 22,39 / 23,75 mN/m ve iki viskozite dizisinin tam tablo satırları teyit edilmedi. |
| 7 | Su yüzey gerilimi | [IAPWS R1-76](https://iapws.org/technical-guidance/release/Surf-H2O) ve [uluslararası tablolar](https://doi.org/10.1063/1.555688). |
| 8 | Su yoğunluğu ve viskozitesi | [Kell](https://doi.org/10.1021/je60064a005) ve [Huber vd.](https://doi.org/10.1063/1.3088050) karşılaştırma kaynaklarıdır. Koddaki kısa su yoğunluğu ve Vogel denklemlerinin katsayılarını birebir doğrulamazlar. |

## 9–12. Ayrı termodinamik hesaplar

`td_veri.m` sırası EtOH, HAc, EtOAc, H₂O’dur. Bu hesapta SVNA, Smith, Van Ness ve Abbott’un *Introduction to Chemical Engineering Thermodynamics* kitabını ifade eder. Ek B ve C tablolarından alınan değerler ile süreç hesabındaki NIST değerleri aynı veri seti değildir. Örneğin ester Cp değeri burada 169,3’tür. Yardımcı ideal gaz Cp, ΔGf, ΔHf, asentrik faktör, kritik hacim ve Marek sabitlerinin bütün tablo satırları DOI üzerinden doğrulanamadı.

- **9.** Tait polinomları yerel uyarlamadır. Referans denklemleri [etanol](https://doi.org/10.1063/1.4895394) ve [su](https://doi.org/10.1063/1.1461829) için verilmiştir.
- **10.** [DIPPR 801](https://doi.org/10.1016/S0378-3812(98)00341-0) veri projesini açıklar. DIPPR 105 katsayıları için kod Perry 8. baskıya işaret eder. Özgün tablo satırları doğrulanmadı.
- **11.** [Gardas vd.](https://doi.org/10.1021/je060339m) ester PVT verileri ve [Thomson vd.](https://doi.org/10.1002/aic.690280420) sıkıştırılmış sıvı yoğunluğu. Yöntem kaynakları.
- **12.** [Hansen vd.](https://doi.org/10.1021/ie00058a017) UNIFAC, [Peng & Robinson](https://doi.org/10.1021/i160057a011) hal denklemi. EtOAc için ayrı Antoine seti 4,22809 / 1245,702 / −55,189 NIST’le doğrulandı. Aralık 288,73–348,98 K ve basınç birimi bar.

## 13–15. Reaktör ve ekipman

- **13.** [Lai vd., Tablo 3A](https://doi.org/10.1016/j.ces.2006.10.019) CT179 için iki hız katsayısını ve asidin 1,5 mertebesini doğrular. A değerleri 4.240 ve 455.000 kmol/(kg katalizör·s), aktivasyon enerjileri 48.300 ve 66.200 J/mol’dür. 75 °C ekstrapolasyondur.
- **14.** [Ergun incelemesi](https://doi.org/10.1155/2014/548482) basınç kaybı yöntemini açıklar. [Reaktif distilasyon çalışmasındaki](https://doi.org/10.1016/j.seppur.2022.121755) 770 kg/m³ katalizör hacmini kütleye çevirmek için kullanılmıştır. Bu değer şişmiş dolgulu yatakta ölçülmüş yığın yoğunluğu olarak kabul edilemez. R-101’de 770 kg/m³, 1 mm ve 0,40–0,50 boşluk tasarım varsayımlarıdır.
- **15.** [Paslanmaz çeliklerin termofiziksel özellikleri](https://doi.org/10.2355/isijinternational.44.1661) karşılaştırma içindir. 316 çeliğin 16,2 W/(m K) değeri için kod Cleveland-Cliffs ürün föyünü belirtir. Kern başlangıç U değerleri, kirlenme dirençleri, akışkan ısı iletkenlikleri ve buhar viskoziteleri ön boyutlandırma girdileridir. V-101’de 150 µm damla ve %30 alan payı ile pompalarda %75 verim tasarım kabulüdür.
