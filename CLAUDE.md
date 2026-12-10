# Gıda proteini işlevsellik projesi ("gıdanın AlphaFold'u") — devir notu

Bu dosya, projeyi yeni bir oturumda sürdürecek Claude için yazıldı. Durum tarihi: 10 Aralık 2026.

## Kullanıcı ve çalışma biçimi
- Kullanıcı gıda mühendisi, İstanbul (UTC+3). **Her zaman Türkçe yanıt ver; kısa ve sonuç önce.**
- Araştırma ve veri çıkarma işleri **Sonnet/Opus alt ajanlarına** verilir; ana oturum karar verir ve denetler. 30-40 alt ajana kadar izin var.
- Kullanıcı onay sorulmasını sevmiyor ("kendin yap"); yine de geri alınamaz işler (para, mesaj gönderme, silme) için sor. **Şifre, SSH anahtarı, belirteç asla girme/kullanma.**
- Kullanıcının bir "hoca"sı var; projeden az haberdar. Laboratuvar aşaması için kullanıcı "erken" dedi.
- Yalnızca protein projesi yürütülür. Daha önce konuşulan bitki projeleri (azot bağlama, RuBisCO mühendisliği) güvenlik nedeniyle durduruldu; onlara dönme.

## Amaç
Bir gıda proteininin tekno-fonksiyonel davranışını (çözünürlük, ısıl kararlılık, jelleşme, köpürme, emülsiyon) dizisinden ve ölçüm koşulundan öngörmek. Düşünülen zincir: dizi → yapı (AlphaFold / kristal) → yapı özellikleri + koşul (pH, tuz, derişim) → davranış.
Yol haritası: (1) koşullarıyla birlikte ölçüm veri tabanı, (2) veri tabanı + laboratuvarlar arası tutarlılık / koşul raporlama makalesi, (3) model. Kullanıcı ayrıca ileride izolat/konsantre düzeyine genişlemeyi düşünüyor.

## Klasörler
- `veri/gida_proteinleri_veri_ozeti.xlsx` — her şeyin derlenmiş hali (8 sayfa). Kullanıcıya gösterilen ana dosya.
- `veri/protein_pool_all.csv` — havuzun tamamı + standart protein adı (`canonical_protein`, `canonical_species`, `entity_type`, `seq_label`). **Ana çalışma tablosu.** `flag` sütunu: duplicate, no_value, summary_read, agent_doubt, mixture, purity_below_85, purity_unknown, recombinant, digitised kaynaklı işaretler.
- `veri/protein_pool_values.csv` (metin/tablodan), `protein_pool_digitised.csv` (grafikten), `protein_pool_strict.csv` (metin + saf + şüphesiz), `protein_pool_papers.csv` (bakılan her makale), `protein_pool_figures.csv` (grafik envanteri).
- `veri/Td_conditions_reread.csv` — 146 denatürasyon değerinin yöntem bölümünden yeniden okunmuş koşulları. `Td_reference_condition.csv` — ortak koşul tablosu (10 protein).
- `veri/protein_facts.csv` — 32 protein için kaynaklı bilgi kartı (UniProt kaydı, disülfit, kompleks, PDB kodları).
- `veri/alphafold_structure_features.csv`, `structure_features_by_protein.csv` — 220 AlphaFold modelinden yapı özellikleri.
- `diziler/` — UniProt dizileri (`diziler.fasta`, `ek_diziler_tam.fasta`), aday listeleri, `ozellikler_tam.tsv` (sinyal peptidi, zincir, disülfit, alt birim), `alphafold/*.pdb` (225 model).
- `ham_cikarimlar/` — alt ajanların ham çıktıları (`*_values.csv`, `dig_*.csv`, `tdcond_*.csv`), `label_map.csv` (etiket → standart ad), keşif listeleri (`discover*.csv`: henüz indirilmemiş ~185 aday makale), `known_dois.txt`.
- `talimatlar/` — alt ajan talimatları: `INSTRUCTIONS.md` (şema ve kurallar), `PDF_INSTRUCTIONS.md`, `DIG_INSTRUCTIONS.md` (grafik sayısallaştırma), `TDCOND.md` (koşul yeniden okuma), `DISCOVER2.md`. **Dosya yolları eski ortama göre yazılı (`/home/claude/pool/...`); yeni ortamda yolları güncelle.**
- `kod/` — `merge.py` (havuzu birleştirir; yolları güncelle), `digitize.py` (piksel kalibrasyonlu sayısallaştırma), `rough_model.py`, ve kullanıcının sunucusunda çalıştırılan üç indirme betiği.

## Sayılar (10 Aralık 2026)
- 2337 değer, 126 kaynak; 1332 metin/tablodan, 1005 grafikten. Tek protein ya da tek protein ailesi fraksiyonu: 1009; karışık fraksiyon/izolat/konsantre: 1275.
- Grafik sayısallaştırma: 111 noktada makale metniyle karşılaştırıldı, ortanca sapma eksen aralığının %1'inin altında.
- Denatürasyon sıcaklığı: 146 değerin koşulu yeniden okundu; 111 çözelti, 21 kuru toz/hamur; dört temel koşulun (iyonik güç, pH, derişim, ısıtma hızı) hepsi yalnızca 39'unda yazılı. Ortak koşulda (çözelti, pH 6,5-8, düşük iyonik güç, tek protein) 34 değer, 10 protein.

## Bulgular
- Koşul sabitlenince laboratuvarlar uyuşuyor: bezelye legumini 81,0 / 84,0 °C; bezelye visilini 77,6 / 77,1 / 70,8 °C. 11S globulinler üç türde 83,2-84,0 °C. Tuz tek proteinde 10-30 °C oynatıyor. Yani literatür çelişkili değil, **eksik raporlanmış**.
- Diziden (olgun zincir + fosforilasyon) hesaplanan yük: zeta işareti %89 doğru (89 ölçüm), Spearman 0,75. İzoelektrik nokta ortalama fark 0,98 pH (ortanca 0,50; 15 protein).
- Çözünürlük net yükten tahmin edilemiyor (Spearman ≈ 0; görmediği proteinde hata taban çizgisinden iyi değil).
- Meltome (FLIP deposundan, 27.951 protein) ile eğitilen bileşim modeli Meltome içinde Spearman 0,52 / 5,6 °C; 21 gıda proteininde Spearman −0,08 / 30,7 °C hata. Dengeli eğitim ya da yalnız sıcak proteinlerle eğitim sıralamayı düzeltmiyor.
- Disülfit sayısı ↔ denatürasyon (ortak koşul, 10 protein): Spearman 0,51, p = 0,13 — **gösterilmiş değil**.
- AlphaFold tek zincir modellerinden çıkan yüzey özellikleri diziye üstünlük sağlamadı. Denatürasyonla görülen ilişki (gevşek/düşük güvenli model ↔ yüksek Td) yapay: depo proteinleri gerçekte altılı/üçlü kompleks, modeller tek zincir ve çoğu öncül.

## Bilinen hatalar ve tuzaklar
- `protein_pool_all.csv` içinde hâlâ: O'Kane ve Renkema tezlerinden **tekrar satırlar**; Kornet 2021 tezi iki satırda koşul "20 mM fosfat" yazıyor, doğrusu saf su; Lakemond iki değer %0,3 derişimden alıntı; Loch 2016 sıcaklıkları dairesel dikroizm (kalorimetri değil); Renkema "β-konglisinin" fraksiyonu ~%60 saf; Chukwuejim 2026 ve Rawiwan 2024 denatürasyon değerleri **kuru tozda**. `Td_conditions_reread.csv` doğru; düzeltmeler ana havuza işlenmedi.
- Şüpheli değerler: bakla legumini Td 51,7 °C (başka kaynak 98,2), yer fıstığı araşini 64,4 °C (kontrol örneği işlem görmüş), Lajnaf'ın iki makalesi ve birkaç başka makalede metin ile grafik çelişiyor (flag: contradict).
- Ayçiçeği 2S albümini için AlphaFold modeli yanlış protein (219 aa öncül; ölçülen SFA8 103 aa, P23110, PDB 1S6D). Kenevir edestini için aday kayıtlar zayıf (A0A7J6DU63 önerildi).
- Alt ajan raporlarındaki DOI'ler her zaman doğrulanmış değil; Zotero'nun çözdükleri güvenilir.
- `merge.py` çıktısını `| head` ile kesme: betik dosyaları yazmadan ölür (bir kez oldu).

## Erişim kısıtları (önceki ortamda)
- Koddan `rest.uniprot.org`, `files.rcsb.org`, `api.crossref.org`, `huggingface.co` kapalıydı. GitHub `git clone` çalışıyordu. Yeni ortamda yeniden sına.
- Makale PDF'leri kullanıcının bilgisayarında Zotero'da (`C:\Users\gurso\Zotero\storage`, 172+ kayıt, ~70 PDF). Üniversite (İZÜ) Elsevier/Wiley/Springer'e erişiyor; **ACS aboneliği yok**; 2005 öncesi zayıf.
- **ScienceDirect toplu indirmede robot doğrulaması çıkardı (9 Aralık).** Robot/captcha doğrulamasını asla geçme. Elsevier'den günde en çok birkaç makale, aralıklı indir. Binlerce makale için doğru yol: kütüphaneden yayıncının resmi metin madenciliği iznini istemek.
- Açık erişim (PubMed) taraması verimsiz: ~100 makaleden 85 değer, çoğu hedef dışı.

## Sıradaki işler
1. **Kristal yapılarla kompleks sınaması**: `kod/pdb_yapilari_indir.py` 58 PDB kodunu indirir (son beş kod hafızadan eklendi, başlıklarından denetle). Biyolojik kompleks üzerinden gömülü ara yüzey alanı, gerçek yüzey, zincirler arası disülfit hesapla; ortak koşul tablosuyla karşılaştır.
2. Ana havuza koşul düzeltmelerini ve tekrar temizliğini işle; `Td_conditions_reread.csv` ile birleştir.
3. Aynı koşul denetimini çözünürlük ve zeta verisine uygula (tampon/tuz çoğu satırda eksik).
4. Okunmamış PDF'ler: Barac 2010, Kumita 2006, Yang 2022 (Bambara), Diedericks 2019. İnmeyenler: Prak 2006, González-Pérez 2003, Oluwajuyitan 2024, Haller 2021, Abirached 2011 ve 5 Elsevier makalesi (Yang 2023, Shen 2025 ×2, Deb 2022, Chukwuejim 2025).
5. İzolat/konsantre yönü: şemaya protein oranı, 11S/7S oranı, ekstraksiyon yöntemi, kurutma, ısıl geçmiş sütunlarını ekle; havuzdaki 1275 karışım değerinde bunların ne kadarının yazılı olduğuna bak.
6. Kütüphane talebi için ~185 aday makalenin yayıncıya göre listesi (`ham_cikarimlar/discover2_*.csv`, `discover_new.csv`).
7. Reoloji ve zaman eğrisi panelleri (~200) sayısallaştırılmadı.

## 10 Aralık 2026 (ikinci oturum, Windows) — yapılanlar
- Proje artık `C:\Users\gurso\Yeni klasör\gida-protein-projesi\gida-protein-projesi\` altında. Python: `C:\Users\gurso\AppData\Local\Programs\Python\Python312\python.exe` (pandas, numpy, scipy, sklearn, openpyxl var; Biopython, freesasa yok). Bu ortamda `files.rcsb.org`, `data.rcsb.org`, `rest.uniprot.org` **açık**.
- **İş 2 bitti:** `kod/havuz_duzelt.py` → `veri/protein_pool_all_v2.csv` (asıl tablo değişmedi) + `veri/havuz_duzeltme_gunlugu.csv`. 25 yeni tekrar işareti; geçerli değer 2312, kaynak 126. 146 yeniden okunmuş koşul `td_` sütunlarıyla bağlı; geçerli 188 Td değerinin 42'si okunmamış (`td_condition_not_reread`). Yeni işaretler: `td_dry_state`, `td_not_dsc`, `conc_cited_from_other_measurement`. Özet xlsx ve strict tablo v2'ye göre **güncellenmedi**.
- **İş 1 yapıldı:** 58 yapı `pdb_yapilari/` içinde (0 hata). `kod/kompleks_ozellikleri.py` (kendi Shrake-Rupley hesabı) → `veri/kristal_kompleks_ozellikleri.csv`; 7 kayıt uygun değil (1P1Z, 1P4L, 1D9K, 1OXM gıda proteini değil; 1A2Y antikor kompleksi; 1PHS yalnız C-alfa; 1LFC peptit). Ortak koşul karşılaştırması: `veri/Td_ortak_kosul_kristal.csv`.
- **Sonuç:** 10 proteinde gömülü ara yüzey oranı ↔ Td Spearman +0,40 (p = 0,25), disülfit/100 kalıntı +0,36 (p = 0,30) — **gösterilmiş değil**. Ayçiçeği 2S albümini çıkarılınca (sonradan, 9 protein) gömülü oran +0,75 (p = 0,02) ama bu sonradan yapılmış bir dışlama, 7 özellik denendi ve büyüklükle karışık; kanıt sayılmaz.
- Tuzaklar: pea legumin, kruçiferin ve soya glisinini için kristaller **ön-protein üçlüsü** (olgun altılı değil; altılılar: 1OD5, 3C3V, 3EHK); bezelye visilini için yapı yok, 7U1J konvisilin; 1P8B (PA1b, 37 kalıntı) ölçülen bezelye albümini fraksiyonuyla örtüşmesi belirsiz. 11S'te asidik-bazik zincir disülfidi aynı zincir kimliğinde olduğu için "zincir içi" sayılıyor.
- **İş 3 (kısmen):** `talimatlar/SZCOND.md` ile 4 Sonnet alt ajanı çözünürlük/zeta koşullarını Zotero PDF'lerinden yeniden okudu: 634 değerin 289'u (27 kaynak) → `veri/SZ_conditions_reread.csv`; `kod/havuz_sz_bagla.py` bunları v2'ye `sz_` sütunlarıyla bağlar (**önce `havuz_duzelt.py`, sonra bu betik**). Okunan 289 değerde: çözücü 261'inde belli (196'sı yalnız pH ayarlı su), tampon ya da tuz 59'unda, iyonik güç sayısal olarak yalnız 34'ünde hesaplanabiliyor; pH + iyonik ortam + derişim 218'inde. Kalan 345 değer okunmadı (`sz_condition_not_reread`): PDF Zotero'da yok. En büyükleri Chang 2022 (109 değer), Chezan 2026 (47), Atıl 2025 (29; PDF var ama ad eşleşmedi), Husband 2024 (15).
- Zotero'da olmayan, yanlış adayla eşleşenler: Shen 2023 (foodhyd.2022.108300), Yang 2023 maş fasulyesi (108885), Yang 2022 (ultsonch 106186 ve foostr 100254), Ma 2025 bölüm I (110783). Yazar+yıl ile PDF eşleştirme güvenilmez; DOI/başlıkla doğrulat.
- Okumadan çıkan yeni işaretler: Chen 2019 kolajen değerleri bağıl çözünürlük (`relative_solubility`; üçü %100'ün üstünde, `digitised_contradicts_text`); Zhang 2024 üç değerde pH ölçümün pH'si değil; Ellouze 2019 zeta emülsiyon damlasında; Li 2026'da iki pH'de aynı değer (41,28) şüpheli. Doğrulanmamış şüphe: havuzda Shen 2023'e yazılı 484/485 satırları (kruçiferin 82,1; napin 96) Yang 2024 Tablo 1 ile aynı — yanlış kaynağa yazılmış olabilir.
- Alt ajanlar grafikten okunan sayıları denetleyemedi (pdftoppm yok); yalnız başlık/seri uyumuna baktılar.
- **İş 6 bitti:** `veri/kutuphane_talebi_aday_makaleler.csv` (391 bakılmamış aday; Elsevier 152, Wiley 70, ACS 67, Springer 35) ve `kutuphane_talebi_yayinci_ozeti.csv`.
- **İş 5 ilk sayım:** `veri/izolat_sema_kapsami.csv` — 1268 karışım değerinde protein oranı %64 yazılı; ekstraksiyon %40, kurutma %37, bileşim %23, ısıl geçmiş %10 (serbest metinde anahtar sözcük; alt sınır).
- Türevler: `protein_pool_strict_v2.csv` (403), `gida_proteinleri_veri_ozeti_v2.xlsx` (yeni sayfalar eklendi; 'Tüm havuz' sayfası hâlâ düzeltme öncesi).

## 10 Aralık 2026 (üçüncü tur) — iyonik güç bulgusu ve yeni okumalar
- **Bulgu (`kod/td_iyonik_guc.py`, `veri/Td_iyonik_guc_egim.csv`):** bezelye visilininde (7S) Td, iyonik gücün logaritmasıyla doğrusal artıyor: ≈ 10,4 °C / 10 kat. O'Kane 2004 doğrusu (30-500 mM, 3 nokta) Zhang 2025'in iki değerini (22 ve 422 mM) 0,1 °C, Atıl 2025'i (22 mM) 1,7 °C farkla veriyor. 3 kaynak, 6 koşul; 100 mM'da ≈ 75,8 °C. Zhang'ın pH 8,5 serisi de aynı yönde (66,2 → 80,2).
- **Koşul:** Zhang (%58 saf) ve Atıl (%73 saf) visilin fraksiyonlarında iki tepe var; visiline **düşük tepe** atanınca uyum çıkıyor (yüksek tepe ≈ 84-85 °C, düşük tuzda 11S değeriyle aynı). Yüksek tepe seçilirse uyum yok. Tepe ataması makalelerden doğrulanmadı — doğrulat.
- 11S (bezelye legumini, soya glisinini): seyreltik örneklerde (< %5) eğim ≈ 2,9 °C / 10 kat, kalan sapma 0,6 °C (5 nokta, 4 kaynak) — ama yalnız Zhang'ın 422 mM'daki 86,8 tepesi 11S sayılırsa; 98,7 sayılırsa eğim 8,5 ve uyum bozuk. **Gösterilmiş değil, hipotez.** %9-10 derişimli örnekler (Lakemond, Renkema) aynı iyonik güçte 4-10 °C yüksek.
- Tepe ataması **Atıl 2025 için makaleden doğrulandı** (metin: globulinde iki tepe visilin ve legumin yüzünden; visilinin ilk tepesi ~71 °C). Zhang 2025 (foodhyd.2025.111548) Zotero'da yok; ad eşleşen "Zhang 2024" PDF'i eşek/sığır β-kazeini makalesi, o değil.
- Tuz etkisi proteine göre yön değiştiriyor (Wang 2025, metinden, 1,0 M): ovalbümin 80,22 → 84,09 °C (NaCl), 76,70 (CaCl2); lizozim 77,46 → 73,92 (NaCl), 68,89 (CaCl2). Bu altı değer havuzda yoktu; `veri/yeni_cikarimlar_havuza_katilmadi.csv` içine `elle_20261210` grubuyla eklendi. Yani "tuz Td'yi yükseltir" genellemesi yalnız depo globulinleri (ve ovalbümin) için; tek bir ortak eğim yok.
- Sınanabilir öngörü: Chang 2022 (83,8) ve Husband 2024 (83,6) bezelye visilini değerleri, doğruya göre ya ≈ 0,5-0,6 M iyonik güçte ölçülmüş ya da 7S tepesi değil. İkisinin de PDF'i Zotero'da yok.
- Zeta–yük (`kod/zeta_cozunurluk_ortam.py`): 90 değerde işaret uyumu %82, Spearman 0,82; ortam ayrımı (su / tampon / okunmamış) anlamlı fark göstermedi (gruplar küçük). Çözünürlükte laboratuvarlar arası karşılaştırılabilir çift çok az: yalnız 13 protein anahtarında ≥ 2 kaynak, iki tarafı da okunmuş 14 çift. Aynı "%100" tanımını kullanan çiftlerde ortanca fark 8 puan (8 çift), farklı tanımda 38 puan (6 çift) — 3 kaynak çiftinden geliyor, ipucu düzeyinde.
- Atıl 2025 çözünürlük/zeta koşulları okundu (29 değer; 10 mM fosfat) → SZ tablosu 318 değer; okunmayan 316.
- 42 okunmamış Td koşulundan yalnız Yuan 2026'nın PDF'i vardı (3 değer; makale koşul vermiyor, 150-165 °C). Kalan 15 kaynak Zotero'da yok (`ham_cikarimlar/tdcond_6_missing.csv`).
- Dört okunmamış PDF çıkarıldı (`ham_cikarimlar/pdf7_*`, `pdf8_*`; toplu: `veri/yeni_cikarimlar_havuza_katilmadi.csv`, 66 değer): Barac 2010 (9, izolat), Kumita 2006 (27, insan lizozimi varyantları, CD/ANS — kapsam dışı sayılabilir), Yang 2022 Bambara (24), Diedericks 2019 (7; Bambara visilini Td 92 → 94 °C, 0 → 200 mM NaCl, %11, 10 °C/dk). **Havuza henüz katılmadı** (etiket eşlemesi ve `merge.py` yolu gerekli).

## İlkeler
- Yalnızca makalede yazan ya da pikselden ölçülen sayı kaydedilir; tahmin, hafıza ya da gözle okuma yok.
- Her bulguyu örnek sayısı ve sınırıyla söyle; küçük örnekte (n ≈ 10) ilişkiyi "gösterildi" diye sunma.
- Kullanıcıya gönderilen her dosyanın gerçekten güncel yazıldığını denetle.

## 10 Aralık 2026 (dördüncü tur) — tezlerin tam okuması, 11S düzeltmesi, ortak tuz modeli

- Yeni talimat `talimatlar/TDFULL.md`: bir kaynaktaki HER Td'yi koşulu ve tepe atamasıyla çıkar. Beş alt ajan: Lakemond tezi 51, Renkema tezi 31, O'Kane tezi 21, Perera+Johansson 10, Wang+Andlinger+Liu+Li 41 satır → `ham_cikarimlar/tdfull_1..5.csv`, birleşik `veri/Td_tam_okuma.csv` (154 satır; havuza KATILMADI, çoğu havuzdaki değerlerle çakışır). Sayfa görüntüsü açılamadı (pdftoppm yok); Renkema Tablo 5.2 SPI satırları ve Wang Tablo 1 düşük/orta güven.
- `kod/td_tuz_tam.py` → `veri/Td_tuz_serileri_tam.csv`: 13 kaynak içi tuz serisi, 12'si artan; eğim ortancası 9,4 °C / 10 kat. O'Kane visilin (5 örnek) 9,1-11,3; Lakemond soya glisinini %0,3 pH 7,6: 78/87/94 (I = 0,03/0,2/0,5) → 12,8; aynı protein %10'da 84/91/91 → 6,1; pH 3,8'de 1-2 (tuz etkisi pH'ya ve derişime bağlı).
- **DÜZELTME:** üçüncü turdaki "11S eğimi ≈ 3 °C / 10 kat" varsayımı yanlıştı; farklı derişimler karıştığı için öyle görünmüştü. Seyreltik 11S'te eğim ≈ 13.
- **Kaynaklar arası sınama** (`veri/Td_iyonik_guc_kaynaklar_arasi.csv`): O'Kane visilin doğrusu bakla 7S'i (Kimura 2008, Johansson 2023 aktarımı; I = 0,08 / 0,5: 76,5 / 83,8) +2,1 / +1,1 °C ile; Lakemond soya glisinini doğrusu O'Kane bezelye leguminini (88) −0,1, bakla 11S'i (85,0 / 95,4) +1,9 / +2,2 °C ile öngörüyor. Uymayan: Zheng 1993 bakla 11S (≈98, 0,4 M; +6,0) ve Zhang 2025'in 422 mM tepeleri (98,7: +6,4; 86,8: −5,5).
- **Ortak model** (`veri/Td_globulin_iyonik_guc_noktalar.csv`, 18 nokta, 7 kaynak, pH 7-7,6): Td = aile sabiti + 11,3·log10(I/100 mM); 7S 75,7, 11S 85,8 °C. Kaynak-dışarı ortalama mutlak hata 2,0 °C; yalnız aile ortalamasıyla 5,3 °C. Sınırlar: noktaları elle seçtim; Lakemond ve O'Kane aynı kurum; Kimura/Zheng ikincil aktarım; Zhang tepe ataması doğrulanmadı; 4 tür (bezelye, soya, bakla) dışında sınanmadı.
- Soya β-konglisinin 0,2 M'da 76 (%9) ve 75 (%12 SPI): doğrunun 2,7-3,7 °C altında.
- En değerli eksik makale: Kimura 2008, J Agric Food Chem 56:10273 (10.1021/jf801721b): 5 türün 7S ve 11S'i iki iyonik güçte; modeli bağımsız sınar. ACS, erişim yok.
- `kod/havuz_ek.py`: 72 yeni değer v2 havuzun sonuna eklendi (`added_20261210`): 2460 satır, 2384 geçerli değer, 130 kaynak. Çalıştırma sırası: havuz_duzelt → havuz_sz_bagla → havuz_ek.
- Bağımsız kurum sınaması: Prak 2006 (Kyoto) yerli soya glisinini, 35 mM fosfat + 0,4 M NaCl (I ≈ 0,5), %0,05: 92,9 °C; Lakemond doğrusunun öngörüsü 93,2 (fark −0,3). Havuzdaki bu satır özetten okunmuş, makaleden doğrulanmadı. Bu noktayla model 19 nokta, 8 kaynak; kaynak-dışarı hata 1,9 °C (aile ortalaması 5,4). Dayanıklılık: ikincil aktarımlar çıkınca 1,4 (n=14, 6 kaynak); yalnız doğrulanmış seyreltik noktalarla 1,8 (n=11, 4 kaynak); eğim hep 10,4-11,4.
- Model yalnız baklagil globulinleri için: ayçiçeği heliantinini I = 10 mM, pH 8,5'te 90,1 °C (Gonzalez-Perez 2003), 11S doğrusunun ≈ 18 °C üstünde; kanola krusiferini 83,2 (10 mM tampon, %5) ≈ 5 °C üstünde. Tür sabiti ayrı gerekir.
- Ek tam okuma (tdfull_6, tdfull_7; 35 satır): yeni tuz serisi yok. Chukwuejim 2026 acı bakla: DSC örneği "10 mg fraksiyon, kapalı kap", çözücü/pH/tuz yazılmamış (kuru toz olabilir; 92-104 °C değerleri çözelti değerleriyle karşılaştırılamaz). Kornet 2021 tezi: hepsi %10, deiyonize su, pH 7, 5 °C/dk (tuz yazılı değil; iyonik güç bilinmiyor). Diedericks 2019 Bambara visilini %11: 92 → 94 °C (0 → 200 mM NaCl). "Shen 2023" PDF'i yer fıstığı araşini makalesi. Model baklagil dışında ve derişik örneklerde sınanamadı.

## 10 Aralık 2026 (beşinci tur) — ısıtma hızı terimi

- `kod/td_tuz_hiz.py`: Td = aile sabiti + b·log10(I/100 mM) + k·log10(hız / 1 °C/dk). Çıktı `veri/Td_globulin_tuz_hiz_noktalar.csv`, `veri/Td_isitma_hizi_serileri.csv`.
- **Hız terimi veriyle neredeyse belirlenemiyor:** modeldeki hızı yazılı 13 noktanın hepsi 1 °C/dk (O'Kane, Lakemond, Zhang, Atıl, Renkema); Kimura, Zheng, Prak'ın hızı bilinmiyor. k yalnız O'Kane'in iki çiftinden geliyor (legumin 87 → 88, glisinin 86 → 87; 0,5 → 1 °C/dk; tam sayıya yuvarlı değerler): çift içi 3,3, ortak uyumda 4,2 °C / 10 kat. Globulin dışı: Wang 2025 ovalbümin 5,9, lizozim 2,5 (%5, 2,5-10 °C/dk; Tablo 1 orta güven).
- Kaynak-dışarı hata 2,00 → 1,85 °C (21 nokta); bu iyileşme yalnız eklenen iki O'Kane noktasından, bağımsız kanıt değil. Yani modelin 1,9 °C'lik hatası ısıtma hızı farkından KAYNAKLANMIYOR (bilinen hızlar aynı).
- Hız teriminin asıl yararı: 5-10 °C/dk'da ölçülmüş değerleri (Kornet 5, Diedericks 10, Yang 2024 2,5, Perera 2) 1 °C/dk'ya indirgemek; k ≈ 3-6 ile 10 °C/dk için 3-6 °C düzeltme. Bunu sınayacak veri yok: o kaynakların iyonik gücü yazılı değil.
- k'yi sağlam kestirmek için gereken: aynı globulin örneğinin en az üç hızda (ör. 0,5 / 2 / 10 °C/dk) ölçüldüğü bir kaynak.
