# GSE19804: Akciğer kanserinde gen ekspresyonu analizi

Akciğer tümörü ile aynı hastanın komşu normal dokusunu karşılaştırarak **hangi genlerin tümörde arttığını veya azaldığını** bulan bir mikroarray analizi. FET407 Biyoinformatiğe Giriş dersinin final projesi olarak Python ve Google Colab ile hazırlandı.

## Araştırma sorusu

Aynı hastanın tümöründe hangi genlerin ifade düzeyi, komşu akciğer dokusuna göre değişiyor?

Adenokarsinom, küçük hücreli dışı akciğer kanserinin (NSCLC) bir alt tipidir. Sigara başlıca risk faktörüdür, ancak sigaranın yaygın olduğu ülkelerde akciğer kanseri vakalarının yaklaşık %10–20'si hiç sigara içmemiş kişilerde görülür ([NCI](https://www.cancer.gov/types/lung/hp/lung-prevention-pdq)). Bu veri seti de hiç sigara içmemiş kadınlardan oluşuyor.

## Klasörler

| Klasör | İçerik |
|---|---|
| [`01_Veri`](01_Veri/GSE19804) | Örnek bilgileri ve prob–gen eşleştirmesi |
| [`02_Kod`](02_Kod) | Colab notebook'ları ve Python kodları |
| [`03_Sonuclar`](03_Sonuclar) | Grafikler, tablolar ve STRING çıktıları |
| [`06_Sunum`](06_Sunum) | Proje sunumu (PDF) |

## Veri

| | |
|---|---|
| Veri seti | [GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804) (NCBI GEO) |
| Örnekler | Tayvan'dan hiç sigara içmemiş 60 kadın hasta: 60 tümör + 60 komşu normal doku |
| Tümör tipleri | 56 adenokarsinom, 3 bronkioloalveoler karsinom, 1 skuamöz hücreli karsinom |
| Kaynak makale | Lu ve ark., 2010 ([PMID 20802022](https://pubmed.ncbi.nlm.nih.gov/20802022/)) |
| Platform | GPL570 (Affymetrix), 54.675 prob seti |

Büyük veri dosyaları (ham SOFT dosyası ve ekspresyon matrisi, her biri yaklaşık 50 MB) bu depoda yok. İlk notebook veriyi GEO'dan indirip bunları üretir.

## Yöntem

1. **Kalite kontrol:** log2 ölçeği, eksik değer, boxplot ve density grafikleri. Veri GEO'da zaten log2 ölçeğinde ve quantile normalize edilmiş durumda.
2. **PCA:** en değişken 1000 prob seti ile örneklerin genel dağılımı.
3. **Diferansiyel ekspresyon:** eşleştirilmiş (paired) limma modeli, `~ hasta + grup`. Her hastanın tümörü kendi normal dokusuyla karşılaştırılır. p değerleri Benjamini–Hochberg (BH) ile düzeltilir.
4. **Gen düzeyine geçiş:** sembolü olmayan problar atılır. Aynı gene ait problardan ortalama ekspresyonu en yüksek olan tutulur.
5. **Görselleştirme:** volcano plot ve en önemli 50 genin heatmap'i.

Anlamlılık eşiği: **düzeltilmiş p < 0,05 ve |log2FC| ≥ 1**. log2FC = Tümör − Normal, yani pozitif değer tümörde artış demektir.

limma'nın moderated t-testi R yerine Python'da yazıldı ([`02_Kod/limma_py.py`](02_Kod/limma_py.py)).

## Sonuçlar

- Test edilen 22.880 genden **1.222'si anlamlı**: 393'ü tümörde artmış, 829'u azalmış.
- Aynı örnekler GEO2R ile de analiz edildi: iki analizde de 1.960 prob seti anlamlı çıktı.
- PCA'da PC1 varyansın %31,1'ini, PC2 %16,6'sını açıklıyor.
- En önemli 50 genle yapılan kümeleme 120 örneğin 116'sını (%96,7) doğru gruba yerleştirdi.

En büyük değişimi gösteren 5 artan ve 5 azalan gen:

| Gen | log2FC | Düzeltilmiş p | Tümörde |
|---|---|---|---|
| SPP1 | 4,50 | 1,49e-19 | Artmış |
| COL10A1 | 3,80 | 2,69e-21 | Artmış |
| HS6ST2 | 3,43 | 3,38e-16 | Artmış |
| SPINK1 | 3,34 | 2,67e-10 | Artmış |
| COL11A1 | 3,32 | 1,01e-14 | Artmış |
| AGER | −4,40 | 1,23e-21 | Azalmış |
| GPM6A | −4,20 | 1,17e-22 | Azalmış |
| WIF1 | −3,77 | 2,24e-13 | Azalmış |
| FABP4 | −3,75 | 7,56e-19 | Azalmış |
| SLC6A4 | −3,59 | 4,85e-17 | Azalmış |

Prob seti ve kat değişimi bilgisi: [`03_Sonuclar/tablolar/GSE19804/Top10_gen_GSE19804_v1.md`](03_Sonuclar/tablolar/GSE19804/Top10_gen_GSE19804_v1.md)

### Genler ne anlatıyor?

- **Tümör çevresi yeniden şekilleniyor:** artan genlerden COL10A1, COL11A1 ve SPP1 hücre dışı matrisle (hücreleri çevreleyen destek dokusu) ilişkilidir ([PMID 33324550](https://pubmed.ncbi.nlm.nih.gov/33324550/), [PMID 27373316](https://pubmed.ncbi.nlm.nih.gov/27373316/), [PMID 27578008](https://pubmed.ncbi.nlm.nih.gov/27578008/)).
- **Normal akciğer dokusunun izi azalıyor:** AGER, FABP4 ve SLC6A4 sağlıklı akciğer dokusunda yüksek ifade edilir. Tümör bu dokunun yerini aldığı için düzeyleri düşmüş olabilir.
- **Tümörü frenleyen sinyaller azalıyor:** WIF1, akciğer kanserinde sık susturulan bir Wnt yolu frenleyicisidir ([PMID 15256437](https://pubmed.ncbi.nlm.nih.gov/15256437/)). GPM6A'nın da akciğer adenokarsinomunun ilerlemesini baskıladığı bildirilmiştir ([PMID 36405247](https://pubmed.ncbi.nlm.nih.gov/36405247/)).

### STRING: protein etkileşimleri

En önemli 10 gen STRING v12.5'e girildi (*Homo sapiens*, en düşük skor 0,400).

- Ağda 10 düğüm ve 3 etkileşim var: COL10A1–COL11A1 (skor 0,809), COL10A1–SPP1 (0,537) ve FABP4–SPP1 (0,503).
- Ağ seyrek, ama etkileşim sayısı rastgele seçilen proteinlerde beklenenden fazla (PPI enrichment p = 0,0092).
- "Extracellular region" terimi zenginleşmiş (7 gen, FDR = 0,0145). Bu, hücre dışı matris bulgusunu destekliyor.

### Grafikler

**PCA:** tümör ve normal örnekler PC1 ekseninde büyük ölçüde ayrışıyor.

![PCA grafiği](03_Sonuclar/grafikler/GSE19804/Sekil_PCA_v1.png)

**Volcano plot:** kırmızı genler tümörde artmış, mavi genler azalmış.

![Volcano plot](03_Sonuclar/grafikler/GSE19804/Sekil_Volcano_v2.png)

**Heatmap:** en önemli 50 genin 120 örnekteki ekspresyonu.

![Heatmap](03_Sonuclar/grafikler/GSE19804/Sekil_Heatmap_v2.png)

**STRING:** en önemli 10 genin protein etkileşim ağı.

![STRING ağı](03_Sonuclar/STRING/Sekil6_1_STRING_10gen_v1.png)

Diğer grafikler (UMAP, MA plot, Venn, adj. p histogramı, Q-Q plot, mean-variance): [`03_Sonuclar/grafikler/GSE19804`](03_Sonuclar/grafikler/GSE19804)

### Tablolar

[`03_Sonuclar/tablolar/GSE19804`](03_Sonuclar/tablolar/GSE19804) klasöründe tüm genlerin sonuçları, yalnızca anlamlı genler, Top 10 ve GEO2R çıktısı (`GSE19804.top.table.tsv`) var. GEO2R tablosunda log2FC'nin yönü terstir (Normal − Tümör).

Sonuçların yorumu için: [proje sunumu (PDF)](06_Sunum/Sunum_Grup7.pdf)

## Nasıl çalıştırılır?

Notebook'lar Google Colab için yazıldı ve sırayla çalıştırılmalı, çünkü her biri öncekinin çıktısını kullanır.

1. Google Drive'ında `FET407_Grup7_Final` adında bir klasör oluştur. Notebook'lar veri ve sonuçları buraya kaydeder.
2. Notebook'ları Colab'da aç ve hücreleri yukarıdan aşağıya çalıştır:

| Sıra | Notebook | Ne yapar? |
|---|---|---|
| 1 | [`Adim1_2_Veri_QC_v4.ipynb`](02_Kod/Adim1_2_Veri_QC_v4.ipynb) | Veriyi indirir, kalite kontrolü yapar |
| 2 | [`Adim3_4_PCA_DEG_v1.ipynb`](02_Kod/Adim3_4_PCA_DEG_v1.ipynb) | PCA ve diferansiyel ekspresyon |
| 3 | [`Adim5_7_Volcano_Heatmap_v2.ipynb`](02_Kod/Adim5_7_Volcano_Heatmap_v2.ipynb) | Volcano plot ve heatmap |
| 4 | [`Adim8_GEO2R_Grafikleri_v1.ipynb`](02_Kod/Adim8_GEO2R_Grafikleri_v1.ipynb) | UMAP, MA plot, Venn, adj. p histogramı, Q-Q plot, mean-variance |

`02_Kod` içindeki `Adim1_2_Veri_QC_v2` ve `Adim5_7_Volcano_Heatmap_v1` eski sürümlerdir; çalıştırılmış çıktılarını göstermek için duruyorlar.

`02_Kod/adim*.py` dosyaları aynı kodun düz metin halidir. Colab'a özel komutlar içerdikleri için doğrudan `python` ile çalışmazlar.

## Katkılar

| Kişi | Yaptıkları |
|---|---|
| [**Muhammet Ay**](https://github.com/Muhammet-Ay) | Veri indirme ve kalite kontrolü, PCA, diferansiyel ekspresyon analizi (Python/Colab), grafikler ve yorumları, Top 10 gen tablosu, GEO2R ile karşılaştırma |
| [**Ram Ismail**](https://github.com/Ramismaill) | Top 10 genin literatür taraması ve biyolojik yorumu, STRING analizi ve yorumu |
| [**Gulbay Nartazhiyev**](https://github.com/Gulbay03) | Akciğer kanseri ve veri seti bölümü, sunum şablonu ve tasarımı, rapor iskeleti, giriş ve sonuç anlatımı |

## Sınırlar

- Komşu "normal" doku kanser hastasından alındığı için tümörden etkilenmiş olabilir.
- Doku örnekleri birçok hücre tipi içerir. Değişimin hücre oranlarından mı, hücre içindeki gen ifadesinden mi geldiği ayırt edilemiyor.
- Çalışma Tayvan'da hiç sigara içmemiş kadınlarla sınırlı, başka gruplara genellenemeyebilir.
- Sonuçlar başka hastalardan oluşan bir veri setiyle doğrulanmadı. GEO2R karşılaştırması aynı örnekleri kullanır.
- Mikroarray mRNA düzeyini ölçer, protein miktarını ölçmez.
- STRING analizi yalnızca 10 genle yapıldığı için gücü düşük, etkileşimlerin bir kısmı da metin madenciliğine dayanıyor.
- Bu çalışma eğitim amaçlıdır, klinik karar için kullanılamaz.

## Kaynaklar

1. Lu TP, ve ark. (2010). *Cancer Epidemiol Biomarkers Prev.* [PMID 20802022](https://pubmed.ncbi.nlm.nih.gov/20802022/) (GSE19804 veri seti)
2. Smyth GK (2004). *Stat Appl Genet Mol Biol.* [PMID 16646809](https://pubmed.ncbi.nlm.nih.gov/16646809/) (limma yöntemi)
3. Szklarczyk D, ve ark. (2025). *Nucleic Acids Res.* [PMID 39558183](https://pubmed.ncbi.nlm.nih.gov/39558183/) (STRING)
