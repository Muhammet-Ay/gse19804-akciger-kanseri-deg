# GSE19804 – En önemli 10 gen (v1, 12.12.2026)

Yöntem: paired limma (~ hasta + grup), BH düzeltmesi. Eşik: adj.P.Val < 0.05 ve |log2FC| ≥ 1.
Seçim kuralı: anlamlı genler arasından |log2FC|'ye göre en yüksek 5 upregulated + 5 downregulated.
Probe → gen: sembolsüz problar atıldı; aynı gene ait problardan ortalama ekspresyonu en yüksek olan tutuldu.
log2FC = Tumor − Normal (pozitif = tümörde artmış).

| # | Gene Symbol | log2FC | Kat değişimi | adj. p-value | Durum | Prob seti |
|---|---|---|---|---|---|---|
| 1 | SPP1 | 4.50 | ≈22.6× artış | 1.49e-19 | Up | 209875_s_at |
| 2 | COL10A1 | 3.80 | ≈13.9× artış | 2.69e-21 | Up | 205941_s_at |
| 3 | HS6ST2 | 3.43 | ≈10.8× artış | 3.38e-16 | Up | 1552767_a_at |
| 4 | SPINK1 | 3.34 | ≈10.1× artış | 2.67e-10 | Up | 206239_s_at |
| 5 | COL11A1 | 3.32 | ≈10.0× artış | 1.01e-14 | Up | 204320_at |
| 6 | AGER | −4.40 | ≈21.1× azalış | 1.23e-21 | Down | 210081_at |
| 7 | GPM6A | −4.20 | ≈18.4× azalış | 1.17e-22 | Down | 209470_s_at |
| 8 | WIF1 | −3.77 | ≈13.6× azalış | 2.24e-13 | Down | 204712_at |
| 9 | FABP4 | −3.75 | ≈13.5× azalış | 7.56e-19 | Down | 203980_at |
| 10 | SLC6A4 | −3.59 | ≈12.0× azalış | 4.85e-17 | Down | 242009_at |

Not: log2FC değerleri Colab çıktısında 3 anlamlı basamakla verildi (ör. 4.5, −4.4); kesin değerler Adım 3–4 notebook'unun ürettiği Top10_gen_v1.csv dosyasındadır.

STRING için yapıştırılacak liste:
SPP1
COL10A1
HS6ST2
SPINK1
COL11A1
AGER
GPM6A
WIF1
FABP4
SLC6A4

Genel sonuç: 22.880 tekil gen test edildi; 1.222 gen anlamlı (393 up, 829 down). Prob düzeyinde 1.960 anlamlı prob seti.
