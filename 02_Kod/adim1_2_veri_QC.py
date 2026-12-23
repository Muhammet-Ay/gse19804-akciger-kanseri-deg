# =====================================================================
# FET407 Grup 7 – Adım 1–2: Veri indirme + QC + Boxplot/Density
# Ana veri seti: GSE19804 (Tayvan, sigara içmeyen kadın, 60 tümör + 60 komşu normal, GPL570)
# Doğrulama: GSE10072 (ders örneği). Aynı notebook'u GSE = "GSE10072" yapıp tekrar çalıştırabilirsin.
# Google Colab'da çalıştır. Her "# %%" bloğunu ayrı bir hücreye yapıştır.
# =====================================================================

# %% [Hücre 1] Paket kurulumu
# GEOparse Colab'da hazır gelmiyor; diğerleri (pandas, numpy, matplotlib, seaborn) hazır.
!pip install -q GEOparse

# %% [Hücre 2] Drive'ı bağla ve çıktı klasörünü ayarla
# NEDEN: Grafik ve tabloları ortak Drive klasörüne (03_Sonuclar) kaydedip ekiple paylaşmak için.
# NOT: Ortak klasör "Benimle paylaşılanlar"daysa önce Drive'da sağ tık > "Düzenle > Kısayol ekle"
#      ile Drive'ım'a kısayol ekle; yoksa Colab o klasörü göremez.
from google.colab import drive
drive.mount('/content/drive')

import os
PROJE = "/content/drive/MyDrive/FET407_Grup7_Final"   # ortak klasörün adı
if not os.path.isdir(PROJE):
    # Klasör Drive'ım kökünde değilse alt klasörlerde ara
    import glob
    bulunan = glob.glob("/content/drive/MyDrive/**/FET407_Grup7_Final", recursive=True)
    if bulunan:
        PROJE = bulunan[0]
if not os.path.isdir(PROJE):
    print("UYARI: Drive klasörü bulunamadı, çıktılar /content/ciktilar içine yazılacak.")
    PROJE = "/content/ciktilar"
GSE   = "GSE19804"          # ana veri seti; doğrulama için "GSE10072" yap
VERI  = os.path.join(PROJE, "01_Veri", GSE)
GRAF  = os.path.join(PROJE, "03_Sonuclar", "grafikler", GSE)
TABLO = os.path.join(PROJE, "03_Sonuclar", "tablolar", GSE)
for d in (VERI, GRAF, TABLO):
    os.makedirs(d, exist_ok=True)
print("Çıktı klasörü:", PROJE)   # /content/ciktilar yazıyorsa DUR: dosyalar Drive'a gitmez

# %% [Hücre 3] ADIM 1 – Veri setini indir
# NEDEN: GEOparse, GEO'dan "SOFT" dosyasını indirir. Bu dosyada üç şey var:
#   1) her örneğin (GSM) ekspresyon değerleri, 2) örnek bilgileri (tümör/normal, sigara...),
#   3) platform tablosu (GSE19804: GPL570, GSE10072: GPL96): hangi probe hangi gene ait.
# İlk çalıştırma birkaç dakika sürebilir; dosya VERI klasörüne kaydedilir, sonraki seferde tekrar inmez.
import GEOparse
import pandas as pd
import numpy as np

gse = GEOparse.get_GEO(geo=GSE, destdir=VERI, silent=True)
GPL = list(gse.gpls.keys())[0]
print(gse.metadata["title"][0])
print("Örnek sayısı:", len(gse.gsms), "| Platformlar:", list(gse.gpls.keys()))

# %% [Hücre 4] Ekspresyon matrisi ve örnek bilgisi
# expr: satırlar = probe (GPL570: 54675, GPL96: 22283), sütunlar = örnek (GSM).
expr = gse.pivot_samples("VALUE")
pheno = gse.phenotype_data            # her satır bir örnek, sütunlar örnek bilgileri
print("Matris boyutu (probe x örnek):", expr.shape)
char_cols = [c for c in pheno.columns if c.startswith("characteristics_ch1")]
pd.set_option("display.max_colwidth", 80)
pheno[["title", "source_name_ch1"] + char_cols].head(6)   # etiketlerin nasıl yazıldığına bak

# %% [Hücre 5] Grupları tanımla: Tumor / Normal
# NEDEN: Bütün karşılaştırma bu etikete dayanıyor; yanlış olursa her şey yanlış olur.
# Etiket veri setine göre farklı sütunda/farklı kelimeyle yazılıyor (GSE10072: "Adenocarcinoma..."/"Normal Lung Tissue",
# GSE19804: tümör/"adjacent normal"). Bu yüzden başlık + kaynak + karakteristik sütunlarını birlikte tarıyoruz.
def grup_bul(satir):
    metin = " ".join(str(satir[c]) for c in ["title", "source_name_ch1"] + char_cols).lower()
    if "normal" in metin:                                   # önce normal: "adjacent normal" içinde tumor da geçebilir
        return "Normal"
    if any(k in metin for k in ["tumor", "tumour", "cancer", "carcinoma"]):
        return "Tumor"
    return np.nan

pheno["group"] = pheno.apply(grup_bul, axis=1)
print(pheno["group"].value_counts(dropna=False))
# Beklenen: GSE19804 → Tumor 60, Normal 60 | GSE10072 → Tumor 58, Normal 49
print(pd.crosstab(pheno["source_name_ch1"], pheno["group"]))   # hangi metin hangi gruba gitti, gözle kontrol et

# Ek bilgi (yorum için): GSE10072'de sigara, GSE19804'te evre/yaş gibi alanlar
ek_col = next((c for c in char_cols if pheno[c].astype(str).str.lower().str.contains("smok|stage").any()), None)
pheno["ek_bilgi"] = pheno[ek_col].astype(str) if ek_col else "yok"
print(pheno["ek_bilgi"].value_counts())

expr = expr[pheno.index]                                   # matris sütun sırası = örnek bilgisi sırası (çok önemli!)
assert pheno["group"].notna().all(), "Etiketlenemeyen örnek var; yukarıdaki tabloyu kontrol et."

# %% [Hücre 5b] Hasta eşleştirmesi (paired tasarım için)
# NEDEN: GSE19804'te her hastadan bir tümör + bir komşu normal doku var. Aynı hastanın iki örneği
# birbirine benzer (genetik arka plan, yaş...). limma'ya "~ hasta + grup" dersek bu hasta farkını
# çıkarır ve yalnızca tümör–normal farkını test eder → daha güçlü ve doğru test.
# Hasta numarasını örnek başlığındaki (title) sayıdan çıkarıyoruz. Önce başlıklara bak:
print(pheno[["title", "group"]].head(10))
import re
pheno["hasta"] = pheno["title"].astype(str).str.extract(r"(\d+)")[0]
kontrol = pheno.groupby("hasta")["group"].apply(lambda g: tuple(sorted(g)))
tam_cift = (kontrol == ("Normal", "Tumor"))
print("Tam eşleşmiş hasta sayısı:", int(tam_cift.sum()), "/", len(kontrol))   # beklenen GSE19804: 60 / 60
PAIRED = bool(tam_cift.all()) and GSE == "GSE19804"
if not tam_cift.all():
    print("UYARI: eşleşmeyen hastalar var:\n", kontrol[~tam_cift].head(10))
print("Paired tasarım kullanılacak mı?", PAIRED)

# %% [Hücre 6] ADIM 2a – Değerler log2 ölçeğinde mi?
# NEDEN: Ham mikroarray yoğunlukları çok çarpık (birkaç gen çok yüksek). log2 dönüşümü dağılımı
# simetrikleştirir ve fold change'i toplama/çıkarmaya çevirir (log2FC = 1 → 2 kat).
# GEO2R'nin kullandığı kural: yüksek yüzdelikler > 100 ise veya aralık çok genişse log2 al.
qx = np.nanquantile(expr.values, [0, 0.25, 0.5, 0.75, 0.99, 1.0])
print("Min, Q1, medyan, Q3, %99, max:", np.round(qx, 2))
log_gerekli = (qx[4] > 100) or (qx[5] - qx[0] > 50 and qx[1] > 0)
print("log2 dönüşümü gerekli mi?", log_gerekli)

if log_gerekli:
    expr = np.log2(expr.clip(lower=1))   # 0 ve negatifleri 1'e çek, log2(1)=0 olsun
    print("log2 uygulandı.")
else:
    print("Veri zaten log2 ölçeğinde, dönüşüm yapılmadı .")

# %% [Hücre 7] Eksik değer kontrolü
print("Eksik (NaN) değer sayısı:", int(expr.isna().sum().sum()))
expr = expr.dropna()                     # eksik değerli probe'ları at (genelde 0 olur)
print("Kalan probe sayısı:", expr.shape[0])

# %% [Hücre 8] ADIM 2b – Boxplot (normalizasyon ÖNCESİ)
# (GSE10072 için derste GEO2R boxplot'unda medyan ≈ 7,4, kutu ≈ 6–8,8 idi.)
# NEDEN: Her kutu bir örneğin bütün genlerdeki değer dağılımı. Örnekler karşılaştırılabilirse
# kutular aşağı yukarı aynı hizada olmalı. Belirgin kaymış bir kutu = teknik sorun/outlier adayı.
import matplotlib.pyplot as plt
import seaborn as sns

RENK = {"Tumor": "#d62728", "Normal": "#1f77b4"}   # plan kuralı: Tumor kırmızı, Normal mavi

def boxplot_ciz(mat, baslik, dosya):
    sira = pheno.sort_values("group").index          # önce Normal, sonra Tumor
    uzun = mat[sira].melt(var_name="sample", value_name="expr")
    uzun["group"] = uzun["sample"].map(pheno["group"])
    fig, ax = plt.subplots(figsize=(18, 5))
    sns.boxplot(data=uzun, x="sample", y="expr", hue="group", palette=RENK,
                dodge=False, fliersize=0, linewidth=0.6, ax=ax)
    ax.set_xticklabels([])                              # 107 isim okunmaz, gizle
    ax.set_xlabel(f"Örnekler (n = {mat.shape[1]}; Normal = {sum(pheno.group=='Normal')}, Tumor = {sum(pheno.group=='Tumor')})")
    ax.set_ylabel("Ekspresyon (log2)")
    ax.set_title(baslik)
    ax.legend(title="Grup", loc="upper right")
    plt.tight_layout()
    fig.savefig(os.path.join(GRAF, dosya), dpi=300)
    plt.show()

boxplot_ciz(expr, f"{GSE} – Normalizasyon öncesi örnek dağılımları", "boxplot_once.png")

# Sayısal özet: medyanları en uçta olan örnekler
med = expr.median()
print("Medyanların aralığı:", round(med.min(), 2), "–", round(med.max(), 2))
print("En düşük 3 medyan:\n", med.nsmallest(3).round(2))
print("En yüksek 3 medyan:\n", med.nlargest(3).round(2))

# %% [Hücre 8b] Expression Density Plot (derste GEO2R'de gösterilen QC grafiği)
# NEDEN: Her eğri bir örneğin değer dağılımı. Eğriler üst üste biniyorsa örnekler karşılaştırılabilir;
# diğerlerinden ayrılan eğri = anormal örnek adayı.
# NOT: Veri quantile normalize edilmişse 120 eğri BİREBİR aynıdır ve son çizilen renk diğerlerini örter.
# Bu yüzden önce Normal'i kalın düz çizgiyle, sonra Tumor'u kesikli çizgiyle üstüne çiziyoruz.
fig, ax = plt.subplots(figsize=(8, 5))
for grp, stil, kalinlik in [("Normal", "-", 2.5), ("Tumor", "--", 1.0)]:
    for gsm in pheno.index[pheno["group"] == grp]:
        sns.kdeplot(expr[gsm], color=RENK[grp], linestyle=stil, linewidth=kalinlik, alpha=0.5, ax=ax)
ax.set_xlabel("Ekspresyon (log2)"); ax.set_ylabel("Yoğunluk")
ax.set_title(f"{GSE} – Örneklerin ekspresyon yoğunluk eğrileri")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([0], [0], color=RENK["Normal"], lw=2.5, label="Normal (n=%d)" % (pheno.group == "Normal").sum()),
                   Line2D([0], [0], color=RENK["Tumor"], lw=1, ls="--", label="Tumor (n=%d)" % (pheno.group == "Tumor").sum())],
          title="Grup")
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "density_once.png"), dpi=300); plt.show()

# Sayısal kanıt: örneklerin dağılımları gerçekten aynı mı?
sirali = np.sort(expr.values, axis=0)
print("Örnekler arası en büyük fark (sıralı değerlerde):", round(float((sirali.max(1) - sirali.min(1)).max()), 4))
# ~0 çıkarsa: tüm örneklerin dağılımı birebir aynı = veri quantile normalize edilmiş.

# %% [Hücre 9] ADIM 2c – Quantile normalizasyonu (gerekirse)
# NEDEN: Medyanlar örnekler arasında belirgin farklıysa (ör. > 0.5 log2) bu teknik bir farktır,
# biyolojik değil. Quantile normalizasyonu her örneğin dağılımını aynı yapar.
# Nasıl: her örnekte değerleri sırala → aynı sıradaki değerlerin ortalamasını al →
#        her değeri kendi sırasındaki ortalamayla değiştir.
def quantile_normalize(df):
    sirali_ort = np.sort(df.values, axis=0).mean(axis=1)            # her sıra için ortalama
    siralar = df.rank(method="first").astype(int).values - 1         # her değerin sırası (0'dan)
    return pd.DataFrame(sirali_ort[siralar], index=df.index, columns=df.columns)

if med.max() - med.min() > 0.5:
    expr_norm = quantile_normalize(expr)
    print("Quantile normalizasyonu uygulandı.")
    boxplot_ciz(expr_norm, f"{GSE} – Quantile normalizasyonu sonrası", "boxplot_sonra.png")
else:
    expr_norm = expr.copy()
    print("Medyanlar zaten çok yakın; ek normalizasyona gerek yok (veri GEO'da işlenmiş).")

# %% [Hücre 10] Kaydet (Adım 3–4 bu dosyalardan devam edecek)
expr_norm.to_csv(os.path.join(VERI, f"{GSE}_expr_log2_norm.csv"))
pheno[["title", "source_name_ch1", "group", "hasta", "ek_bilgi"]].to_csv(os.path.join(VERI, f"{GSE}_pheno.csv"))

# Platform anotasyonu: probe -> Gene Symbol (Adım 4'te lazım)
gpl = gse.gpls[GPL].table
print(GPL, "sütunları:", list(gpl.columns))
gpl[["ID", "Gene Symbol"]].to_csv(os.path.join(VERI, f"{GPL}_probe_gene.csv"), index=False)
print("Kaydedildi:", VERI)

# %% [Hücre 11] Sonuç özeti
print(GSE, GPL, "| Boyut:", expr_norm.shape)
print(pheno["group"].value_counts().to_dict())
print(pheno["ek_bilgi"].value_counts().to_dict())
print("Tam eşleşmiş hasta:", int(tam_cift.sum()), "| PAIRED:", PAIRED)
print("Ham değer özetleri (min,Q1,med,Q3,p99,max):", np.round(qx, 2), "| log2 uygulandı mı:", log_gerekli)
print("Medyan aralığı:", round(med.min(), 2), "-", round(med.max(), 2))
