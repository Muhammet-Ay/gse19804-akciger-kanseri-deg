# =====================================================================
# FET407 Grup 7 – Adım 3–4: PCA + Diferansiyel ekspresyon (paired limma)
# Önce Adım 1–2 notebook'u çalışmış olmalı (CSV dosyaları Drive'da).
# =====================================================================

# %% [Hücre 1] Drive'ı bağla, klasörleri bul, verileri oku
# NEDEN: Adım 1–2'de kaydettiğimiz matrisi tekrar indirmeden kullanıyoruz (hızlı).
from google.colab import drive
drive.mount('/content/drive')

import os, glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

GSE = "GSE19804"
bulunan = glob.glob("/content/drive/MyDrive/**/FET407_Grup7_Final", recursive=True)
assert bulunan, "Drive'da FET407_Grup7_Final bulunamadı; Drive'ı doğru hesapla bağladın mı?"
PROJE = bulunan[0]
VERI  = os.path.join(PROJE, "01_Veri", GSE)
GRAF  = os.path.join(PROJE, "03_Sonuclar", "grafikler", GSE)
TABLO = os.path.join(PROJE, "03_Sonuclar", "tablolar", GSE)
for d in (GRAF, TABLO):
    os.makedirs(d, exist_ok=True)

expr  = pd.read_csv(os.path.join(VERI, f"{GSE}_expr_log2_norm.csv"), index_col=0)
pheno = pd.read_csv(os.path.join(VERI, f"{GSE}_pheno.csv"), index_col=0)
annot = pd.read_csv(os.path.join(VERI, "GPL570_probe_gene.csv"))
expr  = expr[pheno.index]                      # sütun sırası = örnek bilgisi sırası
pheno["hasta"] = pheno["hasta"].astype(str)
RENK = {"Tumor": "#d62728", "Normal": "#1f77b4"}
print("Klasör:", PROJE)
print("Matris:", expr.shape, "| Gruplar:", pheno["group"].value_counts().to_dict())

# %% [Hücre 2] ADIM 3 – PCA (Principal Component Analysis)
# NEDEN: 54.675 boyutlu veriyi 2 boyuta indirip örneklerin birbirine benzerliğini görmek.
# Hocanın notu: PCA, gen ekspresyonundaki temel varyasyonları ve gruplar arası örüntüleri ortaya çıkarır.
# Yöntem: en değişken 1000 prob seçilir (gürültüyü azaltır), her gen standartlaştırılır (ort=0, sd=1),
# sonra PCA. Örnekler satır olmalı → expr.T
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

top_var = expr.var(axis=1).sort_values(ascending=False).index[:1000]
X = StandardScaler().fit_transform(expr.loc[top_var].T)
pca = PCA(n_components=5).fit(X)
pcs = pd.DataFrame(pca.transform(X)[:, :2], columns=["PC1", "PC2"], index=expr.columns)
pcs["group"] = pheno["group"]; pcs["hasta"] = pheno["hasta"]
var1, var2 = pca.explained_variance_ratio_[:2] * 100
print(f"PC1: %{var1:.1f} | PC2: %{var2:.1f} | ilk 5 PC toplam: %{pca.explained_variance_ratio_.sum()*100:.1f}")

fig, ax = plt.subplots(figsize=(7, 6))
# Aynı hastanın tümör ve normal örneğini ince gri çizgiyle bağla (paired tasarımı göstermek için)
for h, d in pcs.groupby("hasta"):
    if len(d) == 2:
        ax.plot(d["PC1"], d["PC2"], color="lightgray", linewidth=0.6, zorder=1)
for g, d in pcs.groupby("group"):
    ax.scatter(d["PC1"], d["PC2"], c=RENK[g], label=f"{g} (n={len(d)})", s=40,
               edgecolor="white", linewidth=0.5, zorder=2)
ax.set_xlabel(f"PC1 (%{var1:.1f} varyans)"); ax.set_ylabel(f"PC2 (%{var2:.1f} varyans)")
ax.set_title(f"{GSE} – PCA (en değişken 1000 prob)")
ax.legend(title="Grup"); ax.axhline(0, color="gray", lw=0.4); ax.axvline(0, color="gray", lw=0.4)
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_PCA_v1.png"), dpi=300); plt.show()

# Sayısal destek: PC1 tümör ve normali ne kadar ayırıyor? Yanlış tarafta kalan örnek var mı?
ort = pcs.groupby("group")["PC1"].mean()
print("PC1 ortalaması:", ort.round(2).to_dict())
esik = ort.mean()
tumor_tarafi = np.sign(ort["Tumor"] - esik)
yanlis = pcs[np.sign(pcs["PC1"] - esik) != np.where(pcs["group"] == "Tumor", tumor_tarafi, -tumor_tarafi)]
print("PC1'e göre karşı grubun tarafında kalan örnek sayısı:", len(yanlis))
print(yanlis[["group", "hasta", "PC1", "PC2"]].round(2))

# %% [Hücre 3] limma fonksiyonları (GEO2R'nin kullandığı moderated t-test)
# NEDEN: Klasik t-test her geni tek başına değerlendirir; 60 örnekte bazı genlerin varyansı tesadüfen
# çok küçük çıkar ve sahte anlamlılık üretir. limma, tüm genlerin varyans bilgisini paylaşarak
# (empirical Bayes) her genin varyansını daha güvenilir tahmin eder → "moderated t".
# Bu kod R'daki limma::lmFit + eBayes ile aynı hesabı yapar (kaynak: Smyth 2004).
from scipy.special import digamma, polygamma
from scipy import stats
from statsmodels.stats.multitest import multipletests

def _trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y

def _fit_f_dist(s2, df1):
    z = np.log(s2)
    e = z - digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - polygamma(1, df1 / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        return float(d0), float(np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2)))
    return np.inf, float(np.exp(emean))

def limma_lm(expr, design, coef):
    X = design.values.astype(float); Y = expr.values.astype(float)
    n, k = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    B = Y @ X @ XtX_inv
    df_res = n - k
    s2 = ((Y - B @ X.T) ** 2).sum(1) / df_res
    j = list(design.columns).index(coef)
    d0, s02 = _fit_f_dist(s2, df_res)
    s2_post = s2 if np.isinf(d0) else (d0 * s02 + df_res * s2) / (d0 + df_res)
    logfc = B[:, j]
    t = logfc / (np.sqrt(XtX_inv[j, j]) * np.sqrt(s2_post))
    p = 2 * stats.t.sf(np.abs(t), min(df_res + d0, df_res * len(s2)))
    res = pd.DataFrame({"logFC": logfc, "AveExpr": Y.mean(1), "t": t, "P.Value": p}, index=expr.index)
    res["adj.P.Val"] = multipletests(p, method="fdr_bh")[1]
    print(f"limma: artık serbestlik derecesi = {df_res}, önsel d0 = {d0:.2f}")
    return res.sort_values("P.Value")

# %% [Hücre 4] ADIM 4 – Paired limma: ~ hasta + grup
# NEDEN: Her hastadan hem tümör hem normal örnek var. "hasta" terimini modele koyunca kişiden kişiye
# değişen temel ekspresyon farkı çıkarılır; geriye yalnızca tümör–normal farkı kalır.
# logFC = Tumor − Normal (log2). Pozitif = tümörde artmış (up), negatif = azalmış (down).
tumor = (pheno["group"] == "Tumor").astype(float).rename("groupTumor")
hasta = pd.get_dummies(pheno["hasta"], prefix="hasta", dtype=float)   # her hasta için bir sütun
design = pd.concat([hasta, tumor], axis=1)
print("Tasarım matrisi:", design.shape, "(120 örnek × 60 hasta + 1 grup)")
res = limma_lm(expr, design, "groupTumor")

# %% [Hücre 5] Probe → Gene Symbol ve tekrarların temizlenmesi
# NEDEN: Bir gen birden fazla prob setiyle ölçülebilir (ders notu). Rapor gen düzeyinde olacak.
# Kural (raporda yazılacak): sembolü olmayan problar atıldı; birden fazla gene eşlenen problarda
# ("A /// B") ilk sembol alındı; aynı gene ait problardan ORTALAMA EKSPRESYONU (AveExpr) en yüksek olan tutuldu.
annot = annot.rename(columns={"ID": "probe", "Gene Symbol": "symbol"}).set_index("probe")
res["symbol"] = annot.reindex(res.index)["symbol"].astype(str).str.split(" /// ").str[0]
res.loc[res["symbol"].isin(["nan", "", "None"]), "symbol"] = np.nan
print("Sembolsüz prob:", int(res["symbol"].isna().sum()))
gen = (res.dropna(subset=["symbol"])
          .sort_values("AveExpr", ascending=False)
          .drop_duplicates("symbol")
          .sort_values("P.Value"))
gen.index.name = "probe"
print("Tekil gen sayısı:", len(gen))

# %% [Hücre 6] Anlamlı genler: adj.P.Val < 0.05 ve |logFC| ≥ 1 (derste kullanılan eşik)
ADJP, LFC = 0.05, 1.0
gen["durum"] = np.where((gen["adj.P.Val"] < ADJP) & (gen["logFC"] >= LFC), "Up",
                np.where((gen["adj.P.Val"] < ADJP) & (gen["logFC"] <= -LFC), "Down", "Anlamsız"))
sayim = gen["durum"].value_counts()
print("Gen düzeyinde:", sayim.to_dict())
prob_sayisi = ((res["adj.P.Val"] < ADJP) & (res["logFC"].abs() >= LFC)).sum()
print("Prob düzeyinde anlamlı (GEO2R'deki Venn sayısıyla karşılaştırılabilir):", int(prob_sayisi))

# %% [Hücre 7] En önemli 10 gen: |logFC|'ye göre en yüksek 5 Up + 5 Down (anlamlılar arasından)
# NEDEN: Hoca up/down açıklaması istiyor; dengeli tablo iki yönü de gösteriyor.
up5   = gen[gen["durum"] == "Up"].sort_values("logFC", ascending=False).head(5)
down5 = gen[gen["durum"] == "Down"].sort_values("logFC").head(5)
top10 = pd.concat([up5, down5])[["symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "durum"]]
pd.set_option("display.float_format", lambda v: f"{v:.3g}")
print(top10.to_string())

# %% [Hücre 8] Kaydet
gen.to_csv(os.path.join(TABLO, "DEG_tum_genler_v1.csv"))
gen[gen["durum"] != "Anlamsız"].to_csv(os.path.join(TABLO, "DEG_anlamli_v1.csv"))
top10.to_csv(os.path.join(TABLO, "Top10_gen_v1.csv"))
pcs.to_csv(os.path.join(TABLO, "PCA_koordinatlar_v1.csv"))
print("Kaydedildi:", TABLO, os.listdir(TABLO))

# %% [Hücre 9] Sonuç özeti
print(f"PC1 %{var1:.1f}, PC2 %{var2:.1f} | karşı tarafta kalan örnek: {len(yanlis)}")
print("Gen düzeyinde:", sayim.to_dict(), "| prob düzeyinde anlamlı:", int(prob_sayisi), "| tekil gen:", len(gen))
print(top10[["symbol", "logFC", "adj.P.Val", "durum"]].to_string())
print("En anlamlı 5 gen (p'ye göre):", gen.head(5)["symbol"].tolist())
