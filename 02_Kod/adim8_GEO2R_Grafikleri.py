# =====================================================================
# FET407 Grup 7 – Adım 8: Derste gösterilen diğer GEO2R grafikleri
# UMAP, MA plot, Venn diyagramı, adj. p-value histogramı, Q-Q plot, mean-variance
# Önce Adım 1–2 ve Adım 3–4 notebook'ları çalışmış olmalı (CSV'ler Drive'da).
# =====================================================================

# %% [Hücre 1] Drive'ı bağla, dosyaları oku
# NEDEN: Aynı veriyi ve aynı örnek sırasını kullanıyoruz; yeniden indirmeye gerek yok.
import os, glob, sys, subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

GSE = "GSE19804"
if "FET407_PROJE" in os.environ:                 # Colab dışında çalıştırmak için proje klasörü
    PROJE = os.environ["FET407_PROJE"]
else:
    from google.colab import drive
    drive.mount('/content/drive')
    bulunan = glob.glob("/content/drive/MyDrive/**/FET407_Grup7_Final", recursive=True)
    assert bulunan, "Drive'da FET407_Grup7_Final bulunamadı."
    PROJE = bulunan[0]
VERI  = os.path.join(PROJE, "01_Veri", GSE)
GRAF  = os.path.join(PROJE, "03_Sonuclar", "grafikler", GSE)
TABLO = os.path.join(PROJE, "03_Sonuclar", "tablolar", GSE)

expr  = pd.read_csv(os.path.join(VERI, f"{GSE}_expr_log2_norm.csv"), index_col=0)
pheno = pd.read_csv(os.path.join(VERI, f"{GSE}_pheno.csv"), index_col=0)
gen   = pd.read_csv(os.path.join(TABLO, "DEG_tum_genler_v1.csv"), index_col=0)
top10 = pd.read_csv(os.path.join(TABLO, "Top10_gen_v1.csv"), index_col=0)
expr  = expr[pheno.index]
pheno["hasta"] = pheno["hasta"].astype(str)
RENK = {"Tumor": "#d62728", "Normal": "#1f77b4"}
ADJP, LFC = 0.05, 1.0
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
                     "legend.fontsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9})
def tr(n):                                       # 1960 → "1.960" (rapordaki yazım)
    return f"{int(n):,}".replace(",", ".")
print("Matris:", expr.shape, "| Gruplar:", pheno["group"].value_counts().to_dict())

# %% [Hücre 2] Eşleşmiş limma'yı prob seti düzeyinde yeniden hesapla (~ hasta + grup)
# NEDEN: Q-Q ve mean-variance grafikleri bütün prob setlerinin t ve sigma değerlerini ister;
# Adım 4'te bunları kaydetmemiştik. Hesap Adım 4 ile aynıdır, sonunda karşılaştırıp doğruluyoruz.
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

tumor = (pheno["group"] == "Tumor").astype(float).rename("groupTumor")
hasta = pd.get_dummies(pheno["hasta"], prefix="hasta", dtype=float)
X = pd.concat([hasta, tumor], axis=1).values
Y = expr.values.astype(float)
XtX_inv = np.linalg.inv(X.T @ X)
B = Y @ X @ XtX_inv
df_res = X.shape[0] - X.shape[1]
s2 = ((Y - B @ X.T) ** 2).sum(1) / df_res        # her prob setinin artık varyansı (sigma²)
e = np.log(s2) - digamma(df_res / 2) + np.log(df_res / 2)
evar = e.var(ddof=1) - polygamma(1, df_res / 2)
d0 = float(2 * _trigamma_inverse(evar))          # empirical Bayes önsel serbestlik derecesi
s02 = float(np.exp(e.mean() + digamma(d0 / 2) - np.log(d0 / 2)))   # önsel varyans
s2_post = (d0 * s02 + df_res * s2) / (d0 + df_res)
df_top = df_res + d0
res = pd.DataFrame({"logFC": B[:, -1], "AveExpr": Y.mean(1), "sigma": np.sqrt(s2)}, index=expr.index)
res["t"] = res["logFC"] / np.sqrt(XtX_inv[-1, -1] * s2_post)
res["P.Value"] = 2 * stats.t.sf(res["t"].abs(), df_top)
res["adj.P.Val"] = multipletests(res["P.Value"], method="fdr_bh")[1]
res["anlamli"] = (res["adj.P.Val"] < ADJP) & (res["logFC"].abs() >= LFC)

ortak = res.loc[gen.index]
print("Adım 4 tablosuyla en büyük fark | logFC:", (ortak["logFC"] - gen["logFC"]).abs().max(),
      "| t:", (ortak["t"] - gen["t"]).abs().max())
print(f"df = {df_res}, d0 = {d0:.2f}, toplam df = {df_top:.2f}, önsel sigma = {np.sqrt(s02):.3f}")
print("Anlamlı prob seti:", int(res["anlamli"].sum()))

# %% [Hücre 3] Şekil 6 – UMAP
# NEDEN: PCA doğrusal bir yöntemdir. UMAP komşuluk ilişkilerini korur: birbirine benzeyen
# örnekler yakın düşer. GEO2R gibi bütün prob setleri ve 15 komşu kullanılır.
# Eksenlerin ve kümeler arası uzaklığın sayısal anlamı yoktur, yalnızca yakınlığa bakılır.
try:
    import umap
except ImportError:
    subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "umap-learn"])
    import umap
um = umap.UMAP(n_neighbors=15, random_state=42, n_jobs=1).fit_transform(expr.T.values)
um = pd.DataFrame(um, columns=["UMAP1", "UMAP2"], index=expr.columns).join(pheno[["group", "hasta"]])

fig, ax = plt.subplots(figsize=(6.5, 5))
for g, isaret in [("Normal", "s"), ("Tumor", "o")]:
    d = um[um["group"] == g]
    ax.scatter(d["UMAP1"], d["UMAP2"], c=RENK[g], marker=isaret, s=34, edgecolor="white",
               linewidth=0.5, label=f"{g} (n={len(d)})")
ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
ax.set_title(f"{GSE} – UMAP (komşu sayısı = 15)")
ax.legend(title="Grup", loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False)
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_UMAP_v1.png"), dpi=300); plt.show()

# Yorum için: her örneğin, UMAP'te en yakın 15 komşusunun çoğu hangi gruptan?
xy = um[["UMAP1", "UMAP2"]].values
uzak = ((xy[:, None] - xy[None]) ** 2).sum(-1); np.fill_diagonal(uzak, np.inf)
komsu = np.argsort(uzak, axis=1)[:, :15]
tum = (um["group"] == "Tumor").values
um["tumor_komsu"] = tum[komsu].sum(1)
karsi = um[(um["tumor_komsu"] > 7) != tum]
print("Komşularının çoğu karşı gruptan olan örnekler:", len(karsi)); print(karsi.round(2).to_string())

# %% [Hücre 4] Şekil 7 – MA plot
# NEDEN: Volcano plot'a girmeyen bir bilgiyi ekler: genin ortalama ifade düzeyi (x ekseni).
# Volcano ile aynı 22.880 gen kullanılır, böylece iki grafikteki sayılar birebir tutar.
renkler = {"Anlamsız": "lightgray", "Down": "#1f77b4", "Up": "#d62728"}
sayim = gen["durum"].value_counts()
fig, ax = plt.subplots(figsize=(6.5, 4.8))
for d, c in renkler.items():
    s = gen[gen["durum"] == d]
    ax.scatter(s["AveExpr"], s["logFC"], c=c, s=6, alpha=0.6, linewidths=0, rasterized=True,
               label=f"{d} (n={tr(len(s))})")
for y in (-LFC, LFC):
    ax.axhline(y, ls="--", c="black", lw=0.8)
ax.axhline(0, c="black", lw=0.6)
# Etiket yerleri elle seçildi (x, y); ince çizgi etiketi kendi noktasına bağlar
yer = {"COL11A1": (4.2, 3.7), "HS6ST2": (5.3, 4.5), "SPINK1": (7.0, 4.7), "COL10A1": (8.7, 4.4),
       "SPP1": (11.2, 4.6), "SLC6A4": (5.6, -3.7), "GPM6A": (6.2, -4.6), "WIF1": (8.8, -4.7),
       "AGER": (11.2, -4.7), "FABP4": (11.6, -3.9)}
for p, r in top10.iterrows():
    nokta = (r["AveExpr"], r["logFC"])
    ax.annotate(r["symbol"], nokta, xytext=yer.get(r["symbol"], nokta), ha="center", va="center",
                fontsize=9, arrowprops=dict(arrowstyle="-", color="black", lw=0.6, shrinkA=1, shrinkB=1))
ax.set_ylim(-5, 5.2)
ax.set_xlabel("Ortalama log2 ekspresyon (120 örnek)"); ax.set_ylabel("log2 Fold Change (Tumor − Normal)")
ax.set_title(f"{GSE} – MA plot (adj.P < {ADJP}, |log2FC| ≥ {LFC:g})")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, frameon=False, markerscale=3)
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_MA_v1.png"), dpi=300); plt.show()
aralik = pd.cut(gen["AveExpr"], [0, 4, 6, 8, 10, 16])
print("Ortalama ifade aralığına göre gen sayısı:\n", pd.crosstab(aralik, gen["durum"]))
print("Ortalama ifade medyanı:", gen.groupby("durum")["AveExpr"].median().round(2).to_dict())

# %% [Hücre 5] Şekil 8 – Venn diyagramı
# NEDEN: Tek karşılaştırmamız (tümör – normal) olduğu için iki ANALİZİ karşılaştırıyoruz:
# bizim eşleşmiş limma ve GEO2R'nin eşleşmesiz limma'sı. Kesişim = ikisinin de seçtiği prob setleri.
# GEO2R tablosunda logFC'nin yönü terstir (Normal − Tumor), bu yüzden işareti çevrilir.
geo = pd.read_csv(os.path.join(TABLO, "GSE19804.top.table.tsv"), sep="\t").set_index("ID")
geo["logFC"] = -geo["logFC"]
A = set(res.index[res["anlamli"]])
G = set(geo.index[(geo["adj.P.Val"] < ADJP) & (geo["logFC"].abs() >= LFC)])
ortak_p = sorted(A & G)
ayni_yon = int((np.sign(res.loc[ortak_p, "logFC"]) == np.sign(geo.loc[ortak_p, "logFC"])).sum())
disarida = len(set(res.index) - A - G)
print("GEO2R tablosu:", len(geo), "prob seti | bizde", len(A), "| GEO2R", len(G), "| ortak", len(ortak_p),
      "| yalnız biz", len(A - G), "| yalnız GEO2R", len(G - A), "| hiçbiri", disarida, "| aynı yön", ayni_yon)
print("Yalnız birinde olanlar:\n", res.loc[sorted(A ^ G), ["logFC", "adj.P.Val"]].join(
      geo[["logFC", "adj.P.Val"]], rsuffix="_GEO2R").to_string())

# İki küme birebir aynı çıktığı için iki daire de tam üst üste biner; küme farklı olsaydı
# bu çizim yanlış olurdu, o yüzden önce kontrol ediyoruz.
from matplotlib.patches import Circle, Rectangle
assert A == G, "Kümeler farklı: iki ayrı daire çizilmeli"
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.add_patch(Rectangle((-2.9, -1.6), 6.3, 3.2, fc="white", ec="gray", lw=1))
ax.add_patch(Circle((-1.4, 0), 1.3, fc="#1b9e77", ec="none", alpha=0.25))
ax.add_patch(Circle((-1.4, 0), 1.3, fc="none", ec="#1b9e77", lw=3))
ax.add_patch(Circle((-1.4, 0), 1.3, fc="none", ec="#4b459c", lw=3, ls=(0, (4, 4))))
ax.text(-1.4, 0.08, tr(len(ortak_p)), ha="center", va="center", fontsize=20, fontweight="bold")
ax.text(-1.4, -0.38, "ortak prob seti", ha="center", va="center")
ax.text(0.2, 0.85, f"Eşleşmiş limma (bizim analiz): {tr(len(A))}", color="#0f6b50", va="center")
ax.text(0.2, 0.50, f"GEO2R (eşleşmesiz): {tr(len(G))}", color="#4b459c", va="center")
ax.text(0.2, 0.05, f"Yalnız birinde seçilen: {len(A ^ G)}", va="center")
ax.text(0.2, -1.25, f"İkisinde de seçilmeyen: {tr(disarida)}", va="center")
ax.set_xlim(-3.0, 3.5); ax.set_ylim(-1.7, 1.7); ax.set_aspect("equal"); ax.axis("off")
ax.set_title(f"{GSE} – Venn diyagramı (anlamlı prob setleri)")
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_Venn_v1.png"), dpi=300); plt.show()

# %% [Hücre 6] Şekil 9 – Düzeltilmiş p-değeri histogramı
# NEDEN: Bütün testlerin genel görünümünü verir. Fark olmasaydı düzeltilmiş p-değerleri 1'e
# yakın toplanırdı; ilk sütunun (0–0,05) yüksekliği yaygın bir farkı gösterir.
kenar = np.linspace(0, 1, 21)
n, _ = np.histogram(res["adj.P.Val"], bins=kenar)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
bar = ax.bar(kenar[:-1], n, width=0.05, align="edge", color="lightgray", edgecolor="white")
bar[0].set_color("#d62728"); bar[0].set_edgecolor("white")
kucuk = int((res["adj.P.Val"] < ADJP).sum())
ax.annotate(f"adj.P < 0.05: {tr(kucuk)} prob seti", (0.05, n[0]), xytext=(8, -4),
            textcoords="offset points", va="top")
ax.set_xlim(0, 1); ax.set_ylim(0, n[0] * 1.06)
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: tr(v)))
ax.set_xlabel("Adjusted p-value (BH)"); ax.set_ylabel("Prob seti sayısı")
ax.set_title(f"{GSE} – Adjusted p-value histogramı ({tr(len(res))} prob seti)")
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_AdjP_Histogram_v1.png"), dpi=300); plt.show()
print("Sütunlar:", n.tolist())
print(f"adj.P < 0.05: {kucuk} (%{100*kucuk/len(res):.1f}) | bunlardan |log2FC| ≥ 1: {int(res['anlamli'].sum())}")

# %% [Hücre 7] Şekil 10 – Q-Q plot (moderated t)
# NEDEN: Gözlenen t değerlerini, "hiçbir gen değişmiyor" varsayımında beklenen t dağılımıyla
# karşılaştırır. Noktalar kırmızı çizgiden (y = x) ne kadar uzaksa fark o kadar beklenenden büyüktür.
t_sirali = np.sort(res["t"].values)
N = len(t_sirali)
teorik = stats.t.ppf((np.arange(1, N + 1) - 0.5) / N, df_top)
fig, ax = plt.subplots(figsize=(6.5, 4.8))
ax.scatter(teorik, t_sirali, s=6, c="#1f77b4", linewidths=0, rasterized=True, label="Prob setleri")
u = np.array([teorik[0], teorik[-1]])
ax.plot(u, u, c="#d62728", lw=1.5, label="Beklenen (y = x)")
ax.set_xlabel(f"Teorik t kantilleri (df = {df_top:.1f})"); ax.set_ylabel("Gözlenen moderated t")
ax.set_title(f"{GSE} – Q-Q plot (moderated t)")
ax.legend(loc="upper left", frameon=False, markerscale=3)
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_QQ_v1.png"), dpi=300); plt.show()
print(f"Gözlenen t: {t_sirali[0]:.1f} … {t_sirali[-1]:.1f} | teorik: {teorik[0]:.1f} … {teorik[-1]:.1f}")
print("Gözlenen çeyrekler:", np.percentile(t_sirali, [25, 50, 75]).round(2),
      "| teorik çeyrekler:", stats.t.ppf([.25, .5, .75], df_top).round(2))

# %% [Hücre 8] Şekil 11 – Mean-variance trend
# NEDEN: Genin ortalama ifadesi ile değişkenliği arasında ilişki var mı? limma'nın eBayes adımı
# bütün genler için tek bir önsel varyans (düz çizgi) kullanır; eğri çizgi gerçek eğilimi gösterir.
# sigma = hasta ve grup farkı çıkarıldıktan sonra kalan standart sapma; y ekseni karekökü (dersteki gibi).
y = np.sqrt(res["sigma"])
dilim = pd.qcut(res["AveExpr"], 40)
egilim = pd.DataFrame({"x": res["AveExpr"], "y": y}).groupby(dilim, observed=True).median()
fig, ax = plt.subplots(figsize=(6.5, 4.8))
ax.scatter(res["AveExpr"], y, s=4, c="gray", alpha=0.25, linewidths=0, rasterized=True, label="Prob setleri")
ax.plot(egilim["x"], egilim["y"], c="#d62728", lw=2, label="Eğilim (40 dilimin medyanı)")
ax.axhline(s02 ** 0.25, c="#1f77b4", lw=2, ls="--", label="limma önsel değeri (sabit)")
ax.set_xlabel("Ortalama log2 ekspresyon (120 örnek)"); ax.set_ylabel("√sigma")
ax.set_title(f"{GSE} – Mean-variance trend")
leg = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, frameon=False, markerscale=3)
for h in leg.legend_handles: h.set_alpha(1)
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_MeanVariance_v1.png"), dpi=300); plt.show()
print(f"Önsel √sigma = {s02**0.25:.3f}"); print(egilim.iloc[::3].round(3).to_string())
rho = stats.spearmanr(res["AveExpr"], res["sigma"])[0]
print(f"Spearman (ortalama ifade, sigma) = {rho:.2f}")

# %% [Hücre 9] Tabloyu kaydet
res.rename_axis("probe").reset_index().to_csv(
    os.path.join(TABLO, "DEG_tum_problar_v1.csv.gz"), index=False, float_format="%.6g")
um.to_csv(os.path.join(TABLO, "UMAP_koordinatlar_v1.csv"))
print("Kaydedildi:", GRAF)
