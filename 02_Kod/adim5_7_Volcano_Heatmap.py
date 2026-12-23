# =====================================================================
# FET407 Grup 7 – Adım 5–7: Volcano Plot + Heatmap
# Önce Adım 1–2 ve Adım 3–4 notebook'ları çalışmış olmalı (CSV'ler Drive'da).
# =====================================================================

# %% [Hücre 1] Drive'ı bağla, dosyaları oku
from google.colab import drive
drive.mount('/content/drive')

import os, glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

GSE = "GSE19804"
bulunan = glob.glob("/content/drive/MyDrive/**/FET407_Grup7_Final", recursive=True)
assert bulunan, "Drive'da FET407_Grup7_Final bulunamadı."
PROJE = bulunan[0]
VERI  = os.path.join(PROJE, "01_Veri", GSE)
GRAF  = os.path.join(PROJE, "03_Sonuclar", "grafikler", GSE)
TABLO = os.path.join(PROJE, "03_Sonuclar", "tablolar", GSE)

expr  = pd.read_csv(os.path.join(VERI, f"{GSE}_expr_log2_norm.csv"), index_col=0)
pheno = pd.read_csv(os.path.join(VERI, f"{GSE}_pheno.csv"), index_col=0)
gen   = pd.read_csv(os.path.join(TABLO, "DEG_tum_genler_v1.csv"), index_col=0)   # index = probe
top10 = pd.read_csv(os.path.join(TABLO, "Top10_gen_v1.csv"), index_col=0)
expr  = expr[pheno.index]
RENK  = {"Tumor": "#d62728", "Normal": "#1f77b4"}
ADJP, LFC = 0.05, 1.0
print("Gen sayısı:", len(gen), "| durum:", gen["durum"].value_counts().to_dict())

# %% [Hücre 2] ADIM 5 – Volcano Plot
# NEDEN: Her gen için iki bilgiyi aynı anda gösterir: değişimin büyüklüğü (x = log2FC) ve
# istatistiksel güven (y = −log10(adj.P)). Sağ üst = tümörde güçlü artan, sol üst = güçlü azalan.
# Kesikli çizgiler eşikler: |log2FC| = 1 ve adj.P = 0.05.
gen["mlog10"] = -np.log10(gen["adj.P.Val"].clip(lower=1e-300))
renkler = {"Up": "#d62728", "Down": "#1f77b4", "Anlamsız": "lightgray"}
sayim = gen["durum"].value_counts()

fig, ax = plt.subplots(figsize=(8, 6.5))
for d in ["Anlamsız", "Down", "Up"]:                      # griler altta kalsın
    s = gen[gen["durum"] == d]
    ax.scatter(s["logFC"], s["mlog10"], c=renkler[d], s=8, alpha=0.6, linewidths=0,
               label=f"{d} (n={sayim.get(d, 0)})")
ax.axvline(-LFC, ls="--", c="black", lw=0.8); ax.axvline(LFC, ls="--", c="black", lw=0.8)
ax.axhline(-np.log10(ADJP), ls="--", c="black", lw=0.8)
# Top 10 genin adını yaz
for probe, r in top10.iterrows():
    y = gen.loc[probe, "mlog10"]
    ax.annotate(r["symbol"], (r["logFC"], y), xytext=(4 if r["logFC"] > 0 else -4, 4),
                textcoords="offset points", ha="left" if r["logFC"] > 0 else "right",
                fontsize=9, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="black", lw=0.5))
ax.set_xlabel("log2 Fold Change (Tumor − Normal)")
ax.set_ylabel("−log10(adjusted p-value)")
ax.set_title(f"{GSE} – Volcano Plot (adj.P < {ADJP}, |log2FC| ≥ {LFC:g})")
ax.legend(loc="lower left", frameon=True, markerscale=2)   # sol üstteki gen adlarını örtmesin
plt.tight_layout(); fig.savefig(os.path.join(GRAF, "Sekil_Volcano_v2.png"), dpi=300); plt.show()

# Yorum için sayılar
print("Up:", sayim.get("Up", 0), "| Down:", sayim.get("Down", 0))
print("logFC aralığı:", round(gen["logFC"].min(), 2), "–", round(gen["logFC"].max(), 2))
print("En yüksek −log10(adj.P) olan 5 gen:\n", gen.nlargest(5, "mlog10")[["symbol", "logFC", "adj.P.Val"]])

# %% [Hücre 3] ADIM 7 – Heatmap: en önemli 50 DEG (25 up + 25 down, |log2FC|'ye göre)
# NEDEN: Seçilen genlerin 120 örnekteki ekspresyonunu renkle gösterir. Her satır (gen) z-score'a
# çevrilir: (değer − genin ortalaması) / genin standart sapması. Böylece ekspresyon düzeyi çok
# farklı genler aynı renk ölçeğinde karşılaştırılabilir; kırmızı = o gen için ortalamanın üstü,
# mavi = altı. Hiyerarşik kümeleme benzer örnekleri ve benzer genleri yan yana dizer.
up25   = gen[gen["durum"] == "Up"].sort_values("logFC", ascending=False).head(25)
down25 = gen[gen["durum"] == "Down"].sort_values("logFC").head(25)
sec = pd.concat([up25, down25])
mat = expr.loc[sec.index]
mat.index = sec["symbol"]
z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1), axis=0)

sutun_renk = pheno["group"].map(RENK).rename("Grup")
g = sns.clustermap(z, cmap="RdBu_r", vmin=-3, vmax=3, col_colors=sutun_renk,
                   method="average", metric="correlation",
                   xticklabels=False, yticklabels=True, figsize=(12, 11),
                   cbar_kws={"label": "z-score"}, dendrogram_ratio=(0.12, 0.08))
g.ax_heatmap.set_xlabel(f"Örnekler (n = {z.shape[1]})"); g.ax_heatmap.set_ylabel("")
g.ax_heatmap.tick_params(axis="y", labelsize=8)
from matplotlib.patches import Patch
g.ax_heatmap.legend(handles=[Patch(color=c, label=k) for k, c in RENK.items()],
                    loc="upper left", bbox_to_anchor=(1.12, 1.08), title="Grup", frameon=False)
g.fig.suptitle(f"{GSE} – En önemli 50 DEG (25 up + 25 down), satır z-score", y=1.03)
g.savefig(os.path.join(GRAF, "Sekil_Heatmap_v2.png"), dpi=300, bbox_inches="tight"); plt.show()

# Yorum için: örnek kümelemesi grupları ne kadar ayırıyor? (ağacı 2 kümeye kes)
from scipy.cluster.hierarchy import fcluster
kume = pd.Series(fcluster(g.dendrogram_col.linkage, 2, criterion="maxclust"), index=z.columns)
print("Örnek kümeleri × grup:\n", pd.crosstab(kume, pheno["group"]))

# %% [Hücre 4] Sonuç özeti
print("Up/Down:", sayim.get("Up", 0), sayim.get("Down", 0))
print(pd.crosstab(kume, pheno["group"]).to_string())
