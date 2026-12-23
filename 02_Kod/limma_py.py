import numpy as np, pandas as pd
from scipy.special import digamma, polygamma
from scipy import stats
from statsmodels.stats.multitest import multipletests

def trigamma(x):
    return polygamma(1, x)

def trigamma_inverse(x):
    # limma::trigammaInverse ile aynı Newton yöntemi
    x = np.asarray(x, dtype=float)
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = trigamma(y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y

def fit_f_dist(s2, df1):
    # limma::fitFDist – genler arası varyans dağılımından önsel (prior) tahmin
    z = np.log(s2)
    e = z - digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    n = len(e)
    evar = ((e - emean) ** 2).sum() / (n - 1) - trigamma(df1 / 2)
    if evar > 0:
        d0 = 2 * trigamma_inverse(evar)
        s02 = np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0 = np.inf
        s02 = np.exp(emean)
    return float(d0), float(s02)

def limma_two_group(expr, group, case="Tumor", control="Normal"):
    """limma lmFit + eBayes (GEO2R ile aynı model, iki grup).
    expr: prob seti x örnek (log2), group: örnek sırasıyla aynı etiketler."""
    group = np.asarray(group)
    X = expr.values.astype(float)
    a, b = X[:, group == case], X[:, group == control]
    n1, n2 = a.shape[1], b.shape[1]
    logfc = a.mean(1) - b.mean(1)
    df_res = n1 + n2 - 2
    s2 = (((a - a.mean(1, keepdims=True)) ** 2).sum(1) +
          ((b - b.mean(1, keepdims=True)) ** 2).sum(1)) / df_res
    d0, s02 = fit_f_dist(s2, df_res)
    s2_post = s2 if np.isinf(d0) else (d0 * s02 + df_res * s2) / (d0 + df_res)
    se = np.sqrt(s2_post * (1 / n1 + 1 / n2))
    t = logfc / se
    df_total = min(df_res + d0, df_res * len(s2))
    p = 2 * stats.t.sf(np.abs(t), df_total)
    res = pd.DataFrame({"logFC": logfc, "AveExpr": X.mean(1), "t": t, "P.Value": p},
                       index=expr.index)
    res["adj.P.Val"] = multipletests(p, method="fdr_bh")[1]
    res.attrs.update(d0=d0, s02=s02)
    return res.sort_values("P.Value")


def limma_lm(expr, design, coef):
    """Genel limma lmFit + eBayes (tam rütbeli tasarım, eksik değer yok).
    design: örnek x katsayı DataFrame (örnek sırası expr sütunlarıyla aynı).
    coef: test edilecek katsayının sütun adı (ör. "groupTumor").
    Eşleşmiş tasarım için: design = pd.get_dummies(hasta) + grup göstergesi (~ hasta + grup)."""
    X = design.values.astype(float)
    Y = expr.values.astype(float)
    n, k = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    B = Y @ X @ XtX_inv                                  # gen x katsayı
    resid = Y - B @ X.T
    df_res = n - k
    s2 = (resid ** 2).sum(1) / df_res
    j = list(design.columns).index(coef)
    stdev_unscaled = np.sqrt(XtX_inv[j, j])
    d0, s02 = fit_f_dist(s2, df_res)
    s2_post = s2 if np.isinf(d0) else (d0 * s02 + df_res * s2) / (d0 + df_res)
    logfc = B[:, j]
    t = logfc / (stdev_unscaled * np.sqrt(s2_post))
    df_total = min(df_res + d0, df_res * len(s2))
    p = 2 * stats.t.sf(np.abs(t), df_total)
    res = pd.DataFrame({"logFC": logfc, "AveExpr": Y.mean(1), "t": t, "P.Value": p},
                       index=expr.index)
    res["adj.P.Val"] = multipletests(p, method="fdr_bh")[1]
    res.attrs.update(d0=d0, s02=s02, df_residual=df_res)
    return res.sort_values("P.Value")
