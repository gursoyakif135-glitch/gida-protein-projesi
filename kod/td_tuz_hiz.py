#!/usr/bin/env python3
"""Baklagil 7S/11S tuz modeli + isitma hizi terimi.

Td = aile sabiti + b*log10(I/100 mM) + k*log10(hiz / 1 C/dk)
Noktalar: veri/Td_globulin_iyonik_guc_noktalar.csv (hiz sutunu bu betikte eklenir; makalede yazili hizlar).
Hizi yazili olmayan kaynaklar (Kimura, Zheng aktarimlari; Prak ozet okumasi) hiz teriminin kestiriminde kullanilmaz.
Cikti: veri/Td_globulin_tuz_hiz_noktalar.csv, veri/Td_isitma_hizi_serileri.csv
"""
import os
import numpy as np
import pandas as pd

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V = os.path.join(KOK, "veri")
d = pd.read_csv(os.path.join(V, "Td_globulin_iyonik_guc_noktalar.csv"))
HIZ = {"OKane": 1.0, "Lakemond": 1.0, "Zhang": 1.0, "Atil": 1.0, "Renkema": 1.0}  # C/dk, makalelerde yazili
d["hiz"] = d.kaynak.map(HIZ)
# O'Kane 2004 Bolum 4 Tablo 1: ayni ornek 0,5 C/dk'da (I = 0,2)
ek = pd.DataFrame([dict(aile="11S", kaynak="OKane", tur="bezelye", I=200, Td=87.0, hiz=0.5), dict(aile="11S", kaynak="OKane", tur="soya", I=200, Td=86.0, hiz=0.5)])
ek["x"] = np.log10(ek.I) - 2
d = pd.concat([d, ek], ignore_index=True)
d["r"] = np.log10(d.hiz)
d.to_csv(os.path.join(V, "Td_globulin_tuz_hiz_noktalar.csv"), index=False, encoding="utf-8-sig")
print(d.groupby("hiz", dropna=False).size().rename("nokta").to_string())

# 1) Kaynak ici hiz serileri (tum proteinler): k = dTd / dlog10(hiz)
t = pd.read_csv(os.path.join(V, "Td_tam_okuma.csv"))
s = t[t.Td.notna() & t.rate.notna() & t.method.str.contains("DSC") & ~t.Td_kind.str.contains("onset", na=False) & t.added_salt_type.fillna("").str.contains("^$|none|NaCl|phosphate", case=False)]
s = s[~((s.first_author == "Wang") & s["where"].fillna("").str.contains("2.6|salt", case=False))]
out = []
for k, g in s.groupby(["first_author", "protein", "ph", "conc", "I_mM"], dropna=False):
    m = g.groupby("rate").Td.mean()
    if len(m) >= 2:
        out.append(dict(kaynak=k[0], protein=k[1], derisim=k[3], hizlar=";".join(f"{i:g}" for i in m.index), Td=";".join(f"{v:.2f}" for v in m.values),
                        k_C_10kat=round(np.polyfit(np.log10(m.index), m.values, 1)[0], 1)))
o = pd.DataFrame(out); print("\nKAYNAK ICI HIZ SERILERI"); print(o.to_string(index=False))
o.to_csv(os.path.join(V, "Td_isitma_hizi_serileri.csv"), index=False, encoding="utf-8-sig")

# 2) Ortak model: hizi bilinen noktalarla k serbest
b = d[d.hiz.notna()]
X = np.column_stack([(b.aile == "7S") * 1.0, (b.aile == "11S") * 1.0, b.x, b.r])
c = np.linalg.lstsq(X, b.Td, rcond=None)[0]
res = b.Td - X @ c
print("\nhizi bilinen %d nokta (%d kaynak): 7S %.1f, 11S %.1f, tuz egimi %.1f, hiz katsayisi k = %.1f C/10 kat, kalinti RMS %.2f" % (len(b), b.kaynak.nunique(), c[0], c[1], c[2], c[3], np.sqrt((res ** 2).mean())))
print("hiz != 1 olan nokta sayisi:", int((b.hiz != 1).sum()), "(hepsi O'Kane; k yalniz bu iki ciftten geliyor)")

# 3) k sabitlenince kaynak-disari hata degisiyor mu? (hizi bilinmeyenler 1 C/dk sayilir: varsayim)
K = c[3]
a = d.copy(); a["Tn"] = a.Td - K * a.r.fillna(0)
def fit(tr, y):
    Z = np.column_stack([(tr.aile == "7S") * 1.0, (tr.aile == "11S") * 1.0, tr.x]); return np.linalg.lstsq(Z, tr[y], rcond=None)[0]
def loso(y):
    E = []
    for kk in a.kaynak.unique():
        tr, te = a[a.kaynak != kk], a[a.kaynak == kk]; cc = fit(tr, y); E += list(te[y] - (np.where(te.aile == "7S", cc[0], cc[1]) + cc[2] * te.x))
    return np.abs(E).mean()
print("kaynak-disari ortalama mutlak hata: hiz duzeltmesiz %.2f | hiz duzeltmeli %.2f (n=%d)" % (loso("Td"), loso("Tn"), len(a)))
