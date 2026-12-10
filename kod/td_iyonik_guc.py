#!/usr/bin/env python3
"""Depo globulinlerinde denaturasyon sicakliginin iyonik guce bagli egimi ve laboratuvarlar arasi sinama.

Girdi : veri/Td_conditions_reread.csv (cozelti, pH 6,5-8, iyonik guc sayisal)
Cikti : veri/Td_iyonik_guc_egim.csv (kullanilan noktalar), ekrana ozet
Cok tepeli kayitlarda (ayni kaynak, protein, iyonik guc; tepeler arasi >= 4 C) 'dusuk' ya da 'yuksek' tepe secilir;
iki secim de raporlanir cunku hangi tepenin o proteine ait oldugu makalelerde her zaman yazili degil.
"""
import os

import numpy as np
import pandas as pd

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
t = pd.read_csv(os.path.join(KOK, "veri", "Td_conditions_reread.csv"), dtype=str).fillna("")
for c in ["Td", "ph", "I"]:
    t[c] = pd.to_numeric(t[c], errors="coerce")
PROT = ["pea legumin", "pea vicilin", "soy glycinin", "soy beta-conglycinin"]
x = t[(t.state == "solution") & t.I.notna() & t.Td.notna() & t.ph.between(6.5, 8) & t.seq_label.isin(PROT)].copy()


def secim(mod):
    r = []
    for (s, l, i), g in x.groupby(["src", "seq_label", "I"]):
        tek = "Kane" in g.first_author.iloc[0] or len(g) == 1 or g.Td.max() - g.Td.min() < 4
        td = g.Td.mean() if tek else (g.Td.min() if mod == "dusuk" else g.Td.max())
        r.append((s, g.first_author.iloc[0], l, i, td, len(g)))
    d = pd.DataFrame(r, columns=["src", "yazar", "protein", "I_mM", "Td", "satir_sayisi"])
    d["logI"] = np.log10(d.I_mM)
    return d


def uydur(d):
    p = pd.get_dummies(d.protein).astype(float)
    co = np.linalg.lstsq(np.c_[p.values, d.logI - 2], d.Td, rcond=None)[0]
    return dict(zip(p.columns, co[:-1])), co[-1]


hepsi = []
for mod in ("dusuk", "yuksek"):
    d = secim(mod)
    sabit, egim = uydur(d)
    kalan0 = (d.Td - d.groupby("protein").Td.transform("mean")).std(ddof=0)
    kalan1 = (d.Td - d.protein.map(sabit) - egim * (d.logI - 2)).std(ddof=0)
    e0, e1 = [], []
    for s in d.src.unique():
        tr, te = d[d.src != s], d[d.src == s]
        sb, eg = uydur(tr)
        for _, r in te.iterrows():
            if r.protein in sb and (tr.protein == r.protein).any():
                e1.append(abs(sb[r.protein] + eg * (r.logI - 2) - r.Td))
                e0.append(abs(tr[tr.protein == r.protein].Td.mean() - r.Td))
    print(f"[{mod} tepe] n={len(d)}, {d.src.nunique()} kaynak | ortak egim {egim:.1f} C / 10 kat iyonik guc")
    print(f"   protein ici sapma: egimsiz {kalan0:.1f} -> egimli {kalan1:.1f} C | kaynak disarida hata: egimsiz {np.mean(e0):.1f} -> egimli {np.mean(e1):.1f} C (n={len(e0)})")
    print("   100 mM'a indirgenmis:", {k: round(v, 1) for k, v in sabit.items()})
    for (s, l), g in d.groupby(["src", "protein"]):
        if g.I_mM.nunique() > 1:
            print(f"   kaynak ici egim {g.yazar.iloc[0]:9s} {l:13s} {np.polyfit(g.logI, g.Td, 1)[0]:5.1f} (n={len(g)})")
    hepsi.append(d.assign(tepe_secimi=mod))
pd.concat(hepsi).to_csv(os.path.join(KOK, "veri", "Td_iyonik_guc_egim.csv"), index=False, encoding="utf-8-sig")

# Bezelye visilini: bir laboratuvarin dogrusuyla otekinin degerlerini ongor (dusuk tepe)
d = secim("dusuk")
v = d[d.protein == "pea vicilin"]
print("\nBezelye visilini, laboratuvarlar arasi ongoru (dusuk tepe):")
for egitim in v.src.unique():
    tr = v[v.src == egitim]
    if tr.I_mM.nunique() < 2:
        continue
    b, a = np.polyfit(tr.logI, tr.Td, 1)
    for _, r in v[v.src != egitim].iterrows():
        print(f"   {tr.yazar.iloc[0]} dogrusu -> {r.yazar} I={r.I_mM:.0f} mM: ongoru {a + b * r.logI:.1f}, olculen {r.Td:.1f}, fark {a + b * r.logI - r.Td:+.1f} C")

# ---- 11S globulinler (bezelye legumini, soya glisinini, krucferin): tepe secimi ve derisim duyarliligi
t["conc"] = pd.to_numeric(t.conc, errors="coerce")
s11 = t[(t.state == "solution") & t.I.notna() & t.Td.notna() & t.ph.between(6.5, 8) & t.seq_label.isin(["pea legumin", "soy glycinin", "cruciferin"])].copy()
s11 = s11[~((s11.first_author == "Atil") & (s11.Td < 80))]  # Atil'in dusuk tepesi (78,5) 11S sayilmadi


def dogru(d, ad):
    d = d.groupby(["src", "seq_label", "I"], as_index=False).Td.mean()
    L = np.log10(d.I)
    b, a = np.polyfit(L, d.Td, 1)
    r = d.Td - (a + b * L)
    print(f"   {ad}: n={len(d)}, {d.src.nunique()} kaynak, egim {b:.1f} C/10 kat, 100 mM'da {a + 2 * b:.1f} C, kalan sapma {r.std(ddof=0):.1f} C")


print("\n11S globulinler (Zhang 2025'in 422 mM'daki iki tepesinden hangisinin 11S oldugu belirsiz; ikisi de verilir):")
zy = (s11.first_author == "Zhang") & (s11.I > 400)
for ad, d in (("Zhang 422 mM = 86,8", s11[~(zy & (s11.Td > 95))]), ("Zhang 422 mM = 98,7", s11[~(zy & (s11.Td < 95))])):
    dogru(d, "tum derisimler, " + ad)
    dogru(d[d.conc < 5], "derisim < %5,    " + ad)
