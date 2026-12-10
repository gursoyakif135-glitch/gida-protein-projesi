#!/usr/bin/env python3
"""Tam okumadan (ham_cikarimlar/tdfull_*.csv) kaynak ici tuz serileri: Td'nin log10(iyonik guc) egimi.

Iyonik guc: makalede yazili I varsa o (M -> mM); yoksa tek degerlikli eklenen tuzun (NaCl, KCl) derisimi.
Tampon katkisi eklenmez (yazili degilse tahmin yok). Tuzsuz (0) noktalar logaritmaya girmez, ayri raporlanir.
Cikti: veri/Td_tam_okuma.csv (birlesik), veri/Td_tuz_serileri_tam.csv (seri basina egim)
"""
import glob
import os
import re

import numpy as np
import pandas as pd

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
fs = sorted(glob.glob(os.path.join(KOK, "ham_cikarimlar", "tdfull_*.csv")))
t = pd.concat([pd.read_csv(f, dtype=str).assign(batch=os.path.basename(f)) for f in fs], ignore_index=True).fillna("")


def sayi(v):
    s = re.findall(r"-?\d+\.?\d*", str(v).replace(",", "."))
    return float(s[0]) if s else np.nan


t["Td"] = t.Td_value.map(sayi)
t["ph"] = t.pH.map(sayi)
t["conc"] = t.protein_conc_pct_wv.map(sayi)
t["rate"] = t.heating_rate_C_per_min.map(sayi)


def iyonik(r):
    s = str(r.ionic_strength_stated)
    m = re.search(r"(\d+\.?\d*)\s*(mM|M)?", s)
    if s.strip() and m:
        v = float(m.group(1))
        return v if (m.group(2) == "mM" or v > 5) else v * 1000
    tuz = sayi(r.added_salt_mM)
    if tuz == tuz and re.search(r"NaCl|KCl|sodium chloride|potassium chloride", str(r.added_salt_type), re.I):
        return tuz
    if tuz == 0 or str(r.added_salt_type).strip().lower() in ("none", "no salt"):
        return 0.0
    return np.nan


t["I_mM"] = t.apply(iyonik, axis=1)
t["tuz_turu"] = t.added_salt_type.str.extract(r"(KCl|CaCl2)", flags=re.I)[0].fillna("")  # NaCl ve tuzsuz ayni seride
t.to_csv(os.path.join(KOK, "veri", "Td_tam_okuma.csv"), index=False, encoding="utf-8-sig")
print(len(t), "satir,", t.src.nunique(), "kaynak; Td sayisal", int(t.Td.notna().sum()), "| iyonik guc sayisal", int(t.I_mM.notna().sum()))
print(t.groupby(["first_author", "protein"]).size().to_string())

d = t[t.Td.notna() & t.I_mM.notna() & t.method.str.contains("DSC", case=False) & ~t.Td_kind.str.contains("onset", case=False)].copy()
d["tepe"] = d.peak_assignment.str.strip().str.lower()
out = []
anahtar = ["src", "first_author", "protein", "ph", "conc", "rate", "tuz_turu", "tepe"]
for k, g in d.groupby(anahtar, dropna=False):
    m = g.groupby("I_mM").Td.mean().sort_index()
    if len(m) < 2:
        continue
    pos = m[m.index > 0]
    egim = np.polyfit(np.log10(pos.index), pos.values, 1)[0] if len(pos) >= 2 else np.nan
    out.append(dict(zip(anahtar, k)) | dict(duzeyler=";".join(f"{i:g}" for i in m.index), Td=";".join(f"{v:.1f}" for v in m.values),
                                           n_duzey=len(m), fark=round(m.iloc[-1] - m.iloc[0], 1), egim_C_10kat=round(egim, 1) if egim == egim else None))
o = pd.DataFrame(out)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 38); pd.set_option("display.max_rows", 200)
if len(o):
    o = o.sort_values(["protein", "first_author", "ph"])
    print("\nKAYNAK ICI TUZ SERILERI")
    print(o.drop(columns="src").to_string(index=False))
    o.to_csv(os.path.join(KOK, "veri", "Td_tuz_serileri_tam.csv"), index=False, encoding="utf-8-sig")
    print("\nserili:", len(o), "| egim ortanca:", o.egim_C_10kat.median(), "| artan:", int((o.fark > 0).sum()), "azalan:", int((o.fark < 0).sum()))

# --- Kaynaklar arasi sinama: bir kaynagin dogrusu baska kaynaklarin degerlerini ongoruyor mu? ---
L = np.log10
ok = t[(t.first_author == "O'Kane") & t.protein.str.contains("native") & t.method.str.contains("DSC")].groupby("I_mM").Td.mean()
a = np.polyfit(L(ok.index), ok.values, 1)
lk = t[(t.first_author == "Lakemond") & (t.ph == 7.6) & (t.conc == 0.3) & t["where"].str.contains("Ch3 Table 1 (DSC endo", regex=False)].groupby("I_mM").Td.mean()
b = np.polyfit(L(lk.index), lk.values, 1)
# (aile, dogrunun kaynagi, sinanan deger, I mM, gozlenen Td, not) - degerler havuzdan ve tam okumadan; pH 7-7,6
SINA = [
    ("7S", "Zhang 2025 bezelye visilin (dusuk tepe)", 22, 68.7, "tepe atamasi dogrulanmadi"),
    ("7S", "Zhang 2025 bezelye visilin (dusuk tepe)", 422, 82.1, "tepe atamasi dogrulanmadi"),
    ("7S", "Atil 2025 bezelye visilin (ilk tepe)", 22, 70.3, "atama makalede yazili"),
    ("7S", "Kimura 2008 bakla 7S", 80, 76.5, "Johansson 2023 aktarimi, ikincil"),
    ("7S", "Kimura 2008 bakla 7S", 500, 83.8, "Johansson 2023 aktarimi, ikincil"),
    ("11S", "O'Kane 2004 bezelye legumin, 1 C/dk", 200, 88.0, "ayni kurum (Wageningen)"),
    ("11S", "O'Kane 2004 soya glisinin, 1 C/dk", 200, 87.0, "ayni kurum (Wageningen)"),
    ("11S", "Kimura 2008 bakla 11S", 80, 85.0, "Johansson 2023 aktarimi, ikincil"),
    ("11S", "Kimura 2008 bakla 11S", 500, 95.4, "Johansson 2023 aktarimi, ikincil"),
    ("11S", "Prak 2006 soya glisinin (bes altbirim), %0,05", 500, 92.9, "bagimsiz kurum (Kyoto); havuzda ozetten okunmus, 35 mM fosfat + 0,4 M NaCl"),
    ("11S", "Zheng 1993 bakla 11S", 400, 98.0, "aktarim; 'around 98', 0,4 M NaCl"),
    ("11S", "Zhang 2025 bezelye legumin (yuksek tepe)", 422, 98.7, "tepe atamasi dogrulanmadi"),
    ("11S", "Zhang 2025 bezelye legumin (dusuk tepe)", 422, 86.8, "tepe atamasi dogrulanmadi"),
]
s = pd.DataFrame(SINA, columns=["aile", "sinanan", "I_mM", "gozlenen", "aciklama"])
s["dogru"] = np.where(s.aile == "7S", "O'Kane 2004 bezelye visilin (3 nokta)", "Lakemond 2001 soya glisinin %0,3 (3 nokta)")
s["ongoru"] = [round(float(np.polyval(a if f == "7S" else b, L(i))), 1) for f, i in zip(s.aile, s.I_mM)]
s["fark"] = (s.gozlenen - s.ongoru).round(1)
print("\n7S dogrusu: egim %.1f C/10 kat, 100 mM'da %.1f | 11S dogrusu: egim %.1f, 100 mM'da %.1f" % (a[0], np.polyval(a, 2), b[0], np.polyval(b, 2)))
print(s.to_string(index=False))
s.to_csv(os.path.join(KOK, "veri", "Td_iyonik_guc_kaynaklar_arasi.csv"), index=False, encoding="utf-8-sig")
