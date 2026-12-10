#!/usr/bin/env python3
"""Cozunurluk ve zeta kosullarinin yeniden okumasini (veri/SZ_conditions_reread.csv) v2 havuza baglar (is 3).

Once kod/havuz_duzelt.py calismis olmali (v2'yi bastan uretir); bu betik v2'nin ustune sz_ sutunlarini ve
isaretleri ekler, gunluge satir ekler. Satir kimligi = protein_pool_all.csv satir sirasi (0'dan).
Calistirma: python kod/havuz_duzelt.py && python kod/havuz_sz_bagla.py
"""
import os

import pandas as pd

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V = os.path.join(KOK, "veri")
d = pd.read_csv(os.path.join(V, "protein_pool_all_v2.csv"), dtype=str).fillna("")
t = pd.read_csv(os.path.join(V, "SZ_conditions_reread.csv"), dtype=str).fillna("")
g = pd.read_csv(os.path.join(V, "havuz_duzeltme_gunlugu.csv"), dtype=str).fillna("")
t["satir"] = t.satir.astype(int)
d["src"] = d.doi.where(d.doi != "", d.paper_id).str.lower()
yeni = []

ALAN = ["solvent", "buffer_type", "buffer_mM", "added_salt_type", "added_salt_mM", "other_additives", "pH_stated", "pH_how",
        "protein_conc_pct_wv", "conc_basis", "temperature_C", "solubilisation_time_min", "separation", "protein_assay",
        "solubility_reference", "zeta_instrument", "zeta_dilution_medium", "ionic_strength_mM_estimate", "ionic_strength_basis",
        "sample_pretreatment", "confidence", "notes"]
for a in ALAN:
    d["sz_" + a] = ""
d["sz_reread"] = ""
sz = d.property.isin(["solubility_pct", "zeta_potential_mV"]) & ~d.flag.str.contains("duplicate|no_value")
d.loc[sz, "sz_reread"] = "no"
for _, r in t.iterrows():
    i = r.satir
    assert d.at[i, "property"] == r.property and d.at[i, "value"].strip() == r.value.strip(), i
    d.at[i, "sz_reread"] = "yes"
    for a in ALAN:
        d.at[i, "sz_" + a] = r[a]


def bayrak(i, b, gerekce):
    eski = d.at[i, "flag"]
    if b in eski.split(";"):
        return
    d.at[i, "flag"] = (eski + ";" + b).strip(";")
    yeni.append((i, d.at[i, "src"], d.at[i, "protein"], d.at[i, "property"], d.at[i, "value"], "flag", eski, d.at[i, "flag"], gerekce))


okunan = d.sz_reread.eq("yes")
# Chen 2019 (pufferfish kolajeni): 'relative solubility' (referans ornege gore), mutlak % degil
for i in d.index[okunan & d.src.eq("10.3390/md17010025") & d.property.eq("solubility_pct")]:
    bayrak(i, "relative_solubility", "Chen 2019 Bolum 3.7: deger referans kosula (NaCl'siz ya da pH 3) gore bagil cozunurluk")
for i in (1750, 1751, 1758):
    bayrak(i, "digitised_contradicts_text", "Chen 2019: grafikten okunan deger %100'un ustunde; metin/tanim %100'u asmaz (yeniden okuma)")
# Zhang 2024 (soya 7S/11S): dagilabilirlik indeksi, pH ayarsiz saf su; satirdaki pH 7 kurutma oncesi stok pH'si
for i in (1804, 1805, 1806):
    bayrak(i, "ph_not_of_measurement", "Zhang 2024: olcum pH ayarsiz saf suda (%4 w/v); pH 7,0 kurutma oncesi stogun pH'si")
# Ellouze 2019: zeta, cozeltideki proteinin degil emulsiyon damlasinin
for i in d.index[okunan & d.src.str.contains("s0023643819308928") & d.property.eq("zeta_potential_mV")]:
    bayrak(i, "zeta_of_emulsion_droplet", "Ellouze 2019: zeta yag-su emulsiyon damlalarinda olculmus")
# Li 2026: pH 3 ve pH 7 ayni deger (41.28), kopya hatasi olabilir
for i in (1719, 1720):
    if d.at[i, "value"].strip() == "41.28":
        bayrak(i, "agent_doubt", "Li 2026 Sek. 5a: iki farkli pH'de ayni deger (41,28); grafikten dogrulanmadi")
# Yeniden okunamayanlar
for i in d.index[sz & d.sz_reread.eq("no")]:
    bayrak(i, "sz_condition_not_reread", "Kosul yontem bolumunden yeniden okunmadi (PDF yok ya da henuz sirada)")

y = pd.DataFrame(yeni, columns=["satir", "src", "protein", "property", "value", "alan", "eski", "yeni", "gerekce"])
print("baglanan:", int(okunan.sum()), "| okunmayan:", int((d.sz_reread == "no").sum()), "| yeni isaret:", len(y))
print(y.gerekce.str[:40].value_counts().to_string())
d.drop(columns="src").to_csv(os.path.join(V, "protein_pool_all_v2.csv"), index=False, encoding="utf-8")
pd.concat([g, y.astype(str)], ignore_index=True).to_csv(os.path.join(V, "havuz_duzeltme_gunlugu.csv"), index=False, encoding="utf-8-sig")
print("YAZILDI")
