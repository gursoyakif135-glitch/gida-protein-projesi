#!/usr/bin/env python3
"""10 Aralik 2026'da cikarilan yeni degerleri (veri/yeni_cikarimlar_havuza_katilmadi.csv) v2 havuzun SONUNA ekler.

Sira: havuz_duzelt.py -> havuz_sz_bagla.py -> havuz_ek.py. Var olan satirlarin sirasi degismez (satir kimlikleri korunur).
Yeni satirlar flag icinde 'added_20261210' tasir. Tekrar calistirilirsa ayni satirlari ikinci kez eklemez.
"""
import os
import re

import pandas as pd

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V = os.path.join(KOK, "veri")
d = pd.read_csv(os.path.join(V, "protein_pool_all_v2.csv"), dtype=str).fillna("")
d = d[~d.flag.str.contains("added_20261210")].copy()
n = pd.read_csv(os.path.join(V, "yeni_cikarimlar_havuza_katilmadi.csv"), dtype=str).fillna("")

# (yazar, makaledeki ad deseni) -> standart ad, tur, ornek tipi, dizi etiketi
ES = [
    ("Barac", "isolate", "pea protein isolate", "Pisum sativum", "isolate_or_concentrate", ""),
    ("Diedericks", "vicilin", "vicilin (7S globulin)", "Vigna subterranea", "protein_family_fraction", ""),
    ("Kumita", "lysozyme", "lysozyme (human)", "Homo sapiens", "recombinant_or_variant", ""),
    ("Wang", "lysozyme", "lysozyme", "Gallus gallus", "single_protein", "lysozyme"),
    ("Wang", "ovalbumin", "ovalbumin", "Gallus gallus", "single_protein", "ovalbumin"),
    ("Yang", "concentrate", "Bambara groundnut protein concentrate", "Vigna subterranea", "isolate_or_concentrate", ""),
    ("Yang", "albumin", "albumin fraction", "Vigna subterranea", "mixed_fraction", ""),
    ("Yang", "legumin", "legumin (11S globulin)", "Vigna subterranea", "protein_family_fraction", ""),
    ("Yang", "vicilin", "vicilin (7S globulin)", "Vigna subterranea", "protein_family_fraction", ""),
]


def esle(r):
    for yazar, desen, cp, cs, et, sl in ES:
        if r.first_author == yazar and re.search(desen, r.protein, re.I):
            return pd.Series([cp, cs, et, sl])
    return pd.Series(["", "", "other", ""])


n[["canonical_protein", "canonical_species", "entity_type", "seq_label"]] = n.apply(esle, axis=1)
assert (n.canonical_protein != "").all(), n[n.canonical_protein == ""][["first_author", "protein"]]
n["origin"] = "text_table"
saf = pd.to_numeric(n.purity_pct.str.extract(r"(\d+\.?\d*)")[0], errors="coerce")
bay = pd.Series("added_20261210", index=n.index)
bay[n.entity_type.isin(["isolate_or_concentrate", "mixed_fraction"])] += ";mixture"
bay[saf < 85] += ";purity_below_85"
bay[saf.isna()] += ";purity_unknown"
bay[n.entity_type.eq("recombinant_or_variant")] += ";recombinant"
bay[n.value.eq("")] += ";no_value"
kuru_degil = n.property.eq("denaturation_temp_C") & n.method.str.contains(r"\bCD\b|ANS", case=False)
bay[kuru_degil] += ";td_not_dsc"
n["flag"] = bay
for c in d.columns:
    if c not in n.columns:
        n[c] = ""
out = pd.concat([d, n[d.columns]], ignore_index=True)
out.to_csv(os.path.join(V, "protein_pool_all_v2.csv"), index=False, encoding="utf-8")
gecerli = out[~out.flag.str.contains("duplicate|no_value")]
src = gecerli.doi.where(gecerli.doi != "", gecerli.paper_id).str.lower()
print("eklenen:", len(n), "| toplam satir:", len(out), "| gecerli deger:", len(gecerli), "| kaynak:", src.nunique())
print(n.groupby(["first_author", "property"]).size().to_string())
