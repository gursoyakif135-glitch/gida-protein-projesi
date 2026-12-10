#!/usr/bin/env python3
"""Ana havuza kosul duzeltmelerini ve tekrar temizligini isler (devir notu, is 2).

Girdi : veri/protein_pool_all.csv, veri/Td_conditions_reread.csv
Cikti : veri/protein_pool_all_v2.csv        (ayni satir sayisi; hicbir satir silinmez, yalniz isaretlenir)
        veri/havuz_duzeltme_gunlugu.csv     (her degisiklik: satir, alan, eski, yeni, gerekce)
Calistirma:  python kod/havuz_duzelt.py [--kuru]     (--kuru: dosya yazmaz, yalniz rapor)
Asil tabloya dokunmaz.
"""
import os
import re
import sys

import pandas as pd

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VERI = os.path.join(KOK, "veri")
KURU = "--kuru" in sys.argv

d = pd.read_csv(os.path.join(VERI, "protein_pool_all.csv"), dtype=str).fillna("")
t = pd.read_csv(os.path.join(VERI, "Td_conditions_reread.csv"), dtype=str).fillna("")
d["src"] = d.doi.where(d.doi != "", d.paper_id).str.lower()
t["src"] = t.src.str.lower()
gunluk = []


def norm_deger(v):
    """'64.5 ± 0.2' -> '64.50'; '72; 84' -> '72.00;84.00'; '~90' -> '90.00'; sayi yoksa metnin kendisi."""
    v = re.split(r"±|\+/-", str(v))[0]
    if re.search(r"\d\s*-\s*\d", v):  # aralik (4.8-5.0): oldugu gibi
        return re.sub(r"\s+", "", v)
    s = re.findall(r"\d+\.?\d*", v)
    return ";".join("%.2f" % float(x) for x in s) if s else v.strip()


def sayi(v):
    s = re.findall(r"-?\d+\.?\d*", str(v))
    return float(s[0]) if s else None


def bayrak_ekle(i, b, gerekce):
    eski = d.at[i, "flag"]
    if b in eski.split(";"):
        return
    d.at[i, "flag"] = (eski + ";" + b).strip(";")
    gunluk.append((i, d.at[i, "src"], d.at[i, "protein"], d.at[i, "property"], d.at[i, "value"], "flag", eski, d.at[i, "flag"], gerekce))


def alan_yaz(i, alan, yeni, gerekce):
    eski = d.at[i, alan]
    if eski == yeni:
        return
    d.at[i, alan] = yeni
    gunluk.append((i, d.at[i, "src"], d.at[i, "protein"], d.at[i, "property"], d.at[i, "value"], alan, eski, yeni, gerekce))


d["nv"] = d.value.map(norm_deger)
t["nv"] = t.Td_value.map(norm_deger)

# ---------------------------------------------------------------- A. Td kosullarini bagla
TD_ALAN = {
    "state": "td_state", "solvent": "td_solvent", "buffer_type": "td_buffer_type", "buffer_mM": "td_buffer_mM",
    "added_salt_type": "td_added_salt_type", "added_salt_mM": "td_added_salt_mM", "ph": "td_pH",
    "conc": "td_conc_pct", "rate": "td_heating_rate_C_min", "I": "td_ionic_strength_mM", "I_class": "td_I_class",
    "Td_definition": "td_definition", "instrument": "td_instrument", "method_ok": "td_method_ok",
    "confidence": "td_reread_confidence", "notes": "td_reread_notes",
}
for yeni in list(TD_ALAN.values()) + ["td_reread"]:
    d[yeni] = ""
td_m = d.property.eq("denaturation_temp_C")
kullanilan = set()
for i in d.index[td_m]:
    aday = t[(t.src == d.at[i, "src"]) & (t.nv == d.at[i, "nv"])]
    if len(aday) > 1:  # ayni kaynakta ayni sayi: protein adiyla ayir
        ad = aday[aday.protein.str.lower() == d.at[i, "protein"].lower()]
        aday = ad if len(ad) else aday
        serbest = aday[~aday.index.isin(kullanilan)]
        aday = serbest if len(serbest) else aday
    if len(aday) == 0:
        d.at[i, "td_reread"] = "no"
        continue
    r = aday.iloc[0]
    kullanilan.add(aday.index[0])
    d.at[i, "td_reread"] = "yes"
    for eski, yeni in TD_ALAN.items():
        d.at[i, yeni] = r[eski]

# ---------------------------------------------------------------- B. Td'den gelen isaretler
for i in d.index[td_m & d.td_reread.eq("yes")]:
    if d.at[i, "td_state"] in ("dry powder", "paste"):
        bayrak_ekle(i, "td_dry_state", "Yontem bolumu: ornek " + d.at[i, "td_state"] + " halinde olculmus (cozelti degil)")
    if "not DSC" in d.at[i, "td_instrument"]:  # method_ok=False daha genis (td_method_ok sutununda duruyor)
        bayrak_ekle(i, "td_not_dsc", "Kalorimetri degil: " + d.at[i, "td_instrument"])
for i in d.index[td_m & d.td_reread.eq("no")]:
    bayrak_ekle(i, "td_condition_not_reread", "Kosul yontem bolumunden yeniden okunmadi")

# ---------------------------------------------------------------- C. Devir notundaki tek tek duzeltmeler
# Kornet 2021 tezi: DSC ornekleri saf suda; satir '20 mM fosfat' diyor.
for i in d.index[td_m & d.src.eq("10.18174/552551") & d.salt_type.str.contains("phosphate", case=False)]:
    alan_yaz(i, "salt_type", "", "Kornet tezi Ch5 Tablo 5.2: DSC ornekleri deiyonize suda (yeniden okuma); 20 mM fosfat yanlis")
    alan_yaz(i, "salt_mM", "", "Kornet tezi Ch5 Tablo 5.2: DSC ornekleri deiyonize suda (yeniden okuma); 20 mM fosfat yanlis")
# Renkema 2001: 'beta-konglisinin' fraksiyonu ~%60 saf (pH 7.6 ve 3.8, 0.2 M NaCl satirlari; pH 3 satiri saf protein).
m = d.src.eq("10.18174/121265") & d.protein.eq("beta-conglycinin") & d.pH.isin(["7.6", "3.8"])
for i in d.index[m]:
    alan_yaz(i, "purity_pct", "~60", "Renkema tezi: beta-konglisinince zengin fraksiyon (~%60 beta-konglisinin, %15-20 glisinin)")
    if "purity_unknown" in d.at[i, "flag"]:
        alan_yaz(i, "flag", ";".join(x for x in d.at[i, "flag"].split(";") if x != "purity_unknown"), "saflik artik yazili")
    bayrak_ekle(i, "purity_below_85", "Renkema tezi: fraksiyon ~%60 saf")
# Lakemond 2001: Ch.5'teki iki deger onceki calismadan (%0,3 w/v) alinti; satirdaki %1 derisim o olcume ait degil.
m = td_m & d.src.eq("10.18174/194046") & d.protein_conc_pct.eq("1")
for i in d.index[m]:
    bayrak_ekle(i, "conc_cited_from_other_measurement", "Lakemond Ch.5: deger onceki calismadan alinti (%0,3 w/v'de olculmus); %1 bu olcumun derisimi degil")

# ---------------------------------------------------------------- D. Gruplar arasi tekrarlar (ayni makale iki alt ajanca okunmus)
def uyumlu(a, b):
    """Iki alan celismiyor mu: biri bos ya da sayica esit."""
    if a == "" or b == "":
        return True
    x, y = sayi(a), sayi(b)
    return (x is not None and y is not None and abs(x - y) < 1e-9) or a == b


def doluluk(i):
    return sum(d.at[i, c] != "" for c in ("pH", "salt_type", "salt_mM", "protein_conc_pct", "temp_C", "purity_pct", "purification")) + len(d.at[i, "method"]) / 1000.0


aktif = d.index[d.origin.eq("text_table") & ~d.flag.str.contains("duplicate|no_value") & d.value.ne("")]
tekrar_ciftleri = []
for _, g in d.loc[aktif].groupby(["src", "property", "nv"]):
    if g.group.nunique() < 2:
        continue
    ids = sorted(g.index, key=lambda i: -doluluk(i))
    tutulan = []
    for i in ids:
        es = None
        for j in tutulan:
            ayni_protein = d.at[i, "protein"].lower() == d.at[j, "protein"].lower() or (
                d.at[i, "canonical_protein"] != "" and d.at[i, "canonical_protein"] == d.at[j, "canonical_protein"]
                and d.at[i, "canonical_species"] == d.at[j, "canonical_species"])
            if (d.at[i, "group"] != d.at[j, "group"] and ayni_protein
                    and all(uyumlu(d.at[i, c], d.at[j, c]) for c in ("pH", "salt_mM", "protein_conc_pct"))):
                es = j
                break
        if es is None:
            tutulan.append(i)
        else:
            tekrar_ciftleri.append((i, es))
for i, j in tekrar_ciftleri:
    bayrak_ekle(i, "duplicate", f"Ayni makale iki grupta okunmus; daha dolu satir tutuldu: satir {j} (grup {d.at[j, 'group']})")
    # tutulan satirda bos, atilanda dolu kosul varsa aktar
    for c in ("pH", "salt_type", "salt_mM", "protein_conc_pct", "temp_C"):
        if d.at[j, c] == "" and d.at[i, c] != "":
            alan_yaz(j, c, d.at[i, c], f"Tekrar satir {i}'den aktarildi")

# ---------------------------------------------------------------- rapor ve yazma
g = pd.DataFrame(gunluk, columns=["satir", "src", "protein", "property", "value", "alan", "eski", "yeni", "gerekce"])
print("Td satiri:", int(td_m.sum()), "| kosulu baglanan:", int((d.td_reread == "yes").sum()), "| baglanmayan:", int((d.td_reread == "no").sum()))
print("Yeniden okunan tablodan eslesmeyen satir:", len(t) - len(kullanilan))
print("Degisiklik sayisi:", len(g))
print(g.groupby(["alan"]).size().to_string())
yeni_b = g[g.alan == "flag"].apply(lambda r: ";".join(sorted(set(r.yeni.split(";")) - set(r.eski.split(";")))), axis=1)
print(yeni_b.value_counts().to_string())
gecerli = d[~d.flag.str.contains("duplicate|no_value")]
print("Gecerli deger (tekrar ve degersiz haric):", len(gecerli), "| kaynak:", gecerli.src.nunique())
if not KURU:
    d.drop(columns=["src", "nv"]).to_csv(os.path.join(VERI, "protein_pool_all_v2.csv"), index=False, encoding="utf-8")
    g.to_csv(os.path.join(VERI, "havuz_duzeltme_gunlugu.csv"), index=False, encoding="utf-8-sig")
    print("YAZILDI: veri/protein_pool_all_v2.csv, veri/havuz_duzeltme_gunlugu.csv")
else:
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90); pd.set_option("display.max_rows", 500)
    print(g[g.gerekce.str.startswith("Ayni makale")][["satir", "src", "protein", "property", "value", "gerekce"]].to_string())
    print(t[~t.index.isin(kullanilan)][["src", "protein", "Td_value"]].to_string())
