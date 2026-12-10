#!/usr/bin/env python3
"""Havuzdaki gida proteinleri icin UniProt dizilerini ve AlphaFold DB modellerini indirir.
Yalnizca standart kutuphane kullanir. Calistirma:  python3 protein_dizileri_indir.py
Cikti: protein_dizileri/ klasoru (adaylar.tsv, diziler.fasta, alphafold/*.pdb, hatalar.txt)
Hafif bir istir: tek cekirdek, birkac MB bellek, birkac dakika.
"""
import json, os, time, urllib.parse, urllib.request

# (havuzdaki etiket, UniProt protein adi sorgusu, organizma)
HEDEFLER = [
    ("beta-lactoglobulin", "beta-lactoglobulin", "Bos taurus"),
    ("alpha-lactalbumin", "alpha-lactalbumin", "Bos taurus"),
    ("alpha-lactalbumin camel", "alpha-lactalbumin", "Camelus dromedarius"),
    ("beta-casein", "beta-casein", "Bos taurus"),
    ("beta-casein goat", "beta-casein", "Capra hircus"),
    ("alphas1-casein", "alpha-S1-casein", "Bos taurus"),
    ("kappa-casein", "kappa-casein", "Bos taurus"),
    ("serum albumin", "albumin", "Bos taurus"),
    ("lactoferrin", "lactotransferrin", "Bos taurus"),
    ("ovalbumin", "ovalbumin", "Gallus gallus"),
    ("ovotransferrin", "ovotransferrin", "Gallus gallus"),
    ("lysozyme", "lysozyme C", "Gallus gallus"),
    ("ovomucoid", "ovomucoid", "Gallus gallus"),
    ("pea legumin", "legumin", "Pisum sativum"),
    ("pea vicilin", "vicilin", "Pisum sativum"),
    ("pea convicilin", "convicilin", "Pisum sativum"),
    ("pea albumin", "albumin", "Pisum sativum"),
    ("faba legumin", "legumin", "Vicia faba"),
    ("faba vicilin", "vicilin", "Vicia faba"),
    ("chickpea legumin", "legumin", "Cicer arietinum"),
    ("soy glycinin", "glycinin", "Glycine max"),
    ("soy beta-conglycinin", "beta-conglycinin", "Glycine max"),
    ("peanut arachin", "arachin", "Arachis hypogaea"),
    ("peanut conarachin", "conarachin", "Arachis hypogaea"),
    ("lupin conglutin (blue)", "conglutin", "Lupinus angustifolius"),
    ("lupin conglutin (white)", "conglutin", "Lupinus albus"),
    ("hemp edestin", "edestin", "Cannabis sativa"),
    ("cruciferin", "cruciferin", "Brassica napus"),
    ("napin", "napin", "Brassica napus"),
    ("sunflower 11S", "11S globulin", "Helianthus annuus"),
    ("sunflower 2S albumin", "2S albumin", "Helianthus annuus"),
    ("flax conlinin", "conlinin", "Linum usitatissimum"),
    ("sesame 11S", "11S globulin", "Sesamum indicum"),
    ("patatin", "patatin", "Solanum tuberosum"),
    ("RuBisCO large chain", "ribulose bisphosphate carboxylase large chain", "Spinacia oleracea"),
    ("RuBisCO small chain", "ribulose bisphosphate carboxylase small chain", "Spinacia oleracea"),
    ("phaseolin", "phaseolin", "Phaseolus vulgaris"),
    ("mung bean 8S", "8S globulin", "Vigna radiata"),
    ("quinoa 11S", "11S globulin", "Chenopodium quinoa"),
    ("zein", "zein", "Zea mays"),
]

OUT = "protein_dizileri"
os.makedirs(os.path.join(OUT, "alphafold"), exist_ok=True)
hatalar = []


def getir(url, deneme=3):
    for i in range(deneme):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "food-protein-pool/0.1"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            son = e
            time.sleep(2 + 2 * i)
    raise son


satirlar = ["etiket\taccession\treviewed\tprotein_adi\torganizma\tuzunluk\tgen\talphafold_dosyasi"]
fasta = []
gorulen = set()
for etiket, ad, org in HEDEFLER:
    q = f'(protein_name:"{ad}") AND (organism_name:"{org}")'
    url = ("https://rest.uniprot.org/uniprotkb/search?format=json&size=15&query="
           + urllib.parse.quote(q)
           + "&fields=accession,reviewed,protein_name,organism_name,length,gene_names,sequence")
    try:
        sonuc = json.loads(getir(url)).get("results", [])
    except Exception as e:  # noqa: BLE001
        hatalar.append(f"UniProt arama basarisiz: {etiket}: {e}")
        continue
    if not sonuc:
        hatalar.append(f"UniProt'ta kayit yok: {etiket} ({q})")
        continue
    # once elle incelenmis (Swiss-Prot) kayitlar
    sonuc.sort(key=lambda r: 0 if "Swiss-Prot" in r.get("entryType", "") else 1)
    for r in sonuc[:8]:
        acc = r["primaryAccession"]
        if acc in gorulen:
            continue
        gorulen.add(acc)
        rev = "evet" if "Swiss-Prot" in r.get("entryType", "") else "hayir"
        pd_ = r.get("proteinDescription", {})
        padi = (pd_.get("recommendedName") or (pd_.get("submissionNames") or [{}])[0]).get("fullName", {}).get("value", "")
        gen = ";".join(g.get("geneName", {}).get("value", "") for g in r.get("genes", []))
        dizi = r["sequence"]["value"]
        af = ""
        try:
            kayit = json.loads(getir(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", deneme=1))
            pdb_url = kayit[0]["pdbUrl"]
            af = os.path.basename(pdb_url)
            with open(os.path.join(OUT, "alphafold", af), "wb") as f:
                f.write(getir(pdb_url))
        except Exception as e:  # noqa: BLE001
            hatalar.append(f"AlphaFold modeli alinamadi: {acc} ({etiket}): {e}")
        satirlar.append("\t".join([etiket, acc, rev, padi, r["organism"]["scientificName"], str(len(dizi)), gen, af]))
        fasta.append(f">{acc}|{etiket}|{padi}|{r['organism']['scientificName']}\n{dizi}")
        time.sleep(0.3)
    print("tamam:", etiket)

open(os.path.join(OUT, "adaylar.tsv"), "w", encoding="utf-8").write("\n".join(satirlar) + "\n")
open(os.path.join(OUT, "diziler.fasta"), "w", encoding="utf-8").write("\n".join(fasta) + "\n")
open(os.path.join(OUT, "hatalar.txt"), "w", encoding="utf-8").write("\n".join(hatalar) + "\n")
print(f"\n{len(fasta)} dizi, {len(os.listdir(os.path.join(OUT, 'alphafold')))} AlphaFold modeli, {len(hatalar)} hata -> {OUT}/")
