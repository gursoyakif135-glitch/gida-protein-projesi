#!/usr/bin/env python3
"""2. adim: adaylar.tsv'deki her UniProt kaydi icin olgun zincir sinirlarini ve
islenme bilgilerini indirir (sinyal peptidi, propeptit, zincir, fosforilasyon,
disulfit, alt birim yapisi). Ayrica ilk turda bulunamayan proteinleri baska adlarla arar.

Calistirma (protein_dizileri klasorunun yaninda):  python3 protein_ozellikleri_indir.py
Cikti: protein_dizileri/ozellikler.tsv, ek_adaylar.tsv, ek_diziler.fasta, hatalar2.txt
Hafif: tek cekirdek, birkac MB bellek, birkac dakika. Yalnizca standart kutuphane.
"""
import json, os, time, urllib.parse, urllib.request

OUT = "protein_dizileri"
TURLER = {"Signal": "signal", "Propeptide": "propeptide", "Chain": "chain", "Peptide": "peptide",
          "Transit peptide": "transit", "Initiator methionine": "init_met",
          "Modified residue": "modres", "Disulfide bond": "disulfide", "Glycosylation": "glyco"}
EK_ARAMALAR = [
    ("hemp edestin", '(protein_name:edestin) AND (organism_id:3483)'),
    ("hemp edestin", '(protein_name:"11S globulin" OR protein_name:legumin OR protein_name:cupin) AND (organism_id:3483)'),
    ("quinoa 11S", '(protein_name:"11S" OR protein_name:legumin OR protein_name:chenopodin) AND (organism_name:"Chenopodium quinoa")'),
    ("amaranth 11S", '(protein_name:"11S globulin" OR protein_name:amarantin) AND (organism_name:"Amaranthus hypochondriacus")'),
    ("lentil vicilin/legumin", '(protein_name:vicilin OR protein_name:legumin OR protein_name:allergen) AND (organism_name:"Lens culinaris")'),
    ("cowpea vicilin", '(protein_name:vicilin OR protein_name:vignin) AND (organism_name:"Vigna unguiculata")'),
    ("oat 12S globulin", '(protein_name:"12S seed storage globulin") AND (organism_name:"Avena sativa")'),
    ("pumpkin cucurbitin", '(protein_name:"11S globulin" OR protein_name:cucurbitin) AND (organism_name:"Cucurbita maxima")'),
    ("phosvitin/vitellogenin", '(protein_name:vitellogenin) AND (organism_name:"Gallus gallus") AND (reviewed:true)'),
    ("ovomucin", '(protein_name:mucin) AND (organism_name:"Gallus gallus") AND (reviewed:true)'),
    ("beta-lactoglobulin goat/sheep", '(protein_name:"beta-lactoglobulin") AND (organism_name:"Capra hircus" OR organism_name:"Ovis aries") AND (reviewed:true)'),
    ("myosin heavy chain chicken", '(protein_name:"myosin heavy chain") AND (organism_name:"Gallus gallus") AND (reviewed:true)'),
]
hatalar = []


def getir(url, deneme=3):
    son = None
    for i in range(deneme):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "food-protein-pool/0.2"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            son = e
            time.sleep(2 + 2 * i)
    raise son


def konum(f):
    loc = f.get("location", {})
    return f"{loc.get('start', {}).get('value', '?')}-{loc.get('end', {}).get('value', '?')}"


def ozellik_satiri(acc, etiket):
    e = json.loads(getir(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
    alan = {v: [] for v in TURLER.values()}
    for f in e.get("features", []):
        t = TURLER.get(f.get("type"))
        if t:
            ek = f.get("description", "")
            alan[t].append(konum(f) + (f"({ek})" if ek and t in ("chain", "peptide", "modres", "propeptide") else ""))
    altbirim = " | ".join(t.get("value", "") for c in e.get("comments", []) if c.get("commentType") == "SUBUNIT"
                          for t in c.get("texts", []))
    ptm = " | ".join(t.get("value", "") for c in e.get("comments", []) if c.get("commentType") == "PTM"
                     for t in c.get("texts", []))
    pdb = ";".join(x.get("id", "") for x in e.get("uniProtKBCrossReferences", []) if x.get("database") == "PDB")
    varyant = sum(1 for f in e.get("features", []) if f.get("type") == "Natural variant")
    return [etiket, acc, e.get("entryType", ""), str(e.get("sequence", {}).get("length", "")),
            str(e.get("sequence", {}).get("molWeight", ""))] + [";".join(alan[k]) for k in TURLER.values()] + \
           [str(varyant), pdb, altbirim.replace("\t", " "), ptm.replace("\t", " ")]


baslik = ["etiket", "accession", "kayit_turu", "uzunluk", "mol_agirlik"] + list(TURLER.values()) + \
         ["dogal_varyant_sayisi", "pdb", "alt_birim", "ptm"]
satirlar = ["\t".join(baslik)]
with open(os.path.join(OUT, "adaylar.tsv"), encoding="utf-8") as f:
    adaylar = [l.rstrip("\n").split("\t") for l in f][1:]
for i, a in enumerate(adaylar, 1):
    try:
        satirlar.append("\t".join(ozellik_satiri(a[1], a[0])))
    except Exception as e:  # noqa: BLE001
        hatalar.append(f"ozellik alinamadi: {a[1]} ({a[0]}): {e}")
    if i % 25 == 0:
        print(f"{i}/{len(adaylar)} kayit")
    time.sleep(0.25)

ek = ["etiket\taccession\treviewed\tprotein_adi\torganizma\tuzunluk"]
fasta = []
gorulen = {a[1] for a in adaylar}
for etiket, q in EK_ARAMALAR:
    url = ("https://rest.uniprot.org/uniprotkb/search?format=json&size=10&query=" + urllib.parse.quote(q)
           + "&fields=accession,reviewed,protein_name,organism_name,length,sequence")
    try:
        sonuc = json.loads(getir(url)).get("results", [])
    except Exception as e:  # noqa: BLE001
        hatalar.append(f"ek arama basarisiz: {etiket}: {e}")
        continue
    if not sonuc:
        hatalar.append(f"ek aramada kayit yok: {etiket} ({q})")
    for r in sonuc:
        acc = r["primaryAccession"]
        if acc in gorulen:
            continue
        gorulen.add(acc)
        pd_ = r.get("proteinDescription", {})
        padi = (pd_.get("recommendedName") or (pd_.get("submissionNames") or [{}])[0]).get("fullName", {}).get("value", "")
        rev = "evet" if "Swiss-Prot" in r.get("entryType", "") else "hayir"
        dizi = r["sequence"]["value"]
        ek.append("\t".join([etiket, acc, rev, padi, r["organism"]["scientificName"], str(len(dizi))]))
        fasta.append(f">{acc}|{etiket}|{padi}|{r['organism']['scientificName']}\n{dizi}")
        try:
            satirlar.append("\t".join(ozellik_satiri(acc, etiket)))
        except Exception as e:  # noqa: BLE001
            hatalar.append(f"ozellik alinamadi: {acc} ({etiket}): {e}")
        time.sleep(0.25)
    print("ek arama tamam:", etiket)

for ad, icerik in [("ozellikler.tsv", satirlar), ("ek_adaylar.tsv", ek), ("ek_diziler.fasta", fasta), ("hatalar2.txt", hatalar)]:
    with open(os.path.join(OUT, ad), "w", encoding="utf-8") as f:
        f.write("\n".join(icerik) + "\n")
print(f"\n{len(satirlar) - 1} kayit icin ozellik, {len(fasta)} ek dizi, {len(hatalar)} hata -> {OUT}/")
print("Bana gereken dort dosya (toplam < 1 MB): ozellikler.tsv, ek_adaylar.tsv, ek_diziler.fasta, hatalar2.txt")
