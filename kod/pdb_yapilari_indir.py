#!/usr/bin/env python3
"""3. adim: gida proteinlerinin deneysel kristal yapilarini (biyolojik kompleks hali)
Protein Data Bank'ten indirir. Yalnizca standart kutuphane; tek cekirdek, birkac dakika.
Calistirma:  python3 pdb_yapilari_indir.py
Cikti: pdb_yapilari/ klasoru (<KOD>.pdb1 dosyalari, ozet.tsv, hatalar.txt) -> zip'leyip gonder (~15-25 MB).
"""
import gzip, json, os, time, urllib.request

KODLAR = """3KSC 1FXZ 1F6R 1F6S 1HFZ 2G4N 1IPJ 1IPK 1UIJ 9IS2 1UIK 1P8B 3S18 132L 193L 194L 1A2Y 7U1J 1PHS
1B0O 1B8E 1BEB 1BSO 3KGL 1JTI 1OVA 1P1Z 1P4L 1AIV 1D9K 1IEJ 1IQ7 3C3V 1UCX 1UD1 1OD5 2PHL 1PNB 1S6D
3V03 4F5S 4JK4 1BLF 1LFC 1NKX 1SDX 1AA1 1AUS 1IR1 1RBO 1RCO 1RCX 1RXO 1OXM 4PK9 3EHK 2E9Q 2EVX""".split()
OUT = "pdb_yapilari"
os.makedirs(OUT, exist_ok=True)
hatalar, ozet = [], ["kod\tbaslik\tyontem\tcozunurluk\tkompleks_zincir_sayisi\tatom_sayisi\tdosya"]


def getir(url, deneme=3):
    son = None
    for i in range(deneme):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "food-protein-pool/0.3"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            son = e
            time.sleep(2 + 2 * i)
    raise son


for kod in KODLAR:
    dosya = ""
    try:
        try:
            metin = gzip.decompress(getir(f"https://files.rcsb.org/download/{kod}.pdb1.gz")).decode("latin-1")
            dosya = f"{kod}.pdb1"
        except Exception:  # buyuk yapilar ya da NMR: asimetrik birim / cif
            try:
                metin = getir(f"https://files.rcsb.org/download/{kod}.pdb", deneme=1).decode("latin-1")
                dosya = f"{kod}.pdb"
            except Exception:
                metin = getir(f"https://files.rcsb.org/download/{kod}-assembly1.cif", deneme=1).decode("latin-1")
                dosya = f"{kod}-assembly1.cif"
        with open(os.path.join(OUT, dosya), "w", encoding="latin-1") as f:
            f.write(metin)
        atom = sum(1 for l in metin.split("\n") if l.startswith("ATOM"))
        baslik = yontem = coz = zincir = ""
        try:
            e = json.loads(getir(f"https://data.rcsb.org/rest/v1/core/entry/{kod}", deneme=1))
            baslik = e.get("struct", {}).get("title", "")
            yontem = ";".join(x.get("method", "") for x in e.get("exptl", []))
            coz = str((e.get("rcsb_entry_info", {}).get("resolution_combined") or [""])[0])
            a = json.loads(getir(f"https://data.rcsb.org/rest/v1/core/assembly/{kod}/1", deneme=1))
            zincir = str(a.get("rcsb_assembly_info", {}).get("polymer_entity_instance_count", ""))
        except Exception as e2:  # noqa: BLE001
            hatalar.append(f"ozet bilgisi alinamadi: {kod}: {e2}")
        ozet.append("\t".join([kod, baslik.replace("\t", " "), yontem, coz, zincir, str(atom), dosya]))
        print("tamam:", kod, dosya, atom, "atom")
    except Exception as e:  # noqa: BLE001
        hatalar.append(f"indirilemedi: {kod}: {e}")
        print("HATA:", kod, e)
    time.sleep(0.4)

open(os.path.join(OUT, "ozet.tsv"), "w", encoding="utf-8").write("\n".join(ozet) + "\n")
open(os.path.join(OUT, "hatalar.txt"), "w", encoding="utf-8").write("\n".join(hatalar) + "\n")
print(f"\n{len(ozet) - 1} yapi indirildi, {len(hatalar)} hata -> {OUT}/")
