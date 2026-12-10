#!/usr/bin/env python3
"""Kristal yapilardan (biyolojik kompleks) ara yuzey, yuzey ve disulfit ozellikleri (devir notu, is 1).

Girdi : pdb_yapilari/*.pdb1 | *.pdb   (pdb_yapilari_indir.py ciktisi)
Cikti : veri/kristal_kompleks_ozellikleri.csv
Yontem: Shrake-Rupley (96 nokta, sonda 1,4 A), yalniz ATOM kayitlari, hidrojensiz, ilk alternatif konum.
        .pdb1 dosyasinda her MODEL ayri simetri kopyasidir: zincir = (model, zincir kimligi).
        Gomulu ara yuzey = (tek tek zincirlerin yuzeyi toplami - kompleksin yuzeyi).
        Disulfit = iki SG arasi < 2,5 A.
Calistirma: python kod/kompleks_ozellikleri.py
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
YAPI = os.path.join(KOK, "pdb_yapilari")
YARICAP = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
SONDA, NOKTA = 1.4, 96
APOLAR = {"C", "S"}
STANDART = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())


def kure(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


KURE = kure(NOKTA)


def oku_cif(yol):
    """mmCIF (assembly) atom_site dongusu; zincir = label_asym_id (kopyalar 'A-2' gibi ayri adlanir)."""
    xyz, el, zn, kal, ad, kad = [], [], [], [], [], []
    sut, gorulen = [], set()
    for s in open(yol, encoding="latin-1"):
        if s.startswith("_atom_site."):
            sut.append(s.strip().split(".")[1]); continue
        if not sut or not s.startswith("ATOM"):
            continue
        f = s.split()
        if len(f) < len(sut):
            continue
        g = dict(zip(sut, f))
        rn, e, atom = g["label_comp_id"], g["type_symbol"].upper(), g["label_atom_id"].strip('"')
        if g.get("label_alt_id", ".") not in (".", "?", "A", "1") or rn not in STANDART:
            continue
        if g.get("pdbx_PDB_model_num", "1") != "1" or e in ("H", "D") or (e not in YARICAP and e != "SE"):
            continue
        e = "S" if e == "SE" else e
        z = g["label_asym_id"]
        anahtar = (z, g["label_seq_id"], atom)
        if anahtar in gorulen:
            continue
        gorulen.add(anahtar)
        xyz.append((float(g["Cartn_x"]), float(g["Cartn_y"]), float(g["Cartn_z"])))
        el.append(e); zn.append(z); kal.append(z + "|" + g["label_seq_id"]); ad.append(atom); kad.append(rn)
    return np.array(xyz), np.array(el), np.array(zn), np.array(kal), np.array(ad), np.array(kad)


def oku(yol, tek_model=False):
    """ATOM kayitlari -> xyz, element, zincir (model|kimlik), kalinti anahtari, atom adi, kalinti adi."""
    xyz, el, zn, kal, ad, kad = [], [], [], [], [], []
    model, gorulen = 1, set()
    for s in open(yol, encoding="latin-1"):
        k = s[:6]
        if k == "MODEL ":
            model = int(s[10:14])
            if tek_model and model > 1:
                break
        elif k == "ATOM  ":
            if s[16] not in " A1":
                continue
            rn = s[17:20].strip()
            if rn not in STANDART:
                continue
            e = s[76:78].strip().upper() or s[12:16].strip()[0]
            if e in ("H", "D") or e not in YARICAP and e != "SE":
                continue
            e = "S" if e == "SE" else e
            anahtar = (model, s[21], s[22:27], s[12:16])
            if anahtar in gorulen:
                continue
            gorulen.add(anahtar)
            xyz.append((float(s[30:38]), float(s[38:46]), float(s[46:54])))
            el.append(e); zn.append(f"{model}|{s[21]}"); kal.append(f"{model}|{s[21]}|{s[22:27]}")
            ad.append(s[12:16].strip()); kad.append(rn)
    return np.array(xyz), np.array(el), np.array(zn), np.array(kal), np.array(ad), np.array(kad)


def sasa(xyz, el):
    """Atom basina erisilebilir yuzey (A^2)."""
    r = np.array([YARICAP[e] for e in el]) + SONDA
    acik = np.ones((len(xyz), NOKTA), bool)
    pts = (xyz[:, None, :] + r[:, None, None] * KURE[None, :, :]).reshape(-1, 3)
    for e, rad in YARICAP.items():
        m = el == e
        if not m.any():
            continue
        d, _ = cKDTree(xyz[m]).query(pts, k=1, distance_upper_bound=rad + SONDA - 1e-6)
        acik &= ~np.isfinite(d).reshape(len(xyz), NOKTA)
    return acik.sum(1) / NOKTA * 4 * np.pi * r ** 2


satirlar = []
# Baslik denetimi (10 Aralik 2026): gida proteini kompleksi olmayan ya da hesaba uygun olmayan kayitlar
UYGUN_DEGIL = {
    "1P1Z": "gida proteini degil (NK reseptoru Ly49C / MHC)", "1P4L": "gida proteini degil (NK reseptoru Ly49C / MHC)",
    "1D9K": "gida proteini degil (T hucre reseptoru / MHC; yalniz konalbumin peptidi iceriyor)",
    "1OXM": "gida proteini degil (kutinaz)", "1A2Y": "lizozim antikorla kompleks halinde, D18A mutanti",
    "1PHS": "yalniz C-alfa atomlari (yuzey hesaplanamaz)", "1LFC": "laktoferrisin peptidi (25 kalinti), proteinin tamami degil",
}
_o = pd.read_csv(os.path.join(YAPI, "ozet.tsv"), sep="\t", dtype=str).fillna("")
NMR = set(_o.kod[_o.yontem.str.contains("NMR")])
dosyalar = sorted(glob.glob(os.path.join(YAPI, "*.pdb1")) + glob.glob(os.path.join(YAPI, "*.pdb")) + glob.glob(os.path.join(YAPI, "*.cif")))
for yol in dosyalar:
    kod = os.path.basename(yol).split(".")[0].split("-")[0]
    xyz, el, zn, kal, ad, kad = oku_cif(yol) if yol.endswith(".cif") else oku(yol, tek_model=kod in NMR)
    if len(xyz) == 0:
        print("ATOM yok:", kod); continue
    zincirler = list(dict.fromkeys(zn))
    # cok kisa zincirler (peptit ligand, < 20 kalinti) protein zinciri sayilmaz ama yuzeyi orter
    uzun = [z for z in zincirler if len(set(kal[zn == z])) >= 20]
    a_komp = sasa(xyz, el)
    a_tek = np.zeros(len(xyz))
    for z in zincirler:
        m = zn == z
        a_tek[m] = sasa(xyz[m], el[m])
    gomulu = a_tek.sum() - a_komp.sum()
    # disulfitler
    sg = np.where((ad == "SG") & (kad == "CYS"))[0]
    ic = arasi = 0
    if len(sg) > 1:
        for i, j in cKDTree(xyz[sg]).query_pairs(2.5):
            if zn[sg[i]] == zn[sg[j]]:
                ic += 1
            else:
                arasi += 1
    n_kal = len(set(kal))
    apolar = np.isin(el, list(APOLAR))
    yuklu = (np.isin(kad, ["ASP", "GLU"]) & np.isin(ad, ["OD1", "OD2", "OE1", "OE2"])) | \
            (np.isin(kad, ["LYS", "ARG"]) & np.isin(ad, ["NZ", "NH1", "NH2", "NE"]))
    satirlar.append(dict(
        pdb=kod, dosya=os.path.basename(yol), uygun="hayir: " + UYGUN_DEGIL[kod] if kod in UYGUN_DEGIL else "evet", zincir_sayisi=len(uzun), kisa_zincir=len(zincirler) - len(uzun),
        kalinti=n_kal, atom=len(xyz), sistein=int(((ad == "SG") & (kad == "CYS")).sum()),
        disulfit_zincir_ici=ic, disulfit_zincirler_arasi=arasi,
        yuzey_kompleks_A2=round(a_komp.sum()), yuzey_zincirler_toplam_A2=round(a_tek.sum()),
        gomulu_arayuzey_A2=round(gomulu), gomulu_oran=round(gomulu / a_tek.sum(), 4),
        gomulu_zincir_basina_A2=round(gomulu / max(len(uzun), 1)),
        yuzey_kalinti_basina_A2=round(a_komp.sum() / n_kal, 2),
        apolar_yuzey_orani=round(a_komp[apolar].sum() / a_komp.sum(), 4),
        yuklu_yuzey_orani=round(a_komp[yuklu].sum() / a_komp.sum(), 4),
        arayuzey_apolar_orani=round(((a_tek - a_komp)[apolar].sum() / gomulu) if gomulu > 1 else float("nan"), 4),
    ))
    print(kod, len(uzun), "zincir", n_kal, "kalinti, gomulu", round(gomulu), "A2, SS ic/arasi", ic, arasi)
    sys.stdout.flush()

df = pd.DataFrame(satirlar)
ozet = os.path.join(YAPI, "ozet.tsv")
if os.path.exists(ozet):
    o = pd.read_csv(ozet, sep="\t", dtype=str).rename(columns={"kod": "pdb"})
    df = df.merge(o[["pdb", "baslik", "yontem", "cozunurluk", "kompleks_zincir_sayisi"]], on="pdb", how="left")
df.to_csv(os.path.join(KOK, "veri", "kristal_kompleks_ozellikleri.csv"), index=False, encoding="utf-8-sig")
print("YAZILDI: veri/kristal_kompleks_ozellikleri.csv", len(df), "yapi")
