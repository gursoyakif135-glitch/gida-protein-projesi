#!/usr/bin/env python3
"""Zeta ve cozunurlugun diziden hesaplanan yukle iliskisi, olcum ortamina gore ayrilmis (is 3 analizi).

Girdi : veri/protein_pool_all_v2.csv (sz_ sutunlariyla), diziler/*.fasta, diziler/ozellikler_*.tsv
Cikti : veri/zeta_yuk_ortam.csv, veri/cozunurluk_yuk_ortam.csv, veri/cozunurluk_lab_uyumu.csv
"""
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

KOK = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(KOK)
pk = dict(Nt=9.0, Ct=3.2, K=10.5, R=12.4, H=6.5, D=3.9, E=4.1, C=8.3, Y=10.1)


def charge(s, ph):
    c = 1 / (1 + 10 ** (ph - pk["Nt"])) - 1 / (1 + 10 ** (pk["Ct"] - ph))
    for a in "KRH":
        c += s.count(a) / (1 + 10 ** (ph - pk[a]))
    for a in "DECY":
        c -= s.count(a) / (1 + 10 ** (pk[a] - ph))
    return c


seq = {}
for f in ["diziler/diziler.fasta", "diziler/ek_diziler_tam.fasta", "diziler/ek_diziler_tamamlama.fasta"]:
    for blk in open(f, encoding="utf-8").read().split(">")[1:]:
        h, *l = blk.split("\n")
        for tok in re.split(r"[|\s]", h):
            if re.fullmatch(r"[A-Z0-9]{6,10}", tok):
                seq.setdefault(tok, "".join(l))
o = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in ["diziler/ozellikler_tam.tsv", "diziler/ozellikler_tamamlama.tsv"]]).fillna("")
o["rev"] = o.kayit_turu.str.contains(r"reviewed \(Swiss")
mat = {}
for l, g in o.sort_values("rev", ascending=False).groupby("etiket", sort=False):
    for r in g.itertuples():
        s = seq.get(r.accession)
        if not s:
            continue
        m = re.match(r"(\d+)-(\d+)", r.chain)
        if m:
            s = s[int(m.group(1)) - 1:int(m.group(2))]
        elif re.match(r"1-(\d+)", r.signal):
            s = s[int(r.signal.split("-")[1]):]
        mat[l] = s
        break

b = pd.read_csv("veri/protein_pool_all_v2.csv", dtype=str).fillna("")
b["src"] = b.doi.where(b.doi != "", b.paper_id).str.lower()
b = b[~b.flag.str.contains("duplicate|no_value|recombinant|zeta_of_emulsion|contradict|relative_solubility|ph_not_of_measurement") & b.seq_label.isin(mat)].copy()
b["num"] = pd.to_numeric(b.value.str.extract(r"(-?\d+\.?\d*)")[0], errors="coerce")
b["ph"] = pd.to_numeric(b.sz_pH_stated.where(b.sz_pH_stated != "", b.pH).str.extract(r"^(\d+\.?\d*)$")[0], errors="coerce")
b = b[b.num.notna() & b.ph.notna()]
b["q"] = [charge(mat[l], p) / len(mat[l]) * 100 for l, p in zip(b.seq_label, b.ph)]
b["ortam"] = np.where(b.sz_reread != "yes", "okunmadi", np.where(b.sz_solvent == "water", "su",
                      np.where(b.sz_solvent.isin(["buffer", "salt solution"]), "tampon/tuz", "belirsiz")))
ORT = ["seq_label", "src", "value", "num", "ph", "q", "ortam", "sz_buffer_type", "sz_buffer_mM", "sz_added_salt_mM", "sz_protein_conc_pct_wv", "origin", "entity_type"]


def rho(x, y):
    return round(spearmanr(x, y).statistic, 2) if len(x) > 3 and x.nunique() > 1 and y.nunique() > 1 else np.nan


# ---- 1. zeta
z = b[b.property == "zeta_potential_mV"].copy()
print("ZETA")
print(z.groupby("ortam").apply(lambda g: pd.Series(dict(
    n=len(g), protein=g.seq_label.nunique(), kaynak=g.src.nunique(),
    isaret_uyumu=round((np.sign(g.num) == np.sign(g.q)).mean(), 2), rho=rho(g.num, g.q),
    ort_mutlak_zeta=round(g.num.abs().mean(), 1)))).to_string())
print("tumu: n", len(z), "isaret", round((np.sign(z.num) == np.sign(z.q)).mean(), 2), "rho", rho(z.num, z.q))
z[ORT].to_csv("veri/zeta_yuk_ortam.csv", index=False, encoding="utf-8-sig")

# ---- 2. cozunurluk ~ |yuk|
s = b[(b.property == "solubility_pct") & b.num.between(0, 105)].copy()
s["absq"] = s.q.abs()
print("\nCOZUNURLUK ~ |net yuk / 100 kalinti|")
print(s.groupby("ortam").apply(lambda g: pd.Series(dict(n=len(g), protein=g.seq_label.nunique(), kaynak=g.src.nunique(), rho=rho(g.num, g.absq)))).to_string())
print("protein icinde (n>=6):")
for (l, ort), g in s.groupby(["seq_label", "ortam"]):
    if len(g) >= 6:
        print(f"  {l:22s} {ort:11s} n={len(g):3d} kaynak={g.src.nunique()} rho={rho(g.num, g.absq)}")
s[ORT + ["absq"]].to_csv("veri/cozunurluk_yuk_ortam.csv", index=False, encoding="utf-8-sig")

# ---- 3. laboratuvarlar arasi uyum: ayni protein, pH farki <= 0,25, farkli kaynak
sat = []
for l, g in s.groupby("seq_label"):
    g = g.reset_index(drop=True)
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            a, c = g.loc[i], g.loc[j]
            if a.src != c.src and abs(a.ph - c.ph) <= 0.25:
                tur = "ikisi de su" if a.ortam == c.ortam == "su" else ("ikisi de tampon/tuz" if a.ortam == c.ortam == "tampon/tuz" else
                      ("ortam farkli (okundu)" if "okunmadi" not in (a.ortam, c.ortam) else "en az biri okunmadi"))
                sat.append(dict(protein=l, ph=round((a.ph + c.ph) / 2, 2), src1=a.src, src2=c.src, deger1=a.num, deger2=c.num,
                                fark=abs(a.num - c.num), tur=tur, ortam1=a.ortam, ortam2=c.ortam))
p = pd.DataFrame(sat)
print("\nLABORATUVARLAR ARASI COZUNURLUK FARKI (ayni protein, pH +-0,25, farkli kaynak)")
if len(p):
    print(p.groupby("tur").agg(cift=("fark", "size"), protein=("protein", "nunique"), kaynak_cifti=("src1", lambda x: len(set(zip(x, p.loc[x.index, "src2"])))),
                               ortanca_fark=("fark", "median"), ortalama_fark=("fark", "mean")).round(1).to_string())
    p.to_csv("veri/cozunurluk_lab_uyumu.csv", index=False, encoding="utf-8-sig")
