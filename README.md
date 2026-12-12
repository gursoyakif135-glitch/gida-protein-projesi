# gida-protein-projesi

**An open, condition-annotated database of food protein functionality measurements, and simple models built on it.**

Food protein papers report denaturation temperature, solubility, zeta potential, gelation, foaming and emulsification, but rarely in a form that can be compared across labs: the pH, ionic strength, concentration and heating rate behind each number are often buried in the methods section or missing. This project collects those measurements from the literature together with the conditions they were measured under, links each protein to its sequence and structure, and tests how much of the behaviour can be predicted.

The long-term goal is sequence + measurement condition → techno-functional behaviour for food proteins.

> Status: early-stage research project, one maintainer, under active development (snapshot of 10 December 2026). Numbers below are from that snapshot. The project notes and most column names are in Turkish.

## What is in the repository

| Folder | Contents |
|---|---|
| `veri/` | The curated tables. `protein_pool_all_v2.csv` is the main table: 2,460 rows, 2,384 valid values from 130 sources, each with protein, species, property, value, conditions and quality flags. |
| `diziler/` | UniProt sequences and sequence features (signal peptide, chains, disulfides, subunits) and 225 AlphaFold models. |
| `pdb_yapilari/` | 58 crystal structures used for the biological-assembly analysis. |
| `kod/` | Python scripts: merging and correcting the pool, pixel-calibrated figure digitisation, structure features, and the denaturation-temperature models. |
| `talimatlar/` | The extraction protocols (schema and rules) used to read values and conditions out of papers. |
| `ham_cikarimlar/` | Raw extraction outputs before merging, kept for traceability. |

Key derived tables in `veri/`:

- `Td_conditions_reread.csv`: 146 denaturation temperatures with conditions re-read from the methods sections.
- `SZ_conditions_reread.csv`: solubility and zeta potential values with re-read conditions.
- `Td_globulin_iyonik_guc_noktalar.csv`: the points behind the ionic-strength model below.
- `protein_facts.csv`: sourced fact cards for 32 proteins (UniProt entry, disulfides, complex, PDB codes).
- `gida_proteinleri_veri_ozeti_v2.xlsx`: everything in one workbook.

## Findings so far

Each finding is given with its sample size, because most of them rest on few points.

- **The literature is under-reported, not contradictory.** Of 146 denaturation temperatures, only 39 state all four basic conditions (ionic strength, pH, concentration, heating rate). When conditions are matched, labs agree: pea legumin 81.0 / 84.0 °C; 11S globulins of three species 83.2 to 84.0 °C.
- **Ionic strength explains most of the spread in legume globulin denaturation temperature.** Td = family constant + 11.3 · log10(I / 100 mM), with 7S at 75.7 °C and 11S at 85.8 °C. Leave-one-source-out mean absolute error is 1.9 °C against 5.4 °C for the family mean alone (19 points, 8 sources, pH 7 to 7.6). It holds for pea, soy and faba bean; it does not transfer to sunflower or canola globulins without a separate constant.
- **Net charge from sequence predicts the sign of zeta potential** (82% sign agreement, Spearman 0.82, 90 values) **but not solubility** (Spearman ≈ 0).
- **Negative results are kept.** A composition model trained on the Meltome dataset fails on food proteins (Spearman −0.08 on 21 proteins). Surface features from single-chain AlphaFold models add nothing over sequence. Buried interface fraction and disulfide density versus Td are not shown (n = 10, p > 0.2).

Known errors, doubtful values and unverified assignments are listed in `CLAUDE.md` (project log, in Turkish) and carried as `flag` values in the tables.

## Using the data

```python
import pandas as pd

pool = pd.read_csv("veri/protein_pool_all_v2.csv")
```

Requirements for the scripts: Python 3.12, `pandas`, `numpy`, `scipy`, `pillow`, `openpyxl`.

To rebuild the corrected pool, run in this order:

```
python kod/havuz_duzelt.py
python kod/havuz_sz_bagla.py
python kod/havuz_ek.py
```

Some scripts still contain paths from the environment they were written in; adjust them before running.

## Principles

- Only numbers written in a paper or measured from figure pixels are recorded. No estimates, no values from memory.
- Digitised values are checked against the text where both exist (111 points, median deviation below 1% of the axis range).
- Every finding is stated with its sample size and limits; a relationship on about 10 proteins is not called "shown".

## Roadmap

1. Finish the condition audit for solubility and zeta potential (316 values still unread).
2. Publish the database with a paper on between-lab consistency and condition reporting.
3. Extend the schema to isolates and concentrates (protein content, 11S/7S ratio, extraction, drying, thermal history).
4. Build and test the sequence + condition → behaviour model.

## Contributing

Corrections are the most useful contribution: if a value, condition or source in the tables is wrong, open an issue with the DOI and the page or table where the correct number appears. New measurements are welcome in the schema described in `talimatlar/INSTRUCTIONS.md`.

## Data sources

Measurements are extracted from the published papers listed in `veri/protein_pool_papers.csv`. Sequences are from UniProt, predicted structures from the AlphaFold Protein Structure Database, crystal structures from the RCSB PDB.

## License

Code in `kod/` is under the MIT license (`LICENSE`). The curated data is under CC BY 4.0, and third-party sequence and structure files keep their own terms (`LICENSE-DATA.md`).
