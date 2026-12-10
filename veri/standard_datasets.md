# Standardised datasets: Meltome Atlas and eSOL (only)

| | Meltome Atlas | eSOL |
|---|---|---|
| Property | Protein melting temperature | Solubility (supernatant/total) after cell-free expression |
| Protocol | MS-based thermal proteome profiling, intact cells and lysates, 30-90 C | PURE cell-free translation, [35S]Met, 37 C 1 h, 21,600 g 30 min, SDS-PAGE autoradiography |
| Size | ~48,000 proteins, 13 species (abstract, PMID 32284610) | 3,173 of 4,132 ORFs quantified; 788 proteins with chaperone data |
| Organisms | See CSV; includes A. thaliana seedling, mouse, zebrafish, yeast, E. coli, human | E. coli only |
| Conditions | Cells vs lysates vary; pH/salt not read (unverified) | One condition, no chaperones; buffer not read |
| Licence | unverified | CC BY-SA 2.1 JP |
| Download | PRIDE PXD011929 (size unverified); viewer at meltomeatlas.proteomics.wzw.tum.de:5003 | esol.zip, 192 KB, dbarchive.biosciencedbc.jp/data/esol/ |
| Year | 2020 | 2009 / 2012 |

Sources: https://doi.org/10.1038/s41592-020-0801-4 (abstract via PubMed), https://omicsdi.org/dataset/pride/PXD011929, https://plantae.org/meltome-atlas-revealing-protein-thermal-stability-across-the-tree-of-life-nature-methods/, https://pmc.ncbi.nlm.nih.gov/articles/PMC2657415, https://pmc.ncbi.nlm.nih.gov/articles/PMC3384135, https://dbarchive.biosciencedbc.jp/data/esol/LATEST/README_e.html.

## Thermal stability
Meltome is the only large measured melting-point set read here with a plant (Arabidopsis seedling, ~3,000 melting points per plantae.org). No bovine, hen, soy, pea, rapeseed, potato or peanut proteins were found in any page read. Whether homologues of the listed proteins are present is unverified; seedling tissue is unlikely to hold seed storage proteins (unverified). Measurements are in cells/lysates, not purified protein at food pH/salt.

## Solubility
eSOL is E. coli only, one chaperone-free cell-free condition, so no pH, salt or concentration dependence. No food proteins. Useful as a clean, openly licensed solubility-propensity label set.

## Not verified
Meltome licence, file list and sizes, per-species counts, buffers; eSOL buffer and the direct esol.zip link. Nature, PRIDE API and TUM mediaTUM pages could not be read (refused, rate-limited, or bot-blocked).
