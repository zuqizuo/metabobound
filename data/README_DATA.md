# Data directory

These are the frozen inputs used by the analysis and benchmark scripts.

| Folder | Contents |
|---|---|
| `reference/` | Candidate annotations (`compounds.csv`, `pathways.csv`, `human_mfn.json`), HMDB–KEGG and `unichem/` crosswalks, standard-panel exclusion records |
| `spike_pos/`, `spike_neg/` | Processed apple spike-in matrices, marker features, metadata (control vs group 1) |
| `standards_pos/`, `standards_neg/` | Standard-supported positive/negative HILIC panels, plus 10/20 ppm variants and name-only history |
| `ST001637_AN002675/`, `ST001637_AN002676/` | Metabolomics Workbench source tables used for the mouse brain views |
| `ST001849_AN002993/` | Metabolomics Workbench source table used for the COVID-19 baseline view |
| `author/` | Processed feature matrices provided by the BAUM authors (`covid`, `hippocampus`, `thalamus`) |
| `public/` | Raw apple spike-in resources distributed with the BioMark R package (`SpikePos.RData`, `SpikeNeg.RData`, `SpikedApple.Rd`) |

## Provenance and licenses

Public studies: Metabolomics Workbench **ST001849**, **ST001637**; MetaboLights **MTBLS59**.
Mammalian processed matrices were distributed by the BAUM authors; apple processed matrices were
distributed with the BioMark R package. **Third-party data retain their original licenses and
terms** and are not relicensed by this repository. If you redistribute or reuse them, cite the
original sources and check their terms; where redistribution is not permitted, download from the
accessions above and verify against `MANIFEST.sha256`.

Complete result tables and any inputs that cannot be redistributed are archived with the release
DOI (see `../README.md`).
