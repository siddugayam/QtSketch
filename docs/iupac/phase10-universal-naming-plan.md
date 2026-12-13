# Phase 10: Semantic Round-Trip, Chemical Correctness & IUPAC-2013 Grammar Alignment Plan

**Baseline (`c105acf9` / `v131`, post-Phase 9 WS3):** `3,268 / 3,311` (`98.70%` overall, `100.00%` of unpinned organic FDA drugs) named cleanly, `2,476 / 2,476` unit tests, `809 / 809` golden pins + `3,121` determinism seeds verified (`0` known failures), and `30 / 30` CTest passing.

---

## OPSIN 2.8.0 + RDKit InChIKey Round-Trip Audit Baseline (`v131`)

| Corpus | `EXACT_INCHIKEY` | `EXACT_NO_PROTON` | `CONN_MATCH_STEREO_DIFF` | `FORMULA_MATCH_CONN_DIFF` | `FORMULA_DIFF` | `OPSIN_PARSE_FAIL` | `RDKIT_PARSE_ERR` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **FDA `v131` (`N = 3,268`)** | `2,442` (`74.72%`) | `0` (`0.00%`) | `112` (`3.43%`) | `51` (`1.56%`) | `61` (`1.87%`) | `602` (`18.42%`) | `0` (`0.00%`) |
| **FDA `v132` (WS1, `N = 3,268`)** | **`2,491` (`76.22%`, `+49`)** | `0` (`0.00%`) | `113` (`3.46%`) | `41` (`1.25%`) | `29` (`0.89%`) | `594` (`18.18%`) | `0` (`0.00%`) |
| **FDA `v134` (WS2, `N = 3,268`)** | **`2,603` (`79.65%`, `+112`)** | `0` (`0.00%`) | `1` (`0.03%`) | `41` (`1.25%`) | `29` (`0.89%`) | `594` (`18.18%`) | `0` (`0.00%`) |
| **Golden `baseline.csv` (`N = 743`)** | `673` (`90.58%`) | `3` (`0.40%`) | `1` (`0.13%`) | `7` (`0.94%`) | `28` (`3.77%`) | `27` (`3.63%`) | `4` (`0.54%`) |

- **WS1 Verification Gate (committed `86f2c538` on `phase10-iupac`, unpushed):** `3,268 / 3,311` FDA named (`LOST: 0`), `+49` OPSIN 2.8.0 `EXACT_INCHIKEY` (`0` regressions), `2,498 / 2,498` unit tests (`11` new `WS1_P10` cases + 5-seed determinism), `809 / 809` golden pins + `3,121` seeds verified (`0` pin mismatches), `[100%] Built target sketch`, `30 / 30` CTest passing (`100%`).
- **WS2 Verification Gate (complete on `phase10-iupac`, uncommitted):** `3,268 / 3,311` FDA named (`LOST: 0`), `+112` OPSIN 2.8.0 `EXACT_INCHIKEY` (`2,491 -> 2,603`, `79.65%`, `0` regressions), `CONN_MATCH_STEREO_DIFF` `113 -> 1` (only pinned Golden Row 710 `SULINDAC`), `2,525 / 2,525` unit tests (`15` new `WS2_P10` cases + `12` 5-seed determinism checks), `809 / 809` golden pins + `3,121` seeds verified (`0` pin mismatches), `[100%] Built target sketch`, `30 / 30` CTest passing (`100%`).

Golden baseline non-exact rows are dominated by metal/ammonium salts (`25` formula/proton diffs in OPSIN), anionic suffixes `(1-)`/`(2-)`/`inorganic ions` (`18` OPSIN parse fails), and historical fused/`-amido`/ester pins (`Row 13, 14, 261, 417, 447, 456, 461, 694, 710, 1065-1068, 1117, 1118, 1121`). All Phase 10 fixes preserve `809 / 809` golden tests (`tests/data/iupac/golden/baseline.csv` untouched).

---

## Workstreams

| Workstream | Scope & Root Causes Targeted | Target Impact | Golden Overlap |
| :--- | :--- | :--- | :---: |
| **WS1** | **Chemical Structure & Connectivity Fixes:** (1) `phase2ForcedRingSubstituentNames` keyed by `(rNode, nei)` bond edge so geminal ring carbons do not overwrite second substituents (`PHENOBARBITAL`, `CYCLOBARBITAL`, `HEXOBARBITAL`, `AMINOGLUTETHIMIDE`, `METHSUXIMIDE`, `KETAMINE`, `MEPHOBARBITAL`, `PRIMIDONE`, `MEPHENYTOIN`, `GLUTETHIMIDE`, `HEPTABARBITAL`, `BARBEXACLONE`, `15` rows); (2) `CYCLOALKENE` `-Nen-` / `-Ndien-` double-bond infix in `nameRingAsSubstituent` (`TRETINOIN`, `ISOTRETINOIN`, `ALITRETINOIN`, `RETINOL`, `BETA CAROTENE`, `ABACAVIR`, `VENETOCLAX`, `TETRAZEPAM`, `CANNABIDIOL`, `BIOALLETHRIN`, `15` rows); (3) terminal gem-diol `ethane-1,1-diol` (`CHLORAL HYDRATE`, `1` row); (4) bisphosphonate `TILUDRONIC ACID` dropped `-P(=O)(OH)2` & `P-67.1.4` `bis(phosphonic acid)` (`8` rows); (5) `ERIBULIN` secondary-bridge `1^{3,32}` / `1^{3,33}` heteroatom locant parity (`37,39,40,41` vs `37,38,40,41`) & `BRIGATINIB`/`CERITINIB` (`N^{2}`/`N^{4}` regiolocants + `propan-2-ylsulfonyl`) | **`~35` FDA exact fixes** | **`0` conflicts** |
| **WS2** | **IUPAC-2013 CIP `R`/`S` & Macrocycle `E`/`Z` Accuracy:** Route/upgrade CIP perception (`computeFallbackAtomCIP` vs Indigo's buggy `indigoAddCIPStereoDescriptors` on `108` FDA `CONN_MATCH_STEREO_DIFF` rows such as `PAROXETINE`, `LONAFARNIB`, `VORICONAZOLE`, `BEDAQUILINE`, `EZETIMIBE`, `DOXYCYCLINE`, `ESTRONE`, `MORPHINE`, `CODEINE`) + `MOXIDECTIN` macrocyclic `E`/`Z` | **`up to ~105` FDA stereo fixes** | Check & preserve `809/809` |
| **WS3** | **Substituent/Carbamimidoyl/P-16 Enclosure, Hemisuccinates, Tautomers & Fused Heterocycles:** (1) Strip redundant double enclosure `({ ... })`/`([ ... ])` (`75` rows) and wrap unbracketed `-oxy` / disubstituted `-amino` (`38` rows, guarding golden Row `261`); (2) `carbamimidoyl` (`14` rows); (3) `4-[...oxy]-4-oxobutanoic acid` hemisuccinates (guarding Row `417`); (4) `1H`/`2H`/`dihydro` heterocyclic indicated-H & tautomer saturation (`OFLOXACIN`, `NIRAPARIB`, `IVACAFTOR`, `DORAVIRINE`, `THIOGUANINE`, `MERCAPTOPURINE`, `CONIVAPTAN`, `KETOTIFEN`/`AZATADINE`/`LORATADINE`); (5) fused ring `[1,4]diazepine` brackets & locants | **Substantial jump in `EXACT_INCHIKEY` & OPSIN parse rate** | Guarded (`0` regressions) |
| **WS4** | **Round-Trip Regression Audit & Hardening:** Final OPSIN + RDKit + 5-seed determinism verification (including 4 pre-existing structural tie-breaking bugs found during WS2: `KANAMYCIN` multi-`oxane-ol` parent tie-break, `TROLEANDOMYCIN` multi-ester parent tie-break, `VORICONAZOLE` `1,2,4-` vs `1,3,5-triazol` substituent heteroatom locant tie-break, `AVACOPAN` `2-fluoro-6-methyl` vs `6-fluoro-2-methyl` alphabetical locant tie-break), negative guards, CTest `30/30` | Final release gate | `0` regressions |
