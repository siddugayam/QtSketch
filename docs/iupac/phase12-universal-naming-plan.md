# Phase 12: Universal IUPAC-2013 Naming Closure Plan

## Baseline (`v143c` — Phase 11 Exit, Commit `5d110e82`)

- **FDA Batch Coverage:** `3,268 / 3,311` (`98.70%`), `LOST: 0`
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`):**
  - `EXACT_INCHIKEY`: **`2,943 / 3,268`** (**`90.06%`**)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `2` (`0.06%`) — pinned Golden Row 694 (`CHLORDIAZEPOXIDE` x2)
  - `FORMULA_DIFF`: **`0`** (`0.00%`)
  - `OPSIN_PARSE_FAIL`: `322` (`9.85%`, comprising `249` `(n-)` anion suffixes, `44` pseudoasymmetric `r`/`s`, `24` isotope prefixes, `3` inorganic salts, `2` `FUSED_NAMING_OR_NUM`)
  - `RDKIT_PARSE_ERR`: `0`
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` valid named triples):** **`3,220 / 3,224`** (`99.88%`, `4` mismatches: `DITHIAZANINE`, `DITHIAZANINE IODIDE`, `PIBRENTASVIR`, `TEMOPORFIN`)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** `809 / 809` (`0` pin mismatches, `3,121` seeds verified, `0` known failures)
- **Unit Tests:** `2,752 / 2,752` (`0` failed)
- **CTest Suite:** `30 / 30` (`100%`)

---

## Workstreams

### WS1 (`v144`): 100% FDA Determinism, Last Fused Names & Spiro-Ammonium Closure
- **Target:** **`3,224 / 3,224` (`100.00%`, `0` mismatches)** on 3-seed FDA determinism; **`0` `FUSED_NAMING_OR_NUM` failures** (`MIRTAZAPINE`, `INDOCYANINE GREEN ACID FORM` -> `EXACT_INCHIKEY`, plus `INDOCYANINE GREEN` anion); **`TROSPIUM` x2** valid IUPAC-2013 `spiro[...-aza...]-8-ium` valence fix.
- **Scope:**
  - `FusedRingOrientation.cpp`: obtuse (`> 135 deg`) 7-ring neighbor axis candidates + `0.50` `rowTol` so `benzo[c]pyrazino[1,2-a]pyrido[3,2-f]azepine` (`MIRTAZAPINE`) horizontal row orientation beats the `9b` orientation (`EXACT_INCHIKEY`).
  - Angular `benzo[e]indole` / `benzo[g]indole` recognition, `PYRROLIDINE -> PYRROLE` reclassification, exact IUPAC-2013 `1..9b` peripheral locants, and `1H-benzo[e/g]indol-3/1-ium-2-yl` endocyclic iminium rules (`INDOCYANINE GREEN ACID FORM`, `INDOCYANINE GREEN`).
  - `RealCompMeta` unsaturation count tie-break (`DITHIAZANINE` x2), isolated-ring parent winning-tier lexicographical tie-break (`TEMOPORFIN`), and `computePeripheralNumbering` `subTopoKey` canonical tie-break (`PIBRENTASVIR`).
  - Spiro-ammonium `tryNameCyclicOrZwitterionQuat` `spiro[8-aza...-8,1'-...]-8-ium` valence-compliant naming (`TROSPIUM` x2).

### WS2 (`v145`): Anion Nomenclature Structural Alignment
- **Target:** Fix internal anion suffix grammar (`-azanide`/`-aminide` replacing `-amidide`/`-ureide`, heterocyclic `-ide` on `benzimidazole`/`purine`/`tetrazole`, secondary `carboxylato` on poly-anions, barbiturate/hydantoin anions) verified by stripping `(n-)` in OPSIN 2.8.0.

### WS3 (`v146`): Isotope Formatting & Phase 12 Release Gate
- **Target:** IUPAC-2013 vs OPSIN isotope verification & Phase 12 release gate audit across FDA corpus, Golden pins, determinism, and CTest.

---

## Verified WS1 (`v144`) Scorecard (Uncommitted on `phase10-iupac`)

- **FDA Batch Coverage (`fda_input.tsv`):** `3,268 / 3,311` (`98.70%`), `GAINED: 0`, `LOST: 0`, `CHANGED_NAMES: 7` (only WS1 targets)
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`):**
  - `EXACT_INCHIKEY`: **`2,945 / 3,268`** (**`90.12%`**, `+2` gains: `MIRTAZAPINE`, `INDOCYANINE GREEN ACID FORM`; `0` regressions)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `2` (`0.06%`) — pinned Golden Row 694 (`CHLORDIAZEPOXIDE` x2)
  - `FORMULA_DIFF`: **`0`** (`0.00%`)
  - `OPSIN_PARSE_FAIL`: `320` (`9.79%`, **`0` `FUSED_NAMING_OR_NUM`** remaining)
  - `RDKIT_PARSE_ERR`: `0`
  - **Stripped-Marker OPSIN Probes:** `INDOCYANINE GREEN` (trailing `(1-)` stripped) -> `exact=True` (`BDBMLMBYCXNVMC-UHFFFAOYSA-M`); `TROSPIUM` & `TROSPIUM CHLORIDE` (`3r` stripped to `3`) -> `conn_match=True`
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` valid named triples):** **`3,224 / 3,224`** (**`100.00%`**, **`0` mismatches**, fixed all `4`: `DITHIAZANINE`, `DITHIAZANINE IODIDE`, `PIBRENTASVIR`, `TEMOPORFIN`; `0` new mismatches)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures; `tests/data/iupac/golden/baseline.csv` untouched)
- **Unit Tests (`iupac_namer_test`):** `2,768 passed, 0 failed` (`+16` `WS1_P12` exact + 5-seed determinism cases)
- **CTest Suite:** `30 / 30` (`100%`, `213.81 sec`)
- **Hygiene & Git:** `220` added non-comment lines in `src/app/`, `0` hardcoded drug names/ChEMBL IDs/SMILES; `HEAD` at `5d110e82` (Phase 11 WS4 committed locally, unpushed), WS1 left uncommitted and unpushed.
