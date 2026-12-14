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

---

## Verified WS2 (`v145`) Scorecard (Uncommitted on `phase10-iupac`)

- **FDA Batch Coverage (`fda_input.tsv`):** `3,268 / 3,311` (`98.70%`), `GAINED: 0`, `LOST: 0`, `CHANGED_NAMES: 65` (only WS2 anion targets)
- **Unmodified OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`):**
  - `EXACT_INCHIKEY`: **`2,945 / 3,268`** (**`90.12%`**, `0` regressions)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `2` (`0.06%`) — pinned Golden Row 694 (`CHLORDIAZEPOXIDE` x2)
  - `FORMULA_DIFF`: **`0`** (`0.00%`)
  - `OPSIN_PARSE_FAIL`: `320` (`9.79%`)
  - `RDKIT_PARSE_ERR`: `0`
- **Stripped-`(n-)` Anion OPSIN 2.8.0 + RDKit Audit (`N = 249`):**
  - `EXACT_INCHIKEY`: **`245 / 249`** (**`98.39%` overall**, **`245 / 245` = `100.00%`** of all non-isotope anions, up from `180 / 249` at `v143c`/`v144`)
  - `PARSE_FAIL`: `4` (exclusively the `4` isotope anions reserved for WS3; **`0` non-isotope `PARSE_FAIL`**)
  - `FORMULA_DIFF`: **`0`**, `PROT_OR_CHARGE_DIFF`: **`0`**
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` valid named triples):** **`3,224 / 3,224`** (**`100.00%`**, **`0` mismatches**, `0` new mismatches)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures; `tests/data/iupac/golden/baseline.csv` untouched)
- **Unit Tests (`iupac_namer_test`):** `2,808 passed, 0 failed` (`+40` `WS2_P12` exact + 5-seed determinism cases across all 4 anion families; `13` upgraded Phase 7/8 pins updated)
- **CTest Suite:** `30 / 30` (`100%`, `165.19 sec`)
- **Hygiene & Git:** `753` added non-comment lines in `src/app/`, `0` hardcoded drug names/ChEMBL IDs/SMILES; `HEAD` at `5f3a84b0` (Phase 12 WS1 committed locally, unpushed), WS2 left uncommitted and unpushed.

---

## Verified WS3 (`v146`) & Phase 12 Release Gate Scorecard (Uncommitted on `phase10-iupac`)

- **FDA Batch Coverage (`fda_input.tsv`):** `3,268 / 3,311` (`98.70%`), `GAINED: 0`, `LOST: 0`, `CHANGED_NAMES: 24` (exclusively the `24` organic isotope drugs in FDA)
- **Unmodified OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`):**
  - `EXACT_INCHIKEY`: **`2,964 / 3,268`** (**`90.70%`**, **`+19` exact gains** in WS3, `+21` across Phase 12 from `90.06%`, `0` regressions)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `2` (`0.06%`) — pinned Golden Row 694 (`CHLORDIAZEPOXIDE` x2)
  - `FORMULA_DIFF`: **`0`** (`0.00%`)
  - `OPSIN_PARSE_FAIL`: `301` (`9.21%`, **`0` organic isotope failures remaining**)
    - `249` `ANION_CHARGE_SUFFIX_(n-)` (Golden-pinned standalone charge suffix)
    - `45` `PSEUDOASYMMETRIC_rs` (OPSIN lacks IUPAC `r`/`s` cipher parser)
    - `4` `GOLDEN_INORGANIC_ISOTOPE` (`[18F]fluoride`, `[123I]iodide`, `[131I]iodide`, `[32P]hydrogen phosphate`)
    - `3` `OTHER_INORGANIC` (`monofluorophosphate`, `oxide`, `arsenic trioxide`)
  - `RDKIT_PARSE_ERR`: `0`
- **Stripped-`(n-)` Anion OPSIN 2.8.0 + RDKit Audit (`N = 249`):** **`249 / 249`** (**`100.00%` `EXACT_INCHIKEY`**, `0` `PARSE_FAIL`, `0` `FORMULA_DIFF`, `0` `PROT_OR_CHARGE_DIFF`)
- **Stripped-`r`/`s` Audit (`N = 45`):** `44 / 45` `CONN_MATCH_STEREO_DIFF` (including `FLUCICLOVINE F18` + `TROSPIUM` x2), `1` `PARSE_FAIL` (`LINDANE` due to partial-stereo OPSIN restriction)
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` valid named triples):** **`3,224 / 3,224`** (**`100.00%`**, **`0` mismatches**, `0` new mismatches)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures; `tests/data/iupac/golden/baseline.csv` untouched)
- **Unit Tests (`iupac_namer_test`):** `2,838 passed, 0 failed` (`+30` `WS3_P12` exact + 5-seed determinism cases; `15` upgraded Phase 7/8/9 isotope pins updated)
- **CTest Suite:** `30 / 30` (`100%`, `190.42 sec`)
- **Hygiene & Git:** `441` added non-comment lines in `src/app/`, `0` hardcoded drug names/ChEMBL IDs/SMILES; `HEAD` at `b6ad9031` (Phase 12 WS2 committed locally, unpushed), WS3 left uncommitted and unpushed.
