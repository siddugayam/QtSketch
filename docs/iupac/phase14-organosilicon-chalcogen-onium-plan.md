# Phase 14 Master Plan: Organosilicon, Chalcogen/Sulfur Bioisosteres, Onium Cations, and Modular Extraction

## 1. Starting Baseline (`v149`, commit `76c1447f` on `phase10-iupac`)

- **Beyond-FDA 132-Molecule Stress Corpus:** `118/132` named (`89.4%`), `116/118` (`98.3%`) unmodified OPSIN 2.8.0 + RDKit `EXACT_INCHIKEY`, `132/132` (`100.0%`) 3-seed permutation determinism.
- **Refused Breakdown (`14` remaining):**
  - `4` Golden-pinned `false` (explicitly out-of-scope / DO NOT TOUCH): `CARBAMATE_N_DI` (Row 581), `ALLENE_ACID` (Row 325), `C13_ACETIC` & `C11_RACLOPRIDE_CORE` (Row 1112).
  - `10` Golden-compatible non-FDA targets with zero FDA collisions and zero negative unit-test guards.
- **Unit & Golden Suites:** `2,896/2,896` `iupac_namer_test` passed; `809/809` Golden passed (`3,121` seeds verified); `3,311/3,311` FDA audit preserved (`2,964/3,268` unmodified OPSIN exact, `249/249` stripped-`(n-)` anion exact); `3,224/3,224` 3-seed FDA determinism; `30/30` CTest.

## 2. Workstream Breakdown

### WS1 (`v150`) — Charged Onium Cations & Chalcogen/Sulfur Bioisosteres (`+5` -> `123/132` named)
1. **Acyclic Organophosphonium (`[P+]R1R2R3R4`) & Non-Ring Organosulfonium (`[S+]R1R2R3`):**
   - `tryNameAcyclicPhosphoniumOrSulfonium` in `src/app/IupacNamer.cpp`, invoked right after `tryNameExocyclicIminiumOrSulfonium`, pairing seamlessly with `MAIN + HALIDE` and `tryNameGeneralOrganicSalt`.
   - Handles `[P+]` (degree 4, `"phosphanium"`) and non-ring `[S+]` (degree 3, `"sulfanium"`), including terminal `-((CH2)n-C(=O)OH)` carboxyalkyl arms (e.g., `(carboxymethyl)dimethylsulfanium iodide`, `(2-carboxyethyl)dimethylsulfanium iodide`).
   - Targets: `PHOSPHONIUM_BR`, `SULFONIUM_I`.
2. **Pentafluoro-λ⁶-sulfanyl (`-SF5`) Substituent:**
   - `isPentafluorosulfanylSulfur` in `src/app/IupacNamer.cpp` hooked into Section 5 sulfur whitelist, `nameSubstituentSubtree`, `nameBranchGraph`, and Section 6 acyclic substituent scan -> `"(pentafluoro-lambda6-sulfanyl)"`.
   - Target: `SF5_BENZENE` (and `4-(pentafluoro-lambda6-sulfanyl)benzoic acid`).
3. **Two-Ring / Diaryl Dichalcogenides (`R1-S-S-R2`, `R1-Se-Se-R2`, `R1-Te-Te-R2`):**
   - Section 4 handler guarded by `ringCount >= 2` and both branches ring-bearing (`b0HasRing && b1HasRing`), `!molHasStereoOrCisTrans(mol)`, acyclic `X-X` pair, and disjoint C/halogen-only branches (`1,2-diphenyldiselane`, `1,2-diphenyldisulfane`, `1,2-bis(4-methylphenyl)diselane`, `1-(4-fluorophenyl)-2-phenyldiselane`). Preserves Golden Row 404 (`C[Se][Se]C`), mono-aryl alkyl disulfides (`c1ccccc1SSC` -> `methyldisulfanylbenzene`), and FDA cyclic/heteroatom disulfides.
   - Target: `DIPHENYL_DISELENIDE`.
4. **Sulfoximines (`R1-S(=O)(=NH)-R2`):**
   - Section 4 handler guarded by `!molHasStereoOrCisTrans(mol)`, unique non-ring tetracoordinate `S(=O)(=NH)` bonded to two C/halogen-only branches (`imino(methyl)(phenyl)-lambda6-sulfanone`, `iminodiphenyl-lambda6-sulfanone`). Chiral `[S@]`/`[S@@]` remains safely refused.
   - Target: `SULFONIMIDAMIDE` (`CS(=O)(=N)c1ccccc1`).

### WS2 (`v151`) — Organosilicon (`Z=14`) + Thioureas & Cyanamides (`+5` -> `128/132` named, `100%` Golden-compatible non-FDA)
- **Organosilicon:** `TMS_ALKYNE`, `TBDMS_ETHER`, `SILANOL`.
- **Thioureas & Cyanamides:** `THIOUREA_ASYM`, `CYANAMIDE_AR`.

### WS3 (`v152`) — Deeper `IupacNamer.cpp` Modular Extraction (`<40,000` lines) + Phase 14 Final Verification Gate
- Continue extracting cohesive pure helpers / domain sub-namers out of `src/app/IupacNamer.cpp` to reduce file size below `40,000` lines.
- Full release verification gate across unit, golden, FDA, and Beyond-FDA suites.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv`.
- Zero hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/`.
- `0` FDA regressions (`3,311/3,311`), `809/809` Golden (`0` pin mismatches), `3,224/3,224` 3-seed FDA determinism, `30/30` CTest.

## 4. Phase 14 WS1 (`v150`) Verification Scorecard (Uncommitted Working Tree)

- **Build (`cmake --build build --target all smiles_driver_v72 -j4`):** exit `0` (`0` warnings/errors).
- **Beyond-FDA 132-Molecule Corpus (`beyond_fda_v150_out.tsv` vs `beyond_fda_v149_out.tsv`):**
  - Named: **`123/132` (`93.2%`, `+5` gains, `0` lost, `0` changed)**:
    - `PHOSPHONIUM_BR`: `triphenyl(propyl)phosphanium bromide`
    - `SULFONIUM_I`: `(carboxymethyl)dimethylsulfanium iodide`
    - `SF5_BENZENE`: `(pentafluoro-lambda6-sulfanyl)benzene`
    - `DIPHENYL_DISELENIDE`: `1,2-diphenyldiselane`
    - `SULFONIMIDAMIDE`: `imino(methyl)(phenyl)-lambda6-sulfanone`
  - Unmodified OPSIN 2.8.0 + RDKit InChIKey: **`121/123` (`98.4%` `EXACT_INCHIKEY`, `+5` gains, `0` regressions)** (only `TROPYL_ALCOHOL` and `CIS_CYCLOBUTANE` are unparseable by OPSIN due to OPSIN's `1s/3s` pseudoasymmetry limitation).
  - 3-Seed Beyond-FDA Determinism (`beyond_fda_v150_det_out.tsv`): **`132/132` (`100.0%`, `0` mismatches across `396` rows)**.
  - Remaining `9` refused: `4` Golden-pinned `false` (`CARBAMATE_N_DI`, `C13_ACETIC`, `C11_RACLOPRIDE_CORE`, `ALLENE_ACID`) + `5` WS2 targets (`TMS_ALKYNE`, `TBDMS_ETHER`, `SILANOL`, `THIOUREA_ASYM`, `CYANAMIDE_AR`).
- **Unit Tests (`iupac_namer_test.exe`):** **`2,925 passed, 0 failed`** (`+29` `WS1_P14` tests: `14` exact + `14` 5-seed permutation determinism + `1` chiral sulfoximine negative guard).
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `0` pre-existing failures); `tests/data/iupac/golden/baseline.csv` untouched.
- **FDA `3,311` Audit (`v150_audit.tsv` vs `v146_audit.tsv`):** **`3,311/3,311` identical (`DIFFS: 0`, `GAINED=0`, `LOST=0`)**.
- **3-Seed FDA Determinism (`v150_det_out.txt`):** **`3,224/3,224` (`100.00%`, `0` mismatches across `9,672` rows)**.
- **CTest Suite:** **`30/30` passed (`100%`, `203.19s`)**.
- **Code Hygiene:** `git diff src/app/` = `552` added lines in `src/app/IupacNamer.cpp`, `0` hardcoded drugs/ChEMBL/SMILES.

## 5. Phase 14 WS2 (`v151`) Verification Scorecard (Uncommitted Working Tree)

- **Build (`cmake --build build --target all smiles_driver_v72 -j4`):** exit `0` (`0` warnings/errors).
- **Beyond-FDA 132-Molecule Corpus (`beyond_fda_v151_out_r2.tsv` vs `beyond_fda_v150_out.tsv`):**
  - Named: **`128/132` (`97.0%`, `+5` gains, `0` lost, `0` changed; `100%` of Golden-compatible non-FDA targets):**
    - `TMS_ALKYNE`: `trimethyl(2-phenylethynyl)silane`
    - `TBDMS_ETHER`: `(1,1-dimethylethyl)dimethyl[(phenylmethyl)oxy]silane`
    - `SILANOL`: `dimethyl(phenyl)silanol`
    - `THIOUREA_ASYM`: `N'-(4-chlorophenyl)-N-ethyl-N-methylthiourea`
    - `CYANAMIDE_AR`: `(4-chlorophenyl)cyanamide`
  - Unmodified OPSIN 2.8.0 + RDKit InChIKey: **`126/128` (`98.4%` `EXACT_INCHIKEY`, `+5` gains, `0` regressions)** (only `TROPYL_ALCOHOL` and `CIS_CYCLOBUTANE` remain unparseable by OPSIN due to OPSIN's `1s/3s` pseudoasymmetry limitation).
  - 3-Seed Beyond-FDA Determinism (`beyond_fda_v151_det_out_r2.tsv`): **`132/132` (`100.0%`, `0` mismatches across `396` rows)**.
  - Remaining `4` refused: ALL `4` Golden-pinned `false` (`CARBAMATE_N_DI`, `C13_ACETIC`, `C11_RACLOPRIDE_CORE`, `ALLENE_ACID`).
- **Unit Tests (`iupac_namer_test.exe`):** **`2,961 passed, 0 failed`** (`+36` `WS2_P14` tests: `17` exact + `17` 5-seed permutation determinism + `2` negative guards for `O=[Si]=O` inorganic silicate refusal and chiral silane refusal).
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `0` pre-existing failures); `tests/data/iupac/golden/baseline.csv` untouched.
- **FDA `3,311` Audit (`v151_audit_r2.tsv` vs `v146_audit.tsv`):** **`3,311/3,311` identical (`DIFFS: 0`, `GAINED=0`, `LOST=0`)**, including all `4` inorganic silicates (`MAGNESIUM TRISILICATE`, `TRISILICATE`, `TALC`, `TALC ANHYDROUS`).
- **3-Seed FDA Determinism (`v151_det_out.txt`):** **`3,224/3,224` (`100.00%`, `0` mismatches across `9,672` rows)**.
- **CTest Suite:** **`30/30` passed (`100%`, `194.71s`)**.
- **Code Hygiene:** `git diff src/app/` = `422` added lines in `src/app/IupacNamer.cpp`, `0` hardcoded drugs/ChEMBL/SMILES.

## 6. Phase 14 WS3 (`v152`) Modular Extraction & Phase 14 Completion Scorecard (Uncommitted Working Tree)

- **Extracted Modules & Line Counts (`-7,871` lines removed from `IupacNamer.cpp`):**
  - `src/app/IupacNamer.cpp`: **`45,243 -> 37,372` lines** (`<40,000` target met).
  - `src/app/IupacRingClassifier.h` (`79` lines) / `src/app/IupacRingClassifier.cpp` (`1,969` lines): monocyclic heterocycle & fusion-component classification, ring seniority, Hantzsch-Widman stem assembly, hydrogenation candidate enumeration.
  - `src/app/IupacFusionNamer.h` (`112` lines) / `src/app/IupacFusionNamer.cpp` (`5,824` lines): Phase 31 benzo-fusion, two-ring hetero-fusion, linear-chain fusion, branching fusion, stereo map helper, and 3 forwarding bridges (`iupacMolHasStereoOrCisTrans`, `iupacProcessDoubleBondStereo`, `iupacNameFusedRingSubstituent`).
  - `src/app/NameAssembly.h` (`146` lines) / `src/app/NameAssembly.cpp` (`410` lines): `+3` pure helpers (`locantLess`, `isEntirelyBracketEnclosed`, `joinLocantsAndSubstituent`).
  - `src/app/NamingTypes.h` (`106` lines): shared `struct StereoResult`.
  - `CMakeLists.txt`: added `IupacRingClassifier.{h,cpp}` and `IupacFusionNamer.{h,cpp}` to `IUPAC_NAMING_SOURCES` (shared by both `-O2` `iupac_naming`/`sketch` and `iupac_naming_dev`).
- **Build (`cmake --build build --target all smiles_driver_v72 -j4`):** exit `0` (`0` warnings/errors).
- **Unit Tests (`iupac_namer_test.exe`):** **`2,969 passed, 0 failed`** (`+8` `WS3_P14` direct extracted-API checks).
- **Beyond-FDA 132-Molecule Corpus (`beyond_fda_v152_out.tsv` vs `beyond_fda_v151_out_r2.tsv`):** **`132/132` BYTE-IDENTICAL** (`128/132` named = `97.0%`, `100%` of Golden-compatible non-FDA targets; `126/128` = `98.4%` unmodified OPSIN 2.8.0 `EXACT_INCHIKEY` preserved; `132/132` 3-seed determinism = `0` mismatches across `396` rows).
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `0` pre-existing failures); `tests/data/iupac/golden/baseline.csv` untouched.
- **FDA `3,311` Audit (`v152_audit.tsv` vs `v146_audit.tsv`):** **`3,311/3,311` identical (`DIFFS: 0`, `GAINED=0`, `LOST=0`)**.
- **3-Seed FDA Determinism (`v152_det_out.txt`):** **`3,224/3,224` (`100.00%`, `0` mismatches across `9,672` rows)**.
- **CTest Suite:** **`30/30` passed (`100%`, `187.45s`, `iupac_namer_test` runtime `153.39s`)**.
- **Phase 14 Cumulative Totals (WS1–WS3):** Beyond-FDA `118/132 -> 128/132` (`+10` new targets, `100%` Golden-compatible non-FDA), unit tests `2,896 -> 2,969` (`+73`), `IupacNamer.cpp` `44,269 -> 37,372` lines, `0` FDA/Golden regressions, `0` hardcoded drug/ChEMBL/SMILES hygiene hits.



