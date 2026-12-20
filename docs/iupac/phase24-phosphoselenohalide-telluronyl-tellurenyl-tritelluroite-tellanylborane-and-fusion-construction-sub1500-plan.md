# Phase 24 Plan — Phosphoselenohalides/Phosphonothiohalides, Telluronyls, Tellurenyls, Chalcogeno-Oxo Esters, Tritelluroites, Tellanylboranes & Sub-1,500-Line `FusionConstruction.cpp` Extraction

## 1. Starting Baseline (`v179`, `phase10-iupac`)

- **`src/app/IupacNamer.cpp` size:** `336` total lines (`< 1,500` achieved in Phase 22 WS3)
- **`src/app/IupacFusionNamer.cpp` size:** `78` total lines (`< 1,500` achieved in Phase 23 WS3)
- **Next largest non-protected modular target:** `src/app/FusionConstruction.cpp` (`2,594` total lines / `2,343` NCLOC)
- **Modular files (`143` total `.cpp` modules):** `max_ncloc = 466 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` findings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `5,332 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v180`) — Dichalcogenide Partner Valence Guard (`=O`-Drop Bug Fix) + 5 New Functional Classes (`src/app/IupacSpecialtyPhosphohalideTelluronylNamer.cpp`)
0. **Dichalcogenide partner valence guard:**
   - Guard `IupacHeteroatomSystemClassifier.cpp` and `IupacAcyclicSubstituentCollector.cpp` so oxidized or hypervalent partner chalcogens (`-Se(=O)-Se-`, `-Se(=O)2-Se-`, `-Te(=O)-Te-`, `-Te(=O)2-Te-`) are never misclassified as divalent dichalcogenide substituents that drop oxygen atoms.
1. **Achiral `P(=Se)` & `P(=S)` halides (`(RO)2P(=Se)X`, `RO-P(=Se)X2`, `R-P(=S)X2`, `R-P(=Se)X2`, `R2P(=S)X`, `R2P(=Se)X`, `12` cases)**
2. **Organotelluronyl halides & organotelluronamides (`R-Te(=O)2-X`, `R-Te(=O)2-NR'2`, `12` cases via sulfonic acid / sulfonamide proxy)**
3. **Organotellurenyl halides & `S`/`Se`/`Te`-organyl tellurono- and selenono-chalcogenoates (`R-Te-X`, `R-Te(=O)2-SR'`, `R-Te(=O)2-SeR'`, `R-Se(=O)2-SeR'`, `R-Te(=O)2-TeR'`, `12` cases)**
4. **Achiral triorganyl phosphorotritelluroites, arsenotritelluroites & antimonotritelluroites (`P(TeR)3`, `As(TeR)3`, `Sb(TeR)3`, `12` cases)**
5. **Organotellanylboranes & achiral triorganyl tritelluroborates (`R1R2B-TeR'`, `R-B(TeR')2`, `B(TeR)3`, `12` cases)**

### WS2 (`v181`) — 5 New Group-14 Tellurium, Polynuclear Group-14 & Tellurophosphorus/Chalcogenoanhydride Functional Classes
1. Achiral Group-14 (`Si`, `Ge`, `Sn`) tellurols & `(organyltellanyl)`silanes/germanes/stannanes (`R3M-TeH`, `R3M-TeR'`)
2. Achiral `1,1,1,3,3,3`-hexasubstituted disilatelluranes, digermatelluranes & distannatelluranes (`R3M-Te-MR3` for `M in {Si, Ge, Sn}`)
3. Achiral octasubstituted trigermanes & tristannanes (`R3Ge-GeR2-GeR3`, `R3Sn-SnR2-SnR3`; updating superseded `WS2_P20 NEG_TRIGERMANE` to `WS2_P20 NEG_TETRAGERMANE`)
4. Achiral `Te`-organyl phosphorotelluroates, phosphorotellurothioates, phosphoroselenotelluroates & phosphorotetratelluroates (`(RO)2P(=O)TeR'`, `(RO)2P(=S)TeR'`, `(RO)2P(=Se)TeR'`, `P(=Te)(TeR)3`)
5. Achiral Group-15 (`P`, `As`, `Sb`) tellurides & symmetrical organoselenonic/organotelluronic anhydrides (`R3M=Te`, `(R-Se(=O)2)2O`, `(R-Te(=O)2)2O`)

### WS3 (`v182`) — Sub-`1,500`-Line `src/app/FusionConstruction.cpp` Modular Extraction
- Extract `src/app/FusionConstruction.cpp` (`2,594 -> < 1,500` lines) into `<= 470`-NCLOC single-responsibility modules with `<= 6` parameters, preserving `src/app/FusionConstruction.h`, `0` `cppcheck` findings, `0` `HYGIENE_HITS`, and zero corpus/golden regressions.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, `src/app/IupacNamer.cpp` (`336` lines), or `src/app/IupacFusionNamer.cpp` (`78` lines).
- Zero hardcoded drug names, ChEMBL IDs, or SMILES literals anywhere in `src/app/` (including comments).
- Every modular `.cpp` file stays `<= 470` NCLOC, helper functions stay `<= 6` comma-split parameters, and sequential per-file `cppcheck` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (`v180`) Scorecard

- **Git State (`phase10-iupac`):** Phase 23 WS3 (`v179`) committed locally as `68def800` (`6` commits ahead of `origin/phase10-iupac`: `c4778e0f`, `ffb42fd1`, `0abac31a`, `2e9a038a`, `3660a84e`, `68def800`; NOT pushed). Phase 24 WS1 (`v180`) left **uncommitted** across exact `8` files (`6` modified + `2` new). `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, `src/app/IupacNamer.cpp` (`336` lines), and `src/app/IupacFusionNamer.cpp` (`78` lines) untouched.
- **Behavior Added:**
  - Item `0.`: Dichalcogenide partner valence guard in `IupacHeteroatomSystemClassifier.cpp` (`hasDivalentCarbonChalcogenPartner`) and `IupacAcyclicSubstituentCollector.cpp` (`nameDimerChalcogen`), preventing oxidized/hypervalent partner chalcogens (`-Se(=O)-Se-`, `-Se(=O)2-Se-`, `-Te(=O)-Te-`, `-Te(=O)2-Te-`) from being misnamed as divalent dichalcogenides that drop oxygen atoms.
  - `src/app/IupacSpecialtyPhosphohalideTelluronylNamer.cpp`:
    1. Achiral `P(=Se)` & `P(=S)` halides (`(RO)2P(=Se)X`, `RO-P(=Se)X2`, `R-P(=S)X2`, `R-P(=Se)X2`, `R2P(=S)X`, `R2P(=Se)X`, `12` cases)
    2. Organotelluronyl halides & organotelluronamides (`R-Te(=O)2-X`, `R-Te(=O)2-NR'2`, `12` cases via sulfonic acid / sulfonamide proxy)
    3. Organotellurenyl halides & `S`/`Se`/`Te`-organyl tellurono- and selenono-chalcogenoates (`R-Te-X`, `R-Te(=O)2-SR'`, `R-Te(=O)2-SeR'`, `R-Se(=O)2-SeR'`, `R-Te(=O)2-TeR'`, `12` cases)
    4. Achiral triorganyl phosphorotritelluroites, arsenotritelluroites & antimonotritelluroites (`P(TeR)3`, `As(TeR)3`, `Sb(TeR)3`, `12` cases)
    5. Organotellanylboranes & achiral triorganyl tritelluroborates (`R1R2B-TeR'`, `R-B(TeR')2`, `B(TeR)3`, `12` cases)
  - Unit tests (`WS1_P24`): `60` positives x `5` seeds + `6` preservation checks + `10` negative pins = `+136` checks.
- **Static & Modular Audit:**
  - `cppcheck` (sequential per file, `--enable=warning,style,performance,portability --std=c++17 --error-exitcode=1 --suppress=noExplicitConstructor --suppress=useStlAlgorithm`): `0` findings across `IupacSpecialtyPhosphohalideTelluronylNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`, `IupacHeteroatomSystemClassifier.cpp`, `IupacAcyclicSubstituentCollector.cpp`.
  - File sizes (total / NCLOC): `IupacSpecialtyPhosphohalideTelluronylNamer.cpp` `476 / 447`, `IupacSpecialtyFunctionalNamer.cpp` `492 / 452`, `IupacHeteroatomSystemClassifier.cpp` `417 / 384`, `IupacAcyclicSubstituentCollector.cpp` `481 / 464`.
  - `MODULAR_AUDIT (144 files)`: `max_ncloc = 466 <= 470`, `bad_params = []`.
  - `HYGIENE_HITS`: `0`.
  - `IupacNamer.cpp`: `336` total lines.
  - `IupacFusionNamer.cpp`: `78` total lines.
- **Verification Gates:**
  - `WS1_P24 OPSIN EXACT_INCHIKEY`: `60 / 60`.
  - `FDA_3311`: `3,268 / 3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `BEYOND_FDA_132`: `128 / 132` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `iupac_namer_test.exe`: `5,468 passed, 0 failed`.
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
  - `ctest` (excluding golden/namer): `30 / 30` passed (`27 / 27` non-Qt in `28.09s` + `3 / 3` Qt in `1.14s`; `32 / 32` total).

## 5. Verified WS2 (`v181`) Scorecard

- **Git State (`phase10-iupac`):** Phase 24 WS1 (`v180`) committed locally as `a0c832c9` (`7` commits ahead of `origin/phase10-iupac`: `c4778e0f`, `ffb42fd1`, `0abac31a`, `2e9a038a`, `3660a84e`, `68def800`, `a0c832c9`; NOT pushed). Phase 24 WS2 (`v181`) left **uncommitted** across exact `8` files (`7` modified + `1` new). `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, `src/app/IupacNamer.cpp` (`336` lines), and `src/app/IupacFusionNamer.cpp` (`78` lines) untouched.
- **Behavior Added:**
  - Extended `src/app/IupacSpecialtySiliconSeleniumNamer.cpp` (`silanetellurol`, `disilatellurane`, `tryNameMonoOrganotellanylSilane` hook) and `src/app/IupacSpecialtyGroup14AmineChalcogenNamer.cpp` (`germanetellurol`/`stannanetellurol`, `(organyltellanyl)` germanes/stannanes, `digermatellurane`/`distannatellurane`).
  - `src/app/IupacSpecialtyTelluroPhosphorusPolynuclearNamer.cpp`:
    1. Achiral `(organyltellanyl)`silanes (`R3Si-TeR'`)
    2. Achiral octasubstituted trigermanes & tristannanes (`R3Ge-GeR2-GeR3`, `R3Sn-SnR2-SnR3`, `12` cases)
    3. Achiral `Te`-organyl phosphorotelluroates, phosphorotellurothioates, phosphoroselenotelluroates & phosphorotetratelluroates (`12` cases)
    4. Achiral Group-15 (`P`, `As`, `Sb`) tellurides (`R3M=Te`, `6` cases)
    5. Symmetrical organoselenonic & organotelluronic anhydrides (`(R-Se(=O)2)2O`, `(R-Te(=O)2)2O`, `6` cases via half sulfonic acid proxy)
  - Unit tests (`WS2_P24`): `60` positives x `5` seeds + `6` preservation checks + `10` negative pins = `+136` net checks. Superseded `WS2_P20 NEG_TRIGERMANE` updated to `WS2_P20 NEG_TETRAGERMANE`.
- **Static & Modular Audit:**
  - `cppcheck` (sequential per file, `--enable=warning,style,performance,portability --std=c++17 --error-exitcode=1 --suppress=noExplicitConstructor --suppress=useStlAlgorithm`): `0` findings across `IupacSpecialtyTelluroPhosphorusPolynuclearNamer.cpp`, `IupacSpecialtySiliconSeleniumNamer.cpp`, `IupacSpecialtyGroup14AmineChalcogenNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`.
  - File sizes (total / NCLOC): `IupacSpecialtyTelluroPhosphorusPolynuclearNamer.cpp` `433 / 404`, `IupacSpecialtySiliconSeleniumNamer.cpp` `478 / 439`, `IupacSpecialtyGroup14AmineChalcogenNamer.cpp` `391 / 366`, `IupacSpecialtyFunctionalNamer.cpp` `493 / 453`.
  - `MODULAR_AUDIT (145 files)`: `max_ncloc = 466 <= 470`, `bad_params = []`.
  - `HYGIENE_HITS`: `0`.
  - `IupacNamer.cpp`: `336` total lines.
  - `IupacFusionNamer.cpp`: `78` total lines.
- **Verification Gates:**
  - `WS2_P24 OPSIN EXACT_INCHIKEY`: `60 / 60`.
  - `FDA_3311`: `3,268 / 3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `BEYOND_FDA_132`: `128 / 132` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `iupac_namer_test.exe`: `5,604 passed, 0 failed`.
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
  - `ctest` (excluding golden/namer): `30 / 30` passed (`27 / 27` non-Qt in `52.81s` + `3 / 3` Qt in `1.88s`; `32 / 32` total).

## 6. Verified WS3 (`v182`) Scorecard

- **Git State (`phase10-iupac`):** Phase 24 WS2 (`v181`) committed locally as `3701e8a5` (`8` commits ahead of `origin/phase10-iupac`: `c4778e0f`, `ffb42fd1`, `0abac31a`, `2e9a038a`, `3660a84e`, `68def800`, `a0c832c9`, `3701e8a5`; NOT pushed). Phase 24 WS3 (`v182`) left **uncommitted** across exact `13` files (`4` modified + `9` new). Protected files (`tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, `src/app/IupacNamer.cpp` `336` lines, `src/app/IupacFusionNamer.cpp` `78` lines, and `src/app/FusionConstruction.h` `127` lines) untouched.
- **Extraction (Zero Behavioral Change):**
  - `src/app/FusionConstruction.cpp` reduced from `2,594` lines (`2,343` NCLOC) to `64` lines (`53` NCLOC, `< 1,500`) as a thin public forwarding facade implementing the `10` public functions declared in `src/app/FusionConstruction.h`.
  - Added `src/app/FusionConstructionInternal.h` (`namespace fusion_construction_internal`, comma-free type aliases) and `8` modular `.cpp` files (total / NCLOC):
    - `src/app/FusionConstructionClassifyAndTree.cpp`: `382 / 358`
    - `src/app/FusionConstructionDecomposeAndMerge.cpp`: `308 / 281`
    - `src/app/FusionConstructionNumberingAndScore.cpp`: `411 / 375`
    - `src/app/FusionConstructionDescriptor.cpp`: `136 / 116`
    - `src/app/FusionConstructionNameSearch.cpp`: `138 / 122`
    - `src/app/FusionConstructionNameAssemble.cpp`: `311 / 283`
    - `src/app/FusionConstructionSkeletalFallback.cpp`: `238 / 214`
    - `src/app/FusionConstructionBridgedFallback.cpp`: `276 / 251`
  - Preserved both parent predicates (`fcIsCoParent` vs `fcIsTreeParent`), replaced `stlFindInsert` patterns with `try_emplace(key, 0)` + conditional increment, and narrowed `z` scope in `FusionConstructionSkeletalFallback.cpp`.
  - Unit tests (`WS3_P24`): `30` polycyclic fusion positives x `5` seeds + `4` negative pins = `+64` net checks.
- **Static & Modular Audit:**
  - `cppcheck` (sequential per file, `--enable=warning,performance,portability,style --inline-suppr --suppress=missingIncludeSystem --suppress=missingInclude --suppress=unusedFunction --suppress=unmatchedSuppression --suppress=useStlAlgorithm --suppress=cstyleCast --suppress=normalCheckLevelMaxBranches`): `0` new findings across all `9` `FusionConstruction*.cpp` files (only pre-existing `NamingTypes.h` `noExplicitConstructor` lines `16/25/34/48`).
  - `MODULAR_AUDIT (154 files)`: `max_ncloc = 466 <= 470`, `bad_params = []`.
  - `HYGIENE_HITS`: `0`.
  - `IupacNamer.cpp`: `336` total lines.
  - `IupacFusionNamer.cpp`: `78` total lines.
  - `FusionConstruction.cpp`: `64` total lines (`53` NCLOC).
- **Verification Gates:**
  - `WS3_P24 OPSIN EXACT_INCHIKEY`: `30 / 30`.
  - `FDA_3311`: `3,268 / 3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `BEYOND_FDA_132`: `128 / 132` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `fusion_construction_test.exe`: `0` failed.
  - `iupac_namer_test.exe`: `5,668 passed, 0 failed` (rebuilt explicitly via `--target iupac_namer_test`).
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
  - `ctest` (excluding golden/namer): `30 / 30` passed (`27 / 27` non-Qt in `23.62s` + `3 / 3` Qt in `0.95s`; `32 / 32` total).
