# Phase 22 Plan — Pnictogen Amines, Chalcogenoboranes, Group-14 Amines/Chalcogenols & Sub-1,500-Line Final Extraction

## 1. Starting Baseline (`v173`, `phase10-iupac`, commit `b93edd65`)

- **`src/app/IupacNamer.cpp` size:** `3,522` total lines (`16` core monocyclic/acyclic/multi-component modules extracted in Phase 21 WS3, `1,478` lines below `5,000`)
- **Modular files (`117` total `.cpp` modules):** `max_ncloc = 466 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` findings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `4,658 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v174`) — 5 New Functional Classes (`src/app/IupacSpecialtyPnictogenAmineChalcogenoboraneNamer.cpp`)
1. **Achiral `P(III)` phosphanamines & phosphanediamines (`R2P-NR'2`, `R-P(NR'2)2`):**
   - Require `1` or `2` acyclic trivalent `-NR'2` arms + `2` or `1` `P-C` arms (leaving `3` `-NR'2` arms to `phosphorous triamide`).
   - Enforce achirality (`cWords[0] == cWords[1]` for monoamine; `nArms[0] == nArms[1]` for diamine) and emit `N` locants before `1` locants within each substituent group.
2. **Achiral `As(III)` arsanamines, arsanediamines & arsanetriamines (`R2As-NR'2`, `R-As(NR'2)2`, `As(NR'2)3`):**
   - Require `1..3` acyclic trivalent `-NR'2` arms; enforce achirality (`<= 2` distinct `-NR'2` arms for triamines) and reject 3-distinct-ligand chiral `As(III)` centers.
3. **Organothioboranes, organoselanylboranes & triorganyl triselenoborates (`R1R2B-SR'`, `R-B(SR')2`, `R1R2B-SeR'`, `R-B(SeR')2`, `B(SeR)3`):**
   - Format organochalcogenoboranes as `borane` with `bis(...)` on multiplied chalcogenyl arms; format `B(SeR)3` as `<esters> triselenoborate` while preserving `B(SR)3` (`trithioborate`).
4. **Achiral triorganyl arsenotrithioites, antimonotrithioites & phosphorotriselenoites (`As(SR)3`, `Sb(SR)3`, `P(SeR)3`):**
   - Enforce `<= 2` distinct ester arms and emit `arsenotrithioite`, `antimonotrithioite`, or `phosphorotriselenoite`, preserving `P(SR)3` (`phosphorotrithioite`).
5. **Achiral `O`/`Se`/`S` phosphoroselenothioates, phosphorotetraselenoates & stibane sulfides/selenides (`(RO)2P(=S)SeR'`, `(RO)2P(=Se)SR'`, `(RSe)3P=Se`, `R3Sb=S`, `R3Sb=Se`):**
   - Enforce achirality on `P(V)`/`Sb(V)` centers; preserve `R3Sb=O` (`stibane oxide`) and `(RO)3P=Se` (`phosphoroselenoate`).

### WS2 (`v175`) — 5 New Group-14 (`Si`, `Ge`, `Sn`) & Organoselenium Functional Classes (`src/app/IupacSpecialtyGroup14AmineChalcogenNamer.cpp` + `src/app/IupacSpecialtySiliconSeleniumNamer.cpp`)
1. **Achiral germanamines & stannanamines (`R3Ge-NR'2`, `R3Sn-NR'2`)**
2. **Achiral digermazanes & distannazanes (`R3Ge-NR'-GeR3`, `R3Sn-NR'-SnR3`, optional `2-<R'>` on bridge `N`)**
3. **Achiral disilaselenanes, digermaselenanes & distannaselenanes (`R3M-Se-MR3` for `M in {Si, Ge, Sn}`)**
4. **Achiral silanethiols/silaneselenols, germanethiols/germaneselenols & stannanethiols/stannaneselenols (`R3M-SH`, `R3M-SeH` for `M in {Si, Ge, Sn}`)**
5. **Achiral `(organylsulfanyl)`/`(organylselanyl)` germanes & stannanes + `S`-organyl selenonothioates (`R3M-SR'`, `R3M-SeR'`, `R-Se(=O)2-SR'`)**

### WS3 (`v176`) — Sub-`1,500`-Line `IupacNamer.cpp` Final Thin-Orchestrator Modular Extraction
- Extract remaining inline blocks in `src/app/IupacNamer.cpp` (`L1..750` bridge/state shims, `L802..1680` graph construction/preflight/isotope/CIP cache, `L2415..3380` ring-substituent discovery & pre-scan) into `<= 470` NCLOC modules with `<= 6` parameters, `0` `cppcheck` findings, `0` hygiene hits, and zero behavioral regressions (`3,522 -> < 1,500` lines).

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Zero hardcoded drug names, ChEMBL IDs, or SMILES literals anywhere in `src/app/` (including comments).
- Every modular `.cpp` file stays `<= 470` NCLOC, helper functions stay `<= 6` parameters, and `cppcheck --enable=warning,style,performance` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (v174) Scorecard

- **Git state:** Phase 21 WS3 (`v173`) committed at `b93edd65` and pushed (`67ca7d94..b93edd65`) to `origin/phase10-iupac`; Phase 22 WS1 (`v174`) verified across `6` files (`4` modified: `CMakeLists.txt`, `src/app/IupacSpecialtyFunctionalNamer.cpp`, `src/app/IupacSpecialtyInternal.h`, `tests/iupac_namer_test.cpp` + `2` new: `docs/iupac/phase22-pnictogen-amine-chalcogenoborane-group14-chalcogen-and-sub1500-plan.md`, `src/app/IupacSpecialtyPnictogenAmineChalcogenoboraneNamer.cpp`; left **uncommitted** in working tree; `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, and `src/app/IupacNamer.cpp` untouched).
- **Functional classes added (`5` families, `60` OPSIN-verified positive cases x `5` seeds + `5` preservation checks + `10` negative pins = `+135` new checks):**
  1. Achiral `P(III)` phosphanamines & phosphanediamines (`R2P-NR'2`, `R-P(NR'2)2`, `12` cases; preserving `NP(N)N` `phosphorous triamide`)
  2. Achiral `As(III)` arsanamines, arsanediamines & arsanetriamines (`R2As-NR'2`, `R-As(NR'2)2`, `As(NR'2)3`, `12` cases; rejecting chiral `As(III)` centers)
  3. Organothioboranes, organoselanylboranes & triorganyl triselenoborates (`R1R2B-SR'`, `R-B(SR')2`, `R1R2B-SeR'`, `R-B(SeR')2`, `B(SeR)3`, `12` cases; preserving `B(SR)3` `trithioborate`)
  4. Achiral triorganyl arsenotrithioites, antimonotrithioites & phosphorotriselenoites (`As(SR)3`, `Sb(SR)3`, `P(SeR)3`, `12` cases; preserving `P(SR)3` `phosphorotrithioite`)
  5. Achiral `O`/`Se`/`S` phosphoroselenothioates, phosphorotetraselenoates & stibane sulfides/selenides (`(RO)2P(=S)SeR'`, `(RO)2P(=Se)SR'`, `(RSe)3P=Se`, `R3Sb=S`, `R3Sb=Se`, `12` cases; preserving `R3Sb=O` `stibane oxide` and `(RO)3P=Se` `phosphoroselenoate`)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtyPnictogenAmineChalcogenoboraneNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings (`1.5s`, `2.0s`, `rc=0`)
  - `IupacSpecialtyPnictogenAmineChalcogenoboraneNamer.cpp`: `406` lines (`387` NCLOC `<= 440`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `488` lines (`448` NCLOC `<= 470`)
  - `MODULAR_AUDIT (118 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0` (raw text incl. comments on both touched WS1 files)
  - `IupacNamer.cpp`: `3,522` lines (`< 5,000`, untouched)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,793 passed, 0 failed` (`+135` `WS1_P22` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `28.11s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS1_P22`): `60/60` exact match
  - `FDA 3,311` corpus (`v173_audit.tsv -> v174_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v173_out.tsv -> beyond_fda_v174_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 5. Verified WS2 (v175) Scorecard

- **Git state:** Phase 22 WS1 (`v174`) committed locally at `c4778e0f` on `phase10-iupac` (not pushed); Phase 22 WS2 (`v175`) verified across `7` files (`6` modified: `CMakeLists.txt`, `docs/iupac/phase22-pnictogen-amine-chalcogenoborane-group14-chalcogen-and-sub1500-plan.md`, `src/app/IupacSpecialtyFunctionalNamer.cpp`, `src/app/IupacSpecialtyInternal.h`, `src/app/IupacSpecialtySiliconSeleniumNamer.cpp`, `tests/iupac_namer_test.cpp` + `1` new: `src/app/IupacSpecialtyGroup14AmineChalcogenNamer.cpp`; left **uncommitted** in working tree; `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, and `src/app/IupacNamer.cpp` untouched).
- **Functional classes added (`5` families, `60` OPSIN-verified positive cases x `5` seeds + `5` preservation checks + `10` negative pins = `+135` new checks):**
  1. Achiral germanamines & stannanamines (`R3Ge-NR'2`, `R3Sn-NR'2`, `12` cases; `N` locants before `1`; preserving `N,N,1,1,1-pentamethylsilanamine`)
  2. Achiral digermazanes & distannazanes (`R3Ge-NR'-GeR3`, `R3Sn-NR'-SnR3`, optional `2-<R'>` on bridge `N`, `12` cases; rejecting mixed `Ge`/`Sn` and chiral ends; preserving `1,1,1-trimethyl-N-(trimethylsilyl)silanamine`)
  3. Achiral disilaselenanes, digermaselenanes & distannaselenanes (`R3M-Se-MR3` for `M in {Si, Ge, Sn}`, `12` cases; rejecting mixed `Ge`/`Sn` and chiral ends; preserving `disilathiane` and `digermoxane`)
  4. Achiral silanethiols/selenols, germanethiols/selenols & stannanethiols/selenols (`R3M-SH`, `R3M-SeH` for `M in {Si, Ge, Sn}`, `12` cases; rejecting chiral centers)
  5. Achiral `(organylsulfanyl)`/`(organylselanyl)` germanes & stannanes + `S`-organyl selenonothioates (`R3M-SR'`, `R3M-SeR'`, `R-Se(=O)2-SR'`, `12` cases; preserving `methaneselenonic acid`)
- **Static analysis & modularity:**
  - `cppcheck` (sequential per file, `0` findings, `rc=0`):
    - `IupacSpecialtyGroup14AmineChalcogenNamer.cpp`: `0` findings (`--enable=warning,style,performance,portability`)
    - `IupacSpecialtySiliconSeleniumNamer.cpp`: `0` findings (`--enable=warning,style,performance,portability`)
    - `IupacSpecialtyFunctionalNamer.cpp`: `0` findings (`--enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h`)
  - `IupacSpecialtyGroup14AmineChalcogenNamer.cpp`: `392` lines (`367` NCLOC `<= 430`)
  - `IupacSpecialtySiliconSeleniumNamer.cpp`: `473` lines (`434` NCLOC `<= 470`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `489` lines (`449` NCLOC `<= 470`)
  - `MODULAR_AUDIT (119 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0` (raw text incl. comments on all 3 touched WS2 `.cpp` files)
  - `IupacNamer.cpp`: `3,522` lines (`< 5,000`, untouched)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,928 passed, 0 failed` (`+135` `WS2_P22` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `7.69s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS2_P22`): `60/60` exact match
  - `FDA 3,311` corpus (`v174_audit.tsv -> v175_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v174_out.tsv -> beyond_fda_v175_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 6. Verified WS3 (v176) Scorecard

- **Git state:** Phase 22 WS2 (`v175`) committed locally at `ffb42fd1` on `phase10-iupac` (not pushed); Phase 22 WS3 (`v176`) verified across `12` files (`5` modified: `CMakeLists.txt`, `docs/iupac/phase22-pnictogen-amine-chalcogenoborane-group14-chalcogen-and-sub1500-plan.md`, `src/app/IupacCoreInternal.h`, `src/app/IupacNamer.cpp`, `tests/iupac_namer_test.cpp` + `7` new: `src/app/IupacRuntimeBridgeAndState.cpp`, `src/app/IupacEarlyChargeNOxidePreflight.cpp`, `src/app/IupacGraphBuildAndIsotopePreflight.cpp`, `src/app/IupacEarlyParentsAndBiRingAssembly.cpp`, `src/app/IupacHeteroatomSystemClassifier.cpp`, `src/app/IupacMonoRingSubstituentScan.cpp`, `src/app/IupacRingSubDemotionAndPolyScan.cpp`; left **uncommitted** in working tree; `tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Thin-orchestrator reduction (`src/app/IupacNamer.cpp`):** `3,522 -> 336` total lines (`< 1,500` target by `1,164` lines; down from `8,892` originally). Retained only the `15` active multi-arg (`> 6`-param) legacy bridge shims, `IupacNamer::generateName`, `IupacNamer::generateNameWithAtomLocants`, and the linear `IupacNamer::generateNameImpl` orchestrator; removed `12` dead `0`-caller wrappers and `3` unused local lambdas.
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (sequential per file, `0` findings, `rc=0` on all `8` files):
    - `IupacRuntimeBridgeAndState.cpp`: `317` lines (`261` NCLOC)
    - `IupacEarlyChargeNOxidePreflight.cpp`: `355` lines (`323` NCLOC)
    - `IupacGraphBuildAndIsotopePreflight.cpp`: `369` lines (`332` NCLOC)
    - `IupacEarlyParentsAndBiRingAssembly.cpp`: `301` lines (`275` NCLOC) — fixed `1` `[danglingTemporaryLifetime]` (`emptyStereo` local for `SubstituentContext`)
    - `IupacHeteroatomSystemClassifier.cpp`: `401` lines (`369` NCLOC)
    - `IupacMonoRingSubstituentScan.cpp`: `443` lines (`416` NCLOC)
    - `IupacRingSubDemotionAndPolyScan.cpp`: `464` lines (`428` NCLOC)
    - `IupacNamer.cpp`: `336` lines
  - `MODULAR_AUDIT (126 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0` (raw text incl. comments across all `7` new `.cpp` files and `IupacCoreInternal.h`; stripped drug names and SMILES literals from extracted comments)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,984 passed, 0 failed` (`+56` `WS3_P22` checks: `25` OPSIN-verified positives x `5` seeds + `1` preservation check + `5` negative pins)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `7.71s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS3_P22`): `25/25` exact match
  - `FDA 3,311` corpus (`v175_audit.tsv -> v176_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v175_out.tsv -> beyond_fda_v176_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)
- **Follow-up note (pre-existing, out of WS3 pure-refactor scope):**
  - Bare symmetric pyrazine `N`-oxide (`[O-][n+]1ccncc1`) exhibits a pre-existing tiebreak non-determinism between `pyrazine 1-oxide` and `pyrazine 4-oxide` under atom-order permutation because its two symmetric `N` atoms tie during `pyrazine` numbering (`IupacMonocyclicSubCollectAndStem.cpp:191`). `WS3_P22` exercises `iupacRecordMonoNOxideParentLocant` deterministically via asymmetric `2-methylpyrazine 1-oxide` (`Cc1cncc[n+]1[O-]`, `5/5` seeds, OPSIN exact InChIKey match).
