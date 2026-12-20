# Phase 23 Plan — Stibanamines, Germanols/Stannanols, Digermanes/Distannanes, Germyl/Stannyl Esters, Arseno/Antimonotriselenoites, Symmetric N-Oxide Determinism & Sub-1,500-Line `IupacFusionNamer.cpp` Extraction

## 1. Starting Baseline (`v176`, `phase10-iupac`)

- **`src/app/IupacNamer.cpp` size:** `336` total lines (down from `8,892` originally; `< 1,500` achieved in Phase 22 WS3)
- **Next largest modular target:** `src/app/IupacFusionNamer.cpp` (`5,805` total lines / `4,861` NCLOC)
- **Modular files (`126` total `.cpp` modules):** `max_ncloc = 466 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` findings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `4,984 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v177`) — Symmetric Multi-N Monocyclic `N`-Oxide Determinism + 5 New Functional Classes (`src/app/IupacSpecialtyStibanamineGroup14EsterNamer.cpp`)
0. **Symmetric multi-nitrogen monocyclic `N`-oxide locant tiebreak fix:**
   - Add `nOxideLocant` to `MonocyclicRingSignature` and `iupacGetActiveNOxideIndigoIdxForMol(int mol)` so symmetric and symmetrically-substituted multi-N rings deterministically pick the lowest tied locant (`1`) without altering any asymmetric ring numbering.
1. **Achiral `Sb(III)` stibanamines, stibanediamines & stibanetriamines (`R2Sb-NR'2`, `R-Sb(NR'2)2`, `Sb(NR'2)3`, `12` cases)**
2. **Achiral germanols & stannanols (`R3Ge-OH`, `R3Sn-OH`, `12` cases; preserving `trimethylsilanol`)**
3. **Achiral digermanes & distannanes (`R3Ge-GeR3`, `R3Sn-SnR3`, `12` cases; preserving `hexamethyldisilane`, rejecting mixed `Ge-Sn` and chiral ends)**
4. **Achiral germyl & stannyl carboxylates and sulfonates (`R-C(=O)O-MR3`, `R-S(=O)2O-MR3` for `M in {Ge, Sn}`, `12` cases via silicon ester proxy; preserving silyl esters)**
5. **Achiral arsenotriselenoites & antimonotriselenoites (`As(SeR)3`, `Sb(SeR)3`, `12` cases; preserving `arsenotrithioite`)**

### WS2 (`v178`) — 5 New Organoselenium, Organotellurium & Trisilane Functional Classes
1. Phosphoramidoselenoates, phosphonoselenoates & phosphinoselenoates (`(RO)2P(=Se)NR'2`, `R-P(=Se)(OR')2`, `R2P(=Se)OR'`)
2. `C(=Se)` carbonodiselenoates, carbonotriselenoates, carbonoselenothioates & carbamodiselenoates (skipping `C(=O)(SeR)2`)
3. Organyl telluronates & achiral tellurinates (`R-Te(=O)2-OR'`, `R-Te(=O)-OR'`)
4. `Te`-organyl sulfonotelluroates, sulfinotelluroates & selenonotelluroates (`R-S(=O)2-TeR'`, `R-S(=O)-TeR'`, `R-Se(=O)2-TeR'`)
5. Diorganyl tritellanes & octasubstituted trisilanes (`R1-Te-Te-Te-R2`, `R3Si-SiR2-SiR3`)

### WS3 (`v179`) — Sub-`1,500`-Line `src/app/IupacFusionNamer.cpp` Modular Extraction
- Extract `src/app/IupacFusionNamer.cpp` (`5,805 -> < 1,500` lines) into `<= 470`-NCLOC single-responsibility modules with `<= 6` parameters, `0` `cppcheck` findings, `0` `HYGIENE_HITS`, and zero corpus/golden regressions.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Zero hardcoded drug names, ChEMBL IDs, or SMILES literals anywhere in `src/app/` (including comments).
- Every modular `.cpp` file stays `<= 470` NCLOC, helper functions stay `<= 6` parameters, and sequential per-file `cppcheck` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (`v177`) Scorecard

- **Git State (`phase10-iupac`):** `v174` (`c4778e0f`), `v175` (`ffb42fd1`), and `v176` (`0abac31a`) committed locally (`3` ahead of `origin/phase10-iupac`); Phase 23 WS1 (`v177`) left **uncommitted** across `9` files (`7` modified + `2` new). `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, and `src/app/IupacNamer.cpp` (`336` lines) untouched.
- **Behavior Added:**
  - Symmetric multi-N monocyclic `N`-oxide tiebreak fix (`nOxideLocant` on `MonocyclicRingSignature` + `iupacGetActiveNOxideIndigoIdxForMol`): `6 / 6` rings deterministic across `5` seeds with exact OPSIN InChIKey roundtrip; asymmetric ring numbering unchanged.
  - `5` new functional classes in `src/app/IupacSpecialtyStibanamineGroup14EsterNamer.cpp`: achiral `Sb(III)` stibanamines/stibanediamines/stibanetriamines, germanols/stannanols, digermanes/distannanes, germyl/stannyl carboxylates & sulfonates (via silicon ester proxy), and arseno/antimonotriselenoites.
  - Unit tests (`WS1_P23`): `6` symmetric `N`-oxides + `60` functional-class positives x `5` seeds + `6` preservation checks + `10` negative pins = `+148` checks. Superseded `WS2_P20 NEG_DIGERMANE` pin replaced with `WS2_P20 NEG_TRIGERMANE`.
- **Static & Modular Audit:**
  - `cppcheck` (sequential per file): `0` findings across `IupacSpecialtyStibanamineGroup14EsterNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`, `IupacRuntimeBridgeAndState.cpp`, `IupacMonocyclicCandidateScorer.cpp`.
  - File sizes (total / NCLOC): `IupacSpecialtyStibanamineGroup14EsterNamer.cpp` `486 / 449`, `IupacSpecialtyFunctionalNamer.cpp` `490 / 450`, `IupacMonocyclicCandidateScorer.cpp` `382 / 359`, `IupacRuntimeBridgeAndState.cpp` `321 / 264`.
  - `MODULAR_AUDIT (127 files)`: `max_ncloc = 466`, `bad_params = []`.
  - `HYGIENE_HITS`: `0`.
  - `IupacNamer.cpp`: `336` total lines.
- **Verification Gates:**
  - `WS1_P23 OPSIN EXACT_INCHIKEY`: `66 / 66`.
  - `FDA_3311`: `3,268 / 3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `BEYOND_FDA_132`: `128 / 132` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `iupac_namer_test.exe`: `5,132 passed, 0 failed`.
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds).
  - `ctest` (excluding golden/namer): `30 / 30` passed (`8.57s`; `32 / 32` total).

## 5. Verified WS2 (`v178`) Scorecard

- **Git State (`phase10-iupac`):** WS1 (`v177`) committed locally as `2e9a038a` (`4` commits ahead of `origin/phase10-iupac`: `c4778e0f`, `ffb42fd1`, `0abac31a`, `2e9a038a`). Phase 23 WS2 (`v178`) left **uncommitted** across exact `7` files (`6` modified + `1` new). `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, and `src/app/IupacNamer.cpp` (`336` lines) untouched.
- **Behavior Added:**
  - `src/app/IupacSpecialtyPhosphoselenoTelluroNamer.cpp`:
    1. Achiral `P(=Se)` phosphoramidoselenoates, phosphonoselenoates & phosphinoselenoates (`12` cases)
    2. `C(=Se)` / `C(=S)` carbonodiselenoates, carbonotriselenoates, carbonoselenothioates & carbamodiselenoates (`12` cases; skips `C(=O)(SeR)2`)
    3. Organyl telluronates & achiral tellurinates (`12` cases via sulfur oxoacid proxy)
    4. `Te`-organyl sulfonotelluroates, sulfinotelluroates & selenonotelluroates (`12` cases via sulfur oxoacid proxy)
    5. Diorganyl tritellanes & octasubstituted trisilanes (`12` cases; trisilane hooked via `tryNameExtendedOrganosilicon`)
  - Unit tests (`WS2_P23`): `60` positives x `5` seeds + `6` preservation checks + `10` negative pins = `+136` checks.
- **Static & Modular Audit:**
  - `cppcheck` (sequential per file): `0` findings (`10s`) across `IupacSpecialtyPhosphoselenoTelluroNamer.cpp`, `IupacSpecialtySiliconSeleniumNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`.
  - File sizes (total / NCLOC): `IupacSpecialtyPhosphoselenoTelluroNamer.cpp` `498 / 466`, `IupacSpecialtySiliconSeleniumNamer.cpp` `474 / 435`, `IupacSpecialtyFunctionalNamer.cpp` `491 / 451`.
  - `MODULAR_AUDIT (128 files)`: `max_ncloc = 466`, `bad_params = []`.
  - `HYGIENE_HITS`: `0`.
  - `IupacNamer.cpp`: `336` total lines.
- **Verification Gates:**
  - `WS2_P23 OPSIN EXACT_INCHIKEY`: `60 / 60`.
  - `FDA_3311`: `3,268 / 3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `BEYOND_FDA_132`: `128 / 132` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `iupac_namer_test.exe`: `5,268 passed, 0 failed`.
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds).
  - `ctest` (excluding golden/namer): `30 / 30` passed (`8.14s`; `32 / 32` total).

## 6. Verified WS3 (`v179`) Scorecard

- **Git State (`phase10-iupac`):** WS2 (`v178`) committed locally as `3660a84e` (`5` commits ahead of `origin/phase10-iupac`: `c4778e0f`, `ffb42fd1`, `0abac31a`, `2e9a038a`, `3660a84e`; NOT pushed). Phase 23 WS3 (`v179`) left **uncommitted** across exact `20` files (`4` modified + `16` new). `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, `src/app/IupacNamer.cpp` (`336` lines), and `src/app/IupacFusionNamer.h` untouched.
- **Structural Extraction (Zero Behavioral Change):**
  - `src/app/IupacFusionNamer.cpp`: **`5,805 -> 78` total lines** (thin forwarding facade implementing only the `6` public functions declared in `IupacFusionNamer.h`, packing the `11`-parameter entry points into `FusionChainQuery`).
  - `src/app/IupacFusionInternal.h`: comma-free type aliases, query/state structs, `fusionLocantLess`, and `buildGraphRingCycleSimple`.
  - Scrubbed all legacy drug names and SMILES literals from extracted comments.
  - Added `WS3_P23` regression + 5-seed determinism suite in `tests/iupac_namer_test.cpp`: `30` OPSIN-roundtripping positives x `5` seeds + `4` negative pins = `+64` checks.
- **Extracted Module Sizes (total / NCLOC):**
  - `IupacFusionBenzoClassify.cpp`: `349 / 331`
  - `IupacFusionBenzoAssemble.cpp`: `419 / 404`
  - `IupacFusionTwoRingSetup.cpp`: `346 / 327`
  - `IupacFusionTwoRingValidateAndCand.cpp`: `328 / 317`
  - `IupacFusionTwoRingSelectAndFormat.cpp`: `289 / 273`
  - `IupacFusionLinearSetupAndCarbocycle.cpp`: `203 / 189`
  - `IupacFusionLinearReclassify.cpp`: `283 / 270`
  - `IupacFusionLinearCandidatesAndRoots.cpp`: `357 / 343`
  - `IupacFusionLinearPrecompAndShortCircuit.cpp`: `232 / 220`
  - `IupacFusionLinearBlockSearch.cpp`: `349 / 322`
  - `IupacFusionLinearFinalize.cpp`: `382 / 358`
  - `IupacFusionBranchingSetupAndClassify.cpp`: `359 / 331`
  - `IupacFusionBranchingReclassifyAndParent.cpp`: `303 / 277`
  - `IupacFusionBranchingDescriptors.cpp`: `354 / 334`
  - `IupacFusionBranchingFinalize.cpp`: `179 / 162`
- **Static & Modular Audit:**
  - `cppcheck` (sequential per file, `--enable=warning,style,performance,portability --std=c++17 --error-exitcode=1`, suppressing legacy `noExplicitConstructor` and `useStlAlgorithm`): `0` findings across all `16` fusion `.cpp` files (re-checked `IupacFusionLinearPrecompAndShortCircuit.cpp` and `IupacFusionBranchingDescriptors.cpp` after edits).
  - `MODULAR_AUDIT (143 files)`: `max_ncloc = 466 <= 470`, `bad_params = []`.
  - `HYGIENE_HITS`: `0`.
  - `IupacNamer.cpp`: `336` total lines.
  - `IupacFusionNamer.cpp`: `78` total lines (`< 1,500`).
- **Verification Gates:**
  - `WS3_P23 OPSIN EXACT_INCHIKEY`: `30 / 30`.
  - `FDA_3311`: `3,268 / 3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `BEYOND_FDA_132`: `128 / 132` named (`diffs = 0`, `gains = 0`, `losses = 0`).
  - `iupac_namer_test.exe`: `5,332 passed, 0 failed`.
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
  - `ctest` (excluding golden/namer): `30 / 30` passed (`27 / 27` sandboxed + `3 / 3` outside sandbox for Qt DLLs; `32 / 32` total).
