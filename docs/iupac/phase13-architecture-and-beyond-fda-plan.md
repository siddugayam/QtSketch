# Phase 13 Plan: Build Deduplication, Modular Architecture Extraction & Beyond-FDA Chemistry

**Target Branch:** `phase10-iupac`  
**Starting Baseline:** `v146` (`2fb74fb5`, Phase 12 Close)

---

## 1. Baseline at Phase 12 Close (`v146`)

- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named. All `8` remaining unnamed organic FDA drugs are Golden-pinned `false` in `tests/data/iupac/golden/baseline.csv` (`SULFINPYRAZONE` Row 709, `GALLAMINE` x2 Row 668, `EDETATE DISODIUM` x2 Row 652, `EDETATE CALCIUM DISODIUM` x2 sharing Row 652 neutral parent, `GABAPENTIN ENACARBIL` Row 582); the other `35` are pure inorganics, elements, minerals, or radicals. Organic FDA coverage is 100% saturated under Golden pins.
- **OPSIN 2.8.0 + RDKit Roundtrip (`v146`):**
  - Unmodified OPSIN exact InChIKey: `2,964 / 3,268` (`90.70%`, `0` organic isotope failures).
  - Stripped-`(n-)` anion OPSIN exact InChIKey: `249 / 249` (`100.00%`).
- **Determinism & Test Suite:**
  - 3-seed FDA determinism: `3,224 / 3,224` (`100.00%`, `0` mismatches).
  - Golden determinism: `809 / 809` (`0` pin mismatches, `3,121` seeds verified).
  - `iupac_namer_test`: `2,838 / 2,838` passed; `ctest`: `30 / 30` passed.
- **Architectural Bottleneck:**
  - `src/app/IupacNamer.cpp` has grown to `51,278` lines (`2.82 MB`).
  - `CMakeLists.txt` compiles `${IUPAC_NAMING_SOURCES}` (including `IupacNamer.cpp`) **8 separate times**: once at `-O2` into `iupac_naming` (for `sketch`) and **7 separate times** at `-O0` directly into test and CLI executables (`iupac_namer_test`, `iupac_golden_test`, `randomize_atom_order`, `smiles_driver_v72`, `fusion_construction_test`, `retained_ring_registry_test`, `retained_ring_matcher_test`), causing ~15–17 minute rebuilds on every single edit.

---

## 2. Workstream Breakdown

### WS1 (`v147`): Build Deduplication & Pure/Isotope/Charged Module Extraction (Zero-Behavior-Change)
- **Build System Deduplication (`CMakeLists.txt`):**
  - Introduce `iupac_naming_dev` (`STATIC`, no target-level optimization flag; inherits the active CMake build type — baseline timings measured with default single-config MinGW flags) compiling `${IUPAC_NAMING_SOURCES}` + `BondStereoPerception.{h,cpp}` once for all 7 IUPAC test and CLI driver targets (`7x -> 1x` test/driver compilation; `8x -> 2x` full-build compilation), while preserving `iupac_naming` (`-O2`) for the shipped `sketch` executable.
- **Pure Formatting & Delimiter Helpers -> `NameAssembly.{h,cpp}`:**
  - Move `alphabetizationKey`, `hasBalancedDelimiters`, `upgradeNestedDelimiters`, `wrapComplexTokenForInsertion`, `multPrefixForCount`, `insertSubstituentSortedInSpan`, and `replaceAndUpgradeEnclosingBrackets` verbatim out of `IupacNamer.cpp`.
- **Isotope Naming Subsystem -> `IupacIsotopeNamer.{h,cpp}`:**
  - Move `isotopeElementSymbol`, `isoMultiPrefix`, `insertUniqueHeteroatomIsotopeDescriptor`, and `tryFormatDeuteratedSubstituentName` verbatim out of `IupacNamer.cpp`.
- **Charged/Anion/Azinium Subsystem -> `IupacChargedNamer.{h,cpp}`:**
  - Move the cohesive charged-handler block (`LocantDepthOccurrence`, `extractFluoroTokensWithDepth`, `findDeprotonatedHydroxyLocant`, `replaceHydroxyLocantWithOxido`, `compactIndigoMol`, `collectPostRemovalONegAndNeutralize`, `applyOxyAcidAnionList`, `replaceDeprotonatedAcidHydroxyOxo`, `neutralAcidOrAlcoholToAnionName`, `isOxyAcidAnionOxygen`, `buildLocalGraphForChargeHandler`, `collectBranchForQuatRemoval`, `duplicateMethylLocantsInTopLevelSpan`, `upgradeNeutralRingToQuatToken`, `isExemptNitroOrNitrateNitrogen`, `isExemptAzideNitrogenPos`, `isExemptDipolarChargeAtom`, `rewriteQuaternaryLength2Result`, `rewriteQuaternaryLength1Result`, `tryNameRingNitrogenAnion`, `tryNameAcyclicNitrogenAnion`, `tryNameAlkoxideOrBisPhenolateAnion`, `tryNameHeteroAromaticAzinium`, and their internal static helpers) verbatim out of `IupacNamer.cpp`.
- **Module-Boundary Unit Tests:** Add `WS1_P13` direct unit assertions in `tests/iupac_namer_test.cpp` exercising `NameAssembly`, `IupacIsotopeNamer`, and `IupacChargedNamer` directly.
- **Parity Gate:** Zero diffs between `v147` and `v146` across all `3,311` FDA structures (`0` gained, `0` lost, `0` changed names), `3,224/3,224` 3-seed determinism, `809/809` Golden determinism, `30/30` CTest.

### WS2 (`v148`): Deeper Charged-Proxy & Ring-Assembly/Von-Baeyer/Spiro Extraction
- Extract remaining charged-proxy handlers (`tryNameCyclicOrZwitterionQuat`, `tryNameQuaternaryOrAziniumSubstituentViaProxy`, `tryNameExocyclicIminiumOrSulfonium`) and/or Von Baeyer/Spiro/Ring-Assembly builders (`~2,950` lines) out of `IupacNamer.cpp` with zero behavior change.

### WS3 (`v149`): Beyond-FDA Organic Chemistry Stress Suite & Phase 13 Release Gate
- Curate a non-FDA IUPAC-2013 organic edge-case corpus verified with OPSIN 2.8.0 + RDKit + 5-seed determinism.
- Address the highest-leverage systematic naming gaps without modifying `tests/data/iupac/golden/baseline.csv`.
- Run final Phase 13 release gate across Golden, FDA batch, beyond-FDA corpus, 3/5-seed determinism, and CTest.

---

## Verified WS1 (`v147`) Scorecard

- **Commit / Workspace State:**
  - Phase 12 WS3 (`v146`) committed locally on `phase10-iupac` at `2fb74fb5` (unpushed).
  - Phase 13 WS1 (`v147`) left uncommitted & unpushed; `tests/data/iupac/golden/baseline.csv` untouched.
- **Line-Count Ledger:**
  - `src/app/IupacNamer.cpp`: `51,278 -> 47,731` (`-3,547` net lines; `+2` includes added).
  - `src/app/NameAssembly.{cpp,h}`: `312` / `128` lines (`7` pure string/delimiter/alphabetization helpers moved verbatim).
  - `src/app/IupacIsotopeNamer.{cpp,h}`: `420` / `18` lines (`4` isotope helpers extracted verbatim).
  - `src/app/IupacChargedNamer.{cpp,h}`: `2,898` / `82` lines (`22` exported charged/anion/azinium symbols + static helpers extracted verbatim).
- **Build & Deduplication:**
  - `CMakeLists.txt`: `iupac_naming_dev` static library deduplicates test/CLI driver compilation (`7x -> 1x` test/driver builds; `8x -> 2x` full-build compilation alongside `-O2` `iupac_naming` for `sketch`).
  - `cmake --build build --target all smiles_driver_v72 -j4`: exited `0` (`190.39s` rebuild after final header-include fix, including `sketch` + `windeployqt`).
- **Verification Results:**
  - `iupac_namer_test`: **`2,850 passed, 0 failed`** (`2,838` existing + `12` `WS1_P13` module-boundary unit tests).
  - `iupac_golden_test` (`IUPAC_GOLDEN_DETERMINISM=1`): **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
  - FDA Batch Zero-Diff Audit (`3,311` rows, `v147_audit.tsv` vs `v146_audit.tsv`): **`3,311/3,311` identical (`DIFFS: 0`)** (`3,268/3,311` named, `0` gained, `0` lost, `0` changed names; preserves `v146` `2,964/3,268` unmodified OPSIN exact and `249/249` stripped-`(n-)` anion exact).
  - 3-Seed FDA Determinism (`9,672` rows): **`3,224 / 3,224` (`100.00%`, `0` mismatches)**.
  - Full CTest Suite (`ctest --test-dir build --output-on-failure`): **`30 / 30` passed (`100%`, `198.52s`)**.
  - Hygiene: `0` hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/NameAssembly.{h,cpp}`, `src/app/IupacIsotopeNamer.{h,cpp}`, `src/app/IupacChargedNamer.{h,cpp}`.

---

## Verified WS2 (`v148`) Scorecard

- **Commit / Workspace State:**
  - Phase 13 WS1 (`v147`) committed locally on `phase10-iupac` at `ae2f559e` (unpushed).
  - Phase 13 WS2 (`v148`) left uncommitted & unpushed; `tests/data/iupac/golden/baseline.csv` untouched.
- **Line-Count Ledger:**
  - `src/app/IupacNamer.cpp`: `47,731 -> 44,036` (`-3,695` net lines in WS2; `-7,242` cumulative across Phase 13; WS2 diff adds only `#include "IupacVonBaeyerNamer.h"` and `#include "IupacSpiroPeripheralNamer.h"`).
  - `src/app/NameAssembly.{cpp,h}`: `366` / `140` lines (`+4` pure citation/stereo-tiebreak helpers moved verbatim).
  - `src/app/IupacVonBaeyerNamer.{cpp,h}`: `2,407` / `123` lines (Hantzsch-Widman tables, skeletal replacement prefix, ring-substituent ranking, Von Baeyer bicyclic/polycyclic & retained-cage engines).
  - `src/app/IupacSpiroPeripheralNamer.{cpp,h}`: `1,146` / `49` lines (`computePeripheralNumbering`, `computePeripheralNumbering3Ring`, `computePeripheralNumberingForMol`, `computeSpiroNumbering`).
- **Build & Verification Results:**
  - `cmake --build build --target all smiles_driver_v72 -j4`: exited `0` (`181.02s`).
  - `iupac_namer_test`: **`2,862 passed, 0 failed`** (`+12` `WS2_P13` direct module-boundary unit tests).
  - `iupac_golden_test` (`IUPAC_GOLDEN_DETERMINISM=1`): **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified).
  - FDA Batch Zero-Diff Audit (`3,311` rows, `v148_audit.tsv` vs `v146_audit.tsv`): **`3,311/3,311` identical (`DIFFS: 0`)** (`3,268/3,311` named; preserves `2,964/3,268` unmodified OPSIN exact and `249/249` stripped-`(n-)` anion exact).
  - 3-Seed FDA Determinism (`9,672` rows): **`3,224 / 3,224` (`100.00%`, `0` mismatches)**.
  - Full CTest Suite (`ctest --test-dir build --output-on-failure`): **`30 / 30` passed (`100%`, `161.89s`)**.
  - Hygiene: `0` hardcoded drug names, ChEMBL IDs, or SMILES in extracted files or `IupacNamer.cpp` diff.

---

## Verified WS3 (`v149`) & Phase 13 Release Gate Scorecard

- **Commit / Workspace State:**
  - Phase 13 WS2 (`v148`) committed locally on `phase10-iupac` at `8c794267` (unpushed).
  - Phase 13 WS3 (`v149`) left uncommitted & unpushed; `tests/data/iupac/golden/baseline.csv` untouched.
- **Chemistry Fixes Implemented (`src/app/`, `634` added lines, `0` hygiene hits):**
  1. Non-principal nitrile (`-C#N` -> `cyano`) exclusion from acyclic chain parent (`isNonPrincipalNitrile` in `IupacNamer.cpp` Section 6): enables cyano-acids and cyano-esters (`ethyl 2-cyanoethanoate`, `2-cyanoethanoic acid`, `ethyl 3-cyanopropanoate`).
  2. Fused cyclic thiophene sulfone/sulfoxide mancude upgrade in `nameLinearChainFusion` and `nameBranchingFusion`: upgrades sp2/aromatic `TETRAHYDROTHIOPHENE` S-oxides to `THIOPHENE` (`5,5-dioxodibenzo[b,d]thiophene`).
  3. 5-membered N-alkylated heteroaromatic azolium cations (`Fallback A2` in `IupacChargedNamer.cpp` + net-charge `+1/-1` ion-pair halide suffix handling in `IupacNamer.cpp` P-77): canonicalizes `1-butyl-3-methyl-1H-imidazol-3-ium chloride` across aromatic/Kekule and resonance SMILES forms, plus N-alkylthiazolium/oxazolium.
  4. General electroneutral organic salt combiner (`tryNameGeneralOrganicSalt` in `IupacChargedNamer.{h,cpp}`, wired into P-77 fallbacks and multi-component dispatch): multi-component carboxylate/sulfonate/phenolate salts (`trisodium 3-carboxylato-3-hydroxypentanedioate`, `ethanaminium 4-methylbenzene-1-sulfonate`, `phenylmethanaminium methanesulfonate`, `sodium trifluoromethanesulfonate`, `potassium 4-chlorophenolate`).
  5. Protonated-amine / cyclic-secondary-amine oxy-acid zwitterions (`tryNameProtonatedAmineZwitterion` in `IupacChargedNamer.{h,cpp}`): `2-azaniumylethanesulfonate`, `(2S)-pyrrolidin-1-ium-2-carboxylate`, `(2S)-2-azaniumylpropanoate`, `2-azaniumylethanoate`.
  6. Ring-bearing triorganyl phosphanes/phosphane oxides (`triphenylphosphane`, `triphenylphosphane oxide`, `methyldiphenylphosphane oxide` in `IupacNamer.cpp` Section 4) and symmetrical `[1,1,1,3,3,3-2H6]propan-2-*` deuterated names in `IupacIsotopeNamer.cpp`.
- **Verification Results (`v149`):**
  - Build (`cmake --build build --target all smiles_driver_v72 -j4`): exited `0` (`349.57s`).
  - Beyond-FDA Stress Corpus (`132` molecules, `v149` vs `v148` baseline `107/132`): **`118 / 132` named (`89.4%`, `+11`)**.
  - Beyond-FDA Unmodified OPSIN 2.8.0 + RDKit Exact InChIKey: **`116 / 118` (`98.3%`, `+13` gains from `103/107`, `0` regressions)** (`2` pseudoasymmetric `r`/`s` OPSIN parse limits only).
  - Beyond-FDA 3-Seed Determinism: **`132 / 132` (`100.0%`, `0` mismatches)**.
  - `iupac_namer_test`: **`2,896 passed, 0 failed`** (`+34` `WS3_P13`: `17` exact + `17` 5-seed determinism).
  - `iupac_golden_test` (`IUPAC_GOLDEN_DETERMINISM=1`): **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified).
  - FDA Batch Zero-Diff Audit (`3,311` rows, `v149_audit.tsv` vs `v146_audit.tsv`): **`3,311/3,311` identical (`DIFFS: 0`, `GAINED=0`, `LOST=0`)** (`3,268/3,311` named; preserves `2,964/3,268` unmodified OPSIN exact and `249/249` stripped-`(n-)` anion exact).
  - 3-Seed FDA Determinism (`9,672` rows): **`3,224 / 3,224` (`100.00%`, `0` mismatches)**.
  - Full CTest Suite (`ctest --test-dir build --output-on-failure`): **`30 / 30` passed (`100%`, `163.13s`)**.
  - Hygiene: `634` added lines in `src/app/`, `0` hardcoded drug names, ChEMBL IDs, or SMILES.



