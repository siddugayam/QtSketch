# Phase 18 Plan — Thiocarbamates/Carbonothioates, Cyanates, Sulfoximines, Phosphinic/Thio Acids, Oxime Ethers & Sub-20k Modular Extraction

## 1. Starting Baseline (`v161`, commit `bfc6247a` on `phase10-iupac`)

- **`src/app/IupacNamer.cpp` size:** `23,990` total lines (Phase 17 WS3 extracted `src/app/IupacCoreInternal.h` + `14` core naming `.cpp` modules)
- **Modular files (`42` total `.cpp` modules):** `max_ncloc = 462 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` warnings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `3,576 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v162`) — 5 New Functional Classes (`IupacSpecialtyThiocarbamateOximeNamer.cpp` + Native `cyanato`)
1. **`S`-Organyl thiocarbamates & `O,S`-diorganyl carbonothioates (`R1-S-C(=O)-NR2R3`, `R1-O-C(=O)-S-R2`):** Support `S`-organyl carbamothioates (`S-<R> carbamothioate`, `N`-alkyl/aryl variants) and `O-<R1> S-<R2> carbonothioate` via specialty acyl dispatch.
2. **Cyanate esters & `-cyanato` substituents (`R-O-C#N`):** Extend native chalcogenocyanate helpers (`isChalcogenocyanateCarbon`, `isChalcogenocyanateChalcogen`, `chalcogenocyanatePrefixForZ`) and `IupacNamer.cpp` oxygen classification/branch/ring hooks to support `Z = 8` (`cyanato`), preserving `ClC#N` / `N#CBr` / dicyanate negative pins.
3. **`N`-Substituted sulfoximines & `N`-cyanosulfoximines (`R1R2S(=O)=NR3`, `R1R2S(=O)=NC#N`):** Name non-chiral organylimino `lambda6`-sulfanones and `[...oxo-lambda6-sulfanylidene]cyanamide`.
4. **Phosphinic halides & phosphonothioic / phosphinothioic acids (`R1R2P(=O)-X`, `R-P(=S)(OH)2`, `R1R2P(=S)OH`):** Name dialkyl/diaryl/mixed phosphinic fluorides, chlorides, bromides, iodides (`<subs>phosphinic <halide>`) and `P`-organyl phosphonothioic/phosphinothioic acids.
5. **`O`-Organyl aldoxime & ketoxime ethers (`R1R2C=N-O-R3`):** Name achiral/`(E)/(Z)`-free organyloxyiminomethanimine/aldimine/ketimine ethers via aryl-ring methanimine assembly and unsubstituted `=NH` proxy delegation (`mergeImidicNSubBeforeTail`), preserving `CC(N)=NOC` and `(E)/(Z)` negative guards.

### WS2 (`v163`) — Carbamoyl/Thiocarbamoyl Halides, Phosphinic/Phosphonic Amides, Organotellurium Oxoacids, Seleninates & Symmetrical Sulfamides
- Support `N`-substituted carbamoyl & thiocarbamoyl halides (`>= 1` organyl `N`-sub preserving `NC(=O)Cl`/`NC(=S)Cl` pins), phosphinic/phosphonic amides, tellurinic/telluronic acids, seleninate esters, and symmetrical sulfamides.

### WS3 (`v164`) — Sub-`20,000`-Line `IupacNamer.cpp` Modular Extraction
- Extract `> 4,200` lines of substituent-subtree, ring-as-substituent, spiro/ring-system-as-substituent, and branch-graph helpers from `src/app/IupacNamer.cpp` (`23,990` -> `< 20,000` lines) into `<= 470` NCLOC modules with `<= 6` parameters and zero regressions.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Preserve all Golden negative pins (`NC(=O)Cl`, `NC(=S)Cl`, `ClC#N`, `N#CBr`, `CC(N)=NOC`, `CB(C)C`, `ClC(Cl)=N`, `NC(Cl)=N`, `OS(=O)OS(=O)O`).
- No hardcoded drug names, ChEMBL IDs, or SMILES literals inside `src/app/`.
- Modular `.cpp` files stay `<= 470` NCLOC, Phase 17/18 helpers stay `<= 6` parameters, and `cppcheck --enable=warning,style,performance` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (v162) Scorecard

- **Git state:** Phase 17 WS3 (`v161`) committed at `bfc6247a`; Phase 18 WS1 (`v162`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Functional classes added (5 families, 35 positive OPSIN-verified cases + 4 negative pins):**
  1. `S`-Organyl thiocarbamates & `O,S`-diorganyl carbonothioates (`IupacSpecialtyThiocarbamateOximeNamer.cpp`)
  2. Cyanate esters & `-cyanato` substituents (`Z = 8` via native chalcogenocyanate hooks in `IupacSpecialtyFunctionalNamer.cpp` and `IupacNamer.cpp`)
  3. `N`-Substituted sulfoximines & `N`-cyanosulfoximines
  4. Phosphinic halides & phosphonothioic / phosphinothioic acids
  5. `O`-Organyl aldoxime & ketoxime ethers
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm` (`IupacSpecialtyThiocarbamateOximeNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtyThiocarbamateOximeNamer.cpp`: `448` lines (`420` NCLOC)
  - `IupacSpecialtyFunctionalNamer.cpp`: `380` lines (`348` NCLOC)
  - `MODULAR_AUDIT (43 files)`: `max_ncloc = 462 <= 470`, `bad_params = []`
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `24,008` lines (`< 25,000`)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `3,650 passed, 0 failed`
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS1_P18`): `35/35` exact match
  - `FDA 3,311` corpus: `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus: `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 5. Verified WS2 (v163) Scorecard

- **Git state:** Phase 18 WS1 (`v162`) committed at `ac55a936` and pushed to `origin/phase10-iupac`; Phase 18 WS2 (`v163`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Functional classes added (5 families, 38 positive OPSIN-verified cases + 6 negative pins):**
  1. `N`-Substituted carbamoyl & thiocarbamoyl halides (`IupacSpecialtyCarbamoylTelluriumNamer.cpp`, preserving `NC(=O)Cl`/`NC(=S)Cl` pins)
  2. Phosphinic amides & phosphonic diamides (with canonical `N` vs `N'` orientation tie-breaking)
  3. Organotellurium oxoacids (tellurinic & telluronic acids)
  4. Seleninate & selenonate esters (`O`-organyl alkaneseleninates/areneseleninates and selenonates)
  5. Symmetrical `N,N'`-substituted sulfuric diamides (`NS(=O)(=O)N` pin and unsymmetrical sulfamides preserved)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm` (`IupacSpecialtyCarbamoylTelluriumNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtyCarbamoylTelluriumNamer.cpp`: `502` lines (`466` NCLOC `<= 470`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `381` lines (`349` NCLOC)
  - `MODULAR_AUDIT (44 files)`: `max_ncloc = 466 <= 470`, `bad_params = []`
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `24,008` lines (`< 25,000`)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `3,732 passed, 0 failed`
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS2_P18`): `38/38` exact match
  - `FDA 3,311` corpus: `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus: `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 6. Verified WS3 (v164) Scorecard

- **Git state:** Phase 18 WS2 (`v163`) committed at `73cbc78a` and pushed to `origin/phase10-iupac`; Phase 18 WS3 (`v164`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Sub-20k modularization (`17` extracted modules in `src/app/`, `< 20,000` lines):**
  - `IupacNamer.cpp`: `18,211` lines (`< 20,000`, reduced from `24,008` lines)
  - Extracted subtree modules (`4`): `IupacSubtreeHelpers.cpp` (`292` NCLOC), `IupacSubtreeOxygenNitrogenNamer.cpp` (`432` NCLOC), `IupacSubtreeChalcogenNamer.cpp` (`309` NCLOC), `IupacSubtreeCarbonPnictogenNamer.cpp` (`381` NCLOC)
  - Extracted ring-as-substituent modules (`3`): `IupacRingSubClassifier.cpp` (`245` NCLOC), `IupacRingSubCandidateScorer.cpp` (`313` NCLOC), `IupacRingSubAssembler.cpp` (`383` NCLOC)
  - Extracted ring-assembly & spiro component modules (`2`): `IupacRingAssemblyCandidateNamer.cpp` (`310` NCLOC), `IupacSpiroComponentResolver.cpp` (`283` NCLOC)
  - Extracted ring-system-as-substituent modules (`4`): `IupacRingSystemSubDiscovery.cpp` (`425` NCLOC), `IupacRingSystemSubPolySpiroVonBaeyer.cpp` (`405` NCLOC), `IupacRingSystemSubFusionRetained.cpp` (`376` NCLOC), `IupacRingSystemSubAssembler.cpp` (`192` NCLOC)
  - Extracted branch-graph modules (`4`): `IupacBranchGraphEarlyNamer.cpp` (`386` NCLOC), `IupacBranchGraphPrimaryPathNamer.cpp` (`389` NCLOC), `IupacBranchGraphFallbackPreflight.cpp` (`286` NCLOC), `IupacBranchGraphFallbackEval.cpp` (`372` NCLOC)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` across all `17` WS3 modules (and re-run on compile-patched files): `0` findings
  - `MODULAR_AUDIT (61 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters per function)
  - `HYGIENE_HITS`: `0`
- **Test & benchmark results (`WS3_P18`: `24` OPSIN-verified positive cases + `2` negative pins):**
  - `iupac_namer_test.exe`: `3,782 passed, 0 failed`
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS3_P18`): `24/24` exact match
  - `FDA 3,311` corpus (`v163_audit.tsv -> v164_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v163_out.tsv -> beyond_fda_v164_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)
