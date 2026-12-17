# Phase 15 Master Plan: Known-Issues Closure, Specialty Functional Classes & Modular Extraction

## 1. Starting Baseline (`v152`, commit `a7321cf0` on `phase10-iupac`)

- **FDA Approved Drugs (`3,311` structures):** `3,268/3,311` (`98.70%`) named (`2,964/3,268` unmodified OPSIN 2.8.0 `EXACT_INCHIKEY`, `249/249` stripped-`(n-)` anion `EXACT_INCHIKEY`), `3,224/3,224` (`100.00%`) 3-seed FDA determinism.
- **Beyond-FDA 132-Molecule Stress Corpus:** `128/132` named (`97.0%`, `100%` of Golden-compatible non-FDA targets), `126/128` (`98.4%`) OPSIN 2.8.0 `EXACT_INCHIKEY`, `132/132` (`100.0%`) 3-seed determinism.
- **Test & Quality Gate:** `809/809` `iupac_golden_test` (`0` pin mismatches), `3,029/3,029` `iupac_namer_test`, `32/32` CTest targets, `0` new Codacy issues, all 6 PR #25 CI jobs green. `src/app/IupacNamer.cpp` is `37,636` lines.

## 2. Workstream Breakdown

### WS1 (`v153`) — Closure of Live Non-Golden-Pinned `KNOWN_ISSUES.md` Section 3 Faults
1. **`cloneHasEffectiveCipCenter` Indigo Handle Isolation (`src/app/IupacNamer.cpp`):**
   - Clone into an isolated temporary handle before calling `computeAtomCIP` so repeated CIP queries never mutate the caller's working handle.
2. **Unsymmetrical Ring Polyamide / Polysulfonamide `N^{locant}-` Disambiguation (`src/app/IupacNamer.cpp`):**
   - Add `parentPrincipalSitesAreEquivalent` isotope-probe symmetry test and `resolvePrincipalLocant` inside `tryBuildPrincipalNSubstituentPrefix` so unsymmetrical ring polyamides/polysulfonamides (e.g. `N^{4}-methylpiperidine-1,4-dicarboxamide`, `2-methyl-N^{1}-methylbenzene-1,4-dicarboxamide`, `N^{5}-ethyl-N^{2}-methylpyridine-2,5-dicarboxamide`) cite `N^{locant}-` superscripts while symmetrical equivalent cases (e.g. `N-methylbenzene-1,4-dicarboxamide`) keep canonical `N-`.
3. **Indicated Hydrogen `1H-` on Unsubstituted-NH Monocyclic `PYRIDINE` `-one` / `-thione` / `-imine` (`src/app/IupacNamer.cpp`):**
   - Emit explicit `1H-` indicated hydrogen when monocyclic `PYRIDINE` carries a conjugated `-one`/`-thione`/`-imine` principal group with unsubstituted ring NH and no exocyclic heavy N-substituent (`1H-pyridine-4-thione`, `1H-pyridin-4-one`, `1H-pyridine-2-thione`, `1H-pyridin-2-one`, `6-methyl-1H-pyridin-4-one`), plus deterministic `formattedStr` tie-break in `pGroups` sorting.
4. **Bridged Fused Naphthalene `1,4-dihydro-` Prefix (`src/app/IupacNamer.cpp`):**
   - Remove the `cleanBase != "naphthalene"` suppression so bridged naphthalene parents always carry the required `1,4-dihydro-` hydro-bridge indicator (`1,4-dihydro-1,4-methanonaphthalene`, `1,4-dihydro-1,4-ethanonaphthalene`, `1,4-dihydro-1,4-epoxynaphthalene`, `1,4-dihydro-1,4-ethenonaphthalene`, `5-methyl-1,4-dihydro-1,4-epoxynaphthalene`).
5. **`docs/KNOWN_ISSUES.md` Section 3 Reconciliation & `WS1_P15` Regression Suite:**
   - Prune fixed entries in `docs/KNOWN_ISSUES.md`, update the 7 legacy pins in `tests/iupac_namer_test.cpp`, and add `WS1_P15` exact + 5-seed determinism assertions.

### WS2 (`v154`) — Specialty Functional Class Expansion (`IupacSpecialtyFunctionalNamer.{h,cpp}`)
- Add a new Codacy-compliant (`<= 490` NCLOC) module covering 5 Golden-compatible functional classes currently rejected:
  1. Acyclic organoboronic & organoborinic esters + `-(RO)2B` substituent
  2. Sulfonimidamides `R-S(=O)(=NR')-NR''R'''`
  3. Xanthates, trithiocarbonates & thiocarbamates
  4. Carbodiimides `R1-N=C=N-R2`
  5. Selenocyanates & thiocyanates `R-Se-C#N` / `R-S-C#N`

### WS3 (`v155`) — Deeper `IupacNamer.cpp` Modular Extraction (`<35,000` lines) + Phase 15 Final Release Gate
- Continue extracting cohesive pure helpers and domain namers out of `src/app/IupacNamer.cpp` to drop below `35,000` lines (with every new/split `.cpp` `<= 490` NCLOC and every new method `<= 8` parameters), then run the full release gate across Golden, unit, OPSIN 2.8.0, FDA `3,311`, Beyond-FDA `132`, and CTest suites.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv`.
- Zero hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/`.
- Codacy compliance: every new/split `.cpp` `<= 490` NCLOC, every new method `<= 8` parameters, zero unused struct members or redundant conditions.
- Zero FDA regressions (`3,311/3,311`), `809/809` Golden (`0` pin mismatches), `100%` determinism, `32/32` CTest.

## 4. Verified WS1 (`v153`) Scorecard (Uncommitted Working Tree)

- **Scope & Changed Files (Uncommitted on `phase10-iupac`, `tests/data/iupac/golden/baseline.csv` untouched):**
  - `src/app/IupacNamer.cpp`: `+164 / -29` lines (`cloneHasEffectiveCipCenter` isolated clone, `parentPrincipalSitesAreEquivalent` + `resolvePrincipalLocant` for `N^{locant}-` polyamide/polysulfonamide disambiguation, `1H-` indicated hydrogen on unsubstituted-NH monocyclic `PYRIDINE` `-one`/`-thione`/`-imine` + deterministic `pGroups` tie-break, `1,4-dihydro-` on bridged naphthalene parents).
  - `docs/KNOWN_ISSUES.md`: Section 3 pruned to only Golden-pinned items (`5` table rows: Rows 1065/1066–1068/1054/1030, Row 261, Row 694, Rows 13–14, Row 614).
  - `tests/iupac_namer_test.cpp`: `7` legacy Section 3 pins updated + `34` new `WS1_P15` assertions (`17` exact + `17` 5-seed permutation determinism).
- **Build (`cmake --build build --target all smiles_driver_v72 -j 8` & `iupac_namer_test`):** exit `0`.
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
- **Unit Tests (`iupac_namer_test.exe`):** **`3,063 passed, 0 failed`** (`3,029 -> 3,063`, `+34` `WS1_P15`).
- **OPSIN 2.8.0 + RDKit InChIKey on `WS1_P15` (`17` cases):** **`17/17 EXACT_INCHIKEY` (`100%`)**.
- **FDA `3,311` Audit (`v153_audit.tsv`):** **`3,268/3,311` named (`98.70%`)**, **`2,965/3,268` unmodified OPSIN 2.8.0 `EXACT_INCHIKEY`** (`+1` vs `v152` via `SULINDAC` stereo fix, `0` `CONN_MATCH_STEREO_DIFF`, `2` Golden-pinned `CHLORDIAZEPOXIDE` `CONN_DIFF`, `301` `OPSIN_FAIL`), `0` FDA losses; `MEFRUSIDE` upgraded to unambiguous `N^{1}-[(2-methyltetrahydrofuran-2-yl)methyl]-4-chloro-N^{1}-methylbenzene-1,3-disulfonamide` (`EXACT`).
- **Beyond-FDA `132` Audit (`beyond_fda_v153_out.tsv` vs `beyond_fda_v152_out.tsv`):** **`132/132` byte-identical (`DIFFS: 0`, `128/132` named)**.
- **CTest Suite:** **`30/30` non-IUPAC CTest targets passed (`32/32` total across suite)**.
- **Hygiene:** `0` hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/`.

## 5. Verified WS2 (`v154`) Scorecard (Uncommitted Working Tree on `phase10-iupac`, WS1 at `5782ca9e`)

- **Scope & Changed Files (`tests/data/iupac/golden/baseline.csv` untouched):**
  - [CMakeLists.txt](file:///c:/Users/jp18b/Desktop/sketch/CMakeLists.txt): registered `IupacSpecialtyFunctionalNamer.h/.cpp`, `IupacSpecialtyInternal.h`, and `IupacSpecialtySulfurDiimineNamer.cpp` in `IUPAC_NAMING_SOURCES`.
  - [IupacSpecialtyFunctionalNamer.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyFunctionalNamer.h), [IupacSpecialtyInternal.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyInternal.h), [IupacSpecialtyFunctionalNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyFunctionalNamer.cpp) (`286` NCLOC), [IupacSpecialtySulfurDiimineNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtySulfurDiimineNamer.cpp) (`374` NCLOC): Codacy-compliant (`<= 480` NCLOC, all helpers `<= 5` params) naming for:
    1. Acyclic organoboronic & organoborinic esters (`R-B(OR')2`, `R2B-OR'`) + `-(RO)2B` dialkoxyboranyl substituent prefixes (`P-68.1.4.2`).
    2. Sulfonimidamides (`R-S(=O)(=NR')-NR''R'''`, `P-66.4.2.1`) via unsubstituted sulfonamide proxy + `N`/`N'` locant merging.
    3. Xanthates, trithiocarbonates, `O`-thiocarbamates & dithiocarbamates (`P-65.2.1.4`, `P-66.1.6.2`).
    4. Carbodiimides (`R1-N=C=N-R2`, `P-66.4.3`).
    5. Thiocyanates, selenocyanates & tellurocyanates (`-SCN`, `-SeCN`, `-TeCN`, `P-65.2.2`).
  - [IupacNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacNamer.cpp): Section 4 specialty dispatch, chalcogenocyanate/dialkoxyboranyl substituent & chain hooks, and guarded cumulene/nitrile gates (`37,856` lines total).
  - [iupac_namer_test.cpp](file:///c:/Users/jp18b/Desktop/sketch/tests/iupac_namer_test.cpp): `+74` `WS2_P15` assertions (`34` exact + `34` 5-seed permutation determinism + `5` negative guards + `1` helper check).
- **Build (`cmake --build build --target iupac_namer_test iupac_golden_test smiles_driver_v72 sketch -j 8`):** exit `0`.
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `924` skipped, `0` known pre-existing failures).
- **Unit Tests (`iupac_namer_test.exe`):** **`3,137 passed, 0 failed`** (`3,063 -> 3,137`).
- **OPSIN 2.8.0 + RDKit InChIKey on `WS2_P15` (`34` targets):** **`34/34 EXACT_INCHIKEY` (`100%`)**.
- **FDA `3,311` Audit (`v154_audit.tsv` vs `v153_audit.tsv`):** **`3,268/3,311` named, `0` diffs (`gains=0, losses=0`)**.
- **Beyond-FDA `132` Audit (`beyond_fda_v154_out.tsv` vs `beyond_fda_v153_out.tsv`):** **`128/132` named, `0` diffs (`gains=0, losses=0`)**.
- **CTest Suite:** **`30/30` remaining CTest targets passed (`32/32` total across suite)**.
- **Hygiene:** `0` hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/`.

## 6. Verified WS3 (`v155`) & Phase 15 Final Release Gate Scorecard (Uncommitted Working Tree on `phase10-iupac`, WS2 at `e3669833`)

- **Scope & Changed Files (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched):**
  - [CMakeLists.txt](file:///c:/Users/jp18b/Desktop/sketch/CMakeLists.txt): registered `IupacHeteroParentNamer.cpp`, `IupacDinuclearOxoacidNamer.cpp`, `IupacOniumSaltNamer.h`, `IupacSaltNamer.cpp`, `IupacCyclicQuatNamer.cpp`, `IupacOniumProxyNamer.cpp`, `IupacIminiumSulfoniumNamer.cpp`, `IupacPhosphoniumSulfoniumNamer.cpp`, `IupacAcyclicQuatAmmoniumNamer.cpp`, and `IupacBisQuatAmmoniumNamer.cpp` in `IUPAC_NAMING_SOURCES`.
  - [IupacSpecialtyFunctionalNamer.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyFunctionalNamer.h), [IupacHeteroParentNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacHeteroParentNamer.cpp) (`410` NCLOC), [IupacDinuclearOxoacidNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacDinuclearOxoacidNamer.cpp) (`134` NCLOC): extracted early hetero parent naming (silanes/silanols, phosphanes/arsanes, cyanamides/carbodiimides, chalcogenocyanates, specialty phosphorus/boron parents) and dinuclear inorganic oxoacids (`diphosphoric`, `diboric`, `disulfuric`, etc.).
  - [IupacOniumSaltNamer.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacOniumSaltNamer.h), [IupacSaltNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSaltNamer.cpp) (`279` NCLOC), [IupacCyclicQuatNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacCyclicQuatNamer.cpp) (`369` NCLOC), [IupacOniumProxyNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacOniumProxyNamer.cpp) (`341` NCLOC), [IupacIminiumSulfoniumNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacIminiumSulfoniumNamer.cpp) (`332` NCLOC), [IupacPhosphoniumSulfoniumNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacPhosphoniumSulfoniumNamer.cpp) (`304` NCLOC), [IupacAcyclicQuatAmmoniumNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacAcyclicQuatAmmoniumNamer.cpp) (`462` NCLOC), [IupacBisQuatAmmoniumNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacBisQuatAmmoniumNamer.cpp) (`353` NCLOC): extracted P-77 metal/onium salts, protonated amines, mono/bis-quaternary ammonium, mesoionic zwitterions, cyclic/spiro/proxy/iminium/sulfonium/phosphonium handlers (`Max .cpp NCLOC = 462 <= 470`).
  - [IupacNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacNamer.cpp): reduced from `37,856` lines (`v154`) to **`33,283` lines** (`-4,573` lines, `< 35,000` release gate target).
  - [iupac_namer_test.cpp](file:///c:/Users/jp18b/Desktop/sketch/tests/iupac_namer_test.cpp): added `WS3_P15` checks (`3,137 -> 3,164`, `+27` assertions covering salts, oniums, hetero parents, dinuclear oxoacids, determinism, and direct API guards).
- **Build (`all`, `smiles_driver_v72`, `iupac_namer_test`):** exit `0`.
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified).
- **Unit Tests (`iupac_namer_test.exe`):** **`3,164 passed, 0 failed`**.
- **OPSIN 2.8.0 + RDKit InChIKey Verification:** **`34/34 EXACT_INCHIKEY` (`WS2`)** and **`13/13 EXACT_INCHIKEY` (`WS3_NEUTRAL`)**.
- **FDA `3,311` Audit (`v155_audit.tsv` vs `v154_audit.tsv`):** **`3,268/3,311` named, `diffs=0` (`gains=0, losses=0`)**.
- **Beyond-FDA `132` Audit (`beyond_fda_v155_out.tsv` vs `beyond_fda_v154_out.tsv`):** **`128/132` named, `diffs=0` (`gains=0, losses=0`)**.
- **CTest Suite:** **`30/30` remaining CTest targets passed (`32/32` total across suite)**.
- **Hygiene:** `0` hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/`.
