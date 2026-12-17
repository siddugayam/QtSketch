# Phase 16 Master Plan: SuFEx Sulfur(VI)/Sulfilimines, Organoheteroatoms & Sub-30k Modularity

## 1. Starting Baseline (`v155`, commit `e06c6b08` on `phase10-iupac`)

- **FDA Approved Drugs (`3,311` structures):** `3,268/3,311` (`98.70%`) named (`2,965/3,268` unmodified OPSIN 2.8.0 `EXACT_INCHIKEY`, `249/249` stripped-`(n-)` anion `EXACT_INCHIKEY`), `0` regressions.
- **Beyond-FDA 132-Molecule Stress Corpus:** `128/132` named (`97.0%`, `100%` of Golden-compatible non-FDA targets), `126/128` (`98.4%`) OPSIN 2.8.0 `EXACT_INCHIKEY`.
- **Test & Code Metrics:** `809/809` Golden (`0` pin mismatches, `3,121` seeds verified), `3,164/3,164` `iupac_namer_test`, `32/32` CTest targets, `src/app/IupacNamer.cpp` at `33,283` lines; `1` open PR #25 Codacy warning (`src/app/IupacOniumProxyNamer.cpp:22` `Method nameNonArom2RingCut has 9 parameters (limit is 8)`).

## 2. Workstream Breakdown

### WS1 (`v156`) — PR #25 Codacy Closure + SuFEx Sulfur(VI) Imidic, Sulfamoyl/Sulfamate & Sulfilimine Classes
1. **PR #25 Codacy Closure (`src/app/IupacOniumProxyNamer.cpp`):**
   - Introduce `ProxyCutContext` so `nameNonArom2RingCut` (`9 -> 3` params) and `resolveCutSubtreeName` (`7 -> 2` params) stay well within the `<= 8` parameter limit, and drop unused `qSubGSet`.
2. **Sulfonimidoyl Halides (`R-S(=O)(=NR')-X`, `X in {F, Cl, Br, I}`, `P-65.3.2.2.2` / `P-66.4`):**
   - Delegate core assembly through unsubstituted sulfonamide proxy -> `sulfonimidoyl <halide>`.
3. **Sulfonimidate Esters (`R-S(=O)(=NR')-OR''`, `P-65.3.2.3` / `P-66.4`):**
   - Delegate core assembly through unsubstituted sulfonamide proxy -> `<organyl> <N-sub-parent>sulfonimidate`.
4. **Sulfamoyl Halides (`R1R2N-S(=O)2-X`, `X in {F, Cl, Br, I}`, `P-65.3.2.2.2` / `P-66.1`):**
   - Name N-substituted sulfamoyl fluorides/chlorides/bromides/iodides cleanly (`<N-subs>sulfamoyl <halide>`).
5. **Sulfamate Esters (`R1R2N-S(=O)2-OR3`, `P-65.3.2.3`):**
   - Name organyl sulfamates (`<R3> <N-subs>sulfamate`) with strict C/halogen `R3` scoping so heteroatom-polycyclic `sulfamoyloxy` drugs (e.g. `TOPIRAMATE`) remain unchanged.
6. **Sulfilimines / `lambda4`-Sulfanimines & `N`-Cyanosulfilimines (`R1R2S=NR3`, `P-63.2` / `P-62.3` / `P-66.4`):**
   - Name `1,1-...-lambda4-sulfanimine` and `[(...)-lambda4-sulfanylidene]cyanamide`.

### WS2 (`v157`) — Organoselenium Oxoacids, Phosphorus Esters/Chalcogenides, Dinuclear Organosilicon/Silanamines, Isocyanides & Carboximidates
1. Seleninic & selenonic acids (`R-Se(=O)OH`, `R-Se(=O)2OH`) + phosphane selenides (`R1R2R3P=Se`).
2. Phosphinate esters (`R1R2P(=O)OR3`) & `O,O,O`-phosphorothioate triesters (`(RO)3P=S`).
3. Disiloxanes (`R3Si-O-SiR3'`), disilanes (`R3Si-SiR3'`), and silanamines (`R3Si-NR'R''`).
4. Isocyanides (`R-[N+]#[C-]`, parent & `-isocyano` substituent) & carboximidate esters (`R-C(=NR')-OR''`).

### WS3 (`v158`) — Sub-`30,000`-Line `IupacNamer.cpp` Modular Extraction (`< 30,000` lines) + Phase 16 Final Release Gate
- Extract cohesive Section 4 N-substituted functional-class & organometallic handlers (`~3,300+` lines) out of `src/app/IupacNamer.cpp` into `<= 470` NCLOC modules (`<= 8` parameters), dropping `IupacNamer.cpp` below `30,000` lines with zero behavior diff.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Zero hardcoded drug names, ChEMBL IDs, or SMILES in `src/app/`.
- Codacy compliance: every new/modified `.cpp` `<= 470` NCLOC, every method `<= 8` parameters (target `<= 6`), zero unused variables/fields.
- Zero FDA/Beyond-FDA/Golden regressions (`809/809` Golden, `3,268/3,311` FDA `diffs=0`, `128/132` Beyond-FDA `diffs=0`, `32/32` CTest).

## 4. Verified WS1 (`v156`) Scorecard (Uncommitted Working Tree on `phase10-iupac`, `HEAD` at `e06c6b08`)

- **Scope & Changed Files (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched):**
  - [CMakeLists.txt](file:///c:/Users/jp18b/Desktop/sketch/CMakeLists.txt): registered `src/app/IupacSpecialtySufexNamer.cpp` in `IUPAC_NAMING_SOURCES`.
  - [IupacOniumProxyNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacOniumProxyNamer.cpp) (`337` NCLOC, max `6` params): closed PR #25's sole Codacy warning (`nameNonArom2RingCut` `9 -> 3` params, `resolveCutSubtreeName` `7 -> 2` params via `ProxyCutContext`, removed unused `qSubGSet`).
  - [IupacSpecialtyInternal.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyInternal.h), [IupacSpecialtyFunctionalNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyFunctionalNamer.cpp) (`287` NCLOC), [IupacSpecialtySufexNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtySufexNamer.cpp) (`415` NCLOC, all helpers `<= 5` params): implemented SuFEx & organosulfur classes:
    1. Sulfonimidoyl halides (`R-S(=O)(=NR')-X`, `X in {F, Cl, Br, I}`)
    2. Sulfonimidate esters (`R-S(=O)(=NR')-OR''`)
    3. Sulfamoyl halides (`R1R2N-S(=O)2-X`)
    4. Sulfamate esters (`R1R2N-S(=O)2-OR3`, strict C/halogen `R3` scope preserving `TOPIRAMATE`)
    5. Sulfilimines / `lambda4`-sulfanimines & `N`-cyanosulfilimines (`R1R2S=NR3`)
  - [iupac_namer_test.cpp](file:///c:/Users/jp18b/Desktop/sketch/tests/iupac_namer_test.cpp): `+67` `WS1_P16` assertions (`32` exact + `32` 5-seed determinism + `3` chiral/inorganic negative guards).
- **Build (`all`, `smiles_driver_v72`):** exit `0`.
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `924` skipped, `0` pre-existing failures).
- **Unit Tests (`iupac_namer_test.exe`):** **`3,231 passed, 0 failed`** (`3,164 -> 3,231`).
- **OPSIN 2.8.0 + RDKit InChIKey on `WS1_P16` (`32` targets):** **`32/32 EXACT_INCHIKEY` (`100%`)**.
- **FDA `3,311` Audit (`v156_audit.tsv` vs `v155_audit.tsv`):** **`3,268/3,311` named, `diffs=0` (`gains=0, losses=0`)**.
- **Beyond-FDA `132` Audit (`beyond_fda_v156_out.tsv` vs `beyond_fda_v155_out.tsv`):** **`128/132` named, `diffs=0` (`gains=0, losses=0`)**.
- **CTest Suite:** **`30/30` remaining CTest targets passed (`32/32` total across suite)**.
- **Codacy & Hygiene:** Max Phase 15–16 `.cpp` NCLOC = `462 <= 470`, `0` methods `> 8` parameters (`bad_params=[]`), `0` hardcoded drug names, ChEMBL IDs, or SMILES added in `src/app/`.

## 5. Verified WS2 (`v157`) Scorecard (Uncommitted Working Tree on `phase10-iupac`, WS1 at `ea54c332`)

- **Scope & Changed Files (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched):**
  - [CMakeLists.txt](file:///c:/Users/jp18b/Desktop/sketch/CMakeLists.txt): registered `IupacSpecialtySiliconSeleniumNamer.cpp` and `IupacSpecialtyPhosphorusImidateNamer.cpp` in `IUPAC_NAMING_SOURCES`.
  - [IupacSpecialtyFunctionalNamer.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyFunctionalNamer.h), [IupacSpecialtyInternal.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyInternal.h), [IupacSpecialtyFunctionalNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyFunctionalNamer.cpp) (`345` NCLOC), [IupacHeteroParentNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacHeteroParentNamer.cpp), [IupacNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacNamer.cpp) (`+1` line dispatch hook): shared imidic/ester formatting helpers and delegated extended Si & isocyanide paths.
  - [IupacSpecialtySiliconSeleniumNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtySiliconSeleniumNamer.cpp) (`395` NCLOC, all helpers `<= 5` params):
    1. Extended organosilicon: disiloxanes (`R3Si-O-SiR3'`), disilanes (`R3Si-SiR3'`), monosilylamines & symmetric disilazanes (`R3Si-NR'R''`, `P-68.2` / `P-14.4`).
    2. Organoselenium oxoacids: seleninic (`R-Se(=O)OH`) & selenonic (`R-Se(=O)2OH`) acids.
    3. Isocyanides (`R-[N+]#[C-]`, including di-isocyanides and `(2S)` CIP-safe amino-acid isocyanides via iodinated proxy).
  - [IupacSpecialtyPhosphorusImidateNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSpecialtyPhosphorusImidateNamer.cpp) (`296` NCLOC, all helpers `<= 5` params):
    1. Phosphane selenides (`R1R2R3P=Se`).
    2. Phosphinate esters (`R1R2P(=O)OR3`) & `O,O,O`-phosphorothioate triesters (`(RO)3P=S`).
    3. Carboximidate & formimidate esters (`R-C(=NR')-OR''`).
  - [iupac_namer_test.cpp](file:///c:/Users/jp18b/Desktop/sketch/tests/iupac_namer_test.cpp): `+89` `WS2_P16` assertions (`43` exact + `43` 5-seed determinism + `3` chiral/oxosiloxane/acyl-isocyanide negative guards).
- **Build (`iupac_namer_test`, `iupac_golden_test`, `smiles_driver_v72`, `sketch`):** exit `0`.
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `924` skipped, `0` pre-existing failures).
- **Unit Tests (`iupac_namer_test.exe`):** **`3,320 passed, 0 failed`** (`3,231 -> 3,320`).
- **OPSIN 2.8.0 + RDKit InChIKey on `WS2_P16` (`43` targets):** **`43/43 EXACT_INCHIKEY` (`100%`)**.
- **FDA `3,311` Audit (`v157_audit.tsv` vs `v156_audit.tsv`):** **`3,268/3,311` named, `diffs=0` (`gains=0, losses=0`)**.
- **Beyond-FDA `132` Audit (`beyond_fda_v157_out.tsv` vs `beyond_fda_v156_out.tsv`):** **`128/132` named, `diffs=0` (`gains=0, losses=0`)**.
- **CTest Suite:** **`30/30` remaining CTest targets passed (`32/32` total across suite)**.
- **Codacy & Hygiene:** Max Phase 15–16 `.cpp` NCLOC = `462 <= 470`, `0` methods `> 8` parameters (`bad_params=[]`), `0` hygiene hits in non-legacy files (`HYGIENE_HITS: 0`).

## 6. Verified WS3 (`v158`) & Phase 16 Final Release Gate Scorecard (Uncommitted Working Tree on `phase10-iupac`, WS2 at `5cb47ce7`)

- **Scope & Extracted Files (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched):**
  - [CMakeLists.txt](file:///c:/Users/jp18b/Desktop/sketch/CMakeLists.txt): registered `IupacSection4Namer.h` and `12` modular Section 4 / early-ion / organometallic `.cpp` files in `IUPAC_NAMING_SOURCES`.
  - [IupacNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacNamer.cpp): shrank from **`33,284` lines to `29,276` lines** (`-4,008` lines, `< 30,000` target met) while adding thin `iupac*` Section 4 bridge helpers and clean 1-to-1 dispatch calls.
  - [IupacSection4Namer.h](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4Namer.h) + `12` extracted `.cpp` modules (`191..439` NCLOC each, all functions `<= 6` parameters):
    1. [IupacInorganicOrganometallicNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacInorganicOrganometallicNamer.cpp) (`292` NCLOC): bare inorganic/zero-carbon ions, Group 1–2 organometallics (`P-69.3`), dinuclear sulfur oxoacids (`P-67.2`), and `tryNameSection4FunctionalParent` orchestrator.
    2. [IupacChargedIsotopeNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacChargedIsotopeNamer.cpp) (`314` NCLOC): charged single-element isotopes, quaternary `[N+]` methyl `[11C]`/`[13C]`, and uniform halogen sulfanyl probes.
    3. [IupacCarboxylateAnionNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacCarboxylateAnionNamer.cpp) (`313` NCLOC): carboxylate/S/P oxy-acid anions, phosphonoformates, deprotonated prefix upgrades, and mixed oxyacid-alkoxide anions.
    4. [IupacNitrogenAnionZwitterionNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacNitrogenAnionZwitterionNamer.cpp) (`229` NCLOC): stabilized `N(-1)` anions and quaternary ammonium oxyacid zwitterions.
    5. [IupacSection4DiamineAmidoximeNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4DiamineAmidoximeNamer.cpp) (`342` NCLOC): amidoximes (`P-66.4.4`) and N-substituted diamines (`P-62.2.4`).
    6. [IupacSection4AcyclicAmineNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4AcyclicAmineNamer.cpp) (`439` NCLOC): N-substituted acyclic/aniline amines (`P-62.2.4`) and shared amine grouping helpers.
    7. [IupacSection4CyclicAmineCarbamateNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4CyclicAmineCarbamateNamer.cpp) (`398` NCLOC): ring-parent amine resolution, exocyclic N-heterocycle amines, and carbamate esters (`P-65.2.1.1`).
    8. [IupacSection4AmideSulfonamideNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4AmideSulfonamideNamer.cpp) (`217` NCLOC): N-substituted amides (`P-66.1.1.3.1`), acyclic imide refusal, and N-substituted sulfonamides/sulfinamides.
    9. [IupacSection4ImineAmidineGuanidineNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4ImineAmidineGuanidineNamer.cpp) (`310` NCLOC): N-substituted imines (`P-62.3`), N'-substituted amidines (`P-66.4`), and substituted/cyanoguanidines (`P-66.4.1.2.1`).
    10. [IupacSection4UreaNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4UreaNamer.cpp) (`191` NCLOC): ureas and substituted ureas.
    11. [IupacSection4ThioureaDisulfideNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4ThioureaDisulfideNamer.cpp) (`322` NCLOC): acyclic/ring/halo thioureas and symmetric carbamothioyl disulfides.
    12. [IupacSection4EsterThioamideHydrazideNamer.cpp](file:///c:/Users/jp18b/Desktop/sketch/src/app/IupacSection4EsterThioamideHydrazideNamer.cpp) (`375` NCLOC): alkyl dihydrogen phosphates/sulfates/phosphorohalidates, N-substituted thioamides, and N-substituted hydrazides (`P-66.3.3.1`).
  - [iupac_namer_test.cpp](file:///c:/Users/jp18b/Desktop/sketch/tests/iupac_namer_test.cpp): `+67` `WS3_P16` assertions (`33` exact + `32` 5-seed determinism + `2` negative guards).
- **Build (`all`, `smiles_driver_v72`):** exit `0`.
- **Golden Determinism (`IUPAC_GOLDEN_DETERMINISM=1` `iupac_golden_test.exe`):** **`809 passed, 0 failed, 0 pin mismatches`** (`3,121` seeds verified, `924` skipped, `0` pre-existing failures).
- **Unit Tests (`iupac_namer_test.exe`):** **`3,387 passed, 0 failed`** (`3,320 -> 3,387`).
- **OPSIN 2.8.0 + RDKit InChIKey Roundtrip:**
  - `WS1_P16`: **`32/32 EXACT_INCHIKEY` (`100%`)**
  - `WS2_P16`: **`43/43 EXACT_INCHIKEY` (`100%`)**
  - `WS3_P16` (all `23` neutral organic probes): **`23/23 EXACT_INCHIKEY` (`100%`)**
- **FDA `3,311` Audit (`v158_audit.tsv` vs `v157_audit.tsv`):** **`3,268/3,311` named, `diffs=0` (`gains=0, losses=0`)**.
- **Beyond-FDA `132` Audit (`beyond_fda_v158_out.tsv` vs `beyond_fda_v157_out.tsv`):** **`128/132` named, `diffs=0` (`gains=0, losses=0`)**.
- **CTest Suite:** **`30/30` remaining CTest targets passed (`32/32` total across suite)**.
- **Codacy & Hygiene (`26` Phase 15–16 `.cpp` modules):** max NCLOC = `462 <= 470` (all `12` WS3 modules `<= 439` NCLOC), `0` methods `> 8` parameters (`bad_params=[]`), `0` hygiene hits (`HYGIENE_HITS: 0`).
