# Phase 21 Plan — Haloboranes/Trithioborates, Halophosphanes/Haloarsanes, Phosphorous Triamides/Trithiophosphites, Sulfono/Sulfinoselenoates, Trisulfanes/Triselanes & Sub-5k Modular Extraction

## 1. Starting Baseline (`v170`, `phase10-iupac`)

- **`src/app/IupacNamer.cpp` size:** `8,892` total lines (`18` core ring/fusion naming modules extracted in Phase 20 WS3, `1,108` lines below `10,000`)
- **Modular files (`99` total `.cpp` modules):** `max_ncloc = 466 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` warnings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `4,341 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v171`) — 5 New Functional Classes (`IupacSpecialtyHaloboranePhosphaneTrisulfaneNamer.cpp`)
1. **Organohaloboranes & trithioborates:**
   - Organohaloboranes (`R-BX2`, `R-B(X)(Y)`, `R2B-X`, `R1(R2)B-X`): name via `iupacFormatMononuclearPrefix` + `borane` (e.g., `dichloro(methyl)borane`, `chloro(fluoro)(methyl)borane`). Require `>= 1` `B-C` bond and `>= 1` terminal halogen; preserve `COB(C)OC` (`dimethoxy(methyl)borane`) and `B(OR)3`, reject `CB(C)C` and `ClB(Cl)Cl`.
   - Triorganyl trithioborates (`B(SR)3`, `B(SR1)2(SR2)`, `B(SR1)(SR2)(SR3)`): name `<esters> trithioborate` with alphabetical/multiplied substituent formatting.
2. **Achiral halophosphanes & haloarsanes (`R-PX2`, `R2P-X`, `R-AsX2`, `R2As-X`):**
   - Enforce `subCounts.size() <= 2` and `!specAtomHasStereocenter(...)` so 3-distinct-ligand chiral pyramidal centers (`CP(Cl)F`, `CCP(C)Cl`, `C[As](Cl)F`, `CC[As](C)Cl`) stay rejected.
   - Name via `iupacFormatMononuclearPrefix` + `phosphane` / `arsane`.
3. **Achiral phosphorous triamides & phosphorotrithioites:**
   - Phosphorous triamides (`P(NR1R2)3`, acyclic amide N, `<= 2` distinct `-NR1R2` arms): name `phosphorous triamide` or `N/N'/N''-...phosphorous triamide`. Reject 3-distinct-arm chiral centers (`NP(NC)NCC`).
   - Triorganyl phosphorotrithioites (`P(SR)3`, `P(SR1)2(SR2)`, `<= 2` distinct `-SR` arms): name `<esters> phosphorotrithioite`. Reject 3-distinct-arm chiral centers (`CSP(SCC)SCCC`).
4. **`Se`-organyl sulfonoselenoates & achiral sulfinoselenoates (`R-S(=O)2-Se-R'`, `R-S(=O)-Se-R'`):**
   - Reject chiral sulfinoselenoates (`C[S@](=O)[Se]C`).
   - Name via sulfur oxoacid proxy (`-sulfonic acid` -> `Se-<R'> <stem>sulfonoselenoate`, `-sulfinic acid` -> `Se-<R'> <stem>sulfinoselenoate`).
5. **Diorganyl trisulfanes & triselanes (`R1-S-S-S-R2`, `R1-Se-Se-Se-R2`):**
   - Name `1,3-...trisulfane` / `1,3-...triselane` with symmetrical `1,3-di...` or alphabetical `1-...-3-...`.
   - Preserve disulfanes/diselanes (`CSSC`, `c1ccccc1SSc2ccccc2`, `C[Se][Se]C`) and reject tetrasulfane/tetraselane (`CSSSSC`, `C[Se][Se][Se][Se]C`).

### WS2 (`v172`) — Boranamines, Digermoxanes/Distannoxanes, Plumbanes, Phosphoroselenoates/Dithioates & Sb Oxyesters
- Expand acyclic specialty coverage across `B-N` boranamines, dinuclear `Ge-O-Ge`/`Sn-O-Sn` oxo-bridged systems, achiral mononuclear plumbanes, phosphoroselenoates/phosphorodithioates, and achiral antimony oxyesters with full OPSIN 2.8.0 roundtrip and determinism coverage.

### WS3 (`v173`) — Sub-`5,000`-Line `IupacNamer.cpp` Modular Extraction
- Extract remaining large core naming subsystems out of `src/app/IupacNamer.cpp` (`8,892` -> `< 5,000` lines) into `<= 470` NCLOC modules with `<= 6` parameters, `0` `cppcheck` findings, `0` hygiene hits, and zero behavioral regressions.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Preserve all Golden negative pins and existing pin names (`CSSC`, `c1ccccc1SSc2ccccc2`, `C[Se][Se]C`, `COB(C)OC`, `CB(C)C`, `ClB(Cl)Cl`).
- No hardcoded drug names, ChEMBL IDs, or SMILES literals inside `src/app/`.
- Modular `.cpp` files stay `<= 470` NCLOC, helper functions stay `<= 6` parameters, and `cppcheck --enable=warning,style,performance` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (v171) Scorecard

- **Git state:** Phase 20 WS3 (`v170`) committed at `67ca7d94` and pushed (`31d27413..67ca7d94`) to `origin/phase10-iupac`; Phase 21 WS1 (`v171`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, and `src/app/IupacNamer.cpp` untouched).
- **Functional classes added (`5` families, `58` OPSIN-verified positive cases x `5` seeds + `4` preservation checks + `10` negative pins = `130` new checks):**
  1. Organohaloboranes (`R-BX2`, `R-B(X)(Y)`, `R2B-X` -> `borane`) & triorganyl trithioborates (`B(SR)3` -> `trithioborate`, preserving `COB(C)OC` `dimethoxy(methyl)borane` and rejecting `CB(C)C` / `ClB(Cl)Cl`)
  2. Achiral halophosphanes & haloarsanes (`R-PX2`, `R2P-X`, `R-AsX2`, `R2As-X`, `subCounts.size() <= 2`, rejecting chiral `CP(Cl)F`, `CCP(C)Cl`, `C[As](Cl)F`, `CC[As](C)Cl`)
  3. Achiral phosphorous triamides (`P(NR1R2)3` -> `phosphorous triamide`) & phosphorotrithioites (`P(SR)3` -> `phosphorotrithioite`, rejecting chiral `NP(NC)NCC`, `CSP(SCC)SCCC`)
  4. `Se`-organyl sulfonoselenoates (`R-S(=O)2-Se-R'`) & achiral sulfinoselenoates (`R-S(=O)-Se-R'`, rejecting chiral `C[S@](=O)[Se]C`)
  5. Diorganyl trisulfanes & triselanes (`1,3-...trisulfane`, `1,3-...triselane`, preserving `CSSC`, `c1ccccc1SSc2ccccc2`, `C[Se][Se]C` and rejecting `CSSSSC`, `C[Se][Se][Se][Se]C`)
- **Static analysis & modularity:**
  - `cppcheck -j 8 --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtyHaloboranePhosphaneTrisulfaneNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtyHaloboranePhosphaneTrisulfaneNamer.cpp`: `400` lines (`385` NCLOC `<= 420`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `486` lines (`446` NCLOC `<= 470`)
  - `MODULAR_AUDIT (100 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `8,892` lines (`< 10,000`, untouched)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,471 passed, 0 failed` (`+130` `WS1_P21` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `7.98s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS1_P21`): `58/58` exact match
  - `FDA 3,311` corpus (`v170_audit.tsv -> v171_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v170_out.tsv -> beyond_fda_v171_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)
