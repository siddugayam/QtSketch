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

### WS2 (`v172`) — 5 New Functional Classes (`IupacSpecialtyBoranamineGroup14AntimonyNamer.cpp`)
1. **Acyclic boranamines, boranediamines & boranetriamines (`R1R2B-NR3R4`, `RB(NR1R2)2`, `B(NR1R2)3`):** Name `<locants>-...boranamine` / `boranediamine` / `boranetriamine` with `1` locants on `B`-organyl groups and `N`, `N'`, `N''` locants on acyclic amide nitrogens (lowest locant set then alphabetical order), rejecting `CB(C)C` (`0` `N` arms).
2. **Achiral hexaorganyldigermoxanes, distannoxanes & group-14 dichalcogenathianes (`R3M-O-MR3` for `M in {Ge, Sn}`; `R3M-S-MR3` for `M in {Si, Ge, Sn}`):** Number skeletal chain `1,1,1,3,3,3-...` (`digermoxane`, `distannoxane`, `disilathiane`, `digermathiane`, `distannathiane`), skipping `Si-O-Si` (preserving `1,1,1,3,3,3-hexamethyldisiloxane` in `IupacSpecialtySiliconSeleniumNamer.cpp`) and rejecting mixed `M0 != M1` (`Ge-O-Sn`) or chiral 4-distinct-ligand group-14 centers.
3. **Achiral `O`/`Se`-organyl phosphoroselenoates & phosphoroselenoic triamides (`(RO)3P=Se`, `(RO)2P(=O)SeR'`, `P(=Se)(NR1R2)3`):** Name `O,O,O-... phosphoroselenoate`, `O,O-... Se-... phosphoroselenoate` (or `O,O,Se-tri... phosphoroselenoate`), and `phosphoroselenoic triamide` / `N,N',N''-...phosphoroselenoic triamide`, rejecting chiral 4-distinct-ligand `P(V)` centers.
4. **Achiral `O,S,S`-phosphorodithioates, `S,S,S`-phosphorotrithioates & phosphorotetrathioates (`ROP(=O)(SR')2`, `(RS)3P=O`, `(RS)3P=S`):** Name `<O/S-locants> phosphorodithioate`, `S,S,S-... phosphorotrithioate`, and `<esters> phosphorotetrathioate`, preserving `(RO)2P(=S)SR'` (`[(dimethoxyphosphorothioyl)sulfanyl]methane`) and `(RO)2P(=O)SR'` (`[(dimethoxyphosphoryl)sulfanyl]methane`) and rejecting chiral 4-distinct-ligand `P(V)` centers.
5. **Achiral organoantimony halostibanes, stibane oxides & Sb(III)/Sb(V) oxyesters (`R-SbX2`, `R2Sb-X`, `R3Sb=O`, `(RO)3Sb`, `(RO)3Sb=O`, `R-Sb(=O)(OR')2`, `R2Sb(=O)(OR')`):** Name `...stibane`, `...stibane oxide`, `<esters> antimonite`, `<esters> antimonate`, `<esters> <R>stibonate`, and `<ester> di<R>stibinate`, preserving stibonic/stibinic/distiboric acids (`C[Sb](=O)(O)O`, `CC[Sb](=O)(O)CC`, `O[Sb](=O)(O)O[Sb](=O)(O)O`) and negative pins (`C[Sb](C)C`, `C[SbH2]`, `O[SbH]O[SbH]O`), and rejecting chiral 3-/4-distinct-ligand `Sb` centers.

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

## 5. Verified WS2 (v172) Scorecard

- **Git state:** Phase 21 WS1 (`v171`) committed locally at `bb74009f` (`phase10-iupac`, not pushed); Phase 21 WS2 (`v172`) verified across `7` files (`6` modified + `1` new: `CMakeLists.txt`, `docs/iupac/phase21-haloborane-phosphane-sulfonoselenoate-trisulfane-and-sub5k-plan.md`, `src/app/IupacSpecialtyBoranamineGroup14AntimonyNamer.cpp`, `src/app/IupacSpecialtyFunctionalNamer.cpp`, `src/app/IupacSpecialtyInternal.h`, `src/app/IupacSpecialtySiliconSeleniumNamer.cpp`, `tests/iupac_namer_test.cpp`; `tests/data/iupac/golden/baseline.csv`, `src/app/IupacChargedNamer.cpp`, and `src/app/IupacNamer.cpp` untouched).
- **Functional classes added (`5` families, `60` OPSIN-verified positive cases x `5` seeds + `5` preservation checks + `10` negative pins = `135` new checks):**
  1. Acyclic boranamines, boranediamines & boranetriamines (`R1R2B-NR3R4`, `RB(NR1R2)2`, `B(NR1R2)3`, `12` cases)
  2. Achiral hexaorganyldigermoxanes, distannoxanes & group-14 dichalcogenathianes (`digermoxane`, `distannoxane`, `disilathiane` via `IupacSpecialtySiliconSeleniumNamer.cpp`, `digermathiane`, `distannathiane`, `12` cases, preserving `1,1,1,3,3,3-hexamethyldisiloxane` and rejecting `Ge-O-Sn` and chiral `Sn` centers)
  3. Achiral `O`/`Se`-organyl phosphoroselenoates & phosphoroselenoic triamides (`12` cases, rejecting chiral `P(V)` centers)
  4. Achiral `O,S,S`-phosphorodithioates, `S,S,S`-phosphorotrithioates & phosphorotetrathioates (`12` cases, preserving `COP(=S)(OC)SC` and `COP(=O)(OC)SC` and rejecting chiral `P(V)` centers)
  5. Achiral organoantimony halostibanes, stibane oxides & Sb(III)/Sb(V) oxyesters (`12` cases, preserving stibonic/stibinic acids and rejecting `C[Sb](C)C` / chiral centers)
- **Static analysis & modularity:**
  - `cppcheck -j 8 --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtyBoranamineGroup14AntimonyNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`, `IupacSpecialtySiliconSeleniumNamer.cpp`): `0` findings
  - `IupacSpecialtyBoranamineGroup14AntimonyNamer.cpp`: `464` lines (`440` NCLOC `<= 440`)
  - `IupacSpecialtySiliconSeleniumNamer.cpp`: `439` lines (`401` NCLOC `<= 470`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `487` lines (`447` NCLOC `<= 470`)
  - `MODULAR_AUDIT (101 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `8,892` lines (`< 10,000`, untouched)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,606 passed, 0 failed` (`+135` `WS2_P21` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `7.40s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS2_P21`): `60/60` exact match
  - `FDA 3,311` corpus (`v171_audit.tsv -> v172_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v171_out.tsv -> beyond_fda_v172_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 6. Verified WS3 (v173) Scorecard

- **Git state:** Phase 21 WS1 (`v171`) committed locally at `bb74009f`, WS2 (`v172`) committed locally at `4dbb3a93` on `phase10-iupac` (ahead of `origin/phase10-iupac`, not pushed); Phase 21 WS3 (`v173`) verified across `21` files (`5` modified: `CMakeLists.txt`, `docs/iupac/phase21-haloborane-phosphane-sulfonoselenoate-trisulfane-and-sub5k-plan.md`, `src/app/IupacCoreInternal.h`, `src/app/IupacNamer.cpp`, `tests/iupac_namer_test.cpp` + `16` new `src/app/Iupac*.cpp` modules; left **uncommitted** in working tree; `tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Sub-`5,000`-line milestone achieved:**
  - `src/app/IupacNamer.cpp`: `8,892 -> 3,522` lines (`-5,370` lines, `-60.4%`, `1,478` lines below `5,000`).
- **Extracted modules (`16` new `src/app/Iupac*.cpp` files, all `173..464` NCLOC `<= 470`):**
  1. `IupacMonocyclicPrepAndHeteroAcids.cpp` (`409` lines / `389` NCLOC)
  2. `IupacMonocyclicCandidateGen.cpp` (`192` / `173`)
  3. `IupacMonocyclicCandidateScorer.cpp` (`374` / `351`)
  4. `IupacMonocyclicSubCollectAndStem.cpp` (`382` / `307`)
  5. `IupacMonocyclicSuffixAndAssemble.cpp` (`379` / `315`)
  6. `IupacAcyclicPreDispatchAndScanA.cpp` (`428` / `392`)
  7. `IupacAcyclicFunctionalScanB.cpp` (`469` / `445`)
  8. `IupacAcyclicMultiEsterAndPathSelect.cpp` (`397` / `346`)
  9. `IupacAcyclicPathScoreAndTiebreak.cpp` (`332` / `318`)
  10. `IupacAcyclicSubstituentCollector.cpp` (`481` / `464`)
  11. `IupacAcyclicNameAssembler.cpp` (`442` / `397`)
  12. `IupacMultiCompTopologyAndSystemHelper.cpp` (`307` / `295`)
  13. `IupacMultiCompComponentDriver.cpp` (`356` / `308`)
  14. `IupacMultiCompTwoRingFusedSpiro.cpp` (`289` / `224`)
  15. `IupacMultiCompTwoRingHeteroBicyclic.cpp` (`359` / `336`)
  16. `IupacMultiCompThreePlusRingNamer.cpp` (`371` / `358`)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` across all `16` new WS3 modules: `0` findings (`rc=0`)
  - `MODULAR_AUDIT (117 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0` (raw text including comments checked on all `16` WS3 files + `IupacCoreInternal.h`; scrubbed copied `ketanserin` comment in `IupacAcyclicMultiEsterAndPathSelect.cpp`)
- **Extraction bug caught & fixed during verification:**
  - `IupacAcyclicPreDispatchAndScanA.cpp:263,294`: `continue;` inside `getPlainChainLength` lambda had been rewritten to `return true;` (returning length `1`, turning all `8` golden anhydrides into `methanoic anhydride`); restored `continue;` -> `809/809` golden pass.
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,658 passed, 0 failed` (`+52` `WS3_P21` checks: `25` positives x `5`-seed determinism + `2` negative pins)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `16.79s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS3_P21`): `25/25` exact match
  - `FDA 3,311` corpus (`v172_audit.tsv -> v173_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v172_out.tsv -> beyond_fda_v173_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)
