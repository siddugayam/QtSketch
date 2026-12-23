# Phase 17 Plan — Sulfur/Acyl Classes, Heteroatom Classes & Sub-25k Modular Extraction

## 1. Baseline & Starting Point (`v158`, commit `fbb0883c`)

- **Branch:** `phase10-iupac` (`HEAD` = `fbb0883c`, PR #25)
- **IupacNamer.cpp size:** `29,276` total lines (Phase 16 WS3 extracted `IupacSection4*` and early ion/organometallic modules)
- **FDA (`3,311` structures):** `3,268 / 3,311` named (`98.70%`), `43` intentional boundaries (inorganic, noble gas, elemental/polymeric, high-symmetry multi-acid/quaternary/spiro boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` named (`96.97%`), `4` intentional boundaries
- **Codacy status on `fbb0883c`:** 2 `[variableScope]` style findings in `src/app/IupacSection4AcyclicAmineNamer.cpp` (`L150` `substituents`, `L200` `terminalC`)

## 2. Workstreams

### WS1 (`v159`) — Codacy Fix + 5 Sulfur/Acyl Functional Classes (`IupacSpecialtySulfurAcylNamer.cpp`)
1. **Codacy fix:** Eliminate the 2 `[variableScope]` warnings in `src/app/IupacSection4AcyclicAmineNamer.cpp` (`substituents`, `terminalC`).
2. **Sulfonyl & sulfinyl azides (`R-S(=O)2-N3`, `R-S(=O)-N3`):** Replace azide with `-OH`, reuse `IupacNamer::generateName`, rewrite `...sulfonic acid` -> `...sulfonyl azide` and `...sulfinic acid` -> `...sulfinyl azide` (stereo sulfinyl centers excluded).
3. **Symmetric & mixed sulfonic anhydrides (`R-S(=O)2-O-S(=O)2-R'`):** Name both half-acids (`R-SO3H`, `R'-SO3H`), symmetric -> `<acid>ic anhydride`, mixed -> alphabetically ordered `<acid1>ic <acid2>ic anhydride`. Reject unsubstituted inorganic/di-acid `OS(=O)OS(=O)O`.
4. **Sulfinate esters (`R-S(=O)-OR'`):** Name acyl sulfinic acid half (`R-SO2H`) and `O`-alkyl/aryl group (`R'`), format `<R'> <stem>sulfinate` (stereo sulfinyl centers excluded).
5. **`S`-Thiosulfonate esters (`R-S(=O)2-SR'`):** Name sulfonyl half (`R-SO3H`) and `S`-organyl group (`R'`), format `S-<R'> <stem>sulfonothioate`.
6. **Carboximidoyl & formimidoyl halides (`R-C(=NR')-X`, `X in {F, Cl, Br, I}`):** Map `C-X` + `=NR'` to proxy amide `R-C(=O)NH2`, rewrite `...amide` -> `...imidoyl <halide>`, and merge `N-<R'>` before the `-imidoyl` tail. Preserve Golden negative pins (`ClC(Cl)=N`, `NC(Cl)=N`).

### WS2 (`v160`) — Heteroatom Classes (`IupacSpecialtyHeteroatomNamer.cpp`)
- Phosphine / arsine oxides & sulfides (`R3P=O`, `R3P=S`, `R3As=O`, `R3As=S`)
- Silyl esters (`R-C(=O)-O-SiR3` and inorganic silyl ester boundaries)
- Isoselenocyanates (`R-N=C=Se`) and nitrones (`R-C(R')=[N+](R'')-[O-]`)

### WS3 (`v161`) — Sub-25,000-Line `IupacNamer.cpp` Modular Extraction
- Extract large self-contained blocks out of `src/app/IupacNamer.cpp` (`29,276` lines -> `< 25,000` lines) into `<= 470` NCLOC modules with all helpers `<= 6` parameters and zero Codacy/cppcheck warnings.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Preserve all Golden negative pins (`CB(C)C`, `ClC(Cl)=N`, `NC(Cl)=N`, `OS(=O)OS(=O)O`).
- No hardcoded drug names, ChEMBL IDs, or SMILES literals inside `src/app/`.
- Modular files stay `<= 470` NCLOC, helper functions stay `<= 6` parameters, and `cppcheck --enable=warning,style,performance` passes with 0 findings.
- Every new name must roundtrip identically via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across 5 graph-permutation seeds.

## 4. Verified WS1 (`v159`) Scorecard

- **Codacy / `cppcheck` (`--enable=warning,style,performance`):** `0` findings across `src/app/IupacSection4AcyclicAmineNamer.cpp` (both PR #25 `[variableScope]` warnings fixed), `src/app/IupacSpecialtySulfurAcylNamer.cpp`, and `src/app/IupacSpecialtyFunctionalNamer.cpp`.
- **Modularity & Hygiene:** `src/app/IupacSpecialtySulfurAcylNamer.cpp` = `438` total lines / `407` NCLOC (`max_ncloc = 462 <= 470` across `27` modular files), `bad_params = []`, `HYGIENE_HITS = 0`.
- **Unit & Determinism Tests (`iupac_namer_test.exe`):** `3,455 passed, 0 failed` (`+68` `WS1_P17` checks: `32` exact + `32` 5-seed permutation determinism + `4` negative guards).
- **Golden + Determinism (`IUPAC_GOLDEN_DETERMINISM=1 iupac_golden_test.exe`):** `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` pre-existing failures).
- **OPSIN 2.8.0 Roundtrip (`smiles_driver_v72.exe`):** `32/32` exact RDKit InChIKey match on `WS1_P17`.
- **FDA (`3,311`):** `3,268 / 3,311` named (`diffs=0, gains=0, losses=0`).
- **Beyond-FDA (`132`):** `128 / 132` named (`diffs=0, gains=0, losses=0`).
- **CTest Remaining Targets:** `30 / 30` passed (`0` failed; `32 / 32` total test suites green including `iupac_namer_test` and `iupac_golden_test`).
- **Commit:** `df6f285e` on branch `phase10-iupac`.

## 5. Verified WS2 (`v160`) Scorecard

- **Codacy / `cppcheck` (`--enable=warning,style,performance`):** `0` findings across `src/app/IupacSpecialtyHeteroatomNamer.cpp`, `src/app/IupacSpecialtyPhosphorusImidateNamer.cpp`, `src/app/IupacHeteroParentNamer.cpp`, and `src/app/IupacSpecialtyFunctionalNamer.cpp`.
- **Modularity & Hygiene:** `src/app/IupacSpecialtyHeteroatomNamer.cpp` = `467` total lines / `438` NCLOC (`max_ncloc = 462 <= 470` across `28` modular files), `bad_params = []`, `HYGIENE_HITS = 0`.
- **Unit & Determinism Tests (`iupac_namer_test.exe`):** `3,531 passed, 0 failed` (`+76` `WS2_P17` checks: `36` exact + `36` 5-seed permutation determinism + `4` negative guards across phosphane/arsane oxides/sulfides/selenides, silyl carboxylates/sulfonates, isoselenocyanates/acyl isoselenocyanates, and ketonitrones/aryl/diaryl aldimine nitrones).
- **Golden + Determinism (`IUPAC_GOLDEN_DETERMINISM=1 iupac_golden_test.exe`):** `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` pre-existing failures).
- **OPSIN 2.8.0 Roundtrip (`smiles_driver_v72.exe`):** `36/36` exact RDKit InChIKey match on `WS2_P17`.
- **FDA (`3,311`):** `3,268 / 3,311` named (`diffs=0, gains=0, losses=0`).
- **Beyond-FDA (`132`):** `128 / 132` named (`diffs=0, gains=0, losses=0`).
- **CTest Remaining Targets:** `30 / 30` passed (`0` failed; `32 / 32` total test suites green including `iupac_namer_test` and `iupac_golden_test`).
- **Commit:** `e2c3caa8` on branch `phase10-iupac`.

## 6. Verified WS3 (`v161`) Scorecard

- **Architecture & Line Reduction:** Extracted `src/app/IupacCoreInternal.h` and `14` modular `.cpp` files (`IupacPrincipalSuffixHelpers.cpp`, `IupacAcyclicChainParentNamer.cpp`, `IupacPrincipalNSubHelpers.cpp`, `IupacPrincipalNSubBuilder.cpp`, `IupacDivalentRingSubNamer.cpp`, `IupacChainWithRingSubSelect.cpp`, `IupacChainWithRingSubAssemble.cpp`, `IupacStereoFormatter.cpp`, `IupacAminoHydrazinylSubNamer.cpp`, `IupacAzoTriazenylNamer.cpp`, `IupacRootlessGroupClassifier.cpp`, `IupacDivalentLinkerBridgeNamer.cpp`, `IupacDivalentLinkerChainNamer.cpp`, `IupacSeniorParentSelector.cpp`), reducing `src/app/IupacNamer.cpp` from `29,277` lines to `23,990` lines (`< 25,000`).
- **Codacy / `cppcheck` (`--enable=warning,style,performance`):** `0` findings across all `14` new WS3 `.cpp` files (eliminated 4 pre-existing scope/unused/const-ref findings during extraction).
- **Modularity & Hygiene:** `MODULAR_AUDIT (42 files)`: `max_ncloc = 462 <= 470` (max among the `14` new WS3 modules = `426` NCLOC in `IupacAcyclicChainParentNamer.cpp`), `bad_params = []` (strict `<= 6`-parameter cap enforced via `*Query` structs), `HYGIENE_HITS = 0`.
- **Unit & Determinism Tests (`iupac_namer_test.exe`):** `3,576 passed, 0 failed` (`+45` `WS3_P17` checks: `22` exact + `21` 5-seed permutation determinism + `2` negative guards).
- **Golden + Determinism (`IUPAC_GOLDEN_DETERMINISM=1 iupac_golden_test.exe`):** `809 passed, 0 failed, 0 pin mismatches` (`3,121` seeds verified, `924` skipped, `0` pre-existing failures).
- **OPSIN 2.8.0 Roundtrip (`smiles_driver_v72.exe`):** `22/22` exact RDKit InChIKey match on `WS3_P17`.
- **FDA (`3,311`):** `3,268 / 3,311` named (`diffs=0, gains=0, losses=0`).
- **Beyond-FDA (`132`):** `128 / 132` named (`diffs=0, gains=0, losses=0`).
- **CTest Remaining Targets:** `30 / 30` passed (`0` failed; `32 / 32` total test suites green including `iupac_namer_test` and `iupac_golden_test`).
- **Status:** Uncommitted in working tree on branch `phase10-iupac` (`HEAD` = `e2c3caa8`) ready for user review.


