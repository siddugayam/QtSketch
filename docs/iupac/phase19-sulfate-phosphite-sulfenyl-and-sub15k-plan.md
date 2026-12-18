# Phase 19 Plan — Sulfates/Sulfites, Sulfenyl/Selenenyl Halides, Thiosulfinates, P(III) Oxyesters, N-Thioimidates & Sub-15k Modular Extraction

## 1. Starting Baseline (`v164`, commit `ce76fe47` on `phase10-iupac`)

- **`src/app/IupacNamer.cpp` size:** `18,211` total lines (Phase 18 WS3 extracted `17` core naming `.cpp` modules)
- **Modular files (`61` total `.cpp` modules):** `max_ncloc = 466 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` warnings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `3,782 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v165`) — 5 New Functional Classes (`IupacSpecialtySulfatePhosphiteSulfenylNamer.cpp`)
1. **Diorganyl sulfates & symmetrical diorganyl sulfites (`R1-O-S(=O)2-O-R2`, `R-O-S(=O)-O-R`):** Name symmetric/mixed diorganyl sulfates (`bis(...) sulfate`, `<R1> <R2> sulfate`) and symmetrical achiral diorganyl sulfites (`bis(...) sulfite`), rejecting unsymmetrical chiral sulfites and preserving `COS(=O)(=O)O` (`methyl hydrogen sulfate`).
2. **Sulfenyl & selenenyl halides (`R-S-X`, `R-Se-X`, `X in {F, Cl, Br, I}`):** Name alkanesulfenyl/arenesulfenyl and selenenyl halides via `-SO3H` proxy stem extraction (`<stem>sulfenyl <halide>`, `<stem>selenenyl <halide>`).
3. **`S`-Organyl thiosulfinate esters (`R-S(=O)-S-R'`):** Name achiral `S`-organyl sulfinothioates (`S-<R'> <stem>sulfinothioate`) via `-SO2H` proxy stem extraction.
4. **Achiral trivalent P(III) oxyesters:** Support triorganyl phosphites (`P(OR)3`, `P(OR1)2(OR2)`), symmetrical diorganyl phosphonites (`R-P(OR')2`), and symmetrical organyl phosphinites (`R2P-OR'`), rejecting 3-distinct-group chiral P(III) stereocenters.
5. **`N`-Substituted carboximidothioate esters (`R-C(=NR')-S-R''`, `R'` organyl):** Name via primary amide proxy + `mergeImidicNSubBeforeTail`, preserving unsubstituted `CC(=N)SC` (`1-methylsulfanylethanimine`).

### WS2 (`v166`) — Selenocarbamates/Carbonoselenoates, Selenocarboxylates, Selenonyl Halides/Amides, `N`-Sulfinylamines & Sulfondiimines (`IupacSpecialtySelenoacylSulfinylamineNamer.cpp`)
- Support `Se`/`O`-selenocarbamates & `O,Se`-carbonoselenoates, selenocarboxylate esters (`-C(=Se)OR`, `-C(=Se)SeR`), arene/alkane selenonyl halides & amides, `N`-sulfinylamines (`R-N=S=O`), and `N,N'`-disubstituted sulfondiimines (`R1R2S(=NR3)=NR4`).

### WS3 (`v167`) — Sub-`15,000`-Line `IupacNamer.cpp` Modular Extraction
- Extract additional core naming subsystems out of `src/app/IupacNamer.cpp` (`18,211` -> `< 15,000` lines) into `<= 470` NCLOC modules with `<= 6` parameters, `0` `cppcheck` findings, `0` hygiene hits, and zero behavioral regressions.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Preserve all Golden negative pins and existing pin names (`COS(=O)(=O)O`, `CC(=N)SC`, `OS(=O)OS(=O)O`, `NC(=O)Cl`, `NC(=S)Cl`, `ClC#N`, `N#CBr`, `CC(N)=NOC`, `CB(C)C`, `ClC(Cl)=N`, `NC(Cl)=N`).
- No hardcoded drug names, ChEMBL IDs, or SMILES literals inside `src/app/`.
- Modular `.cpp` files stay `<= 470` NCLOC, helper functions stay `<= 6` parameters, and `cppcheck --enable=warning,style,performance` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (v165) Scorecard

- **Git state:** Phase 18 WS3 (`v164`) committed at `ce76fe47` and pushed to `origin/phase10-iupac`; Phase 19 WS1 (`v165`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Functional classes added (`5` families, `48` OPSIN-verified positive cases + `2` preservation checks + `6` negative pins):**
  1. Diorganyl sulfates & symmetrical diorganyl sulfites (`IupacSpecialtySulfatePhosphiteSulfenylNamer.cpp`, preserving `COS(=O)(=O)O` `methyl hydrogen sulfate` and rejecting unsymmetrical chiral sulfites)
  2. Sulfenyl & selenenyl halides (`<stem>sulfenyl <halide>`, `<stem>selenenyl <halide>`)
  3. `S`-Organyl thiosulfinate esters (`S-<R'> <stem>sulfinothioate`, rejecting chiral sulfinyl centers)
  4. Achiral trivalent P(III) oxyesters (triorganyl phosphites `P(OR)3`/`P(OR1)2(OR2)`, symmetrical phosphonites `R-P(OR')2`, symmetrical phosphinites `R2P-OR'`, rejecting chiral 3-distinct-group centers)
  5. `N`-Substituted carboximidothioate esters (`<ester> N-<R'>...imidothioate`, preserving unsubstituted `CC(=N)SC` `1-methylsulfanylethanimine`)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtySulfatePhosphiteSulfenylNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtySulfatePhosphiteSulfenylNamer.cpp`: `451` lines (`429` NCLOC `<= 470`)
  - `MODULAR_AUDIT (62 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `18,211` lines (`< 20,000`)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `3,886 passed, 0 failed` (`+104` `WS1_P19` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS1_P19`): `48/48` exact match
  - `FDA 3,311` corpus (`v164_audit.tsv -> v165_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v164_out.tsv -> beyond_fda_v165_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 5. Verified WS2 (v166) Scorecard

- **Git state:** Phase 19 WS1 (`v165`) committed locally at `de8aa71c`; Phase 19 WS2 (`v166`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Functional classes added (`5` families, `47` OPSIN-verified positive cases + `2` preservation checks + `6` negative pins):**
  1. `Se`/`O`-Selenocarbamates & `O,Se`/`O,O`-carbonoselenoates (`IupacSpecialtySelenoacylSulfinylamineNamer.cpp`)
  2. `O`/`Se`-Selenocarboxylate & diselenocarboxylate esters (`-eselenoate`, `-carboselenoate`, `-ediselenoate`, `-carbodiselenoate`)
  3. Selenonyl halides & selenonamides (`-selenonyl <halide>`, `-selenonamide`)
  4. `N`-Sulfinylamines (`N-sulfinyl...amine`, `N-sulfinylaniline` via amine proxy + `mergeImidicNSubBeforeTail`)
  5. Achiral `S,S`-diorganyl sulfondiimines (`...-lambda6-sulfane`, rejecting 4-distinct-ligand chiral centers)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtySelenoacylSulfinylamineNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtySelenoacylSulfinylamineNamer.cpp`: `452` lines (`429` NCLOC `<= 470`)
  - `MODULAR_AUDIT (63 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `18,211` lines (`< 20,000`)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `3,988 passed, 0 failed` (`+102` `WS2_P19` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS2_P19`): `47/47` exact match
  - `FDA 3,311` corpus (`v165_audit.tsv -> v166_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v165_out.tsv -> beyond_fda_v166_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 6. Verified WS3 (v167) Scorecard

- **Git state:** Phase 19 WS2 (`v166`) committed locally at `677f9725` (`phase10-iupac`, not pushed); Phase 19 WS3 (`v167`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Sub-15k `IupacNamer.cpp` modular extraction (`16` new core naming modules registered in `CMakeLists.txt`):**
  1. `IupacEarlyAtomGroupHelpers.cpp` (`356` lines / `297` NCLOC): InChIKey lookup, halogen prefixes/words, isocyanate/nitroso/azide/nitro/hydrazinyl/azo/acyl-cyanide/peroxy-acid/plain-benzene helpers
  2. `IupacAcyloxyStereoHelpers.cpp` (`299` lines / `248` NCLOC): compound suffix wrapping, acyloxy substituent namer, CIP/cis-trans stereo detection, multiplied complex substituent formatting
  3. `IupacAmidoChalcogenHelpers.cpp` (`262` lines / `254` NCLOC): amido substituent namer, `-SF5` detector, chalcogen oxidation-state classifier, sulfonamide/sulfinamide mappers
  4. `IupacFusedSubstituentHelpers.cpp` (`358` lines / `316` NCLOC): simple ring substituent namer, branch stereo/CIP guard, fused-ring substituent namer, substituted pyridinium cut namer
  5. `IupacFunctionalGroupAcylScan.cpp` (`258` lines / `252` NCLOC): carbon `C=O` ester/acid/acyl-halide/amide/hydrazide/rootless classification pass (`iupacClassifyCarbonDoubleO`)
  6. `IupacFunctionalGroupFinalize.cpp` (`486` lines / `443` NCLOC): non-carbonyl carbon/ether classification pass and molecular seniority winner selection (`iupacClassifyFunctionalGroupsImpl`)
  7. `IupacChainParentSeniorDispatch.cpp` (`382` lines / `367` NCLOC): ring `N`-acyl methanone namer, senior chain-parent dispatcher, ring-substituted chain parent helper
  8. `IupacNaphthaleneScorer.cpp` (`355` lines / `306` NCLOC): substituted/hetero naphthalene peripheral orientation enumerator and candidate scorer
  9. `IupacNaphthaleneAssembler.cpp` (`250` lines / `232` NCLOC): winning naphthalene name/stereo/suffix assembler (`iupacNameNaphthaleneFusion`)
  10. `IupacFusedParentContextPrep.cpp` (`317` lines / `282` NCLOC): fused/polycyclic parent principal group and substituent extractor + acyclic chain seniority guard
  11. `IupacMonoSpiroCandidateBuilder.cpp` (`156` lines / `150` NCLOC): monocyclic spiro substituent collector and Hantzsch-Widman/von Baeyer candidate scorer
  12. `IupacMonoSpiroParentAssembler.cpp` (`328` lines / `301` NCLOC): two-ring spiro parent selector and name/stereo assembler
  13. `IupacFusedParentAssembler.cpp` (`369` lines / `344` NCLOC): fused-parent stem/substituent/stereo assembly, multiplicative-attachment locant capture, and component statistics
  14. `IupacSubstitutedRetainedParentNamer.cpp` (`227` lines / `216` NCLOC): substituted retained ring system decomposition and selection
  15. `IupacVonBaeyerParentAssembler.cpp` (`416` lines / `383` NCLOC): bicyclic and polycyclic von Baeyer system graph builder and assembler
  16. `IupacFusedSpiroParentAssembler.cpp` (`340` lines / `320` NCLOC): fused-plus-spiro ring system assembly
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (all `16` new `.cpp` modules): `0` findings
  - `IupacNamer.cpp`: `18,211 -> 13,573` lines (`< 15,000` target satisfied with `1,427` lines headroom)
  - `MODULAR_AUDIT (79 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
- **Test & benchmark results (`WS3_P19`: `25` OPSIN-verified positive cases x `5` seeds + `2` negative pins):**
  - `iupac_namer_test.exe`: `4,040 passed, 0 failed` (`+52` `WS3_P19` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS3_P19`): `25/25` exact match
  - `FDA 3,311` corpus (`v166_audit.tsv -> v167_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v166_out.tsv -> beyond_fda_v167_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)
