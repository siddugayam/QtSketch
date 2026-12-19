# Phase 20 Plan — Peroxyesters, Selenoamides/Selenoureas, Borates, Arsenic Oxyesters, N-Carbonimidates & Sub-10k Modular Extraction

## 1. Starting Baseline (`v167`, commit `31d27413` on `phase10-iupac`)

- **`src/app/IupacNamer.cpp` size:** `13,573` total lines (`16` core naming `.cpp` modules extracted in Phase 19 WS3)
- **Modular files (`79` total `.cpp` modules):** `max_ncloc = 466 <= 470`, `bad_params = []`, `HYGIENE_HITS = 0`, `cppcheck = 0` warnings
- **FDA Approved Drugs (`3,311` structures):** `3,268 / 3,311` (`98.70%`) named (`43` intentional boundaries)
- **Beyond-FDA (`132` structures):** `128 / 132` (`96.97%`) named (`4` intentional boundaries)
- **Golden Baseline (`1,123` rows):** `809 / 809` passed, `0` pin mismatches (`3,121` determinism seeds verified)
- **Unit Tests (`iupac_namer_test.exe`):** `4,040 passed, 0 failed` (`32 / 32` total CTest targets green)

## 2. Workstreams

### WS1 (`v168`) — 5 New Functional Classes (`IupacSpecialtyPeroxySelenoamideArsenicNamer.cpp`)
1. **Peroxycarboxylate esters (`R-C(=O)-O-O-R'`, `R'` non-acyl organyl):** Name via carboxylic acid proxy (`<R'> <stem>operoxoate` / `<R'> <stem>carboperoxoate`), preserving peroxycarboxylic acids (`CC(=O)OO`, `OOC(=O)c1ccccc1`), dialkyl peroxides (`CCOOCC`), and diacyl peroxides (`CC(=O)OOC(=O)C`).
2. **Selenocarboxamides & selenoureas (`R-C(=Se)-NR'R''`, `R1R2N-C(=Se)-NR3R4`):** Name selenocarboxamides (`-eselenoamide` / `-carboselenoamide`) via carbonyl carboxamide proxy and selenoureas (`selenourea`, `1,3-...selenourea`) with P-14.4 lowest-locant-set + alphabetical `N^1/N^3` assignment.
3. **Triorganyl borates (`B(OR)3`, `B(OR1)2(OR2)`, `B(OR1)(OR2)(OR3)`):** Name `<esters> borate`, preserving `RB(OR')2` / `R2B(OR')` organoboron esters and keeping `CB(C)C` rejected.
4. **Achiral organoarsenic(V) & As(III) oxyesters:** Support triorganyl arsenates (`(RO)3As=O`, `(R1O)2(R2O)As=O`), achiral triorganyl arsenites (`(RO)3As`, `(R1O)2As(OR2)`), symmetrical diorganyl arsonates (`R-As(=O)(OR')2`), and symmetrical organyl arsinates (`R2As(=O)(OR')`), rejecting 4-distinct-domain chiral As(V)/As(III) centers and preserving `R3As=O` (`trimethylarsane oxide`).
5. **`N`-Substituted carbonimidates & carbonimidothioates/dithioates (`(RO)2C=NR''`, `(RS)2C=NR''`, `(RO)(RS)C=NR''`, `R''` organyl):** Name `<esters> N-<R''>carbonimidate`, `<esters> N-<R''>carbonimidodithioate`, and `O-<R1> S-<R2> N-<R''>carbonimidothioate`, preserving Golden negative pins (`ClC(Cl)=N`, `NC(Cl)=N`, `CNC(=N)NC`) and rejecting unsubstituted `(RO)2C=NH`.

### WS2 (`v169`) — Phosphorohalidates/Phosphorohalidothioates, Carboxylic Thioanhydrides, Achiral Sulfinimidamides, Phosphoric Triamides & Mononuclear Germanes/Stannanes
1. **Achiral `O`-organyl phosphorodihalidates (`ROP(=O)X2`) & phosphorohalidothioates (`(RO)2P(=S)X`, `ROP(=S)X2`):** Preserve `(RO)2P(=O)X` (`bis(1-methylethyl) phosphorofluoridate` in Section 4) and reject 4-distinct-ligand chiral P(V) centers.
2. **Symmetrical & unsymmetrical acyclic carboxylic thioanhydrides (`R-C(=O)-S-C(=O)-R'`):** Name `<stem> thioanhydride` / `<stem1> <stem2> thioanhydride` via acid proxies, preserving cyclic thioanhydride heterocycles.
3. **Achiral unsubstituted & `N,N'`-symmetrical sulfinimidamides (`R-S(=NH)-NH2`, `R-S(=NR')-NHR'`):** Name via sulfonamide proxy + `N,N'-` prefix merging, rejecting non-degenerate chiral pyramidal S(IV) centers (`CS(=NC)N(C)C`, `CS(=NC)NCC`).
4. **Achiral phosphoric & phosphorothioic triamides (`P(=O)(NR1R2)3`, `P(=S)(NR1R2)3`):** Support acyclic amide nitrogens with `<= 2` distinct `-NR1R2` groups, preserving ring-nitrogen `S=P(N1CC1)(N1CC1)N1CC1` and rejecting 3-distinct-amide chiral P(V) centers.
5. **Achiral mononuclear organogermanes & organostannanes (`Z=32` `germane`, `Z=50` `stannane`):** Require `>= 1` `M-C` bond and `<= 3` distinct coordination sites, rejecting chiral 4-distinct-ligand centers and inorganic/dinuclear `Ge`/`Sn` structures.

### WS3 (`v170`) — Sub-`10,000`-Line `IupacNamer.cpp` Modular Extraction
- Extract additional core naming subsystems out of `src/app/IupacNamer.cpp` (`13,573` -> `< 10,000` lines) into `<= 470` NCLOC modules with `<= 6` parameters, `0` `cppcheck` findings, `0` hygiene hits, and zero behavioral regressions.

## 3. Standing Invariants

- Never modify `tests/data/iupac/golden/baseline.csv` or `src/app/IupacChargedNamer.cpp`.
- Preserve all Golden negative pins and existing pin names (`CC(=O)OO`, `OOC(=O)c1ccccc1`, `CCOOCC`, `CB(C)C`, `ClC(Cl)=N`, `NC(Cl)=N`, `CNC(=N)NC`, `C[As](=O)(C)C`, `COB(C)OC`).
- No hardcoded drug names, ChEMBL IDs, or SMILES literals inside `src/app/`.
- Modular `.cpp` files stay `<= 470` NCLOC, helper functions stay `<= 6` parameters, and `cppcheck --enable=warning,style,performance` passes with `0` findings.
- Every new positive test case must roundtrip via OPSIN 2.8.0 (RDKit InChIKey match) and remain deterministic across `5` graph-permutation seeds.

## 4. Verified WS1 (v168) Scorecard

- **Git state:** Phase 19 WS3 (`v167`) committed at `31d27413` and pushed (`ce76fe47..31d27413`) to `origin/phase10-iupac`; Phase 20 WS1 (`v168`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Functional classes added (`5` families, `58` OPSIN-verified positive cases x `5` seeds + `3` preservation checks + `9` negative pins):**
  1. Peroxycarboxylate esters (`R-C(=O)-O-O-R'`, `IupacSpecialtyPeroxySelenoamideArsenicNamer.cpp`, preserving `CC(=O)OO`, `OOC(=O)c1ccccc1`, `CCOOCC`, and `CC(=O)OOC(=O)C`)
  2. Selenocarboxamides & selenoureas (`-eselenoamide`, `-carboselenoamide`, `selenourea`, `1,3-...selenourea`)
  3. Triorganyl borates (`<esters> borate`, preserving `COB(C)OC` `dimethoxy(methyl)borane` and rejecting `CB(C)C`)
  4. Achiral organoarsenic(V) & As(III) oxyesters (triorganyl arsenates/arsenites, symmetrical arsonates/arsinates, rejecting chiral 4-domain As(V)/As(III) centers and preserving `C[As](=O)(C)C` `trimethylarsane oxide`)
  5. `N`-Substituted carbonimidates & carbonimidothioates/dithioates (`-carbonimidate`, `-carbonimidodithioate`, `O-... S-... N-...carbonimidothioate`, rejecting unsubstituted `COC(=N)OC`)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtyPeroxySelenoamideArsenicNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtyPeroxySelenoamideArsenicNamer.cpp`: `421` lines (`406` NCLOC `<= 470`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `484` lines (`444` NCLOC `<= 470`, hosting shared `spec*` helpers)
  - `MODULAR_AUDIT (80 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `13,573` lines (`< 15,000`)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,168 passed, 0 failed` (`+128` `WS1_P20` checks)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS1_P20`): `58/58` exact match
  - `FDA 3,311` corpus (`v167_audit.tsv -> v168_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v167_out.tsv -> beyond_fda_v168_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 5. Verified WS2 (v169) Scorecard

- **Git state:** Phase 20 WS1 (`v168`) committed locally at `523e2d52` (`phase10-iupac`, not pushed); Phase 20 WS2 (`v169`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Functional classes added (`5` families, `55` OPSIN-verified positive cases + `3` preservation checks + `8` negative pins):**
  1. Achiral `O`-organyl phosphorodihalidates & phosphorohalidothioates (`IupacSpecialtyPhosphorohalidateThioanhydrideGermaneNamer.cpp`, preserving `CC(OP(OC(C)C)(F)=O)C` `bis(1-methylethyl) phosphorofluoridate` and rejecting chiral mixed-halogen/mixed-ester centers)
  2. Symmetrical & unsymmetrical acyclic carboxylic thioanhydrides (`<stem> thioanhydride`, `<stem1> <stem2> thioanhydride`)
  3. Achiral unsubstituted & `N,N'`-symmetrical sulfinimidamides (`-sulfinimidamide`, `N,N'-...-sulfinimidamide`, rejecting non-degenerate chiral pyramidal S(IV) centers)
  4. Achiral phosphoric & phosphorothioic triamides (`phosphoric triamide`, `phosphorothioic triamide`, preserving `S=P(N1CC1)(N1CC1)N1CC1` and `O=P(N)(NC)NCC` substitutive fallback)
  5. Achiral mononuclear organogermanes & organostannanes (`Z=32` `germane`, `Z=50` `stannane`, rejecting inorganic `Cl[Ge](Cl)(Cl)Cl`, dinuclear `Ge-Ge`, and 4-distinct-ligand chiral centers)
- **Static analysis & modularity:**
  - `cppcheck --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (`IupacSpecialtyPhosphorohalidateThioanhydrideGermaneNamer.cpp`, `IupacSpecialtyFunctionalNamer.cpp`): `0` findings
  - `IupacSpecialtyPhosphorohalidateThioanhydrideGermaneNamer.cpp`: `447` lines (`429` NCLOC `<= 470`)
  - `IupacSpecialtyFunctionalNamer.cpp`: `485` lines (`445` NCLOC `<= 470`)
  - `MODULAR_AUDIT (81 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0`
  - `IupacNamer.cpp`: `13,578` lines (`< 15,000`)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,289 passed, 0 failed` (`+121` `WS2_P20` checks; `GERMANE_ME`/`STANNANE_ME` `minPermSeeds = 1` as 2 heavy atoms have `2! - 1 = 1` non-identity permutation)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS2_P20`): `55/55` exact match
  - `FDA 3,311` corpus (`v168_audit.tsv -> v169_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v168_out.tsv -> beyond_fda_v169_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)

## 6. Verified WS3 (v170) Scorecard

- **Git state:** Phase 20 WS2 (`v169`) committed locally at `b09997d3` (`7` files changed on `phase10-iupac`, not pushed); Phase 20 WS3 (`v170`) verified and left uncommitted in working tree (`tests/data/iupac/golden/baseline.csv` and `src/app/IupacChargedNamer.cpp` untouched).
- **Sub-`10,000`-line modular extraction (`18` new `src/app/Iupac*.cpp` modules, `src/app/IupacNamer.cpp` `13,578 -> 8,892` lines, delta `-4,686`):**
  - `IupacRetainedCageNamer.cpp` (`425` lines / `399` NCLOC)
  - `IupacBicyclicPhase27Prep.cpp` (`373` lines / `356` NCLOC)
  - `IupacBicyclicPhase27Assemble.cpp` (`248` lines / `227` NCLOC)
  - `IupacPolyVonBaeyerPolyspiroNamer.cpp` (`364` lines / `344` NCLOC)
  - `IupacDispiroSpirobiBicyclicNamer.cpp` (`332` lines / `293` NCLOC)
  - `IupacTwoRingSpiroEpoxyPolySpiroNamer.cpp` (`325` lines / `298` NCLOC)
  - `IupacFusionTopologyPolyAssemblyNamer.cpp` (`332` lines / `312` NCLOC)
  - `IupacLinearRingAssemblyNamer.cpp` (`202` lines / `194` NCLOC)
  - `IupacBridgedFusedPolycyclicNamer.cpp` (`299` lines / `287` NCLOC)
  - `IupacPeriFusedPolycyclicNamer.cpp` (`253` lines / `247` NCLOC)
  - `IupacBenzoHeteroPurineNamer.cpp` (`223` lines / `205` NCLOC)
  - `IupacPentalenePyrrolizineNamer.cpp` (`241` lines / `219` NCLOC)
  - `IupacQuinolizineHeteroBicyclicNamer.cpp` (`232` lines / `225` NCLOC)
  - `IupacSymmetricMultiplicativePairNamer.cpp` (`187` lines / `178` NCLOC)
  - `IupacPhase44FusedChainNamer.cpp` (`276` lines / `266` NCLOC)
  - `IupacPhase44DisjointMultiRingNamer.cpp` (`225` lines / `221` NCLOC)
  - `IupacPhase3DirectRingPairNamer.cpp` (`314` lines / `300` NCLOC)
  - `IupacPhase3BiphenylAndNaphthaleneNamer.cpp` (`188` lines / `184` NCLOC)
- **Static analysis & modularity:**
  - `cppcheck -j 8 --enable=warning,style,performance --suppress=useStlAlgorithm --suppress=noExplicitConstructor:src/app/NamingTypes.h` (all `18` new modules): `0` findings
  - `MODULAR_AUDIT (99 files)`: `max_ncloc = 466 <= 470`, `bad_params = []` (`<= 6` parameters)
  - `HYGIENE_HITS`: `0` (new WS3 files checked including comments)
  - `IupacNamer.cpp`: `8,892` lines (`< 10,000`, `1,108` lines headroom)
- **Test & benchmark results:**
  - `iupac_namer_test.exe`: `4,341 passed, 0 failed` (`+52` `WS3_P20` checks: `25` positive cases x `5` permutation seeds + `2` negative pins)
  - `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`): `809 passed, 0 failed, 0 pin mismatches` (`3,121` determinism seeds verified, `924` skipped, `0` known pre-existing failures)
  - `CTest`: `30/30` non-golden/non-namer targets passed (`32/32` total, `31.60s`)
  - `OPSIN 2.8.0` InChIKey roundtrip (`WS3_P20`): `25/25` exact match
  - `FDA 3,311` corpus (`v169_audit.tsv -> v170_audit.tsv`): `3,268/3,311` named (`diffs = 0`, `gains = 0`, `losses = 0`)
  - `Beyond-FDA 132` corpus (`beyond_fda_v169_out.tsv -> beyond_fda_v170_out.tsv`): `128/132` named (`diffs = 0`, `gains = 0`, `losses = 0`)
