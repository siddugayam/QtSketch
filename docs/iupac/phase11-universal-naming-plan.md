# Phase 11: Universal IUPAC-2013 Naming Closure Plan

## Baseline (`v139` — Phase 10 Exit, Commit `b8a61f72`)

- **FDA Batch Coverage:** `3,268 / 3,311` (`98.70%`), `LOST: 0`
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`):**
  - `EXACT_INCHIKEY`: `2,836` (`86.78%`)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `12` (`0.37%`)
  - `FORMULA_DIFF`: `8` (`0.24%`)
  - `OPSIN_PARSE_FAIL`: `411` (`12.58%`, comprising `249` anionic `(1-)`/`(2-)` suffixes, `44` pseudoasymmetric `r`/`s`, `26` isotope prefixes, `72` `FUSED_NUM_BRACKET`, `18` `OTHER_PARSE_FAIL`, `1` `VON_BAEYER_SYNTAX`, `1` `CATION_IUM_SYNTAX`)
  - `RDKIT_PARSE_ERR`: `0`
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` drugs):** `3,173 / 3,224` (`98.42%`, `51` mismatches)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** `809 / 809` (`0` pin mismatches, `3,121` seeds verified, `0` known failures)
- **Unit Tests:** `2,614 / 2,614` (`0` failed)
- **CTest Suite:** `30 / 30` (`100%`)

---

## Workstreams

### WS1 (`v140`): Remaining Connectivity, Formula & Non-Fused Grammar Closure
- **Target:** `+15` `EXACT_INCHIKEY` (`2,836 -> 2,851`, `87.24%`), `0` regressions, `809 / 809` golden pins preserved.
- **Scope:**
  - **WS1.1:** Digit-prefixed `-sulfonyl` parenthesization in `nameSubstituentSubtree` and monoanionic `(hydroxy(oxido)phosphoryl)oxy` hydrogen-phosphate ester naming (`DALFOPRISTIN`, `FOSNETUPITANT`).
  - **WS1.2:** Monocyclic heteroaromatic `<locant>-oxide` (`MINOXIDIL`, `ACIPIMOX`) and substituent-ring `<loc>-oxido...-<loc>-ium-<attach>-yl` (`ARIMOCLOMOL` x2, `OPICAPONE`), preserving Golden Rows 693 & 694 (`N,N-dimethylmethanamine N-oxide`, `7-chloro-2-methylamino-5-phenyl-3H-1,4-benzodiazepine N-oxide`).
  - **WS1.3:** Peri-fusion heteroatom unlettered integer locants (P-25.3.3.1.2) and odd-parity oxo indicated-H (`OFLOXACIN` / `LEVOFLOXACIN` x3).
  - **WS1.4:** 2-ring peripheral numbering fusion-carbon locant tie-break (P-25.3.3.1.2; `DORZOLAMIDE` x2).
  - **WS1.5:** Exocyclic imine-ring amide (`-2(3H)-ylidene`; `METHAZOLAMIDE`).
  - **WS1.6:** `GENERAL_HETEROCYCLE` substituent heteroatom-priority numbering (P-14.4 > P-29.3.2.2) and aromatic-marked oxo-heterocycle hydro prefixes (`DORAVIRINE`, `RESMETIROM`, plus true IUPAC numbering on `OPICAPONE`, `TALAZOPARIB`, `DEUCRAVACITINIB`, `LESINURAD`, `NALDEMEDINE`, `FEZOLINETANT`).

### WS2: Retained 2-Ring Base & `dibenzo` Fusion Alignment
- **Target:** `~50–65` `EXACT_INCHIKEY` gains + `~18` determinism fixes.
- **Scope:** `dibenzo[b,f]`/`dibenzo[b,e]`/`dibenzo[a,d]`/`dibenzo[b,d]` and retained 2-ring base (`chromene`/`indole`/`benzothiazole`) IUPAC-2013 fusion alignment while guarding the 13 `benzo[1,2-` golden pins.

### WS3: Tricyclic Benzodiazepine, Saturated Fusion Prefixes & Determinism Hardening
- **Target:** `>= 99.5%` 3-seed FDA determinism invariance.
- **Scope:** Tricyclic benzodiazepine & peri-fused retained ring closure (`TALAZOPARIB`, `CLOFAZIMINE`, `CONIVAPTAN`, `FLUMAZENIL`/`MIDAZOLAM`/`ALPRAZOLAM`/`TRIAZOLAM`/`ESTAZOLAM`/`BROTIZOLAM`/`REMIMAZOLAM`/`NEVIRAPINE`), saturated fusion prefix conversion (`piperidino`/`pyrrolidino` -> `pyrido`/`pyrrolo` + `hydro`: `VALBENAZINE`, `PHYSOSTIGMINE`, `IRINOTECAN`, `TOPOTECAN`, `ENSIFENTRINE`), and remaining determinism hardening (`NATEGLINIDE`/`CARIPRAZINE` CIP `r/R`, `IRBESARTAN` `spiro[4.4]`, `PHENOLPHTHALEIN`/`OLAPARIB`/`PENTETIC ACID`/`TRIENTINE`).

### WS4: Phase 11 Release Gate
- **Target:** `>= 90%` OPSIN `EXACT_INCHIKEY`, `>= 99.5%` 3-seed FDA determinism, `809 / 809` golden pins, `30 / 30` CTest.

---

## Verified WS1 (`v140`) Scorecard

- **FDA Batch Coverage:** `3,268 / 3,311` (`98.70%`), `LOST: 0`
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`, vs `v139`):**
  - `EXACT_INCHIKEY`: **`2,851`** (`87.24%`) — **`+15` exact gains**, **`0` regressions**:
    - `OFLOXACIN`, `LEVOFLOXACIN ANHYDROUS`, `LEVOFLOXACIN` (x3: peri-fusion integer heteroatom locants + `7H-` odd-parity oxo indicated-H)
    - `DORZOLAMIDE`, `DORZOLAMIDE HYDROCHLORIDE` (x2: 2-ring fusion-carbon locant tie-break)
    - `MINOXIDIL`, `ACIPIMOX`, `ARIMOCLOMOL`, `ARIMOCLOMOL CITRATE`, `OPICAPONE` (x5: monocyclic `<locant>-oxide` + substituent `1-oxidopyridin-1-ium-3-yl`)
    - `METHAZOLAMIDE` (exocyclic `N=c` amide `1,3,4-thiadiazol-2(3H)-ylidene`)
    - `DORAVIRINE`, `RESMETIROM` (oxo-triazole dihydro & oxo-triazine tetrahydro + heteroatom-priority numbering)
    - `DALFOPRISTIN` (`(2-diethylaminoethanesulfonyl)` parenthesization)
    - `FOSNETUPITANT` (`[hydroxy(oxido)phosphoryl]oxymethyl` + `{...}` bracket-upgrade regex support)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `6` (`0.18%`)
  - `FORMULA_DIFF`: `4` (`0.12%`)
  - `OPSIN_PARSE_FAIL`: `406` (`12.42%`)
  - `RDKIT_PARSE_ERR`: `0`
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** **`809 passed, 0 failed, 0 pin mismatches`**, **`3,121` seeds verified** (`924` skipped, `0` known pre-existing failures)
- **Unit Tests (`iupac_namer_test.exe`):** **`2,638 passed, 0 failed`** (includes `17` updated IUPAC-2013 expectations + `12` exact + `12` 5-seed determinism `WS1_P11` tests)
- **Full CTest Suite:** **`30 / 30` passed (`100%`)**
- **Hygiene:** `tests/data/iupac/golden/baseline.csv` untouched; `0` hardcoded drug names, ChEMBL IDs, or SMILES in `268` added non-comment lines of `src/app/`

---

## Verified WS2 (`v141`) Scorecard

- **Commit Status:** Committed locally on `phase10-iupac` (`53e6d733`, over WS1 commit `f9c76f77`)
- **FDA Batch Coverage:** `3,268 / 3,311` (`98.70%`), `LOST: 0`
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`, vs `v140`):**
  - `EXACT_INCHIKEY`: **`2,901`** (`88.77%`) — **`+50` exact gains**, **`0` regressions**:
    - `dibenzo[x,y]` IUPAC-2013 fusion (`1,2-` removed), `[7]annulene`, bracketed `[1,4]` root locants, end-ring peripheral numbering (`requireEndRingStart`), `fusionCarbonLocants` bridgehead tie-break, multi-bridgehead central-ring hydrogenation (`THIEPINE`, `OddRuns==2`), `CLOZAPINE` `5H-`, `CARPROFEN` `9H-carbazole` routing, linear `AMSACRINE` `acridin-9-yl` preservation vs angular `PARITAPREVIR` `dibenzo[b,d]pyridin-6-yl`: all `48` `dibenzo` FDA drugs hit `EXACT_INCHIKEY` (`IMIPRAMINE`, `CLOMIPRAMINE`, `DESIPRAMINE`, `TRIMIPRAMINE`, `LOFEPRAMINE`, `CARBAMAZEPINE`, `OXCARBAZEPINE`, `ESLICARBAZEPINE`, `NORTRIPTYLINE`, `AMITRIPTYLINE`, `CYPROHEPTADINE`, `PROTRIPTYLINE`, `CYCLOBENZAPRINE`, `AMINEPTINE`, `BUTRIPTYLINE`, `CLOZAPINE`, `DIBENZEPIN`, `LOXAPINE`, `AMOXAPINE`, `QUETIAPINE`, `DOXEPIN`, `OLOPATADINE`, `DOTHIEPIN`, `DRONABINOL`, `NABILONE`, `CHLORPROTHIXENE`, `CLOMACRAN`, `CARPROFEN`, `PARITAPREVIR`)
    - Multi-bridgehead azepine hydrogenation also fixed `CONIVAPTAN` / `CONIVAPTAN HYDROCHLORIDE` (`+2` -> `1,4,5,6-tetrahydro`)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `6` (`0.18%`)
  - `FORMULA_DIFF`: `2` (`0.06%`)
  - `OPSIN_PARSE_FAIL`: `358` (`10.95%`)
  - `RDKIT_PARSE_ERR`: `0`
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,223` valid named triples):** **`3,201 / 3,223` (`99.32%`, `22` mismatches)** — `-29` mismatches from `v139` (`51`); **`0` `dibenzo` mismatches**
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** **`809 passed, 0 failed, 0 pin mismatches`**, **`3,121` seeds verified** (`924` skipped, `0` known pre-existing failures)
- **Unit Tests (`iupac_namer_test.exe`):** **`2,684 passed, 0 failed`** (`14` updated IUPAC-2013 expectations + `23` exact + `23` 5-seed determinism `WS2_P11` tests)
- **Full CTest Suite:** **`30 / 30` passed (`100%`)** (`182.35 sec`)
- **Hygiene:** `tests/data/iupac/golden/baseline.csv` untouched; `0` forbidden literals in `222` added non-comment lines of `src/app/`

---

## Verified WS3 (`v142c`) Scorecard

- **Commit Status:** Committed locally on `phase10-iupac` (`610348ff`, over WS2 commit `53e6d733`)
- **FDA Batch Coverage:** `3,268 / 3,311` (`98.70%`), `LOST: 0`
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`, vs `v141b`):**
  - `EXACT_INCHIKEY`: **`2,934`** (`89.78%`) — **`+33` exact gains**, **`0` regressions**:
    - Benzodiazepine / triazolobenzodiazepine / thienotriazolodiazepine fusion + general peripheral numbering (`clockwisePerimeter` + `[1,4]` bracketing + `2',3'` priming + `internalDoubleNodes` boundary + `bheadsAll` NH exclusion): `FLUMAZENIL`, `NEVIRAPINE`, `TRIAZOLAM`, `MIDAZOLAM` (x2), `ALPRAZOLAM`, `BROTIZOLAM`, `ESTAZOLAM`, `REMIMAZOLAM` (x2), `OLANZAPINE`, `ALCAFTADINE`
    - Saturated heterocycle reclassification (`PYRROLIDINE`/`PIPERIDINE`/`PYRIMIDINE` -> `PYRROLE`/`PYRIDINE`/`PYRIMIDINE` + hydro + sp3 bridgehead carbons + `hasFusionHeteroatomN` `benzo[x]` short-form): `PHYSOSTIGMINE` (x2), `ETODOLAC`, `ALOSETRON` (x2), `TETRABENAZINE`, `BENZQUINAMIDE` (x2), `VALBENAZINE` (x2), `ENSIFENTRINE`
    - 5-ring-center bidirectional perimeter (`allowBothDirections`) & `requireEndRingStart` & keto-pyran `ihNodes` & `FURAN` `b.cType`: `QUIZARTINIB` (x2), `METHOXSALEN`, `TRIOXSALEN`, `AMLEXANOX`, `FLORTAUCIPIR`
    - Peri-fusion bond-letter orientation + carbon-first even-parity NH `hydroNodesMC`: `TALAZOPARIB` (x2) (`RUCAPARIB` x2 preserved)
    - Quaternary monocyclic `N`-locant validation & `)` predecessor handling: `DIPHEMANIL` (x2)
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `3` (`0.09%`) — `CHLORDIAZEPOXIDE` (x2), `CLOFAZIMINE`
  - `FORMULA_DIFF`: **`0`** (`0.00%`)
  - `OPSIN_PARSE_FAIL`: `330` (`10.10%`)
  - `RDKIT_PARSE_ERR`: `0`
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` valid named triples):** **`3,207 / 3,224` (`99.47%`, `17` mismatches)** — `-6` mismatches vs `v141` (`FIXED`: `PHENOLPHTHALEIN`, `IRBESARTAN HYDROCHLORIDE`, `PINAVERIUM` x2, `BUTENAFINE` x2; `NEW_MM: 0`)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** **`809 passed, 0 failed, 0 pin mismatches`**, **`3,121` seeds verified** (`924` skipped, `0` known pre-existing failures)
- **Unit Tests (`iupac_namer_test.exe`):** **`2,724 passed, 0 failed`** (`17` updated IUPAC-2013 expectations + `20` exact + `20` 5-seed determinism `WS3_P11` tests)
- **Full CTest Suite:** **`30 / 30` passed (`100%`)** (`172.67 sec`)
- **Hygiene:** `tests/data/iupac/golden/baseline.csv` untouched; `0` forbidden literals in `457` added non-comment lines of `src/app/`

---

## Verified WS4 (`v143`) Release Gate Scorecard

- **Commit Status:** Uncommitted & unpushed on `phase10-iupac` (over WS3 commit `610348ff`)
- **FDA Batch Coverage:** `3,268 / 3,311` (`98.70%`), `LOST: 0` (`CHANGED: 22` vs `v142c`)
- **OPSIN 2.8.0 + RDKit InChIKey Audit (`N = 3,268`, vs `v142c`):**
  - `EXACT_INCHIKEY`: **`2,943 / 3,268`** (**`90.06%`** — clears `>= 90.0%` Release Gate) — **`+9` exact gains**, **`0` regressions**:
    - `MIANSERIN` (`2-methyl-1,2,3,4,10,14b-hexahydrodibenzo[c,f]pyrazino[1,2-a]azepine`): bridgehead trivalent `N` excluded from `hydroNodes` (`hexahydro` vs `heptahydro`)
    - `ASENAPINE`, `ASENAPINE MALEATE` (x2: `5-chloro-2-methyl-2,3,3a,12b-tetrahydro-1H-dibenzo[2,3:6,7]oxepino[4,5-c]pyrrole`): branching `PYRROLIDINE -> PYRROLE` reclassification + odd-hydro `1H-` indicated-H + canonical citation-order tie-break
    - `IRINOTECAN`, `IRINOTECAN HYDROCHLORIDE`, `TOPOTECAN`, `TOPOTECAN HYDROCHLORIDE` (x4: `benzo[5',6']pyrido[2',3':3,4]pyrrolo[1,2-a]pyridine-3,14-dione`): `N >= 4` `PYRROLIDINE -> PYRROLE` reclassification, predecessor-bridgehead start, and `d >= 3` terminal `benzo` own-locant omission
    - `CLOFAZIMINE` (`3-[(1-methylethyl)imino]-2-[(4-chlorophenyl)amino]-5-(4-chlorophenyl)phenazine`): `phenazine` P-25.2.1 Table 2.8 regular peripheral numbering + quinonoid tautomer refinement
    - `LENACAPAVIR`: exact bond-count check in `skeletonMatchRetainedSystem` blocking `5-5-3` tricyclic false match onto bicyclic `indazole`
  - `CONN_MATCH_STEREO_DIFF`: `1` (`0.03%`) — pinned Golden Row 710 (`SULINDAC`)
  - `FORMULA_MATCH_CONN_DIFF`: `2` (`0.06%`) — pinned Golden Row 694 (`CHLORDIAZEPOXIDE` x2)
  - `FORMULA_DIFF`: **`0`** (`0.00%`)
  - `OPSIN_PARSE_FAIL`: `322` (`9.85%`)
  - `RDKIT_PARSE_ERR`: `0`
- **Full-Corpus 3-Seed FDA Determinism (`9,672` rows across `3,224` valid named triples):** **`3,220 / 3,224`** (**`99.88%`**, `4` mismatches) — **`12` mismatches fixed vs `v142c`**, **`0` new mismatches**:
  - Acyl/unsaturated principal-N & rootless carbamate/carbonate canonical `ChainTieKey` tie-breaks (`PENTETIC ACID`, `PENTETATE ZINC TRISODIUM`, `PENTETATE CALCIUM TRISODIUM`, `CARISOPRODOL`, `DEFEROXAMINE MESYLATE`, `TRIMETAZIDINE`, `TRIMETAZIDINE DIHYDROCHLORIDE`, `TRIENTINE HYDROCHLORIDE`, `SOMAPACITAN`, `NEOSTIGMINE`)
  - Deterministic geometric pyramid-parity `r`/`s` on tertiary symmetric 1,4-disubstituted cyclohexanes (`NATEGLINIDE`, `CARIPRAZINE` — chemically exact `(1r,4r)` trans)
- **Golden Test (`IUPAC_GOLDEN_DETERMINISM=1`):** **`809 passed, 0 failed, 0 pin mismatches`**, **`3,121` seeds verified** (`924` skipped, `0` known pre-existing failures)
- **Unit Tests (`iupac_namer_test.exe`):** **`2,752 passed, 0 failed`** (`2` upgraded `IRINOTECAN`/`TOPOTECAN` OPSIN pins + `14` exact + `14` 5-seed determinism `WS4_P11` tests)
- **Full CTest Suite:** **`30 / 30` passed (`100%`)** (`159.47 sec`)
- **Hygiene:** `tests/data/iupac/golden/baseline.csv` untouched; `0` forbidden literals in `753` added non-comment lines of `src/app/`
