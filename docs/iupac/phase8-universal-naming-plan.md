# Phase 8: Universal Stereochemistry Fidelity, Multi-Ring Assembly, Charged & Heteroatom Naming Plan

**Goal:** Close the remaining organic IUPAC coverage gap in `IupacNamer` (`v121` post-PR#17 baseline: `2,874 / 3,311` = `86.80%`, `437` REJECTED — of which `~403` are nameable organics and `~34` are non-organic/elemental/noble-gas/radical cases — with `0` crashes and `0` hangs) through five disciplined, general architectural workstreams raising FDA desalted drug naming toward `~95%–96.5%` (`~3,145–3,195 / 3,311`), with zero hardcoded drug names/SMILES and zero golden pin regressions.

---

## Verified Baseline (`852bb059` / `v121`)

| Suite / Benchmark | Result |
| :--- | :--- |
| `iupac_namer_test.exe` | **2039 passed, 0 failed** |
| `iupac_golden_test.exe` (`IUPAC_GOLDEN_DETERMINISM=1`) | **809 passed, 0 failed, 0 pin mismatches**, **0 known pre-existing failures** (`3121` seeds verified) |
| Affected CTest subset | **4 / 4 passed** (`30 / 30` full CTest verified on identical IUPAC code) |
| `v121` FDA 3,311-drug sweep (`852bb059`) | **2,874 NAME (86.80%), 437 REJECTED, 0 CRASH, 0 HANG** |

---

## Global Constraints & Invariants

1. **Structural generality only:** Never hardcode drug names, ChEMBL IDs, or SMILES in production `src/app/` code. Every fix must implement genuine IUPAC Blue Book (P-14, P-15, P-21–P-25, P-31, P-41–P-45, P-62–P-67, P-72–P-77, P-92–P-93) logic.
2. **CIP Fidelity & Determinism:** Never drop, approximate, or silence stereodescriptors. Any CIP fallback must activate only when Indigo's CIP perception fails (`indigoAddCIPStereoDescriptors < 0`) and must match Indigo 100% on an explicit unit equivalence suite. All outputs must remain atom-order deterministic.
3. **Verification gates after every workstream:**
   - Full build: `mingw32-make -C build -j4 all` (`exit 0`, including `smiles_driver_v72.exe`).
   - Unit tests: `iupac_namer_test.exe` (`0` failed).
   - Golden + determinism: `IUPAC_GOLDEN_DETERMINISM=1 iupac_golden_test.exe` (`809/809`, `0` pin mismatches, `0` known pre-existing failures; zero edits to `tests/data/iupac/golden/baseline.csv`).
   - Full CTest: `ctest --test-dir build --output-on-failure` (`30/30`).
   - Live FDA sweep (`v122`..`v126` via `smiles_driver_v72.exe --batch`): `0 lost` vs prior baseline, `0` crashes, `0` hangs.
4. **Git discipline:** Work on local branch `phase8-iupac`; do not commit or push Phase 8 changes to PR #17's fork branch or upstream unless explicitly requested.

---

## `v121` Rejection Audit (`437` Remaining Rows)

| Workstream | Scope & Target Structural Clusters | `v121` Rows | Target Gain |
| :--- | :--- | :---: | :---: |
| **WS1** | **Full Stereochemistry Propagation & Pure-C++ IUPAC 2013 CIP Fallback:** `indigoAddCIPStereoDescriptors < 0` fallback (`32` rows: 17-ethynyl steroids, tropanes with pseudoasymmetric `C3`, vitamin D secosteroids); fused-parent/retMC/phase35/linear/branching stereo propagation (`~20` rows); ester O-alkyl, N-substituted amine/diamine, spiro (plus `attachNodesSeen` fix for `ROLAPITANT`), carbamate, urea, azo `-N=N-` `(E)/(Z)`, guanidine `C=N` `(E)/(Z)`, oxime/exocyclic alkene/chiral sulfoxide | `86` (`74` guard + `12` branch/`E,Z`) | `+55 to +80` |
| **WS2** | **Multi-Ring, Bridged, Macrocycle & Fused Lactam Assembly:** multi-ring `<50a` topological bottlenecks (`68`), macrocycles `>=50a` (`15`), fused lactams/pyridones/pyrimidinones (`12`), amide/ketone/azo multi-ring (`9`) | `104` | `+60 to +80` |
| **WS3** | **Charged, Zwitterionic, Azinium & Quaternary Expansion:** single/bis/multi-quaternary `[N+]` (`31`), pyridinium/quat zwitterions & N-oxides (`15`), aromatic `[n+]` & iminium `=[N+]` (`16`), oxyanions/sulfonium/isotope-anions (`13`) | `75` | `+45 to +60` |
| **WS4** | **Substituent, Ester O-Alkyl, Polyamine & P-44 Seniority Gaps:** `Unrecognized or unsupported substituent on ring.` (`~24`), `Unsupported ester alkyl group.` (`~12`), `Substituted amine/hydrazine substituents...` (`~13`), P-44 chain-as-parent seniority (`~8`) | `~57` | `+35 to +50` |
| **WS5** | **Specialty Heteroatoms, Cages, Remaining Organic Tail & Final Verification:** boron/silicon/selenium/arsenic/phosphorus edge shapes, rare cages/bridged heterocycles, remaining organic long tail | `~81` (`~47` organic + `~34` out-of-scope inorganic/noble-gas/radical) | `+20 to +40` |

---

## Success Target Summary

| Milestone | Expected Coverage (`3,311` FDA) |
| :--- | :---: |
| Baseline (`v121`) | **2,874 (86.80%)** |
| After WS1 (`v122`) | **~2,930 – 2,954 (~88.5% – 89.2%)** |
| After WS2 (`v123`) | **~2,990 – 3,034 (~90.3% – 91.6%)** |
| After WS3 (`v124`) | **~3,040 – 3,094 (~91.8% – 93.4%)** |
| After WS4 (`v125`) | **~3,080 – 3,144 (~93.0% – 95.0%)** |
| After WS5 (`v126`) | **~3,115 – 3,185 (~94.1% – 96.2%)** |
