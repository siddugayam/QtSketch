# Phase 9: Remaining Organic Tail, Charged Isotopes, Mesoionics, Bridged/Polycyclic Fused Systems & Rare Classes Plan

**Baseline (`a370877e` / `v128`, post-Phase 8 WS7):** `3,245 / 3,311` (`98.01%`) desalted FDA drugs named cleanly, with `0` crashes, `0` hangs, `2,433 / 2,433` unit tests, `809 / 809` golden pins + `3,121` determinism seeds verified (`0` known failures), and `30 / 30` CTest passing.

---

## `v128` Remaining `66` Rejections Audit (`54` unique SMILES)

| Bucket | Rows | Unique SMILES | Scope Decision |
| :--- | :---: | :---: | :--- |
| Zero-carbon inorganics, metals, silicates, S/P inorganics, noble gases, `Ra`/`Xe`/`Kr`/`He`/`Al`, `[N]=O` radical | `35` | `30` | Permanently out of scope (non-organic / noble gas / inorganic mineral / radical) |
| Pinned negative guards (`EDETATE` x4, `GALLAMINE` x2, `GABAPENTIN ENACARBIL`, `SULFINPYRAZONE`) | `8` | `4` | Intentionally kept rejected (golden & unit negative pins) |
| **Actionable unpinned organic FDA drugs** | **`23`** | **`20`** | **Target of Phase 9 WS1–WS3** |

Target coverage after Phase 9: **`3,268 / 3,311` (`98.70%` overall, `100.00%` of unpinned organic FDA drugs)** — zero hardcoded drug names, ChEMBL IDs, or SMILES; zero golden pin regressions; 5-seed atom-order permutation determinism verified.

---

## Workstreams

| Workstream | Scope & Target Organic Classes | Target Rows | Target Coverage |
| :--- | :--- | :---: | :---: |
| **WS1** | **Exocyclic Guanidine-Amine, Locant-Resolved Charged Isotopes, Mesoionic Oxadiazolium-Azanides, and Endocyclic Iminium Polymethine Inner Salts:** `=C(NH2)2` on ring-parent amines (`FAMOTIDINE`); quaternary `[N+]` `N-methyl` and `sulfanyl`-probe locant-resolved charged halogen isotopes (`CHOLINE C-11`, `IOTHALAMATE SODIUM I 125`, `ROSE BENGAL SODIUM I 131`); mesoionic oxadiazolium-5-aminide carbamates (`MOLSIDOMINE`); multi-`sulfo` `applyOxyAcidAnionList` + endocyclic `[N+](R)=C` iminium polymethine inner salts (`INDOCYANINE GREEN` x2, `PAFOLACIANINE` x2) | **+9** | `3,254 / 3,311` (`98.28%`) |
| **WS2** | **Bridged-Fused Polycyclics (R<=9, P-25.4), Dispiro Substituents, Polycyclic Quat/Bis-Quat & Spiro-Heptacyclic Esters:** unbranched linear monocyclic polyspiro substituents (`VANZACAFTOR`), polycyclic von Baeyer `R<=9` / `V<=48` (`ERIBULIN` x2, `MIDOSTAURIN`), single/bis-quaternary `[N+](C)(C)` on multi-`aza` polycyclics (`TUBOCURARINE` x2, `METOCURINE` x2), and spiro-heptacyclic alkaloid esters (`TRABECTEDIN`, `LURBINECTEDIN`) | **+10** | `3,264 / 3,311` (`98.58%`) |
| **WS3** | **Macrocyclic Glycopeptide Biphenyl-Aryl Ether Cores:** polycyclic von Baeyer `V_ring <= 56` (`pentaconta-` cores) and 5-ring (`<= 32`-phase) canonical Kekule enumeration (`VANCOMYCIN` x2, `ORITAVANCIN` x2) | **+4** | `3,268 / 3,311` (`98.70%`) |
