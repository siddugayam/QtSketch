# Known issues and how to reproduce them

Last updated 16 December 2026, after the fixes for sections 1 and 2.

The items below were found during the sweeps and not fixed, because each needs a design decision or a larger change than a bug-fix pull request should carry. Where they are known, an item gives the place in the code, the steps that show the fault, and what a fix would involve.

How each item was confirmed is stated on the item:

- **Round trip**: the generated name was parsed back with OPSIN and compared with the input structure.
- **Code reading**: the fault follows from the code as written. The steps describe how it should show in the app and were not run by hand.

## 1. Files and batches

Items 1.1 to 1.6 of the list of 14 December 2026 are fixed: SDF data fields are saved with the structure, batch files are read on a worker thread, records that cannot be read are counted, the recent-file list is a real list, and a byte-order mark no longer costs the first line of a SMILES file. Two limits remain. Both are stated in the app when they apply.

### 1.1 Some batch tools work on the first 500 molecules

- Where: `src/v8_process.cpp`, `getSdfBatchMolfiles`, and the `sdfRecordPicker` handlers in `MainWindow.qml`.
- Find Common Scaffold, R-group decomposition and Export as Image Grid use the first 500 molecules and say so in the result. The record picker also lists the first 500 records. Reaction records are skipped by these tools.
- Rank by Similarity compares every molecule and shows the best 500. Export Batch to File and Align to Scaffold use every record.
- Lifting the limit needs a measurement of time and memory for the scaffold search on large sets.

### 1.2 RDF, SMILES, CML and CDX files are read up to 10,000 records

- Where: `src/app/IndigoService.h`, `kBatchRecordLimit`. The limit was 500 before.
- A note says when a file holds more records.

## 2. Document and canvas

Items 2.1 to 2.9 of the list of 14 December 2026 are fixed. Three points follow from the decisions taken:

- The page size belongs to the document. The value in Settings is the default for new documents only.
- Exports and Copy as Image show atom-map numbers. They leave out R/S labels and attachment-point marks, which the canvas shows.
- On a reaction arrow that points to the left, the text entered as "above" is drawn below the line, on the canvas and in exports alike (`MoleculeLayer.qml`, the arrow text block, and `RenderScene.cpp`, `paintRxnArrows`).

## 3. Chemical names

Rows marked "by reading" were judged wrong by reading the name. The last row is a design choice. Every other row was confirmed by round trip. To reproduce a row, load the SMILES in the app and generate the IUPAC name. "Pinned" means the current output is recorded in `tests/iupac_namer_test.cpp`, so a fix must update that test. The round-trip scripts and result tables are kept outside the repository and can be sent on request.

| Family | Example input | Name produced | Problem |
|---|---|---|---|
| Biguanides | `CN(C)C(=N)NC(N)=N` (metformin) | N-(carbamimidamidoiminomethyl)-N-methylmethanamine | Different connectivity. Phenformin and proguanil fail the same way. |
| Dibenzo seven-membered rings | `c1ccc2c(c1)C=Cc1ccccc1N2` | 1H-dibenzo[1,2-b:1,2-f]azepine | Malformed fusion descriptor and wrong numbering (whole row by reading, as OPSIN cannot parse the name). Also affects imipramine, carbamazepine and amitriptyline. For cyproheptadine the exocyclic double bond is also dropped. |
| Bridged fused rings | `C1C2C=CC1c3ccccc23` | 1,4-methanonaphthalene | "1,4-dihydro" is missing. Four pinned cases (methano, ethano, epoxy). |
| Retained fused names | `c1ccc2ccc3cccnc3c2c1` | phenanthridine | The structure is benzo[h]quinoline. Also three phenanthrolines, phosphanthridine, and 3H-pyrrolizine (should be 1H). |
| Three-ring fused heterocycles | `o1ccc2nc3ccsc3c(C)c12` | 5-methylfuro[3,2-b]thieno[2,3-e]pyridine | Different connectivity. Eight pinned cases, ofloxacin among them. |
| Compound amino prefixes | `CN(CC)CCC(=O)O` | 3-ethyl(methyl)aminopropanoic acid | Parsed as a different structure. The unambiguous form is 3-[ethyl(methyl)amino]propanoic acid. Also bromhexine, chlorambucil, triethanolamine. A direct fix was tried and taken back: later naming steps inspect the prefix text, and the change altered the parent chosen for other names. |
| Ring-ene substituent | `C[C@H](C1CCCCC1)C1=CCCCC1` | …1-(cyclohex-1-yl)… | "en" is missing (by reading). |
| N-oxides | minoxidil, chlordiazepoxide | "… N-oxide" | No locant, so the oxidised nitrogen is not identified. |
| Amide nitrogen | `NC(=O)N1CCC(CC1)C(=O)NC` | N-methylpiperidine-1,4-dicarboxamide | The name does not say which nitrogen carries the methyl group. |
| Indicated hydrogen | `S=c1cc[nH]cc1` | pyridine-4-thione | "1H" is missing. |
| Acylamino written as "(R)amido" | Ala-Ala, penicillin G | …[(phenylmethyl)amido]… | Not IUPAC form, and OPSIN cannot parse it. Pinned in the tests. |
| Neutral metal with neutral acid | `CC(=O)O.[Na]` | sodium ethanoate | The drawing is acetic acid plus sodium metal. Listed as a design choice. |

Two further points:

- At least one refusal message gives the wrong reason. Triphenylphosphine oxide is refused as a "fused, bridged, spiro" system.
- `cloneHasEffectiveCipCenter` in `src/app/IupacNamer.cpp` ranks substituents on aromatic bonds. A correct ranking needs a second, dearomatized copy of the molecule, because the same copy is used for the cis/trans check that follows. Seen in the code. No structure that fails because of it has been found.

## 4. Mass spectra

All confirmed by code reading.

- **MSP record with a charge and no precursor m/z** (`src/app/ms/MspReader.cpp`, the block that pushes `curPrec`). A record with `Charge:` or `Precursor_type:` and no `PrecursorMZ:` gains a precursor that holds only a charge. The condition is explicit in the code. Decide whether a charge-only precursor is wanted in the exported mzML.
- **Activation methods outside the built-in list are dropped on import.** Import an mzML file whose precursor uses an activation term the reader does not list, export it, and compare the `<activation>` elements.
- **No option for 64-bit intensities on export** (`MSFacade.cpp`, `exportMzmlToUrl`). Intensities are written as 32-bit floats. Writing 64-bit whenever 32-bit loses precision was tried and taken back, because most measured values lose a little precision at 32 bits and the rule would have switched most exports (the share was not measured).
- **MGF, MSP and DTA imports record an isolation window** whose target is the precursor m/z, although these formats do not state one (`MgfReader.cpp`, `MspReader.cpp`, `DtaReader.cpp`). An exported mzML then carries a window the source file never gave. Decide whether to leave the window out.
- Test coverage gap, not a fault: the test data hold no file written by OpenMS or Pyteomics.

## 5. Biopolymer classes

As of 12 December 2026 only the sequence preview and the input guards are reachable from the app. The other classes under `src/app/molecule/Biopolymer*.cpp` are used by tests only. The first row below can be seen in the app (Preview as Sequence View with a FASTA text that holds an unknown letter or two records). The other rows cannot be seen in the app yet and have no steps. All were found by code reading.

| File | Fault |
|---|---|
| `BiopolymerSequenceView.cpp` (reachable) | The preview drops unknown letters, joins the neighbours, and flattens a multi-record FASTA into one chain. |
| `BiopolymerConnectionExtended.cpp` | The extended-connection map is keyed by extension id and erased by type id. |
| `BiopolymerEditCommands.cpp` | Add Chain and Add Residue do not redo (ids and atoms are not restored). |
| `BiopolymerImportCommands.cpp` | The document is cleared before the input is parsed, and the restore on failure is lossy. |
| `BiopolymerExportSession.cpp` | HELM written for DNA and RNA is invalid. Extended connections are not exported or saved. |
| `BiopolymerImportSession.cpp` | An explicit "sequence" merges comma-separated chains. Resolved ambiguous symbols are stored as three-letter codes and corrupt FASTA output. `autoResolve` clears every error. Nucleotides get amino-acid labels. FASTA accepts residues that are invalid for the chain type. |
| `BiopolymerTerminal.cpp` | `setNTerminal` and `setCTerminal` delete the old terminal before validating the new one. |
| `BiopolymerModification.cpp` | The validator ignores the residue symbol. |
| `BiopolymerWorkspace.cpp` | Sync merges chains and wipes the live preview on construction. |
| `BiopolymerExportCommands.cpp` | Every FASTA record is named "Document". |

## 6. Packaging and release

- `packaging/macos/make_app.sh` stops when `macdeployqt` exits with an error code. The macOS job on GitHub passes with this check. The script has not been run against a local Homebrew Qt. If `macdeployqt` exits non-zero on a warning in that setup, the local build stops.
- The bundle check in the release workflow (the `otool` step under "Package & verify .app and .dmg") looks for libraries that point outside the bundle. It does not check that every required library is inside the bundle, so a package with a missing library passes. Found by code reading.
- The release workflow downloads linuxdeploy from a link that always points to the newest build and does not compare the file with a published checksum. Pinning a release and comparing its SHA-256 removes the unpinned download. Found by code reading.
