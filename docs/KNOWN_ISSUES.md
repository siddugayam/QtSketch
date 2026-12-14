# Known issues and how to reproduce them

Last updated 14 December 2026, after the fifth to eighth bug sweeps.

The items below were found during the sweeps and not fixed, because each needs a design decision or a larger change than a bug-fix pull request should carry. Where they are known, an item gives the place in the code, the steps that show the fault, and what a fix would involve.

How each item was confirmed is stated on the item:

- **Round trip**: the generated name was parsed back with OPSIN and compared with the input structure.
- **Code reading**: the fault follows from the code as written. The steps describe how it should show in the app and were not run by hand.
- **Running the code**: a small program or a test ran the same classes as the app and showed the fault.

## 1. Files and batches

### 1.1 Saving to SDF does not write SDF data fields

- Confirmed by: code reading.
- Where: `src/v8_process.cpp`, `V8Process::getStructure` (the `sdf` branch writes the molfile and `$$$$` only).
- Steps: open an SDF file that holds one record with data fields (`>  <ID>` and a value). The fields show in the property panel. Change the structure and save with Ctrl+S. Open the saved file in a text editor: the data fields are gone.
- Since the change of 12 December 2026 the app warns before such a save and offers Save As. The fields are still not written.
- A fix needs: a decision on the lifetime of `m_sdfProps`. It is filled when a batch record is loaded and never cleared, so writing it on save could attach the fields of an earlier record to a different molecule.

### 1.2 Large SDF files are parsed on the main thread

- Confirmed by: code reading.
- Where: `src/app/molecule/SdfBatch.cpp`, `loadFromSdfText`, called from the `deserializeSdfBatch` command in `src/v8_process.cpp`.
- Steps: open a very large SDF file. The window stops responding until parsing ends.
- Records that fail to parse are skipped without a count (`SdfBatch.cpp`, the loop around `ingestFromHandle`).
- A fix needs: moving the parse to a worker thread, as `IndigoService::parseRdfBatch` does, and returning the number of skipped records with the result.

### 1.3 Batch tools work on the first 500 records

- Confirmed by: code reading.
- Where: `src/v8_process.cpp`, `getSdfBatchMolfiles` (limit of 500 unless called with `"all"`), and `MainWindow.qml`, the `sdfRecordPicker` handlers.
- Steps: open an SDF file with 600 records. Run Find Common Scaffold, R-group decomposition, Rank by Similarity, or Export as Image Grid. Each uses records 1 to 500. Records that cannot be read, and reaction records, are skipped without a count.
- Export Batch to File and Align to Scaffold already use every record.
- Since the change of 14 December 2026 a reaction record of an RDF, CML or CDX file is kept in the batch and opens as a reaction. Before, it was dropped when the file was opened. The analysis tools named above still skip reaction records.
- A fix needs: a decision between lifting the limit for these tools (memory and time grow with the file) and stating the limit in the result message.

### 1.4 RDF, SMILES, CML and CDX batches are cut to 500 records

- Confirmed by: code reading. `indigoHasNext` was checked with a small program.
- Where: `src/app/IndigoService.cpp`, `parseRdfBatch` and `parseIndigoBatchFile` (`const int limit = 500`).
- Since the change of 12 December 2026 the app shows a note when a file holds more records, and keeps the records read before a read error. The limit itself is unchanged.
- A fix needs: the same decision as 1.3.

### 1.5 Recent-file list holds five entries joined by `|`

- Since the change of 12 December 2026 a `|` in a file name is stored as `%7C`, so the entry is no longer split. A list-valued setting would be cleaner and needs a one-time migration of the stored value (`MainWindow.qml`, `uiSettings.recentFilesJoined`).

### 1.6 A SMILES file that starts with a byte-order mark loses its first line

- Confirmed by: running the code.
- Where: `src/app/IndigoService.cpp`, `parseIndigoBatchFile`. Indigo reads the file by its path, and the three bytes of the mark become part of the first SMILES.
- Steps: save a `.smi` file from Windows Notepad as "UTF-8 with BOM" and open it. The first line is left out. Since the change of 14 December 2026 a note says that one record could not be read.
- A fix needs: reading the file into memory, dropping the mark, and passing the text to Indigo with `indigoReadBuffer`.

## 2. Document and canvas

### 2.1 Page size is an application setting, not part of the document

- Confirmed by: code reading.
- Where: `PropertyPanel.qml`, `pageSizeCombo`, writes `uiSettings.pageSize`. Also `MainWindow.qml`, `pageSizeMm` and the ruler handlers.
- Steps (a): open a document, change Page size in the property panel. The tab is not marked as modified and Undo does not restore the old size.
- Steps (b): set a custom or landscape page size in Settings, then drag a ruler margin or switch tabs. The size is replaced by the nearest preset.
- A fix needs: a decision on where the page size is stored (per document in `PageSettings`, or per application). Both faults follow from that choice.

### 2.2 Paste after a tab switch

- Confirmed by: code reading.
- Where: `ChemCanvas.qml`, the `clipboardPreview` branch of the Select-tool press handler. After a copy, the next click on empty canvas pastes at the ghost preview, which is the existing behaviour within one tab.
- Steps: copy a structure, switch to another tab, click an empty part of the canvas with the Select tool. The copied structure is pasted, although the user did not choose Paste in that tab.
- A fix needs: a decision on whether the armed paste should follow the user to another tab. If not, clear `clipboardPreview` when the active tab changes.

### 2.3 A slow reply can land in the wrong tab

- Confirmed by: code reading.
- Where: `MainWindow.qml`, `tagAsync` and the Indigo reply handlers. Property replies carry a request number. Name and substructure-search replies are matched by type only.
- Steps: start Generate Name on a large structure and switch tabs before the name returns. The name appears in whichever tab is active when the reply arrives.
- A fix needs: passing the request number through `IndigoService` for these two calls, as is done for properties.

### 2.4 Exported arrowheads

- Confirmed by: code reading.
- Where: `src/app/render/RenderScene.cpp`, `arrowheadPolygon` and the reaction-arrow drawing code that calls it.
- Steps: draw a reaction arrow and an equilibrium arrow, then export to PDF or SVG. The exported head extends past the end of the line, and the equilibrium heads are not shortened as on the canvas.

### 2.5 Deleting a contracted group keeps its atoms

- Confirmed by: running the code, and by a test that asserts it.
- Where: `src/app/molecule/DocumentState.cpp`, `deleteSelectionEntities`. The test in `tests/document_state_test.cpp` states that the member atoms stay untouched.
- Steps: add a functional group such as Boc in contracted form, click its label and press Delete. Only the grouping is removed: the atoms stay and are drawn one by one. Cut (Ctrl+X) removes the atoms as well.
- A fix needs: a decision on whether Delete should remove the member atoms, as Cut does.

### 2.6 Hydrogen count next to an attachment point

- Confirmed by: running the code.
- Where: `src/app/molecule/EditableMolecule.cpp`, `setAtomAttachmentOrder`. After `indigoSetAttachmentPoint`, `indigoCountImplicitHydrogens` keeps the old count until the structure is loaded again.
- Steps: draw a lone carbon (shown as CH4), set an attachment point on it, save and reopen the project. It is then shown as CH3.
- A fix needs: reloading the structure inside `EditableMolecule::setAtomAttachmentOrder`, with the atom and bond ids carried over as `setBondStereo` does.

### 2.7 An atom list drops the isotope and valence of its atom

- Confirmed by: running the code.
- Where: `src/app/molecule/EditableMolecule.cpp`, `setAtomQueryList`.
- Steps: set isotope 13 on a carbon, turn the atom into a list such as N,O, save and reopen. The isotope is gone, because a list atom in a molfile has none. An explicit valence is lost in the same way.
- A fix needs: clearing the isotope and the valence when the list is set, so that the canvas shows what the file will hold.

### 2.8 Copy as Image copies what the window shows

- Confirmed by: code reading.
- Where: `ChemCanvas.qml`, `_grabClean` and `copyAsImage`. The image is a grab of the canvas item. The grid, the selection frame and the tool overlay are hidden for the grab. The blue colour of selected atoms and bonds (`MoleculeLayer.qml`, `LabelLayer.qml`) and the red of a bond with a stereo warning are not.
- Steps (a): draw a molecule, press Ctrl+A, choose Copy as Image and paste into a document. The structure is blue.
- Steps (b): zoom in until part of the structure is outside the window, then copy. The image holds only the visible part, at screen resolution.
- A fix needs: a decision between hiding the selection for the grab and building the image with `RenderScene`, as Export does. The second gives the whole drawing, but the picture then follows the export drawing code (see 2.4 and 2.9).

### 2.9 Other differences between an export and the canvas

All confirmed by code reading, in `src/app/render/RenderScene.cpp`. None was compared in exported files by eye.

- **Text above or below a slanted arrow** (`paintRxnArrows`). The export places the text 2 points above or below the middle of the arrow. On an arrow that is not horizontal the line runs through the text. The canvas moves the text sideways from the line (`MoleculeLayer.qml`, the arrow text block).
- **Double bonds** (`paintBonds`, `computeDoubleBondOffset`). The export draws the second line at full length, 0.15 units from the first. The canvas shortens it by 15% at each end and uses the spacing of the style sheet (about 0.18 of a bond length).
- **Atom-map numbers, R/S labels and attachment-point marks** (`paintAtoms`). The canvas shows them (`LabelLayer.qml`). An export leaves them out, so a mapped reaction is exported without its map numbers. Decide which of the three an export should show.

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
- **One negative intensity stops the whole import** (`MzmlReader.cpp`, `MgfReader.cpp`, `MspReader.cpp`, `DtaReader.cpp`). A file with a negative intensity or m/z value is refused with "contains negative m/z or intensity value". A test asserts this, and the mzML writer refuses such values too. Profile data after baseline subtraction can hold small negative intensities. Decide whether those files should open, with the values kept or set to zero and a note shown.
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
