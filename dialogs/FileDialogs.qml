import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import QtQuick.Dialogs
import QtCore
import "../js/Selection.js" as Selection
import "../components"
import ".."

Item {
    id: root
    // Declared as a direct child of the root ApplicationWindow (real size), but
    // a plain Item never auto-fills its parent -- without this, root stayed at
    // its default 0x0 size at (0,0), so every FileDialog inside (anchors.centerIn:
    // parent, from components/TaskDialog.qml's shared base) centered on that
    // single point instead of the real window, rendering pinned to the
    // top-left corner with most of the dialog off-screen. Same bug class as
    // components/StatusPlaceholder.qml's earlier sizing fix.
    anchors.fill: parent
    required property var win

    property alias openDialog: openDialog
    property alias saveDialog: saveDialog
    property alias pdfSaveDialog: pdfSaveDialog
    property alias svgSaveDialog: svgSaveDialog
    property alias gridSaveDialog: gridSaveDialog
    property alias batchGridSaveDialog: batchGridSaveDialog
    property alias batchFileSaveDialog: batchFileSaveDialog
    property alias imageFileDialog: imageFileDialog
    property alias msOpenDialog: msOpenDialog
    property alias msExportDialog: msExportDialog

    FileDialog {
        id: openDialog
        title: "Open Molecule"
        fileMode: FileDialog.OpenFile
        nameFilters: [
            "QtSketch Project (*.qtsketch)", "Molfile (*.mol)", "Reaction (*.rxn)",
            "SDF (*.sdf)", "RDF (*.rdf)", "SMILES (*.smi *.smiles)",
            "CML (*.cml)", "CDX (*.cdx)", "Ketcher JSON (*.ket)",
            "FASTA (*.fasta *.fa)", "HELM (*.helm)", "IDT Oligo (*.idt)",
            "Mass Spectra (*.mzML *.mzml *.mgf *.dta *.msp)",
            "All files (*)"
        ]
        onAccepted: win.loadFromFile(selectedFile)
    }

    FileDialog {
        id: saveDialog
        title: "Save Molecule"
        fileMode: FileDialog.SaveFile
        nameFilters: ["QtSketch Project (*.qtsketch)", "Molfile (*.mol)", "Reaction (*.rxn)", "SDF (*.sdf)", "Ketcher JSON (*.ket)", "PNG image (*.png)", "SVG image (*.svg)", "All files (*)"]
        onAccepted: {
            // A name typed without a known extension takes the extension of the chosen
            // file type; without this it was written as a MOL file whatever the type.
            let selectedFile = saveDialog.selectedFile
            const typed = selectedFile.toString()
            const exts = selectedNameFilter.extensions
            // "compound.v2" has a dot but no file type the app can write.
            if (!/\.(qtsketch|mol|rxn|sdf|ket|png|svg)$/i.test(typed)
                    && exts && exts.length > 0 && exts[0] !== "*" && exts[0] !== "") {
                const withExt = Qt.url(typed + "." + exts[0])
                if (win.fileIO.exists(withExt)) {
                    // The system dialog checked the name as typed, not this one.
                    win.cancelAfterSave()
                    win.messageDialogsGroup.workerErrorDialog.errorText =
                        "Save: " + withExt + " already exists. Type the full file name, with its extension, to replace it."
                    win.messageDialogsGroup.workerErrorDialog.severe = false
                    win.messageDialogsGroup.workerErrorDialog.open()
                    return
                }
                selectedFile = withExt
            }
            const fileStr = selectedFile.toString().toLowerCase()
            if (fileStr.endsWith(".png")) {
                win.cancelAfterSave()  // an image export does not save the document
                win.pendingRenderUrl = selectedFile
                // Full document snapshot (not a bare molfile) so text/images/
                // reaction arrows/etc. reach the exported file too.
                if (win.activeSketch) win.activeSketch.requestProjectSerialization("render_png")
                return
            }
            if (fileStr.endsWith(".svg")) {
                win.cancelAfterSave()
                win.pendingRenderUrl = selectedFile
                if (win.activeSketch) win.activeSketch.requestProjectSerialization("render_svg")
                return
            }
            let fmt = "mol"
            if (fileStr.endsWith(".sdf")) fmt = "sdf"
            else if (fileStr.endsWith(".rxn")) fmt = "rxn"
            else if (fileStr.endsWith(".ket")) fmt = "ket"
            else if (fileStr.endsWith(".qtsketch")) fmt = "qtsketch"

            if (fmt === "qtsketch") {
                // Synchronous call with a real success/failure result -- only
                // record the filename and clear dirty state on confirmed
                // success. Never fall back to MOL on failure: that would
                // silently replace an existing native project with
                // chemistry-only content at the same destination.
                if (win.activeSketch) {
                    const success = win.activeSketch.saveProject(selectedFile)
                    if (success) {
                        win.pendingSaveUrl = selectedFile
                        win.setDocFile(DocumentManager.activeDocId, selectedFile)
                        if (win.activeCanvas) win.activeCanvas.setClean()
                        win.clearAutosaveForDoc(DocumentManager.activeDocId)
                        win.continueAfterSave()
                    } else {
                        win.cancelAfterSave()
                        win.messageDialogsGroup.workerErrorDialog.errorText =
                            "Save failed: could not write the project file to " + selectedFile + ". The document was not modified on disk; your previous save (if any) is intact."
                        win.messageDialogsGroup.workerErrorDialog.severe = true
                        win.messageDialogsGroup.workerErrorDialog.open()
                    }
                }
            } else {
                win.requestPlainSave(selectedFile, fmt)
            }
        }
        onRejected: win.cancelAfterSave()
    }

    FileDialog {
        id: pdfSaveDialog
        title: "Export as PDF"
        fileMode: FileDialog.SaveFile
        defaultSuffix: "pdf"
        nameFilters: ["PDF document (*.pdf)"]
        onAccepted: {
            let targetUrl = selectedFile.toString()
            if (!targetUrl.toLowerCase().endsWith(".pdf")) targetUrl += ".pdf"
            win.pendingRenderUrl = targetUrl
            if (win.activeSketch) win.activeSketch.requestProjectSerialization("render_pdf")
        }
    }

    FileDialog {
        id: svgSaveDialog
        title: "Export as SVG"
        fileMode: FileDialog.SaveFile
        defaultSuffix: "svg"
        nameFilters: ["SVG image (*.svg)"]
        onAccepted: {
            let targetUrl = selectedFile.toString()
            if (!targetUrl.toLowerCase().endsWith(".svg")) targetUrl += ".svg"
            win.pendingRenderUrl = targetUrl
            if (win.activeSketch) win.activeSketch.requestProjectSerialization("render_svg")
        }
    }

    FileDialog {
        id: gridSaveDialog
        title: "Export Reaction Scheme"
        fileMode: FileDialog.SaveFile
        defaultSuffix: "pdf"
        nameFilters: ["PDF document (*.pdf)"]
        onAccepted: {
            let targetUrl = selectedFile.toString()
            if (!targetUrl.toLowerCase().endsWith(".pdf")) targetUrl += ".pdf"
            win.pendingRenderUrl = targetUrl
            if (win.activeSketch) win.activeSketch.requestSerialize("render_grid")
        }
    }

    FileDialog {
        id: batchGridSaveDialog
        title: "Export Batch as Image Grid"
        fileMode: FileDialog.SaveFile
        nameFilters: ["PDF document (*.pdf)", "PNG image (*.png)"]
        onAccepted: {
            win.pendingRenderUrl = selectedFile
            const fileStr = selectedFile.toString().toLowerCase()
            const format = fileStr.endsWith(".png") ? "png" : "pdf"
            win._pendingRenderNote = win._pendingBatchNote
            win.indigoSvc.exportBatchGridToFile(win._pendingBatchGridMolfiles, selectedFile, format)
        }
    }

    FileDialog {
        id: batchFileSaveDialog
        title: "Export Batch to File"
        fileMode: FileDialog.SaveFile
        nameFilters: ["SDF (*.sdf)", "RDF (*.rdf)", "SMILES (*.smi)", "CML (*.cml)"]
        onAccepted: {
            const fileStr = selectedFile.toString().toLowerCase()
            let format = "sdf"
            if (fileStr.endsWith(".rdf")) format = "rdf"
            else if (fileStr.endsWith(".smi") || fileStr.endsWith(".smiles")) format = "smiles"
            else if (fileStr.endsWith(".cml")) format = "cml"
            win.pendingRenderUrl = selectedFile
            win.indigoSvc.exportBatchToFile(win._pendingBatchGridMolfiles, selectedFile, format,
                                            win._pendingBatchPropsJson)
        }
    }

    FileDialog {
        id: imageFileDialog
        nameFilters: ["Images (*.png *.jpg *.jpeg *.gif *.bmp)"]

        property real chemX: 0
        property real chemY: 0
        property url pendingFileUrl
        // Tunable confidence threshold on Imago's reported recognition-warning count.
        // Verified empirically: a real chemical-structure image reported 0 warnings, an
        // unrelated screenshot reported 34 while still producing a (garbage) molfile — Imago
        // never refuses outright, so this count is the real signal to gate on. Not pinned at
        // exactly 0 since an imperfect scan may legitimately produce a few warnings and still
        // recognize correctly; revisit this number against real user images.
        property int maxAcceptableWarnings: 5

        onAccepted: {
            if (!win.activeSketch || !win.beginJob()) return
            pendingFileUrl = selectedFile
            win.tagAsync("imago")
            win.imagoSvc.recognizeImage(selectedFile)
        }
    }

    FileDialog {
        id: msOpenDialog
        title: "Import Mass Spectrum"
        fileMode: FileDialog.OpenFile
        nameFilters: [
            "Mass Spectra (*.mzML *.mzml *.mgf *.dta *.msp)",
            "mzML (*.mzML *.mzml)",
            "Mascot Generic Format (*.mgf)",
            "SEQUEST DTA (*.dta)",
            "NIST MSP Library (*.msp)",
            "All files (*)"
        ]
        onAccepted: {
            win.msPanelVisible = true
            win.importSpectrum(selectedFile)
        }
    }

    FileDialog {
        id: msExportDialog
        title: "Export Spectrum as mzML"
        fileMode: FileDialog.SaveFile
        defaultSuffix: "mzML"
        nameFilters: ["Indexed mzML 1.1 (*.mzML *.mzml)"]
        onAccepted: {
            win.msPanelVisible = true
            if (win.activeSketch && win.activeSketch.ms) {
                win.activeSketch.ms.exportMzmlToUrl(selectedFile, true, true, true)
            }
        }
    }

}
