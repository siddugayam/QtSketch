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
    // See dialogs/FileDialogs.qml's identical comment -- without this, root
    // stayed at its default 0x0 size at (0,0), pinning every TaskDialog inside
    // to the window's top-left corner instead of its real center.
    anchors.fill: parent
    required property var win

    property alias renameDialog: renameDialog
    property alias textDialog: textDialog
    property alias checkResultDialog: checkResultDialog
    property alias smilesDialog: smilesDialog
    property alias similarityDialog: similarityDialog
    property alias ionizeDialog: ionizeDialog
    property alias inchiLoadDialog: inchiLoadDialog
    property alias shortcutsDialog: shortcutsDialog
    property alias rgroupPerMoleculeResultsDialog: rgroupPerMoleculeResultsDialog

    TaskDialog {
        id: renameDialog
        title: "Rename Tab"
        width: Theme.dialogWidthSmall
        standardButtons: Dialog.Ok | Dialog.Cancel

        property int docId: -1

        TextField {
            id: renameInput
            width: parent.width
            Keys.onReturnPressed: renameDialog.accept()
        }
        onOpened: {
            renameInput.text = win.titleFor(renameDialog.docId)
            renameInput.selectAll()
            renameInput.forceActiveFocus()
        }
        onAccepted: {
            const name = renameInput.text.trim()
            if (name.length > 0 && docId >= 0) {
                win.docTitles[docId] = name
                win.titleRev++
            }
        }
    }

    TaskDialog {
        id: textDialog
        title: textId >= 0 ? "Edit Text" : "Add Text"
        width: Theme.dialogWidthSmall
        standardButtons: Dialog.Ok | Dialog.Cancel

        property int textId: -1
        property real chemX: 0
        property real chemY: 0
        property string inputText: ""
        property bool isBold: false
        property bool isItalic: false

        ColumnLayout {
            width: parent.width
            spacing: 8

            RowLayout {
                spacing: 8
                Button {
                    text: "B"
                    font.bold: true
                    checkable: true
                    Binding on checked {
                        value: textDialog.isBold
                        restoreMode: Binding.RestoreNone
                    }
                    onToggled: textDialog.isBold = checked
                    implicitWidth: 32
                }
                Button {
                    text: "I"
                    font.italic: true
                    checkable: true
                    Binding on checked {
                        value: textDialog.isItalic
                        restoreMode: Binding.RestoreNone
                    }
                    onToggled: textDialog.isItalic = checked
                    implicitWidth: 32
                }
            }

            TextArea {
                id: textDialogInput
                Layout.fillWidth: true
                Layout.preferredHeight: 80
                wrapMode: TextArea.Wrap
                placeholderText: "Annotation text…"
            }
            Button {
                text: "Delete Text"
                visible: textDialog.textId >= 0
                onClicked: {
                    const sk = (textDialog.targetDocId >= 0 ? DocumentManager.documentFor(textDialog.targetDocId) : null) || win.activeSketch
                    if (sk) sk.deleteText(textDialog.textId)
                    textDialog.close()
                }
            }
        }

        property int targetDocId: -1

        onOpened: {
            targetDocId = DocumentManager.activeDocId
            textDialogInput.text = inputText
            textDialogInput.forceActiveFocus()
        }
        onAccepted: {
            const sk = (targetDocId >= 0 ? DocumentManager.documentFor(targetDocId) : null) || win.activeSketch
            if (!sk) return
            const content = textDialogInput.text.trim()
            if (textId >= 0) {
                if (content.length > 0) sk.updateText(textId, content, isBold, isItalic)
                else sk.deleteText(textId)
            } else if (content.length > 0) {
                sk.addText(content, chemX, chemY, isBold, isItalic)
            }
        }
    }

    TaskDialog {
        id: checkResultDialog
        title: "Structure Validation"
        standardButtons: Dialog.Ok
        width: Theme.dialogWidthLarge

        property string reportText: ""

        ScrollView {
            width: Theme.dialogWidthLarge - 30
            height: Math.min(300, checkResultContent.implicitHeight + 20)
            clip: true

            Text {
                id: checkResultContent
                width: Theme.dialogWidthLarge - 40
                text: {
                    const r = checkResultDialog.reportText
                    if (!r || r === "{}") return "No issues found."
                    try {
                        const obj = JSON.parse(r)
                        const keys = Object.keys(obj)
                        if (keys.length === 0) return "No issues found."
                        return keys.map(function(k) {
                            const v = obj[k]
                            if (Array.isArray(v))
                                return v.map(function(e) { return (e.text || e) }).join("\n")
                            return String(v)
                        }).join("\n\n")
                    } catch (_) {
                        return r
                    }
                }
                color: Theme.textPrimary
                font { pixelSize: Theme.fontSizeBody; family: Theme.fontDisplay }
                wrapMode: Text.WordWrap
            }
        }
    }

    TaskDialog {
        id: smilesDialog
        title: "Load from SMILES"
        standardButtons: Dialog.Ok | Dialog.Cancel
        width: Theme.dialogWidthSmall

        TextField {
            id: smilesInput
            width: parent.width
            placeholderText: "e.g. c1ccccc1 or CC(=O)Oc1ccccc1C(=O)O"
            Keys.onReturnPressed: smilesDialog.accept()
        }

        onOpened: { smilesInput.text = ""; smilesInput.forceActiveFocus() }
        onAccepted: {
            const smi = smilesInput.text.trim()
            if (smi && win.beginJob()) {
                const isRxn = smi.startsWith("$RXN") || (smi.split(">").length - 1) === 2
                if (isRxn && win.activeSketch) {
                    const ok = win.activeSketch.replaceWithReaction(smi)
                    win.isProcessing = false
                    if (ok) {
                        if (typeof win.clearDocSaveAssociation === "function")
                            win.clearDocSaveAssociation(DocumentManager.activeDocId)
                        if (win.activeCanvas) win.activeCanvas.fitToMolecule()
                        win.centerViewOnPage()
                    } else {
                        win.messageDialogsGroup.workerErrorDialog.errorText = "Load from SMILES: the text does not describe a valid reaction. The canvas was left unchanged."
                        win.messageDialogsGroup.workerErrorDialog.severe = false
                        win.messageDialogsGroup.workerErrorDialog.open()
                    }
                } else {
                    win._loadInputLabel = "Load from SMILES"
                    win.tagAsync("load_input")
                    win.indigoSvc.layout(smi)
                }
            }
        }
    }

    TaskDialog {
        id: similarityDialog
        title: "Compare Similarity"
        standardButtons: Dialog.Ok | Dialog.Cancel
        width: Theme.dialogWidthSmall

        TextField {
            id: similarityRefInput
            width: parent.width
            placeholderText: "Reference SMILES, e.g. c1ccccc1"
            Keys.onReturnPressed: similarityDialog.accept()
        }

        onOpened: { similarityRefInput.text = ""; similarityRefInput.forceActiveFocus() }
        onAccepted: {
            const ref = similarityRefInput.text.trim()
            if (ref && win.activeSketch) {
                win.pendingSimilarityRef = ref
                win.activeSketch.requestSerialize("similarity")
            }
        }
    }

    TaskDialog {
        id: ionizeDialog
        title: "Ionize at pH"
        standardButtons: Dialog.Ok | Dialog.Cancel
        width: Theme.dialogWidthSmall

        TextField {
            id: ionizePhInput
            width: parent.width
            placeholderText: "pH, e.g. 7.4"
            validator: DoubleValidator { bottom: 0; top: 14; decimals: 2 }
            Keys.onReturnPressed: ionizeDialog.accept()
        }

        onOpened: { ionizePhInput.text = "7.4"; ionizePhInput.forceActiveFocus() }
        onAccepted: {
            // Accept a comma decimal separator ("7,4").
            const pH = parseFloat(ionizePhInput.text.replace(",", "."))
            if (!isNaN(pH) && win.activeSketch && win.beginJob()) {
                win.pendingIonizePh = pH
                win.activeSketch.requestSerialize("ionize")
            }
        }
    }

    TaskDialog {
        id: inchiLoadDialog
        title: "Load from InChI"
        standardButtons: Dialog.Ok | Dialog.Cancel
        width: Theme.dialogWidthMedium

        ColumnLayout {
            width: parent.width
            spacing: 4

            TextField {
                Layout.fillWidth: true
                id: inchiLoadInput
                placeholderText: "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"
                Keys.onReturnPressed: inchiLoadDialog.accept()
            }

            // InChIKey (the 27-char hash, e.g. UHOVQNZJYSORNB-UHFFFAOYSA-N) is a
            // one-way hash of an InChI -- there is no algorithm that reverses it
            // back into a structure, unlike the full InChI string. This is exactly
            // the mix-up this dialog exists to prevent, so it's flagged live
            // rather than only after a confusing load failure.
            Text {
                visible: /^[A-Z]{14}-[A-Z]{10}-[A-Z]$/.test(inchiLoadInput.text.trim())
                text: "That looks like an InChIKey, not a full InChI — InChIKey is a one-way hash and can't be loaded back into a structure. Paste the full \"InChI=1S/...\" string instead."
                color: Theme.error
                wrapMode: Text.WordWrap
                Layout.fillWidth: true
                font.pixelSize: Theme.fontSizeCaption
            }
        }

        onOpened: { inchiLoadInput.text = ""; inchiLoadInput.forceActiveFocus() }
        onAccepted: {
            // Indigo's generic loader auto-detects and parses InChI directly
            // (confirmed: no separate indigo-inchi-plugin call needed for this
            // direction, unlike generating an InChI/InChIKey from a structure,
            // which does need the plugin) -- same layout() call "Load from
            // SMILES" already uses. InChI carries no 2D coordinates, so the
            // layout step here isn't optional the way it might seem.
            const txt = inchiLoadInput.text.trim()
            if (txt && win.beginJob()) {
                win._loadInputLabel = "Load from InChI"
                win.tagAsync("load_input")
                win.indigoSvc.layout(txt)
            }
        }
    }

    TaskDialog {
        id: shortcutsDialog
        title: "Keyboard Shortcuts"
        standardButtons: Dialog.Ok
        width: Theme.dialogWidthMedium
        // Explicit height, not left to Dialog's own implicit sizing: an inner
        // item's explicit `height:` override does not retroactively change
        // its own implicitHeight, so Dialog's outer frame (sized from content
        // implicitHeight) came out too short for the ScrollView's real
        // (explicit) height, and content rendered past the frame's bottom
        // edge, outside the modal panel entirely -- confirmed via a live
        // screenshot before adding this. Same bug class already hit and
        // fixed once in components/StatusPlaceholder.qml.
        height: 420

        // Sourced verbatim from MainWindow.qml's real Shortcut{} blocks and
        // AppMenus.qml's MenuItemRow shortcutHint values -- not invented.
        ScrollView {
            width: 380
            height: Math.min(340, shortcutsGrid.implicitHeight + 8)
            clip: true

            Grid {
                id: shortcutsGrid
                columns: 2
                columnSpacing: 16
                rowSpacing: 4

                // Flat, alternating key/action list -- same pattern PropertyPanel.qml
                // uses for its SDF Data Fields grid (one Repeater with an isKey flag
                // per entry), since a two-column Grid lays out its children in flat
                // document order, not by pairing two separate Repeaters' outputs.
                Repeater {
                    model: {
                        const shortcuts = [
                            ["S", "Selection tool"],
                            ["E", "Erase tool"],
                            ["B", "Single bond tool"],
                            ["R", "Benzene ring tool"],
                            ["H", "Hand (pan) tool"],
                            ["Ctrl+N", "New Document"],
                            ["Ctrl+O", "Open…"],
                            ["Ctrl+S", "Save"],
                            ["Ctrl+Shift+S", "Save As…"],
                            ["Ctrl+I", "Load from SMILES…"],
                            ["Ctrl+B", "Biopolymer…"],
                            ["Ctrl+R", "R-Groups…"],
                            ["Ctrl+M", "Toggle Spectrum Viewer"],
                            ["Ctrl+K", "Command Palette"],
                            ["Ctrl+W", "Close current tab"],
                            ["Ctrl+A", "Select All"],
                            ["Ctrl+Z", "Undo"],
                            ["Ctrl+Shift+Z / Ctrl+Y", "Redo"],
                            ["Ctrl+X", "Cut"],
                            ["Ctrl+C", "Copy"],
                            ["Ctrl+V", "Paste"],
                            ["Ctrl+Shift+C", "Copy as Image"],
                            ["Ctrl+0", "Fit to Screen"]
                        ]
                        const arr = []
                        for (let i = 0; i < shortcuts.length; i++) {
                            arr.push({ isKey: true, val: Theme.formatShortcut(shortcuts[i][0]) })
                            arr.push({ isKey: false, val: shortcuts[i][1] })
                        }
                        return arr
                    }
                    delegate: Text {
                        required property var modelData
                        text: modelData.val
                        color: modelData.isKey ? Theme.textSecondary : Theme.textPrimary
                        font {
                            pixelSize: Theme.fontSizeBody
                            family: modelData.isKey ? Theme.fontMono : Theme.fontDisplay
                        }
                    }
                }
            }
        }
    }

    TaskDialog {
        id: rgroupPerMoleculeResultsDialog
        title: "R-Group Results (Per-Molecule)"
        standardButtons: Dialog.Close
        width: Theme.dialogWidthLarge
        height: 380

        // Load a result into the active tab, but only if it is still the tab that ran the job.
        function loadResult(molfile) {
            if (!win.activeCanvas || !molfile) return false
            if (DocumentManager.activeDocId !== win._rgroupResultsDocId) {
                win.messageDialogsGroup.workerErrorDialog.errorText =
                    "Result not loaded: another tab is now active. Switch back to the tab that ran the job."
                win.messageDialogsGroup.workerErrorDialog.severe = false
                win.messageDialogsGroup.workerErrorDialog.open()
                return false
            }
            win.activeCanvas.loadMolfile(molfile)
            win.centerViewOnPage()
            return true
        }

        ColumnLayout {
            width: parent.width
            spacing: 8

            RowLayout {
                Layout.fillWidth: true
                spacing: 8
                visible: DocumentManager.activeDocId !== win._rgroupResultsDocId

                Label {
                    Layout.fillWidth: true
                    text: "Another tab is active. Switch back to load a result."
                    color: Theme.textSecondary
                    font { pixelSize: Theme.fontSizeLabel; family: Theme.fontDisplay }
                    wrapMode: Text.WordWrap
                }

                Button {
                    text: "Switch to Source Tab"
                    enabled: !!DocumentManager.documentFor(win._rgroupResultsDocId)
                    onClicked: DocumentManager.activeDocId = win._rgroupResultsDocId
                }
            }

            ListView {
                id: rgroupResultsList
                Layout.fillWidth: true
                Layout.preferredHeight: Math.min(300, Math.max(44, count * 44))
                clip: true
                model: win._rgroupPerMoleculeResults || []
                spacing: 4
                ScrollBar.vertical: ScrollBar { policy: ScrollBar.AsNeeded }
                delegate: Rectangle {
                    required property var modelData
                    required property int index
                    width: ListView.view.width
                    height: 40
                    color: mouseArea.containsMouse ? Theme.hover : Theme.surface
                    border.color: Theme.outline
                    border.width: 1
                    radius: 4

                    MouseArea {
                        id: mouseArea
                        anchors.fill: parent
                        hoverEnabled: true
                        onClicked: {
                            if (rgroupPerMoleculeResultsDialog.loadResult(modelData.molfile))
                                rgroupPerMoleculeResultsDialog.close()
                        }
                    }

                    RowLayout {
                        anchors.fill: parent
                        anchors.margins: 8
                        spacing: 8

                        Label {
                            Layout.fillWidth: true
                            text: modelData.label || ("Record " + ((modelData.index !== undefined) ? (modelData.index + 1) : (index + 1)))
                            color: Theme.textPrimary
                            font { pixelSize: Theme.fontSizeBody; family: Theme.fontDisplay }
                            elide: Text.ElideRight
                        }

                        Button {
                            text: "Load"
                            onClicked: {
                                if (rgroupPerMoleculeResultsDialog.loadResult(modelData.molfile))
                                    rgroupPerMoleculeResultsDialog.close()
                            }
                        }
                    }
                }
            }
        }
    }

}
