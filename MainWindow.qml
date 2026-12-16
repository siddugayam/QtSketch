import QtQuick
import QtQuick.Controls
import QtQuick.Templates as T
import QtQuick.Layouts
import QtQuick.Dialogs
import QtCore
import "js/Selection.js" as Selection
import "js/ToolLabels.js" as ToolLabels
import "js/PageSizes.js" as PageSizes
import "js/RecentFiles.js" as RecentFiles

ApplicationWindow {
    id: window
    property alias fileDialogsGroup: fileDialogsGroup
    property alias taskDialogsGroup: taskDialogsGroup
    property alias messageDialogsGroup: messageDialogsGroup
    property alias settingsDialogsGroup: settingsDialogsGroup

    // Windows uses a custom frameless Fluent caption bar; macOS and Linux use
    // native OS window decorations (macOS traffic-light buttons, desktop WM chrome).
    flags: Theme.isWindows ? (Qt.Window | Qt.FramelessWindowHint) : Qt.Window

    // Fluent's SmokeFillColorDefault: the scrim behind a modal content dialog.
    Overlay.modal: Rectangle { color: Theme.smokeFill }

    // Caption buttons to the Windows spec: 46x32 each, flush against one
    // another and the window's right edge, 10px Segoe Fluent Icons glyph. The
    // previous version used stock Buttons, which carry a 100x40 background in
    // every style — that width, not any spacing, is what pushed them apart.
    component CaptionButton: T.Button {
        id: capBtn
        property string glyph: ""
        property bool danger: false

        implicitWidth: Theme.captionButtonWidth
        implicitHeight: Theme.captionBarHeight
        focusPolicy: Qt.NoFocus

        background: Rectangle {
            color: capBtn.danger
                   ? (capBtn.down ? Qt.darker(Theme.closeButtonHover, 1.2)
                                  : (capBtn.hovered ? Theme.closeButtonHover : "transparent"))
                   : (capBtn.down ? Theme.pressed
                                  : (capBtn.hovered ? Theme.hover : "transparent"))
        }
        contentItem: Text {
            text: capBtn.glyph
            // Segoe Fluent Icons renders caption glyphs at 10px per the Windows
            // spec; they are drawn to look correct at that size, not scaled down.
            font { family: Theme.fontIcons; pixelSize: 10 }
            color: (capBtn.danger && (capBtn.hovered || capBtn.down)) ? "#FFFFFF" : Theme.textPrimary
            horizontalAlignment: Text.AlignHCenter
            verticalAlignment: Text.AlignVCenter
        }
    }

    header: Rectangle {
        visible: Theme.isWindows
        enabled: Theme.isWindows
        height: Theme.isWindows ? Theme.captionBarHeight : 0
        clip: true
        color: Theme.surface
        RowLayout {
            anchors.fill: parent
            spacing: 0
            Text {
                text: window.title
                color: Theme.textPrimary
                font { pixelSize: Theme.fontSizeCaption; family: Theme.fontFamily }
                Layout.leftMargin: 16
                Layout.fillWidth: true
                elide: Text.ElideRight
                verticalAlignment: Text.AlignVCenter
            }
            CaptionButton {
                glyph: Theme.icon(0xE921, 0xF05B0)                       // ChromeMinimize
                Accessible.name: "Minimize"
                onClicked: window.showMinimized()
            }
            CaptionButton {
                // ChromeRestore when maximized, ChromeMaximize otherwise
                glyph: window.visibility === Window.Maximized ? Theme.icon(0xE923, 0xF05B2) : Theme.icon(0xE922, 0xF05AF)
                Accessible.name: window.visibility === Window.Maximized ? "Restore down" : "Maximize"
                onClicked: {
                    if (window.visibility === Window.Maximized)
                        window.showNormal()
                    else
                        window.showMaximized()
                }
            }
            CaptionButton {
                glyph: Theme.icon(0xE8BB, 0xF0156)                       // ChromeClose
                danger: true
                Accessible.name: "Close"
                onClicked: window.close()
            }
        }
        TapHandler {
            acceptedButtons: Qt.LeftButton
            onTapped: if (tapCount === 2) {
                if (window.visibility === Window.Maximized)
                    window.showNormal()
                else
                    window.showMaximized()
            }
        }
        DragHandler {
            onActiveChanged: if(active) window.startSystemMove()
        }
    }

    // Resize handlers for frameless window. DragHandler is not an Item — it has no
    // x/y/width/height/anchors of its own (Qt 6.11 QML type reference, verified) — so
    // each edge/corner hit-strip needs its own wrapping Item; the handler then acts
    // within that Item's bounds (its documented "parent" scope), not the handler's.
    Item {
        anchors.fill: parent
        visible: Theme.isWindows
        enabled: Theme.isWindows
        Item {
            anchors { top: parent.top; left: parent.left; right: parent.right }
            height: 4
            DragHandler { target: null; cursorShape: Qt.SizeVerCursor; onActiveChanged: if (active) window.startSystemResize(Qt.TopEdge) }
        }
        Item {
            anchors { bottom: parent.bottom; left: parent.left; right: parent.right }
            height: 4
            DragHandler { target: null; cursorShape: Qt.SizeVerCursor; onActiveChanged: if (active) window.startSystemResize(Qt.BottomEdge) }
        }
        Item {
            anchors { left: parent.left; top: parent.top; bottom: parent.bottom }
            width: 4
            DragHandler { target: null; cursorShape: Qt.SizeHorCursor; onActiveChanged: if (active) window.startSystemResize(Qt.LeftEdge) }
        }
        Item {
            anchors { right: parent.right; top: parent.top; bottom: parent.bottom }
            width: 4
            DragHandler { target: null; cursorShape: Qt.SizeHorCursor; onActiveChanged: if (active) window.startSystemResize(Qt.RightEdge) }
        }
        Item {
            anchors { top: parent.top; left: parent.left }
            width: 6; height: 6
            DragHandler { target: null; cursorShape: Qt.SizeFDiagCursor; onActiveChanged: if (active) window.startSystemResize(Qt.TopLeftCorner) }
        }
        Item {
            anchors { top: parent.top; right: parent.right }
            width: 6; height: 6
            DragHandler { target: null; cursorShape: Qt.SizeBDiagCursor; onActiveChanged: if (active) window.startSystemResize(Qt.TopRightCorner) }
        }
        Item {
            anchors { bottom: parent.bottom; left: parent.left }
            width: 6; height: 6
            DragHandler { target: null; cursorShape: Qt.SizeBDiagCursor; onActiveChanged: if (active) window.startSystemResize(Qt.BottomLeftCorner) }
        }
        Item {
            anchors { bottom: parent.bottom; right: parent.right }
            width: 6; height: 6
            DragHandler { target: null; cursorShape: Qt.SizeFDiagCursor; onActiveChanged: if (active) window.startSystemResize(Qt.BottomRightCorner) }
        }
    }

    property bool isProcessing: false
    property int _explicitCheckReqId: 0
    property real canvasScaleX: 1.0
    property real canvasScaleY: 1.0
    property real zoomLevel: 1.0
    property real pixelsPerCm: 37.8
    property var pageMargins: ({ left: 2.0, right: 2.0, top: 2.0, bottom: 2.0 })
    // Page of the active document, in millimetres (see syncUiFromDocumentPageSettings).
    property var pageMm: ({ w: 210, h: 297 })

    // The currently-visible ChemCanvas instance and its bound document. Resolved once the
    // per-document Repeater below has instantiated at least one activeCanvas.
    property var activeCanvas: null
    readonly property var activeSketch: DocumentManager.documentFor(DocumentManager.activeDocId)
    property var dirtyDocs: ({})
    property int _pendingCloseDocId: -1

    function canvasHasAnyContent(sk) {
        if (!sk || !sk.primitives) return false
        const p = sk.primitives
        return !!((p.atoms && p.atoms.length > 0) ||
                  (p.bonds && p.bonds.length > 0) ||
                  (p.rxnArrows && p.rxnArrows.length > 0) ||
                  (p.rxnPluses && p.rxnPluses.length > 0) ||
                  (p.multitailArrows && p.multitailArrows.length > 0) ||
                  (p.texts && p.texts.length > 0) ||
                  (p.images && p.images.length > 0) ||
                  (p.brackets && p.brackets.length > 0))
    }

    onActiveCanvasChanged: {
        window._marginDragActive = false
        window._marginDragBase = null
        if (activeCanvas && activeCanvas.sketch) {
            AppController.setV8Process(activeCanvas.sketch)
            const docId = DocumentManager.activeDocId
            if (!docFilePaths[docId] && !dirtyDocs[docId] && !canvasHasAnyContent(activeCanvas.sketch)) {
                window.initPageSettings()
            } else {
                window.syncUiFromDocumentPageSettings(activeCanvas.sketch.getPageSettings())
            }
            // Properties/stereo/check badges only refresh for the active document —
            // kick the debounce so a newly focused tab isn't stale until its next edit.
            propUpdateTimer.restart()
            // A paste armed by a copy stays in the tab where the copy was made: after a tab
            // switch a click on the canvas must not paste. Paste and Ctrl+V still work.
            activeCanvas.clipboardPreview = null
        }
    }

    // Per-document file paths + display titles (UI-only state). titleRev bumps
    // force TabButton text bindings to re-evaluate after open/save-as/rename.
    property var docFilePaths: ({})
    property int titleRev: 0
    property url pendingSaveUrl
    property url pendingRenderUrl
    property int pendingSdfBatchCount: 0
    function setDocFile(docId, fileUrl) {
        docFilePaths[docId] = fileUrl
        const s = fileUrl.toString()
        docTitles[docId] = decodeURIComponent(s.substring(s.lastIndexOf("/") + 1))
        titleRev++
        addRecentFile(fileUrl)
    }
    function setImportedDocTitle(docId, fileUrl) {
        delete docFilePaths[docId]
        const s = fileUrl.toString()
        docTitles[docId] = decodeURIComponent(s.substring(s.lastIndexOf("/") + 1))
        titleRev++
        addRecentFile(fileUrl)
    }
    function clearDocSaveAssociation(docId) {
        if (docId < 0) return
        if (docFilePaths[docId]) {
            delete docFilePaths[docId]
            delete docTitles[docId]   // titleFor() gives it a fresh "Untitled N"
            titleRev++
        }
    }
    function clearAutosaveForDoc(docId) {
        const rid = DocumentManager.recoveryIdFor(docId)
        if (!rid) return
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        fileIO.remove(appData + "/recovery/autosave_" + rid + ".qtsketch")
        fileIO.remove(appData + "/recovery/autosave_" + rid + ".ket")
    }

    function addRecentFile(fileUrl) {
        if (fileUrl) uiSettings.recentFiles = RecentFiles.add(uiSettings.recentFiles, fileUrl.toString())
    }
    function removeRecentFile(fileUrl) {
        uiSettings.recentFiles = RecentFiles.remove(uiSettings.recentFiles, fileUrl.toString())
    }
    // Declared on window (root), not a nested Item, and called everywhere as
    // window.executeStructureOp(...) — the Structure menu's MenuItemRow children get
    // reparented into AppMenuBarItem's internal Popup (default property alias), and the
    // Qt Quick Compiler (qmlsc AOT) cannot resolve a bare, unqualified function name
    // declared on an un-id'd ancestor Item across that reparenting boundary (confirmed:
    // every OTHER menu in this same reparenting setup already calls its handlers via an
    // id-qualified path - window.saveActive(...)/window.printToPdf() in the File menu,
    // activeCanvas.xxx() in Edit - and those all work; this was the one unqualified
    // exception, and every Structure-menu item threw "ReferenceError: executeStructureOp
    // is not defined" at runtime as a result).
    function executeStructureOp(op) {
        if (op === "smartsSearch") { smartsSearchPopup.open(); return }
        if (op === "rgroups") { rgroupPanel.open(); return }
        if (!activeSketch) return
        if (op === "check") {
            if (window.isProcessing) return
            window.tagAsync("calc_props")
            activeSketch.requestSerialize("check")
            return
        }
        if (op === "layoutSelected") {
            if (window.isProcessing) return
            activeSketch.sendCommand("layoutSelectedChain", [])
            return
        }
        if (op === "bracketSelection") {
            if (window.isProcessing) return
            activeSketch.sendCommand("addBracketSelection", [])
            return
        }
        if (op === "iupac_name") {
            // Use special molfile that prevents fabricated E/Z labels
            activeSketch.requestMolfileForNaming("iupac_name")
            return
        }
        // One structure job at a time, so a late reply cannot land on another tab.
        if (window.isProcessing) return
        if (op !== "layout" && op !== "aromatize") window.isProcessing = true
        activeSketch.requestSerialize(op)
    }

    // What to do once a save started from the unsaved-changes prompt lands:
    // "close" closes _afterSaveDocId, "quit" retries the window close.
    property string _afterSave: ""
    property int _afterSaveDocId: -1
    function continueAfterSave() {
        const action = _afterSave
        const docId = _afterSaveDocId
        cancelAfterSave()
        if (action === "close") {
            if (!dirtyDocs[docId]) DocumentManager.closeDocument(docId)
        } else if (action === "quit") {
            Qt.callLater(function() { window.close() })
        }
    }
    function cancelAfterSave() {
        _afterSave = ""
        _afterSaveDocId = -1
    }

    // Async Indigo replies carry no document id. Tag each request with the
    // active document and its edit revision; apply the reply only to that
    // document and only if it has not changed since.
    property var _asyncTags: ({})
    property string _loadInputLabel: ""
    function tagAsync(kind) {
        const t = _asyncTags
        if (kind === "layout") t["load_input"] = null
        t[kind] = activeSketch ? { docId: DocumentManager.activeDocId, rev: activeSketch.editRevision() } : null
        _asyncTags = t
    }
    // Canvas the reply belongs to, or null if that document closed or changed.
    function asyncTarget(kind, label) {
        const t = _asyncTags[kind]
        if (!t) return activeCanvas
        return tagCanvas(t, label)
    }
    function tagCanvas(t, label) {
        const sketch = DocumentManager.documentFor(t.docId)
        let canvas = null
        if (sketch && sketch.editRevision() === t.rev) {
            for (let i = 0; i < canvasRepeater.count; i++) {
                const c = canvasRepeater.itemAt(i)
                if (c && c.modelData === t.docId) { canvas = c; break }
            }
        }
        if (!canvas && sketch && label) {
            messageDialogsGroup.workerErrorDialog.errorText =
                label + ": result discarded because the document changed while it was running. Run it again."
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
        }
        return canvas
    }
    // calc_props, name and substructure-search replies carry the id of the request that produced them, so a
    // slow reply for one tab cannot land in another. Only the latest calc
    // request may update the panels; the check command gets an id too but
    // does not supersede a calculation.
    property int _calcSeq: 0
    property int _calcLatest: 0
    property var _calcTags: ({})
    // Latest name and substructure-search requests; replies to older ones are dropped.
    property int _iupacRequest: 0
    property int _smartsRequest: 0
    function newCalcRequest(supersede) {
        const id = ++_calcSeq
        const t = _calcTags
        t[id] = activeSketch ? { docId: DocumentManager.activeDocId, rev: activeSketch.editRevision() } : null
        delete t[id - 16]
        _calcTags = t
        if (supersede) _calcLatest = id
        return id
    }
    // Canvas for a calc reply, or null when the reply is stale or its document changed.
    function calcTarget(id, isCalc) {
        if (isCalc && id !== _calcLatest) return null
        const t = _calcTags[id]
        return t ? tagCanvas(t, "") : null
    }
    // Start a background job unless one is already running. Tags are kept per
    // kind, so a second job could re-tag the first one's reply to another tab.
    function refuseIfBusy() {
        if (!window.isProcessing) return false
        messageDialogsGroup.workerErrorDialog.errorText = "Another structure job is still running. Try again when it finishes."
        messageDialogsGroup.workerErrorDialog.severe = false
        messageDialogsGroup.workerErrorDialog.open()
        return true
    }
    function beginJob() {
        if (refuseIfBusy()) return false
        window.isProcessing = true
        return true
    }
    // Load a job's result into the tab that asked for it; report an empty or unreadable result.
    function applyJobResult(kind, label, molfile) {
        let problem = ""
        let applied = false
        if (!molfile) {
            problem = label + ": no result. The structure may be empty or not supported by this operation."
        } else {
            const target = asyncTarget(kind, label)
            const centerOnPage = (kind === "load_input")
            const preserveExt = (kind === "layout" || kind === "clean2d" || kind === "aromatize" ||
                                 kind === "dearomatize" || kind === "unfoldH" || kind === "foldH" ||
                                 kind === "normalize" || kind === "standardize" || kind === "ionize" ||
                                 kind === "mapping")
            if (target && !target.loadMolfile(molfile, centerOnPage, preserveExt)) {
                problem = label + ": the result could not be loaded into the document."
            } else if (target) {
                applied = true
                if (kind === "load_input" || kind === "biopolymer") {
                    const tTag = _asyncTags[kind]
                    if (tTag && tTag.docId !== undefined) clearDocSaveAssociation(tTag.docId)
                }
                if (!preserveExt && target === activeCanvas) {
                    window.centerViewOnPage()
                }
            }
        }
        if (problem) {
            messageDialogsGroup.workerErrorDialog.errorText = problem
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
        }
        return applied
    }
    // Batch file replies are loaded into the active tab, so drop them if the
    // tab that asked is no longer active or has changed.
    function batchTargetIsActive() {
        const canvas = asyncTarget("batch", "Open batch file")
        if (canvas && canvas !== activeCanvas) {
            messageDialogsGroup.workerErrorDialog.errorText =
                "Open batch file: result discarded because another tab is now active. Open the file again."
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
            return false
        }
        return !!canvas
    }

    // A batch file that loaded in part (record limit, or a read error part-way) still opens,
    // and a batch tool may use only some of its records; this says what was left out.
    function showNote(what, note) {
        if (!note) return
        messageDialogsGroup.noticeDialog.text = what + ": " + note
        messageDialogsGroup.noticeDialog.open()
    }

    // Mark clean only after the write succeeds.
    function finishPlainSave(data) {
        if (!data) {
            cancelAfterSave()
            const isRxn = window.pendingSaveUrl.toString().toLowerCase().endsWith(".rxn")
            messageDialogsGroup.workerErrorDialog.errorText =
                "Save failed: the document could not be converted to this file type. " +
                (isRxn ? "A reaction file needs a reaction arrow. " : "") +
                "Choose another type with Save As; a QtSketch project (.qtsketch) keeps everything. Nothing was written."
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
            return
        }
        const ok = fileIO.write(window.pendingSaveUrl, data)
        if (!ok) {
            cancelAfterSave()
            messageDialogsGroup.workerErrorDialog.errorText =
                "Save failed: could not write " + window.pendingSaveUrl + ". The document is still unsaved; any existing file at that path was left as it was."
            messageDialogsGroup.workerErrorDialog.severe = true
            messageDialogsGroup.workerErrorDialog.open()
            return
        }
        setDocFile(DocumentManager.activeDocId, window.pendingSaveUrl)
        if (activeCanvas) activeCanvas.setClean()
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        const rid = DocumentManager.recoveryIdFor(DocumentManager.activeDocId)
        fileIO.remove(appData + "/recovery/autosave_" + rid + ".qtsketch")
        fileIO.remove(appData + "/recovery/autosave_" + rid + ".ket")
        continueAfterSave()
    }

    function saveActive(forceDialog) {
        if (!activeSketch) { cancelAfterSave(); return }
        const path = docFilePaths[DocumentManager.activeDocId]
        if (!forceDialog && path) {
            const fileStr = path.toString().toLowerCase()
            let fmt = "mol"
            if (fileStr.endsWith(".sdf")) fmt = "sdf"
            else if (fileStr.endsWith(".rxn")) fmt = "rxn"
            else if (fileStr.endsWith(".ket")) fmt = "ket"
            else if (fileStr.endsWith(".qtsketch")) fmt = "qtsketch"
            addRecentFile(path)
            if (fmt === "qtsketch") {
                // Use new project save method for .qtsketch files. On failure, do NOT
                // fall back to writing a bare MOL file at the .qtsketch path (that
                // silently downgrades/corrupts the project) and do NOT mark clean or
                // delete the recovery file -- the document is still unsaved.
                const success = activeSketch.saveProject(path)
                if (success) {
                    pendingSaveUrl = path
                    if (activeCanvas) activeCanvas.setClean()
                    const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
                    const rid = DocumentManager.recoveryIdFor(DocumentManager.activeDocId)
                    fileIO.remove(appData + "/recovery/autosave_" + rid + ".qtsketch")
                    fileIO.remove(appData + "/recovery/autosave_" + rid + ".ket")
                    continueAfterSave()
                } else {
                    cancelAfterSave()
                    messageDialogsGroup.workerErrorDialog.errorText =
                        "Save failed: could not write the project file to " + path + ". The document was not modified on disk; your previous save (if any) is intact."
                    messageDialogsGroup.workerErrorDialog.severe = true
                    messageDialogsGroup.workerErrorDialog.open()
                }
            } else {
                requestPlainSave(path, fmt)
            }
        } else {
            fileDialogsGroup.saveDialog.open()
        }
    }

    // MOL, SDF and RXN files hold only the chemistry. Lists what a save in one of
    // them would leave out, for example "2 text labels, 1 image"; "" when nothing.
    function lossySaveSummary(fmt) {
        if (fmt !== "mol" && fmt !== "sdf" && fmt !== "rxn") return ""
        // The property panel fills its copy of the SDF fields about 0.6 s after a tab
        // switch or a record load. Ask the document now, so a quick save still warns.
        if (activeSketch) activeSketch.sendCommand("getSdfProps", [])
        const p = activeSketch ? activeSketch.primitives : null
        const parts = []
        function add(n, one, many) { if (n > 0) parts.push(n + " " + (n === 1 ? one : many)) }
        if (p) {
            add(p.texts ? p.texts.length : 0, "text label", "text labels")
            add(p.images ? p.images.length : 0, "image", "images")
            add(p.brackets ? p.brackets.length : 0, "bracket", "brackets")
            // A MOL or SDF file has no arrows or plus signs. An RXN file holds one
            // reaction, so it keeps one arrow and no multitail arrow.
            const arrows = p.rxnArrows ? p.rxnArrows.length : 0
            if (fmt === "rxn") {
                add(arrows - 1, "extra reaction arrow", "extra reaction arrows")
            } else {
                add(arrows, "reaction arrow", "reaction arrows")
                add(p.rxnPluses ? p.rxnPluses.length : 0, "plus sign", "plus signs")
            }
            add(p.multitailArrows ? p.multitailArrows.length : 0, "multitail arrow", "multitail arrows")
        }
        // An SDF file holds the data fields.
        if (fmt !== "sdf") {
            add(propPanel && propPanel.sdfProps ? Object.keys(propPanel.sdfProps).length : 0,
                "SDF data field", "SDF data fields")
        }
        return parts.join(", ")
    }
    // used by dialogs/FileDialogs.qml and dialogs/MessageDialogs.qml
    property url _lossySaveUrl
    property string _lossySaveFmt: ""
    // docId -> "fmt:what is lost" the user already agreed to save without.
    property var _lossySaveAccepted: ({})
    // Writes a MOL, SDF, RXN or KET file. Asks first when the format would drop content.
    function requestPlainSave(fileUrl, fmt) {
        if (!activeSketch) { cancelAfterSave(); return }
        const lost = lossySaveSummary(fmt)
        // Ask once per document for the same loss, not on every Ctrl+S.
        if (lost === "" || _lossySaveAccepted[DocumentManager.activeDocId] === fmt + ":" + lost) {
            writePlainSave(fileUrl, fmt)
            return
        }
        _lossySaveUrl = fileUrl
        _lossySaveFmt = fmt
        messageDialogsGroup.lossySaveDialog.lostText = lost
        messageDialogsGroup.lossySaveDialog.formatName = fmt.toUpperCase()
        messageDialogsGroup.lossySaveDialog.open()
    }
    function writePlainSave(fileUrl, fmt) {
        if (!activeSketch) { cancelAfterSave(); return }
        // finishPlainSave records the file name once the write succeeds.
        pendingSaveUrl = fileUrl
        activeSketch.requestStructure(fmt, "save")
    }

    // Dialog ids below are declared deep in this file's own scope, which is
    // NOT automatically visible outside it (QML id-scoping is document-local —
    // it does not turn an id into a property of the containing root object).
    // AppMenus.qml holds a `win` reference to this window and reaches these
    // dialogs via e.g. `win.openDialog.open()`, so each one needed here MUST
    // be re-exposed as an alias, or that reference silently fails at runtime
    // (same failure class as the earlier executeStructureOp scoping bug).
    property alias openDialog: fileDialogsGroup.openDialog
    property alias gridSaveDialog: fileDialogsGroup.gridSaveDialog
    property alias biopolymerDialog: biopolymerDialog
    property alias smilesDialog: taskDialogsGroup.smilesDialog
    property alias similarityDialog: taskDialogsGroup.similarityDialog
    property alias ionizeDialog: taskDialogsGroup.ionizeDialog
    property alias inchiLoadDialog: taskDialogsGroup.inchiLoadDialog
    property alias rgroupPerMoleculeResultsDialog: taskDialogsGroup.rgroupPerMoleculeResultsDialog
    // Same reasoning: dialogs/FileDialogs.qml's batch export handlers reach
    // these two backend services via win.indigoSvc/win.imagoSvc — both need
    // the same alias treatment as the dialog ids above.
    property alias indigoSvc: indigoSvc
    // used by dialogs/MessageDialogs.qml
    property alias fileIO: fileIO
    property alias imagoSvc: imagoSvc
    property alias uiSettings: uiSettings

    property var docTitles: ({})
    readonly property var _untitledSeq: [1]

    function titleFor(docId) {
        if (docTitles[docId] === undefined) {
            const n = _untitledSeq[0]
            _untitledSeq[0] = n + 1
            docTitles[docId] = "Untitled " + n
        }
        return docTitles[docId]
    }

    property var _recoveredFiles: []
    // docId -> old recovery file path awaiting deletion once its replacement
    // autosave copy actually lands (see onStructureReady's "autosave" branch).
    property var _pendingRecoveryCleanup: ({})

    function restoreRecoveryFiles() {
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        // Sort files so .qtsketch files are restored first (newer format)
        const sortedFiles = window._recoveredFiles.sort((a, b) => {
            const aIsKet = a.endsWith(".ket")
            const bIsKet = b.endsWith(".ket")
            if (aIsKet && !bIsKet) return 1  // ket files last
            if (!aIsKet && bIsKet) return -1 // qtsketch files first
            return 0
        })
        // Each recovery file must land in its own new document -- loadFromFile
        // operates on the currently-active document, so without creating a
        // fresh one per file, a second or later recovery file silently
        // replaces whatever the previous one just restored (confirmed real
        // bug: only the LAST recovered file ever survived). The very first
        // file reuses whatever document is already active (normally the
        // single blank tab the app opened with) instead of leaving an extra
        // empty tab behind.
        let restored = 0
        for (let i = 0; i < sortedFiles.length; i++) {
            // Reuse the starting tab until something has been restored into it.
            const addedId = restored > 0 ? DocumentManager.addDocument() : -1
            let path = appData + "/recovery/" + sortedFiles[i]
            const fwd = path.replace(/\\/g, "/")
            const url = Qt.url(fwd.startsWith("file:") ? fwd : ((fwd.startsWith("/") ? "file://" : "file:///") + fwd))
            const ok = window.loadFromFile(url, true)
            // Keep an unreadable or unloadable recovery file for the next launch.
            if (!ok) {
                console.warn("Recovery: could not restore", path, "- file kept")
                if (addedId >= 0) DocumentManager.closeDocument(addedId)
                continue
            }
            restored++
            // Recovered work is unsaved: drop the recovery path and keep the doc dirty.
            delete docFilePaths[DocumentManager.activeDocId]
            delete docTitles[DocumentManager.activeDocId]
            titleRev++
            removeRecentFile(url)
            if (activeSketch) {
                activeSketch.setDirty(true)
                // Retire the old recovery file once its replacement copy
                // actually lands (onStructureReady's "autosave" branch below)
                // -- requestProjectSerialization is async, so checking
                // fileIO.exists() for the new copy on the very next line would
                // run before the write ever happens and never retry.
                window._pendingRecoveryCleanup[DocumentManager.activeDocId] = path
                activeSketch.requestProjectSerialization("autosave")
            }
        }
    }

    function discardRecoveryFiles() {
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        for (let i = 0; i < window._recoveredFiles.length; i++) {
            fileIO.remove(appData + "/recovery/" + window._recoveredFiles[i])
        }
        window._recoveredFiles = []
    }

    property var _userTemplates: []

    function loadUserTemplates() {
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        const path = appData + "/user_templates.json"
        if (fileIO.exists(path)) {
            const data = fileIO.read(path)
            try {
                window._userTemplates = JSON.parse(data)
            } catch (e) {
                window._userTemplates = []
            }
        }
    }
    
    function saveUserTemplates() {
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        fileIO.mkpath(appData)
        fileIO.write(appData + "/user_templates.json", JSON.stringify(window._userTemplates))
    }

    // Mirrors externally-pushed PropertyPanel values onto the floating
    // instance too. Canvas-derived display values (most of PropertyPanel's
    // own computed bindings) don't need this -- both instances already
    // share the same `canvas: activeCanvas` binding and update themselves.
    // This is only for values a signal handler pushes directly onto
    // `propPanel.X`, which the floating instance would otherwise never see.
    function syncFloatingPanel(props) {
        if (!floatingPropPanel) return
        for (const key in props) floatingPropPanel[key] = props[key]
    }

    Settings {
        id: uiSettings
        category: "ui"
        property bool compactDensity: true
        property bool cpkColorsEnabled: true
        property string recentFiles: "[]"       // JSON array, see js/RecentFiles.js
        property string recentFilesJoined: ""   // read once by Component.onCompleted, then empty
        property bool fgFullStructure: true
        property string panelState: "docked"
        property real floatingPanelX: -1
        property real floatingPanelY: -1
        property string pageSize: "A4"          // for new documents; each document keeps its own size
    }
    Component.onCompleted: {
        if (uiSettings.recentFilesJoined !== "") {
            uiSettings.recentFiles = RecentFiles.fromJoined(uiSettings.recentFilesJoined)
            uiSettings.recentFilesJoined = ""
        }
        Theme.compactDensity = uiSettings.compactDensity
        Theme.cpkColorsEnabled = uiSettings.cpkColorsEnabled
        AppController.fgFullStructure = uiSettings.fgFullStructure
        
        loadUserTemplates()
        
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        fileIO.mkpath(appData + "/recovery")
        // Look for both new .qtsketch format and legacy .ket format
        var recoveredQtsketch = fileIO.listFiles(appData + "/recovery", "autosave_*.qtsketch")
        var recoveredKet = fileIO.listFiles(appData + "/recovery", "autosave_*.ket")
        var recovered = recoveredQtsketch.concat(recoveredKet)
        if (recovered && recovered.length > 0) {
            window._recoveredFiles = recovered
            // Deferred, not opened inline: MessageDialog is a real top-level
            // platform window that centers itself on its parent's geometry. At
            // Component.onCompleted the window has not been shown or sized yet,
            // so it centered on (0,0) and opened at (-208,-137)-(210,110) --
            // title bar and Yes button off-screen, only "No" reachable, while
            // still holding modal keyboard focus (verified via the live window
            // rect). Waiting for the window to actually be sized fixes it.
            recoveryPromptTimer.start()
        }
    }

    Timer {
        id: recoveryPromptTimer
        interval: 250
        repeat: false
        onTriggered: messageDialogsGroup.recoveryDialog.open()
    }

    function selectTool(toolId) {
        if (!activeCanvas) return
        if (toolId === "ATOM_ANY") {
            periodicTablePopup.open()
        } else {
            if (activeCanvas.currentTool === toolId) {
                activeCanvas.currentTool = "SELECT"
            } else {
                activeCanvas.currentTool = toolId
            }
            activeCanvas.forceActiveFocus()
        }
    }

    // Scrolls the workspace so the page's center is centered in the visible
    // viewport. ChemCanvas.fitToMolecule() centers a molecule within the whole
    // A4 page (794x1123 at 100%), but the page is taller than the viewport, so
    // at the default scroll position a perfectly page-centered structure still
    // renders near the bottom edge -- which is what "SMILES import drops the
    // structure off the page" actually was. Deferred by a frame because the
    // content geometry is not final in the same tick a load completes.
    function centerViewOnPage() {
        Qt.callLater(function() {
            const flick = scrollView.contentItem
            if (!flick) return
            // Scroll extent comes from workspaceContent, not flick.contentHeight:
            // ScrollView sizes itself from its content item's implicit geometry and
            // leaves the Flickable's own contentWidth/contentHeight at -1, which
            // silently clamped every target scroll position to 0.
            const maxY = Math.max(0, workspaceContent.height - flick.height)
            const maxX = Math.max(0, workspaceContent.width  - flick.width)
            const targetY = docRect.y + (docRect.height * window.zoomLevel) / 2 - flick.height / 2
            const targetX = docRect.x + (docRect.width  * window.zoomLevel) / 2 - flick.width  / 2
            flick.contentY = Math.max(0, Math.min(targetY, maxY))
            flick.contentX = Math.max(0, Math.min(targetX, maxX))
        })
    }

    Connections {
        target: AppController
        function onFgFullStructureChanged() { uiSettings.fgFullStructure = AppController.fgFullStructure }
    }

    visible: true
    width: 1400
    height: 900
    title: (window.titleRev, window.titleFor(DocumentManager.activeDocId))
           + (activeCanvas && activeCanvas.isDirty ? " *" : "")
           + " \u2014 Sketch"
    color: Theme.background

    property bool _forceQuit: false
    // used by dialogs/MessageDialogs.qml
    property int _quitDirtyCount: 0

    onClosing: function(close_event) {
        if (window._forceQuit) return
        // Check ALL tabs for unsaved changes, not just the active one
        var anyDirty = false
        for (var i = 0; i < canvasRepeater.count; i++) {
            var item = canvasRepeater.itemAt(i)
            if (item && item.isDirty) { anyDirty = true; break }
        }
        if (anyDirty) {
            close_event.accepted = false
            // Quit, not tab close: drop any stale tab-close id.
            window._pendingCloseDocId = -1
            // Show the dirty tab the prompt's Save will act on.
            DocumentManager.activeDocId = item.modelData
            // Discard drops every unsaved tab, so the prompt states how many there are.
            var dirtyCount = 0
            for (var k = 0; k < canvasRepeater.count; k++) {
                var c = canvasRepeater.itemAt(k)
                if (c && c.isDirty) dirtyCount++
            }
            window._quitDirtyCount = dirtyCount
            messageDialogsGroup.unsavedChangesDialog.open()
        } else {
            // Clean exit. Only remove the autosave files for documents that
            // are actually open (and confirmed clean, since anyDirty was
            // false) in THIS session -- a blanket wildcard sweep over every
            // autosave_*.qtsketch/.ket file would also delete recovery files
            // from an unrelated, never-actually-recovered earlier crash
            // (e.g. the user answered "No" to the recovery prompt, or a
            // restore silently failed for one file), permanently losing the
            // only copy of that unsaved work.
            removeOpenAutosaveFiles()
        }
    }

    // used by dialogs/MessageDialogs.qml
    function removeOpenAutosaveFiles() {
        const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
        for (var j = 0; j < DocumentManager.docIds.length; j++) {
            var rid = DocumentManager.recoveryIdFor(DocumentManager.docIds[j])
            fileIO.remove(appData + "/recovery/autosave_" + rid + ".qtsketch")
            fileIO.remove(appData + "/recovery/autosave_" + rid + ".ket")
        }
    }

    // Change cursor globally when processing
    ProgressBar {
        id: processingBar
        anchors.top: parent.top
        anchors.left: parent.left
        anchors.right: parent.right
        height: 2
        indeterminate: true
        visible: window.isProcessing
        z: 9999
    }

    ColumnLayout {
        anchors.fill: parent
        spacing: 0

        // Indigo Backend
        IndigoService {
            id: indigoSvc
        }

        // Imago OCR Backend — chemical-structure image recognition for Insert Image
        ImagoService {
            id: imagoSvc
            onImageRecognized: function(molfile, warningsCount, error) {
                window.isProcessing = false
                const targetCanvas = window.asyncTarget("imago", "Insert Image")
                const targetSketch = targetCanvas ? targetCanvas.sketch : null
                if (!targetSketch) return
                const fileUrl = fileDialogsGroup.imageFileDialog.pendingFileUrl
                const cx = fileDialogsGroup.imageFileDialog.chemX
                const cy = fileDialogsGroup.imageFileDialog.chemY
                if (!error && molfile && warningsCount <= fileDialogsGroup.imageFileDialog.maxAcceptableWarnings) {
                    targetSketch.sendCommand("insertRecognizedStructure", [molfile, cx, cy])
                    imageConfirmBanner.targetDocId = targetCanvas.modelData
                    imageConfirmBanner.expectedRev = targetSketch.editRevision()
                    imageConfirmBanner.pendingFileUrl = fileUrl
                    imageConfirmBanner.chemX = cx
                    imageConfirmBanner.chemY = cy
                    imageConfirmBanner.showBanner(warningsCount)
                } else {
                    // Recognition failed or low-confidence — fall back to a plain image embed.
                    const dataUri = fileIO.readImageAsDataUri(fileUrl)
                    if (dataUri === "") {
                        messageDialogsGroup.workerErrorDialog.errorText = "Failed to load image. Ensure it is a supported format (png, jpg, gif, bmp) and under 5 MB."
                        messageDialogsGroup.workerErrorDialog.severe = false
                        messageDialogsGroup.workerErrorDialog.open()
                    } else {
                        targetSketch.addImage(dataUri, cx - 1.5, cy - 1.5, 3.0, 3.0)
                    }
                }
            }
        }

        // Global Shortcuts — single-key tool switches only fire when the canvas holds focus
        Shortcut { sequence: "S"; enabled: !!(activeCanvas && activeCanvas.activeFocus); onActivated: if (activeCanvas) activeCanvas.currentTool = "SELECT" }
        Shortcut { sequence: "E"; enabled: !!(activeCanvas && activeCanvas.activeFocus); onActivated: if (activeCanvas) activeCanvas.currentTool = "ERASE" }
        Shortcut { sequence: "B"; enabled: !!(activeCanvas && activeCanvas.activeFocus); onActivated: if (activeCanvas) activeCanvas.currentTool = "BOND_1" }
        Shortcut { sequence: "R"; enabled: !!(activeCanvas && activeCanvas.activeFocus); onActivated: if (activeCanvas) activeCanvas.currentTool = "TEMPLATE_BENZENE" }
        Shortcut { sequence: "Ctrl+R"; onActivated: rgroupPanel.open() }
        Shortcut { sequence: "Ctrl+K"; onActivated: commandPalette.open() }

        CommandPalette {
            id: commandPalette
            window: window
        }

        Connections {
            target: indigoSvc
            function onLayoutFinished(newMol, error) {
                window.isProcessing = false
                const isLoadInput = !!window._asyncTags["load_input"]
                const kind = isLoadInput ? "load_input" : "layout"
                const label = isLoadInput ? (window._loadInputLabel || "Load Structure") : "Layout"
                // IndigoService::layout preserves the structure's original centroid,
                // so no forced re-centering for in-place Layout -- only Load from SMILES/InChI centers.
                if (newMol) {
                    window.applyJobResult(kind, label, newMol)
                } else if (error) {
                    messageDialogsGroup.workerErrorDialog.errorText = label + ": " + error
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
                if (isLoadInput) window._asyncTags["load_input"] = null
            }
            function onCommonScaffoldFinished(result, error) {
                window.isProcessing = false
                if (result) {
                    if (window.applyJobResult("scaffold", "Find Common Scaffold", result))
                        window.showNote("Find Common Scaffold", window._pendingBatchNote)
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Find Common Scaffold: " + (error || "unknown error") + window.batchNoteSuffix()
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onRgroupDecompositionFinished(result, error) {
                window.isProcessing = false
                if (result) {
                    if (window.applyJobResult("rgroup", "Decompose to R-Groups", result))
                        window.showNote("Decompose to R-Groups", window._pendingBatchNote)
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Decompose to R-Groups: " + (error || "unknown error") + window.batchNoteSuffix()
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onRgroupPerMoleculeDecompositionFinished(resultsJson, error) {
                window.isProcessing = false
                let rgResults = []
                try { rgResults = resultsJson ? JSON.parse(resultsJson) : [] } catch (e) { rgResults = [] }
                if (rgResults.length > 0) {
                    window._rgroupPerMoleculeResults = rgResults
                    taskDialogsGroup.rgroupPerMoleculeResultsDialog.open()
                    window.showNote("Decompose to R-Groups (per-molecule)", window._pendingBatchNote)
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Decompose to R-Groups (per-molecule): " + (error || "no record could be decomposed") + window.batchNoteSuffix()
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onSimilarityRankFinished(resultJson, error) {
                window.isProcessing = false
                if (resultJson) {
                    try {
                        const arr = JSON.parse(resultJson)
                        arr.sort((a, b) => b.score - a.score)
                        const labels = window._pendingBatchLabels || []
                        const head = []
                        if (window._pendingBatchNote) head.push(window._pendingBatchNote)
                        if (arr.length > 500) head.push("The 500 best of " + arr.length + " molecules are shown.")
                        const lines = arr.slice(0, 500).map((r, i) => {
                            const name = labels[r.index] || ("Record " + (r.index + 1))
                            return (i + 1) + ". " + name + " — " + (r.score * 100).toFixed(1) + "%"
                        })
                        messageDialogsGroup.similarityRankResultDialog.text = head.concat(lines).join("\n")
                        messageDialogsGroup.similarityRankResultDialog.open()
                    } catch (e) {
                        messageDialogsGroup.workerErrorDialog.errorText = "Rank by Similarity: failed to parse results."
                        messageDialogsGroup.workerErrorDialog.severe = false
                        messageDialogsGroup.workerErrorDialog.open()
                    }
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Rank by Similarity: " + (error || "unknown error")
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onBatchAlignFinished(resultJson, error) {
                window.isProcessing = false
                if (resultJson) {
                    const target = window.asyncTarget("batchAlign", "Align Batch to Common Scaffold")
                    if (target && target.sketch) target.sketch.sendCommand("realignSdfBatch", [resultJson])
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Align Batch to Common Scaffold: " + (error || "unknown error")
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            // An SDF, RDF, SMILES, CML or CDX file was read (see loadFromFile).
            function onBatchParsed(count, note) {
                if (count > 0 && activeSketch) {
                    if (!window.batchTargetIsActive()) { window.isProcessing = false; return }
                    activeSketch.takeBatch(indigoSvc)
                    window.showNote("Open file", note)
                } else {
                    window.isProcessing = false
                    messageDialogsGroup.workerErrorDialog.errorText = "Open failed: no valid chemical records were found in " +
                        pendingSdfBatchUrl + "." + (note ? " " + note : "")
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onClean2dFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("clean2d", "Clean 2D", newMol)
            }
            function onAromatizeFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("aromatize", "Aromatize", newMol)
            }
            function onDearomatizeFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("dearomatize", "Dearomatize", newMol)
            }
            function onUnfoldHydrogensFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("unfoldH", "Add explicit hydrogens", newMol)
            }
            function onFoldHydrogensFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("foldH", "Remove explicit hydrogens", newMol)
            }
            function onNormalizeFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("normalize", "Normalize", newMol)
            }
            function onStandardizeFinished(newMol) {
                window.isProcessing = false
                window.applyJobResult("standardize", "Standardize", newMol)
            }
            function onSmilesFinished(smiles) { window.copyOrReport("SMILES", smiles) }
            function onCanonicalSmilesFinished(smiles) { window.copyOrReport("Canonical SMILES", smiles) }
            function onInchiFinished(inchi) { window.copyOrReport("InChI", inchi) }
            function onInchiKeyFinished(inchiKey) { window.copyOrReport("InChIKey", inchiKey) }
            function onHashFinished(hash) { window.copyOrReport("Hash", hash) }
            function onSimilarityFinished(result) {
                if (result) {
                    messageDialogsGroup.similarityResultDialog.text = "Tanimoto similarity: " + result
                    messageDialogsGroup.similarityResultDialog.open()
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText =
                        "Compare Similarity: no result. One of the two structures is empty or could not be read."
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onMassCompositionFinished(result) { window.copyOrReport("Mass Composition", result) }
            function onPkaValuesFinished(result) {
                window.copyOrReport("pKa Values", result,
                             "The structure has no ionisable group, or could not be converted.")
            }
            function onRenderFinished(success, error) {
                // Grid and batch exports also write PNG and other formats; name the real one.
                const m = window.pendingRenderUrl.toString().toLowerCase().match(/\.([a-z0-9]+)$/)
                const ext = m ? m[1].toUpperCase() : ""
                const note = window._pendingRenderNote
                window._pendingRenderNote = ""
                if (!success) {
                    messageDialogsGroup.workerErrorDialog.errorText = (ext ? ext + " export" : "Export") + " failed: " + error
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                } else if (error || note) {
                    // Partial success, e.g. some batch records could not be read.
                    messageDialogsGroup.workerErrorDialog.errorText = "Export finished: " + [note, error].filter(t => t).join(" ")
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onReactionMappingFinished(result, error) {
                window.isProcessing = false
                if (result) {
                    window.applyJobResult("mapping", "Atom Mapping", result)
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Atom Mapping: " + (error || "unknown error")
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onIonizeFinished(result, error) {
                window.isProcessing = false
                if (result) {
                    window.applyJobResult("ionize", "Ionize at pH", result)
                } else {
                    messageDialogsGroup.workerErrorDialog.errorText = "Ionize at pH: " + (error || "unknown error")
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }
            function onPropertiesReady(requestId, mw, mono, mf, atoms, bonds, tpsa, logp, hba, hbd, rotBonds, molarRefractivity, pka, heavyAtoms, isChiral, mostAbundantMass, fragmentCount, ringCount) {
                if (!activeCanvas || window.calcTarget(requestId, true) !== activeCanvas) return
                propPanel.molMW       = mw
                propPanel.molMono     = mono
                propPanel.molFormula  = mf
                propPanel.molAtoms    = atoms
                propPanel.molBonds    = bonds
                propPanel.molTPSA     = tpsa
                propPanel.molLogP     = logp
                propPanel.molHBA      = hba
                propPanel.molHBD      = hbd
                propPanel.molRotBonds = rotBonds
                propPanel.molMolarRefractivity = molarRefractivity
                propPanel.molPka      = pka
                propPanel.molHeavyAtoms = heavyAtoms
                propPanel.molIsChiral   = isChiral
                propPanel.molMostAbundantMass = mostAbundantMass
                propPanel.molFragmentCount = fragmentCount
                propPanel.molRingCount = ringCount
                syncFloatingPanel({
                    molMW: mw, molMono: mono, molFormula: mf, molAtoms: atoms,
                    molBonds: bonds, molTPSA: tpsa, molLogP: logp, molHBA: hba,
                    molHBD: hbd, molRotBonds: rotBonds, molMolarRefractivity: molarRefractivity,
                    molPka: pka, molHeavyAtoms: heavyAtoms, molIsChiral: isChiral,
                    molMostAbundantMass: mostAbundantMass, molFragmentCount: fragmentCount,
                    molRingCount: ringCount
                })
            }
            function onStereoDescriptorsReady(requestId, jsonMap) {
                if (!activeCanvas || window.calcTarget(requestId, true) !== activeCanvas) return
                if (activeSketch) activeSketch.setStereoDescriptors(jsonMap)
            }
            function onCheckIssuesReady(requestId, structuredJson) {
                if (!activeCanvas || window.calcTarget(requestId, requestId === window._calcLatest) !== activeCanvas) return
                if (activeSketch) activeSketch.setCheckIssues(structuredJson)
            }
            function onSubstructureSearchFinished(resultJson, requestId) {
                if (requestId !== window._smartsRequest || !activeCanvas || window.calcTarget(requestId, false) !== activeCanvas) return
                const parsed = JSON.parse(resultJson)
                if (parsed.error) {
                    smartsSearchPopup.statusIsError = true
                    smartsSearchPopup.statusText = parsed.error
                    return
                }
                smartsSearchPopup.statusIsError = false
                smartsSearchPopup.statusText = parsed.matchCount + " match" + (parsed.matchCount === 1 ? "" : "es") + (parsed.truncated ? " (showing first 200)" : "") + " found"
                if (activeSketch) activeSketch.sendCommand("selectSubstructureMatches", [JSON.stringify(parsed)])
            }
            function onCheckFinished(requestId, report) {
                // Inline check warnings (badges, red bonds) are driven by checkIssuesReady,
                // which fires silently on every calc_props cycle. The modal dialog is
                // explicit-only: opened solely when the matching explicit Validate reply arrives.
                if (requestId <= 0 || requestId !== window._explicitCheckReqId) return
                window._explicitCheckReqId = 0
                const target = window.calcTarget(requestId, false)
                if (!target || target !== activeCanvas) return
                taskDialogsGroup.checkResultDialog.reportText = report
                taskDialogsGroup.checkResultDialog.open()
            }
            function onIupacNameReady(name, error, requestId) {
                if (requestId !== window._iupacRequest) return   // a newer request is running
                // Drop a name computed for another tab or an older structure.
                const target = window.calcTarget(requestId, false)
                if (!target || target !== activeCanvas) { name = ""; error = "" }
                propPanel.iupacLoading = false
                propPanel.iupacName = name
                propPanel.iupacError = error
                syncFloatingPanel({ iupacLoading: false, iupacName: name, iupacError: error })
            }

            // Biopolymer load
            function onBiopolymerLoaded(molfile) {
                window.isProcessing = false
                const pendingUrl = window._pendingBioImportUrl
                window._pendingBioImportUrl = ""
                if (!molfile) {
                    window.applyJobResult("biopolymer", "Load biopolymer", molfile)
                    return
                }
                const origTag = window._asyncTags["biopolymer"]
                const origCanvas = window.asyncTarget("biopolymer", "Load biopolymer")
                if (!origCanvas) return

                let addedId = -1
                let targetDocId = origTag ? origTag.docId : DocumentManager.activeDocId
                if (pendingUrl.toString() !== "") {
                    const origSketch = DocumentManager.documentFor(targetDocId)
                    const origNeedsNewTab = origCanvas.isDirty || (!docFilePaths[targetDocId] && window.canvasHasAnyContent(origSketch))
                    if (origNeedsNewTab) {
                        window._tabBeforeOpen = DocumentManager.activeDocId
                        DocumentManager.addDocument()
                        addedId = DocumentManager.activeDocId
                        targetDocId = addedId
                        window.tagAsync("biopolymer")
                    }
                }
                if (window.applyJobResult("biopolymer", "Load biopolymer", molfile)) {
                    if (pendingUrl.toString() !== "" && targetDocId >= 0) {
                        window.setImportedDocTitle(targetDocId, pendingUrl)
                    }
                    biopolymerDialog.onLoadSuccess()
                } else {
                    window.dropFreshTab(addedId)
                }
            }
            function onBiopolymerLoadError(error) {
                window.isProcessing = false
                window._pendingBioImportUrl = ""
                if (biopolymerDialog.visible) {
                    biopolymerDialog.showLoadError(error)
                } else {
                    // File > Open of .helm or .idt does not open the dialog.
                    messageDialogsGroup.workerErrorDialog.errorText = "Open failed: " + error
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
            }

            // Biopolymer export results → shown in dialog textarea
            function onBioSequenceReady(text) { biopolymerDialog.showExportResult("Sequence", text) }
            function onBioFastaReady(text)    { biopolymerDialog.showExportResult("FASTA",    text) }
            function onBioHelmReady(text)     { biopolymerDialog.showExportResult("HELM",     text) }
            function onBioIdtReady(text)      { biopolymerDialog.showExportResult("IDT",      text) }
            function onBioAxoLabsReady(text)  { biopolymerDialog.showExportResult("AxoLabs",  text) }
        }

        Timer {
            id: propUpdateTimer
            interval: 600
            repeat: false
            onTriggered: if (activeSketch) activeSketch.requestSerialize("calc_props")
        }

        Timer {
            id: autosaveTimer
            interval: 60000
            repeat: true
            running: true
            onTriggered: {
                for (let i = 0; i < DocumentManager.docIds.length; i++) {
                    let docId = DocumentManager.docIds[i]
                    if (window.dirtyDocs[docId]) {
                        const sketch = DocumentManager.documentFor(docId)
                        if (sketch) {
                            // Use new project serialization format instead of KET
                            sketch.requestProjectSerialization("autosave")
                        }
                    }
                }
            }
        }

        Connections {
            target: window.activeSketch
            readonly property var structureResponseRoutes: ({
                save: (data) => window.finishPlainSave(data),
                // Ordinary single-structure export now goes through the shared
                // ExportManager/RenderScene pipeline (resolved document style/
                // page settings, proper unit conversion) instead of the old
                // Indigo-direct render path -- render_grid (batch/reaction
                // grids) deliberately stays on indigoSvc, matching this
                // project's own hybrid design (grid layout algorithms are
                // unrelated to this migration).
                render_svg: (data) => window.exportCurrentDocument(data, "svg"),
                render_pdf: (data) => window.exportCurrentDocument(data, "pdf"),
                render_png: (data) => window.exportCurrentDocument(data, "png"),
                render_grid: (data) => indigoSvc.renderReactionGridToFile(data, window.pendingRenderUrl, "pdf"),
                automap: (data) => { window.tagAsync("mapping"); indigoSvc.autoMapReaction(data); },
                ionize: (data) => { window.tagAsync("ionize"); indigoSvc.ionizeAtPh(data, window.pendingIonizePh); },
                clear_mapping: (data) => { window.tagAsync("mapping"); indigoSvc.clearReactionMapping(data); },
                correct_reacting_centers: (data) => { window.tagAsync("mapping"); indigoSvc.correctReactingCenters(data); },
                smiles: (data) => indigoSvc.smiles(data),
                canonical_smiles: (data) => indigoSvc.canonicalSmiles(data),
                inchi: (data) => indigoSvc.inchi(data),
                inchikey: (data) => indigoSvc.inchiKey(data),
                hash: (data) => indigoSvc.hash(data),
                similarity: (data) => indigoSvc.similarity(data, window.pendingSimilarityRef),
                mass_composition: (data) => indigoSvc.massComposition(data),
                pka_values: (data) => indigoSvc.pkaValues(data),
                layout: (data) => { window.isProcessing = true; window.tagAsync("layout"); indigoSvc.layout(data); },
                clean2d: (data) => { window.isProcessing = true; window.tagAsync("clean2d"); indigoSvc.clean2d(data); },
                aromatize: (data) => { window.isProcessing = true; window.tagAsync("aromatize"); indigoSvc.aromatize(data); },
                dearomatize: (data) => { window.isProcessing = true; window.tagAsync("dearomatize"); indigoSvc.dearomatize(data); },
                unfoldH: (data) => { window.isProcessing = true; window.tagAsync("unfoldH"); indigoSvc.unfoldHydrogens(data); },
                foldH: (data) => { window.isProcessing = true; window.tagAsync("foldH"); indigoSvc.foldHydrogens(data); },
                normalize: (data) => { window.isProcessing = true; window.tagAsync("normalize"); indigoSvc.normalize(data); },
                standardize: (data) => { window.isProcessing = true; window.tagAsync("standardize"); indigoSvc.standardize(data); },
                check: (data) => {
                    const reqId = window.newCalcRequest(false);
                    window._explicitCheckReqId = reqId;
                    indigoSvc.checkStructure(data, reqId);
                },
                iupac_name: (data) => { window._iupacRequest = window.newCalcRequest(false); indigoSvc.generateIupacName(data, window._iupacRequest); },
                calc_props: (data) => {
                    const calcId = window.newCalcRequest(true);
                    indigoSvc.calcProperties(data, calcId);
                    indigoSvc.calcStereoDescriptors(data, calcId);
                    indigoSvc.checkStructure(data, calcId);
                    if (activeSketch) {
                        activeSketch.sendCommand("getMoleculeName", []);
                        activeSketch.sendCommand("getSdfProps", []);
                    }
                },
                bio_seq: (data) => indigoSvc.exportBioSequence(data),
                bio_fasta: (data) => indigoSvc.exportBioFasta(data),
                bio_helm: (data) => indigoSvc.exportBioHelm(data),
                bio_idt: (data) => indigoSvc.exportBioIdt(data),
                bio_axolabs: (data) => indigoSvc.exportBioAxoLabs(data),
                    atom_props: (data) => {
                    const props = JSON.parse(data);
                    if (props && props.id !== undefined) {
                        atomPropsDialog.targetDocId = DocumentManager.activeDocId;
                        atomPropsDialog.openForAtom(props.id, props);
                    }
                },
                clipboard_ket: (data) => {
                    if (data && data.length > 0 && activeSketch)
                        activeSketch.setOsClipboardText(data);
                },
                sdf_batch_list: (data) => {
                    window.isProcessing = false;
                    const parsed = JSON.parse(data);
                    window.pendingSdfBatchCount = parsed.count || 0;
                    if (!parsed.count || parsed.count <= 0) {
                        messageDialogsGroup.workerErrorDialog.errorText =
                            "Open failed: no valid chemical records were found in " + pendingSdfBatchUrl + ".";
                        messageDialogsGroup.workerErrorDialog.severe = false;
                        messageDialogsGroup.workerErrorDialog.open();
                    } else if (parsed.count === 1) {
                        window.loadBatchRecord(0);
                    } else {
                        sdfRecordPicker.recordCount = parsed.count;
                        sdfRecordPicker.model = parsed.records;
                        sdfRecordPicker.open();
                    }
                },
                sdf_batch_realigned: (data) => {
                    const parsed = JSON.parse(data);
                    sdfRecordPicker.recordCount = parsed.count;
                    sdfRecordPicker.model = parsed.records;
                },
                sdf_batch_load: (data) => {
                    window.isProcessing = false;
                    if (activeCanvas) {
                        activeCanvas.fitToMolecule();
                        window.centerViewOnPage();
                        const batchPath = pendingSdfBatchUrl ? pendingSdfBatchUrl.toString().toLowerCase() : "";
                        if (batchPath.endsWith(".sdf") && window.pendingSdfBatchCount <= 1) {
                            setDocFile(DocumentManager.activeDocId, pendingSdfBatchUrl);
                            // Just read from disk: not unsaved work.
                            activeCanvas.setClean();
                        } else if (pendingSdfBatchUrl) {
                            setImportedDocTitle(DocumentManager.activeDocId, pendingSdfBatchUrl);
                        }
                    }
                },
                sdf_batch_molfiles: (data) => {
                    const parsed = JSON.parse(data);
                    window._pendingBatchNote = parsed.note || "";
                    if (parsed.molfiles && parsed.molfiles.length >= 2) {
                        if (window._pendingBatchAction === "export_grid") {
                            window._pendingBatchGridMolfiles = parsed.molfiles;
                            fileDialogsGroup.batchGridSaveDialog.open();
                        } else if (window._pendingBatchAction === "export_file") {
                            window._pendingBatchGridMolfiles = parsed.molfiles;
                            window._pendingBatchPropsJson = parsed.props ? JSON.stringify(parsed.props) : "";
                            fileDialogsGroup.batchFileSaveDialog.open();
                        } else if (window._pendingBatchAction === "align") {
                            window.tagAsync("batchAlign");
                            indigoSvc.alignBatchToScaffold(parsed.molfiles);
                        } else if (window._pendingBatchAction === "decompose") {
                            window.tagAsync("rgroup");
                            indigoSvc.decomposeToRGroups(parsed.molfiles);
                        } else if (window._pendingBatchAction === "decompose_permolecule") {
                            indigoSvc.decomposeToRGroupsPerMolecule(parsed.molfiles, parsed.labels);
                        } else if (window._pendingBatchAction === "similarity") {
                            window._pendingBatchLabels = parsed.labels || [];
                            if (!window.pendingSimilarityRefMolfile) {
                                window.isProcessing = false;
                                messageDialogsGroup.workerErrorDialog.errorText = "Rank by Similarity: no active structure to compare against.";
                                messageDialogsGroup.workerErrorDialog.severe = false;
                                messageDialogsGroup.workerErrorDialog.open();
                            } else {
                                indigoSvc.rankBySimilarity(window.pendingSimilarityRefMolfile, parsed.molfiles);
                            }
                        } else {
                            window.tagAsync("scaffold");
                            indigoSvc.findCommonScaffold(parsed.molfiles);
                        }
                    } else {
                        // Exports never set the busy flag; do not clear another job's.
                        if (!window._pendingBatchAction.startsWith("export_")) window.isProcessing = false;
                        messageDialogsGroup.workerErrorDialog.errorText = "Batch structure analysis: not enough valid structures in this batch." + window.batchNoteSuffix();
                        messageDialogsGroup.workerErrorDialog.severe = false;
                        messageDialogsGroup.workerErrorDialog.open();
                    }
                },
                smarts_search: (data) => {
                    window._smartsRequest = window.newCalcRequest(false);
                    indigoSvc.substructureSearch(data, window.pendingSmartsQuery, window._smartsRequest);
                },
                mol_name: (data) => {
                    propPanel.molName = data;
                    syncFloatingPanel({ molName: data })
                },
                sdf_props: (data) => {
                    propPanel.sdfProps = JSON.parse(data);
                    syncFloatingPanel({ sdfProps: JSON.parse(data) })
                },
                clipboard_preview: (data) => {
                    if (activeCanvas) activeCanvas.clipboardPreview = data === "null" ? null : JSON.parse(data);
                },
                biopolymer_seq_view: (data) => {
                    biopolymerSeqView.openSnapshot(data);
                }
            })

            function onStructureReady(reqId, data) {
                const handler = structureResponseRoutes[reqId];
                if (handler) handler(data);
            }
            function onStateUpdated(state, selection, dirty, undoState, redoState, result) {
                // Undo, redo and Settings can change the page. During a margin drag, keep the
                // live preview unless the document's own page settings changed from the drag base.
                if (activeCanvas && activeCanvas.sketch === activeSketch) {
                    const ps = activeSketch.getPageSettings()
                    if (!window._marginDragActive || window.pageSettingsChangedFromDragBase(ps)) {
                        if (window._marginDragActive) window._marginDragBase = ps
                        window.syncUiFromDocumentPageSettings(ps)
                    }
                }
                if (result !== "stereoUpdated" && result !== "checkUpdated" && result !== "selectionOnly") {
                    propUpdateTimer.restart()
                    // A generated name is only valid for the exact structure it was
                    // generated from; any real structural edit (or undo/redo) invalidates it.
                    // Pure selection changes (click/rect/lasso select, select-all, etc.) are
                    // tagged "selectionOnly" by V8Process and don't touch the structure, so
                    // they must not wipe a name the user just generated.
                    propPanel.iupacName = ""
                    propPanel.iupacError = ""
                    syncFloatingPanel({ iupacName: "", iupacError: "" })
                }
            }
            function onErrorOccurred(error) {
                window.isProcessing = false
                propPanel.iupacLoading = false
                syncFloatingPanel({ iupacLoading: false })
                messageDialogsGroup.workerErrorDialog.errorText = error
                // Explicit even though severe defaults to true -- guards against
                // a previous recoverable-error call site's severe = false
                // lingering on this shared dialog instance.
                messageDialogsGroup.workerErrorDialog.severe = true
                messageDialogsGroup.workerErrorDialog.open()
            }
        }

        AppMenus {
            win: window
            Layout.fillWidth: true
        }

        // Top Toolbar
        MainToolbar {
            id: mainToolbar
            win: window
        }

        // Horizontal separator
        Rectangle {
            Layout.fillWidth: true
            Layout.preferredHeight: 1
            color: Theme.outline
        }

        // Document tabs
        RowLayout {
            id: tabRow
            Layout.fillWidth: true
            spacing: 4

            Item {
                id: docTabBarWrapper
                clip: true
                Layout.fillWidth: false
                Layout.preferredWidth: docTabBar.contentWidth
                Layout.maximumWidth: Math.max(0, tabRow.width - newTabBtn.implicitWidth - tabRow.spacing * 2)
                implicitHeight: docTabBar.implicitHeight

                TabBar {
                    id: docTabBar
                    anchors.fill: parent
                    Binding on currentIndex {
                        value: DocumentManager.docIds.indexOf(DocumentManager.activeDocId)
                        restoreMode: Binding.RestoreNone
                    }
                    onCurrentIndexChanged: {
                        var ids = DocumentManager.docIds
                        if (currentIndex >= 0 && currentIndex < ids.length) DocumentManager.activeDocId = ids[currentIndex]
                    }

                    Repeater {
                        model: DocumentManager.docIds
                        TabButton {
                            id: tabBtn
                            indicator: Item {}
                            required property int modelData
                            // titleRev forces re-evaluation after open / save-as / rename
                            text: (window.titleRev, ((window.dirtyDocs[modelData] ? "● " : "") + window.titleFor(modelData)).replace(/&/g, "&&"))

                            // Content-sized and left-aligned, the Fluent tab behaviour.
                            // TabBar stretches its buttons to fill the bar by default,
                            // so a lone document tab spanned the whole window with its
                            // label centred in the middle of empty space. The +32 is
                            // room for the close affordance overlaid on the right.
                            width: Math.min(240, Math.max(120, implicitWidth + (DocumentManager.docIds.length > 1 ? 32 : 16)))
                            rightPadding: DocumentManager.docIds.length > 1 ? 26 : 12

                            onDoubleClicked: {
                                taskDialogsGroup.renameDialog.docId = modelData
                                taskDialogsGroup.renameDialog.open()
                            }

                            Text {
                                // Segoe Fluent Icons Dismiss (U+E8BB) -- same glyph the
                                // window's own Close caption button uses.
                                visible: DocumentManager.docIds.length > 1
                                text: Theme.icon(0xE8BB, 0xF0156)
                                anchors.right: parent ? parent.right : undefined
                                anchors.verticalCenter: parent ? parent.verticalCenter : undefined
                                anchors.rightMargin: 8
                                font { family: Theme.fontIcons; pixelSize: 10 }
                                color: tabMouseArea.containsMouse ? Theme.error : Theme.textSecondary
                                MouseArea {
                                    id: tabMouseArea
                                    anchors.fill: parent
                                    hoverEnabled: true
                                    onClicked: {
                                        if (DocumentManager.docIds.length <= 1) return
                                        if (window.dirtyDocs[tabBtn.modelData]) {
                                            // Switch to the tab being closed first: fileDialogsGroup.saveDialog/the
                                            // structureReady Connections below only ever operate on
                                            // activeSketch/activeCanvas, so saving a *different*,
                                            // still-background tab here would silently save the
                                            // wrong document's content instead.
                                            DocumentManager.activeDocId = tabBtn.modelData
                                            window._pendingCloseDocId = tabBtn.modelData
                                            messageDialogsGroup.unsavedChangesDialog.open()
                                        } else {
                                            DocumentManager.closeDocument(tabBtn.modelData)
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                Rectangle {
                    id: tabIndicator
                    height: 2
                    color: Theme.accent
                    y: docTabBar.height - height
                    x: docTabBar.currentItem ? (docTabBar.currentItem.x - (docTabBar.contentItem && docTabBar.contentItem.contentX !== undefined ? docTabBar.contentItem.contentX : 0)) : 0
                    width: docTabBar.currentItem ? docTabBar.currentItem.width : 0
                    Behavior on x { NumberAnimation { duration: Theme.durationFast; easing.type: Easing.BezierSpline; easing.bezierCurve: Theme.easingDecelerate } }
                    Behavior on width { NumberAnimation { duration: Theme.durationFast; easing.type: Easing.BezierSpline; easing.bezierCurve: Theme.easingDecelerate } }
                }
            }

            ToolButton {
                id: newTabBtn
                Layout.alignment: Qt.AlignVCenter
                implicitWidth: Theme.controlHeight
                implicitHeight: Theme.controlHeight
                text: Theme.icon(0xE710, 0xF0415)
                font { family: Theme.fontIcons; pixelSize: Theme.iconSize }
                Accessible.name: "New document"
                ToolTip.text: "New document"
                ToolTip.visible: hovered
                ToolTip.delay: 500
                onClicked: DocumentManager.addDocument()
            }

            Item { Layout.fillWidth: true }
        }

        RowLayout {
            Layout.fillWidth: true
            Layout.fillHeight: true
            spacing: 0

            ToolPanel {
                Layout.preferredWidth: Theme.toolPanelWidth
                Layout.fillHeight: true
                sketch: window.activeSketch
                win: window
                currentTool: activeCanvas ? activeCanvas.currentTool : "SELECT"
                onToolSelected: (toolId) => window.selectTool(toolId)
            }

            // Thin separator
            Rectangle {
                Layout.preferredWidth: 1
                Layout.fillHeight: true
                color: Theme.outline
            }

            ColumnLayout {
                Layout.fillWidth: true
                Layout.fillHeight: true
                spacing: 0

                // Top Ruler
                Item {
                    id: topRulerSlot
                    Layout.fillWidth: true
                    Layout.preferredHeight: 24
                    Layout.leftMargin: 24 // Align with the left ruler width
                    onWidthChanged: Qt.callLater(topRuler.syncGeometry)
                    onHeightChanged: Qt.callLater(topRuler.syncGeometry)
                    onXChanged: Qt.callLater(topRuler.syncGeometry)
                    onYChanged: Qt.callLater(topRuler.syncGeometry)

                    // Ruler units label in the 24px corner above leftRuler.
                    Text {
                        text: "cm"
                        x: -20
                        y: 6
                        color: Theme.rulerColor
                        font { pixelSize: Theme.fontSizeCaption; family: Theme.fontMono }
                    }

                    Canvas {
                        id: topRuler
                        antialiasing: true
                        Accessible.role: Accessible.Graphic
                        Accessible.name: "Horizontal ruler"

                        readonly property real dpr: Screen.devicePixelRatio || 1
                        property real scrollX: scrollView.contentItem.contentX
                        property real zoom: window.zoomLevel
                        property real docX: docRect.x
                        property var margins: window.pageMargins
                        property var pageMm: window.pageMm

                        readonly property real cmPixels: window.pixelsPerCm * zoom
                        readonly property real startX: docX - scrollX

                        function syncGeometry() {
                            const d = dpr
                            const origin = topRulerSlot.mapToItem(null, 0, 0)
                            const sx = Theme.snapSize(origin.x, d) - origin.x
                            const sy = Theme.snapSize(origin.y, d) - origin.y
                            const sw = Theme.snapSize(topRulerSlot.width, d)
                            const sh = Theme.snapSize(topRulerSlot.height, d)
                            if (x !== sx) x = sx
                            if (y !== sy) y = sy
                            if (width !== sw) width = sw
                            if (height !== sh) height = sh
                            requestPaint()
                        }

                        Screen.onDevicePixelRatioChanged: Qt.callLater(syncGeometry)
                        Component.onCompleted: Qt.callLater(syncGeometry)
                        Connections {
                            target: window
                            function onWidthChanged() { Qt.callLater(topRuler.syncGeometry) }
                            function onHeightChanged() { Qt.callLater(topRuler.syncGeometry) }
                        }
                        Connections {
                            target: Theme
                            function onCompactDensityChanged() { Qt.callLater(topRuler.syncGeometry) }
                        }
                        Connections {
                            target: uiSettings
                            function onPanelStateChanged() { Qt.callLater(topRuler.syncGeometry) }
                        }

                        onScrollXChanged: requestPaint()
                        onZoomChanged: requestPaint()
                        onDocXChanged: requestPaint()
                        onWidthChanged: requestPaint()
                        onMarginsChanged: requestPaint()
                        onPageMmChanged: requestPaint()

                        onPaint: {
                            const d = dpr;
                            const ctx = getContext("2d");
                            ctx.clearRect(0, 0, width, height);
                            ctx.fillStyle = Theme.surface.toString();
                            ctx.fillRect(0, 0, width, height);
                            ctx.strokeStyle = Theme.rulerColor;
                            ctx.fillStyle = Theme.rulerColor;
                            ctx.lineWidth = 1 / d;
                            ctx.font = Theme.fontSizeCaption + "px " + Theme.fontMonoCss;
                            ctx.beginPath();

                            const mmStep = cmPixels < 8 ? 10 : (cmPixels < 20 ? 5 : 1);
                            for (let mm = -500; mm < 1500; mm += mmStep) {
                                const i = mm / 10.0;
                                const x = Theme.snapLine(startX + (i * cmPixels) - topRuler.x, d);
                                if (x < 0) continue;
                                if (x > width) break;

                                if (mm % 10 === 0) {
                                    ctx.moveTo(x, 0); ctx.lineTo(x, height);
                                    if (mm !== 0) ctx.fillText((mm / 10).toString(), x + 2, 10);
                                } else if (mm % 5 === 0) {
                                    ctx.moveTo(x, height/2); ctx.lineTo(x, height);
                                } else {
                                    ctx.moveTo(x, height - 5); ctx.lineTo(x, height);
                                }
                            }
                            ctx.stroke();

                            // Shade left and right margins
                            ctx.save();
                            ctx.globalAlpha = 0.15;
                            ctx.fillStyle = Theme.rulerColor;

                            const pWidthMm = window.pageMm.w;
                            const marginLeftPx = startX + (window.pageMargins.left * cmPixels);
                            const marginRightPx = startX + ((pWidthMm/10 - window.pageMargins.right) * cmPixels);
                            const pageWidthPx = startX + ((pWidthMm/10) * cmPixels);

                            const leftRectW = Math.max(0, Math.min(marginLeftPx, width));
                            ctx.fillRect(0, 0, leftRectW, height);

                            const rightRectX = Math.max(0, Math.min(marginRightPx, width));
                            const rightRectW = Math.max(0, Math.min(pageWidthPx, width) - rightRectX);
                            ctx.fillRect(rightRectX, 0, rightRectW, height);

                            ctx.restore();

                            const borderY = (Math.round(height * d) - 0.5) / d;
                            ctx.beginPath();
                            ctx.moveTo(0, borderY);
                            ctx.lineTo(width, borderY);
                            ctx.stroke();
                        }

                        MouseArea {
                            id: leftMarginDrag
                            width: 6
                            height: parent.height
                            x: parent.startX + (window.pageMargins.left * parent.cmPixels) - 3
                            y: 0
                            cursorShape: Qt.SizeHorCursor

                            property real dragStartX: 0
                            property real marginStartX: 0

                            onPressed: (mouse) => {
                                window._marginDragActive = true
                                window.captureMarginDragBase()
                                let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                dragStartX = parentPos.x
                                marginStartX = window.pageMargins.left
                            }

                            onPositionChanged: (mouse) => {
                                if (pressed) {
                                    let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                    let deltaX = parentPos.x - dragStartX
                                    let deltaCm = deltaX / parent.cmPixels
                                    let newMargin = marginStartX + deltaCm

                                    let pWidthCm = window.pageMm.w / 10
                                    let maxMargin = pWidthCm - window.pageMargins.right - 1.0
                                    newMargin = Math.max(0.0, Math.min(newMargin, maxMargin))

                                    let margins = {
                                        left: newMargin,
                                        right: window.pageMargins.right,
                                        top: window.pageMargins.top,
                                        bottom: window.pageMargins.bottom
                                    }
                                    window.pageMargins = margins
                                }
                            }
                            onReleased: window.endMarginDrag(true)
                            onCanceled: window.endMarginDrag(false)
                        }

                        MouseArea {
                            id: rightMarginDrag
                            width: 6
                            height: parent.height
                            x: {
                                let pWidthCm = window.pageMm.w / 10
                                return parent.startX + ((pWidthCm - window.pageMargins.right) * parent.cmPixels) - 3
                            }
                            y: 0
                            cursorShape: Qt.SizeHorCursor

                            property real dragStartX: 0
                            property real marginStartX: 0

                            onPressed: (mouse) => {
                                window._marginDragActive = true
                                window.captureMarginDragBase()
                                let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                dragStartX = parentPos.x
                                marginStartX = window.pageMargins.right
                            }

                            onPositionChanged: (mouse) => {
                                if (pressed) {
                                    let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                    let deltaX = parentPos.x - dragStartX
                                    let deltaCm = deltaX / parent.cmPixels
                                    let newMargin = marginStartX - deltaCm

                                    let pWidthCm = window.pageMm.w / 10
                                    let maxMargin = pWidthCm - window.pageMargins.left - 1.0
                                    newMargin = Math.max(0.0, Math.min(newMargin, maxMargin))

                                    let margins = {
                                        left: window.pageMargins.left,
                                        right: newMargin,
                                        top: window.pageMargins.top,
                                        bottom: window.pageMargins.bottom
                                    }
                                    window.pageMargins = margins
                                }
                            }
                            onReleased: window.endMarginDrag(true)
                            onCanceled: window.endMarginDrag(false)
                        }
                    }
                }

                RowLayout {
                    Layout.fillWidth: true
                    Layout.fillHeight: true
                    spacing: 0

                    // Left Ruler
                    Item {
                        id: leftRulerSlot
                        Layout.preferredWidth: 24
                        Layout.fillHeight: true
                        onWidthChanged: Qt.callLater(leftRuler.syncGeometry)
                        onHeightChanged: Qt.callLater(leftRuler.syncGeometry)
                        onXChanged: Qt.callLater(leftRuler.syncGeometry)
                        onYChanged: Qt.callLater(leftRuler.syncGeometry)

                        Canvas {
                            id: leftRuler
                            antialiasing: true
                            Accessible.role: Accessible.Graphic
                            Accessible.name: "Vertical ruler"

                            readonly property real dpr: Screen.devicePixelRatio || 1
                            property real scrollY: scrollView.contentItem.contentY
                            property real zoom: window.zoomLevel
                            property real docY: docRect.y
                            property var margins: window.pageMargins
                            property var pageMm: window.pageMm

                            readonly property real cmPixels: window.pixelsPerCm * zoom
                            readonly property real startY: docY - scrollY

                            function syncGeometry() {
                                const d = dpr
                                const origin = leftRulerSlot.mapToItem(null, 0, 0)
                                const sx = Theme.snapSize(origin.x, d) - origin.x
                                const sy = Theme.snapSize(origin.y, d) - origin.y
                                const sw = Theme.snapSize(leftRulerSlot.width, d)
                                const sh = Theme.snapSize(leftRulerSlot.height, d)
                                if (x !== sx) x = sx
                                if (y !== sy) y = sy
                                if (width !== sw) width = sw
                                if (height !== sh) height = sh
                                requestPaint()
                            }

                            Screen.onDevicePixelRatioChanged: Qt.callLater(syncGeometry)
                            Component.onCompleted: Qt.callLater(syncGeometry)
                            Connections {
                                target: window
                                function onWidthChanged() { Qt.callLater(leftRuler.syncGeometry) }
                                function onHeightChanged() { Qt.callLater(leftRuler.syncGeometry) }
                            }
                            Connections {
                                target: Theme
                                function onCompactDensityChanged() { Qt.callLater(leftRuler.syncGeometry) }
                            }
                            Connections {
                                target: uiSettings
                                function onPanelStateChanged() { Qt.callLater(leftRuler.syncGeometry) }
                            }

                            onScrollYChanged: requestPaint()
                            onZoomChanged: requestPaint()
                            onDocYChanged: requestPaint()
                            onHeightChanged: requestPaint()
                            onMarginsChanged: requestPaint()
                            onPageMmChanged: requestPaint()

                            onPaint: {
                                const d = dpr;
                                const ctx = getContext("2d");
                                ctx.clearRect(0, 0, width, height);
                                ctx.fillStyle = Theme.surface.toString();
                                ctx.fillRect(0, 0, width, height);
                                ctx.strokeStyle = Theme.rulerColor;
                                ctx.fillStyle = Theme.rulerColor;
                                ctx.lineWidth = 1 / d;
                                ctx.font = Theme.fontSizeCaption + "px " + Theme.fontMonoCss;
                                ctx.beginPath();

                                const mmStep = cmPixels < 8 ? 10 : (cmPixels < 20 ? 5 : 1);
                                for (let mm = -500; mm < 1500; mm += mmStep) {
                                    const i = mm / 10.0;
                                    const y = Theme.snapLine(startY + (i * cmPixels) - leftRuler.y, d);
                                    if (y < 0) continue;
                                    if (y > height) break;

                                    if (mm % 10 === 0) {
                                        ctx.moveTo(0, y); ctx.lineTo(width, y);
                                        if (mm !== 0) ctx.fillText((mm / 10).toString(), 2, y + 10);
                                    } else if (mm % 5 === 0) {
                                        ctx.moveTo(width/2, y); ctx.lineTo(width, y);
                                    } else {
                                        ctx.moveTo(width - 5, y); ctx.lineTo(width, y);
                                    }
                                }
                                ctx.stroke();

                                // Shade top and bottom margins
                                ctx.save();
                                ctx.globalAlpha = 0.15;
                                ctx.fillStyle = Theme.rulerColor;

                                const pHeightMm = window.pageMm.h;
                                const marginTopPx = startY + (window.pageMargins.top * cmPixels);
                                const marginBottomPx = startY + ((pHeightMm/10 - window.pageMargins.bottom) * cmPixels);
                                const pageHeightPx = startY + ((pHeightMm/10) * cmPixels);

                                const topRectH = Math.max(0, Math.min(marginTopPx, height));
                                ctx.fillRect(0, 0, width, topRectH);

                                const bottomRectY = Math.max(0, Math.min(marginBottomPx, height));
                                const bottomRectH = Math.max(0, Math.min(pageHeightPx, height) - bottomRectY);
                                ctx.fillRect(0, bottomRectY, width, bottomRectH);

                                ctx.restore();

                                const borderX = (Math.round(width * d) - 0.5) / d;
                                ctx.beginPath();
                                ctx.moveTo(borderX, 0);
                                ctx.lineTo(borderX, height);
                                ctx.stroke();
                            }

                            MouseArea {
                                id: topMarginDrag
                                width: parent.width
                                height: 6
                                x: 0
                                y: parent.startY + (window.pageMargins.top * parent.cmPixels) - 3
                                cursorShape: Qt.SizeVerCursor

                                property real dragStartY: 0
                                property real marginStartY: 0

                                onPressed: (mouse) => {
                                    window._marginDragActive = true
                                    window.captureMarginDragBase()
                                    let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                    dragStartY = parentPos.y
                                    marginStartY = window.pageMargins.top
                                }

                                onPositionChanged: (mouse) => {
                                    if (pressed) {
                                        let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                        let deltaY = parentPos.y - dragStartY
                                        let deltaCm = deltaY / parent.cmPixels
                                        let newMargin = marginStartY + deltaCm

                                        let pHeightCm = window.pageMm.h / 10
                                        let maxMargin = pHeightCm - window.pageMargins.bottom - 1.0
                                        newMargin = Math.max(0.0, Math.min(newMargin, maxMargin))

                                        let margins = {
                                            left: window.pageMargins.left,
                                            right: window.pageMargins.right,
                                            top: newMargin,
                                            bottom: window.pageMargins.bottom
                                        }
                                        window.pageMargins = margins
                                    }
                                }
                                onReleased: window.endMarginDrag(true)
                                onCanceled: window.endMarginDrag(false)
                            }

                            MouseArea {
                                id: bottomMarginDrag
                                width: parent.width
                                height: 6
                                x: 0
                                y: {
                                    const pHeightCm = window.pageMm.h / 10
                                    return parent.startY + ((pHeightCm - window.pageMargins.bottom) * parent.cmPixels) - 3
                                }
                                cursorShape: Qt.SizeVerCursor

                                property real dragStartY: 0
                                property real marginStartY: 0

                                onPressed: (mouse) => {
                                    window._marginDragActive = true
                                    window.captureMarginDragBase()
                                    let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                    dragStartY = parentPos.y
                                    marginStartY = window.pageMargins.bottom
                                }

                                onPositionChanged: (mouse) => {
                                    if (pressed) {
                                        let parentPos = mapToItem(parent, mouse.x, mouse.y)
                                        let deltaY = parentPos.y - dragStartY
                                        let deltaCm = deltaY / parent.cmPixels
                                        let newMargin = marginStartY - deltaCm

                                        let pHeightCm = window.pageMm.h / 10
                                        let maxMargin = pHeightCm - window.pageMargins.top - 1.0
                                        newMargin = Math.max(0.0, Math.min(newMargin, maxMargin))

                                        let margins = {
                                            left: window.pageMargins.left,
                                            right: window.pageMargins.right,
                                            top: window.pageMargins.top,
                                            bottom: newMargin
                                        }
                                        window.pageMargins = margins
                                    }
                                }
                                onReleased: window.endMarginDrag(true)
                                onCanceled: window.endMarginDrag(false)
                            }
                        }
                    }

                    // Plain Item as the RowLayout-managed cell (Layout.fillWidth/
                    // fillHeight live here), so scrollView and the empty-canvas
                    // overlay below can both anchors.fill: parent as ordinary
                    // siblings without QML's "anchors on a layout-managed item is
                    // undefined behavior" warning (confirmed hit when scrollView
                    // itself carried both the Layout.* properties and was the
                    // anchor target for a RowLayout-level sibling).
                    Item {
                        id: workspaceViewport
                        Layout.fillWidth: true
                        Layout.fillHeight: true

                    ScrollView {
                        id: scrollView
                        anchors.fill: parent
                        clip: true
                        ScrollBar.horizontal.policy: ScrollBar.AlwaysOn
                        ScrollBar.vertical.policy: ScrollBar.AlwaysOn
                        // ScrollView infers its scrollable extent from the content item's
                        // IMPLICIT size, but workspaceContent is a plain Item whose explicit
                        // width/height (below) never becomes implicitWidth/implicitHeight
                        // automatically (unlike Column/Row/Layout types). Without this, ScrollView
                        // thought content was always exactly viewport-sized -- the scrollbar thumb
                        // filled the whole track (nothing to grab) and wheel/drag scrolling did
                        // nothing. Same bug class already hit and fixed in components/
                        // StatusPlaceholder.qml; see also centerViewOnPage()'s own comment above,
                        // which worked around half of this same problem for a different call site.
                        contentWidth: workspaceContent.width
                        contentHeight: workspaceContent.height
                        // Mouse drags on the page belong to the canvas (draw, move, rotate,
                        // rubber-band). An interactive Flickable steals the pointer grab once a
                        // drag passes its threshold: the canvas got onCanceled mid-gesture and
                        // the page scrolled instead. Scrolling stays available through the
                        // scroll bars.
                        Component.onCompleted: scrollView.contentItem.interactive = false

                        Item {
                            id: workspaceContent
                            width: Math.max(workspaceViewport.width - scrollView.ScrollBar.vertical.width, (docRect.width * window.zoomLevel) + 100)
                            height: Math.max(workspaceViewport.height - scrollView.ScrollBar.horizontal.height, (docRect.height * window.zoomLevel) + 100)

                            Rectangle {
                                anchors.fill: parent
                                color: Theme.workspaceBackground
                            }

                            Rectangle {
                                id: docRect
                                width: Math.round(window.pageMm.w * window.pixelsPerCm / 10)
                                height: Math.round(window.pageMm.h * window.pixelsPerCm / 10)
                                color: Theme.surface
                                scale: window.zoomLevel
                                transformOrigin: Item.TopLeft
                                
                                x: Math.max(50, (parent.width - (width * window.zoomLevel)) / 2)
                                y: 50

                                Repeater {
                                    id: canvasRepeater
                                    model: DocumentManager.docIds
                                    anchors.fill: parent

                                    ChemCanvas {
                                        id: canvasInstance
                                        required property int modelData
                                        anchors.fill: parent
                                        visible: modelData === DocumentManager.activeDocId
                                        sketch: DocumentManager.documentFor(modelData)

                                        onIsDirtyChanged: {
                                            var d = window.dirtyDocs
                                            d[modelData] = isDirty
                                            window.dirtyDocs = d
                                        }
                                        onCopyImageFailed: window.reportCopyImage()
                                        Component.onCompleted: {
                                            if (modelData === DocumentManager.activeDocId) window.activeCanvas = canvasInstance
                                        }

                                        onAtomPropertiesRequested: (atomId) => {
                                            if (canvasInstance.sketch) canvasInstance.sketch.requestAtomProperties(atomId)
                                        }

                                        onTextEditRequested: (textId, content, chemX, chemY, isBold, isItalic) => {
                                            taskDialogsGroup.textDialog.textId = textId
                                            taskDialogsGroup.textDialog.chemX = chemX
                                            taskDialogsGroup.textDialog.chemY = chemY
                                            taskDialogsGroup.textDialog.inputText = content
                                            taskDialogsGroup.textDialog.isBold = isBold
                                            taskDialogsGroup.textDialog.isItalic = isItalic
                                            taskDialogsGroup.textDialog.open()
                                        }
                                        onImageInsertRequested: (cx, cy) => {
                                            fileDialogsGroup.imageFileDialog.chemX = cx
                                            fileDialogsGroup.imageFileDialog.chemY = cy
                                            fileDialogsGroup.imageFileDialog.open()
                                        }

                                        Connections {
                                            target: canvasInstance.sketch
                                            function onStructureReady(reqId, data) {
                                                if (reqId === "autosave") {
                                                    // Writes the recovery copy for this tab, active or not.
                                                    const appData = StandardPaths.writableLocation(StandardPaths.AppDataLocation)
                                                    const rid = DocumentManager.recoveryIdFor(canvasInstance.modelData)
                                                    const newCopy = appData + "/recovery/autosave_" + rid + ".qtsketch"
                                                    const wroteOk = !!data && data.length > 0 && fileIO.write(newCopy, data)
                                                    // Retire the stale pre-restore recovery file for this exact
                                                    // document only if its replacement copy actually landed on disk.
                                                    const stalePath = window._pendingRecoveryCleanup[canvasInstance.modelData]
                                                    if (wroteOk && stalePath) {
                                                        delete window._pendingRecoveryCleanup[canvasInstance.modelData]
                                                        if (newCopy !== stalePath) fileIO.remove(stalePath)
                                                    }
                                                } else if (reqId === "autosave_template") {
                                                    window._finishTemplateSave(data)
                                                }
                                            }
                                        }
                                    }
                                }

                                Connections {
                                    target: DocumentManager
                                    function onActiveDocIdChanged() {
                                        for (var i = 0; i < canvasRepeater.count; i++) {
                                            var item = canvasRepeater.itemAt(i)
                                            if (item && item.modelData === DocumentManager.activeDocId) {
                                                window.activeCanvas = item
                                            }
                                        }
                                    }
                                }

                            }
                        }
                    }

                    // A true sibling of scrollView (not a child of docRect, and not
                    // placed inside scrollView's own content either, to avoid
                    // relying on how ScrollView handles extra non-Flickable
                    // children), both anchors.fill: parent within the wrapper Item
                    // above. docRect is the full, zoomable/scrollable page (794x1123
                    // at 100% for A4) -- centering on IT places the hint at the
                    // page's true center, which sits below the visible viewport at
                    // default scroll/zoom (confirmed empirically: a debug marker
                    // centered on docRect rendered well below the on-screen page
                    // area). Filling the wrapper instead overlays it exactly on the
                    // visible viewport, independent of zoom/scroll, and being
                    // declared after scrollView here means it paints on top at the
                    // same default z.
                    Item {
                        anchors.fill: parent
                        StatusPlaceholder {
                            anchors.centerIn: parent
                            visible: !!(window.activeCanvas && !window.canvasHasAnyContent(window.activeSketch))
                            mode: "empty"
                            message: "Empty Canvas"
                            detail: "Select a tool on the left to start drawing,\nor drop a molecule file here"
                        }
                    }
                    } // end wrapper Item
                }
            }

            Rectangle {
                Layout.preferredWidth: 1
                Layout.fillHeight: true
                color: Theme.outline
            }

            AtomBar {
                Layout.preferredWidth: Theme.toolPanelWidth
                Layout.fillHeight: true
                currentTool: activeCanvas ? activeCanvas.currentTool : "SELECT"
                onToolSelected: (id) => window.selectTool(id)
            }

            // Thin separator (hidden when the docked panel is collapsed/floating --
            // there's nothing for it to separate from in that state).
            Rectangle {
                Layout.preferredWidth: 1
                Layout.fillHeight: true
                color: Theme.outline
                visible: uiSettings.panelState === "docked"
            }

            PropertyPanel {
                id: propPanel
                Layout.preferredWidth: uiSettings.panelState === "docked" ? Theme.propertyPanelWidth : 0
                Layout.fillHeight: true
                visible: uiSettings.panelState === "docked"
                canvas: activeCanvas
                win: window
            }

            // Slim re-expand tab, shown only when the panel isn't docked (covers
            // both "collapsed" and, once Task 4 lands, "floating").
            Rectangle {
                Layout.preferredWidth: 20
                Layout.fillHeight: true
                visible: uiSettings.panelState !== "docked"
                color: Theme.surface

                Text {
                    anchors.centerIn: parent
                    text: "◀"
                    font.pixelSize: Theme.fontSizeCaption
                    color: Theme.textSecondary
                }

                MouseArea {
                    anchors.fill: parent
                    cursorShape: Qt.PointingHandCursor
                    onClicked: uiSettings.panelState = "docked"
                }
            }
        }

        // Resizable splitter + per-document Mass Spectrometry docked viewer
        Rectangle {
            visible: window.msPanelVisible
            Layout.fillWidth: true
            Layout.preferredHeight: 5
            color: msSplitterMouse.containsMouse || msSplitterMouse.pressed ? Theme.accent : Theme.outline

            MouseArea {
                id: msSplitterMouse
                anchors.fill: parent
                hoverEnabled: true
                cursorShape: Qt.SizeVerCursor
                property real startGlobalY: 0
                property real startHeight: 270
                onPressed: function(mouse) {
                    startGlobalY = mapToItem(null, 0, mouse.y).y
                    startHeight = window.msPanelHeight
                }
                onPositionChanged: function(mouse) {
                    if (!pressed) return
                    const curY = mapToItem(null, 0, mouse.y).y
                    const delta = startGlobalY - curY
                    window.msPanelHeight = Math.max(170, Math.min(window.height * 0.65, startHeight + delta))
                }
            }
        }

        MSPanel {
            id: msPanel
            visible: window.msPanelVisible
            Layout.fillWidth: true
            Layout.preferredHeight: window.msPanelVisible ? window.msPanelHeight : 0
            sketch: window.activeSketch
            onImportRequested: fileDialogsGroup.msOpenDialog.open()
            onExportRequested: fileDialogsGroup.msExportDialog.open()
            onCloseRequested: window.msPanelVisible = false
        }

        // Bottom bar: quick-atom picker + status/zoom controls, merged into
        // one row (was two stacked bars costing ~80px combined; see
        // docs/superpowers/specs/2026-10-06-layout-space-maximization-design.md).
        // Tall enough to actually contain a standard-height control plus its
        // padding; at a tighter fixed height the controls inside were
        // squeezed, which is what made the zoom handle read as oversized.
        Rectangle {
            Layout.fillWidth: true
            Layout.preferredHeight: Theme.controlHeight + 8
            color: Theme.surface

            Rectangle {
                anchors.top: parent.top
                width: parent.width
                height: 1
                color: Theme.outline
            }

            RowLayout {
                anchors {
                    left: parent ? parent.left : undefined
                    right: parent ? parent.right : undefined
                    leftMargin: 10
                    rightMargin: 16
                    verticalCenter: parent ? parent.verticalCenter : undefined
                }
                spacing: Theme.spacingMedium

                Text {
                    id: statusToolText
                    text: activeCanvas ? ToolLabels.label(activeCanvas.currentTool) : "No document"
                    color: Theme.textSecondary
                    font { pixelSize: Theme.fontSizeCaption; family: Theme.fontFamily }
                    Accessible.role: Accessible.StaticText
                    Accessible.name: text
                }

                Rectangle {
                    Layout.preferredWidth: 1
                    Layout.preferredHeight: 16
                    Layout.alignment: Qt.AlignVCenter
                    color: Theme.outline
                    visible: statusCountsText.visible
                }

                // text: bindings evaluate even while visible is false, so every
                // dereference below stays guarded down to the leaf array.
                Text {
                    id: statusCountsText
                    visible: !!(activeSketch && activeSketch.primitives && activeSketch.primitives.atoms && activeSketch.primitives.bonds)
                    text: {
                        if (!activeSketch || !activeSketch.primitives || !activeSketch.primitives.atoms || !activeSketch.primitives.bonds) return ""
                        const na = activeSketch.primitives.atoms.length
                        const nb = activeSketch.primitives.bonds.length
                        return na + (na === 1 ? " atom" : " atoms") + " \u00b7 " + nb + (nb === 1 ? " bond" : " bonds")
                    }
                    color: Theme.textSecondary
                    font { pixelSize: Theme.fontSizeCaption; family: Theme.fontFamily }
                    Accessible.role: Accessible.StaticText
                    Accessible.name: text
                }

                Rectangle {
                    Layout.preferredWidth: 1
                    Layout.preferredHeight: 16
                    Layout.alignment: Qt.AlignVCenter
                    color: Theme.outline
                    visible: statusSelectionText.visible
                }

                Text {
                    id: statusSelectionText
                    visible: !!(activeSketch && activeSketch.selection && Selection.totalCount(activeSketch) > 0)
                    text: {
                        const sel = activeSketch ? activeSketch.selection : null
                        if (!sel) return ""
                        const na = sel.atom_ids ? sel.atom_ids.length : 0
                        const nb = sel.bond_ids ? sel.bond_ids.length : 0
                        const rest = Selection.totalCount(activeSketch) - na - nb
                        let parts = na + (na === 1 ? " atom, " : " atoms, ") + nb + (nb === 1 ? " bond" : " bonds") + " selected"
                        if (rest > 0) parts += " +" + rest
                        return parts
                    }
                    color: Theme.textSecondary
                    font { pixelSize: Theme.fontSizeCaption; family: Theme.fontFamily }
                    Accessible.role: Accessible.StaticText
                    Accessible.name: text
                }

                Rectangle {
                    property int issueCount: {
                        if (!activeSketch || !activeSketch.primitives) return 0;
                        let count = 0;
                        if (activeSketch.primitives.atoms) {
                            for (let i = 0; i < activeSketch.primitives.atoms.length; i++) {
                                if (activeSketch.primitives.atoms[i].checkWarning) count++;
                            }
                        }
                        if (activeSketch.primitives.bonds) {
                            for (let j = 0; j < activeSketch.primitives.bonds.length; j++) {
                                if (activeSketch.primitives.bonds[j].checkWarning) count++;
                            }
                        }
                        return count;
                    }
                    visible: issueCount > 0
                    Layout.preferredWidth: issueRow.implicitWidth + 12
                    Layout.preferredHeight: 20
                    Layout.alignment: Qt.AlignVCenter
                    radius: 10
                    color: Theme.error

                    RowLayout {
                        id: issueRow
                        anchors.centerIn: parent
                        spacing: 4
                        Text {
                            // Segoe Fluent Icons: Warning (U+E7BA). Built from a
                            // char code rather than pasted inline — private-use
                            // codepoints do not survive every editing path.
                            text: Theme.icon(0xE7BA, 0xF0026)
                            color: Theme.badgeText
                            font { family: Theme.fontIcons; pixelSize: 12 }
                        }
                        Text {
                            text: parent.parent.issueCount + (parent.parent.issueCount === 1 ? " issue" : " issues")
                            color: Theme.badgeText
                            font { pixelSize: Theme.fontSizeCaption; family: Theme.fontFamily }
                        }
                    }
                    MouseArea {
                        anchors.fill: parent
                        cursorShape: Qt.PointingHandCursor
                        onClicked: {
                            // Re-expand the Properties panel if it's collapsed/floating --
                            // wired in Task 3/4; a no-op here if already docked.
                            if (typeof uiSettings !== "undefined" && uiSettings.panelState !== "docked") {
                                uiSettings.panelState = "docked"
                            }
                        }
                    }
                }

                Item { Layout.fillWidth: true }

                CheckBox {
                    id: showHydrogensCheck
                    text: "Show Hydrogens"
                    Binding on checked {
                        value: activeCanvas ? activeCanvas.showExplicitH : false
                        restoreMode: Binding.RestoreNone
                    }
                    onToggled: if (activeCanvas) activeCanvas.showExplicitH = checked
                }

                ToolButton {
                    // ViewAll (large cells) when compact is active, GridView
                    // (dense cells) when comfortable is — the icon shows the
                    // layout the click switches TO, matching the tooltip.
                    text: Theme.icon(Theme.compactDensity ? 0xE8A9 : 0xF0E2, Theme.compactDensity ? 0xF0573 : 0xF0E6A)
                    font { family: Theme.fontIcons; pixelSize: Theme.iconSize }
                    implicitWidth: Theme.controlHeight
                    implicitHeight: Theme.controlHeight
                    Accessible.name: Theme.compactDensity ? "Switch to comfortable density" : "Switch to compact density"
                    onClicked: {
                        Theme.compactDensity = !Theme.compactDensity
                        uiSettings.compactDensity = Theme.compactDensity
                    }
                    ToolTip.text: Theme.compactDensity ? "Switch to comfortable density" : "Switch to compact density"
                    ToolTip.visible: hovered
                    ToolTip.delay: 500
                }

                Text {
                    text: Math.round(window.zoomLevel * 100) + "%"
                    color: Theme.textSecondary
                    font { pixelSize: Theme.fontSizeBody; bold: true; family: Theme.fontMono }
                    MouseArea {
                        anchors.fill: parent
                        cursorShape: Qt.PointingHandCursor
                        onClicked: window.zoomLevel = 1.0
                    }
                }

                ToolButton {
                    // Segoe Fluent Icons ZoomOut (U+E71F). The SVG version drew
                    // nothing under the Fluent style even though it reserved its
                    // space, so the glyph font is used here as it is for the
                    // density toggle beside it.
                    text: Theme.icon(0xE71F, 0xF06EC)
                    font { family: Theme.fontIcons; pixelSize: Theme.iconSize }
                    implicitWidth: Theme.controlHeight
                    implicitHeight: Theme.controlHeight
                    Accessible.name: "Zoom out"
                    onClicked: window.zoomLevel = Math.max(0.1, window.zoomLevel - 0.1)
                }

                Slider {
                    id: zoomSlider
                    from: 0.1
                    to: 3.0
                    Layout.preferredWidth: 120
                    Layout.preferredHeight: Theme.controlHeight
                    onMoved: window.zoomLevel = value
                    Binding on value {
                        value: window.zoomLevel
                        restoreMode: Binding.RestoreBinding
                    }
                }

                ToolButton {
                    // Segoe Fluent Icons ZoomIn (U+E8A3)
                    text: Theme.icon(0xE8A3, 0xF06ED)
                    font { family: Theme.fontIcons; pixelSize: Theme.iconSize }
                    implicitWidth: Theme.controlHeight
                    implicitHeight: Theme.controlHeight
                    Accessible.name: "Zoom in"
                    onClicked: window.zoomLevel = Math.min(3.0, window.zoomLevel + 0.1)
                }
            }
        }
    }

    Window {
        id: floatingPropertyWindow
        title: "Properties"
        width: 280
        height: 420
        visible: uiSettings.panelState === "floating"
        flags: Qt.Window

        Component.onCompleted: {
            if (uiSettings.floatingPanelX < 0 || uiSettings.floatingPanelY < 0) return
            let fits = false
            for (const screen of Qt.application.screens) {
                if (uiSettings.floatingPanelX >= screen.virtualX &&
                    uiSettings.floatingPanelX < screen.virtualX + screen.width &&
                    uiSettings.floatingPanelY >= screen.virtualY &&
                    uiSettings.floatingPanelY < screen.virtualY + screen.height) {
                    fits = true
                    break
                }
            }
            if (fits) {
                x = uiSettings.floatingPanelX
                y = uiSettings.floatingPanelY
            } else {
                x = window.x + 40
                y = window.y + 40
            }
        }

        onXChanged: if (visible) { uiSettings.floatingPanelX = x }
        onYChanged: if (visible) { uiSettings.floatingPanelY = y }

        onClosing: function(closeEvent) {
            closeEvent.accepted = false
            uiSettings.panelState = "docked"
        }

        PropertyPanel {
            id: floatingPropPanel
            anchors.fill: parent
            canvas: activeCanvas
            win: window
            isFloating: true
        }
    }

    property url pendingSdfBatchUrl: ""
    property bool msPanelVisible: false
    property real msPanelHeight: 270
    property string _pendingBatchAction: "scaffold"
    property var _pendingBatchLabels: []
    property var _pendingBatchGridMolfiles: []
    // used by dialogs/FileDialogs.qml: SDF data fields for Export Batch to File
    property string _pendingBatchPropsJson: ""
    // What the running batch tool leaves out ("" for nothing), shown with its result.
    property string _pendingBatchNote: ""
    property string _pendingRenderNote: ""
    function batchNoteSuffix() { return _pendingBatchNote ? " " + _pendingBatchNote : "" }
    property string pendingSimilarityRefMolfile: ""
    property var _rgroupPerMoleculeResults: []
    property var _rgroupResultsDocId: -1

    FileIO {
        id: fileIO
    }

    SdfRecordPicker {
        id: sdfRecordPicker
        onRecordChosen: function(index) {
            window.loadBatchRecord(index)
        }
        onFindScaffoldRequested: {
            if (!activeSketch || !window.beginJob()) return
            _pendingBatchAction = "scaffold"
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles")
            sdfRecordPicker.close()
        }
        onDecomposeRequested: {
            if (!activeSketch || !window.beginJob()) return
            _pendingBatchAction = "decompose"
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles")
            sdfRecordPicker.close()
        }
        onDecomposePerMoleculeRequested: {
            if (!activeSketch || !window.beginJob()) return
            _pendingBatchAction = "decompose_permolecule"
            // The tab that starts the job; results load only into this tab.
            window._rgroupResultsDocId = DocumentManager.activeDocId
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles")
            sdfRecordPicker.close()
        }
        onRankBySimilarityRequested: {
            if (!activeSketch || !window.beginJob()) return
            _pendingBatchAction = "similarity"
            window.pendingSimilarityRefMolfile = activeCanvas ? activeCanvas.getMolfile() : ""
            // A ranking of only some of the records would be misleading, so it takes them all.
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles", ["molecules"])
            sdfRecordPicker.close()
        }
        onAlignToScaffoldRequested: {
            if (!activeSketch || !window.beginJob()) return
            _pendingBatchAction = "align"
            // Realign needs one aligned structure per record, so send them all (not the first 500).
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles", ["all"])
        }
        onExportGridRequested: {
            _pendingBatchAction = "export_grid"
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles")
            sdfRecordPicker.close()
        }
        onExportBatchFileRequested: {
            _pendingBatchAction = "export_file"
            // A file export writes every record, not only the first 500 shown in the picker.
            if (activeSketch) activeSketch.sendCommand("getSdfBatchMolfiles", ["all"])
            sdfRecordPicker.close()
        }
    }

    SubstructureSearchPopup {
        id: smartsSearchPopup
        onSearchRequested: function(smarts) {
            if (!activeSketch) return
            window.pendingSmartsQuery = smarts
            activeSketch.requestSerialize("smarts_search")
        }
        onClearRequested: {
            if (activeSketch) activeSketch.sendCommand("selectSubstructureMatches", ["{\"matches\":[]}"])
        }
    }
    property string pendingSmartsQuery: ""
    property string pendingSimilarityRef: ""
    property double pendingIonizePh: 7.4

    function printToPdf() {
        if (!activeCanvas) return
        fileDialogsGroup.pdfSaveDialog.open()
    }

    // Ordinary (single-structure) PDF/SVG/PNG export via the shared
    // ExportManager/RenderScene pipeline. `projectJson` is the full document
    // snapshot from the requestProjectSerialization("render_*") round-trip
    // (same schema ProjectFile saves to disk) -- this carries the document's
    // chemistry, drawing style, page settings AND extension data (text,
    // images, reaction arrows/pluses, multitail arrows, brackets) through to
    // the renderer, unlike a bare molfile which can only represent chemistry.
    function syncUiFromDocumentPageSettings(ps) {
        if (!ps) return
        const w = ps.widthMm || 210
        const h = ps.heightMm || 297
        if (pageMm.w !== w || pageMm.h !== h) pageMm = { w: w, h: h }
        const cm = (mm) => (mm !== undefined ? mm : 20) / 10.0
        const m = { left: cm(ps.marginLeftMm), right: cm(ps.marginRightMm),
                    top: cm(ps.marginTopMm), bottom: cm(ps.marginBottomMm) }
        if (pageMargins.left !== m.left || pageMargins.right !== m.right ||
            pageMargins.top !== m.top || pageMargins.bottom !== m.bottom) pageMargins = m
    }

    function pageSettingsFromUi() {
        return {
            widthMm: pageMm.w,
            heightMm: pageMm.h,
            marginLeftMm: pageMargins.left * 10,
            marginRightMm: pageMargins.right * 10,
            marginTopMm: pageMargins.top * 10,
            marginBottomMm: pageMargins.bottom * 10
        }
    }
    // An empty tab that was never saved takes the size last chosen, without an undo step.
    function initPageSettings() {
        if (!activeSketch) return
        pageMm = PageSizes.sizeMm(uiSettings.pageSize)
        activeSketch.syncPageSettingsDirect(pageSettingsFromUi())
    }
    // A change by the user (ruler margins, page-size box): one undo step, and the tab is modified.
    property bool _marginDragActive: false
    property var _marginDragBase: null
    function captureMarginDragBase() {
        _marginDragBase = activeSketch ? activeSketch.getPageSettings() : null
    }
    function pageSettingsChangedFromDragBase(ps) {
        if (!ps || !_marginDragBase) return false
        return ps.widthMm !== _marginDragBase.widthMm ||
               ps.heightMm !== _marginDragBase.heightMm ||
               ps.marginLeftMm !== _marginDragBase.marginLeftMm ||
               ps.marginRightMm !== _marginDragBase.marginRightMm ||
               ps.marginTopMm !== _marginDragBase.marginTopMm ||
               ps.marginBottomMm !== _marginDragBase.marginBottomMm
    }
    function endMarginDrag(commit) {
        _marginDragActive = false
        _marginDragBase = null
        if (commit) commitPageSettings()
        if (activeSketch) syncUiFromDocumentPageSettings(activeSketch.getPageSettings())
    }
    function commitPageSettings() {
        if (activeSketch) activeSketch.setPageSettings(pageSettingsFromUi())
    }
    // used by PropertyPanel.qml
    function choosePageSize(name) {
        uiSettings.pageSize = name
        pageMm = PageSizes.sizeMm(name)
        commitPageSettings()
    }

    function exportCurrentDocument(projectJson, format) {
        if (!activeSketch) return
        if (!projectJson) {
            messageDialogsGroup.workerErrorDialog.errorText =
                "Export failed: could not serialize the current document."
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
            return
        }
        ExportManager.exportProjectToFile(projectJson, window.pendingRenderUrl, format, {
            showExplicitH: activeCanvas ? activeCanvas.showExplicitH : false
        })
    }

    function reportCopyImage() {
        messageDialogsGroup.workerErrorDialog.errorText = "Copy as Image: nothing was copied. "
            + (canvasHasAnyContent(activeSketch) ? "The picture could not be drawn." : "The canvas is empty.")
        messageDialogsGroup.workerErrorDialog.severe = false
        messageDialogsGroup.workerErrorDialog.open()
    }

    Connections {
        target: ExportManager
        function onExportFinished(success, error) {
            // A successful export can still carry a note (e.g. some structures were skipped).
            if (!success || error) {
                messageDialogsGroup.workerErrorDialog.errorText =
                    success ? error : "Export failed: " + error
                messageDialogsGroup.workerErrorDialog.severe = false
                messageDialogsGroup.workerErrorDialog.open()
            }
        }
    }

    property url _pendingBioImportUrl: ""

    function inferFastaSeqType(text) {
        const lines = String(text || "").split(/\r?\n/)
        let letters = ""
        for (let i = 0; i < lines.length; ++i) {
            const trimmed = lines[i].trim()
            if (trimmed.startsWith(">") || trimmed.startsWith(";")) continue
            letters += trimmed.toUpperCase().replace(/[^A-Z]/g, "")
        }
        if (letters.length === 0) return "PEPTIDE"
        if (/^[ACGU]+$/.test(letters) && letters.indexOf("U") !== -1) return "RNA"
        if (/^[ACGTN]+$/.test(letters)) return "DNA"
        return "PEPTIDE"
    }

    // An empty result means the conversion failed; say so, or the user pastes stale text.
    function copyOrReport(what, text, why) {
        if (text) { indigoSvc.copyToClipboard(text); return }
        messageDialogsGroup.workerErrorDialog.errorText = "Copy " + what + ": nothing was copied. " +
            (why || "The structure could not be converted (an empty canvas, a reaction, or R-group or query features).")
        messageDialogsGroup.workerErrorDialog.severe = false
        messageDialogsGroup.workerErrorDialog.open()
    }

    // Opening a file must not replace unsaved work: when the active tab is dirty, or holds
    // content that was never saved, add a tab and return its id (-1 when the tab is reused).
    property int _tabBeforeOpen: -1
    function freshTabIfUnsaved() {
        const curId = DocumentManager.activeDocId
        if (dirtyDocs[curId] || (!docFilePaths[curId] && canvasHasAnyContent(activeSketch))) {
            _tabBeforeOpen = curId
            return DocumentManager.addDocument()
        }
        return -1
    }
    // The open failed: remove the tab added for it and return to the tab the user was in.
    function dropFreshTab(addedId) {
        if (addedId < 0) return
        DocumentManager.closeDocument(addedId)
        delete docFilePaths[addedId]
        delete docTitles[addedId]
        if (_tabBeforeOpen >= 0 && DocumentManager.documentFor(_tabBeforeOpen))
            DocumentManager.activeDocId = _tabBeforeOpen
    }

    // Loads one record of the batch held by the active tab. Unsaved work stays in its own tab,
    // which keeps the batch too; a record loaded here and not edited since is simply replaced.
    property var _batchRecordTab: null
    function loadBatchRecord(index) {
        const source = activeSketch
        if (!source) return
        const last = _batchRecordTab
        const replaceable = last && last.docId === DocumentManager.activeDocId && last.rev === source.editRevision()
        const addedId = replaceable ? -1 : freshTabIfUnsaved()
        if (addedId >= 0) activeSketch.copySdfBatchFrom(source)
        activeSketch.sendCommand("loadSdfBatchRecord", [index])
        if (addedId >= 0 && !canvasHasAnyContent(activeSketch)) {
            dropFreshTab(addedId)
            messageDialogsGroup.workerErrorDialog.errorText = "Record " + (index + 1) + " holds no structure. Your drawing was not changed."
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
            return
        }
        _batchRecordTab = { docId: DocumentManager.activeDocId, rev: activeSketch.editRevision() }
    }

    // A second spectrum job cancels the first, so an import must not start during an export.
    function importSpectrum(fileUrl) {
        if (!activeSketch || !activeSketch.ms) return false
        if (activeSketch.ms.busy) {
            messageDialogsGroup.workerErrorDialog.errorText =
                "Another spectrum file is still being read or written. Try again when it finishes."
            messageDialogsGroup.workerErrorDialog.severe = false
            messageDialogsGroup.workerErrorDialog.open()
            return false
        }
        activeSketch.ms.importFromUrl(fileUrl)
        return true
    }

    function showOpenReadError(fileUrl) {
        const there = fileIO.exists(fileUrl)
        if (!there) removeRecentFile(fileUrl)
        messageDialogsGroup.workerErrorDialog.errorText =
            "Open failed: could not read " + fileUrl + (there
                ? ". The file exists but is empty, larger than the 50 MB limit, or not readable."
                : ". The file may be missing, empty, or inaccessible.")
        messageDialogsGroup.workerErrorDialog.severe = false
        messageDialogsGroup.workerErrorDialog.open()
    }

    function loadFromFile(fileUrl, silentReadError) {
        const fileStrEarly = fileUrl.toString().toLowerCase()
        if (fileStrEarly.endsWith(".mzml") || fileStrEarly.endsWith(".mgf") ||
            fileStrEarly.endsWith(".dta") || fileStrEarly.endsWith(".msp")) {
            window.msPanelVisible = true
            return importSpectrum(fileUrl)
        }
        if (refuseIfBusy()) return false
        if (fileStrEarly.endsWith(".rdf")) {
            pendingSdfBatchUrl = fileUrl
            window.isProcessing = true
            window.tagAsync("batch")
            indigoSvc.parseRdfBatch(fileUrl)
            return true
        } else if (fileStrEarly.endsWith(".smi") || fileStrEarly.endsWith(".smiles")) {
            pendingSdfBatchUrl = fileUrl
            window.isProcessing = true
            window.tagAsync("batch")
            indigoSvc.parseIndigoBatchFile(fileUrl, "smiles")
            return true
        } else if (fileStrEarly.endsWith(".cml")) {
            pendingSdfBatchUrl = fileUrl
            window.isProcessing = true
            window.tagAsync("batch")
            indigoSvc.parseIndigoBatchFile(fileUrl, "cml")
            return true
        } else if (fileStrEarly.endsWith(".cdx")) {
            pendingSdfBatchUrl = fileUrl
            window.isProcessing = true
            window.tagAsync("batch")
            indigoSvc.parseIndigoBatchFile(fileUrl, "cdx")
            return true
        } else if (fileStrEarly.endsWith(".rxn")) {
            const data = fileIO.read(fileUrl)
            if (data === "") {
                if (!silentReadError) showOpenReadError(fileUrl)
                return false
            }
            if (!activeSketch) return false
            const rxnTabId = window.freshTabIfUnsaved()
            const ok = activeSketch ? activeSketch.replaceWithReaction(data) : false
            if (!ok) window.dropFreshTab(rxnTabId)
            if (ok) {
                if (activeCanvas) activeCanvas.fitToMolecule()
                window.centerViewOnPage()
                setImportedDocTitle(DocumentManager.activeDocId, fileUrl)
                // Just read from disk: not unsaved work.
                if (activeCanvas) activeCanvas.setClean()
            } else {
                messageDialogsGroup.workerErrorDialog.errorText =
                    "Open Reaction: the file does not contain a valid reaction. The canvas was left unchanged."
                messageDialogsGroup.workerErrorDialog.severe = false
                messageDialogsGroup.workerErrorDialog.open()
            }
            return ok
        }
        const data = fileIO.read(fileUrl)
        if (data === "") {
            if (!silentReadError) showOpenReadError(fileUrl)
            return false
        }
        const fileStr = fileUrl.toString().toLowerCase()
        if (fileStr.endsWith(".fasta") || fileStr.endsWith(".fa")) {
            window.isProcessing = true
            window.tagAsync("biopolymer")
            window._pendingBioImportUrl = fileUrl
            indigoSvc.loadBioFasta(data, window.inferFastaSeqType(data))
            return true
        } else if (fileStr.endsWith(".helm")) {
            window.isProcessing = true
            window.tagAsync("biopolymer")
            window._pendingBioImportUrl = fileUrl
            indigoSvc.loadBioHelm(data)
            return true
        } else if (fileStr.endsWith(".idt")) {
            window.isProcessing = true
            window.tagAsync("biopolymer")
            window._pendingBioImportUrl = fileUrl
            indigoSvc.loadBioIdt(data)
            return true
        } else {
            let fmt = "mol"
            if (fileStr.endsWith(".sdf")) fmt = "sdf"
            else if (fileStr.endsWith(".ket")) fmt = "ket"
            else if (fileStr.endsWith(".qtsketch")) fmt = "qtsketch"

            if (fmt === "sdf" && activeSketch) {
                pendingSdfBatchUrl = fileUrl
                window.isProcessing = true
                window.tagAsync("batch")
                indigoSvc.parseSdfBatch(data)
                return true
            } else if (fmt === "qtsketch" && activeSketch) {
                // loadProject takes a QUrl directly now -- toString() kept the
                // "file://" scheme prefix, which QFile cannot open as a path.
                // Only treat the document as opened -- i.e. only update the save
                // destination -- if the load actually succeeded; on failure the
                // previously open document (and its own file path) must stay put.
                // A project load clears the undo history, so unsaved work in this tab
                // could not be recovered: open the project in a new tab instead.
                const addedId = window.freshTabIfUnsaved()
                const loaded = activeSketch ? activeSketch.loadProject(fileUrl) : false
                if (loaded) {
                    window.syncUiFromDocumentPageSettings(activeSketch.getPageSettings())
                    if (activeCanvas) activeCanvas.fitToMolecule()
                    window.centerViewOnPage()
                    setDocFile(DocumentManager.activeDocId, fileUrl)
                } else {
                    window.dropFreshTab(addedId)
                    messageDialogsGroup.workerErrorDialog.errorText =
                        "Open failed: could not load the project file " + fileUrl + ". The previously open document is unchanged."
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                }
                return loaded
            } else if (activeCanvas) {
                const molTabId = window.freshTabIfUnsaved()
                if (!activeCanvas || !activeCanvas.loadStructure(fmt, data)) {
                    window.dropFreshTab(molTabId)
                    messageDialogsGroup.workerErrorDialog.errorText =
                        "Open failed: could not read a structure from " + fileUrl + "."
                    messageDialogsGroup.workerErrorDialog.severe = false
                    messageDialogsGroup.workerErrorDialog.open()
                    return false
                }
                window.centerViewOnPage()
                setDocFile(DocumentManager.activeDocId, fileUrl)
                // Just read from disk: not unsaved work (undo still restores the old content).
                activeCanvas.setClean()
                return true
            }
        }
        return false
    }

    DropArea {
        anchors.fill: parent
        enabled: true
        onDropped: (drop) => {
            if (drop.hasUrls && drop.urls.length > 0) {
                loadFromFile(drop.urls[0])
                drop.accept()
            }
        }
    }

    PeriodicTablePopup {
        id: periodicTablePopup
        onElementSelected: (label) => {
            if (activeCanvas) activeCanvas.currentTool = "ATOM_" + label
        }
    }

    Shortcut {
        sequence: "Ctrl+I"
        onActivated: taskDialogsGroup.smilesDialog.open()
    }

    Shortcut {
        sequence: "Ctrl+B"
        onActivated: biopolymerDialog.open()
    }

    Shortcut {
        sequence: "Ctrl+M"
        onActivated: window.msPanelVisible = !window.msPanelVisible
    }

    Shortcut {
        sequence: "Ctrl+N"
        onActivated: DocumentManager.addDocument()
    }

    Shortcut {
        sequence: "Ctrl+S"
        onActivated: window.saveActive(false)
    }

    Shortcut {
        sequence: "Ctrl+Shift+S"
        onActivated: window.saveActive(true)  // Save As: always prompt
    }

    Shortcut {
        sequence: "Ctrl+O"
        onActivated: fileDialogsGroup.openDialog.open()
    }

    Shortcut {
        sequence: "Ctrl+Shift+Z"
        onActivated: if (activeCanvas) activeCanvas.redo()
    }

    Shortcut {
        sequence: "Ctrl+W"
        onActivated: {
            if (DocumentManager.docIds.length > 1) {
                if (window.dirtyDocs[DocumentManager.activeDocId]) {
                    window._pendingCloseDocId = DocumentManager.activeDocId
                    messageDialogsGroup.unsavedChangesDialog.open()
                } else {
                    DocumentManager.closeDocument(DocumentManager.activeDocId)
                }
            }
        }
    }

    RGroupPanel {
        id: rgroupPanel
        sketch: window.activeSketch
        canvas: window.activeCanvas
    }

    BiopolymerSequenceView {
        id: biopolymerSeqView
        sketch: window.activeSketch
    }

    BiopolymerDialog {
        id: biopolymerDialog

        onPreviewSequenceViewRequested: function(seqType, text) {
            if (activeSketch) activeSketch.sendCommand("bioBuildSequenceView", [text, seqType])
        }

        onLoadRequested: function(format, seqType, text) {
            if (window.isProcessing) {
                biopolymerDialog.showLoadError("another structure job is still running. Try again when it finishes.")
                return
            }
            window._pendingBioImportUrl = ""
            window.isProcessing = true
            window.tagAsync("biopolymer")
            if      (format === "Sequence") indigoSvc.loadBioSequence(text, seqType)
            else if (format === "FASTA")    indigoSvc.loadBioFasta(text, seqType)
            else if (format === "HELM")     indigoSvc.loadBioHelm(text)
            else if (format === "IDT")      indigoSvc.loadBioIdt(text)
            else if (format === "AxoLabs")  indigoSvc.loadBioAxoLabs(text)
            else {
                window.isProcessing = false
                biopolymerDialog.showLoadError("Unsupported format: " + format)
            }
        }

        onExportRequested: function(format) {
            if (!activeSketch) return
            if      (format === "Sequence") activeSketch.requestSerialize("bio_seq")
            else if (format === "FASTA")    activeSketch.requestSerialize("bio_fasta")
            else if (format === "HELM")     activeSketch.requestSerialize("bio_helm")
            else if (format === "IDT")      activeSketch.requestSerialize("bio_idt")
            else if (format === "AxoLabs")  activeSketch.requestSerialize("bio_axolabs")
            else if (format === "PDF")      { biopolymerDialog.close(); fileDialogsGroup.pdfSaveDialog.open() }
            else if (format === "SVG")      { biopolymerDialog.close(); fileDialogsGroup.svgSaveDialog.open() }
        }
    }

    AtomPropertiesDialog {
        id: atomPropsDialog
        property int targetDocId: -1
        onPropertiesChanged: function(atomId, isotope, radical, valence) {
            let targetCanvas = null
            if (targetDocId >= 0) {
                for (let i = 0; i < canvasRepeater.count; ++i) {
                    const c = canvasRepeater.itemAt(i)
                    if (c && c.modelData === targetDocId) { targetCanvas = c; break }
                }
            } else {
                targetCanvas = activeCanvas
            }
            if (targetCanvas) {
                const flags = atomPropsDialog.lastChangeFlags || { isotope: true, radical: true, valence: true }
                targetCanvas.applyPropertyChange("atomProps", atomId, {
                    isotope: isotope,
                    radical: radical,
                    valence: valence,
                    changeIsotope: !!flags.isotope,
                    changeRadical: !!flags.radical,
                    changeValence: !!flags.valence
                })
            }
        }
    }

    FileDialogs {
        id: fileDialogsGroup
        win: window
    }
    TaskDialogs {
        id: taskDialogsGroup
        win: window
    }

    MessageDialogs {
        id: messageDialogsGroup
        win: window
    }

    SettingsDialogs {
        id: settingsDialogsGroup
        win: window
    }

    // TaskDialog rather than a raw Dialog: TaskDialog already supplies
    // modal:true + anchors.centerIn:parent (components/TaskDialog.qml), which
    // this dialog was re-deriving by hand via explicit x/y bindings on
    // window.width/height -- every other dialog in the app goes through the
    // shared base, and this was the one exception.
    TaskDialog {
        id: userTemplateDialog
        title: "Save Template"
        standardButtons: Dialog.Ok | Dialog.Cancel
        width: Theme.dialogWidthSmall

        ColumnLayout {
            width: parent.width
            Label { text: "Template Name:" }
            TextField {
                id: templateNameInput
                Layout.fillWidth: true
                focus: true
                onAccepted: userTemplateDialog.accept()
            }
        }
        
        onAccepted: {
            if (window.activeSketch) {
                window._pendingTemplateName = templateNameInput.text
                window.activeSketch.requestSelectionStructure("autosave_template")
            }
        }
        onOpened: templateNameInput.text = ""
    }

    function saveSelectionAsTemplate() {
        if (!activeSketch) return
        userTemplateDialog.open()
    }

    property string _pendingTemplateName: ""

    function _finishTemplateSave(data) {
        if (!data || data === "") return
        var name = _pendingTemplateName
        if (!name) name = "Unnamed"
        window._userTemplates.push({ name: name, data: data })
        window.saveUserTemplates()
        // force property update
        var tmp = window._userTemplates
        window._userTemplates = []
        window._userTemplates = tmp
    }

    Popup {
        id: imageConfirmBanner
        x: (window.width - width) / 2
        y: window.height - height - 30
        width: Math.min(window.width - 40,
                        bannerLabelMetrics.advanceWidth + keepBannerBtn.implicitWidth + undoBannerBtn.implicitWidth + 110)
        height: 52
        padding: 0
        modal: false
        focus: false
        closePolicy: Popup.NoAutoClose

        property int targetDocId: -1
        property int expectedRev: -1
        property url pendingFileUrl
        property real chemX: 0
        property real chemY: 0

        TextMetrics {
            id: bannerLabelMetrics
            font: bannerText.font
            text: bannerText.text
        }

        background: Rectangle {
            color: Theme.surface
            radius: 4
            border.color: Theme.outline
            border.width: 1
        }

        function showBanner(warnings) {
            bannerText.text = "Recognized structure inserted (" + warnings + " warning" + (warnings === 1 ? "" : "s") + ")."
            bannerTimer.restart()
            open()
        }

        RowLayout {
            id: bannerRow
            anchors.fill: parent
            anchors.leftMargin: 14
            anchors.rightMargin: 12
            anchors.topMargin: 8
            anchors.bottomMargin: 8
            spacing: 10
            Text {
                id: bannerText
                color: Theme.textPrimary
                font.pixelSize: Theme.fontSizeBody
                elide: Text.ElideRight
                verticalAlignment: Text.AlignVCenter
                Layout.fillWidth: true
            }
            Button {
                id: keepBannerBtn
                text: "Keep"
                onClicked: { imageConfirmBanner.close(); bannerTimer.stop() }
            }
            Button {
                id: undoBannerBtn
                text: "Undo && use image instead"
                onClicked: {
                    imageConfirmBanner.close()
                    bannerTimer.stop()
                    let targetCanvas = null
                    for (let i = 0; i < canvasRepeater.count; i++) {
                        const c = canvasRepeater.itemAt(i)
                        if (c && c.modelData === imageConfirmBanner.targetDocId) { targetCanvas = c; break }
                    }
                    if (!targetCanvas || !targetCanvas.sketch) return
                    if (imageConfirmBanner.expectedRev >= 0 && targetCanvas.sketch.editRevision() !== imageConfirmBanner.expectedRev) return
                    targetCanvas.undo()
                    const dataUri = fileIO.readImageAsDataUri(imageConfirmBanner.pendingFileUrl)
                    if (dataUri !== "") {
                        targetCanvas.sketch.addImage(dataUri, imageConfirmBanner.chemX - 1.5, imageConfirmBanner.chemY - 1.5, 3.0, 3.0)
                    }
                }
            }
        }

        Timer {
            id: bannerTimer
            interval: 6000
            repeat: false
            onTriggered: imageConfirmBanner.close()
        }
    }
}
