import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import QtQuick.Dialogs
import QtCore
import "../components"
import ".."

Item {
    id: root
    anchors.fill: parent
    required property var win

    property alias settingsDialog: settingsDialog

    // Settings dialog for drawing style and page settings
    TaskDialog {
        id: settingsDialog
        title: "Drawing Settings"
        width: Theme.dialogWidthLarge
        height: Theme.dialogHeightLarge
        standardButtons: Dialog.Apply | Dialog.Cancel

        // SettingsService is a QML_SINGLETON (registered as "SettingsService",
        // no "_cpp" suffix) -- accessed directly as a singleton, never
        // instantiated. See AppController's identical usage elsewhere for
        // the established convention this project already uses.
        property int currentDocId: -1
        readonly property var targetDoc: currentDocId >= 0 ? DocumentManager.documentFor(currentDocId) : win.activeSketch

        // Initialize when opened
        onOpened: {
            currentDocId = DocumentManager.activeDocId
            const doc = DocumentManager.documentFor(currentDocId)
            if (doc) {
                const style = doc.getDrawingStyle()
                const pageSettings = doc.getPageSettings()
                SettingsService.initializeDraftFromJson(style, pageSettings)
            }
            presetList.model = SettingsService.getPresets()
        }

        // Apply settings - call target doc via V8Process
        // Uses onApplied (not onAccepted): standardButtons has Dialog.Apply | Dialog.Cancel,
        // and Qt Quick Dialog emits applied() for Apply-role buttons and keeps dialog open.
        onApplied: {
            // Only commit whichever TextField currently holds focus (all blurred
            // fields already committed via onEditingFinished, so Preset loads /
            // Reset-to-Defaults are never overwritten by stale un-bound text).
            if (tfBondLength.activeFocus && tfBondLength.acceptableInput) SettingsService.draftBondLength = parseFloat(tfBondLength.text)
            if (tfLineWidth.activeFocus && tfLineWidth.acceptableInput) SettingsService.draftLineWidth = parseFloat(tfLineWidth.text)
            if (tfPageWidth.activeFocus && tfPageWidth.acceptableInput) SettingsService.draftPageWidth = parseFloat(tfPageWidth.text)
            if (tfPageHeight.activeFocus && tfPageHeight.acceptableInput) SettingsService.draftPageHeight = parseFloat(tfPageHeight.text)
            if (tfMarginLeft.activeFocus && tfMarginLeft.acceptableInput) SettingsService.draftMarginLeft = parseFloat(tfMarginLeft.text)
            if (tfMarginRight.activeFocus && tfMarginRight.acceptableInput) SettingsService.draftMarginRight = parseFloat(tfMarginRight.text)
            if (tfMarginTop.activeFocus && tfMarginTop.acceptableInput) SettingsService.draftMarginTop = parseFloat(tfMarginTop.text)
            if (tfMarginBottom.activeFocus && tfMarginBottom.acceptableInput) SettingsService.draftMarginBottom = parseFloat(tfMarginBottom.text)

            const doc = DocumentManager.documentFor(currentDocId)
            if (doc) {
                const draftStyle = SettingsService.getDraftDrawingStyleJson()
                const draftPageSettings = SettingsService.getDraftPageSettingsJson()
                doc.applyDrawingStyleWithRescale(draftStyle)
                doc.setPageSettings(draftPageSettings)
                // Initialize draft with the new (now applied) values
                const style = doc.getDrawingStyle()
                const pageSettings = doc.getPageSettings()
                SettingsService.initializeDraftFromJson(style, pageSettings)
                if (win && typeof win.syncUiFromDocumentPageSettings === "function") {
                    win.syncUiFromDocumentPageSettings(pageSettings)
                }
            }
        }

        // Cancel - restore original
        onRejected: {
            SettingsService.cancel()
        }

        ColumnLayout {
            anchors.fill: parent
            anchors.margins: Theme.dialogPadding
            spacing: Theme.dialogSpacing

            // Tabs for different setting categories
            TabBar {
                id: settingsTabs
                Layout.fillWidth: true

                TabButton { text: "Drawing Style" }
                TabButton { text: "Page Settings" }
                TabButton { text: "Presets" }
            }

            // Stack layout for tab content
            StackLayout {
                Layout.fillWidth: true
                Layout.fillHeight: true
                currentIndex: settingsTabs.currentIndex

                // Tab 0: Drawing Style
                ColumnLayout {
                    spacing: Theme.dialogSpacing

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Bond Settings"

                        ColumnLayout {
                            spacing: Theme.dialogSpacing

                            RowLayout {
                                Label { text: "Bond Length:" }
                                TextField {
                                    id: tfBondLength
                                    Layout.fillWidth: true
                                    validator: DoubleValidator { bottom: 0.1; top: 10; decimals: 2 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftBondLength = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftBondLength.toFixed(2)
                                        when: !tfBondLength.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "model units" }
                            }

                            RowLayout {
                                Label { text: "Line Width:" }
                                TextField {
                                    id: tfLineWidth
                                    Layout.fillWidth: true
                                    validator: DoubleValidator { bottom: 0.1; top: 5; decimals: 2 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftLineWidth = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftLineWidth.toFixed(2)
                                        when: !tfLineWidth.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "pt" }
                            }
                        }
                    }

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Text Settings"

                        ColumnLayout {
                            spacing: Theme.dialogSpacing

                            RowLayout {
                                Label { text: "Font Family:" }
                                ComboBox {
                                    id: cbFontFamily
                                    Layout.fillWidth: true
                                    model: SettingsService.getAvailableFonts()
                                    onActivated: SettingsService.draftFontFamily = currentText
                                    Binding on currentIndex {
                                        value: Math.max(0, cbFontFamily.find(SettingsService.draftFontFamily))
                                        restoreMode: Binding.RestoreBindingOrValue
                                    }
                                }
                            }

                            RowLayout {
                                Label { text: "Font Size:" }
                                SpinBox {
                                    id: sbFontSize
                                    Layout.fillWidth: true
                                    from: 6
                                    to: 72
                                    onValueModified: SettingsService.draftFontSize = value
                                    Binding on value {
                                        value: SettingsService.draftFontSize
                                        restoreMode: Binding.RestoreBindingOrValue
                                    }
                                }
                                Label { text: "pt" }
                            }
                        }
                    }

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Color Settings"

                        ColumnLayout {
                            spacing: Theme.dialogSpacing

                            RowLayout {
                                CheckBox {
                                    text: "Monochrome Output"
                                    onClicked: SettingsService.draftMonochrome = checked
                                    Binding on checked {
                                        value: SettingsService.draftMonochrome
                                        restoreMode: Binding.RestoreBindingOrValue
                                    }
                                }
                            }
                        }
                    }

                    // Preview section
                    GroupBox {
                        Layout.fillWidth: true
                        title: "Live Preview"
                        Layout.fillHeight: true

                        // Preview area
                        PreviewCanvas {
                            Layout.fillWidth: true
                            Layout.fillHeight: true
                            primitives: settingsDialog.targetDoc ? settingsDialog.targetDoc.primitives : null
                            currentBondLength: settingsDialog.targetDoc ? settingsDialog.targetDoc.bondLength : 1.5
                            draftBondLength: SettingsService.draftBondLength
                            draftLineWidth: SettingsService.draftLineWidth
                            draftFontFamily: SettingsService.draftFontFamily
                            draftFontSize: SettingsService.draftFontSize
                            draftMonochrome: SettingsService.draftMonochrome
                            previewScale: 2.0
                        }
                    }
                }

                // Tab 1: Page Settings
                ColumnLayout {
                    spacing: Theme.dialogSpacing

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Page Size"

                        ColumnLayout {
                            spacing: Theme.dialogSpacing

                            RowLayout {
                                Label { text: "Width:" }
                                TextField {
                                    id: tfPageWidth
                                    Layout.fillWidth: true
                                    validator: DoubleValidator { bottom: 10; top: 1000; decimals: 1 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftPageWidth = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftPageWidth.toFixed(1)
                                        when: !tfPageWidth.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "mm" }
                            }

                            RowLayout {
                                Label { text: "Height:" }
                                TextField {
                                    id: tfPageHeight
                                    Layout.fillWidth: true
                                    validator: DoubleValidator { bottom: 10; top: 1000; decimals: 1 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftPageHeight = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftPageHeight.toFixed(1)
                                        when: !tfPageHeight.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "mm" }
                            }
                        }
                    }

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Margins"

                        ColumnLayout {
                            spacing: Theme.dialogSpacing

                            RowLayout {
                                Label { text: "Left:" }
                                TextField {
                                    id: tfMarginLeft
                                    Layout.preferredWidth: 100
                                    validator: DoubleValidator { bottom: 0; top: 100; decimals: 1 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftMarginLeft = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftMarginLeft.toFixed(1)
                                        when: !tfMarginLeft.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "mm" }

                                Label { text: "Right:" }
                                TextField {
                                    id: tfMarginRight
                                    Layout.preferredWidth: 100
                                    validator: DoubleValidator { bottom: 0; top: 100; decimals: 1 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftMarginRight = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftMarginRight.toFixed(1)
                                        when: !tfMarginRight.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "mm" }
                            }

                            RowLayout {
                                Label { text: "Top:" }
                                TextField {
                                    id: tfMarginTop
                                    Layout.preferredWidth: 100
                                    validator: DoubleValidator { bottom: 0; top: 100; decimals: 1 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftMarginTop = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftMarginTop.toFixed(1)
                                        when: !tfMarginTop.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "mm" }

                                Label { text: "Bottom:" }
                                TextField {
                                    id: tfMarginBottom
                                    Layout.preferredWidth: 100
                                    validator: DoubleValidator { bottom: 0; top: 100; decimals: 1 }
                                    onEditingFinished: {
                                        if (acceptableInput) {
                                            SettingsService.draftMarginBottom = parseFloat(text)
                                        }
                                    }
                                    Binding on text {
                                        value: SettingsService.draftMarginBottom.toFixed(1)
                                        when: !tfMarginBottom.activeFocus
                                        restoreMode: Binding.RestoreNone
                                    }
                                }
                                Label { text: "mm" }
                            }
                        }
                    }
                }

                // Tab 2: Presets
                ColumnLayout {
                    spacing: Theme.dialogSpacing

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Presets"

                        ColumnLayout {
                            spacing: Theme.dialogSpacing

                            // Preset list
                            ListView {
                                id: presetList
                                Layout.fillWidth: true
                                Layout.preferredHeight: 200
                                clip: true
                                model: SettingsService.getPresets()
                                delegate: ItemDelegate {
                                    required property int index
                                    required property var modelData
                                    width: presetList.width
                                    contentItem: RowLayout {
                                        Label {
                                            text: modelData.name + (modelData.isBuiltIn ? " (Built-in)" : "")
                                            Layout.fillWidth: true
                                        }
                                        Button {
                                            text: "Delete"
                                            visible: !modelData.isBuiltIn
                                            onClicked: SettingsService.deletePreset(index)
                                        }
                                    }
                                    onClicked: SettingsService.loadPreset(index)
                                }
                            }

                            RowLayout {
                                TextField {
                                    id: presetNameField
                                    Layout.fillWidth: true
                                    placeholderText: "New preset name..."
                                    Keys.onReturnPressed: savePresetButton.clicked()
                                }
                                Button {
                                    id: savePresetButton
                                    text: "Save"
                                    onClicked: {
                                        const name = presetNameField.text.trim()
                                        if (name !== "") {
                                            if (SettingsService.savePreset(name)) {
                                                presetNameField.text = ""
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }

                    GroupBox {
                        Layout.fillWidth: true
                        title: "Actions"

                        RowLayout {
                            Button {
                                text: "Reset to Defaults"
                                onClicked: SettingsService.resetDraftToDefaults()
                            }
                        }
                    }
                }
            }
        }
    }

    MessageDialog {
        id: presetOverwriteDialog
        title: "Overwrite Preset"
        text: "Preset '" + pendingName + "' already exists. Overwrite?"
        buttons: MessageDialog.Yes | MessageDialog.No
        property string pendingName: ""
        onButtonClicked: function(button) {
            if (button === MessageDialog.Yes) {
                SettingsService.savePreset(pendingName, true)
                pendingName = ""
                presetNameField.text = ""
            }
        }
    }

    MessageDialog {
        id: presetErrorDialog
        title: "Preset Error"
        property string errorText: ""
        text: errorText
        buttons: MessageDialog.Ok
    }

    Connections {
        target: SettingsService
        function onPresetsChanged() {
            presetList.model = SettingsService.getPresets()
        }
        function onPresetOverwritePrompt(name) {
            presetOverwriteDialog.pendingName = name
            presetOverwriteDialog.open()
        }
        function onPresetError(message) {
            presetErrorDialog.errorText = message
            presetErrorDialog.open()
        }
    }
}
