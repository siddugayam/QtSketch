import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import Sketch.App

Rectangle {
    id: root
    color: Theme.surface

    property var sketch: null
    readonly property var ms: sketch ? sketch.ms : null
    property var attachedMs: null

    signal importRequested()
    signal exportRequested()
    signal closeRequested()

    function syncPlotAttachment() {
        if (attachedMs && attachedMs !== ms) {
            attachedMs.attachPlotItem(null)
        }
        attachedMs = ms
        if (ms) {
            ms.attachPlotItem(plotItem)
            ms.setPeakFilter(minRelCombo.currentValue, sortIntCheck.checked, mzFilterField.text)
        } else {
            plotItem.clearSpectrum()
        }
    }

    onMsChanged: syncPlotAttachment()

    Component.onCompleted: syncPlotAttachment()

    Component.onDestruction: {
        if (attachedMs) {
            attachedMs.attachPlotItem(null)
            attachedMs = null
        }
    }

    Connections {
        target: root.ms
        function onSelectedPeakIdChanged() {
            if (!root.ms || root.ms.selectedPeakId < 0) return
            const r = root.ms.peakModel.rowForPeakId(root.ms.selectedPeakId)
            if (r >= 0) {
                peakListView.positionViewAtIndex(r, ListView.Contain)
            }
        }
    }

    ColumnLayout {
        anchors.fill: parent
        spacing: 0

        // Header toolbar
        Rectangle {
            Layout.fillWidth: true
            Layout.preferredHeight: 36
            color: Theme.background

            Rectangle {
                anchors.bottom: parent.bottom
                width: parent.width
                height: 1
                color: Theme.outline
            }

            RowLayout {
                anchors.fill: parent
                anchors.leftMargin: 10
                anchors.rightMargin: 8
                spacing: 6

                Text {
                    text: "Mass Spectrometry"
                    font { family: Theme.fontDisplay; pixelSize: Theme.fontSizeBody; bold: true }
                    color: Theme.textPrimary
                }

                Rectangle {
                    visible: !!(root.ms && root.ms.hasExperiment)
                    radius: 4
                    color: Theme.accentLight
                    border.color: Theme.outline
                    implicitWidth: expBadgeText.implicitWidth + 12
                    implicitHeight: 22

                    Text {
                        id: expBadgeText
                        anchors.centerIn: parent
                        text: {
                            if (!root.ms || !root.ms.hasExperiment) return ""
                            const s = root.ms.experimentSummary
                            return (s.sourceFileName || "Experiment") + " (" + (s.sourceFormat || "MS") + ", " + (s.scanCount || 0) + " scan" + ((s.scanCount === 1) ? "" : "s") + ")"
                        }
                        font { family: Theme.fontFamily; pixelSize: Theme.fontSizeCaption }
                        color: Theme.accent
                    }
                }

                ToolButton {
                    text: "◀"
                    implicitWidth: 26
                    implicitHeight: 26
                    enabled: !!(root.ms && root.ms.hasExperiment && root.ms.activeScanIndex > 0)
                    onClicked: if (root.ms) root.ms.activeScanIndex = root.ms.activeScanIndex - 1
                    ToolTip.visible: hovered
                    ToolTip.text: "Previous scan"
                }

                ComboBox {
                    id: scanCombo
                    Layout.preferredWidth: 260
                    Layout.maximumWidth: 360
                    implicitHeight: 26
                    enabled: !!(root.ms && root.ms.hasExperiment)
                    model: root.ms ? root.ms.scanList : []
                    textRole: "displayLabel"
                    onActivated: function(idx) {
                        if (root.ms) root.ms.activeScanIndex = idx
                    }
                    Binding on currentIndex {
                        value: (root.ms && root.ms.hasExperiment) ? root.ms.activeScanIndex : -1
                        restoreMode: Binding.RestoreNone
                    }
                }

                ToolButton {
                    text: "▶"
                    implicitWidth: 26
                    implicitHeight: 26
                    enabled: !!(root.ms && root.ms.hasExperiment && root.ms.activeScanIndex + 1 < root.ms.scanList.length)
                    onClicked: if (root.ms) root.ms.activeScanIndex = root.ms.activeScanIndex + 1
                    ToolTip.visible: hovered
                    ToolTip.text: "Next scan"
                }

                Item { Layout.fillWidth: true }

                Text {
                    visible: !!(root.ms && root.ms.statusMessage !== "" && root.ms.lastError === "")
                    text: root.ms ? root.ms.statusMessage : ""
                    font { family: Theme.fontFamily; pixelSize: Theme.fontSizeCaption }
                    color: Theme.textSecondary
                    elide: Text.ElideMiddle
                    Layout.maximumWidth: 220
                }

                CheckBox {
                    id: relIntCheck
                    text: "Rel %"
                    checked: plotItem.relativeIntensity
                    onToggled: plotItem.relativeIntensity = checked
                }

                Button {
                    text: "Reset Zoom"
                    implicitHeight: 26
                    enabled: plotItem.isZoomed
                    onClicked: plotItem.resetZoom()
                }

                Button {
                    text: "Import…"
                    implicitHeight: 26
                    enabled: !(root.ms && root.ms.busy)
                    onClicked: root.importRequested()
                }

                Button {
                    text: "Export mzML…"
                    implicitHeight: 26
                    enabled: !!(root.ms && root.ms.hasExperiment && !root.ms.busy)
                    onClicked: root.exportRequested()
                }

                ToolButton {
                    text: "✕"
                    implicitWidth: 26
                    implicitHeight: 26
                    Accessible.name: "Close Mass Spectrometry panel"
                    onClicked: root.closeRequested()
                }
            }
        }

        // Error or metadata-loss warning banner
        Rectangle {
            readonly property bool hasError: !!(root.ms && root.ms.lastError !== "")
            readonly property bool hasWarnings: !!(root.ms && root.ms.warnings && root.ms.warnings.length > 0)
            visible: hasError || hasWarnings
            Layout.fillWidth: true
            Layout.preferredHeight: bannerMsg.implicitHeight + 10
            color: hasError ? "#FDE7E9" : "#FFF4CE"

            Rectangle {
                anchors.bottom: parent.bottom
                width: parent.width
                height: 1
                color: Theme.outline
            }

            Text {
                id: bannerMsg
                anchors {
                    left: parent.left
                    right: parent.right
                    verticalCenter: parent.verticalCenter
                    leftMargin: 12
                    rightMargin: 12
                }
                textFormat: Text.PlainText
                wrapMode: Text.WordWrap
                font { family: Theme.fontFamily; pixelSize: Theme.fontSizeCaption }
                color: parent.hasError ? Theme.error : Theme.caution
                text: {
                    if (!root.ms) return ""
                    if (root.ms.lastError !== "") return "Error: " + root.ms.lastError
                    return "Note: " + root.ms.warnings.join(" | ")
                }
            }
        }

        // Main content split: Spectrum plot (left) + Peak table (right)
        RowLayout {
            Layout.fillWidth: true
            Layout.fillHeight: true
            spacing: 0

            // Spectrum metadata + plot column
            ColumnLayout {
                Layout.fillWidth: true
                Layout.fillHeight: true
                spacing: 0

                Rectangle {
                    Layout.fillWidth: true
                    Layout.preferredHeight: 26
                    color: Theme.surface
                    visible: !!(root.ms && root.ms.hasExperiment)

                    RowLayout {
                        anchors.fill: parent
                        anchors.leftMargin: 10
                        anchors.rightMargin: 10
                        spacing: 10

                        Rectangle {
                            radius: 3
                            color: (root.ms && root.ms.activeScanSummary.isProfile) ? "#E6F2FF" : "#F3F3F3"
                            border.color: Theme.outline
                            implicitWidth: repLabel.implicitWidth + 10
                            implicitHeight: 18
                            Text {
                                id: repLabel
                                anchors.centerIn: parent
                                text: {
                                    if (!root.ms || !root.ms.hasExperiment) return ""
                                    const s = root.ms.activeScanSummary
                                    return "MS" + (s.msLevel || 1) + " · " + (s.representation || "Unknown") + " · " + (s.polarity || "Unknown")
                                }
                                font { family: Theme.fontMono; pixelSize: 11; bold: true }
                                color: (root.ms && root.ms.activeScanSummary.isProfile) ? Theme.accent : Theme.textPrimary
                            }
                        }

                        Text {
                            textFormat: Text.PlainText
                            elide: Text.ElideRight
                            Layout.fillWidth: true
                            font { family: Theme.fontMono; pixelSize: 11 }
                            color: Theme.textSecondary
                            text: {
                                if (!root.ms || !root.ms.hasExperiment) return ""
                                const s = root.ms.activeScanSummary
                                let parts = []
                                if (s.precursorMz > 0) {
                                    let p = "Precursor: " + Number(s.precursorMz).toFixed(4)
                                    if (s.hasPrecursorCharge && s.precursorCharge !== 0) {
                                        p += " (z=" + s.precursorCharge + ")"
                                    }
                                    parts.push(p)
                                }
                                if (s.activationMethod || s.hasCollisionEnergy) {
                                    let a = s.activationMethod ? s.activationMethod : "CE"
                                    if (s.hasCollisionEnergy) a += " " + Number(s.collisionEnergy).toFixed(1) + (s.collisionEnergyUnit || " (unit not stated)")
                                    parts.push(a)
                                }
                                if (s.hasRt) {
                                    parts.push("RT: " + Number(s.rtSeconds).toFixed(1) + " s")
                                }
                                parts.push("Peaks: " + (s.peakCount || 0))
                                if (s.basePeakMz > 0) {
                                    parts.push("Base: " + Number(s.basePeakMz).toFixed(4))
                                }
                                return parts.join("   ")
                            }
                        }

                        Text {
                            visible: plotItem.hoverActive
                            font { family: Theme.fontMono; pixelSize: 11 }
                            color: Theme.accent
                            text: "Cursor m/z " + plotItem.hoverMz.toFixed(4) + "  ("
                                  + (plotItem.relativeIntensity
                                     ? (plotItem.hoverRelIntensity.toFixed(1) + "%")
                                     : (plotItem.hoverIntensity >= 100000
                                        ? Number(plotItem.hoverIntensity).toExponential(2)
                                        : Number(plotItem.hoverIntensity).toFixed(1))) + ")"
                        }
                    }
                }

                SpectrumPlotItem {
                    id: plotItem
                    Layout.fillWidth: true
                    Layout.fillHeight: true
                }
            }

            Rectangle {
                Layout.preferredWidth: 1
                Layout.fillHeight: true
                color: Theme.outline
            }

            // Peak table column
            ColumnLayout {
                Layout.preferredWidth: 320
                Layout.minimumWidth: 260
                Layout.fillHeight: true
                spacing: 0

                // Filter bar
                Rectangle {
                    Layout.fillWidth: true
                    Layout.preferredHeight: 32
                    color: Theme.background

                    RowLayout {
                        anchors.fill: parent
                        anchors.leftMargin: 6
                        anchors.rightMargin: 6
                        spacing: 4

                        TextField {
                            id: mzFilterField
                            Layout.fillWidth: true
                            implicitHeight: 24
                            placeholderText: "Filter m/z (e.g. 100-300)"
                            font.pixelSize: 11
                            onTextEdited: {
                                if (root.ms) root.ms.setPeakFilter(minRelCombo.currentValue, sortIntCheck.checked, text)
                            }
                        }

                        ComboBox {
                            id: minRelCombo
                            Layout.preferredWidth: 78
                            implicitHeight: 24
                            textRole: "label"
                            valueRole: "pct"
                            model: [
                                { label: "All", pct: 0.0 },
                                { label: "≥ 1%", pct: 1.0 },
                                { label: "≥ 5%", pct: 5.0 },
                                { label: "≥ 10%", pct: 10.0 }
                            ]
                            onActivated: {
                                if (root.ms) root.ms.setPeakFilter(currentValue, sortIntCheck.checked, mzFilterField.text)
                            }
                        }

                        CheckBox {
                            id: sortIntCheck
                            text: "Top"
                            onToggled: {
                                if (root.ms) root.ms.setPeakFilter(minRelCombo.currentValue, checked, mzFilterField.text)
                            }
                            ToolTip.visible: hovered
                            ToolTip.text: "Sort descending by intensity"
                        }
                    }
                }

                // Column headers
                Rectangle {
                    Layout.fillWidth: true
                    Layout.preferredHeight: 22
                    color: Theme.surface

                    Rectangle {
                        anchors.bottom: parent.bottom
                        width: parent.width
                        height: 1
                        color: Theme.outline
                    }

                    RowLayout {
                        anchors.fill: parent
                        anchors.leftMargin: 8
                        anchors.rightMargin: 8
                        spacing: 6

                        Text {
                            text: "m/z"
                            Layout.preferredWidth: 92
                            font { family: Theme.fontDisplay; pixelSize: 11; bold: true }
                            color: Theme.textSecondary
                        }
                        Text {
                            text: "Intensity"
                            Layout.preferredWidth: 88
                            horizontalAlignment: Text.AlignRight
                            font { family: Theme.fontDisplay; pixelSize: 11; bold: true }
                            color: Theme.textSecondary
                        }
                        Text {
                            text: "Rel %"
                            Layout.fillWidth: true
                            horizontalAlignment: Text.AlignRight
                            font { family: Theme.fontDisplay; pixelSize: 11; bold: true }
                            color: Theme.textSecondary
                        }
                    }
                }

                ListView {
                    id: peakListView
                    Layout.fillWidth: true
                    Layout.fillHeight: true
                    clip: true
                    model: root.ms ? root.ms.peakModel : null
                    ScrollBar.vertical: ScrollBar { policy: ScrollBar.AsNeeded }

                    delegate: Rectangle {
                        id: pkRow
                        required property int index
                        required property var peakId
                        required property double mz
                        required property double intensity
                        required property double relIntensity

                        width: peakListView.width
                        height: 22
                        readonly property bool isSelected: !!(root.ms && root.ms.selectedPeakId === pkRow.peakId)
                        color: isSelected ? Theme.selected : (pkRow.index % 2 === 0 ? Theme.surface : "#FAFAFA")

                        RowLayout {
                            anchors.fill: parent
                            anchors.leftMargin: 8
                            anchors.rightMargin: 8
                            spacing: 6

                            Text {
                                text: Number(pkRow.mz).toFixed(4)
                                Layout.preferredWidth: 92
                                font { family: Theme.fontMono; pixelSize: 11; bold: pkRow.isSelected }
                                color: pkRow.isSelected ? Theme.accent : Theme.textPrimary
                            }
                            Text {
                                text: pkRow.intensity >= 100000 ? Number(pkRow.intensity).toExponential(2) : Number(pkRow.intensity).toFixed(1)
                                Layout.preferredWidth: 88
                                horizontalAlignment: Text.AlignRight
                                font { family: Theme.fontMono; pixelSize: 11 }
                                color: Theme.textSecondary
                            }
                            Text {
                                text: Number(pkRow.relIntensity).toFixed(1) + "%"
                                Layout.fillWidth: true
                                horizontalAlignment: Text.AlignRight
                                font { family: Theme.fontMono; pixelSize: 11 }
                                color: Theme.textPrimary
                            }
                        }

                        MouseArea {
                            anchors.fill: parent
                            cursorShape: Qt.PointingHandCursor
                            onClicked: {
                                peakListView.forceActiveFocus()
                                if (root.ms) root.ms.selectedPeakId = pkRow.peakId
                            }
                            onDoubleClicked: {
                                plotItem.zoomToMzRange(pkRow.mz - 2.5, pkRow.mz + 2.5)
                            }
                        }
                    }
                }
            }
        }
    }
}
