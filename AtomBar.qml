import QtQuick
import QtQuick.Controls
import QtQuick.Layouts

Rectangle {
    id: root

    property string currentTool: "SELECT"
    signal toolSelected(string toolId)

    readonly property var _quickAtomIds: ["ATOM_H", "ATOM_C", "ATOM_N", "ATOM_O", "ATOM_S", "ATOM_P", "ATOM_F", "ATOM_Cl", "ATOM_Br", "ATOM_I"]
    readonly property var _queryAtomIds: ["ATOM_A", "ATOM_AH", "ATOM_Q", "ATOM_QH", "ATOM_M", "ATOM_MH", "ATOM_X", "ATOM_XH"]
    readonly property var _rgroupIds: ["ATOM_R1", "ATOM_R2", "ATOM_R3", "ATOM_R4", "ATOM_R5", "ATOM_R6", "ATOM_R7", "ATOM_R8"]
    readonly property bool isCustomElement: root.currentTool.indexOf("ATOM_") === 0
                                            && root.currentTool !== "ATOM_ANY"
                                            && root._quickAtomIds.indexOf(root.currentTool) === -1
                                            && root._queryAtomIds.indexOf(root.currentTool) === -1
                                            && root._rgroupIds.indexOf(root.currentTool) === -1

    color: Theme.surface

    ScrollView {
        id: atomScroll
        anchors.fill: parent
        topPadding: Theme.marginSmall
        bottomPadding: Theme.marginSmall
        leftPadding: 0
        rightPadding: 0
        clip: true
        contentWidth: availableWidth
        ScrollBar.horizontal.policy: ScrollBar.AlwaysOff

        ColumnLayout {
            width: atomScroll.availableWidth
            spacing: Theme.spacingSmall

            Repeater {
                model: [
                    { id: "ATOM_H",  symbol: "H",  tip: "Hydrogen" },
                    { id: "ATOM_C",  symbol: "C",  tip: "Carbon" },
                    { id: "ATOM_N",  symbol: "N",  tip: "Nitrogen" },
                    { id: "ATOM_O",  symbol: "O",  tip: "Oxygen" },
                    { id: "ATOM_S",  symbol: "S",  tip: "Sulfur" },
                    { id: "ATOM_P",  symbol: "P",  tip: "Phosphorus" },
                    { id: "ATOM_F",  symbol: "F",  tip: "Fluorine" },
                    { id: "ATOM_Cl", symbol: "Cl", tip: "Chlorine" },
                    { id: "ATOM_Br", symbol: "Br", tip: "Bromine" },
                    { id: "ATOM_I",  symbol: "I",  tip: "Iodine" }
                ]
                delegate: IconCell {
                    required property var modelData
                    Layout.alignment: Qt.AlignHCenter
                    glyph: modelData.symbol
                    hasGlyphColorOverride: true
                    glyphColor: (modelData.symbol === "C" || modelData.symbol === "H")
                                ? Theme.textPrimary
                                : Theme.getElementColor(modelData.symbol)
                    tip: modelData.tip
                    selected: root.currentTool === modelData.id
                    onClicked: root.toolSelected(modelData.id)
                }
            }

            Rectangle {
                Layout.fillWidth: true
                Layout.preferredHeight: 1
                Layout.leftMargin: Theme.marginSmall
                Layout.rightMargin: Theme.marginSmall
                color: Theme.outline
            }

            IconCell {
                Layout.alignment: Qt.AlignHCenter
                iconSource: "icons/period-table.svg"
                tip: "Periodic Table"
                selected: root.isCustomElement
                onClicked: root.toolSelected("ATOM_ANY")
            }

            FlyoutToolButton {
                Layout.alignment: Qt.AlignHCenter
                settingsKey: "queryAtoms"
                openLeft: true
                currentTool: root.currentTool
                variants: [
                    { id: "ATOM_A",  icon: "A",  tip: "Any atom" },
                    { id: "ATOM_AH", icon: "AH", tip: "Any atom including H" },
                    { id: "ATOM_Q",  icon: "Q",  tip: "Any heteroatom" },
                    { id: "ATOM_QH", icon: "QH", tip: "Heteroatom or H" },
                    { id: "ATOM_M",  icon: "M",  tip: "Any metal" },
                    { id: "ATOM_MH", icon: "MH", tip: "Metal or H" },
                    { id: "ATOM_X",  icon: "X",  tip: "Any halogen" },
                    { id: "ATOM_XH", icon: "XH", tip: "Halogen or H" }
                ]
                onToolSelected: (id) => root.toolSelected(id)
            }

            FlyoutToolButton {
                Layout.alignment: Qt.AlignHCenter
                settingsKey: "rgroups"
                openLeft: true
                currentTool: root.currentTool
                variants: [
                    { id: "ATOM_R1", icon: "R1", tip: "R-group R1", color: Theme.rgroupColor },
                    { id: "ATOM_R2", icon: "R2", tip: "R-group R2", color: Theme.rgroupColor },
                    { id: "ATOM_R3", icon: "R3", tip: "R-group R3", color: Theme.rgroupColor },
                    { id: "ATOM_R4", icon: "R4", tip: "R-group R4", color: Theme.rgroupColor },
                    { id: "ATOM_R5", icon: "R5", tip: "R-group R5", color: Theme.rgroupColor },
                    { id: "ATOM_R6", icon: "R6", tip: "R-group R6", color: Theme.rgroupColor },
                    { id: "ATOM_R7", icon: "R7", tip: "R-group R7", color: Theme.rgroupColor },
                    { id: "ATOM_R8", icon: "R8", tip: "R-group R8", color: Theme.rgroupColor }
                ]
                onToolSelected: (id) => root.toolSelected(id)
            }

            Item { Layout.fillHeight: true }  // Spacer
        }
    }
}
