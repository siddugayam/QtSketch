import QtQuick
import QtQuick.Controls
import QtQuick.Layouts

TaskDialog {
    id: root
    title: "Atom Properties"
    width: Theme.dialogWidthSmall
    standardButtons: Dialog.Ok | Dialog.Cancel

    property int atomId: -1
    property string atomLabel: ""
    property int _origIsotope: 0
    property int _origRadicalIdx: 0
    property int _origValenceIdx: 0
    property var lastChangeFlags: ({ isotope: true, radical: true, valence: true })

    signal propertiesChanged(int atomId, int isotope, int radical, int valence)

    function _radicalToIndex(r) {
        if (r === 102 || r === 1) return 1
        if (r === 101 || r === 2) return 2
        if (r === 103 || r === 3) return 3
        return 0
    }

    function _indexToRadical(idx) {
        if (idx === 1) return 102 // INDIGO_DOUBLET (Monoradical)
        if (idx === 2) return 101 // INDIGO_SINGLET
        if (idx === 3) return 103 // INDIGO_TRIPLET
        return 0
    }

    function openForAtom(id, props) {
        atomId    = id
        atomLabel = props.label || ""
        titleLabel.text = "Element: " + (props.label || "?")
        const iso = props.isotope || 0
        const radIdx = _radicalToIndex(props.radical || 0)
        // valence: -1 → index 0 (Auto), 0..8 → index 1..9
        const expVal = (props.explicitValence !== undefined && props.explicitValence >= 0)
                       ? Math.min(8, props.explicitValence) : -1
        const valIdx = expVal >= 0 ? expVal + 1 : 0
        _origIsotope = iso
        _origRadicalIdx = radIdx
        _origValenceIdx = valIdx
        isotopeBox.value = iso
        radicalCombo.currentIndex = radIdx
        valenceCombo.currentIndex = valIdx
        open()
    }

    onAccepted: {
        if (isotopeBox.contentItem && isotopeBox.contentItem.text !== undefined) {
            const parsed = isotopeBox.valueFromText(isotopeBox.contentItem.text, isotopeBox.locale)
            isotopeBox.value = Math.max(isotopeBox.from, Math.min(isotopeBox.to, isNaN(parsed) ? 0 : parsed))
        }
        const isoChanged = isotopeBox.value !== _origIsotope
        const radChanged = radicalCombo.currentIndex !== _origRadicalIdx
        const valChanged = valenceCombo.currentIndex !== _origValenceIdx
        if (!isoChanged && !radChanged && !valChanged) return
        root.lastChangeFlags = { isotope: isoChanged, radical: radChanged, valence: valChanged }
        const valence = valenceCombo.currentIndex > 0 ? valenceCombo.currentIndex - 1 : -1
        root.propertiesChanged(atomId, isotopeBox.value, _indexToRadical(radicalCombo.currentIndex), valence)
    }

    ColumnLayout {
        anchors { fill: parent; margins: 8 }
        spacing: 10

        Label {
            id: titleLabel
            font { pixelSize: 13; bold: true }
            color: Theme.textPrimary
        }

        GridLayout {
            columns: 3
            columnSpacing: 8
            rowSpacing: 10
            Layout.fillWidth: true

            Label { text: "Isotope:"; color: Theme.textSecondary; font.pixelSize: 12 }
            SpinBox {
                id: isotopeBox
                from: 0; to: 300; value: 0
                editable: true
                Layout.preferredWidth: 90
                textFromValue: function(v) { return v === 0 ? "natural" : v.toString() }
                valueFromText: function(t) { return t === "natural" ? 0 : (parseInt(t) || 0) }
            }
            Label {
                text: isotopeBox.value === 0 ? "" : ("Mass: " + isotopeBox.value)
                color: Theme.textSecondary; font.pixelSize: 10
            }

            Label { text: "Radical:"; color: Theme.textSecondary; font.pixelSize: 12 }
            ComboBox {
                id: radicalCombo
                model: ["None", "Monoradical  ·", "Singlet  ↑↓", "Triplet  ↑↑"]
                Layout.columnSpan: 2
                Layout.fillWidth: true
            }

            Label { text: "Valence:"; color: Theme.textSecondary; font.pixelSize: 12 }
            ComboBox {
                id: valenceCombo
                model: ["Auto", "0", "1", "2", "3", "4", "5", "6", "7", "8"]
                Layout.columnSpan: 2
                Layout.fillWidth: true
            }
        }

        Label {
            text: "Tip: isotope 0 = natural abundance, radical 0 = no radical, valence Auto = computed."
            font.pixelSize: 10
            color: Theme.textSecondary
            wrapMode: Text.WordWrap
            Layout.fillWidth: true
        }
    }
}
