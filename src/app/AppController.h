#pragma once
#include <QObject>
#include <QtQml/qqml.h>
#include <QPointF>
#include <QPointer>
#include <QUrl>
#include "PlacementPreviewManager.h"

#include "v8_process.h"

class AppController : public QObject {
    Q_OBJECT
    QML_NAMED_ELEMENT(AppController)
    QML_SINGLETON

    Q_PROPERTY(bool fgFullStructure MEMBER m_fgFullStructure NOTIFY fgFullStructureChanged)

public:
    explicit AppController(QObject* parent = nullptr);
    ~AppController() override;

signals:
    void fgFullStructureChanged();

public:
    
    Q_INVOKABLE void setV8Process(V8Process* v8);

    Q_INVOKABLE void handleDragStart(const QString& toolId, int hitAtomId, double pressX, double pressY, double chemX, double chemY);
    Q_INVOKABLE void handleDrag(double mouseX, double mouseY, double chemScale, double bondLength);
    Q_INVOKABLE bool handleDragEnd();
    // Abandons a handleDragStart/handleDrag gesture without placing anything (the canvas
    // lost the pointer grab before release) and clears the placement ghost.
    Q_INVOKABLE void cancelDrag();

    // Chain tool's live drag preview - deliberately independent of handleDragStart/handleDrag/
    // handleDragEnd and PlacementPreviewManager: those are gated on dragging from an existing
    // atom (hitAtomId >= 0) and their commit path assumes single-atom-attach or ring semantics,
    // neither of which fits a chain that can start from empty canvas and commits via the
    // existing V8Process::addChain call already made from ChemCanvas.qml. This only touches the
    // overlay's previewAtoms/previewBonds for rendering; it never mutates the real structure.
    Q_INVOKABLE void updateChainPreview(double startChemX, double startChemY, double currentChemX, double currentChemY, double bondLength);
    Q_INVOKABLE void clearChainPreview();

    Q_INVOKABLE void copyImageToClipboard(const QUrl &imageUrl);
    Q_INVOKABLE QString tempPngPath() const;

    // Draws the (already-exported) PNG at imageUrl centered on a single PDF page
    // sized pageWidthMm x pageHeightMm with marginMm on every side. Returns true
    // on success. Print-to-PDF instead of a native print dialog: this app is a
    // QGuiApplication (no QtWidgets), so QPrintDialog isn't available without a
    // riskier Widgets migration this late in the session.
    Q_INVOKABLE bool exportPdf(const QUrl &imageUrl, const QUrl &pdfUrl,
                                double pageWidthMm, double pageHeightMm, double marginMm);

private:
    QPointer<V8Process> m_v8;
    PlacementPreviewManager* m_previewManager = nullptr;
    bool m_fgFullStructure = true;
};



