#include "AppController.h"
#include "PlacementEngines.h"
#include "v8_process.h"
#include <QDebug>
#include <QJsonArray>
#include <QJsonObject>
#include <QJsonDocument>
#include <QGuiApplication>
#include <QClipboard>
#include <QImage>
#include <QStandardPaths>
#include <QDir>
#include <QUrl>
#include <QPdfWriter>
#include <QPainter>
#include <QPageSize>
#include <QPageLayout>

namespace {
// handleDragEnd (Q_INVOKABLE, no arguments) has no access to screen-space
// mouse coordinates or the live chemScale at commit time -- threading either
// through would mean touching PlacementPreviewManager and/or AppController.h
// plus their QML call sites, all outside this fix's scope. Caching the most
// recent chemScale seen via handleDrag, confined to this translation unit,
// is the smaller, more surgical way to make the real-drag threshold below
// scale-aware.
double s_lastChemScale = 1.0;
double s_lastBondLength = 1.5;   // chem-core's StandardBondLength; same default Chain/Single
                                   // Bond already hardcode for their own plain-click case.
}

AppController::AppController(QObject* parent) : QObject(parent) {}

AppController::~AppController() {
    if (m_previewManager) {
        m_previewManager->cancelPreview();
    }
}

void AppController::setV8Process(V8Process* v8) {
    m_v8 = v8;
    if (m_previewManager) {
        m_previewManager->cancelPreview();
        m_previewManager->deleteLater();
    }
    m_previewManager = new PlacementPreviewManager(v8, this);
}

void AppController::handleDragStart(const QString& toolId, int hitAtomId, double pressX, double pressY, double chemX, double chemY) {
    if (!m_previewManager) return;
    if (hitAtomId >= 0 && (toolId.startsWith("ATOM_") || toolId.startsWith("FG_") || toolId.startsWith("SS_") || toolId.startsWith("LIB_") || toolId.startsWith("TEMPLATE_"))) {
        m_previewManager->beginPreview(hitAtomId, QPointF(pressX, pressY), QPointF(chemX, chemY), toolId);
    }
}

void AppController::handleDrag(double mouseX, double mouseY, double chemScale, double bondLength) {
    if (chemScale > 0.0) s_lastChemScale = chemScale;
    if (bondLength > 0.0) s_lastBondLength = bondLength;
    if (m_previewManager) {
        m_previewManager->updatePreview(QPointF(mouseX, mouseY), chemScale, bondLength);
    }
}

bool AppController::handleDragEnd() {
    if (m_previewManager) {
        PlacementResult result = m_previewManager->commitPreview();
        QString toolId = m_previewManager->toolId();
        // Since Task 4's rewrite, FG_/SS_/LIB_ results are the tool's own real template
        // geometry (size varies per template), not the old single-fake-atom placeholder this
        // function's shape-based dispatch below was written around -- these tools must be
        // routed by their own tool id, not by how many atoms/bonds the result happens to have.
        bool isFgTool = toolId.startsWith("FG_") || toolId.startsWith("SS_") || toolId.startsWith("LIB_");

        bool haveSmartPoint = false;
        // Smart point computed here (cx/cy, below) is still used two ways: (1) as the
        // actual insertion center for the non-graft/free-placement case (template has no
        // SGroup attachment point, or the drop target isn't a real atom), where DocumentState
        // just centers the template's bounding box on (cx, cy) as-is; and (2) purely as the
        // gate for `haveSmartPoint` below, so a plain click (no measurable drag) still counts
        // as "a smart point exists" and isn't discarded as a non-drag. For the common GRAFT
        // case (template has an SGroup attachment point AND lands on a real existing atom),
        // this (x, y) is NOT what determines the resulting placement angle -- that's computed
        // separately, inside DocumentState::insertFunctionalGroup itself (via
        // BondAngleSuggester::suggestAngle, reading EditableMolecule directly), which overrides
        // the geometry this smart point would otherwise imply. ATOM_ tools have their own
        // pre-existing plain-click gesture -- retype the clicked atom's element -- handled by
        // ChemCanvas.qml's "Fallback to click behavior" block when handleDragEnd() returns
        // false. Computing (and honoring) a smart point for ATOM_ tools here would make
        // handleDragEnd() return true instead, which appends a new bonded atom and silently
        // replaces the retype gesture with an append, so ATOM_ tools are excluded.
        // FG_/SS_/LIB_ tools are also excluded: their own result is now the real multi-atom
        // template, and insertFunctionalGroup (below) computes its own graft angle internally
        // via BondAngleSuggester -- overwriting result.atoms[0] here would corrupt an arbitrary
        // template atom, not the drop point.
        QString smartPointToolId = m_previewManager->toolId();
        if (result.valid && m_v8 && result.atoms.size() == 1 && result.bonds.size() == 1
            && m_previewManager->startAtomId() >= 0 && !smartPointToolId.startsWith("ATOM_") && !isFgTool) {
            QVariantMap smart = m_v8->suggestFragmentAttachPoint(m_previewManager->startAtomId(),
                                                                  s_lastBondLength);
            if (!smart.isEmpty()) {
                result.atoms[0].pos = QPointF(smart.value(QStringLiteral("x")).toDouble(),
                                               smart.value(QStringLiteral("y")).toDouble());
                haveSmartPoint = true;
            }
        }

        if (result.valid && m_v8) {
            // Measure drag distance from the tracked cursor chem position for ALL tools:
            // - For TEMPLATE_* rings, result.atoms[0].pos equals startPos (dx=0, dy=0 always),
            //   which previously cancelled every spiro ring drag.
            // - For ATOM_* tools, result.atoms[0].pos sits bondLength away even on sub-pixel
            //   jitter, which previously sprouted a new atom instead of retyping on click.
            QPointF cur = m_previewManager->lastChemPos();
            double dx = cur.x() - m_previewManager->startChemPos().x();
            double dy = cur.y() - m_previewManager->startChemPos().y();
            double screenDx = dx * s_lastChemScale;
            double screenDy = dy * s_lastChemScale;
            bool isRealDrag = (screenDx * screenDx + screenDy * screenDy > 4.0);
            if (!isRealDrag && !haveSmartPoint) { m_previewManager->cancelPreview(); return false; }

            if (isFgTool) {
                QString fgName = toolId.startsWith("LIB_") ? toolId.mid(4) : toolId.mid(3);
                m_v8->insertFunctionalGroup(fgName, cur.x(), cur.y(), m_previewManager->startAtomId(),
                                             toolId.startsWith("FG_") ? m_fgFullStructure : false);
            } else if (result.atoms.size() == 1 && result.bonds.size() == 1) {
                QString label = result.atoms[0].label;
                double x = result.atoms[0].pos.x();
                double y = result.atoms[0].pos.y();
                m_v8->addBondAndAtom(m_previewManager->startAtomId(), label, x, y, 1, 0);
            } else if (result.atoms.size() > 1) {
                QList<QVariant> coords;
                bool usedSmartCoords = false;
                int startAtomId = m_previewManager->startAtomId();
                bool startAtomKnown = startAtomId >= 0 &&
                    m_v8->primitives().value(QStringLiteral("atomsById")).toMap()
                        .contains(QString::number(startAtomId));
                // Only override drag-snapped ring coordinates with largest-empty-angle spiro
                // placement when this was NOT a directional drag.
                if (!isRealDrag && startAtomKnown) {
                    QVariantList smartCoords = m_v8->getRingPreviewCoords(
                        result.atoms.size(), m_previewManager->startChemPos().x(),
                        m_previewManager->startChemPos().y(), startAtomId, QVariant());
                    if (!smartCoords.isEmpty()) {
                        for (const QVariant& pVar : smartCoords) {
                            QVariantMap p = pVar.toMap();
                            coords.append(p.value(QStringLiteral("x")).toDouble());
                            coords.append(p.value(QStringLiteral("y")).toDouble());
                        }
                        usedSmartCoords = true;
                    }
                }
                if (!usedSmartCoords) {
                    for (const auto& a : result.atoms) {
                        coords.append(a.pos.x());
                        coords.append(a.pos.y());
                    }
                }
                m_v8->addRing(coords, m_previewManager->toolId() == QStringLiteral("TEMPLATE_BENZENE"));
            }
            m_previewManager->cancelPreview();
            return true;
        }
        m_previewManager->cancelPreview();
        return false;
    }
    return false;
}

void AppController::updateChainPreview(double startChemX, double startChemY, double currentChemX, double currentChemY, double bondLength) {
    if (!m_v8) return;
    PlacementResult result = ChainPlacementEngine::compute(
        QPointF(startChemX, startChemY), QPointF(currentChemX, currentChemY), bondLength);

    QVariantMap overlay = m_v8->overlayState();
    QVariantList pAtoms;
    for (const auto& a : result.atoms) {
        QVariantMap amap;
        amap["x"] = a.pos.x();
        amap["y"] = a.pos.y();
        amap["label"] = a.label;
        pAtoms.append(amap);
    }
    QVariantList pBonds;
    for (const auto& b : result.bonds) {
        QVariantMap bmap;
        bmap["startX"] = b.start.x();
        bmap["startY"] = b.start.y();
        bmap["endX"] = b.end.x();
        bmap["endY"] = b.end.y();
        pBonds.append(bmap);
    }
    overlay["previewAtoms"] = pAtoms;
    overlay["previewBonds"] = pBonds;
    m_v8->setOverlayState(overlay);
}

void AppController::cancelDrag() {
    if (m_previewManager)
        m_previewManager->cancelPreview();
}

void AppController::clearChainPreview() {
    if (!m_v8) return;
    QVariantMap overlay = m_v8->overlayState();
    overlay.remove("previewAtoms");
    overlay.remove("previewBonds");
    m_v8->setOverlayState(overlay);
}

void AppController::copyImageToClipboard(const QUrl &imageUrl) {
    QImage img(imageUrl.toLocalFile());
    if (!img.isNull())
        QGuiApplication::clipboard()->setImage(img);
}

bool AppController::exportPdf(const QUrl &imageUrl, const QUrl &pdfUrl,
                               double pageWidthMm, double pageHeightMm, double marginMm) {
    QString path = imageUrl.toLocalFile();
    if (!imageUrl.isLocalFile() || path.isEmpty()) return false;

    QImage img(path);
    if (img.isNull()) return false;

    QPdfWriter writer(pdfUrl.toLocalFile());
    writer.setPageSize(QPageSize(QSizeF(pageWidthMm, pageHeightMm), QPageSize::Millimeter));
    writer.setPageMargins(QMarginsF(marginMm, marginMm, marginMm, marginMm), QPageLayout::Millimeter);
    writer.setResolution(300);

    QPainter painter(&writer);
    const QRect target = painter.viewport();
    QSize scaled = img.size();
    scaled.scale(target.size(), Qt::KeepAspectRatio);
    QRect centered(target.x() + (target.width() - scaled.width()) / 2,
                    target.y() + (target.height() - scaled.height()) / 2,
                    scaled.width(), scaled.height());
    painter.drawImage(centered, img);
    return painter.end();
}

QString AppController::tempPngPath() const {
    return QDir(QStandardPaths::writableLocation(QStandardPaths::TempLocation)).filePath("sketch_export.png");
}
