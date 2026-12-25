// src/app/render/ExportManager.cpp
#include "ExportManager.h"
#include "../IndigoLoad.h"
#include "Exporter.h"
#include "RenderScene.h"
#include "molecule/RenderPrimitives.h"
#include "molecule/EditableMolecule.h"
#include "molecule/DrawingStyle.h"
#include "molecule/PageSettings.h"
#include "molecule/ProjectFile.h"
#include "indigo.h"
#include "indigo-renderer.h"
#include <QFile>
#include <QFileInfo>
#include <QSaveFile>
#include <QMutex>
#include <QMutexLocker>
#include <QThreadPool>
#include <QDebug>
#include <QtConcurrent>
#include <QPointer>
#include <QCoreApplication>
#include <QFontDatabase>
#include <QJsonObject>
#include <cmath>

// Forward declaration
static void emitOnGuiThread(QPointer<ExportManager> self, std::function<void(ExportManager*)> fn);
static QMutex& exportRenderMutex() { static QMutex m; return m; }
static bool writeExportBytes(const QString& path, const QByteArray& data, QString& err) {
    QSaveFile out(path);
    if (!out.open(QIODevice::WriteOnly) || out.write(data) != data.size() || !out.flush() || !out.commit() || QFileInfo(path).size() <= 0) {
        err = out.errorString().isEmpty() ? QStringLiteral("Failed to write export file") : out.errorString();
        out.cancelWriting();
        return false;
    }
    return true;
}
static bool finishExportWrite(bool rendered, const QString& path, const QByteArray& data, QString& error) {
    if (!rendered) return false;
    QString writeErr;
    if (!writeExportBytes(path, data, writeErr)) {
        error = writeErr;
        return false;
    }
    return true;
}
static bool renderIndigoGridBytes(int arr, int cols, QByteArray& out, QString& err) {
    int buf = indigoWriteBuffer(); char* raw = nullptr; int sz = 0;
    const bool ok = buf >= 0 && indigoRenderGrid(arr, nullptr, cols, buf) >= 0 && indigoToBuffer(buf, &raw, &sz) >= 0 && sz > 0;
    if (ok) out = QByteArray(raw, sz); else err = QString::fromUtf8(indigoGetLastError());
    if (buf >= 0) indigoFree(buf);
    return ok;
}

ExportManager::ExportManager(QObject* parent) : QObject(parent), m_cancelEpoch(std::make_shared<std::atomic<quint64>>(0)) {
    if (QThreadPool::globalInstance()->maxThreadCount() < 4) QThreadPool::globalInstance()->setMaxThreadCount(4);
    // Warm the platform font database on the GUI thread before any worker
    // thread measures or renders text (avoids DirectWrite/GDI lazy-init races on Windows).
    (void)QFontDatabase::families();
}

ExportManager::~ExportManager() {
    m_cancelEpoch->fetch_add(1, std::memory_order_acq_rel);
}

void ExportManager::cancelPendingExports() {
    m_cancelEpoch->fetch_add(1, std::memory_order_acq_rel);
}

QStringList ExportManager::availableFormats() const {
    return {"pdf", "svg", "png"};
}

QVariantMap ExportManager::defaultOptions(const QString& format) const {
    const QString fmt = format.trimmed().toLower();
    QVariantMap options;
    if (fmt == "pdf") {
        options["pageWidthMm"] = 210;  // A4
        options["pageHeightMm"] = 297;
        options["landscape"] = false;
    } else if (fmt == "svg") {
        options["addMetadata"] = true;
        options["textSelectable"] = true;
    } else if (fmt == "png") {
        options["dpi"] = 600;
        options["backgroundColor"] = "white";
    }
    return options;
}

Exporter* ExportManager::createExporter(const QString& format) {
    // Created on worker threads inside QtConcurrent::run and deleted explicitly;
    // do not parent to `this` (which lives on the GUI thread).
    const QString fmt = format.trimmed().toLower();
    if (fmt == "pdf") {
        return new PdfExporter(nullptr);
    } else if (fmt == "svg") {
        return new SvgExporter(nullptr);
    } else if (fmt == "png") {
        return new PngExporter(nullptr);
    }
    return nullptr;
}

QString ExportManager::detectFormatFromPath(const QString& filePath) {
    QString path = filePath.toLower();
    if (path.endsWith(".pdf")) return "pdf";
    if (path.endsWith(".svg")) return "svg";
    if (path.endsWith(".png")) return "png";
    return "png";  // default
}

namespace {
// Shared with buildSceneFromMolfile below: converts the document-style/page
// JSON the QML caller attaches to `options` (matching V8Process::
// getDrawingStyle()/getPageSettings()'s own JSON shape exactly) into real
// DrawingStyle/PageSettings values. Falls back to each field's own default
// when a key is absent, so a caller that doesn't supply style/page JSON at
// all (e.g. an existing test) still gets sane, documented defaults rather
// than failing.
DrawingStyle drawingStyleFromOptions(const QVariantMap& options) {
    DrawingStyle style = DrawingStyle::defaults();
    if (!options.contains("drawingStyle")) return style;
    // QML marshals a plain JS object into a QVariantMap (not QJsonObject)
    // when crossing into a QVariantMap-typed parameter -- .toMap() handles
    // that case, and also a QJsonObject passed explicitly from C++ test
    // code, unlike QVariant::toJsonObject() which only accepts the latter.
    QJsonObject obj = QJsonObject::fromVariantMap(options["drawingStyle"].toMap());
    // Same rule as ProjectFile::fromJson: ignore non-positive or non-finite values.
    if (obj.contains("bondLength")) {
        const double v = obj["bondLength"].toDouble();
        if (std::isfinite(v) && v > 0.0) style.bondLength = v;
    }
    if (obj.contains("lineWidth")) {
        const double v = obj["lineWidth"].toDouble();
        if (std::isfinite(v) && v > 0.0) style.lineWidth = v;
    }
    if (obj.contains("fontFamily") && !obj["fontFamily"].toString().trimmed().isEmpty()) {
        style.fontFamily = obj["fontFamily"].toString();
    }
    if (obj.contains("fontSize")) {
        const int v = obj["fontSize"].toInt();
        if (v > 0) style.fontSize = v;
    }
    if (obj.contains("monochrome")) style.monochrome = obj["monochrome"].toBool();
    // modelToMmScale is fixed per-document (not derived from bondLength here)
    // -- same invariant DocumentState itself preserves.
    if (obj.contains("modelToMmScale")) {
        const double v = obj["modelToMmScale"].toDouble();
        if (std::isfinite(v) && v > 0.0) style.modelToMmScale = v;
    }
    return style;
}

PageSettings pageSettingsFromOptions(const QVariantMap& options) {
    PageSettings page = PageSettings::defaults();
    if (!options.contains("pageSettings")) return page;
    QJsonObject obj = QJsonObject::fromVariantMap(options["pageSettings"].toMap());
    if (obj.contains("widthMm")) {
        const double v = obj["widthMm"].toDouble();
        if (std::isfinite(v) && v > 0.0) page.widthMm = v;
    }
    if (obj.contains("heightMm")) {
        const double v = obj["heightMm"].toDouble();
        if (std::isfinite(v) && v > 0.0) page.heightMm = v;
    }
    const auto readMargin = [&](const char* key, double& dst) {
        if (obj.contains(QLatin1StringView(key))) {
            const double v = obj[QLatin1StringView(key)].toDouble();
            if (std::isfinite(v) && v >= 0.0) dst = v;
        }
    };
    readMargin("marginLeftMm", page.marginLeftMm);
    readMargin("marginRightMm", page.marginRightMm);
    readMargin("marginTopMm", page.marginTopMm);
    readMargin("marginBottomMm", page.marginBottomMm);
    return page;
}

bool isReactionPayload(const QString& text) {
    const QString trimmed = text.trimmed();
    if (trimmed.startsWith(QLatin1String("$RXN"))) return true;
    return !trimmed.contains(QLatin1Char('\n')) &&
           (trimmed.contains(QLatin1String(">>")) || trimmed.count(QLatin1Char('>')) == 2);
}

void appendReactionComponentsToArray(int rx, int arr, QList<int>& ownedHandles, int* addedCount = nullptr) {
    const int iters[3] = {
        indigoIterateReactants(rx),
        indigoIterateCatalysts(rx),
        indigoIterateProducts(rx),
    };
    for (int it : iters) {
        if (it < 0) continue;
        int comp = 0;
        while ((comp = indigoNext(it)) > 0) {
            int cloned = indigoClone(comp);
            indigoFree(comp);
            if (cloned >= 0) {
                if (indigoHasCoord(cloned) <= 0) indigoLayout(cloned);
                indigoArrayAdd(arr, cloned);
                ownedHandles.append(cloned);
                if (addedCount) ++(*addedCount);
            }
        }
        indigoFree(it);
    }
}
} // namespace

// Build RenderScene from a molfile, using the SAME EditableMolecule +
// RenderPrimitiveBuilder pipeline the live canvas already relies on --
// confirmed real, already-trusted conversion -- instead of a second,
// independent, lossy Indigo-to-primitives reparse (the old version here
// hardcoded every bond to single, dropped charge/isotope/stereo entirely,
// and used a hardcoded default style/page regardless of the real document).
// Reactions are explicitly out of scope for this single-molecule export path
// (exportReactionGridToFile/exportBatchGridToFile keep the existing
// Indigo-grid-based route for those, per this phase's own hybrid design).
bool ExportManager::buildSceneFromMolfile(const QString& molfile, RenderScene& scene,
                                           const QVariantMap& options) {
    if (molfile.isEmpty()) return false;

    EditableMolecule mol(molfile);
    if (!mol.isValid()) return false;

    DrawingStyle drawingStyle = drawingStyleFromOptions(options);
    PageSettings pageSettings = pageSettingsFromOptions(options);
    const bool showExplicitH = options.value(QStringLiteral("showExplicitH"), false).toBool();
    RenderPrimitives prims = RenderPrimitiveBuilder::build(mol, showExplicitH, drawingStyle.bondLength);

    return scene.build(prims, drawingStyle, pageSettings);
}

bool ExportManager::buildSceneFromProjectJson(const QString& projectJson, RenderScene& scene,
                                               const QVariantMap& options) {
    if (projectJson.isEmpty()) return false;

    QJsonParseError parseError;
    QJsonDocument doc = QJsonDocument::fromJson(projectJson.toUtf8(), &parseError);
    if (parseError.error != QJsonParseError::NoError || !doc.isObject()) return false;

    QString validationError;
    QJsonObject json = doc.object();
    if (!ProjectFile::validateProjectJson(json, validationError)) return false;

    EditableMolecule mol;
    DrawingStyle drawingStyle = DrawingStyle::defaults();
    PageSettings pageSettings = PageSettings::defaults();
    if (!ProjectFile::fromJson(json, mol, drawingStyle, pageSettings)) return false;
    if (!mol.isValid()) return false;

    const bool showExplicitH = options.value(QStringLiteral("showExplicitH"), false).toBool();
    RenderPrimitives prims = RenderPrimitiveBuilder::build(mol, showExplicitH, drawingStyle.bondLength);
    return scene.build(prims, drawingStyle, pageSettings);
}

void ExportManager::exportProjectToFile(const QString& projectJson, const QUrl& fileUrl,
                                         const QString& format, const QVariantMap& options) {
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) {
        emit exportFinished(false, "Invalid file path");
        return;
    }

    QPointer<ExportManager> self = this;
    const auto cancel = m_cancelEpoch;
    const quint64 ep = cancel->load(std::memory_order_acquire);
    (void)QtConcurrent::run([self, cancel, ep, projectJson, path, format, options]() {
        if (cancel->load(std::memory_order_acquire) != ep) return;
        QMutexLocker renderLock(&exportRenderMutex());
        bool success = false;
        QString error;
        QByteArray bytes;

        QString actualFormat = format.trimmed().toLower();
        if (actualFormat.isEmpty()) {
            actualFormat = ExportManager::detectFormatFromPath(path);
        }

        Exporter* exporter = ExportManager::createExporter(actualFormat);
        if (!exporter) {
            error = "Unsupported format: " + actualFormat;
            emitOnGuiThread(self, [success, error](ExportManager* m) {
                emit m->exportFinished(success, error);
            });
            return;
        }

        exporter->setExportOptions(options);

        RenderScene scene;
        if (!ExportManager::buildSceneFromProjectJson(projectJson, scene, options)) {
            error = "Failed to build render scene from document snapshot";
            delete exporter;
            emitOnGuiThread(self, [success, error](ExportManager* m) {
                emit m->exportFinished(success, error);
            });
            return;
        }

        if (scene.fontSubstituted()) {
            qWarning() << "Font substitution detected:"
                       << scene.requestedFontFamily() << "->" << scene.resolvedFontFamily();
        }

        const bool rendered = exporter->exportToBuffer(scene, bytes);
        if (!rendered) error = exporter->lastError();
        delete exporter;
        renderLock.unlock();
        if (cancel->load(std::memory_order_acquire) != ep) return;
        success = finishExportWrite(rendered, path, bytes, error);

        emitOnGuiThread(self, [success, error](ExportManager* m) {
            emit m->exportFinished(success, error);
        });
    });
}

void ExportManager::exportToFile(const QString& molfile, const QUrl& fileUrl,
                                  const QString& format, const QVariantMap& options) {
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) {
        emit exportFinished(false, "Invalid file path");
        return;
    }

    QPointer<ExportManager> self = this;
    const auto cancel = m_cancelEpoch;
    const quint64 ep = cancel->load(std::memory_order_acquire);
    (void)QtConcurrent::run([self, cancel, ep, molfile, path, format, options]() {
        if (cancel->load(std::memory_order_acquire) != ep) return;
        QMutexLocker renderLock(&exportRenderMutex());
        bool success = false;
        QString error;
        QByteArray bytes;

        // Detect format from path if not specified
        QString actualFormat = format.trimmed().toLower();
        if (actualFormat.isEmpty()) {
            actualFormat = ExportManager::detectFormatFromPath(path);
        }

        // Create exporter
        Exporter* exporter = ExportManager::createExporter(actualFormat);
        if (!exporter) {
            error = "Unsupported format: " + actualFormat;
            emitOnGuiThread(self, [success, error](ExportManager* m) {
                emit m->exportFinished(success, error);
            });
            return;
        }

        // Set options
        exporter->setExportOptions(options);

        // Build scene from molfile
        RenderScene scene;
        if (!ExportManager::buildSceneFromMolfile(molfile, scene, options)) {
            error = "Failed to build render scene from molfile";
            delete exporter;
            emitOnGuiThread(self, [success, error](ExportManager* m) {
                emit m->exportFinished(success, error);
            });
            return;
        }

        // Check for font substitution
        if (scene.fontSubstituted()) {
            qWarning() << "Font substitution detected:" 
                       << scene.requestedFontFamily() << "->" << scene.resolvedFontFamily();
        }

        // Export
        const bool rendered = exporter->exportToBuffer(scene, bytes);
        if (!rendered) error = exporter->lastError();
        delete exporter;
        renderLock.unlock();
        if (cancel->load(std::memory_order_acquire) != ep) return;
        success = finishExportWrite(rendered, path, bytes, error);

        emitOnGuiThread(self, [success, error](ExportManager* m) {
            emit m->exportFinished(success, error);
        });
    });
}

void ExportManager::exportReactionGridToFile(const QString& molfile, const QUrl& fileUrl,
                                             const QString& format, const QVariantMap& options) {
    // For now, use the existing Indigo-based approach
    // In a full implementation, this would use the new renderer
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) {
        emit exportFinished(false, "Invalid file path");
        return;
    }

    QPointer<ExportManager> self = this;
    const auto cancel = m_cancelEpoch;
    const quint64 ep = cancel->load(std::memory_order_acquire);
    (void)QtConcurrent::run([self, cancel, ep, molfile, path, format, options]() {
        if (cancel->load(std::memory_order_acquire) != ep) return;
        QMutexLocker renderLock(&exportRenderMutex());
        bool success = false;
        QString error;
        QByteArray bytes;

        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoRendererInit(sid);

        try {
            int rx = loadReactionTolerant(molfile.toUtf8().constData());
            if (rx >= 0) {
                int arr = indigoCreateArray();
                QList<int> owned;
                int count = 0;
                appendReactionComponentsToArray(rx, arr, owned, &count);

                if (count > 0) {
                    QString actualFormat = format.trimmed().toLower();
                    if (actualFormat.isEmpty()) actualFormat = ExportManager::detectFormatFromPath(path);
                    indigoSetOption("render-output-format", actualFormat.toUtf8().constData());
                    success = renderIndigoGridBytes(arr, count, bytes, error);
                } else {
                    error = "Reaction has no reactants or products to render";
                }

                indigoFree(arr);
                for (int h : owned) indigoFree(h);
                indigoFree(rx);
            } else {
                error = QString("Failed to load reaction: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception& e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during grid render";
        }

        indigoRendererDispose(sid);
        indigoReleaseSessionId(sid);
        renderLock.unlock();
        if (cancel->load(std::memory_order_acquire) != ep) return;
        success = finishExportWrite(success, path, bytes, error);

        emitOnGuiThread(self, [success, error](ExportManager* m) {
            emit m->exportFinished(success, error);
        });
    });
}

static bool renderBatchGridToBuffer(const QStringList& molfiles, const QString& actualFormat,
                                    QByteArray& bytes, QString& error) {
    bool rendered = false;
    unsigned long long sid = indigoAllocSessionId();
    indigoSetSessionId(sid);
    indigoRendererInit(sid);
    try {
        int arr = indigoCreateArray();
        QList<int> loadedMols;
        int loadedCount = 0, totalStructures = 0, renderedStructures = 0;
        for (int i = 0; i < molfiles.size(); ++i) {
            const QString& molfile = molfiles.at(i);
            if (molfile.trimmed().isEmpty()) continue;
            ++totalStructures;
            if (isReactionPayload(molfile)) {
                int rx = loadReactionTolerant(molfile.toUtf8().constData());
                if (rx >= 0) {
                    int added = 0;
                    appendReactionComponentsToArray(rx, arr, loadedMols, &added);
                    loadedCount += added;
                    if (added > 0) ++renderedStructures;
                    indigoFree(rx);
                }
            } else {
                int mol = loadMoleculeTolerant(molfile.toUtf8().constData());
                if (mol >= 0) {
                    if (needs2dLayout(mol)) indigoLayout(mol);
                    indigoArrayAdd(arr, mol);
                    loadedMols.append(mol);
                    ++loadedCount;
                    ++renderedStructures;
                }
            }
        }
        if (loadedCount > 0) {
            const int nColumns = std::max(1, static_cast<int>(std::ceil(std::sqrt(static_cast<double>(loadedCount)))));
            indigoSetOption("render-output-format", actualFormat.toUtf8().constData());
            rendered = renderIndigoGridBytes(arr, nColumns, bytes, error);
            if (rendered && renderedStructures < totalStructures) {
                error = QStringLiteral("Exported %1 of %2 structures; %3 could not be rendered")
                            .arg(renderedStructures).arg(totalStructures)
                            .arg(totalStructures - renderedStructures);
            }
        } else {
            error = "Failed to load any molecules";
        }
        indigoFree(arr);
        for (int mol : loadedMols) indigoFree(mol);
    } catch (const std::exception& e) {
        error = QString::fromUtf8(e.what());
    } catch (...) {
        error = "Unknown exception during batch grid render";
    }
    indigoRendererDispose(sid);
    indigoReleaseSessionId(sid);
    return rendered;
}

void ExportManager::exportBatchGridToFile(const QStringList& molfiles, const QUrl& fileUrl,
                                          const QString& format, const QVariantMap& options) {
    Q_UNUSED(options);
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty() || molfiles.isEmpty()) {
        emit exportFinished(false, molfiles.isEmpty() ? "No structures to export" : "Invalid file path");
        return;
    }

    QString actualFormat = format.trimmed().toLower();
    if (actualFormat.isEmpty()) actualFormat = ExportManager::detectFormatFromPath(path);
    QPointer<ExportManager> self = this;
    const auto batch = std::make_shared<QStringList>(molfiles);
    const auto cancel = m_cancelEpoch;
    const quint64 ep = cancel->load(std::memory_order_acquire);
    (void)QtConcurrent::run([self, cancel, ep, batch, path, actualFormat]() {
        if (cancel->load(std::memory_order_acquire) != ep) return;
        QMutexLocker renderLock(&exportRenderMutex());
        QString error;
        QByteArray bytes;
        const bool rendered = renderBatchGridToBuffer(*batch, actualFormat, bytes, error);
        renderLock.unlock();
        if (cancel->load(std::memory_order_acquire) != ep) return;
        const bool success = finishExportWrite(rendered, path, bytes, error);

        emitOnGuiThread(self, [success, error](ExportManager* m) {
            emit m->exportFinished(success, error);
        });
    });
}

void ExportManager::exportBatchToFile(const QStringList& molfiles, const QUrl& fileUrl,
                                     const QString& format, const QVariantMap& options) {
    // For batch export, use the new renderer for each molecule
    // This is different from grid export which puts everything on one page
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty() || molfiles.isEmpty()) {
        emit exportFinished(false, molfiles.isEmpty() ? "No structures to export" : "Invalid file path");
        return;
    }

    QPointer<ExportManager> self = this;
    
    // For batch export to a single file, we need to decide what to do
    // For now, just export the first molecule or use grid rendering
    // In a full implementation, this could create a multi-page PDF or multiple files
    
    if (molfiles.size() > 1) {
        // For multiple molecules, use Indigo's grid rendering
        exportBatchGridToFile(molfiles, fileUrl, format, options);
        return;
    }

    if (isReactionPayload(molfiles[0])) {
        exportReactionGridToFile(molfiles[0], fileUrl, format, options);
        return;
    }

    // Single molecule - use new renderer
    exportToFile(molfiles[0], fileUrl, format, options);
}

// Helper to emit signals on GUI thread
static void emitOnGuiThread(QPointer<ExportManager> self, std::function<void(ExportManager*)> fn) {
    if (!qApp) return;
    QMetaObject::invokeMethod(qApp, [self, fn]() {
        if (self) fn(self.data());
    }, Qt::QueuedConnection);
}
