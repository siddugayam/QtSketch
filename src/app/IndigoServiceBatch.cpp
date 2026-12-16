#include "IndigoServiceInternal.h"
#include "indigo-renderer.h"
#include <QDebug>
#include <QFile>
#include <QFileInfo>
#include <QHash>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSaveFile>
#include <QtConcurrent>
#include <cmath>

void IndigoService::renderToFile(const QString &molfile, const QUrl &fileUrl, const QString &format) {
    if (molfile.isEmpty()) { emit renderFinished(false, "No structure to render."); return; }
    QPointer<IndigoService> self = this;
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) { emit renderFinished(false, "Invalid file path."); return; }
    (void)QtConcurrent::run([self, molfile, path, format]() {
        bool ok = false;
        QString error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoRendererInit(sid);
        try {
            int mol = isReactionFormat(molfile) ? loadReactionTolerant(molfile.toUtf8().constData())
                                                 : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                indigoSetOption("render-output-format", format.toUtf8().constData());
                int res = indigoRenderToFile(mol, path.toUtf8().constData());
                if (res >= 0) ok = true;
                else error = QString::fromUtf8(indigoGetLastError());
                indigoFree(mol);
            } else {
                error = QString("Failed to load structure: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during render.";
        }
        indigoRendererDispose(sid);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [ok, error](IndigoService *s) { emit s->renderFinished(ok, error); });
    });
}

void IndigoService::renderReactionGridToFile(const QString &molfile, const QUrl &fileUrl, const QString &format) {
    if (molfile.isEmpty()) { emit renderFinished(false, "No structure to render."); return; }
    if (!isReactionFormat(molfile)) {
        emit renderFinished(false, "Grid export is for reactions only - the active document is a plain molecule.");
        return;
    }
    QPointer<IndigoService> self = this;
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) { emit renderFinished(false, "Invalid file path."); return; }
    QString outFormat = QFileInfo(path).suffix().toLower();
    if (outFormat.isEmpty()) outFormat = format;
    if (outFormat != "pdf" && outFormat != "png" && outFormat != "svg") {
        emit renderFinished(false, QString("Unsupported reaction scheme file type \".%1\" - use .pdf, .png or .svg.").arg(outFormat));
        return;
    }
    (void)QtConcurrent::run([self, molfile, path, outFormat]() {
        bool ok = false;
        QString error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoRendererInit(sid);
        try {
            int rx = loadReactionTolerant(molfile.toUtf8().constData());
            if (rx >= 0) {
                int arr = indigoCreateArray();
                int count = 0;
                int comp;
                // indigoArrayAdd copies, so each component and iterator is freed here.
                int reactants = indigoIterateReactants(rx);
                if (reactants >= 0) {
                    while ((comp = indigoNext(reactants)) > 0) { indigoArrayAdd(arr, comp); indigoFree(comp); count++; }
                    indigoFree(reactants);
                }
                int products = indigoIterateProducts(rx);
                if (products >= 0) {
                    while ((comp = indigoNext(products)) > 0) { indigoArrayAdd(arr, comp); indigoFree(comp); count++; }
                    indigoFree(products);
                }
                if (count > 0) {
                    indigoSetOption("render-output-format", outFormat.toUtf8().constData());
                    int res = indigoRenderGridToFile(arr, nullptr, count, path.toUtf8().constData());
                    if (res >= 0) ok = true;
                    else error = QString::fromUtf8(indigoGetLastError());
                } else {
                    error = "Reaction has no reactants or products to render.";
                }
                indigoFree(arr);
                indigoFree(rx);
            } else {
                error = QString("Failed to load reaction: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during grid render.";
        }
        indigoRendererDispose(sid);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [ok, error](IndigoService *s) { emit s->renderFinished(ok, error); });
    });
}

void IndigoService::exportBatchGridToFile(const QStringList &molfiles, const QUrl &fileUrl, const QString &format) {
    if (molfiles.isEmpty()) { emit renderFinished(false, "No structures to export."); return; }
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) { emit renderFinished(false, "Invalid file path."); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfiles, path, format]() {
        bool ok = false;
        QString error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoRendererInit(sid);
        try {
            int arr = indigoCreateArray();
            QList<int> loadedMols;
            int skipped = 0;
            QString firstSkipError;
            try {
                for (const QString &mf : molfiles) {
                    int mol = loadMoleculeTolerant(mf.toUtf8().constData());
                    if (mol >= 0) {
                        if (needs2dLayout(mol) && indigoLayout(mol) < 0) qWarning() << "Indigo: grid layout failed:" << indigoGetLastError();
                        indigoArrayAdd(arr, mol);
                        loadedMols.append(mol);
                    } else {
                        if (skipped++ == 0) firstSkipError = QString::fromUtf8(indigoGetLastError());
                    }
                }
            } catch (...) {
                for (int m : loadedMols) indigoFree(m);
                throw;
            }
            if (!loadedMols.isEmpty()) {
                int nColumns = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(loadedMols.size()))));
                indigoSetOption("render-output-format", format.toUtf8().constData());
                int res = indigoRenderGridToFile(arr, nullptr, nColumns, path.toUtf8().constData());
                if (res >= 0) {
                    ok = true;
                    if (skipped > 0) {
                        error = skipped == 1
                            ? QString("1 of %1 structures could not be read and was left out").arg(molfiles.size())
                            : QString("%1 of %2 structures could not be read and were left out").arg(skipped).arg(molfiles.size());
                        if (!firstSkipError.isEmpty()) error += QString(" (first error: %1)").arg(firstSkipError);
                        error += ".";
                    }
                } else {
                    error = QString::fromUtf8(indigoGetLastError());
                }
            } else {
                error = "No valid structures could be parsed from this batch.";
            }
            for (int m : loadedMols) indigoFree(m);
            indigoFree(arr);
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during batch grid export.";
        }
        indigoRendererDispose(sid);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [ok, error](IndigoService *s) { emit s->renderFinished(ok, error); });
    });
}

// The note for batch records that Indigo could not turn into a structure. It is added
// to any note already set (record limit, read error).
static QString skippedRecordsNote(int skipped, int read, const QString &firstError, const QString &other) {
    QString note = skipped == 1
        ? QString("1 of %1 records could not be read and was left out").arg(read)
        : QString("%1 of %2 records could not be read and were left out").arg(skipped).arg(read);
    if (!firstError.isEmpty()) note += QString(" (first error: %1)").arg(firstError);
    note += ".";
    return other.isEmpty() ? note : other + " " + note;
}

// Called on the GUI thread with the records a worker has read.
void IndigoService::finishBatch(const SdfBatch::Records &records, const QString &note) {
    m_parsedBatch = records;
    emit batchParsed(int(records.size()), note);
}

// Turns the record texts of an RDF, SMILES, CML or CDX file into a batch. `read` counts the records
// of the file that were reached, `skipped` those that gave no text; `note` is added to.
static SdfBatch::Records recordsFromTexts(const QStringList &texts, int read, int skipped,
                                          QString firstError, QString &note) {
    SdfBatch batch;
    batch.loadFromMolfileList(texts);
    if (firstError.isEmpty()) firstError = batch.firstSkipError();
    skipped += batch.skippedCount();
    if (skipped > 0) note = skippedRecordsNote(skipped, read, firstError, note);
    return batch.records();
}

void IndigoService::parseSdfBatch(const QString &sdfText) {
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, sdfText]() {
        QString note;
        SdfBatch::Records records;
        try {
            SdfBatch batch;
            if (!batch.loadFromSdfText(sdfText)) {
                note = "The file holds no SDF records.";
            } else if (batch.skippedCount() > 0) {
                note = skippedRecordsNote(batch.skippedCount(), batch.recordCount() + batch.skippedCount(),
                                          batch.firstSkipError(), QString());
            }
            records = batch.records();
        } catch (const std::exception &e) {
            note = QString::fromUtf8(e.what());
        } catch (...) {
            note = "Unknown exception while parsing SDF file.";
        }
        emitOnGuiThread(self, [records, note](IndigoService *s) { s->finishBatch(records, note); });
    });
}

void IndigoService::parseRdfBatch(const QUrl &fileUrl) {
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) { emit batchParsed(0, "Invalid file path."); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, path]() {
        QString error, firstSkipError;
        QStringList texts;
        int count = 0, skipped = 0;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int reader = indigoIterateRDFile(path.toUtf8().constData());
            if (reader >= 0) {
                int item = 0;
                const int limit = kBatchRecordLimit;
                while (count < limit && (item = indigoNext(reader)) > 0) {
                    bool isRxn = indigoCountReactants(item) >= 0;
                    const char* text = isRxn ? indigoRxnfile(item) : indigoMolfile(item);
                    if (!text) {
                        // Indigo reads a record only when it is used, so a bad one fails here.
                        if (skipped++ == 0) firstSkipError = QString::fromUtf8(indigoGetLastError());
                    }
                    // Copy immediately via QString::fromUtf8 - text is a pointer into an
                    // internal buffer invalidated by the next Indigo call (verified: this
                    // exact mistake produced "scanner: BufferScanner::read() error" when
                    // the copy was deferred past a subsequent Indigo call).
                    if (text) texts.append(QString::fromUtf8(text));
                    indigoFree(item);
                    count++;
                }
                // A negative handle is a read error, not the end of the file.
                if (item < 0) {
                    error = QString("Read error in RDF file after %1 record(s): %2")
                                .arg(count).arg(QString::fromUtf8(indigoGetLastError()));
                } else if (count >= limit) {
                    const int more = indigoHasNext(reader);
                    if (more < 0) {
                        error = QString("Read error in RDF file after %1 record(s): %2")
                                    .arg(count).arg(QString::fromUtf8(indigoGetLastError()));
                    } else if (more > 0) {
                        error = QString("This RDF file holds more than %1 records. Only the first %1 were loaded.").arg(limit);
                    }
                }
                indigoFree(reader);
            } else {
                error = QString("Failed to open RDF file: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception while parsing RDF file.";
        }
        indigoReleaseSessionId(sid);
        // Records read before a read error or the record limit are still returned;
        // the error text then travels with them as a note.
        const auto records = recordsFromTexts(texts, count, skipped, firstSkipError, error);
        emitOnGuiThread(self, [records, error](IndigoService *s) { s->finishBatch(records, error); });
    });
}

// Scales a drawn molecule about its centre so that its mean bond length is 1, the length
// indigoLayout gives. Indigo reads CDX at 30 points per unit, so a ChemDraw drawing with
// 14.4 point bonds would otherwise open at half size.
static void scaleToUnitBondLength(int mol) {
    struct Pos { int index; double x, y; };
    QList<Pos> pos;
    double cx = 0, cy = 0;
    const int atoms = indigoIterateAtoms(mol);
    int atom;
    while (atoms >= 0 && (atom = indigoNext(atoms)) > 0) {
        if (const float* xyz = indigoXYZ(atom)) {
            pos.append({indigoIndex(atom), xyz[0], xyz[1]});
            cx += xyz[0]; cy += xyz[1];
        }
        indigoFree(atom);
    }
    if (atoms >= 0) indigoFree(atoms);
    if (pos.size() < 2) return;
    cx /= pos.size(); cy /= pos.size();
    QHash<int, int> at;
    for (int i = 0; i < pos.size(); ++i) at.insert(pos[i].index, i);

    double sum = 0;
    int count = 0;
    const int bonds = indigoIterateBonds(mol);
    int bond;
    while (bonds >= 0 && (bond = indigoNext(bonds)) > 0) {
        const int source = indigoSource(bond), destination = indigoDestination(bond);
        const int i = source >= 0 ? at.value(indigoIndex(source), -1) : -1;
        const int j = destination >= 0 ? at.value(indigoIndex(destination), -1) : -1;
        if (i >= 0 && j >= 0) { sum += std::hypot(pos[i].x - pos[j].x, pos[i].y - pos[j].y); ++count; }
        if (source >= 0) indigoFree(source);
        if (destination >= 0) indigoFree(destination);
        indigoFree(bond);
    }
    if (bonds >= 0) indigoFree(bonds);
    const double mean = count > 0 ? sum / count : 0;
    if (mean < 1e-6 || std::abs(mean - 1.0) < 0.02) return;
    const double k = 1.0 / mean;
    for (const Pos& p : pos) {
        const int a = indigoGetAtom(mol, p.index);
        if (a < 0) continue;
        indigoSetXYZ(a, float(cx + (p.x - cx) * k), float(cy + (p.y - cy) * k), 0);
        indigoFree(a);
    }
}

void IndigoService::parseIndigoBatchFile(const QUrl &fileUrl, const QString &format) {
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) { emit batchParsed(0, "Invalid file path."); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, path, format]() {
        QString error, firstSkipError;
        QStringList texts;
        int count = 0, skipped = 0;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int reader = -1;
            QByteArray smiles;   // Indigo reads from it without a copy, so it outlives the reader
            int buffer = -1;
            if (format == "smiles") {
                // Indigo would take a byte-order mark for part of the first SMILES.
                QFile file(path);
                if (file.open(QIODevice::ReadOnly)) {
                    smiles = file.readAll();
                    if (smiles.startsWith("\xEF\xBB\xBF")) smiles.remove(0, 3);
                    buffer = indigoReadBuffer(smiles.constData(), int(smiles.size()));
                    if (buffer >= 0) reader = indigoIterateSmiles(buffer);
                } else {
                    error = file.errorString();
                }
            }
            else if (format == "cml") reader = indigoIterateCMLFile(path.toUtf8().constData());
            else if (format == "cdx") reader = indigoIterateCDXFile(path.toUtf8().constData());
            if (reader >= 0) {
                int item = 0;
                const int limit = kBatchRecordLimit;
                while (count < limit && (item = indigoNext(reader)) > 0) {
                    // SMILES (and some CDX/CML sources) carry no 2D coordinates - indigoLayout()
                    // must run before serializing, or every atom collapses onto (0,0) and the
                    // batch picker's thumbnail renders as a blank point (same bug class as the
                    // indigoExtractCommonScaffold collapse fixed earlier for scaffold detection).
                    // A CML or CDX molecule that was drawn keeps its drawing: layout runs only
                    // where there are no 2D coordinates to keep. A reaction is always laid
                    // out, because the canvas arranges its molecules again when it opens.
                    bool isRxn = indigoCountReactants(item) >= 0;
                    const bool layout = format == "smiles" || isRxn || needs2dLayout(item);
                    if (layout) {
                        if (indigoLayout(item) < 0) qWarning() << "Indigo: batch record layout failed:" << indigoGetLastError();
                    } else {
                        scaleToUnitBondLength(item);
                    }
                    const char* text = isRxn ? indigoRxnfile(item) : indigoMolfile(item);
                    if (!text) {
                        if (skipped++ == 0) firstSkipError = QString::fromUtf8(indigoGetLastError());
                    }
                    if (text) texts.append(QString::fromUtf8(text));
                    indigoFree(item);
                    count++;
                }
                // A negative handle is a read error, not the end of the file.
                if (item < 0) {
                    error = QString("Read error in %1 file after %2 record(s): %3")
                                .arg(format).arg(count).arg(QString::fromUtf8(indigoGetLastError()));
                } else if (count >= limit) {
                    const int more = indigoHasNext(reader);
                    if (more < 0) {
                        error = QString("Read error in %1 file after %2 record(s): %3")
                                    .arg(format).arg(count).arg(QString::fromUtf8(indigoGetLastError()));
                    } else if (more > 0) {
                        error = QString("This %1 file holds more than %2 records. Only the first %2 were loaded.")
                                    .arg(format).arg(limit);
                    }
                }
                indigoFree(reader);
                if (buffer >= 0) indigoFree(buffer);
            } else {
                error = QString("Failed to open %1 file: %2")
                            .arg(format, error.isEmpty() ? QString::fromUtf8(indigoGetLastError()) : error);
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception while parsing batch file.";
        }
        indigoReleaseSessionId(sid);
        // As in parseRdfBatch: partial results are returned with the error text as a note.
        const auto records = recordsFromTexts(texts, count, skipped, firstSkipError, error);
        emitOnGuiThread(self, [records, error](IndigoService *s) { s->finishBatch(records, error); });
    });
}

void IndigoService::exportBatchToFile(const QStringList &molfiles, const QUrl &fileUrl, const QString &format,
                                      const QString &propsJson) {
    if (molfiles.isEmpty()) { emit renderFinished(false, "No structures to export."); return; }
    QString path = fileUrl.toLocalFile();
    if (path.isEmpty()) { emit renderFinished(false, "Invalid file path."); return; }
    // SDF data fields are written only when there is one entry per record.
    QJsonArray props = QJsonDocument::fromJson(propsJson.toUtf8()).array();
    if (format != "sdf" || props.size() != molfiles.size()) props = QJsonArray();
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfiles, path, format, props]() {
        bool ok = false;
        QString error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        int buffer = -1;
        try {
            buffer = indigoWriteBuffer();
            int saver = buffer >= 0 ? indigoCreateSaver(buffer, format.toUtf8().constData()) : -1;
            if (saver >= 0) {
                int written = 0;
                int recordNum = 0;
                for (const QString &mf : molfiles) {
                    recordNum++;
                    bool isRxn = isReactionFormat(mf);
                    int obj = isRxn ? loadReactionTolerant(mf.toUtf8().constData())
                                    : loadMoleculeTolerant(mf.toUtf8().constData());
                    if (obj >= 0) {
                        // A blank molecule-name header line makes chem-core.js's own
                        // MolSerializer.deserialize() reject the record on read-back
                        // (badHeaderRecover defaults to false) - always give every
                        // record a real name before writing so exported files stay
                        // fully round-trippable by this app's own SDF/RDF reader.
                        const char* existingName = indigoName(obj);
                        if (!existingName || existingName[0] == '\0') {
                            indigoSetName(obj, QString("Record %1").arg(recordNum).toUtf8().constData());
                        }
                        if (!props.isEmpty()) {
                            const QJsonObject fields = props.at(recordNum - 1).toObject();
                            for (auto it = fields.constBegin(); it != fields.constEnd(); ++it) {
                                if (it.key().isEmpty()) continue;
                                indigoSetProperty(obj, it.key().toUtf8().constData(),
                                                  it.value().toString().toUtf8().constData());
                            }
                        }
                        if (indigoAppend(saver, obj) >= 0) written++;
                        indigoFree(obj);
                    }
                }
                indigoClose(saver);
                indigoFree(saver);
                char *raw = nullptr;
                int size = 0;
                if (written == 0) {
                    error = "No valid structures could be written.";
                } else if (indigoToBuffer(buffer, &raw, &size) < 0) {
                    error = QString::fromUtf8(indigoGetLastError());
                } else {
                    QSaveFile out(path);
                    if (out.open(QIODevice::WriteOnly) && out.write(raw, size) == size && out.commit()) {
                        ok = true;
                        // Success with a message: the file was written, but not every record.
                        if (written < molfiles.size())
                            error = QString("%1 of %2 records were written; %3 could not be read and were skipped.")
                                        .arg(written).arg(molfiles.size()).arg(molfiles.size() - written);
                    } else {
                        error = QString("Failed to write %1: %2").arg(path, out.errorString());
                    }
                }
            } else {
                error = QString("Failed to create %1 saver: %2").arg(format, QString::fromUtf8(indigoGetLastError()));
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during batch export.";
        }
        if (buffer >= 0) indigoFree(buffer);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [ok, error](IndigoService *s) { emit s->renderFinished(ok, error); });
    });
}
