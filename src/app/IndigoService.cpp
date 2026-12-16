#include "IndigoServiceInternal.h"
#include <QClipboard>
#include <QDebug>
#include <QGuiApplication>
#include <QtConcurrent>
#include "indigo-inchi.h"

IndigoService::IndigoService(QObject *parent) : QObject(parent) {
    m_sessionId = indigoAllocSessionId();
}

IndigoService::~IndigoService() {
    indigoSetSessionId(m_sessionId);
    indigoFreeAllObjects();
    indigoReleaseSessionId(m_sessionId);
}

void IndigoService::layout(const QString &molfile) {
    if (molfile.isEmpty()) {
        emit layoutFinished("", "");
        return;
    }
    
    QPointer<IndigoService> self = this;
    
    (void)QtConcurrent::run([self, molfile]() {
        QString resultMol = molfile;
        QString errorMsg;
        unsigned long long threadSessionId = indigoAllocSessionId();
        
        try {
            indigoSetSessionId(threadSessionId);
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                const QPointF oldCenter = indigoCentroid(mol, isRxn);
                if (indigoLayout(mol) >= 0) {
                    const QPointF newCenter = indigoCentroid(mol, isRxn);
                    indigoShiftAll(mol, isRxn, oldCenter.x() - newCenter.x(), oldCenter.y() - newCenter.y());
                    const char* result = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (result) {
                        resultMol = QString::fromUtf8(result);
                    } else {
                        resultMol = "";
                        errorMsg = QString::fromUtf8(indigoGetLastError());
                    }
                } else {
                    qWarning() << "Indigo: Layout failed:" << indigoGetLastError();
                    resultMol = "";
                    errorMsg = QString("Layout failed: %1").arg(indigoGetLastError());
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: Failed to load molecule for layout:" << indigoGetLastError();
                resultMol = "";
                errorMsg = QString("Failed to load molecule for layout: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception& e) {
            qWarning() << "Indigo C++ Exception in layout:" << e.what();
            resultMol = "";
            errorMsg = QString::fromUtf8(e.what());
        } catch (...) {
            qWarning() << "Indigo C++ Unknown Exception in layout";
            resultMol = "";
            errorMsg = "Unknown exception in layout";
        }
        
        indigoReleaseSessionId(threadSessionId);
        
        emitOnGuiThread(self, [resultMol, errorMsg](IndigoService *s) { emit s->layoutFinished(resultMol, errorMsg); });
    });
}

void IndigoService::clean2d(const QString &molfile) {
    if (molfile.isEmpty()) {
        emit clean2dFinished("");
        return;
    }
    
    QPointer<IndigoService> self = this;
    
    (void)QtConcurrent::run([self, molfile]() {
        QString resultMol;  // empty on failure so the UI reports it
        unsigned long long threadSessionId = indigoAllocSessionId();
        
        try {
            indigoSetSessionId(threadSessionId);
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                const QPointF oldCenter = indigoCentroid(mol, isRxn);
                if (indigoClean2d(mol) >= 0) {
                    const QPointF newCenter = indigoCentroid(mol, isRxn);
                    indigoShiftAll(mol, isRxn, oldCenter.x() - newCenter.x(), oldCenter.y() - newCenter.y());
                    const char* result = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (result) {
                        resultMol = QString::fromUtf8(result);
                    }
                } else {
                    qWarning() << "Indigo: Clean2D failed:" << indigoGetLastError();
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: Failed to load molecule for clean2d:" << indigoGetLastError();
            }
        } catch (const std::exception& e) {
            qWarning() << "Indigo C++ Exception in clean2d:" << e.what();
        } catch (...) {
            qWarning() << "Indigo C++ Unknown Exception in clean2d";
        }
        
        indigoReleaseSessionId(threadSessionId);
        
        emitOnGuiThread(self, [resultMol](IndigoService *s) { emit s->clean2dFinished(resultMol); });
    });
}

void IndigoService::aromatize(const QString &molfile) {
    if (molfile.isEmpty()) {
        emit aromatizeFinished("");
        return;
    }

    QPointer<IndigoService> self = this;

    (void)QtConcurrent::run([self, molfile]() {
        QString resultMol;  // empty on failure so the UI reports it
        unsigned long long threadSessionId = indigoAllocSessionId();

        try {
            indigoSetSessionId(threadSessionId);
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                int ret = indigoAromatize(mol);
                if (ret < 0) {
                    qWarning() << "Indigo: Aromatize failed:" << indigoGetLastError();
                } else {
                    const char* result = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (result) resultMol = QString::fromUtf8(result);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: Failed to load molecule for aromatize:" << indigoGetLastError();
            }
        } catch (const std::exception& e) {
            qWarning() << "Indigo C++ exception in aromatize:" << e.what();
        } catch (...) {
            qWarning() << "Indigo unknown C++ exception in aromatize";
        }

        indigoReleaseSessionId(threadSessionId);

        emitOnGuiThread(self, [resultMol](IndigoService *s) { emit s->aromatizeFinished(resultMol); });
    });
}

void IndigoService::smiles(const QString &molfile) {
    if (molfile.isEmpty()) {
        emit smilesFinished("");
        return;
    }

    QPointer<IndigoService> self = this;

    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long threadSessionId = indigoAllocSessionId();

        try {
            indigoSetSessionId(threadSessionId);
            const QString clean = isReactionFormat(molfile) ? molfile : sanitizeMolfileForAnalysis(molfile);
            int mol = isReactionFormat(clean) ? loadReactionTolerant(clean.toUtf8().constData())
                                              : loadMoleculeTolerant(clean.toUtf8().constData());
            if (mol >= 0) {
                // indigoSmiles produces reaction SMILES ("reactants>>products") natively
                // when given a reaction handle — no output-format switch needed here.
                const char* s = indigoSmiles(mol);
                result = s ? QString::fromUtf8(s) : "";
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: Failed to load molecule for SMILES:" << indigoGetLastError();
            }
        } catch (const std::exception& e) {
            qWarning() << "Indigo C++ exception in smiles:" << e.what();
        } catch (...) {
            qWarning() << "Indigo unknown C++ exception in smiles";
        }

        indigoReleaseSessionId(threadSessionId);

        emitOnGuiThread(self, [result](IndigoService *s) { emit s->smilesFinished(result); });
    });
}

void IndigoService::dearomatize(const QString &molfile) {
    if (molfile.isEmpty()) { emit dearomatizeFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;  // empty on failure so the UI reports it
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                if (indigoDearomatize(mol) < 0) {
                    qWarning() << "Indigo: dearomatize failed:" << indigoGetLastError();
                } else {
                    const char* mf = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (mf) result = QString::fromUtf8(mf);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: dearomatize load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->dearomatizeFinished(result); });
    });
}

void IndigoService::unfoldHydrogens(const QString &molfile) {
    if (molfile.isEmpty()) { emit unfoldHydrogensFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;  // empty on failure so the UI reports it
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                if (indigoUnfoldHydrogens(mol) < 0) {
                    qWarning() << "Indigo: unfoldHydrogens failed:" << indigoGetLastError();
                } else {
                    const char* mf = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (mf) result = QString::fromUtf8(mf);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: unfoldHydrogens load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->unfoldHydrogensFinished(result); });
    });
}

void IndigoService::foldHydrogens(const QString &molfile) {
    if (molfile.isEmpty()) { emit foldHydrogensFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;  // empty on failure so the UI reports it
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                if (indigoFoldHydrogens(mol) < 0) {
                    qWarning() << "Indigo: foldHydrogens failed:" << indigoGetLastError();
                } else {
                    const char* mf = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (mf) result = QString::fromUtf8(mf);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: foldHydrogens load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->foldHydrogensFinished(result); });
    });
}

void IndigoService::canonicalSmiles(const QString &molfile) {
    if (molfile.isEmpty()) { emit canonicalSmilesFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const QString clean = isReactionFormat(molfile) ? molfile : sanitizeMolfileForAnalysis(molfile);
            int mol = isReactionFormat(clean) ? loadReactionTolerant(clean.toUtf8().constData())
                                              : loadMoleculeTolerant(clean.toUtf8().constData());
            if (mol >= 0) {
                // Reaction-aware, same as indigoSmiles above.
                const char* smi = indigoCanonicalSmiles(mol);
                if (smi) result = QString::fromUtf8(smi);
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: canonicalSmiles load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->canonicalSmilesFinished(result); });
    });
}

void IndigoService::inchi(const QString &molfile) {
    // InChI has no reaction form (unlike SMILES's native "reactants>>products"),
    // so reactions are guarded out the same way checkStructure guards them below.
    if (molfile.isEmpty() || isReactionFormat(molfile)) { emit inchiFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoInchiInit(sid);
        try {
            const QString clean = sanitizeMolfileForAnalysis(molfile);
            int mol = loadMoleculeTolerant(clean.toUtf8().constData());
            if (mol >= 0) {
                const char* inchiStr = indigoInchiGetInchi(mol);
                if (inchiStr) result = QString::fromUtf8(inchiStr);
                else qWarning() << "Indigo: InChI generation failed:" << indigoInchiGetWarning();
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: Failed to load molecule for InChI:" << indigoGetLastError();
            }
        } catch (const std::exception& e) {
            qWarning() << "Indigo C++ exception in inchi:" << e.what();
        } catch (...) {
            qWarning() << "Indigo unknown C++ exception in inchi";
        }
        indigoInchiDispose(sid);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->inchiFinished(result); });
    });
}

void IndigoService::inchiKey(const QString &molfile) {
    // InChIKey is a hash of the InChI string, not of the molecule directly --
    // computes the InChI first, then keys it, in one round trip.
    if (molfile.isEmpty() || isReactionFormat(molfile)) { emit inchiKeyFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoInchiInit(sid);
        try {
            const QString clean = sanitizeMolfileForAnalysis(molfile);
            int mol = loadMoleculeTolerant(clean.toUtf8().constData());
            if (mol >= 0) {
                const char* inchiStr = indigoInchiGetInchi(mol);
                // Must copy before the next Indigo call: indigoInchiGetInchi's
                // return value points into a buffer indigoInchiGetInchiKey
                // itself reuses/overwrites, so passing the raw pointer straight
                // through as its argument reads already-clobbered memory and
                // silently returns null (confirmed via a standalone repro).
                QString inchiCopy = inchiStr ? QString::fromUtf8(inchiStr) : QString();
                if (!inchiCopy.isEmpty()) {
                    const char* key = indigoInchiGetInchiKey(inchiCopy.toUtf8().constData());
                    if (key) result = QString::fromUtf8(key);
                    else qWarning() << "Indigo: InChIKey generation failed:" << indigoInchiGetWarning();
                } else {
                    qWarning() << "Indigo: InChI generation (for key) failed:" << indigoInchiGetWarning();
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: Failed to load molecule for InChIKey:" << indigoGetLastError();
            }
        } catch (const std::exception& e) {
            qWarning() << "Indigo C++ exception in inchiKey:" << e.what();
        } catch (...) {
            qWarning() << "Indigo unknown C++ exception in inchiKey";
        }
        indigoInchiDispose(sid);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->inchiKeyFinished(result); });
    });
}

void IndigoService::hash(const QString &molfile) {
    if (molfile.isEmpty()) { emit hashFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            bool isRxn = isReactionFormat(molfile);
            const QString clean = isRxn ? molfile : sanitizeMolfileForAnalysis(molfile);
            int obj = isRxn ? loadReactionTolerant(clean.toUtf8().constData())
                            : loadMoleculeTolerant(clean.toUtf8().constData());
            if (obj >= 0) {
                int64_t h = indigoHash(obj);
                // Negative means Indigo failed; do not show it as a hash.
                if (h >= 0) result = QString::number(h);
                else qWarning() << "Indigo: hash failed:" << indigoGetLastError();
                indigoFree(obj);
            } else {
                qWarning() << "Indigo: hash load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->hashFinished(result); });
    });
}

void IndigoService::similarity(const QString &molfile, const QString &refSmiles) {
    if (molfile.isEmpty() || refSmiles.isEmpty() || isReactionFormat(molfile)) {
        emit similarityFinished("");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, refSmiles]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const QString clean = sanitizeMolfileForAnalysis(molfile);
            int mol = loadMoleculeTolerant(clean.toUtf8().constData());
            int ref = loadMoleculeTolerant(refSmiles.toUtf8().constData());
            if (mol >= 0 && ref >= 0) {
                // Both structures must be aromatized before comparing - the similarity
                // fingerprint is sensitive to Kekule-vs-aromatic bond representation, and the
                // two sides here almost never agree on that by default: the canvas structure
                // arrives via a molfile (drawn bonds, typically Kekule), while a user-pasted
                // reference SMILES is very commonly aromatic notation (e.g. "c1ccccc1" from
                // PubChem/ChemDraw). Verified empirically: without this, comparing benzene
                // against itself (aromatic reference) scored 0.0769, not ~1.0; with it, 1.0000.
                if (indigoAromatize(mol) < 0) qWarning() << "Indigo: similarity aromatize(mol) failed:" << indigoGetLastError();
                if (indigoAromatize(ref) < 0) qWarning() << "Indigo: similarity aromatize(ref) failed:" << indigoGetLastError();
                float sim = indigoSimilarity(mol, ref, "tanimoto");
                // Negative means Indigo failed; do not show it as a score.
                if (sim >= 0) result = QString::number(sim, 'f', 4);
                else qWarning() << "Indigo: similarity failed:" << indigoGetLastError();
            } else {
                qWarning() << "Indigo: similarity load failed:" << indigoGetLastError();
            }
            if (mol >= 0) indigoFree(mol);
            if (ref >= 0) indigoFree(ref);
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->similarityFinished(result); });
    });
}

void IndigoService::massComposition(const QString &molfile) {
    if (molfile.isEmpty() || isReactionFormat(molfile)) { emit massCompositionFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int mol = loadMoleculeTolerant(sanitizeMolfileForAnalysis(molfile).toUtf8().constData());
            if (mol >= 0) {
                const char* mc = indigoMassComposition(mol);
                if (mc) result = QString::fromUtf8(mc);
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: massComposition load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->massCompositionFinished(result); });
    });
}

void IndigoService::pkaValues(const QString &molfile) {
    if (molfile.isEmpty() || isReactionFormat(molfile)) { emit pkaValuesFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int mol = loadMoleculeTolerant(sanitizeMolfileForAnalysis(molfile).toUtf8().constData());
            if (mol >= 0) {
                if (hasIonisableGroup(mol)) {
                    const char* pv = indigoPkaValues(mol);
                    if (pv) result = QString::fromUtf8(pv);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: pkaValues load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->pkaValuesFinished(result); });
    });
}

void IndigoService::autoMapReaction(const QString &molfile) {
    if (molfile.isEmpty()) { emit reactionMappingFinished("", "No structure to map."); return; }
    if (!isReactionFormat(molfile)) {
        emit reactionMappingFinished("", "Atom mapping is for reactions only - the active document is a plain molecule.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int rx = loadReactionTolerant(molfile.toUtf8().constData());
            if (rx >= 0) {
                if (indigoAutomap(rx, "discard") >= 0) {
                    const char* rf = indigoRxnfile(rx);
                    if (rf) result = QString::fromUtf8(rf);
                    else error = QString::fromUtf8(indigoGetLastError());
                } else {
                    error = QString("Auto-mapping failed: %1").arg(indigoGetLastError());
                }
                indigoFree(rx);
            } else {
                error = QString("Failed to load reaction: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during atom mapping.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, error](IndigoService *s) { emit s->reactionMappingFinished(result, error); });
    });
}

void IndigoService::clearReactionMapping(const QString &molfile) {
    if (molfile.isEmpty()) { emit reactionMappingFinished("", "No structure to clear mapping from."); return; }
    if (!isReactionFormat(molfile)) {
        emit reactionMappingFinished("", "Atom mapping is for reactions only - the active document is a plain molecule.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int rx = loadReactionTolerant(molfile.toUtf8().constData());
            if (rx >= 0) {
                if (indigoClearAAM(rx) >= 0) {
                    const char* rf = indigoRxnfile(rx);
                    if (rf) result = QString::fromUtf8(rf);
                    else error = QString::fromUtf8(indigoGetLastError());
                } else {
                    error = QString("Clear mapping failed: %1").arg(indigoGetLastError());
                }
                indigoFree(rx);
            } else {
                error = QString("Failed to load reaction: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception clearing atom mapping.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, error](IndigoService *s) { emit s->reactionMappingFinished(result, error); });
    });
}

void IndigoService::correctReactingCenters(const QString &molfile) {
    if (molfile.isEmpty()) { emit reactionMappingFinished("", "No structure to analyze."); return; }
    if (!isReactionFormat(molfile)) {
        emit reactionMappingFinished("", "Reacting centers are for reactions only - the active document is a plain molecule.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int rx = loadReactionTolerant(molfile.toUtf8().constData());
            if (rx >= 0) {
                if (indigoCorrectReactingCenters(rx) >= 0) {
                    const char* rf = indigoRxnfile(rx);
                    if (rf) result = QString::fromUtf8(rf);
                    else error = QString::fromUtf8(indigoGetLastError());
                } else {
                    error = QString("Reacting-center correction failed: %1").arg(indigoGetLastError());
                }
                indigoFree(rx);
            } else {
                error = QString("Failed to load reaction: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during reacting-center correction.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, error](IndigoService *s) { emit s->reactionMappingFinished(result, error); });
    });
}

void IndigoService::normalize(const QString &molfile) {
    if (molfile.isEmpty()) { emit normalizeFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;  // empty on failure so the UI reports it
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                if (indigoNormalize(mol, "") < 0) {
                    qWarning() << "Indigo: normalize failed:" << indigoGetLastError();
                } else {
                    const char* mf = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (mf) result = QString::fromUtf8(mf);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: normalize load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->normalizeFinished(result); });
    });
}

void IndigoService::standardize(const QString &molfile) {
    if (molfile.isEmpty()) { emit standardizeFinished(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;  // empty on failure so the UI reports it
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const bool isRxn = isReactionFormat(molfile);
            int mol = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (mol >= 0) {
                if (indigoStandardize(mol) < 0) {
                    qWarning() << "Indigo: standardize failed:" << indigoGetLastError();
                } else {
                    const char* mf = isRxn ? indigoRxnfile(mol) : indigoMolfile(mol);
                    if (mf) result = QString::fromUtf8(mf);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: standardize load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->standardizeFinished(result); });
    });
}

void IndigoService::ionizeAtPh(const QString &molfile, double pH) {
    if (molfile.isEmpty()) { emit ionizeFinished("", "No structure to ionize."); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, pH]() {
        QString result, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const bool isRxn = isReactionFormat(molfile);
            int obj = isRxn ? loadReactionTolerant(molfile.toUtf8().constData())
                            : loadMoleculeTolerant(molfile.toUtf8().constData());
            if (obj >= 0) {
                if (indigoIonize(obj, static_cast<float>(pH), 1.0f) >= 0) {
                    const char* out = isRxn ? indigoRxnfile(obj) : indigoMolfile(obj);
                    if (out) result = QString::fromUtf8(out);
                    else error = QString::fromUtf8(indigoGetLastError());
                } else {
                    error = QString("Ionization failed: %1").arg(indigoGetLastError());
                }
                indigoFree(obj);
            } else {
                error = QString("Failed to load structure: %1").arg(indigoGetLastError());
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during ionization.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, error](IndigoService *s) { emit s->ionizeFinished(result, error); });
    });
}

void IndigoService::copyToClipboard(const QString &text) {
    QGuiApplication::clipboard()->setText(text);
}

