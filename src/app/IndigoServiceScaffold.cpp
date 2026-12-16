#include "IndigoServiceInternal.h"
#include <QDebug>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QtConcurrent>

void IndigoService::findCommonScaffold(const QStringList &molfiles) {
    if (molfiles.size() < 2) {
        emit commonScaffoldFinished("", "Need at least 2 structures to find a common scaffold.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfiles]() {
        QString result, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int arr = indigoCreateArray();
            QList<int> loadedMols;
            for (const QString &mf : molfiles) {
                int mol = loadMoleculeTolerant(mf.toUtf8().constData());
                if (mol >= 0) {
                    if (indigoAromatize(mol) < 0) qWarning() << "Indigo: findCommonScaffold aromatize failed:" << indigoGetLastError();
                    indigoArrayAdd(arr, mol);
                    loadedMols.append(mol);
                }
            }
            if (loadedMols.size() >= 2) {
                int scaffold = indigoExtractCommonScaffold(arr, "");
                if (scaffold > 0) {
                    // indigoExtractCommonScaffold never assigns 2D coordinates on its own -
                    // without an explicit layout, every atom lands at (0,0,0) and the result
                    // renders as a single collapsed point. Verified empirically.
                    if (indigoLayout(scaffold) < 0) qWarning() << "Indigo: findCommonScaffold layout failed:" << indigoGetLastError();
                    const char* mf = indigoMolfile(scaffold);
                    if (mf) result = QString::fromUtf8(mf);
                    else error = QString::fromUtf8(indigoGetLastError());
                    indigoFree(scaffold);
                } else {
                    error = "No common scaffold found across these structures.";
                }
            } else {
                error = "Fewer than 2 structures could be parsed.";
            }
            for (int m : loadedMols) indigoFree(m);
            indigoFree(arr);
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during scaffold extraction.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, error](IndigoService *s) { emit s->commonScaffoldFinished(result, error); });
    });
}

void IndigoService::decomposeToRGroups(const QStringList &molfiles) {
    if (molfiles.size() < 2) {
        emit rgroupDecompositionFinished("", "Need at least 2 structures to decompose.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfiles]() {
        QString result, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int arr = indigoCreateArray();
            QList<int> loadedMols;
            for (const QString &mf : molfiles) {
                int mol = loadMoleculeTolerant(mf.toUtf8().constData());
                if (mol >= 0) {
                    // Same aromatize-before-matching fix as findCommonScaffold/similarity().
                    if (indigoAromatize(mol) < 0) qWarning() << "Indigo: decomposeToRGroups aromatize failed:" << indigoGetLastError();
                    indigoArrayAdd(arr, mol);
                    loadedMols.append(mol);
                }
            }
            if (loadedMols.size() >= 2) {
                int scaffold = indigoExtractCommonScaffold(arr, "");
                if (scaffold > 0) {
                    int decomp = indigoDecomposeMolecules(scaffold, arr);
                    if (decomp >= 0) {
                        int scaffoldWithRSites = indigoDecomposedMoleculeScaffold(decomp);
                        if (scaffoldWithRSites >= 0) {
                            const char* mf = indigoMolfile(scaffoldWithRSites);
                            if (mf) result = QString::fromUtf8(mf);
                            else error = QString::fromUtf8(indigoGetLastError());
                            indigoFree(scaffoldWithRSites);
                        } else {
                            error = QString::fromUtf8(indigoGetLastError());
                        }
                        indigoFree(decomp);
                    } else {
                        error = QString("Decomposition failed: %1").arg(indigoGetLastError());
                    }
                    indigoFree(scaffold);
                } else {
                    error = "No common scaffold found - cannot decompose without one.";
                }
            } else {
                error = "Fewer than 2 structures could be parsed.";
            }
            for (int m : loadedMols) indigoFree(m);
            indigoFree(arr);
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during R-group decomposition.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, error](IndigoService *s) { emit s->rgroupDecompositionFinished(result, error); });
    });
}

void IndigoService::decomposeToRGroupsPerMolecule(const QStringList &molfiles, const QStringList &labels) {
    if (molfiles.size() < 2) {
        emit rgroupPerMoleculeDecompositionFinished("", "Need at least 2 structures to decompose.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfiles, labels]() {
        QString resultsJson, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int arr = indigoCreateArray();
            QList<int> loadedMols;
            QList<int> origIndex;  // position in molfiles of each loaded molecule
            for (int fi = 0; fi < molfiles.size(); ++fi) {
                const QString &mf = molfiles[fi];
                int mol = loadMoleculeTolerant(mf.toUtf8().constData());
                if (mol >= 0) {
                    if (indigoAromatize(mol) < 0) qWarning() << "Indigo: decomposeToRGroupsPerMolecule aromatize failed:" << indigoGetLastError();
                    indigoArrayAdd(arr, mol);
                    loadedMols.append(mol);
                    origIndex.append(fi);
                }
            }
            if (loadedMols.size() >= 2) {
                int scaffold = indigoExtractCommonScaffold(arr, "");
                if (scaffold > 0) {
                    int decomp = indigoDecomposeMolecules(scaffold, arr);
                    if (decomp >= 0) {
                        indigoSetOption("molfile-saving-mode", "3000");
                        int iter = indigoIterateDecomposedMolecules(decomp);
                        if (iter >= 0) {
                            QJsonArray resultsArray;
                            int idx = 0;
                            while (indigoHasNext(iter)) {
                                int item = indigoNext(iter);
                                if (item < 0) break;
                                int withR = indigoDecomposedMoleculeWithRGroups(item);
                                if (withR > 0) {
                                    if (indigoLayout(withR) < 0) qWarning() << "Indigo: R-group layout failed:" << indigoGetLastError();
                                    const char* mf = indigoMolfile(withR);
                                    if (mf) {
                                        QJsonObject obj;
                                        const int orig = idx < origIndex.size() ? origIndex[idx] : idx;
                                        obj["index"] = orig;
                                        obj["label"] = (orig < labels.size() && !labels[orig].isEmpty()) ? labels[orig] : QString("Record %1").arg(orig + 1);
                                        obj["molfile"] = QString::fromUtf8(mf);
                                        resultsArray.append(obj);
                                    } else {
                                        qWarning() << "Indigo: decomposeToRGroupsPerMolecule molfile null for item" << idx << ":" << indigoGetLastError();
                                    }
                                    indigoFree(withR);
                                } else {
                                    qWarning() << "Indigo: decomposeToRGroupsPerMolecule withRGroups failed for item" << idx << ":" << indigoGetLastError();
                                }
                                indigoFree(item);
                                idx++;
                            }
                            indigoFree(iter);
                            resultsJson = QString::fromUtf8(QJsonDocument(resultsArray).toJson(QJsonDocument::Compact));
                        } else {
                            error = QString("Failed to iterate decomposed molecules: %1").arg(indigoGetLastError());
                        }
                        indigoSetOption("molfile-saving-mode", "auto");
                        indigoFree(decomp);
                    } else {
                        error = QString("Decomposition failed: %1").arg(indigoGetLastError());
                    }
                    indigoFree(scaffold);
                } else {
                    error = "No common scaffold found - cannot decompose without one.";
                }
            } else {
                error = "Fewer than 2 structures could be parsed.";
            }
            for (int m : loadedMols) indigoFree(m);
            indigoFree(arr);
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during R-group decomposition.";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [resultsJson, error](IndigoService *s) { emit s->rgroupPerMoleculeDecompositionFinished(resultsJson, error); });
    });
}

void IndigoService::rankBySimilarity(const QString &refMolfile, const QStringList &molfiles) {
    if (refMolfile.isEmpty() || molfiles.isEmpty()) {
        emit similarityRankFinished("", "Need an active structure and at least one candidate to rank.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, refMolfile, molfiles]() {
        QString error;
        QJsonArray results;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int ref = loadMoleculeTolerant(refMolfile.toUtf8().constData());
            if (ref >= 0) {
                // Same aromatize-before-compare fix as similarity() - verified there that
                // comparing benzene to itself scores 0.0769 without it, 1.0000 with it.
                if (indigoAromatize(ref) < 0) qWarning() << "Indigo: rankBySimilarity aromatize(ref) failed:" << indigoGetLastError();
                for (int i = 0; i < molfiles.size(); ++i) {
                    int mol = loadMoleculeTolerant(molfiles[i].toUtf8().constData());
                    if (mol >= 0) {
                        if (indigoAromatize(mol) < 0) qWarning() << "Indigo: rankBySimilarity aromatize(mol) failed:" << indigoGetLastError();
                        float sim = indigoSimilarity(ref, mol, "tanimoto");
                        // Negative means Indigo failed; leave the record out of the ranking.
                        if (sim >= 0) {
                            QJsonObject o;
                            o["index"] = i;
                            o["score"] = sim;
                            results.append(o);
                        } else {
                            qWarning() << "Indigo: rankBySimilarity failed for record" << i << ":" << indigoGetLastError();
                        }
                        indigoFree(mol);
                    }
                }
                indigoFree(ref);
            } else {
                error = "Could not parse the active structure.";
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during similarity ranking.";
        }
        indigoReleaseSessionId(sid);
        QString json;
        if (error.isEmpty()) json = QString::fromUtf8(QJsonDocument(results).toJson(QJsonDocument::Compact));
        emitOnGuiThread(self, [json, error](IndigoService *s) { emit s->similarityRankFinished(json, error); });
    });
}

void IndigoService::alignBatchToScaffold(const QStringList &molfiles) {
    if (molfiles.size() < 2) {
        emit batchAlignFinished("", "Need at least 2 structures to align to a common scaffold.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfiles]() {
        QString error;
        QJsonArray results;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int arr = indigoCreateArray();
            QList<int> loadedMols;
            for (const QString &mf : molfiles) {
                int mol = loadMoleculeTolerant(mf.toUtf8().constData());
                if (mol >= 0) {
                    if (indigoAromatize(mol) < 0) qWarning() << "Indigo: alignBatchToScaffold aromatize failed:" << indigoGetLastError();
                    indigoArrayAdd(arr, mol);
                    loadedMols.append(mol);
                } else {
                    loadedMols.append(-1);
                }
            }
            int validCount = 0;
            for (int m : loadedMols) {
                if (m >= 0) validCount++;
            }
            if (validCount >= 2) {
                int scaffold = indigoExtractCommonScaffold(arr, "");
                if (scaffold > 0) {
                    if (indigoLayout(scaffold) < 0) qWarning() << "Indigo: alignBatchToScaffold scaffold layout failed:" << indigoGetLastError();
                    QVector<float> scaffXYZ;
                    QVector<int> scaffAtoms;
                    int satoms = indigoIterateAtoms(scaffold);
                    if (satoms >= 0) {
                        int sa;
                        while ((sa = indigoNext(satoms)) > 0) {
                            float* xyz = indigoXYZ(sa);
                            if (!xyz) { indigoFree(sa); continue; }
                            scaffXYZ << xyz[0] << xyz[1] << xyz[2];
                            scaffAtoms << sa;
                        }
                        indigoFree(satoms);
                    }

                    for (int i = 0; i < molfiles.size(); ++i) {
                        int mol = loadedMols[i];
                        if (mol >= 0) {
                            int matcher = indigoSubstructureMatcher(mol, "");
                            int match = matcher >= 0 ? indigoMatch(matcher, scaffold) : -1;
                            QVector<int> atomIds;
                            QVector<float> desired;
                            if (match > 0) {
                                for (int j = 0; j < scaffAtoms.size(); ++j) {
                                    int mapped = indigoMapAtom(match, scaffAtoms[j]);
                                    if (mapped > 0) {
                                        atomIds << indigoIndex(mapped);
                                        desired << scaffXYZ[j*3] << scaffXYZ[j*3+1] << scaffXYZ[j*3+2];
                                        indigoFree(mapped);
                                    }
                                }
                                indigoFree(match);
                            }
                            if (matcher >= 0) indigoFree(matcher);

                            if (!atomIds.isEmpty()) {
                                if (indigoAlignAtoms(mol, atomIds.size(), atomIds.data(), desired.data()) < 0)
                                    qWarning() << "Indigo: alignBatchToScaffold align failed for record" << i << ":" << indigoGetLastError();
                            }
                            // Aromatized only for matching: write Kekule bonds back, not bond type 4.
                            if (indigoDearomatize(mol) < 0) qWarning() << "Indigo: alignBatchToScaffold dearomatize failed for record" << i;
                            const char* mf = indigoMolfile(mol);
                            results.append(mf ? QString::fromUtf8(mf) : molfiles[i]);
                        } else {
                            results.append(molfiles[i]);
                        }
                    }
                    for (int sa : scaffAtoms) indigoFree(sa);
                    indigoFree(scaffold);
                } else {
                    error = "No common scaffold found - cannot align without one.";
                }
            } else {
                error = "Fewer than 2 structures could be parsed.";
            }
            for (int m : loadedMols) {
                if (m >= 0) indigoFree(m);
            }
            indigoFree(arr);
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during batch alignment.";
        }
        indigoReleaseSessionId(sid);
        QString json;
        if (error.isEmpty()) json = QString::fromUtf8(QJsonDocument(results).toJson(QJsonDocument::Compact));
        emitOnGuiThread(self, [json, error](IndigoService *s) { emit s->batchAlignFinished(json, error); });
    });
}
