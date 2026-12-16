#include "IndigoServiceInternal.h"
#include "IupacNamer.h"
#include "BondStereoPerception.h"
#include "indigo-inchi.h"
#include <QDebug>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QRegularExpression>
#include <QSet>
#include <QtConcurrent>
#include <cmath>
#include <limits>

void IndigoService::calcProperties(const QString &molfile, int requestId) {
    if (molfile.isEmpty() || isReactionFormat(molfile)) {
        emit propertiesReady(requestId, 0, 0, "", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, false, 0, 0, 0);
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, requestId]() {
        double mw = 0, mono = 0, tpsa = 0, logp = 0, molarRefractivity = 0, pka = 0, mostAbundantMass = 0;
        QString mf;
        int atoms = 0, bonds = 0, hba = 0, hbd = 0, rotBonds = 0;
        int heavyAtoms = 0;
        bool isChiral = false;
        int fragmentCount = 0;
        int ringCount = 0;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int mol = loadMoleculeTolerant(sanitizeMolfileForAnalysis(molfile).toUtf8().constData());
            if (mol >= 0) {
                double mwCalc = indigoMolecularWeight(mol);
                if (!std::isnan(mwCalc)) mw = mwCalc;
                double monoCalc = indigoMonoisotopicMass(mol);
                if (!std::isnan(monoCalc)) mono = monoCalc;
                int atomsCalc = indigoCountAtoms(mol);
                if (atomsCalc >= 0) atoms = atomsCalc;
                int bondsCalc = indigoCountBonds(mol);
                if (bondsCalc >= 0) bonds = bondsCalc;
                double tpsaCalc = indigoTPSA(mol, 1);
                if (!std::isnan(tpsaCalc)) tpsa = tpsaCalc;
                double logpCalc = indigoLogP(mol);
                if (!std::isnan(logpCalc)) logp = logpCalc;
                int hbaCalc = indigoNumHydrogenBondAcceptors(mol);
                if (hbaCalc >= 0) hba = hbaCalc;
                int hbdCalc = indigoNumHydrogenBondDonors(mol);
                if (hbdCalc >= 0) hbd = hbdCalc;
                int rotBondsCalc = indigoNumRotatableBonds(mol);
                if (rotBondsCalc >= 0) rotBonds = rotBondsCalc;
                double molarRefractivityCalc = indigoMolarRefractivity(mol);
                if (!std::isnan(molarRefractivityCalc)) molarRefractivity = molarRefractivityCalc;
                // NaN means "no ionisable group"; the panel shows a dash.
                pka = std::numeric_limits<double>::quiet_NaN();
                if (hasIonisableGroup(mol)) {
                    double pkaCalc = indigoPka(mol);
                    if (!std::isnan(pkaCalc)) pka = pkaCalc;
                }
                int heavyAtomsCalc = indigoCountHeavyAtoms(mol);
                if (heavyAtomsCalc >= 0) heavyAtoms = heavyAtomsCalc;
                isChiral = indigoIsChiral(mol) != 0;
                double mostAbundantMassCalc = indigoMostAbundantMass(mol);
                if (!std::isnan(mostAbundantMassCalc)) mostAbundantMass = mostAbundantMassCalc;
                int fragmentCountCalc = indigoCountComponents(mol);
                if (fragmentCountCalc >= 0) fragmentCount = fragmentCountCalc;
                int ringCountCalc = indigoCountSSSR(mol);
                if (ringCountCalc >= 0) ringCount = ringCountCalc;
                int fmHandle = indigoMolecularFormula(mol);
                if (fmHandle >= 0) {
                    const char* fmStr = indigoToString(fmHandle);
                    if (fmStr) mf = QString::fromUtf8(fmStr);
                    indigoFree(fmHandle);
                }
                indigoFree(mol);
            } else {
                qWarning() << "Indigo: calcProperties load failed:" << indigoGetLastError();
                mw = mono = -1;  // the panel shows dashes for a failed batch
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [=](IndigoService *s) { emit s->propertiesReady(requestId, mw, mono, mf, atoms, bonds, tpsa, logp, hba, hbd, rotBonds, molarRefractivity, pka, heavyAtoms, isChiral, mostAbundantMass, fragmentCount, ringCount); });
    });
}

void IndigoService::calcStereoDescriptors(const QString &molfile, int requestId) {
    if (molfile.isEmpty() || isReactionFormat(molfile)) {
        emit stereoDescriptorsReady(requestId, "{\"atoms\":{},\"bonds\":{}}");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, requestId]() {
        QString result = "{\"atoms\":{},\"bonds\":{}}";
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int mol = loadMoleculeTolerant(sanitizeMolfileForAnalysis(molfile).toUtf8().constData());
            if (mol >= 0) {
                // Indigo's CIP ranking needs Kekule bonds (aromatic bonds get no duplicate atoms).
                indigoDearomatize(mol);
                addCipDescriptorsBounded(mol);
                QJsonObject atomMap;
                // R/S (and rare r/s pseudo-asymmetric) atom descriptors: these are
                // reachable directly via the atom-stereocenter iterator.
                int iter = indigoIterateStereocenters(mol);
                if (iter >= 0) {
                    int atom;
                    while ((atom = indigoNext(iter)) != 0) {
                        if (atom == -1) break;
                        int idx = indigoIndex(atom);
                        int cip = indigoStereocenterCIPDescriptor(atom);
                        int stereoType = indigoStereocenterType(atom);
                        int group = indigoStereocenterGroup(atom);
                        QString label;
                        switch (cip) {
                            case 2: label = "s"; break;
                            case 3: label = "r"; break;
                            case 4: label = "S"; break;
                            case 5: label = "R"; break;
                            // Note: cip values 6/7 (E/Z) never occur here - Indigo
                            // stores double-bond CIP descriptors in a separate,
                            // bond-indexed map that indigoStereocenterCIPDescriptor
                            // (atom-only) cannot read. See the sgroup-based pass below.
                            default: label = ""; break;
                        }
                        if (!label.isEmpty()) {
                            QJsonObject entry;
                            entry["cipLabel"] = label;
                            entry["type"] = stereoType;
                            entry["group"] = group;
                            atomMap[QString::number(idx)] = entry;
                        }
                        indigoFree(atom);
                    }
                    indigoFree(iter);
                }

                // E/Z bond descriptors: read via the same direct KET JSON "cip" bond-field
                // helper IupacNamer.cpp's name generation already uses successfully. The
                // previous DAT-sgroup search here was dead code -- indigoAddCIPSgroups
                // (which emits "INDIGO_CIP_DESC" DAT sgroups) is only ever invoked from
                // Indigo's molfile-save path, never from indigoJson/KET, so it never
                // populated anything for this app's actual call pattern (confirmed
                // 2026-08-08 during the IUPAC namer's P-93.4 CIP-reuse fix; DAT-sgroup
                // hunt removed 2026-08-18 -- see IUPAC Blue Book Coverage.md item 8).
                QJsonObject bondMap;
                for (const auto &entry : computeIndigoBondCIP(mol)) {
                    QString key = QString("%1-%2").arg(entry.first.first).arg(entry.first.second);
                    QJsonObject bondEntry;
                    bondEntry["cipLabel"] = QString(entry.second);
                    bondMap[key] = bondEntry;
                }

                indigoFree(mol);
                QJsonObject combined;
                combined["atoms"] = atomMap;
                combined["bonds"] = bondMap;
                result = QString::fromUtf8(QJsonDocument(combined).toJson(QJsonDocument::Compact));
            } else {
                qWarning() << "Indigo: calcStereoDescriptors load failed:" << indigoGetLastError();
            }
        } catch (...) {}
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, requestId](IndigoService *s) { emit s->stereoDescriptorsReady(requestId, result); });
    });
}

// Parses indigoCheckObj's report shape ({"checkType": "...(id1,id2,...)"}) into
// structured issues. Shared by checkStructure's molecule and per-reaction-
// component branches, since indigoCheckObj gives back this exact same shape
// for a lone molecule handle or a single reaction-component handle alike.
static QJsonArray parseCheckReport(const QString &rawReport) {
    QJsonArray issuesArray;
    QJsonParseError parseErr;
    QJsonDocument doc = QJsonDocument::fromJson(rawReport.toUtf8(), &parseErr);
    if (parseErr.error != QJsonParseError::NoError || !doc.isObject()) return issuesArray;
    static const QSet<QString> atomChecks = {
        "valence", "radical", "pseudoatom", "stereo",
        "ambiguous_h", "3d_coord", "overlap_atom"
    };
    static const QRegularExpression idRe("\\((\\d+(?:,\\d+)*)\\)\\s*$");
    // doc.object() must be held in a named variable — QJsonObject::const_iterator
    // stores a raw pointer back to the QJsonObject it came from, so calling
    // doc.object() separately for constBegin()/constEnd() (as this used to) creates
    // two temporaries; the one behind the begin iterator is destroyed at the end of
    // the for-loop's init-statement, leaving a dangling iterator used for the rest
    // of the loop.
    const QJsonObject checkObj = doc.object();
    for (auto it = checkObj.constBegin(); it != checkObj.constEnd(); ++it) {
        QString checkType = it.key();
        QString value = it.value().toString();
        auto match = idRe.match(value);
        if (match.hasMatch()) {
            QStringList idStrs = match.captured(1).split(',');
            QJsonArray ids;
            for (const QString& s : idStrs) {
                bool ok = false;
                int idx = s.trimmed().toInt(&ok);
                if (ok && idx >= 1) ids.append(idx - 1); // normalize 1-based to 0-based
            }
            if (!ids.isEmpty()) {
                QJsonObject issue;
                issue["type"] = checkType;
                issue["target"] = atomChecks.contains(checkType) ? "atom" : "bond";
                issue["ids"] = ids;
                issuesArray.append(issue);
            }
        }
    }
    return issuesArray;
}

void IndigoService::checkStructure(const QString &molfile, int requestId) {
    if (molfile.isEmpty()) { emit checkFinished(requestId, "No structure to check."); emit checkIssuesReady(requestId, "{\"issues\":[]}"); return; }
    bool isRxn = isReactionFormat(molfile);
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, isRxn, requestId]() {
        QString report;
        QString structured;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            if (isRxn) {
                // indigoCheckObj on the whole reaction handle gives back a report shape
                // (empty-string key, no component association) parseCheckReport can't
                // use -- checking each reactant/product component individually gives the
                // same clean per-type shape the molecule branch already parses, just with
                // ids local to that one component. Inline atom/bond highlighting
                // (checkIssuesReady below) deliberately stays off for reactions: mapping
                // those per-component-local ids back to global canvas ids would need
                // matching chem-core.js's own reactant/product fragment ordering when it
                // serializes a $RXN string, which isn't a safely verifiable assumption
                // here -- a wrong mapping would silently highlight the wrong atom.
                int rx = loadReactionTolerant(molfile.toUtf8().constData());
                if (rx >= 0) {
                    // Same "show the raw per-component check JSON" style the molecule
                    // branch below already uses (it doesn't reformat indigoCheckObj's
                    // text into prose either) -- just labeled by component here.
                    QStringList lines;
                    auto checkComponents = [&](int iterHandle, const char* label) {
                        if (iterHandle < 0) return;
                        int idx = 0;
                        int comp;
                        while ((comp = indigoNext(iterHandle)) > 0) {
                            idx++;
                            const char* res = indigoCheckObj(comp, "");
                            QString rawIssue = res ? QString::fromUtf8(res).trimmed() : QString();
                            if (!rawIssue.isEmpty() && rawIssue != "{}") {
                                lines << QString("%1 %2: %3").arg(label).arg(idx).arg(rawIssue);
                            }
                            indigoFree(comp);
                        }
                        indigoFree(iterHandle);
                    };
                    checkComponents(indigoIterateReactants(rx), "Reactant");
                    checkComponents(indigoIterateProducts(rx), "Product");
                    checkComponents(indigoIterateCatalysts(rx), "Catalyst");
                    report = lines.isEmpty() ? "No problems found." : lines.join("\n");
                    indigoFree(rx);
                } else {
                    report = QString("Parse error: %1").arg(indigoGetLastError());
                }
                structured = "{\"issues\":[]}";
            } else {
                int mol = loadMoleculeTolerant(sanitizeMolfileForAnalysis(molfile).toUtf8().constData());
                if (mol >= 0) {
                    const char* res = indigoCheckObj(mol, "");
                    report = res ? QString::fromUtf8(res).trimmed() : QString();
                    QJsonParseError perr;
                    QJsonDocument reportDoc = QJsonDocument::fromJson(report.toUtf8(), &perr);
                    QJsonObject reportObj = (perr.error == QJsonParseError::NoError && reportDoc.isObject())
                        ? reportDoc.object() : QJsonObject();
                    // indigoCheckChirality returns 0 when inconsistent (on error), 1 when consistent (or unset)
                    if (indigoCheckChirality(mol) == 0) {
                        reportObj["chirality"] = "Chiral flag is inconsistent with the drawn stereocenters -- "
                            "either the structure is marked chiral with no stereocenters defined, or the chiral "
                            "flag itself is unset/ambiguous. Check the CHIRAL setting and any wedge/hash bonds.";
                    }
                    if (indigoCheckStereo(mol) > 0) {
                        reportObj["stereocenters"] = "One or more marked stereocenters are inconsistent with the "
                            "molecule's own symmetry (invalid or redundant stereo descriptor) -- re-check the "
                            "wedge/hash bonds around them.";
                    }
                    report = QString::fromUtf8(QJsonDocument(reportObj).toJson(QJsonDocument::Compact));
                    QJsonObject structuredObj;
                    structuredObj["issues"] = parseCheckReport(report);
                    structured = QString::fromUtf8(
                        QJsonDocument(structuredObj).toJson(QJsonDocument::Compact));
                    indigoFree(mol);
                } else {
                    report = QString("Parse error: %1").arg(indigoGetLastError());
                }
            }
        } catch (const std::exception &e) {
            report = QString::fromUtf8(e.what());
        } catch (...) {
            report = QStringLiteral("Unknown exception during structure check.");
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [report, structured, requestId](IndigoService *s) {
            emit s->checkFinished(requestId, report.isEmpty() ? "{}" : report);
            emit s->checkIssuesReady(requestId, structured.isEmpty() ? "{\"issues\":[]}" : structured);
        });
    });
}

void IndigoService::generateIupacName(const QString &molfile, int requestId) {
    if (molfile.isEmpty()) {
        emit iupacNameReady("", "No structure provided.", requestId);
        return;
    }
    if (isReactionFormat(molfile)) {
        emit iupacNameReady("", "IUPAC name generation is not supported for reactions.", requestId);
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, requestId]() {
        QString name, error;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        indigoInchiInit(sid);
        try {
            int mol = loadMoleculeTolerant(sanitizeMolfileForAnalysis(molfile).toUtf8().constData());
            if (mol >= 0) {
                IupacResult res = IupacNamer::generateName(mol);
                if (res.success) {
                    name = res.name;
                } else {
                    error = res.error;
                }
                indigoFree(mol);
            } else {
                error = QString("Failed to load structure: %1").arg(QString::fromUtf8(indigoGetLastError()));
            }
        } catch (const std::exception &e) {
            error = QString::fromUtf8(e.what());
        } catch (...) {
            error = "Unknown exception during IUPAC name generation.";
        }
        indigoInchiDispose(sid);
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [name, error, requestId](IndigoService *s) {
            emit s->iupacNameReady(name, error, requestId);
        });
    });
}

void IndigoService::substructureSearch(const QString &molfile, const QString &smarts, int requestId) {
    if (molfile.isEmpty() || smarts.isEmpty() || isReactionFormat(molfile)) {
        emit substructureSearchFinished("{\"error\":\"No structure or empty pattern\"}", requestId);
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile, smarts, requestId]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            const QString clean = sanitizeMolfileForAnalysis(molfile);
            int mol = loadMoleculeTolerant(clean.toUtf8().constData());
            if (mol >= 0) {
                int query = indigoLoadSmartsFromString(smarts.toUtf8().constData());
                if (query >= 0) {
                    int matcher = indigoSubstructureMatcher(mol, "");
                    if (matcher >= 0) {
                        const int kMaxMatches = 200;
                        QJsonArray matchesArr;
                        int matchIter = indigoIterateMatches(matcher, query);
                        if (matchIter >= 0) {
                            int mapping;
                            while (matchesArr.size() < kMaxMatches && (mapping = indigoNext(matchIter)) != 0) {
                                if (mapping == -1) break;
                                QJsonArray oneMatch;
                                int qAtomIter = indigoIterateAtoms(query);
                                if (qAtomIter >= 0) {
                                    int qAtom;
                                    while ((qAtom = indigoNext(qAtomIter)) != 0) {
                                        if (qAtom == -1) break;
                                        int tAtom = indigoMapAtom(mapping, qAtom);
                                        if (tAtom >= 0) { oneMatch.append(indigoIndex(tAtom) + 1); indigoFree(tAtom); }
                                        indigoFree(qAtom);
                                    }
                                    indigoFree(qAtomIter);
                                }
                                matchesArr.append(oneMatch);
                                indigoFree(mapping);
                            }
                            indigoFree(matchIter);
                        }
                        QJsonObject obj;
                        obj["matchCount"] = matchesArr.size();
                        obj["truncated"] = (matchesArr.size() >= kMaxMatches);
                        obj["matches"] = matchesArr;
                        result = QString::fromUtf8(QJsonDocument(obj).toJson(QJsonDocument::Compact));
                        indigoFree(matcher);
                    } else {
                        result = "{\"error\":\"Failed to build substructure matcher\"}";
                    }
                    indigoFree(query);
                } else {
                    QJsonObject errObj;
                    errObj["error"] = QString("Invalid SMARTS: %1").arg(QString::fromUtf8(indigoGetLastError()));
                    result = QString::fromUtf8(QJsonDocument(errObj).toJson(QJsonDocument::Compact));
                }
                indigoFree(mol);
            } else {
                result = "{\"error\":\"Failed to load structure\"}";
            }
        } catch (const std::exception& e) {
            QJsonObject errObj;
            errObj["error"] = QString::fromUtf8(e.what());
            result = QString::fromUtf8(QJsonDocument(errObj).toJson(QJsonDocument::Compact));
        } catch (...) {
            result = "{\"error\":\"Unknown exception\"}";
        }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, requestId](IndigoService *s) { emit s->substructureSearchFinished(result, requestId); });
    });
}

