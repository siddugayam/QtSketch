// src/app/molecule/EditableMolecule.cpp
#include "EditableMolecule.h"
#include "../IndigoLoad.h"
#include "MoleculeSnapshot.h"
#include "indigo.h"
#include <algorithm>
#include <limits>
#include <utility>
#include <cmath>
#include <QRegularExpression>
#include <QSet>
#include <map>
#include "../BondStereoPerception.h"

EditableMolecule::EditableMolecule(const QString& initialStructure) {
    m_session = indigoAllocSessionId();
    indigoSetSessionId(m_session);

    if (initialStructure.isEmpty()) {
        m_mol = indigoCreateMolecule();
    } else {
        m_mol = loadMoleculeTolerant(initialStructure.toUtf8().constData());
    }
    if (m_mol < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        return;
    }
    assignFreshAtomBondIds();
    captureEzIntent({});
}

int EditableMolecule::allocVertexId() {
    const int id = std::max(m_nextAtomId, m_nextSGroupId);
    m_nextAtomId = id + 1;
    m_nextSGroupId = id + 1;
    return id;
}

void EditableMolecule::assignFreshAtomBondIds() {
    int iter = indigoIterateAtoms(m_mol);
    if (iter >= 0) {
        int a;
        while ((a = indigoNext(iter)) > 0) {
            AtomId newId = allocVertexId();
            int idx = indigoIndex(a);
            m_atomIdx.insert(newId, idx);
            m_idxToAtom.insert(idx, newId);
            indigoFree(a);
        }
        indigoFree(iter);
    }
    iter = indigoIterateBonds(m_mol);
    if (iter >= 0) {
        int b;
        while ((b = indigoNext(iter)) > 0) {
            BondId newId = m_nextBondId++;
            int idx = indigoIndex(b);
            m_bondIdx.insert(newId, idx);
            m_idxToBond.insert(idx, newId);
            indigoFree(b);
        }
        indigoFree(iter);
    }

    int supIter = indigoIterateSuperatoms(m_mol);
    if (supIter >= 0) {
        int sup;
        while ((sup = indigoNext(supIter)) > 0) {
            int idx = indigoIndex(sup);
            indigoFree(sup);
            SGroupId sgId = allocVertexId();
            m_sgroupIdx.insert(sgId, idx);
            m_sgroupExpanded.insert(sgId, true);
        }
        indigoFree(supIter);
    }
}

bool EditableMolecule::loadFrom(const QString& molfileOrSmiles, bool preserveEzIntent, bool preserveExtensionData) {
    activateSession();

    // Old atoms are described by Indigo-order ordinal. Atom and bond metadata is carried over
    // through a verified old-to-new atom map (see below), never by raw bond ordinal, because
    // adding or removing explicit hydrogens shifts ordinals.
    QList<AtomId> oldAtoms;
    QStringList oldSymbols;
    struct PreservedEz { int ordA; int ordB; int stereo; };
    QList<PreservedEz> preservedEz;
    QSet<QPair<int, int>> oldBondPairs;
    QHash<QPair<int, int>, int> oldBonds;
    QMap<int, int> preservedOrdAam;
    QMap<int, int> preservedOrdRxnRoles;
    QMap<int, AtomQueryList> preservedOrdQueryLists;
    struct PreservedBondRC { int ordA; int ordB; int rc; };
    QList<PreservedBondRC> preservedBondRCs;
    QList<bool> preservedSgroupExpanded;
    QList<QString> preservedSgroupLabels;
    ExtensionData preservedExt;
    if ((preserveEzIntent || preserveExtensionData) && m_mol >= 0) {
        oldAtoms = atomIdsInIndigoOrder();
        QHash<AtomId, int> oldAtomToOrd;
        for (int ord = 0; ord < oldAtoms.size(); ++ord) {
            const AtomId aid = oldAtoms[ord];
            oldAtomToOrd.insert(aid, ord);
            oldSymbols.append(atomSymbol(aid));
        }
        for (BondId bid : bondIdsInIndigoOrder()) {
            AtomId ea = -1, eb = -1;
            if (!bondEndpoints(bid, ea, eb) || !oldAtomToOrd.contains(ea) || !oldAtomToOrd.contains(eb)) continue;
            const int oa = oldAtomToOrd.value(ea), ob = oldAtomToOrd.value(eb);
            const QPair<int, int> bp = qMakePair(std::min(oa, ob), std::max(oa, ob));
            oldBondPairs.insert(bp);
            oldBonds.insert(bp, bondOrder(bid));
            if (preserveEzIntent) {
                auto ezIt = m_ezWasSpecified.constFind(bid);
                if (ezIt != m_ezWasSpecified.constEnd()) preservedEz.append({ oa, ob, ezIt.value() });
            }
            const int rc = m_ext.bondReactingCenters.value(bid, 0);
            if (preserveExtensionData && rc != 0) preservedBondRCs.append({ oa, ob, rc });
        }
    }
    if (preserveExtensionData && m_mol >= 0) {
        for (int ord = 0; ord < oldAtoms.size(); ++ord) {
            const AtomId aid = oldAtoms[ord];
            if (m_ext.atomAAM.contains(aid)) preservedOrdAam.insert(ord, m_ext.atomAAM.value(aid));
            if (m_ext.atomRxnRoles.contains(aid)) preservedOrdRxnRoles.insert(ord, m_ext.atomRxnRoles.value(aid));
            if (m_ext.atomQueryLists.contains(aid)) preservedOrdQueryLists.insert(ord, m_ext.atomQueryLists.value(aid));
        }
        for (SGroupId sid : sgroupIdsInIndigoOrder()) {
            preservedSgroupExpanded.append(sgroupExpanded(sid));
            preservedSgroupLabels.append(sgroupLabel(sid));
        }
        preservedExt = m_ext;
        preservedExt.atomAAM.clear();
        preservedExt.atomRxnRoles.clear();
        preservedExt.atomCheckWarnings.clear();
        preservedExt.atomCheckWarningTexts.clear();
        preservedExt.bondCheckWarningTexts.clear();
        preservedExt.atomStereoCipLabels.clear();
        preservedExt.atomStereoTypes.clear();
        preservedExt.atomStereoGroups.clear();
        preservedExt.bondStereoCipLabels.clear();
        preservedExt.bondReactingCenters.clear();
        preservedExt.atomQueryLists.clear();
    }

    int fresh = loadMoleculeTolerant(molfileOrSmiles.toUtf8().constData());
    if (fresh < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        return false;
    }
    if (m_mol >= 0) indigoFree(m_mol);
    m_mol = fresh;
    m_atomIdx.clear();
    m_idxToAtom.clear();
    m_bondIdx.clear();
    m_idxToBond.clear();
    m_sgroupIdx.clear();
    m_sgroupExpanded.clear();
    m_sgroupLabels.clear();
    const ExtensionData prevCounters = m_ext;
    m_ext = preserveExtensionData ? preservedExt : ExtensionData{};
    m_ext.nextTextId = std::max(m_ext.nextTextId, prevCounters.nextTextId);
    m_ext.nextRxnArrowId = std::max(m_ext.nextRxnArrowId, prevCounters.nextRxnArrowId);
    m_ext.nextRxnPlusId = std::max(m_ext.nextRxnPlusId, prevCounters.nextRxnPlusId);
    m_ext.nextMultitailArrowId = std::max(m_ext.nextMultitailArrowId, prevCounters.nextMultitailArrowId);
    m_ext.nextImageId = std::max(m_ext.nextImageId, prevCounters.nextImageId);
    m_ezWasSpecified.clear();
    assignFreshAtomBondIds();

    // Build the old-to-new atom map. Same atom count: positional (same order assumed, element
    // and bond graph checked). Different count (hydrogens added or removed): heavy atoms are paired in order and
    // the heavy-atom bond graph must be identical. Any failed check leaves the map empty and no
    // metadata is carried over (E/Z is then re-inferred from geometry).
    const QList<AtomId> newAtoms = oldAtoms.isEmpty() ? QList<AtomId>() : atomIdsInIndigoOrder();
    QVector<int> atomMap;
    const auto bondOrdersMatch = [](int a, int b) {
        if (a == b) return true;
        // Aromatize/dearomatize converts Kekule (1/2) <-> aromatic (4) without changing the molecule.
        return (a == 4 && (b == 1 || b == 2)) || (b == 4 && (a == 1 || a == 2));
    };
    if (!oldAtoms.isEmpty()) {
        QStringList newSymbols;
        for (AtomId aid : newAtoms) newSymbols.append(atomSymbol(aid));
        bool ok = true;
        QVector<int> map(oldAtoms.size(), -1);
        auto bondEndpointSetsMatch = [&](const QHash<QPair<int, int>, int>& lhs,
                                         const QHash<QPair<int, int>, int>& rhs) {
            if (lhs.size() != rhs.size()) return false;
            for (auto it = lhs.constBegin(); it != lhs.constEnd(); ++it) {
                if (!rhs.contains(it.key())) return false;
            }
            return true;
        };
        if (newAtoms.size() == oldAtoms.size()) {
            for (int i = 0; i < map.size() && ok; ++i) {
                ok = (oldSymbols[i] == newSymbols[i]);
                map[i] = i;
            }
            if (ok) {
                // Verify the endpoint graph before restoring atom-level metadata. The order of a bond
                // is checked further down, for each bond whose own metadata is restored.
                QHash<AtomId, int> newAtomToOrd;
                for (int i = 0; i < newAtoms.size(); ++i) newAtomToOrd.insert(newAtoms[i], i);
                QHash<QPair<int, int>, int> newBonds;
                for (BondId bid : bondIdsInIndigoOrder()) {
                    AtomId ea = -1, eb = -1;
                    if (!bondEndpoints(bid, ea, eb)) continue;
                    const int na = newAtomToOrd.value(ea, -1), nb = newAtomToOrd.value(eb, -1);
                    if (na < 0 || nb < 0) continue;
                    newBonds.insert(qMakePair(std::min(na, nb), std::max(na, nb)), bondOrder(bid));
                }
                ok = bondEndpointSetsMatch(oldBonds, newBonds);
            }
        } else {
            QList<int> oldHeavy, newHeavy;
            for (int i = 0; i < oldSymbols.size(); ++i) if (oldSymbols[i] != QLatin1String("H")) oldHeavy.append(i);
            for (int i = 0; i < newSymbols.size(); ++i) if (newSymbols[i] != QLatin1String("H")) newHeavy.append(i);
            ok = (oldHeavy.size() == newHeavy.size());
            for (int k = 0; ok && k < oldHeavy.size(); ++k) {
                ok = (oldSymbols[oldHeavy[k]] == newSymbols[newHeavy[k]]);
                if (ok) map[oldHeavy[k]] = newHeavy[k];
            }
            if (ok) {
                QHash<AtomId, int> newAtomToOrd;
                for (int i = 0; i < newAtoms.size(); ++i) newAtomToOrd.insert(newAtoms[i], i);
                QHash<QPair<int, int>, int> mappedOld, newBonds;
                for (auto it = oldBonds.constBegin(); it != oldBonds.constEnd(); ++it) {
                    const QPair<int, int>& pr = it.key();
                    if (map[pr.first] >= 0 && map[pr.second] >= 0) {
                        mappedOld.insert(qMakePair(std::min(map[pr.first], map[pr.second]),
                                                   std::max(map[pr.first], map[pr.second])),
                                         it.value());
                    }
                }
                for (BondId bid : bondIdsInIndigoOrder()) {
                    AtomId ea = -1, eb = -1;
                    if (!bondEndpoints(bid, ea, eb)) continue;
                    const int na = newAtomToOrd.value(ea, -1), nb = newAtomToOrd.value(eb, -1);
                    if (na < 0 || nb < 0 || newSymbols[na] == QLatin1String("H") || newSymbols[nb] == QLatin1String("H")) continue;
                    newBonds.insert(qMakePair(std::min(na, nb), std::max(na, nb)), bondOrder(bid));
                }
                ok = bondEndpointSetsMatch(mappedOld, newBonds);
            }
        }
        if (ok) atomMap = map;
    }

    // The new bond between the atoms of an old one; -1 when there is none or its order changed.
    const auto sameBond = [&](int ordA, int ordB) -> BondId {
        if (atomMap[ordA] < 0 || atomMap[ordB] < 0) return -1;
        const BondId bond = findBond(newAtoms[atomMap[ordA]], newAtoms[atomMap[ordB]]);
        const int oldOrder = oldBonds.value(qMakePair(std::min(ordA, ordB), std::max(ordA, ordB)));
        return bond >= 0 && bondOrdersMatch(oldOrder, bondOrder(bond)) ? bond : -1;
    };

    // E/Z intent: re-key by the mapped endpoints of each old bond.
    QMap<int, int> preservedOrdToStereo;
    if (!atomMap.isEmpty() && !preservedEz.isEmpty()) {
        const QList<BondId> newBonds = bondIdsInIndigoOrder();
        for (const PreservedEz& ez : preservedEz) {
            const int nord = newBonds.indexOf(sameBond(ez.ordA, ez.ordB));
            if (nord >= 0) preservedOrdToStereo.insert(nord, ez.stereo);
        }
    }
    captureEzIntent(preservedOrdToStereo);

    if (preserveExtensionData) {
        if (!atomMap.isEmpty()) {
            for (auto it = preservedOrdAam.constBegin(); it != preservedOrdAam.constEnd(); ++it) {
                if (atomMap[it.key()] >= 0) m_ext.atomAAM.insert(newAtoms[atomMap[it.key()]], it.value());
            }
            for (auto it = preservedOrdRxnRoles.constBegin(); it != preservedOrdRxnRoles.constEnd(); ++it) {
                if (atomMap[it.key()] >= 0) m_ext.atomRxnRoles.insert(newAtoms[atomMap[it.key()]], it.value());
            }
            for (auto it = preservedOrdQueryLists.constBegin(); it != preservedOrdQueryLists.constEnd(); ++it) {
                if (atomMap[it.key()] >= 0)
                    setAtomQueryListFromNumbers(newAtoms[atomMap[it.key()]], it.value().atomicNumbers, it.value().notList);
            }
            for (const PreservedBondRC& brc : preservedBondRCs) {
                const BondId newBid = sameBond(brc.ordA, brc.ordB);
                if (newBid >= 0) m_ext.bondReactingCenters.insert(newBid, brc.rc);
            }
        }
        const QList<SGroupId> newSgroups = sgroupIdsInIndigoOrder();
        for (int i = 0; i < newSgroups.size() && i < preservedSgroupExpanded.size(); ++i) {
            m_sgroupExpanded.insert(newSgroups[i], preservedSgroupExpanded[i]);
            if (!preservedSgroupLabels[i].isEmpty()) {
                m_sgroupLabels.insert(newSgroups[i], preservedSgroupLabels[i]);
            }
        }
    }
    return true;
}

QMap<int, int> EditableMolecule::ezIntentByBondOrder() const {
    QMap<int, int> out;
    const QList<BondId> ordered = bondIdsInIndigoOrder();
    for (int ord = 0; ord < ordered.size(); ++ord) {
        auto it = m_ezWasSpecified.constFind(ordered[ord]);
        if (it != m_ezWasSpecified.constEnd()) {
            out.insert(ord, it.value());
        }
    }
    return out;
}

void EditableMolecule::setEzIntentByBondOrder(const QMap<int, int>& ordToStereo) {
    const QList<BondId> ordered = bondIdsInIndigoOrder();
    for (auto it = ordToStereo.constBegin(); it != ordToStereo.constEnd(); ++it) {
        const int ord = it.key();
        if (ord >= 0 && ord < ordered.size() && bondOrder(ordered[ord]) == 2) {
            m_ezWasSpecified[ordered[ord]] = it.value();
        }
    }
}

EditableMolecule::~EditableMolecule() {
    indigoSetSessionId(m_session);
    if (m_mol >= 0)
        indigoFree(m_mol);
    indigoFreeAllObjects();
    indigoReleaseSessionId(m_session);
}

void EditableMolecule::activateSession() const {
    indigoSetSessionId(m_session);
}

void EditableMolecule::captureEzIntent(const QMap<int, int>& preservedOrdToStereo) {
    if (m_mol < 0) return;
    activateSession();
    int iter = indigoIterateBonds(m_mol);
    if (iter < 0) return;
    int b;
    int ord = 0;
    while ((b = indigoNext(iter)) > 0) {
        int bondOrder = indigoBondOrder(b);
        if (bondOrder == 2) {
            int idx = indigoIndex(b);
            BondId bid = m_idxToBond.value(idx, -1);
            if (bid != -1) {
                auto preservedIt = preservedOrdToStereo.constFind(ord);
                int stereo = (preservedIt != preservedOrdToStereo.constEnd())
                                 ? preservedIt.value()
                                 : indigoBondStereo(b);
                m_ezWasSpecified[bid] = stereo;
            }
        }
        indigoFree(b);
        ++ord;
    }
    indigoFree(iter);
}

void EditableMolecule::setBondEzSpecified(BondId id, int stereo) {
    if (!m_bondIdx.contains(id)) return;
    m_ezWasSpecified[id] = stereo;
}

void MoleculeSnapshot::freeHandle() {
    if (m_clone >= 0) {
        indigoSetSessionId(m_session);
        indigoFree(m_clone);
        m_clone = -1;
    }
}

int EditableMolecule::atomCount() const {
    if (m_mol < 0) return 0;
    activateSession();
    return indigoCountAtoms(m_mol);
}

int EditableMolecule::bondCount() const {
    if (m_mol < 0) return 0;
    activateSession();
    return indigoCountBonds(m_mol);
}

StringResult EditableMolecule::toMolfile() const {
    StringResult r;
    if (m_mol < 0) { r.error = QStringLiteral("invalid molecule"); return r; }
    activateSession();
    const char* mf = indigoMolfile(m_mol);
    if (!mf) { r.error = QString::fromUtf8(indigoGetLastError()); return r; }
    r.success = true;
    r.value = QString::fromUtf8(mf);
    return r;
}

QList<EditableMolecule::ReactionComponentSlice> EditableMolecule::partitionReactionComponents() const {
    QList<ReactionComponentSlice> slices;
    if (m_mol < 0 || m_ext.rxnArrows.isEmpty()) return slices;
    activateSession();

    // Pick primary reaction arrow (first non-curved arrow in ascending ID order, else first arrow)
    QList<RxnArrowId> arrowIds = m_ext.rxnArrows.keys();
    std::sort(arrowIds.begin(), arrowIds.end());
    RxnArrowId chosenArrowId = arrowIds.first();
    for (RxnArrowId aid : arrowIds) {
        if (m_ext.rxnArrows.value(aid).mode != QStringLiteral("curved-mechanism")) {
            chosenArrowId = aid;
            break;
        }
    }
    const RxnArrow& arrow = m_ext.rxnArrows.value(chosenArrowId);
    const double ax1 = arrow.x1, ay1 = arrow.y1, ax2 = arrow.x2, ay2 = arrow.y2;
    const double adx = ax2 - ax1, ady = ay2 - ay1;
    const double alenSq = adx * adx + ady * ady;
    const double alen = std::sqrt(alenSq);

    const QList<AtomId> orderedAtoms = atomIdsInIndigoOrder();
    const QList<BondId> orderedBonds = bondIdsInIndigoOrder();
    QHash<int, int> fragToSlice;
    QHash<AtomId, int> atomToSlice;
    for (AtomId aid : orderedAtoms) {
        const int fi = atomFragmentIndex(aid);
        if (fi < 0) continue;
        int sIdx = fragToSlice.value(fi, -1);
        if (sIdx < 0) {
            sIdx = slices.size();
            fragToSlice.insert(fi, sIdx);
            slices.append(ReactionComponentSlice{});
        }
        slices[sIdx].atoms.append(aid);
        atomToSlice.insert(aid, sIdx);
    }

    // Group bonds by component in one pass using the reverse Indigo-index-to-AtomId map
    for (BondId bid : orderedBonds) {
        const int bIdx = m_bondIdx.value(bid, -1);
        if (bIdx < 0) continue;
        int hb = indigoGetBond(m_mol, bIdx);
        if (hb < 0) continue;
        int src = indigoSource(hb);
        int dst = indigoDestination(hb);
        const AtomId ea = (src >= 0) ? m_idxToAtom.value(indigoIndex(src), -1) : -1;
        const AtomId eb = (dst >= 0) ? m_idxToAtom.value(indigoIndex(dst), -1) : -1;
        if (src >= 0) indigoFree(src);
        if (dst >= 0) indigoFree(dst);
        indigoFree(hb);
        const int sa = atomToSlice.value(ea, -1);
        if (sa >= 0 && sa == atomToSlice.value(eb, -2)) {
            slices[sa].bonds.append(bid);
        }
    }

    for (ReactionComponentSlice& s : slices) {
        int explicitRole = s.atoms.isEmpty() ? -1 : m_ext.atomRxnRoles.value(s.atoms.first(), -1);
        if (explicitRole >= 0 && explicitRole <= 2) {
            for (AtomId aid : s.atoms) {
                if (m_ext.atomRxnRoles.value(aid, -1) != explicitRole) {
                    explicitRole = -1;
                    break;
                }
            }
        }
        if (explicitRole >= 0 && explicitRole <= 2) {
            s.role = explicitRole;
            continue;
        }

        double sx = 0, sy = 0;
        int n = 0;
        for (AtomId aid : s.atoms) {
            double px = 0, py = 0;
            if (atomPos(aid, px, py)) { sx += px; sy += py; ++n; }
        }
        const double cx = n > 0 ? sx / n : 0.0;
        const double cy = n > 0 ? sy / n : 0.0;
        if (alenSq > 1e-9) {
            const double t = ((cx - ax1) * adx + (cy - ay1) * ady) / alenSq;
            const double perp = std::abs((cx - ax1) * (-ady) + (cy - ay1) * adx) / alen;
            if (t >= 0.0 && t <= 1.0 && perp > 0.6) s.role = 2;
            else if (t < 0.5) s.role = 0;
            else s.role = 1;
        } else {
            s.role = (cx <= ax1) ? 0 : 1;
        }
    }
    return slices;
}

StringResult EditableMolecule::toSdfRecord() const {
    StringResult r = toMolfile();
    if (!r.success) return r;
    if (!r.value.endsWith(QLatin1Char('\n'))) r.value += QLatin1Char('\n');
    for (const auto& field : m_ext.sdfFields) {
        // The name stands between angle brackets on one line.
        QString name = field.first.trimmed();
        for (QChar& c : name)
            if (c == QLatin1Char('<') || c == QLatin1Char('>') || c.category() == QChar::Other_Control) c = QLatin1Char(' ');
        if (name.trimmed().isEmpty()) continue;
        r.value += QStringLiteral(">  <") + name + QStringLiteral(">\n");
        // An empty line ends a value and "$$$$" ends the record, so neither may stand in a value.
        for (const QString& line : field.second.split(QLatin1Char('\n'))) {
            if (line.trimmed().isEmpty()) continue;
            if (line.startsWith(QLatin1String("$$$$"))) r.value += QLatin1Char(' ');
            r.value += line + QLatin1Char('\n');
        }
        r.value += QLatin1Char('\n');
    }
    r.value += QStringLiteral("$$$$\n");
    return r;
}

StringResult EditableMolecule::toRxnfile() const {
    StringResult r;
    if (m_mol < 0) { r.error = QStringLiteral("invalid molecule"); return r; }
    if (m_ext.rxnArrows.isEmpty()) { r.error = QStringLiteral("no reaction arrow in document"); return r; }
    const QList<ReactionComponentSlice> slices = partitionReactionComponents();
    activateSession();

    int rxn = indigoCreateReaction();
    if (rxn < 0) { r.error = QString::fromUtf8(indigoGetLastError()); return r; }

    // Add reactants first, then products, then catalysts so indigoIterateReactants/Products/Catalysts
    // matches our deterministic component ordering 1-for-1.
    for (int targetRole = 0; targetRole <= 2; ++targetRole) {
        for (const ReactionComponentSlice& s : slices) {
            if (s.role != targetRole) continue;
            // indigoCreateEdgeSubmolecule preserves the vertexIdx/edgeIdx order passed in.
            QList<int> vIdx, eIdx;
            for (AtomId aid : s.atoms) vIdx.append(m_atomIdx.value(aid));
            for (BondId bid : s.bonds) eIdx.append(m_bondIdx.value(bid));
            int sub = indigoCreateEdgeSubmolecule(m_mol, vIdx.size(), vIdx.data(), eIdx.size(), eIdx.data());
            if (sub < 0) {
                r.error = QString::fromUtf8(indigoGetLastError());
                indigoFree(rxn);
                return r;
            }
            int addRc = -1;
            if (targetRole == 0) addRc = indigoAddReactant(rxn, sub);
            else if (targetRole == 1) addRc = indigoAddProduct(rxn, sub);
            else addRc = indigoAddCatalyst(rxn, sub);
            indigoFree(sub);
            if (addRc < 0) {
                r.error = QString::fromUtf8(indigoGetLastError());
                indigoFree(rxn);
                return r;
            }

            const int molCount = indigoCountMolecules(rxn);
            int rxnMol = indigoGetMolecule(rxn, molCount - 1);
            if (rxnMol >= 0) {
                int aIter = indigoIterateAtoms(rxnMol);
                if (aIter >= 0) {
                    int ra, k = 0;
                    while ((ra = indigoNext(aIter)) > 0) {
                        if (k < s.atoms.size()) {
                            const int aam = atomAAM(s.atoms[k]);
                            if (aam > 0) indigoSetAtomMappingNumber(rxn, ra, aam);
                        }
                        indigoFree(ra);
                        ++k;
                    }
                    indigoFree(aIter);
                }
                int bIter = indigoIterateBonds(rxnMol);
                if (bIter >= 0) {
                    int rb, k = 0;
                    while ((rb = indigoNext(bIter)) > 0) {
                        if (k < s.bonds.size()) {
                            const int rcVal = bondReactingCenter(s.bonds[k]);
                            if (rcVal != 0) indigoSetReactingCenter(rxn, rb, rcVal);
                        }
                        indigoFree(rb);
                        ++k;
                    }
                    indigoFree(bIter);
                }
                indigoFree(rxnMol);
            }
        }
    }

    const char* rf = indigoRxnfile(rxn);
    if (!rf) {
        r.error = QString::fromUtf8(indigoGetLastError());
        indigoFree(rxn);
        return r;
    }
    r.success = true;
    r.value = QString::fromUtf8(rf);
    indigoFree(rxn);
    return r;
}

QString EditableMolecule::toKetJson() const {
    if (m_mol < 0) return QString();
    activateSession();
    const char* json = indigoJson(m_mol);
    if (!json) return QString();
    return QString::fromUtf8(json);
}

QString EditableMolecule::molfileForNaming() const {
    if (m_mol < 0) return QString();
    activateSession();
    int clone = namingClone();
    if (clone < 0) return QString();
    const char* mf = indigoMolfile(clone);
    indigoFree(clone);
    if (!mf) return QString();
    return QString::fromUtf8(mf);
}

namespace {

QList<int> nonEndpointNeighbors(int atom, int excludedIdx) {
    QList<int> subs;
    int iter = indigoIterateNeighbors(atom);
    if (iter < 0) return subs;
    int n;
    while ((n = indigoNext(iter)) > 0) {
        const int nIdx = indigoIndex(n);
        if (nIdx != excludedIdx) subs.append(nIdx);
        indigoFree(n);
    }
    indigoFree(iter);
    return subs;
}

QSet<int> collectProtectedEzAtoms(int mol, const QList<BondId>& orderedBonds,
                                  const QMap<BondId, int>& ezWasSpecified) {
    QSet<int> protectedIdx;
    for (int ord = 0; ord < orderedBonds.size(); ++ord) {
        if (ezWasSpecified.value(orderedBonds[ord], 0) == 0) continue;
        int b = indigoGetBond(mol, ord);
        if (b < 0) continue;
        if (indigoBondOrder(b) == 2) {
            int s = indigoSource(b), d = indigoDestination(b);
            const int i1 = indigoIndex(s), i2 = indigoIndex(d);
            protectedIdx.insert(i1);
            protectedIdx.insert(i2);
            for (int nIdx : nonEndpointNeighbors(s, i2)) protectedIdx.insert(nIdx);
            for (int nIdx : nonEndpointNeighbors(d, i1)) protectedIdx.insert(nIdx);
            indigoFree(s);
            indigoFree(d);
        }
        indigoFree(b);
    }
    return protectedIdx;
}

void placeEndSubstituentsCollinear(int mol, const QList<int>& subs,
                                   float xEnd, float yEnd, float dxOut, float dyOut) {
    for (int k = 0; k < subs.size(); ++k) {
        int subAtom = indigoGetAtom(mol, subs[k]);
        if (subAtom >= 0) {
            const float step = 1.0f + 0.1f * static_cast<float>(k);
            indigoSetXYZ(subAtom, xEnd + dxOut * step, yEnd + dyOut * step, 0.0f);
            indigoFree(subAtom);
        }
    }
}

bool hasProtectedSubstituent(const QList<int>& subs, const QSet<int>& protectedIdx) {
    for (int idx : subs) {
        if (protectedIdx.contains(idx)) return true;
    }
    return false;
}

void collinearizeSingleBondEnds(int mol, int b, const QSet<int>& protectedIdx) {
    int src = indigoSource(b), dst = indigoDestination(b);
    const int i1 = indigoIndex(src), i2 = indigoIndex(dst);
    int a1 = indigoGetAtom(mol, i1), a2 = indigoGetAtom(mol, i2);
    indigoFree(src);
    indigoFree(dst);
    if (a1 >= 0 && a2 >= 0) {
        float* p1 = indigoXYZ(a1);
        const float x1 = p1 ? p1[0] : 0.0f, y1 = p1 ? p1[1] : 0.0f;
        const bool ok1 = (p1 != nullptr);
        float* p2 = indigoXYZ(a2);
        const float x2 = p2 ? p2[0] : 0.0f, y2 = p2 ? p2[1] : 0.0f;
        if (ok1 && p2) {
            const QList<int> sub1 = nonEndpointNeighbors(a1, i2);
            const QList<int> sub2 = nonEndpointNeighbors(a2, i1);
            if (!sub1.isEmpty() && !hasProtectedSubstituent(sub1, protectedIdx))
                placeEndSubstituentsCollinear(mol, sub1, x1, y1, x1 - x2, y1 - y2);
            if (!sub2.isEmpty() && !hasProtectedSubstituent(sub2, protectedIdx))
                placeEndSubstituentsCollinear(mol, sub2, x2, y2, x2 - x1, y2 - y1);
        }
    }
    if (a1 >= 0) indigoFree(a1);
    if (a2 >= 0) indigoFree(a2);
}

void collinearizeUnprotectedEzEnds(int mol, const QList<BondId>& orderedBonds,
                                   const QMap<BondId, int>& ezWasSpecified) {
    const QSet<int> protectedIdx = collectProtectedEzAtoms(mol, orderedBonds, ezWasSpecified);
    for (int ord = 0; ord < orderedBonds.size(); ++ord) {
        auto ezIt = ezWasSpecified.constFind(orderedBonds[ord]);
        if (ezIt == ezWasSpecified.constEnd() || ezIt.value() != 0) continue;
        int b = indigoGetBond(mol, ord);
        if (b < 0) continue;
        if (indigoBondOrder(b) == 2) {
            if (indigoBondStereo(b) != 0) indigoResetStereo(b);
            collinearizeSingleBondEnds(mol, b, protectedIdx);
        }
        indigoFree(b);
    }
}

QByteArray molfileBytesWithCoords(int sourceMol) {
    int srcClone = indigoClone(sourceMol);
    if (srcClone < 0) return QByteArray();
    if (!indigoHasCoord(srcClone)) {
        indigoLayout(srcClone);
    }
    const char* rawMf = indigoMolfile(srcClone);
    const QByteArray mfBytes = rawMf ? QByteArray(rawMf) : QByteArray();
    indigoFree(srcClone);
    return mfBytes;
}

} // namespace

int EditableMolecule::namingClone() const {
    int clone = indigoClone(m_mol);
    if (clone < 0) return -1;

    if (!indigoHasCoord(clone)) {
        indigoLayout(clone);
    }

    const QList<BondId> orderedBonds = bondIdsInIndigoOrder();
    // V2000 cannot hold more than 999 atoms or bonds; let Indigo pick the format for larger structures.
    const bool fitsV2000 = indigoCountAtoms(clone) <= 999 && indigoCountBonds(clone) <= 999;
    indigoSetOption("molfile-saving-mode", fitsV2000 ? "2000" : "auto");
    const char* rawMf = indigoMolfile(clone);
    const QByteArray mfBytes = rawMf ? QByteArray(rawMf) : QByteArray();
    indigoSetOption("molfile-saving-mode", "auto");
    indigoFree(clone);
    if (mfBytes.isEmpty()) return -1;

    int prevIgnoreStereo = 0;
    if (indigoGetOptionBool("ignore-stereochemistry-errors", &prevIgnoreStereo) < 0) {
        prevIgnoreStereo = 0;
    }
    indigoSetOptionBool("ignore-stereochemistry-errors", 1);
    int reloaded = indigoLoadMoleculeFromString(mfBytes.constData());
    indigoSetOptionBool("ignore-stereochemistry-errors", prevIgnoreStereo);
    if (reloaded < 0) return -1;

    collinearizeUnprotectedEzEnds(reloaded, orderedBonds, m_ezWasSpecified);
    indigoMarkEitherCisTrans(reloaded);
    return reloaded;
}

StringResult EditableMolecule::submoleculeMolfile(const QList<AtomId>& atomIds, const QList<BondId>& bondIds,
                                                  bool forNaming, QList<AtomId>* atomOrder) const {
    StringResult r;
    if (m_mol < 0) { r.error = QStringLiteral("invalid molecule"); return r; }
    activateSession();

    QSet<AtomId> effectiveAtoms(atomIds.begin(), atomIds.end());
    for (BondId bid : bondIds) {
        AtomId a = -1, b = -1;
        if (!bondEndpoints(bid, a, b)) { r.error = QStringLiteral("unknown bond id"); return r; }
        effectiveAtoms.insert(a);
        effectiveAtoms.insert(b);
    }

    QHash<AtomId, int> atomIndexLookup;
    QHash<BondId, int> bondIndexLookup;
    if (forNaming) {
        const QList<AtomId> orderedAtoms = atomIdsInIndigoOrder();
        for (int i = 0; i < orderedAtoms.size(); ++i) atomIndexLookup.insert(orderedAtoms[i], i);
        const QList<BondId> orderedBonds = bondIdsInIndigoOrder();
        for (int i = 0; i < orderedBonds.size(); ++i) bondIndexLookup.insert(orderedBonds[i], i);
    } else {
        atomIndexLookup = m_atomIdx;
        bondIndexLookup = m_bondIdx;
    }

    QList<int> vertexIdx;
    for (AtomId aid : effectiveAtoms) {
        if (!atomIndexLookup.contains(aid)) { r.error = QStringLiteral("unknown atom id"); return r; }
        vertexIdx.append(atomIndexLookup.value(aid));
        if (atomOrder) atomOrder->append(aid);
    }
    QList<int> edgeIdx;
    for (BondId bid : bondIds) {
        if (!bondIndexLookup.contains(bid)) { r.error = QStringLiteral("unknown bond id"); return r; }
        edgeIdx.append(bondIndexLookup.value(bid));
    }

    if (vertexIdx.isEmpty()) { r.error = QStringLiteral("empty selection"); return r; }

    int source = forNaming ? namingClone() : m_mol;
    if (source < 0) { r.error = QString::fromUtf8(indigoGetLastError()); return r; }
    int sub = indigoCreateEdgeSubmolecule(source, vertexIdx.size(), vertexIdx.data(), edgeIdx.size(), edgeIdx.data());
    if (forNaming) indigoFree(source);
    if (sub < 0) { r.error = QString::fromUtf8(indigoGetLastError()); return r; }

    const char* mf = indigoMolfile(sub);
    if (!mf) {
        r.error = QString::fromUtf8(indigoGetLastError());
        indigoFree(sub);
        return r;
    }
    r.success = true;
    r.value = QString::fromUtf8(mf);
    indigoFree(sub);
    return r;
}

AtomId EditableMolecule::addAtom(const QString& symbol, double x, double y) {
    if (m_mol < 0) return -1;
    activateSession();
    int a = indigoAddAtom(m_mol, symbol.toUtf8().constData());
    if (a < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return -1; }
    indigoSetXYZ(a, static_cast<float>(x), static_cast<float>(y), 0.0f);
    int idx = indigoIndex(a);
    indigoFree(a);
    AtomId id = allocVertexId();
    m_atomIdx.insert(id, idx);
    m_idxToAtom.insert(idx, id);
    return id;
}

AtomId EditableMolecule::addPseudoAtom(const QString& label, double x, double y) {
    const QString trimmed = label.trimmed();
    if (m_mol < 0 || trimmed.isEmpty()) return -1;
    activateSession();
    int a = indigoAddAtom(m_mol, trimmed.toUtf8().constData());
    if (a < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return -1; }
    indigoSetXYZ(a, static_cast<float>(x), static_cast<float>(y), 0.0f);
    int idx = indigoIndex(a);
    indigoFree(a);
    AtomId id = allocVertexId();
    m_atomIdx.insert(id, idx);
    m_idxToAtom.insert(idx, id);
    return id;
}

void EditableMolecule::purgeAtomSidecars(AtomId id) {
    m_ext.atomAAM.remove(id);
    m_ext.atomCheckWarnings.remove(id);
    m_ext.atomCheckWarningTexts.remove(id);
    m_ext.atomStereoCipLabels.remove(id);
    m_ext.atomStereoTypes.remove(id);
    m_ext.atomStereoGroups.remove(id);
    m_ext.atomRxnRoles.remove(id);
    m_ext.atomQueryLists.remove(id);
}

void EditableMolecule::purgeBondSidecars(BondId id) {
    m_ext.bondCheckWarningTexts.remove(id);
    m_ext.bondStereoCipLabels.remove(id);
    m_ext.bondReactingCenters.remove(id);
    m_ezWasSpecified.remove(id);
}

// indigoRemove alone leaves two things behind:
// - The implicit hydrogen counts of both ends, once they were asked for: erasing one methyl of
//   dimethylamine kept showing NH. Writing the bond's own order again makes Indigo count anew.
// - The cis/trans mark of a neighbouring double bond, which still points at the removed
//   substituent. After cutting CH3-CH in 2-butene every molfile and SMILES export failed
//   ("array: invalid index"), so the document could not be saved. Loading the structure derives
//   the mark from the coordinates again where it still applies. A structure without coordinates
//   is laid out first, because its geometry would otherwise be lost with the mark.
static int removeBondAndUpdateNeighbours(int mol, int bond) {
    int ends[2] = { -1, -1 };
    const int source = indigoSource(bond), destination = indigoDestination(bond);
    if (source >= 0) { ends[0] = indigoIndex(source); indigoFree(source); }
    if (destination >= 0) { ends[1] = indigoIndex(destination); indigoFree(destination); }

    // Calls fn for every double bond with a cis/trans mark at either end of the removed bond.
    auto forEachMarkedBond = [mol, &ends](auto fn) {
        for (int end : ends) {
            const int atom = end >= 0 ? indigoGetAtom(mol, end) : -1;
            if (atom < 0) continue;
            const int neighbours = indigoIterateNeighbors(atom);
            int neighbour;
            while (neighbours >= 0 && (neighbour = indigoNext(neighbours)) > 0) {
                const int other = indigoBond(neighbour);
                if (other >= 0) {
                    const int stereo = indigoBondStereo(other);
                    if (stereo == INDIGO_CIS || stereo == INDIGO_TRANS) fn(other);
                    indigoFree(other);
                }
                indigoFree(neighbour);
            }
            if (neighbours >= 0) indigoFree(neighbours);
            indigoFree(atom);
        }
    };
    bool marked = false;
    forEachMarkedBond([&marked](int) { marked = true; });
    if (marked && indigoHasCoord(mol) <= 0) indigoLayout(mol);

    indigoSetBondOrder(bond, indigoBondOrder(bond));
    const int removed = indigoRemove(bond);
    if (removed < 0) return removed;
    forEachMarkedBond([](int other) { indigoResetStereo(other); });
    return removed;
}

// Takes the atom out of every attachment point and leaves the other atoms as they are.
// Two probe-confirmed Indigo API quirks make this harder than it looks:
// (1) indigoClearAttachmentPoints only accepts the MOLECULE handle, not an atom handle (passing
// an atom handle fails with -1) -- and it wipes every atom's attachment points, not just one.
// (2) indigoSetAttachmentPoint ADDS the atom to a new order rather than replacing any existing
// one (an atom set to order 1 then order 2 ends up a member of BOTH orders). So this captures
// every OTHER atom's (order, atomIdx) pairs, clears the whole molecule's attachment points and
// re-applies the captured pairs.
static bool clearAttachmentPointsOf(int mol, int targetIdx) {
    const int maxOrder = indigoCountAttachmentPoints(mol);
    QList<std::pair<int, int>> others; // (order, atomIdx), excludes targetIdx
    bool found = false;
    for (int ord = 1; ord <= maxOrder; ++ord) {
        int iter = indigoIterateAttachmentPoints(mol, ord);
        if (iter < 0) continue;
        int h;
        while ((h = indigoNext(iter)) > 0) {
            int idx = indigoIndex(h);
            indigoFree(h);
            if (idx != targetIdx) others.append({ord, idx});
            else found = true;
        }
        indigoFree(iter);
    }
    if (!found) return true;
    if (indigoClearAttachmentPoints(mol) < 0) return false;
    for (const auto& pr : others) {
        int atomHandle = indigoGetAtom(mol, pr.second);
        if (atomHandle >= 0) {
            indigoSetAttachmentPoint(atomHandle, pr.first);
            indigoFree(atomHandle);
        }
    }
    return true;
}

bool EditableMolecule::removeAtom(AtomId id) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int idx = m_atomIdx.value(id);
    int a = indigoGetAtom(m_mol, idx);
    if (a < 0) return false;

    // Record which bond indices die with this atom BEFORE removal, by
    // scanning all bonds for ones touching idx.
    QList<BondId> deadBonds;
    QList<int> deadBondIdx;
    for (auto it = m_bondIdx.constBegin(); it != m_bondIdx.constEnd(); ++it) {
        int b = indigoGetBond(m_mol, it.value());
        if (b < 0) continue;
        int src = indigoSource(b), dst = indigoDestination(b);
        int srcIdx = (src >= 0) ? indigoIndex(src) : -1;
        int dstIdx = (dst >= 0) ? indigoIndex(dst) : -1;
        if (src >= 0) indigoFree(src);
        if (dst >= 0) indigoFree(dst);
        indigoFree(b);
        if (srcIdx == idx || dstIdx == idx) {
            deadBonds.append(it.key());
            deadBondIdx.append(it.value());
        }
    }

    // Bonds first, so that the neighbours' hydrogens are counted again.
    for (int bondIdx : deadBondIdx) {
        int b = indigoGetBond(m_mol, bondIdx);
        if (b < 0) continue;
        removeBondAndUpdateNeighbours(m_mol, b);
        indigoFree(b);
    }

    // Indigo keeps the radical and the attachment points under the index of a removed atom and
    // hands them to the next new atom, which takes that index.
    indigoSetRadical(a, 0);
    clearAttachmentPointsOf(m_mol, idx);

    if (indigoRemove(a) < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        indigoFree(a);
        return false;
    }
    m_atomIdx.remove(id);
    purgeAtomSidecars(id);
    for (BondId bid : deadBonds) {
        m_bondIdx.remove(bid);
        purgeBondSidecars(bid);
    }
    rebuildIndexTables();
    indigoFree(a);
    return true;
}

BondId EditableMolecule::addBond(AtomId a, AtomId b, int order) {
    if (m_mol < 0 || !m_atomIdx.contains(a) || !m_atomIdx.contains(b)) return -1;
    activateSession();
    int ha = indigoGetAtom(m_mol, m_atomIdx.value(a));
    int hb = indigoGetAtom(m_mol, m_atomIdx.value(b));
    if (ha < 0 || hb < 0) {
        if (ha >= 0) indigoFree(ha);
        if (hb >= 0) indigoFree(hb);
        return -1;
    }
    int bond = indigoAddBond(ha, hb, order);
    indigoFree(ha); indigoFree(hb);
    if (bond < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return -1; }
    int idx = indigoIndex(bond);
    indigoFree(bond);
    BondId id = m_nextBondId++;
    m_bondIdx.insert(id, idx);
    m_idxToBond.insert(idx, id);
    return id;
}

bool EditableMolecule::removeBond(BondId id) {
    if (m_mol < 0 || !m_bondIdx.contains(id)) return false;
    activateSession();
    int b = indigoGetBond(m_mol, m_bondIdx.value(id));
    if (b < 0) return false;
    if (removeBondAndUpdateNeighbours(m_mol, b) < 0) { indigoFree(b); return false; }
    m_bondIdx.remove(id);
    purgeBondSidecars(id);
    rebuildIndexTables();
    indigoFree(b);
    return true;
}

QString EditableMolecule::atomSymbol(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return {};
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return {};
    const char* rawSym = indigoSymbol(a);
    QString s = rawSym ? QString::fromUtf8(rawSym) : QString();
    indigoFree(a);
    return s;
}

bool EditableMolecule::atomPos(AtomId id, double& x, double& y) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    float* xyz = indigoXYZ(a);
    if (!xyz) { indigoFree(a); return false; }
    x = xyz[0]; y = xyz[1];
    indigoFree(a);
    return true;
}

bool EditableMolecule::setAtomPos(AtomId id, double x, double y) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    bool ok = indigoSetXYZ(a, static_cast<float>(x), static_cast<float>(y), 0.0f) >= 0;
    indigoFree(a);
    return ok;
}

int EditableMolecule::scaleAllCoordinates(double factor, double centerX, double centerY) {
    if (m_mol < 0 || factor == 1.0) return 0;
    
    activateSession();
    int count = 0;
    
    for (AtomId id : m_atomIdx.keys()) {
        double x, y;
        if (atomPos(id, x, y)) {
            // Scale relative to center point
            double newX = centerX + (x - centerX) * factor;
            double newY = centerY + (y - centerY) * factor;
            if (setAtomPos(id, newX, newY)) {
                count++;
            }
        }
    }

    scaleExtensionGeometry(factor, centerX, centerY);
    return count;
}

void EditableMolecule::scaleExtensionGeometry(double factor, double centerX, double centerY) {
    if (factor == 1.0) return;
    auto sx = [&](double x) { return centerX + (x - centerX) * factor; };
    auto sy = [&](double y) { return centerY + (y - centerY) * factor; };
    for (auto it = m_ext.texts.begin(); it != m_ext.texts.end(); ++it) {
        it->x = sx(it->x); it->y = sy(it->y);
    }
    for (auto it = m_ext.rxnArrows.begin(); it != m_ext.rxnArrows.end(); ++it) {
        it->x1 = sx(it->x1); it->y1 = sy(it->y1);
        it->x2 = sx(it->x2); it->y2 = sy(it->y2);
        if (it->hasCurvature) { it->curvatureX = sx(it->curvatureX); it->curvatureY = sy(it->curvatureY); }
    }
    for (auto it = m_ext.rxnPluses.begin(); it != m_ext.rxnPluses.end(); ++it) {
        it->x = sx(it->x); it->y = sy(it->y);
    }
    for (auto it = m_ext.multitailArrows.begin(); it != m_ext.multitailArrows.end(); ++it) {
        QList<double>& pts = it->headAndTails;
        for (int i = 0; i + 1 < pts.size(); i += 2) { pts[i] = sx(pts[i]); pts[i + 1] = sy(pts[i + 1]); }
    }
    for (auto it = m_ext.images.begin(); it != m_ext.images.end(); ++it) {
        it->x = sx(it->x); it->y = sy(it->y);
        it->w *= factor; it->h *= factor;
    }
    for (BracketBox& b : m_ext.brackets) {
        b.minX = sx(b.minX); b.minY = sy(b.minY);
        b.maxX = sx(b.maxX); b.maxY = sy(b.maxY);
    }
}

QPointF EditableMolecule::computeCentroid() const {
    if (m_mol < 0 || m_atomIdx.isEmpty()) return QPointF(0, 0);
    
    const_cast<EditableMolecule*>(this)->activateSession();
    
    double sumX = 0, sumY = 0;
    int count = 0;
    
    for (AtomId id : m_atomIdx.keys()) {
        double x, y;
        if (const_cast<EditableMolecule*>(this)->atomPos(id, x, y)) {
            sumX += x;
            sumY += y;
            count++;
        }
    }
    
    if (count == 0) return QPointF(0, 0);
    return QPointF(sumX / count, sumY / count);
}

int EditableMolecule::atomCharge(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return 0;
    int charge = 0;
    indigoGetCharge(a, &charge);
    indigoFree(a);
    return charge;
}

bool EditableMolecule::setAtomCharge(AtomId id, int charge) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    int radical = 0;
    indigoGetRadical(a, &radical);
    bool ok = indigoSetCharge(a, charge) >= 0;
    if (radical != 0) indigoSetRadical(a, radical); // setting the charge clears it
    indigoFree(a);
    return ok;
}

int EditableMolecule::atomIsotope(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return 0;
    int iso = indigoIsotope(a);
    indigoFree(a);
    return iso > 0 ? iso : 0;
}

bool EditableMolecule::setAtomIsotope(AtomId id, int isotope) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    bool ok = indigoSetIsotope(a, isotope) >= 0;
    indigoFree(a);
    return ok;
}

int EditableMolecule::atomRadical(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return 0;
    int radical = 0;
    indigoGetRadical(a, &radical);
    indigoFree(a);
    return radical;
}

bool EditableMolecule::setAtomRadical(AtomId id, int radical) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    bool ok = indigoSetRadical(a, radical) >= 0;
    indigoFree(a);
    return ok;
}

int EditableMolecule::atomExplicitValence(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return -1;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return -1;
    int valence = -1;
    int ok = indigoGetExplicitValence(a, &valence);
    indigoFree(a);
    return ok > 0 ? valence : -1;
}

bool EditableMolecule::setAtomExplicitValence(AtomId id, int valence) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    // A negative value means "no explicit valence"; storing it as a number would fix the count at 0 H.
    bool ok = (valence < 0 ? indigoResetExplicitValence(a) : indigoSetExplicitValence(a, valence)) >= 0;
    indigoFree(a);
    return ok;
}

bool EditableMolecule::setAtomLabel(AtomId id, const QString& newSymbol) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    // Read every attribute indigoResetAtom might not preserve BEFORE resetting,
    // since its effect on charge/isotope/radical/explicit valence is unverified
    // and must not be assumed. Re-apply them unconditionally after a successful
    // reset -- a harmless no-op if it turns out they were already preserved.
    int oldCharge = 0; indigoGetCharge(a, &oldCharge);
    int oldIsotope = indigoIsotope(a); if (oldIsotope < 0) oldIsotope = 0;
    int oldRadical = 0; indigoGetRadical(a, &oldRadical);
    int oldValence = -1; bool hadValence = indigoGetExplicitValence(a, &oldValence) > 0;
    const char* oldSymbolRaw = indigoSymbol(a);
    QString oldSymbol = oldSymbolRaw ? QString::fromUtf8(oldSymbolRaw) : QString();

    int result = indigoResetAtom(a, newSymbol.toUtf8().constData());
    if (result < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        indigoFree(a);
        return false;
    }
    // indigoResetAtom does not validate the symbol against the periodic table --
    // an unrecognized string (spike-confirmed: tests/editable_molecule_test.cpp
    // Test 9) silently succeeds as a pseudo-atom label instead of failing. Detect
    // that case via indigoIsPseudoatom and revert to the original symbol, since
    // this class (like plain Indigo molecule handles generally) does not support
    // pseudo-atoms/R-sites.
    if (indigoIsPseudoatom(a)) {
        indigoResetAtom(a, oldSymbol.toUtf8().constData());
        indigoSetCharge(a, oldCharge);
        indigoSetIsotope(a, oldIsotope);
        indigoSetRadical(a, oldRadical);
        if (hadValence) indigoSetExplicitValence(a, oldValence);
        indigoFree(a);
        return false;
    }
    indigoSetCharge(a, oldCharge);
    indigoSetIsotope(a, oldIsotope);
    indigoSetRadical(a, oldRadical);
    if (hadValence) indigoSetExplicitValence(a, oldValence);
    m_ext.atomQueryLists.remove(id);
    indigoFree(a);
    return true;
}

bool EditableMolecule::setBondOrderValue(BondId id, int order) {
    if (m_mol < 0 || !m_bondIdx.contains(id)) return false;
    activateSession();
    int b = indigoGetBond(m_mol, m_bondIdx.value(id));
    if (b < 0) return false;
    bool ok = indigoSetBondOrder(b, order) >= 0;
    indigoFree(b);
    return ok;
}

int EditableMolecule::atomAttachmentOrder(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int targetIdx = m_atomIdx.value(id);
    int maxOrder = indigoCountAttachmentPoints(m_mol);
    for (int order = 1; order <= maxOrder; ++order) {
        int iter = indigoIterateAttachmentPoints(m_mol, order);
        if (iter < 0) continue;
        int h;
        while ((h = indigoNext(iter)) > 0) {
            int idx = indigoIndex(h);
            indigoFree(h);
            if (idx == targetIdx) {
                indigoFree(iter);
                return order;
            }
        }
        indigoFree(iter);
    }
    return 0;
}

bool EditableMolecule::setAtomAttachmentOrder(AtomId id, int order) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int targetIdx = m_atomIdx.value(id);

    if (!clearAttachmentPointsOf(m_mol, targetIdx)) return false;

    if (order > 0) {
        int a = indigoGetAtom(m_mol, targetIdx);
        if (a < 0) return false;
        bool ok = indigoSetAttachmentPoint(a, order) >= 0;
        indigoFree(a);
        if (!ok) return false;
    }
    reloadForHydrogenCounts();
    return true;
}

// An attachment point takes the place of one hydrogen, but Indigo counts it only while loading a
// file. Loading the structure again gives the count that the saved file will show.
void EditableMolecule::reloadForHydrogenCounts() {
    const QList<AtomId> atomOrder = atomIdsInIndigoOrder();
    const QList<BondId> bondOrder = bondIdsInIndigoOrder();
    const QList<SGroupId> sgroupOrder = sgroupIdsInIndigoOrder();
    const StringResult mf = toMolfile();
    if (!mf.success) return;
    activateSession();
    indigoSetOptionBool("ignore-stereochemistry-errors", 1); // see setBondStereo
    const int reloaded = indigoLoadMoleculeFromString(mf.value.toUtf8().constData());
    indigoSetOptionBool("ignore-stereochemistry-errors", 0);
    if (reloaded < 0) return;
    if (indigoCountAtoms(reloaded) != atomOrder.size() || indigoCountBonds(reloaded) != bondOrder.size()) {
        indigoFree(reloaded);
        return;
    }
    adoptReloaded(reloaded, atomOrder, bondOrder, sgroupOrder);
}

// Indigo keeps a hydrogen count per atom and does not drop it when a neighbour is turned
// into an atom list. A hydrogen atom that becomes a list would still be counted on the atom
// next to it. Setting each neighbour's charge to its present value makes Indigo count again.
static void recountNeighbourHydrogens(int atom) {
    const int neighbours = indigoIterateNeighbors(atom);
    int neighbour;
    while (neighbours >= 0 && (neighbour = indigoNext(neighbours)) > 0) {
        int charge = 0;
        if (indigoGetCharge(neighbour, &charge) > 0) indigoSetCharge(neighbour, charge);
        indigoFree(neighbour);
    }
    if (neighbours >= 0) indigoFree(neighbours);
}

bool EditableMolecule::setAtomQueryList(AtomId id, const QString& labelsCsv, bool notList) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();

    QList<int> atomicNumbers;
    const QStringList labels = labelsCsv.split(QLatin1Char(','), Qt::SkipEmptyParts);
    for (const QString& rawLabel : labels) {
        const QString label = rawLabel.trimmed();
        if (label.isEmpty()) continue;
        // Element-symbol -> atomic-number lookup via a throwaway atom on the
        // real molecule (removed immediately) rather than a ported periodic
        // table -- Indigo already knows what a valid element symbol is.
        int probe = indigoAddAtom(m_mol, label.toUtf8().constData());
        if (probe < 0) continue;  // not a valid element symbol; skip, matching _makeAtomList's filter
        int number = indigoAtomicNumber(probe);
        indigoRemove(probe);
        indigoFree(probe);
        if (number > 0 && !atomicNumbers.contains(number)) atomicNumbers.append(number);
    }
    if (atomicNumbers.isEmpty()) return false;  // matches _makeAtomList returning null on zero valid labels

    return setAtomQueryListFromNumbers(id, atomicNumbers, notList);
}

bool EditableMolecule::setAtomQueryListFromNumbers(AtomId id, const QList<int>& atomicNumbers, bool notList) {
    if (m_mol < 0 || !m_atomIdx.contains(id) || atomicNumbers.isEmpty()) return false;
    activateSession();
    // Cannot go through the public setAtomLabel() here: "L#" is itself a
    // pseudo-atom label (probe-confirmed: indigoResetAtom(a, "L#") makes
    // indigoIsPseudoatom(a) true), and setAtomLabel deliberately REJECTS any
    // reset that produces a pseudoatom (see its own comment) to reject
    // garbage/R-group input for ordinary label changes. "L#" is this class's
    // one legitimate internal pseudo-label use (the query-list sentinel), so
    // it's applied directly via indigoResetAtom, bypassing that rejection.
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    int oldCharge = 0; indigoGetCharge(a, &oldCharge);
    int oldRadical = 0; indigoGetRadical(a, &oldRadical);
    if (indigoResetAtom(a, "L#") < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        indigoFree(a);
        return false;
    }
    indigoSetCharge(a, oldCharge);
    indigoSetRadical(a, oldRadical);
    // A list atom in a molfile has no isotope and no explicit valence, so neither is kept here:
    // the canvas then shows what the file will hold.
    indigoSetIsotope(a, 0);
    indigoResetExplicitValence(a);
    recountNeighbourHydrogens(a);
    indigoFree(a);

    AtomQueryList list;
    list.atomicNumbers = atomicNumbers;
    list.notList = notList;
    m_ext.atomQueryLists.insert(id, list);
    return true;
}

bool EditableMolecule::clearAtomQueryList(AtomId id, const QString& fallbackLabel) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    if (!m_ext.atomQueryLists.contains(id)) return false;
    if (!setAtomLabel(id, fallbackLabel)) return false;
    m_ext.atomQueryLists.remove(id);
    return true;
}

bool EditableMolecule::hasAtomQueryList(AtomId id) const {
    return m_ext.atomQueryLists.contains(id);
}

QList<int> EditableMolecule::atomQueryListNumbers(AtomId id) const {
    return m_ext.atomQueryLists.value(id).atomicNumbers;
}

bool EditableMolecule::atomQueryListIsNotList(AtomId id) const {
    return m_ext.atomQueryLists.value(id).notList;
}

int EditableMolecule::bondOrder(BondId id) const {
    if (m_mol < 0 || !m_bondIdx.contains(id)) return -1;
    activateSession();
    int b = indigoGetBond(m_mol, m_bondIdx.value(id));
    if (b < 0) return -1;
    int order = indigoBondOrder(b);
    indigoFree(b);
    return order;
}

bool EditableMolecule::bondEndpoints(BondId id, AtomId& a, AtomId& b) const {
    if (m_mol < 0 || !m_bondIdx.contains(id)) return false;
    activateSession();
    int bond = indigoGetBond(m_mol, m_bondIdx.value(id));
    if (bond < 0) return false;
    int src = indigoSource(bond), dst = indigoDestination(bond);
    if (src < 0 || dst < 0) {
        if (src >= 0) indigoFree(src);
        if (dst >= 0) indigoFree(dst);
        indigoFree(bond);
        return false;
    }
    int srcIdx = indigoIndex(src), dstIdx = indigoIndex(dst);
    indigoFree(src); indigoFree(dst); indigoFree(bond);
    AtomId foundA = m_idxToAtom.value(srcIdx, -1);
    AtomId foundB = m_idxToAtom.value(dstIdx, -1);
    if (foundA < 0 || foundB < 0) return false;
    a = foundA;
    b = foundB;
    return true;
}

// Walks atom a's Indigo adjacency (O(degree)) rather than scanning every bond.
BondId EditableMolecule::findBond(AtomId a, AtomId b) const {
    if (m_mol < 0 || !m_atomIdx.contains(a) || !m_atomIdx.contains(b)) return -1;
    activateSession();
    const int atom = indigoGetAtom(m_mol, m_atomIdx.value(a));
    if (atom < 0) return -1;
    const int targetIdx = m_atomIdx.value(b);
    BondId found = -1;
    const int iter = indigoIterateNeighbors(atom);
    if (iter >= 0) {
        int nei;
        while (found < 0 && (nei = indigoNext(iter)) > 0) {
            if (indigoIndex(nei) == targetIdx) {
                const int bond = indigoBond(nei);
                if (bond >= 0) {
                    found = m_idxToBond.value(indigoIndex(bond), -1);
                    indigoFree(bond);
                }
            }
            indigoFree(nei);
        }
        indigoFree(iter);
    }
    indigoFree(atom);
    return found;
}

QList<AtomId> EditableMolecule::atomIds() const {
    auto k = m_atomIdx.keys();
    std::sort(k.begin(), k.end());
    return k;
}

QList<BondId> EditableMolecule::bondIds() const {
    auto k = m_bondIdx.keys();
    std::sort(k.begin(), k.end());
    return k;
}

void EditableMolecule::rebuildIndexTables() {
    activateSession();
    // Pair by previous index order, not id order: Indigo reuses freed indices,
    // so a newer id can sit on a lower index.
    QList<AtomId> aIds = m_atomIdx.keys();
    std::sort(aIds.begin(), aIds.end(), [this](AtomId l, AtomId r) { return m_atomIdx.value(l) < m_atomIdx.value(r); });
    QList<int> aIdx;
    int iter = indigoIterateAtoms(m_mol);
    if (iter >= 0) {
        int h;
        while ((h = indigoNext(iter)) > 0) { aIdx.append(indigoIndex(h)); indigoFree(h); }
        indigoFree(iter);
    }
    if (aIds.size() == aIdx.size())
        for (int i = 0; i < aIds.size(); ++i) m_atomIdx[aIds[i]] = aIdx[i];

    m_idxToAtom.clear();
    for (auto it = m_atomIdx.constBegin(); it != m_atomIdx.constEnd(); ++it) m_idxToAtom.insert(it.value(), it.key());

    QList<BondId> bIds = m_bondIdx.keys();
    std::sort(bIds.begin(), bIds.end(), [this](BondId l, BondId r) { return m_bondIdx.value(l) < m_bondIdx.value(r); });
    QList<int> bIdx;
    iter = indigoIterateBonds(m_mol);
    if (iter >= 0) {
        int h;
        while ((h = indigoNext(iter)) > 0) { bIdx.append(indigoIndex(h)); indigoFree(h); }
        indigoFree(iter);
    }
    if (bIds.size() == bIdx.size())
        for (int i = 0; i < bIds.size(); ++i) m_bondIdx[bIds[i]] = bIdx[i];

    m_idxToBond.clear();
    for (auto it = m_bondIdx.constBegin(); it != m_bondIdx.constEnd(); ++it) m_idxToBond.insert(it.value(), it.key());

    // Sgroup indices do NOT shift/compact on removal (confirmed by direct probe,
    // both for explicit indigoRemove and indirect indigoRemoveAtoms auto-cleanup paths)
    // -- unlike atom/bond indices, no reassignment is needed for survivors. But a sgroup
    // CAN be auto-removed entirely as a side effect of removing all its member atoms, and
    // nothing else in this class ever re-validates m_sgroupIdx against that. Prune any
    // entry that no longer resolves.
    QList<SGroupId> sIds = m_sgroupIdx.keys();
    for (SGroupId sid : sIds) {
        int s = indigoGetSuperatom(m_mol, m_sgroupIdx.value(sid));
        if (s < 0) {
            m_sgroupIdx.remove(sid);
            m_sgroupExpanded.remove(sid);
            m_sgroupLabels.remove(sid);
        } else {
            indigoFree(s);
        }
    }
}

void EditableMolecule::setName(const QString& n) { m_ext.name = n; }
QString EditableMolecule::name() const { return m_ext.name; }

int EditableMolecule::addTextAnnotation(double x, double y, const QString& content) {
    TextId id = m_ext.nextTextId++;
    m_ext.texts.insert(id, {x, y, content});
    return id;
}
int EditableMolecule::textAnnotationCount() const { return m_ext.texts.size(); }

int EditableMolecule::addRxnArrow(double x1, double y1, double x2, double y2) {
    RxnArrowId id = m_ext.nextRxnArrowId++;
    m_ext.rxnArrows.insert(id, {x1, y1, x2, y2});
    return id;
}
int EditableMolecule::rxnArrowCount() const { return m_ext.rxnArrows.size(); }

int EditableMolecule::addRxnPlus(double x, double y) {
    RxnPlusId id = m_ext.nextRxnPlusId++;
    m_ext.rxnPluses.insert(id, {x, y});
    return id;
}
int EditableMolecule::rxnPlusCount() const { return m_ext.rxnPluses.size(); }

int EditableMolecule::addMultitailArrow(const QList<double>& headAndTails) {
    MultitailArrowId id = m_ext.nextMultitailArrowId++;
    m_ext.multitailArrows.insert(id, {headAndTails});
    return id;
}
int EditableMolecule::multitailArrowCount() const { return m_ext.multitailArrows.size(); }

int EditableMolecule::addImage(double x, double y, double w, double h, const QByteArray& pngData) {
    ImageId id = m_ext.nextImageId++;
    m_ext.images.insert(id, {x, y, w, h, pngData});
    return id;
}
int EditableMolecule::imageCount() const { return m_ext.images.size(); }

bool EditableMolecule::removeTextAnnotation(TextId id) { return m_ext.texts.remove(id) > 0; }
bool EditableMolecule::removeRxnArrow(RxnArrowId id) { return m_ext.rxnArrows.remove(id) > 0; }
bool EditableMolecule::removeRxnPlus(RxnPlusId id) { return m_ext.rxnPluses.remove(id) > 0; }
bool EditableMolecule::removeMultitailArrow(MultitailArrowId id) { return m_ext.multitailArrows.remove(id) > 0; }
bool EditableMolecule::removeImage(ImageId id) { return m_ext.images.remove(id) > 0; }
QList<RxnArrowId> EditableMolecule::rxnArrowIds() const {
    auto k = m_ext.rxnArrows.keys();
    std::sort(k.begin(), k.end());
    return k;
}
QList<RxnPlusId> EditableMolecule::rxnPlusIds() const {
    auto k = m_ext.rxnPluses.keys();
    std::sort(k.begin(), k.end());
    return k;
}
QList<MultitailArrowId> EditableMolecule::multitailArrowIds() const {
    auto k = m_ext.multitailArrows.keys();
    std::sort(k.begin(), k.end());
    return k;
}

QList<TextId> EditableMolecule::textAnnotationIds() const {
    auto k = m_ext.texts.keys();
    std::sort(k.begin(), k.end());
    return k;
}
QList<ImageId> EditableMolecule::imageIds() const {
    auto k = m_ext.images.keys();
    std::sort(k.begin(), k.end());
    return k;
}

bool EditableMolecule::textAnnotationContent(TextId id, double& x, double& y, QString& content, bool& bold, bool& italic) const {
    if (!m_ext.texts.contains(id)) return false;
    const TextAnnotation& t = m_ext.texts.value(id);
    x = t.x; y = t.y; content = t.content; bold = t.bold; italic = t.italic;
    return true;
}

bool EditableMolecule::setTextAnnotation(TextId id, const QString& content, bool bold, bool italic) {
    if (!m_ext.texts.contains(id)) return false;
    TextAnnotation& t = m_ext.texts[id];
    t.content = content; t.bold = bold; t.italic = italic;
    return true;
}

bool EditableMolecule::imageData(ImageId id, double& x, double& y, double& w, double& h, QByteArray& pngData) const {
    if (!m_ext.images.contains(id)) return false;
    const ImageRef& img = m_ext.images.value(id);
    x = img.x; y = img.y; w = img.w; h = img.h; pngData = img.pngData;
    return true;
}

bool EditableMolecule::rxnArrowEndpoints(RxnArrowId id, double& x1, double& y1, double& x2, double& y2) const {
    if (!m_ext.rxnArrows.contains(id)) return false;
    const RxnArrow& a = m_ext.rxnArrows[id];
    x1 = a.x1; y1 = a.y1; x2 = a.x2; y2 = a.y2;
    return true;
}

bool EditableMolecule::setRxnArrowEndpoints(RxnArrowId id, double x1, double y1, double x2, double y2) {
    auto it = m_ext.rxnArrows.find(id);
    if (it == m_ext.rxnArrows.end()) return false;
    it->x1 = x1;
    it->y1 = y1;
    it->x2 = x2;
    it->y2 = y2;
    return true;
}

bool EditableMolecule::rxnPlusPos(RxnPlusId id, double& x, double& y) const {
    if (!m_ext.rxnPluses.contains(id)) return false;
    const RxnPlus& p = m_ext.rxnPluses[id];
    x = p.x; y = p.y;
    return true;
}

bool EditableMolecule::setRxnPlusPos(RxnPlusId id, double x, double y) {
    if (!m_ext.rxnPluses.contains(id)) return false;
    m_ext.rxnPluses[id] = {x, y};
    return true;
}

QList<double> EditableMolecule::multitailArrowPoints(MultitailArrowId id) const {
    if (!m_ext.multitailArrows.contains(id)) return {};
    return m_ext.multitailArrows[id].headAndTails;
}

bool EditableMolecule::setMultitailArrowPoints(MultitailArrowId id, const QList<double>& points) {
    if (!m_ext.multitailArrows.contains(id)) return false;
    m_ext.multitailArrows[id].headAndTails = points;
    return true;
}

bool EditableMolecule::imageRect(ImageId id, double& x, double& y, double& w, double& h) const {
    if (!m_ext.images.contains(id)) return false;
    const ImageRef& im = m_ext.images[id];
    x = im.x; y = im.y; w = im.w; h = im.h;
    return true;
}

bool EditableMolecule::setImageRect(ImageId id, double x, double y, double w, double h) {
    if (!m_ext.images.contains(id)) return false;
    ImageRef& im = m_ext.images[id];
    im.x = x; im.y = y; im.w = w; im.h = h;   // pngData deliberately preserved
    return true;
}

void EditableMolecule::setStereoFlag(int fragmentIndex, int flag) { m_ext.stereoFlags.insert(fragmentIndex, flag); }
int EditableMolecule::stereoFlag(int fragmentIndex) const { return m_ext.stereoFlags.value(fragmentIndex, -1); }

void EditableMolecule::setAtomAAM(AtomId id, int mapNumber) { m_ext.atomAAM.insert(id, mapNumber); }
int EditableMolecule::atomAAM(AtomId id) const { return m_ext.atomAAM.value(id, 0); }

void EditableMolecule::setAtomCheckWarning(AtomId id, bool warn) { m_ext.atomCheckWarnings.insert(id, warn); }
bool EditableMolecule::atomCheckWarning(AtomId id) const { return m_ext.atomCheckWarnings.value(id, false); }

int EditableMolecule::addDataSGroup(const QList<AtomId>& atoms, const QString& description, const QString& data) {
    if (m_mol < 0) return -1;
    activateSession();
    QList<int> idx;
    for (AtomId id : atoms) {
        if (!m_atomIdx.contains(id)) return -1;
        idx.append(m_atomIdx.value(id));
    }
    int sg = indigoAddDataSGroup(m_mol, static_cast<int>(idx.size()), idx.data(), 0, nullptr,
                                 description.toUtf8().constData(), data.toUtf8().constData());
    if (sg < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return -1; }
    int sgIdx = indigoIndex(sg);
    indigoFree(sg);
    return sgIdx;
}

int EditableMolecule::dataSGroupCount() const {
    if (m_mol < 0) return 0;
    activateSession();
    int n = 0;
    int iter = indigoIterateDataSGroups(m_mol);
    if (iter >= 0) {
        int h;
        while ((h = indigoNext(iter)) > 0) { ++n; indigoFree(h); }
        indigoFree(iter);
    }
    return n;
}

MoleculeSnapshot EditableMolecule::snapshot() const {
    MoleculeSnapshot s;
    if (m_mol < 0) return s;
    activateSession();
    s.m_clone = indigoClone(m_mol);
    s.m_session = m_session;
    s.m_ext = m_ext;
    // indigoClone renumbers without gaps, so store each entity's index in the clone.
    // Walk the live molecule and the clone in step to pair them.
    auto liveToClone = [](int liveIter, int cloneIter) {
        QHash<int, int> map;
        int a = 0, b = 0;
        while (liveIter >= 0 && cloneIter >= 0 &&
               (a = indigoNext(liveIter)) > 0 && (b = indigoNext(cloneIter)) > 0) {
            map.insert(indigoIndex(a), indigoIndex(b));
            indigoFree(a); indigoFree(b);
            a = b = 0;
        }
        if (a > 0) indigoFree(a);
        if (liveIter >= 0) indigoFree(liveIter);
        if (cloneIter >= 0) indigoFree(cloneIter);
        return map;
    };
    auto remap = [](const QHash<int, int>& idToIdx, const QHash<int, int>& map) {
        QHash<int, int> out;
        for (auto it = idToIdx.constBegin(); it != idToIdx.constEnd(); ++it)
            if (map.contains(it.value())) out.insert(it.key(), map.value(it.value()));
        return out;
    };
    s.m_atomIdx = remap(m_atomIdx, liveToClone(indigoIterateAtoms(m_mol), indigoIterateAtoms(s.m_clone)));
    s.m_bondIdx = remap(m_bondIdx, liveToClone(indigoIterateBonds(m_mol), indigoIterateBonds(s.m_clone)));
    s.m_nextAtomId = m_nextAtomId;
    s.m_nextBondId = m_nextBondId;
    s.m_sgroupIdx = remap(m_sgroupIdx, liveToClone(indigoIterateSuperatoms(m_mol), indigoIterateSuperatoms(s.m_clone)));
    s.m_sgroupExpanded = m_sgroupExpanded;
    s.m_nextSGroupId = m_nextSGroupId;
    s.m_sgroupLabels = m_sgroupLabels;
    s.m_ezWasSpecified = m_ezWasSpecified;
    return s;
}

bool EditableMolecule::restore(const MoleculeSnapshot& snap) {
    if (!snap.isValid() || snap.m_session != m_session) return false;
    activateSession();
    int fresh = indigoClone(snap.m_clone);
    if (fresh < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return false; }
    if (m_mol >= 0) indigoFree(m_mol);
    m_mol = fresh;
    const TextId prevNextTextId = m_ext.nextTextId;
    const RxnArrowId prevNextRxnArrowId = m_ext.nextRxnArrowId;
    const RxnPlusId prevNextRxnPlusId = m_ext.nextRxnPlusId;
    const MultitailArrowId prevNextMultitailArrowId = m_ext.nextMultitailArrowId;
    const ImageId prevNextImageId = m_ext.nextImageId;
    m_ext = snap.m_ext;
    m_ext.nextTextId = std::max(prevNextTextId, m_ext.nextTextId);
    m_ext.nextRxnArrowId = std::max(prevNextRxnArrowId, m_ext.nextRxnArrowId);
    m_ext.nextRxnPlusId = std::max(prevNextRxnPlusId, m_ext.nextRxnPlusId);
    m_ext.nextMultitailArrowId = std::max(prevNextMultitailArrowId, m_ext.nextMultitailArrowId);
    m_ext.nextImageId = std::max(prevNextImageId, m_ext.nextImageId);
    m_atomIdx = snap.m_atomIdx;
    m_bondIdx = snap.m_bondIdx;
    // index->id maps are not in the snapshot; rebuild them
    m_idxToAtom.clear();
    for (auto it = m_atomIdx.constBegin(); it != m_atomIdx.constEnd(); ++it) m_idxToAtom.insert(it.value(), it.key());
    m_idxToBond.clear();
    for (auto it = m_bondIdx.constBegin(); it != m_bondIdx.constEnd(); ++it) m_idxToBond.insert(it.value(), it.key());
    if (snap.m_nextAtomId > m_nextAtomId) m_nextAtomId = snap.m_nextAtomId;
    if (snap.m_nextBondId > m_nextBondId) m_nextBondId = snap.m_nextBondId;
    m_sgroupIdx = snap.m_sgroupIdx;
    m_sgroupExpanded = snap.m_sgroupExpanded;
    if (snap.m_nextSGroupId > m_nextSGroupId) m_nextSGroupId = snap.m_nextSGroupId;
    const int nextVertex = std::max(m_nextAtomId, m_nextSGroupId);
    m_nextAtomId = nextVertex;
    m_nextSGroupId = nextVertex;
    m_sgroupLabels = snap.m_sgroupLabels;
    m_ezWasSpecified = snap.m_ezWasSpecified;
    return true;
}

EditableMolecule::IdCounters EditableMolecule::idCounters() const {
    return { m_nextAtomId, m_nextBondId, m_nextSGroupId, m_ext.nextTextId, m_ext.nextRxnArrowId,
             m_ext.nextRxnPlusId, m_ext.nextMultitailArrowId, m_ext.nextImageId };
}

void EditableMolecule::setIdCounters(const IdCounters& c) {
    const int nextVertex = std::max(c.atom, c.sgroup);
    m_nextAtomId = nextVertex; m_nextBondId = c.bond; m_nextSGroupId = nextVertex;
    m_ext.nextTextId = c.text; m_ext.nextRxnArrowId = c.rxnArrow; m_ext.nextRxnPlusId = c.rxnPlus;
    m_ext.nextMultitailArrowId = c.multitailArrow; m_ext.nextImageId = c.image;
}

QList<BondId> EditableMolecule::graftAtomOnto(AtomId doomed, AtomId kept) {
    QList<BondId> createdBonds;
    if (m_mol < 0 || !m_atomIdx.contains(doomed) || !m_atomIdx.contains(kept)) return createdBonds;

    // Capture doomed's incident bonds BEFORE mutating anything -- the same
    // capture-before-destroy shape DocumentState::deleteAtom (sub-project 3a)
    // uses.
    struct Neighbor { AtomId other; int order; };
    QList<Neighbor> neighbors;
    for (BondId bid : bondIds()) {
        AtomId ea = -1, eb = -1;
        if (!bondEndpoints(bid, ea, eb)) continue;
        if (ea == doomed) neighbors.append({eb, bondOrder(bid)});
        else if (eb == doomed) neighbors.append({ea, bondOrder(bid)});
    }

    for (const Neighbor& nb : neighbors) {
        if (nb.other == kept) continue;   // would become a self-loop; dropped,
                                           // matching the real code's b.begin===b.end dedupe
        BondId newBond = addBond(kept, nb.other, nb.order);
        // A negative return is the SEAM case (3c's Test 16, Q3): kept is
        // already bonded to nb.other, so Indigo rejects the duplicate
        // parallel edge -- the pre-existing bond survives untouched. Not an
        // error; simply nothing to record.
        if (newBond >= 0) createdBonds.append(newBond);
    }

    // removeAtom cascades to delete doomed's remaining incident bonds
    // automatically (3c's Test 16, Q1). Confirmed safe even when doomed is a
    // superatom's member (sub-project 3d's own probe): the sgroup survives
    // intact, its attachment-point iteration simply yields no further
    // entries afterward.
    removeAtom(doomed);
    return createdBonds;
}

EditableMolecule::MergeResult EditableMolecule::mergeOverlappingAtoms(double tolerance, const QList<AtomId>& candidateAtoms,
                                                                      bool keepCandidatesApart) {
    MergeResult result;
    // Ascending id order == insertion order for our never-reused AtomId
    // counter -- the exact invariant fuseOverlappingAtoms relies on to make
    // "kept" always the earlier (pre-existing) atom in a coincident pair.
    QList<AtomId> ids = atomIds();
    QSet<AtomId> doomedSet;
    const QSet<AtomId> candidateSet(candidateAtoms.begin(), candidateAtoms.end());

    QSet<AtomId> survivorAbsorbedCandidate;
    for (int i = 0; i < ids.size(); ++i) {
        AtomId keptId = ids[i];
        if (doomedSet.contains(keptId)) continue;
        double kx = 0, ky = 0;
        if (!atomPos(keptId, kx, ky)) continue;

        for (int j = i + 1; j < ids.size(); ++j) {
            AtomId doomedId = ids[j];
            if (doomedSet.contains(doomedId)) continue;

            // If a candidate scope is provided, at least one atom in the pair
            // must belong to the candidate set; pre-existing atoms outside the scope
            // are never merged with each other.
            if (!candidateSet.isEmpty() && !candidateSet.contains(keptId) && !candidateSet.contains(doomedId)) {
                continue;
            }

            if (keepCandidatesApart) {
                if (candidateSet.contains(keptId) && candidateSet.contains(doomedId)) continue;
                if (candidateSet.contains(doomedId) && survivorAbsorbedCandidate.contains(keptId)) continue;
            }

            double dx = 0, dy = 0;
            if (!atomPos(doomedId, dx, dy)) continue;
            double ddx = kx - dx, ddy = ky - dy;
            if (std::sqrt(ddx * ddx + ddy * ddy) >= tolerance) continue;

            QList<BondId> newBonds = graftAtomOnto(doomedId, keptId);
            result.createdBonds.append(newBonds);
            result.mergedAway.insert(doomedId, keptId);
            doomedSet.insert(doomedId);
            if (keepCandidatesApart && candidateSet.contains(doomedId)) {
                survivorAbsorbedCandidate.insert(keptId);
            }
        }
    }
    return result;
}

QList<AtomId> EditableMolecule::addBenzeneRing(double cx, double cy) {
    static const double kPi = 3.14159265358979323846;
    const double r = 1.5;   // chem-core's StandardBondLength
    QList<AtomId> addedAtoms;
    for (int i = 0; i < 6; ++i) {
        double angle = (kPi / 3.0) * i - kPi / 2.0;
        double px = cx + r * std::cos(angle);
        double py = cy + r * std::sin(angle);
        addedAtoms.append(addAtom(QStringLiteral("C"), px, py));
    }
    for (int j = 0; j < 6; ++j) {
        int bType = (j % 2 == 0) ? 2 : 1;
        addBond(addedAtoms[j], addedAtoms[(j + 1) % 6], bType);
    }
    return addedAtoms;
}

EditableMolecule::InsertResult EditableMolecule::insertStructure(const QString& sourceMolfile,
                                                                   const std::function<QPointF(double, double)>& transform) {
    InsertResult result;
    if (m_mol < 0 || sourceMolfile.isEmpty()) return result;
    activateSession();

    // Reparse the Molfile text into a fresh handle IN THIS (now-active)
    // session -- this is the confirmed-safe way to receive a structure from
    // TemplateLibrary's own, different session; a raw handle from that
    // session cannot be used here directly (confirmed by direct probe:
    // cross-session handle reuse either fails or silently aliases an
    // unrelated object). Since this handle is a private, fresh reparse (not
    // shared with anything), it's safe to mutate directly and free once done.
    int clone = loadMoleculeTolerant(sourceMolfile.toUtf8().constData());
    if (clone < 0) return result;
    int atomIter = indigoIterateAtoms(clone);
    if (atomIter >= 0) {
        int a;
        while ((a = indigoNext(atomIter)) > 0) {
            float* xyz = indigoXYZ(a);
            if (xyz) {
                QPointF p = transform(xyz[0], xyz[1]);
                indigoSetXYZ(a, static_cast<float>(p.x()), static_cast<float>(p.y()), 0.0f);
            }
            indigoFree(a);
        }
        indigoFree(atomIter);
    }

    // Snapshot before state for diffing. rebuildIndexTables() is NOT used
    // here: it only re-syncs indigo indices for AtomIds/BondIds this class
    // ALREADY tracks, guarded by "tracked count == current indigo count" --
    // it has no mechanism to register a brand-new atom/bond indigoMerge just
    // added (that guard fails the moment counts differ, silently leaving
    // every merged-in atom/bond untracked). New ids are assigned directly
    // below instead, the same way addAtom()/addBond() do.
    QSet<int> atomIdxBefore = QSet<int>(m_atomIdx.begin(), m_atomIdx.end());
    QSet<int> bondIdxBefore = QSet<int>(m_bondIdx.begin(), m_bondIdx.end());
    QSet<int> sgroupIdxBefore;
    {
        // indigoGetSuperatom(mol, i) takes an ABSOLUTE sgroup index across every sgroup type,
        // not a superatom-specific ordinal -- confirmed by direct probe: with a data sgroup at
        // absolute index 0 and a superatom at absolute index 1, looping i from 0 to
        // indigoCountSuperatoms()-1 (i.e. i=0 only, since there's 1 superatom) calls
        // indigoGetSuperatom(mol, 0), which targets the DATA sgroup and fails with "Sgroup with
        // index 0 is not a Superatom" -- silently swallowed by the `sup >= 0` guard, so the real
        // superatom at index 1 is never reached. indigoIterateSuperatoms is the correct,
        // type-safe iterator (mirrors indigoIterateDataSGroups) and has no such index confusion.
        int iter = indigoIterateSuperatoms(m_mol);
        if (iter >= 0) {
            int sup;
            while ((sup = indigoNext(iter)) > 0) { sgroupIdxBefore.insert(indigoIndex(sup)); indigoFree(sup); }
            indigoFree(iter);
        }
    }
    QHash<quint64, int> cloneDoubleBondStereo;
    {
        int cbIter = indigoIterateBonds(clone);
        if (cbIter >= 0) {
            int cb;
            while ((cb = indigoNext(cbIter)) > 0) {
                if (indigoBondOrder(cb) == 2) {
                    int s = indigoSource(cb), d = indigoDestination(cb);
                    if (s >= 0 && d >= 0) {
                        const int si = indigoIndex(s), di = indigoIndex(d);
                        const quint64 key = (static_cast<quint64>(static_cast<quint32>(std::min(si, di))) << 32)
                                          | static_cast<quint32>(std::max(si, di));
                        cloneDoubleBondStereo.insert(key, indigoBondStereo(cb));
                    }
                    if (s >= 0) indigoFree(s);
                    if (d >= 0) indigoFree(d);
                }
                indigoFree(cb);
            }
            indigoFree(cbIter);
        }
    }
    int mergeMap = indigoMerge(m_mol, clone);
    if (mergeMap < 0) {
        indigoFree(clone);
        m_lastError = QString::fromUtf8(indigoGetLastError());
        return result;
    }

    // indigoMerge returns a live <Mapping> handle mapping each clone atom to its
    // exact destination atom in m_mol (even when duplicate coordinates exist or
    // freed index slots are reused out of order). Free both handles once mapped.
    constexpr int kUnmatched = std::numeric_limits<int>::max();
    struct NewAtom { int destIdx; int sourceIdx; };
    QList<NewAtom> newAtoms;
    QHash<int, int> mappedSourceByDest;
    {
        int cIter = indigoIterateAtoms(clone);
        if (cIter >= 0) {
            int ca;
            while ((ca = indigoNext(cIter)) > 0) {
                const int srcIdx = indigoIndex(ca);
                int da = indigoMapAtom(mergeMap, ca);
                if (da >= 0) {
                    const int dstIdx = indigoIndex(da);
                    mappedSourceByDest.insert(dstIdx, srcIdx);
                    indigoFree(da);
                }
                indigoFree(ca);
            }
            indigoFree(cIter);
        }
        indigoFree(mergeMap);
        indigoFree(clone);

        int it = indigoIterateAtoms(m_mol);
        if (it >= 0) {
            int a;
            while ((a = indigoNext(it)) > 0) {
                int idx = indigoIndex(a);
                if (!atomIdxBefore.contains(idx)) {
                    newAtoms.append({ idx, mappedSourceByDest.value(idx, -1) });
                }
                indigoFree(a);
            }
            indigoFree(it);
        }
    }
    std::stable_sort(newAtoms.begin(), newAtoms.end(), [kUnmatched](const NewAtom& l, const NewAtom& r) {
        const int ls = l.sourceIdx >= 0 ? l.sourceIdx : kUnmatched;
        const int rs = r.sourceIdx >= 0 ? r.sourceIdx : kUnmatched;
        return ls != rs ? ls < rs : l.destIdx < r.destIdx;
    });
    QHash<int, int> sourceIdxByDestIdx;
    QList<AtomId> newAtomIds;
    for (const NewAtom& na : newAtoms) {
        AtomId id = allocVertexId();
        m_atomIdx.insert(id, na.destIdx);
        m_idxToAtom.insert(na.destIdx, id);
        newAtomIds.append(id);
        if (na.sourceIdx >= 0) {
            result.sourceIndexToNewAtomId.insert(na.sourceIdx, id);
            sourceIdxByDestIdx.insert(na.destIdx, na.sourceIdx);
        }
    }
    result.createdAtoms = newAtomIds;

    // New bonds: same, ordered by their source end atoms.
    {
        struct NewBond { int destIdx; int lo; int hi; };
        QList<NewBond> newBonds;
        int it = indigoIterateBonds(m_mol);
        if (it >= 0) {
            int b;
            while ((b = indigoNext(it)) > 0) {
                int idx = indigoIndex(b);
                if (!bondIdxBefore.contains(idx)) {
                    int ends[2] = { kUnmatched, kUnmatched };
                    int src = indigoSource(b), dst = indigoDestination(b);
                    if (src >= 0) { ends[0] = sourceIdxByDestIdx.value(indigoIndex(src), kUnmatched); indigoFree(src); }
                    if (dst >= 0) { ends[1] = sourceIdxByDestIdx.value(indigoIndex(dst), kUnmatched); indigoFree(dst); }
                    newBonds.append({ idx, std::min(ends[0], ends[1]), std::max(ends[0], ends[1]) });
                }
                indigoFree(b);
            }
            indigoFree(it);
        }
        std::stable_sort(newBonds.begin(), newBonds.end(), [](const NewBond& l, const NewBond& r) {
            if (l.lo != r.lo) return l.lo < r.lo;
            if (l.hi != r.hi) return l.hi < r.hi;
            return l.destIdx < r.destIdx;
        });
        for (const NewBond& nb : newBonds) {
            BondId id = m_nextBondId++;
            m_bondIdx.insert(id, nb.destIdx);
            m_idxToBond.insert(nb.destIdx, id);
            result.createdBonds.append(id);
            if (nb.lo != kUnmatched && nb.hi != kUnmatched) {
                const quint64 key = (static_cast<quint64>(static_cast<quint32>(nb.lo)) << 32)
                                  | static_cast<quint32>(nb.hi);
                auto ezIt = cloneDoubleBondStereo.constFind(key);
                if (ezIt != cloneDoubleBondStereo.constEnd()) {
                    m_ezWasSpecified[id] = ezIt.value();
                }
            }
        }
    }

    // New sgroups: any superatom index not present before the merge. Assign
    // each a fresh stable SGroupId, defaulting expanded=true (chem-core's own
    // default for sg.data.expanded). Uses indigoIterateSuperatoms, NOT an
    // indigoCountSuperatoms-bounded indigoGetSuperatom(mol, i) loop -- see the
    // sgroupIdxBefore block above for why that pattern is broken.
    // Ids follow the lowest source atom of each sgroup.
    {
        struct NewSGroup { int destIdx; int firstSource; };
        QList<NewSGroup> newSGroups;
        int supIter = indigoIterateSuperatoms(m_mol);
        if (supIter >= 0) {
            int sup;
            while ((sup = indigoNext(supIter)) > 0) {
                int idx = indigoIndex(sup);
                if (!sgroupIdxBefore.contains(idx)) {
                    int first = kUnmatched;
                    int aIter = indigoIterateAtoms(sup);
                    if (aIter >= 0) {
                        int a;
                        while ((a = indigoNext(aIter)) > 0) {
                            first = std::min(first, sourceIdxByDestIdx.value(indigoIndex(a), kUnmatched));
                            indigoFree(a);
                        }
                        indigoFree(aIter);
                    }
                    newSGroups.append({ idx, first });
                }
                indigoFree(sup);
            }
            indigoFree(supIter);
        }
        std::stable_sort(newSGroups.begin(), newSGroups.end(), [](const NewSGroup& l, const NewSGroup& r) {
            return l.firstSource != r.firstSource ? l.firstSource < r.firstSource : l.destIdx < r.destIdx;
        });
        for (const NewSGroup& ns : newSGroups) {
            SGroupId sgId = allocVertexId();
            m_sgroupIdx.insert(sgId, ns.destIdx);
            m_sgroupExpanded.insert(sgId, true);
            result.createdSGroups.append(sgId);
        }
    }

    return result;
}

bool EditableMolecule::superatomAttachAtom(SGroupId id, AtomId& out) const {
    if (m_mol < 0 || !m_sgroupIdx.contains(id)) return false;
    activateSession();
    int sup = indigoGetSuperatom(m_mol, m_sgroupIdx.value(id));
    if (sup < 0) return false;
    int apIter = indigoIterateSGroupAttachmentPoints(sup);
    bool found = false;
    if (apIter >= 0) {
        int ap = indigoNext(apIter);
        if (ap > 0) {
            int atomIdx = indigoGetSGroupAttachmentPointAtomIdx(ap);
            for (auto it = m_atomIdx.constBegin(); it != m_atomIdx.constEnd(); ++it) {
                if (it.value() == atomIdx) { out = it.key(); found = true; break; }
            }
            indigoFree(ap);
        }
        indigoFree(apIter);
    }
    indigoFree(sup);
    return found;
}

void EditableMolecule::setSGroupExpanded(SGroupId id, bool expanded) {
    if (!m_sgroupIdx.contains(id)) return;
    m_sgroupExpanded.insert(id, expanded);
}

bool EditableMolecule::sgroupExpanded(SGroupId id) const {
    if (!m_sgroupIdx.contains(id)) return false;
    return m_sgroupExpanded.value(id, true);
}

void EditableMolecule::setSGroupLabel(SGroupId id, const QString& label) {
    if (!m_sgroupIdx.contains(id)) return;
    m_sgroupLabels.insert(id, label);
}

QString EditableMolecule::sgroupLabel(SGroupId id) const {
    return m_sgroupLabels.value(id);
}

QString EditableMolecule::stereoFlagsType() const { return m_ext.stereoFlagsType; }
int EditableMolecule::stereoFlagsGroupId() const { return m_ext.stereoFlagsGroupId; }
void EditableMolecule::setStereoFlagsDocument(const QString& type, int groupId) {
    m_ext.stereoFlagsType = type;
    m_ext.stereoFlagsGroupId = groupId;
}

QString EditableMolecule::atomCheckWarningText(AtomId id) const {
    return m_ext.atomCheckWarningTexts.value(id, QString());
}
QString EditableMolecule::bondCheckWarningText(BondId id) const {
    return m_ext.bondCheckWarningTexts.value(id, QString());
}

void EditableMolecule::setAtomStereoDescriptor(AtomId id, const QString& cipLabel, int type, int group) {
    if (!m_atomIdx.contains(id)) return;
    m_ext.atomStereoCipLabels[id] = cipLabel;
    m_ext.atomStereoTypes[id] = type;
    m_ext.atomStereoGroups[id] = group;
}

QString EditableMolecule::atomStoredCipLabel(AtomId id) const {
    return m_ext.atomStereoCipLabels.value(id);
}

int EditableMolecule::atomStoredStereoType(AtomId id) const {
    return m_ext.atomStereoTypes.value(id);
}

int EditableMolecule::atomStoredStereoGroup(AtomId id) const {
    return m_ext.atomStereoGroups.value(id);
}

void EditableMolecule::setBondStereoCipLabel(BondId id, const QString& cipLabel) {
    if (!m_bondIdx.contains(id)) return;
    m_ext.bondStereoCipLabels[id] = cipLabel;
}

QString EditableMolecule::bondStoredCipLabel(BondId id) const {
    return m_ext.bondStereoCipLabels.value(id);
}

void EditableMolecule::setBondReactingCenter(BondId id, int rc) {
    if (!m_bondIdx.contains(id)) return;
    if (rc == 0) m_ext.bondReactingCenters.remove(id);
    else m_ext.bondReactingCenters[id] = rc;
}

int EditableMolecule::bondReactingCenter(BondId id) const {
    return m_ext.bondReactingCenters.value(id, 0);
}

void EditableMolecule::setAtomRxnRole(AtomId id, int role) {
    if (!m_atomIdx.contains(id)) return;
    if (role < 0 || role > 2) m_ext.atomRxnRoles.remove(id);
    else m_ext.atomRxnRoles[id] = role;
}

int EditableMolecule::atomRxnRole(AtomId id) const {
    return m_ext.atomRxnRoles.value(id, -1);
}

void EditableMolecule::setAtomCheckWarningText(AtomId id, const QString& text) {
    if (!m_atomIdx.contains(id)) return;
    m_ext.atomCheckWarningTexts[id] = text;
}

void EditableMolecule::setBondCheckWarningText(BondId id, const QString& text) {
    if (!m_bondIdx.contains(id)) return;
    m_ext.bondCheckWarningTexts[id] = text;
}

QString EditableMolecule::rxnArrowMode(RxnArrowId id) const {
    return m_ext.rxnArrows.value(id).mode;
}
QString EditableMolecule::rxnArrowConditionsAbove(RxnArrowId id) const {
    return m_ext.rxnArrows.value(id).conditionsAbove;
}
QString EditableMolecule::rxnArrowConditionsBelow(RxnArrowId id) const {
    return m_ext.rxnArrows.value(id).conditionsBelow;
}
bool EditableMolecule::rxnArrowCurvature(RxnArrowId id, double& x, double& y) const {
    if (!m_ext.rxnArrows.contains(id)) return false;
    const RxnArrow& arrow = m_ext.rxnArrows.value(id);
    if (!arrow.hasCurvature) return false;
    x = arrow.curvatureX;
    y = arrow.curvatureY;
    return true;
}

bool EditableMolecule::setRxnArrowMode(RxnArrowId id, const QString& mode) {
    if (!m_ext.rxnArrows.contains(id)) return false;
    m_ext.rxnArrows[id].mode = mode;
    return true;
}

bool EditableMolecule::setRxnArrowConditions(RxnArrowId id, const QString& above, const QString& below) {
    if (!m_ext.rxnArrows.contains(id)) return false;
    m_ext.rxnArrows[id].conditionsAbove = above;
    m_ext.rxnArrows[id].conditionsBelow = below;
    return true;
}

bool EditableMolecule::setRxnArrowCurvature(RxnArrowId id, double x, double y, bool has) {
    if (!m_ext.rxnArrows.contains(id)) return false;
    RxnArrow& r = m_ext.rxnArrows[id];
    r.hasCurvature = has;
    r.curvatureX = has ? x : 0;
    r.curvatureY = has ? y : 0;
    return true;
}

int EditableMolecule::implicitHydrogenCount(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return 0;
    // indigoCountHydrogens takes an out-parameter -- it does NOT return the count
    // directly (confirmed by the real compile error this produced: "too few
    // arguments to function 'int indigoCountHydrogens(int, int*)'"). It returns
    // 0 (not 1) when the count isn't definitely known (e.g. a query atom), in
    // which case *hydro is left unwritten -- h stays at its 0 initializer.
    int h = 0;
    indigoCountHydrogens(a, &h);
    indigoFree(a);
    return h > 0 ? h : 0;
}

// Walks the atom's own Indigo adjacency instead of every bond in the molecule: the old
// all-bonds scan made each call O(bonds) Indigo calls, and RenderPrimitiveBuilder::build
// calls this once per atom, so every primitive rebuild was quadratic in molecule size.
// Only neighbours reached through a tracked bond to a tracked atom are returned, same as
// the old bondEndpoints-based scan.
QList<AtomId> EditableMolecule::neighborAtomIds(AtomId id) const {
    QList<AtomId> result;
    if (m_mol < 0 || !m_atomIdx.contains(id)) return result;
    activateSession();
    const int atom = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (atom < 0) return result;
    const int iter = indigoIterateNeighbors(atom);
    if (iter >= 0) {
        int nei;
        while ((nei = indigoNext(iter)) > 0) {
            const int bond = indigoBond(nei);
            if (bond >= 0) {
                const int bondIdx = indigoIndex(bond);
                indigoFree(bond);
                const AtomId other = m_idxToAtom.value(indigoIndex(nei), -1);
                if (other >= 0 && m_idxToBond.contains(bondIdx)) result.append(other);
            }
            indigoFree(nei);
        }
        indigoFree(iter);
    }
    indigoFree(atom);
    return result;
}

QList<EditableMolecule::RingMembership> EditableMolecule::ringMembership() const {
    QList<RingMembership> result;
    if (m_mol < 0) return result;
    activateSession();
    int sssr = indigoIterateSSSR(m_mol);
    if (sssr < 0) return result;
    int ring;
    while ((ring = indigoNext(sssr)) > 0) {
        RingMembership rm;
        int aIter = indigoIterateAtoms(ring);
        if (aIter >= 0) {
            int a;
            while ((a = indigoNext(aIter)) > 0) {
                int idx = indigoIndex(a);
                AtomId aid = m_idxToAtom.value(idx, -1); if (aid != -1) rm.atoms.append(aid);
                indigoFree(a);
            }
            indigoFree(aIter);
        }
        int bIter = indigoIterateBonds(ring);
        if (bIter >= 0) {
            int b;
            while ((b = indigoNext(bIter)) > 0) {
                int idx = indigoIndex(b);
                BondId bid = m_idxToBond.value(idx, -1); if (bid != -1) rm.bonds.append(bid);
                indigoFree(b);
            }
            indigoFree(bIter);
        }
        indigoFree(ring);
        result.append(rm);
    }
    indigoFree(sssr);
    return result;
}

int EditableMolecule::atomFragmentIndex(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return -1;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return -1;
    int ci = indigoComponentIndex(a);
    indigoFree(a);
    return ci;
}

QList<AtomId> EditableMolecule::atomIdsInFragment(int fragIndex) const {
    QList<AtomId> result;
    for (AtomId id : atomIds()) {
        if (atomFragmentIndex(id) == fragIndex) result.append(id);
    }
    return result;
}

int EditableMolecule::stereocenterType(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return 0;
    int t = indigoStereocenterType(a);
    indigoFree(a);
    return t;
}

int EditableMolecule::stereocenterGroup(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return 0;
    int g = indigoStereocenterGroup(a);
    indigoFree(a);
    return g;
}

int EditableMolecule::bondStereoDirection(BondId id) const {
    if (m_mol < 0 || !m_bondIdx.contains(id)) return 0;
    activateSession();
    int b = indigoGetBond(m_mol, m_bondIdx.value(id));
    if (b < 0) return 0;
    int s = indigoBondStereo(b);
    indigoFree(b);
    return s;
}

EditableMolecule::Direction EditableMolecule::directionFromIndigoBondStereo(int indigoValue) {
    switch (indigoValue) {
        case INDIGO_UP: return Direction::Up;
        case INDIGO_DOWN: return Direction::Down;
        case INDIGO_EITHER: return Direction::Either;
        default: return Direction::None;
    }
}

int EditableMolecule::directionToV2000Code(EditableMolecule::Direction dir) {
    switch (dir) {
        case Direction::Up: return 1;
        case Direction::Down: return 6;
        case Direction::Either: return 4;
        default: return 0;
    }
}

EditableMolecule::Direction EditableMolecule::bondStereoDirectionEnum(BondId id) const {
    return directionFromIndigoBondStereo(bondStereoDirection(id));
}

int EditableMolecule::bondStereoDirectionV2000(BondId id) const {
    return directionToV2000Code(bondStereoDirectionEnum(id));
}

int EditableMolecule::atomCipDescriptor(AtomId id) const {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return 0;
    return allAtomCipDescriptors().value(id, 0);
}

QHash<AtomId, int> EditableMolecule::allAtomCipDescriptors() const {
    QHash<AtomId, int> result;
    if (m_mol < 0) return result;
    activateSession();
    // Read the structure back from its own molfile, as allBondCipLabels does: Indigo keeps the
    // parity it found when the structure was loaded. After a substituent is dragged across a
    // wedge center the drawing, and every file written from it, describes the other enantiomer,
    // while a plain clone still reported the old R or S.
    const QByteArray drawing = molfileBytesWithCoords(m_mol);
    int clone = drawing.isEmpty() ? -1 : loadMoleculeTolerant(drawing.constData());
    if (clone >= 0 && indigoCountAtoms(clone) != indigoCountAtoms(m_mol)) { indigoFree(clone); clone = -1; }
    if (clone < 0) clone = indigoClone(m_mol);
    if (clone < 0) return result;
    // Indigo's CIP ranking needs Kekule bonds (aromatic bonds get no duplicate atoms).
    indigoDearomatize(clone);
    if (addCipDescriptorsBounded(clone) < 0) { indigoFree(clone); return result; }
    // The clone has no index gaps, so walk both molecules in step.
    int liveIter = indigoIterateAtoms(m_mol);
    int cloneIter = indigoIterateAtoms(clone);
    int live = 0, copy = 0;
    while (liveIter >= 0 && cloneIter >= 0 &&
           (live = indigoNext(liveIter)) > 0 && (copy = indigoNext(cloneIter)) > 0) {
        const AtomId id = m_idxToAtom.value(indigoIndex(live), -1);
        const int cip = indigoStereocenterCIPDescriptor(copy);
        if (id != -1) result.insert(id, cip > 0 ? cip : 0);
        indigoFree(live); indigoFree(copy);
        live = copy = 0;
    }
    if (live > 0) indigoFree(live);
    if (liveIter >= 0) indigoFree(liveIter);
    if (cloneIter >= 0) indigoFree(cloneIter);
    indigoFree(clone);
    return result;
}

QMap<BondId, QString> EditableMolecule::allBondCipLabels() const {
    QMap<BondId, QString> result;
    if (m_mol < 0) return result;
    activateSession();
    const QByteArray mfBytes = molfileBytesWithCoords(m_mol);
    if (mfBytes.isEmpty()) return result;

    const QList<AtomId> orderedAtoms = atomIdsInIndigoOrder();
    QHash<AtomId, int> position;
    for (int ord = 0; ord < orderedAtoms.size(); ++ord) {
        position.insert(orderedAtoms[ord], ord);
    }

    unsigned long long sid = indigoAllocSessionId();
    indigoSetSessionId(sid);
    int mol = -1;
    std::map<std::pair<int, int>, QChar> bondCip;
    try {
        mol = loadMoleculeTolerant(mfBytes.constData());
        if (mol >= 0) {
            bondCip = computeIndigoBondCIP(mol);
            indigoFree(mol);
        }
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        activateSession();
    } catch (...) {
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        activateSession();
        return result;
    }

    if (mol < 0) return result;

    for (BondId bid : bondIds()) {
        if (bondOrder(bid) != 2) continue;
        AtomId a1 = -1, a2 = -1;
        if (!bondEndpoints(bid, a1, a2)) continue;
        if (!position.contains(a1) || !position.contains(a2)) continue;
        const int i1 = position.value(a1);
        const int i2 = position.value(a2);
        auto it = bondCip.find({std::min(i1, i2), std::max(i1, i2)});
        if (it != bondCip.end()) result[bid] = QString(it->second);
    }
    return result;
}

QList<SGroupId> EditableMolecule::sgroupIds() const {
    auto k = m_sgroupIdx.keys();
    std::sort(k.begin(), k.end());
    return k;
}

QList<AtomId> EditableMolecule::sgroupMemberAtomIds(SGroupId id) const {
    QList<AtomId> result;
    if (m_mol < 0 || !m_sgroupIdx.contains(id)) return result;
    activateSession();
    int sup = indigoGetSuperatom(m_mol, m_sgroupIdx.value(id));
    if (sup < 0) return result;
    int aIter = indigoIterateAtoms(sup);
    if (aIter >= 0) {
        int a;
        while ((a = indigoNext(aIter)) > 0) {
            int idx = indigoIndex(a);
            for (auto it = m_atomIdx.constBegin(); it != m_atomIdx.constEnd(); ++it) {
                if (it.value() == idx) { result.append(it.key()); break; }
            }
            indigoFree(a);
        }
        indigoFree(aIter);
    }
    indigoFree(sup);
    return result;
}

QList<AtomId> EditableMolecule::atomIdsInIndigoOrder() const {
    QList<AtomId> result;
    if (m_mol < 0) return result;
    activateSession();
    int iter = indigoIterateAtoms(m_mol);
    if (iter >= 0) {
        int a;
        while ((a = indigoNext(iter)) > 0) {
            const auto it = m_idxToAtom.constFind(indigoIndex(a));
            if (it != m_idxToAtom.constEnd()) result.append(it.value());
            indigoFree(a);
        }
        indigoFree(iter);
    }
    return result;
}

QList<BondId> EditableMolecule::bondIdsInIndigoOrder() const {
    QList<BondId> result;
    if (m_mol < 0) return result;
    activateSession();
    int iter = indigoIterateBonds(m_mol);
    if (iter >= 0) {
        int b;
        while ((b = indigoNext(iter)) > 0) {
            const auto it = m_idxToBond.constFind(indigoIndex(b));
            if (it != m_idxToBond.constEnd()) result.append(it.value());
            indigoFree(b);
        }
        indigoFree(iter);
    }
    return result;
}

QList<SGroupId> EditableMolecule::sgroupIdsInIndigoOrder() const {
    QList<SGroupId> result;
    if (m_mol < 0) return result;
    activateSession();
    int iter = indigoIterateSuperatoms(m_mol);
    if (iter >= 0) {
        int s;
        while ((s = indigoNext(iter)) > 0) {
            int idx = indigoIndex(s);
            for (auto it = m_sgroupIdx.constBegin(); it != m_sgroupIdx.constEnd(); ++it) {
                if (it.value() == idx) { result.append(it.key()); break; }
            }
            indigoFree(s);
        }
        indigoFree(iter);
    }
    return result;
}

bool EditableMolecule::setBondStereo(BondId id, Direction dir) {
    return setBondStereos({{id, dir}});
}

bool EditableMolecule::setBondStereos(const QList<QPair<BondId, Direction>>& changes) {
    if (m_mol < 0 || changes.isEmpty()) return false;
    activateSession();
    for (const auto& change : changes)
        if (!m_bondIdx.contains(change.first) || bondOrder(change.first) != 1) return false;

    // Capture pre-mutation order BEFORE touching anything -- this is what makes the
    // post-reload remap below safe. See setBondStereo's own header comment for why these
    // order-list helpers are used instead of rebuildIndexTables() (sub-project 6b already
    // proved a sorted-by-id remap unreliable for this exact class of problem).
    const QList<AtomId> oldAtomOrder = atomIdsInIndigoOrder();
    const QList<BondId> oldBondOrder = bondIdsInIndigoOrder();
    const QList<SGroupId> oldSgroupOrder = sgroupIdsInIndigoOrder();

    // The direction every single bond gets. Unchanged bonds are written as well, as they are now.
    QHash<int, Direction> directions;
    for (int i = 0; i < oldBondOrder.size(); ++i)
        if (bondOrder(oldBondOrder[i]) == 1) directions.insert(i, bondStereoDirectionEnum(oldBondOrder[i]));
    for (const auto& change : changes) directions.insert(oldBondOrder.indexOf(change.first), change.second);

    bool hasStereoGroups = false;
    for (AtomId id : oldAtomOrder) {
        const int type = stereocenterType(id);
        hasStereoGroups = hasStereoGroups || type == INDIGO_OR || type == INDIGO_AND;
    }

    // The molfile with those directions, loaded again; -1 on failure.
    const auto loadPatched = [&](bool v3000) {
        // Not left to Indigo: it switches to V3000 by itself once a molecule has a real stereocenter.
        indigoSetOption("molfile-saving-mode", v3000 ? "3000" : "2000");
        const StringResult mf = toMolfile();
        indigoSetOption("molfile-saving-mode", "auto");
        if (!mf.success) return -1;

        QStringList lines = mf.value.split(QLatin1Char('\n'));
        if (lines.size() < 4) return -1;
        if (!v3000 && !lines[3].contains(QStringLiteral("V2000"))) return -1;
        const int firstBondLine = v3000 ? int(lines.indexOf(QStringLiteral("M  V30 BEGIN BOND"))) + 1
                                        : 4 + int(oldAtomOrder.size());
        if (firstBondLine <= 0 || firstBondLine + oldBondOrder.size() > lines.size()) return -1;
        static const QRegularExpression cfg(QStringLiteral(" CFG=\\d+"));
        for (auto it = directions.cbegin(); it != directions.cend(); ++it) {
            QString& line = lines[firstBondLine + it.key()];
            const Direction dir = it.value();
            if (v3000) {
                // "M  V30 <index> <type> <atom> <atom> [CFG=<stereo>] ..."
                if (!line.startsWith(QStringLiteral("M  V30 %1 ").arg(it.key() + 1)) || line.endsWith(QLatin1Char('-'))) return -1;
                line.remove(cfg);
                const int code = dir == Direction::Up ? 1 : dir == Direction::Either ? 2 : dir == Direction::Down ? 3 : 0;
                if (code != 0) line += QStringLiteral(" CFG=%1").arg(code);
            } else {
                // Fields are fixed 3-char-wide, right-justified: [0:3)=begin atom, [3:6)=end atom,
                // [6:9)=bond type, [9:12)=stereo (the one field this method changes).
                if (line.size() < 12) return -1;
                line = line.left(9) + QStringLiteral("%1").arg(directionToV2000Code(dir), 3) + line.mid(12);
            }
        }

        // A single wedge/hash/wavy bond on an atom that does not YET have a full differentiated
        // substituent pattern (e.g. a plain two-atom fragment the user just started drawing) is
        // normal mid-draw. Indigo's molfile loader disagrees by default: it throws "direction of
        // bond #N makes no sense" the moment a stereo-flagged bond does not yet form a valid
        // stereocenter, and the bond would silently stay plain. "ignore-stereochemistry-errors"
        // makes it skip that bond instead. Scoped around just this one reload, so that a pasted
        // fragment or an imported file with a genuinely malformed stereo bond is still caught.
        indigoSetOptionBool("ignore-stereochemistry-errors", 1);
        const int handle = indigoLoadMoleculeFromString(lines.join(QLatin1Char('\n')).toUtf8().constData());
        indigoSetOptionBool("ignore-stereochemistry-errors", 0);
        if (handle < 0) m_lastError = QString::fromUtf8(indigoGetLastError());
        return handle;
    };

    int newHandle = loadPatched(false);
    if (newHandle < 0) return false;
    if (hasStereoGroups) {
        // Only V3000 holds OR and AND groups. Setting them again after a V2000 round trip makes
        // Indigo place all wedges anew, on bonds of its own choice. But V3000 keeps an atom in its
        // group even when no wedge marks it any more, so V2000 tells which centers are left.
        const int grouped = loadPatched(true);
        if (grouped < 0) { indigoFree(newHandle); return false; }
        const auto centerType = [](int molecule, int index) {
            const int atom = indigoGetAtom(molecule, index);
            const int type = atom < 0 ? 0 : indigoStereocenterType(atom);
            if (atom >= 0) indigoFree(atom);
            return type;
        };
        for (int i = 0; i < oldAtomOrder.size(); ++i) {
            const int left = centerType(newHandle, i);
            if ((left != 0 && left != INDIGO_EITHER) || centerType(grouped, i) == 0) continue;
            const int atom = indigoGetAtom(grouped, i);
            indigoResetStereo(atom);
            indigoFree(atom);
        }
        indigoFree(newHandle);
        newHandle = grouped;
    }
    adoptReloaded(newHandle, oldAtomOrder, oldBondOrder, oldSgroupOrder);
    return true;
}

void EditableMolecule::adoptReloaded(int newHandle, const QList<AtomId>& oldAtomOrder,
                                     const QList<BondId>& oldBondOrder, const QList<SGroupId>& oldSgroupOrder) {
    if (m_mol >= 0) indigoFree(m_mol);
    m_mol = newHandle;

    // Order-preserving re-association, NOT a general rebuildIndexTables()-style fuzzy remap --
    // valid because this operation never changes atom/bond/sgroup count, so the patched
    // molfile's atom/bond/sgroup block is the exact same count and order it was captured in
    // above, and Indigo's fresh sequential index assignment on load reproduces that order.
    m_atomIdx.clear();
    m_idxToAtom.clear();
    for (int i = 0; i < oldAtomOrder.size(); ++i) { m_atomIdx.insert(oldAtomOrder[i], i); m_idxToAtom.insert(i, oldAtomOrder[i]); }
    m_bondIdx.clear();
    m_idxToBond.clear();
    for (int i = 0; i < oldBondOrder.size(); ++i) { m_bondIdx.insert(oldBondOrder[i], i); m_idxToBond.insert(i, oldBondOrder[i]); }
    m_sgroupIdx.clear();
    {
        QList<int> newSgroupIndices;
        int supIter = indigoIterateSuperatoms(m_mol);
        if (supIter >= 0) {
            int s;
            while ((s = indigoNext(supIter)) > 0) {
                newSgroupIndices.append(indigoIndex(s));
                indigoFree(s);
            }
            indigoFree(supIter);
        }
        for (int i = 0; i < oldSgroupOrder.size() && i < newSgroupIndices.size(); ++i) {
            m_sgroupIdx.insert(oldSgroupOrder[i], newSgroupIndices[i]);
        }
    }
}

bool EditableMolecule::removeSuperatomOnly(SGroupId id) {
    if (m_mol < 0 || !m_sgroupIdx.contains(id)) return false;
    activateSession();
    int sup = indigoGetSuperatom(m_mol, m_sgroupIdx.value(id));
    if (sup < 0) return false;
    bool ok = indigoRemove(sup) >= 0;
    if (!ok) m_lastError = QString::fromUtf8(indigoGetLastError());
    indigoFree(sup);
    if (ok) {
        m_sgroupIdx.remove(id);
        m_sgroupExpanded.remove(id);
        m_sgroupLabels.remove(id);
    }
    return ok;
}

SGroupId EditableMolecule::createSuperatomFromAtoms(const QList<AtomId>& memberAtoms) {
    if (m_mol < 0 || memberAtoms.isEmpty()) return -1;
    activateSession();
    QList<int> indices;
    indices.reserve(memberAtoms.size());
    for (AtomId aid : memberAtoms) {
        if (!m_atomIdx.contains(aid)) return -1;
        indices.append(m_atomIdx.value(aid));
    }
    int sup = indigoAddSuperatom(m_mol, indices.size(), indices.data(), "");
    if (sup < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return -1; }
    int idx = indigoIndex(sup);
    indigoFree(sup);

    SGroupId sgId = allocVertexId();
    m_sgroupIdx.insert(sgId, idx);
    m_sgroupExpanded.insert(sgId, true);
    return sgId;
}

bool EditableMolecule::addRGroupEntry(int rgroupNumber) {
    if (m_ext.rgroups.contains(rgroupNumber)) return false;
    m_ext.rgroups.insert(rgroupNumber, RGroupEntry{});
    return true;
}

bool EditableMolecule::removeRGroupEntry(int rgroupNumber) {
    return m_ext.rgroups.remove(rgroupNumber) > 0;
}

bool EditableMolecule::setRGroupLogic(int rgroupNumber, const QString& range, bool resth, int ifthen) {
    if (!m_ext.rgroups.contains(rgroupNumber)) return false;
    RGroupEntry& rg = m_ext.rgroups[rgroupNumber];
    rg.range = range; rg.resth = resth; rg.ifthen = ifthen;
    return true;
}

bool EditableMolecule::addRGroupFragment(int rgroupNumber, int fragId) {
    if (!m_ext.rgroups.contains(rgroupNumber)) return false;
    RGroupEntry& rg = m_ext.rgroups[rgroupNumber];
    if (rg.fragIds.contains(fragId)) return false;
    rg.fragIds.append(fragId);
    return true;
}

bool EditableMolecule::removeRGroupFragment(int rgroupNumber, int fragId) {
    if (!m_ext.rgroups.contains(rgroupNumber)) return false;
    return m_ext.rgroups[rgroupNumber].fragIds.removeOne(fragId);
}

QList<int> EditableMolecule::rgroupNumbers() const {
    auto k = m_ext.rgroups.keys();
    std::sort(k.begin(), k.end());
    return k;
}

bool EditableMolecule::rgroupLogic(int rgroupNumber, QString& range, bool& resth, int& ifthen) const {
    if (!m_ext.rgroups.contains(rgroupNumber)) return false;
    const RGroupEntry& rg = m_ext.rgroups.value(rgroupNumber);
    range = rg.range; resth = rg.resth; ifthen = rg.ifthen;
    return true;
}

QList<int> EditableMolecule::rgroupFragmentIds(int rgroupNumber) const {
    return m_ext.rgroups.value(rgroupNumber).fragIds;
}

void EditableMolecule::pushBracket(double minX, double minY, double maxX, double maxY) {
    m_ext.brackets.append(BracketBox{minX, minY, maxX, maxY});
}

bool EditableMolecule::popBracket() {
    if (m_ext.brackets.isEmpty()) return false;
    m_ext.brackets.removeLast();
    return true;
}

int EditableMolecule::bracketCount() const { return m_ext.brackets.size(); }

bool EditableMolecule::bracketAt(int index, double& minX, double& minY, double& maxX, double& maxY) const {
    if (index < 0 || index >= m_ext.brackets.size()) return false;
    const BracketBox& b = m_ext.brackets.at(index);
    minX = b.minX; minY = b.minY; maxX = b.maxX; maxY = b.maxY;
    return true;
}

