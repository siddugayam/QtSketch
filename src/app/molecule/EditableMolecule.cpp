// src/app/molecule/EditableMolecule.cpp
#include "EditableMolecule.h"
#include "MoleculeSnapshot.h"
#include "indigo.h"
#include <algorithm>
#include <limits>
#include <utility>
#include <cmath>
#include <QSet>
#include <map>
#include "../BondStereoPerception.h"

EditableMolecule::EditableMolecule(const QString& initialStructure) {
    m_session = indigoAllocSessionId();
    indigoSetSessionId(m_session);

    if (initialStructure.isEmpty()) {
        m_mol = indigoCreateMolecule();
    } else {
        m_mol = indigoLoadMoleculeFromString(initialStructure.toUtf8().constData());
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

    // Key preserved E/Z intent by 0-based ordinal position in bondIdsInIndigoOrder(),
    // NOT sparse m_bondIdx (which can have gaps after bond deletions, whereas the
    // reloaded molfile always renumbers bonds sequentially 0..M-1).
    QMap<int, int> preservedOrdToStereo;
    if (preserveEzIntent && m_mol >= 0) {
        const QList<BondId> oldBonds = bondIdsInIndigoOrder();
        for (int ord = 0; ord < oldBonds.size(); ++ord) {
            auto ezIt = m_ezWasSpecified.constFind(oldBonds[ord]);
            if (ezIt != m_ezWasSpecified.constEnd()) {
                preservedOrdToStereo.insert(ord, ezIt.value());
            }
        }
    }

    QList<AtomId> oldAtoms;
    QMap<int, int> preservedOrdAam;
    QMap<int, int> preservedOrdRxnRoles;
    QMap<int, AtomQueryList> preservedOrdQueryLists;
    struct PreservedBondRC { int ordA; int ordB; int rc; };
    QList<PreservedBondRC> preservedBondRCs;
    int oldBondCount = 0;
    QList<bool> preservedSgroupExpanded;
    QList<QString> preservedSgroupLabels;
    ExtensionData preservedExt;
    if (preserveExtensionData && m_mol >= 0) {
        oldAtoms = atomIdsInIndigoOrder();
        QHash<AtomId, int> oldAtomToOrd;
        for (int ord = 0; ord < oldAtoms.size(); ++ord) {
            const AtomId aid = oldAtoms[ord];
            oldAtomToOrd.insert(aid, ord);
            if (m_ext.atomAAM.contains(aid)) preservedOrdAam.insert(ord, m_ext.atomAAM.value(aid));
            if (m_ext.atomRxnRoles.contains(aid)) preservedOrdRxnRoles.insert(ord, m_ext.atomRxnRoles.value(aid));
            if (m_ext.atomQueryLists.contains(aid)) preservedOrdQueryLists.insert(ord, m_ext.atomQueryLists.value(aid));
        }
        const QList<BondId> oldBonds = bondIdsInIndigoOrder();
        oldBondCount = oldBonds.size();
        for (BondId bid : oldBonds) {
            const int rc = m_ext.bondReactingCenters.value(bid, 0);
            if (rc != 0) {
                AtomId ea = -1, eb = -1;
                if (bondEndpoints(bid, ea, eb) && oldAtomToOrd.contains(ea) && oldAtomToOrd.contains(eb)) {
                    preservedBondRCs.append({ oldAtomToOrd.value(ea), oldAtomToOrd.value(eb), rc });
                }
            }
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

    int fresh = indigoLoadMoleculeFromString(molfileOrSmiles.toUtf8().constData());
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
    captureEzIntent(preservedOrdToStereo);

    if (preserveExtensionData) {
        const QList<AtomId> newAtoms = atomIdsInIndigoOrder();
        if (newAtoms.size() == oldAtoms.size()) {
            for (auto it = preservedOrdAam.constBegin(); it != preservedOrdAam.constEnd(); ++it) {
                m_ext.atomAAM.insert(newAtoms[it.key()], it.value());
            }
            for (auto it = preservedOrdRxnRoles.constBegin(); it != preservedOrdRxnRoles.constEnd(); ++it) {
                m_ext.atomRxnRoles.insert(newAtoms[it.key()], it.value());
            }
            for (auto it = preservedOrdQueryLists.constBegin(); it != preservedOrdQueryLists.constEnd(); ++it) {
                setAtomQueryListFromNumbers(newAtoms[it.key()], it.value().atomicNumbers, it.value().notList);
            }
            if (bondCount() == oldBondCount) {
                for (const PreservedBondRC& brc : preservedBondRCs) {
                    const BondId newBid = findBond(newAtoms[brc.ordA], newAtoms[brc.ordB]);
                    if (newBid >= 0) {
                        m_ext.bondReactingCenters.insert(newBid, brc.rc);
                    }
                }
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

int EditableMolecule::namingClone() const {
    // Clone the molecule
    int clone = indigoClone(m_mol);
    if (clone < 0) return -1;

    // A molecule that has never been through layout (e.g. just parsed from SMILES, before
    // the app's own auto-layout step) has no real coordinates at all -- a plain V2000 molfile
    // has no way to encode double-bond E/Z except via coordinates, so exporting one without
    // any would silently lose genuinely-specified stereo, not just fail to fabricate it.
    // Giving the clone real coordinates first keeps that case correct; the straightening
    // step below still overrides only the bonds recorded as unspecified.
    if (!indigoHasCoord(clone)) {
        indigoLayout(clone);
    }

    // For each double bond with unspecified stereo (m_ezWasSpecified == 0),
    // make its substituents collinear with the bond axis
    for (auto it = m_ezWasSpecified.constBegin(); it != m_ezWasSpecified.constEnd(); ++it) {
        BondId bid = it.key();
        int stereo = it.value();
        
        // Only process double bonds that were originally unspecified
        if (stereo == 0) {
            // Get the bond's internal index
            auto idxIt = m_bondIdx.constFind(bid);
            if (idxIt == m_bondIdx.constEnd()) continue;
            int bondIdx = idxIt.value();
            
            // Get the bond handle in the clone
            int b = indigoGetBond(clone, bondIdx);
            if (b < 0) continue;
            
            // Verify it's a double bond
            if (indigoBondOrder(b) != 2) {
                indigoFree(b);
                continue;
            }
            
            // Get the two endpoint atoms
            int src = indigoSource(b), dst = indigoDestination(b);
            int a1 = indigoGetAtom(clone, indigoIndex(src));
            int a2 = indigoGetAtom(clone, indigoIndex(dst));
            indigoFree(src);
            indigoFree(dst);
            
            if (a1 < 0 || a2 < 0) {
                if (a1 >= 0) indigoFree(a1);
                if (a2 >= 0) indigoFree(a2);
                indigoFree(b);
                continue;
            }
            
            // Get the 2D coordinates of the bond endpoints. indigoXYZ returns a pointer into
            // a buffer Indigo reuses on every call - it must be copied out immediately, before
            // the second call below overwrites it (confirmed empirically: two indigoXYZ calls
            // in a row returned the SAME address, silently aliasing xyz1 to a2's coordinates).
            float x1 = 0, y1 = 0, x2 = 0, y2 = 0;
            bool haveCoords = false;
            {
                float* p1 = indigoXYZ(a1);
                if (p1) { x1 = p1[0]; y1 = p1[1]; }
                float* p2 = indigoXYZ(a2);
                if (p2) { x2 = p2[0]; y2 = p2[1]; }
                haveCoords = (p1 != nullptr && p2 != nullptr);
            }

            if (haveCoords) {
                // Get substituents (neighbors of a1 and a2 that are NOT each other)
                QList<int> subA1, subA2;
                
                int iterA1 = indigoIterateNeighbors(a1);
                int a2_idx = indigoIndex(a2);
                if (iterA1 >= 0) {
                    int n;
                    while ((n = indigoNext(iterA1)) > 0) {
                        int neighborIdx = indigoIndex(n);
                        if (neighborIdx != a2_idx) {
                            subA1.append(neighborIdx);
                        }
                        indigoFree(n);
                    }
                    indigoFree(iterA1);
                }
                
                int iterA2 = indigoIterateNeighbors(a2);
                int a1_idx = indigoIndex(a1);
                if (iterA2 >= 0) {
                    int n;
                    while ((n = indigoNext(iterA2)) > 0) {
                        int neighborIdx = indigoIndex(n);
                        if (neighborIdx != a1_idx) {
                            subA2.append(neighborIdx);
                        }
                        indigoFree(n);
                    }
                    indigoFree(iterA2);
                }
                
                // Make all substituents collinear with the bond axis, each spaced out along
                // the extension line beyond its own end of the bond so multiple substituents
                // on the same atom don't collapse onto a single coincident point.
                // For a1's substituents: place them beyond a1, away from a2.
                float dx1 = x1 - x2;
                float dy1 = y1 - y2;
                int placedA1 = 0;
                for (int subIdx : subA1) {
                    int subAtom = indigoGetAtom(clone, subIdx);
                    if (subAtom >= 0) {
                        float step = 1.0f + 0.1f * placedA1;
                        float newX = x1 + dx1 * step;
                        float newY = y1 + dy1 * step;
                        indigoSetXYZ(subAtom, newX, newY, 0.0f);
                        indigoFree(subAtom);
                        ++placedA1;
                    }
                }

                // For a2's substituents: place them beyond a2, away from a1.
                float dx2 = x2 - x1;
                float dy2 = y2 - y1;
                int placedA2 = 0;
                for (int subIdx : subA2) {
                    int subAtom = indigoGetAtom(clone, subIdx);
                    if (subAtom >= 0) {
                        float step = 1.0f + 0.1f * placedA2;
                        float newX = x2 + dx2 * step;
                        float newY = y2 + dy2 * step;
                        indigoSetXYZ(subAtom, newX, newY, 0.0f);
                        indigoFree(subAtom);
                        ++placedA2;
                    }
                }
            }
            
            if (a1 >= 0) indigoFree(a1);
            if (a2 >= 0) indigoFree(a2);
            indigoFree(b);
        }
    }
    
    return clone;
}

StringResult EditableMolecule::submoleculeMolfile(const QList<AtomId>& atomIds, const QList<BondId>& bondIds,
                                                  bool forNaming) const {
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

    QList<int> vertexIdx;
    for (AtomId aid : effectiveAtoms) {
        if (!m_atomIdx.contains(aid)) { r.error = QStringLiteral("unknown atom id"); return r; }
        vertexIdx.append(m_atomIdx.value(aid));
    }
    QList<int> edgeIdx;
    for (BondId bid : bondIds) {
        if (!m_bondIdx.contains(bid)) { r.error = QStringLiteral("unknown bond id"); return r; }
        edgeIdx.append(m_bondIdx.value(bid));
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

bool EditableMolecule::removeAtom(AtomId id) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int idx = m_atomIdx.value(id);
    int a = indigoGetAtom(m_mol, idx);
    if (a < 0) return false;

    // Record which bond indices die with this atom BEFORE removal, by
    // scanning all bonds for ones touching idx.
    QList<BondId> deadBonds;
    for (auto it = m_bondIdx.constBegin(); it != m_bondIdx.constEnd(); ++it) {
        int b = indigoGetBond(m_mol, it.value());
        if (b < 0) continue;
        int src = indigoSource(b), dst = indigoDestination(b);
        int srcIdx = indigoIndex(src), dstIdx = indigoIndex(dst);
        indigoFree(src); indigoFree(dst); indigoFree(b);
        if (srcIdx == idx || dstIdx == idx) deadBonds.append(it.key());
    }

    if (indigoRemove(a) < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        indigoFree(a);
        return false;
    }
    m_atomIdx.remove(id);
    for (BondId bid : deadBonds) m_bondIdx.remove(bid);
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
    if (indigoRemove(b) < 0) { indigoFree(b); return false; }
    m_bondIdx.remove(id);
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
    
    return count;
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
    bool ok = indigoSetCharge(a, charge) >= 0;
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
    return ok ? valence : -1;
}

bool EditableMolecule::setAtomExplicitValence(AtomId id, int valence) {
    if (m_mol < 0 || !m_atomIdx.contains(id)) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    bool ok = indigoSetExplicitValence(a, valence) >= 0;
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
    int oldValence = -1; bool hadValence = indigoGetExplicitValence(a, &oldValence) != 0;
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

    // Two probe-confirmed Indigo API quirks make this harder than it looks:
    // (1) indigoClearAttachmentPoints only accepts the MOLECULE handle, not an
    // atom handle (passing an atom handle fails with -1) -- and it wipes every
    // atom's attachment points, not just one. (2) indigoSetAttachmentPoint
    // ADDS the atom to a new order rather than replacing any existing one (an
    // atom set to order 1 then order 2 ends up a member of BOTH orders). To
    // make this a true single-atom "set" (each atom in at most one order),
    // capture every OTHER atom's current (order, atomIdx) pairs, clear the
    // whole molecule's attachment points, then re-apply the captured pairs
    // plus this atom's new order (if any).
    int maxOrder = indigoCountAttachmentPoints(m_mol);
    QList<std::pair<int, int>> others; // (order, atomIdx), excludes targetIdx
    for (int ord = 1; ord <= maxOrder; ++ord) {
        int iter = indigoIterateAttachmentPoints(m_mol, ord);
        if (iter < 0) continue;
        int h;
        while ((h = indigoNext(iter)) > 0) {
            int idx = indigoIndex(h);
            indigoFree(h);
            if (idx != targetIdx) others.append({ord, idx});
        }
        indigoFree(iter);
    }

    if (maxOrder > 0 && indigoClearAttachmentPoints(m_mol) < 0) return false;

    for (const auto& pr : others) {
        int atomHandle = indigoGetAtom(m_mol, pr.second);
        if (atomHandle >= 0) {
            indigoSetAttachmentPoint(atomHandle, pr.first);
            indigoFree(atomHandle);
        }
    }

    if (order > 0) {
        int a = indigoGetAtom(m_mol, targetIdx);
        if (a < 0) return false;
        bool ok = indigoSetAttachmentPoint(a, order) >= 0;
        indigoFree(a);
        return ok;
    }
    return true;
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
    int oldIsotope = indigoIsotope(a); if (oldIsotope < 0) oldIsotope = 0;
    int oldRadical = 0; indigoGetRadical(a, &oldRadical);
    int oldValence = -1; bool hadValence = indigoGetExplicitValence(a, &oldValence) != 0;
    if (indigoResetAtom(a, "L#") < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        indigoFree(a);
        return false;
    }
    indigoSetCharge(a, oldCharge);
    indigoSetIsotope(a, oldIsotope);
    indigoSetRadical(a, oldRadical);
    if (hadValence) indigoSetExplicitValence(a, oldValence);
    indigoFree(a);

    AtomQueryList list;
    list.atomicNumbers = atomicNumbers;
    list.notList = notList;
    m_ext.atomQueryLists.insert(id, list);
    return true;
}

bool EditableMolecule::setAtomQueryListFromNumbers(AtomId id, const QList<int>& atomicNumbers, bool notList) {
    if (m_mol < 0 || !m_atomIdx.contains(id) || atomicNumbers.isEmpty()) return false;
    activateSession();
    int a = indigoGetAtom(m_mol, m_atomIdx.value(id));
    if (a < 0) return false;
    int oldCharge = 0; indigoGetCharge(a, &oldCharge);
    int oldIsotope = indigoIsotope(a); if (oldIsotope < 0) oldIsotope = 0;
    int oldRadical = 0; indigoGetRadical(a, &oldRadical);
    int oldValence = -1; bool hadValence = indigoGetExplicitValence(a, &oldValence) != 0;
    if (indigoResetAtom(a, "L#") < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        indigoFree(a);
        return false;
    }
    indigoSetCharge(a, oldCharge);
    indigoSetIsotope(a, oldIsotope);
    indigoSetRadical(a, oldRadical);
    if (hadValence) indigoSetExplicitValence(a, oldValence);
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

BondId EditableMolecule::findBond(AtomId a, AtomId b) const {
    for (BondId bid : bondIds()) {
        AtomId ea = -1, eb = -1;
        if (!bondEndpoints(bid, ea, eb)) continue;
        if ((ea == a && eb == b) || (ea == b && eb == a)) return bid;
    }
    return -1;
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
QList<RxnArrowId> EditableMolecule::rxnArrowIds() const { return m_ext.rxnArrows.keys(); }
QList<RxnPlusId> EditableMolecule::rxnPlusIds() const { return m_ext.rxnPluses.keys(); }
QList<MultitailArrowId> EditableMolecule::multitailArrowIds() const { return m_ext.multitailArrows.keys(); }

QList<TextId> EditableMolecule::textAnnotationIds() const { return m_ext.texts.keys(); }
QList<ImageId> EditableMolecule::imageIds() const { return m_ext.images.keys(); }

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

EditableMolecule::MergeResult EditableMolecule::mergeOverlappingAtoms(double tolerance, const QList<AtomId>& candidateAtoms) {
    MergeResult result;
    // Ascending id order == insertion order for our never-reused AtomId
    // counter -- the exact invariant fuseOverlappingAtoms relies on to make
    // "kept" always the earlier (pre-existing) atom in a coincident pair.
    QList<AtomId> ids = atomIds();
    QSet<AtomId> doomedSet;
    const QSet<AtomId> candidateSet(candidateAtoms.begin(), candidateAtoms.end());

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

            double dx = 0, dy = 0;
            if (!atomPos(doomedId, dx, dy)) continue;
            double ddx = kx - dx, ddy = ky - dy;
            if (std::sqrt(ddx * ddx + ddy * ddy) >= tolerance) continue;

            QList<BondId> newBonds = graftAtomOnto(doomedId, keptId);
            result.createdBonds.append(newBonds);
            result.mergedAway.insert(doomedId, keptId);
            doomedSet.insert(doomedId);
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
    int clone = indigoLoadMoleculeFromString(sourceMolfile.toUtf8().constData());
    if (clone < 0) return result;
    // Record each clone atom's source index alongside the EXACT (float, post-transform) position
    // it's about to be given -- used below to match destination atoms back to their true source
    // index by position rather than by iteration order (see the comment further down on why order
    // alone is not reliable).
    QList<int> cloneSourceIdxByTransformedPos;
    QList<QPointF> cloneTransformedPos;
    int atomIter = indigoIterateAtoms(clone);
    if (atomIter >= 0) {
        int a;
        while ((a = indigoNext(atomIter)) > 0) {
            float* xyz = indigoXYZ(a);
            if (xyz) {
                QPointF p = transform(xyz[0], xyz[1]);
                float fx = static_cast<float>(p.x()), fy = static_cast<float>(p.y());
                indigoSetXYZ(a, fx, fy, 0.0f);
                cloneSourceIdxByTransformedPos.append(indigoIndex(a));
                cloneTransformedPos.append(QPointF(fx, fy));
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
    int mergeRc = indigoMerge(m_mol, clone);
    indigoFree(clone);
    if (mergeRc < 0) { m_lastError = QString::fromUtf8(indigoGetLastError()); return result; }

    // New atoms: any post-merge indigo index not already tracked gets a
    // fresh, never-reused AtomId (same assignment addAtom() uses).
    //
    // Matching each new destination atom back to its ORIGINAL source (clone) index is done by
    // exact position, not by iteration order. indigoMerge appends new atoms in the source's own
    // order when the destination's index space has no gaps to fill -- but when earlier
    // removeAtom() calls left freed index slots (e.g. undo of a previous graft, then redo:
    // re-running this exact insertStructure call), indigo can fill those freed slots in a
    // DIFFERENT relative order than the clone's own atom order (confirmed by direct probe: a
    // 2-atom template's attach/branch atoms came back reversed on the second merge after the
    // first merge's atoms were removed and the same molfile re-merged). Since each clone atom's
    // position was set to its own final (transform-applied) value just above, and indigoMerge
    // does not alter atom coordinates, every new destination atom's xyz is an exact match (same
    // float bits) for exactly one clone atom's recorded transformed position -- a reliable,
    // order-independent way to recover the true source index.
    //
    // Ids are handed out in source order so a redo gives the same atoms the same ids.
    constexpr int kUnmatched = std::numeric_limits<int>::max();
    struct NewAtom { int destIdx; int sourceIdx; };
    QList<NewAtom> newAtoms;
    {
        QList<bool> usedSourcePos(cloneTransformedPos.size(), false);
        int it = indigoIterateAtoms(m_mol);
        if (it >= 0) {
            int a;
            while ((a = indigoNext(it)) > 0) {
                int idx = indigoIndex(a);
                if (!atomIdxBefore.contains(idx)) {
                    int sourceIdx = -1;
                    float* xyz = indigoXYZ(a);
                    if (xyz) {
                        float ax = xyz[0], ay = xyz[1];
                        for (int i = 0; i < cloneTransformedPos.size(); ++i) {
                            if (!usedSourcePos[i] &&
                                static_cast<float>(cloneTransformedPos[i].x()) == ax &&
                                static_cast<float>(cloneTransformedPos[i].y()) == ay) {
                                usedSourcePos[i] = true;
                                sourceIdx = cloneSourceIdxByTransformedPos[i];
                                break;
                            }
                        }
                    }
                    newAtoms.append({ idx, sourceIdx });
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

QList<AtomId> EditableMolecule::neighborAtomIds(AtomId id) const {
    QList<AtomId> result;
    if (m_mol < 0 || !m_atomIdx.contains(id)) return result;
    for (auto it = m_bondIdx.constBegin(); it != m_bondIdx.constEnd(); ++it) {
        AtomId ea = -1, eb = -1;
        if (!bondEndpoints(it.key(), ea, eb)) continue;
        if (ea == id) result.append(eb);
        else if (eb == id) result.append(ea);
    }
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
    int clone = indigoClone(m_mol);
    if (clone < 0) return result;
    if (indigoAddCIPStereoDescriptors(clone) < 0) { indigoFree(clone); return result; }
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
    QString ket = toKetJson();
    if (ket.isEmpty()) return result;

    unsigned long long sid = indigoAllocSessionId();
    indigoSetSessionId(sid);
    int mol = -1;
    std::map<std::pair<int, int>, QChar> bondCip;
    try {
        mol = indigoLoadMoleculeFromString(ket.toUtf8().constData());
        if (mol >= 0) {
            indigoAddCIPStereoDescriptors(mol);
            bondCip = computeIndigoBondCIP(mol);
            indigoFree(mol);
        }
        indigoReleaseSessionId(sid);
        activateSession();
    } catch (...) {
        indigoReleaseSessionId(sid);
        activateSession();
    }

    if (mol < 0) return result;

    // bondCip uses the KET re-read numbering (fragment by fragment, no gaps).
    QHash<AtomId, int> position;
    {
        QMap<int, QList<AtomId>> byFragment;   // fragment index -> its atoms, ascending live index
        int iter = indigoIterateAtoms(m_mol);
        if (iter >= 0) {
            int a;
            while ((a = indigoNext(iter)) > 0) {
                const AtomId aid = m_idxToAtom.value(indigoIndex(a), -1);
                if (aid != -1) byFragment[indigoComponentIndex(a)].append(aid);
                indigoFree(a);
            }
            indigoFree(iter);
        }
        for (const QList<AtomId>& fragment : byFragment)
            for (AtomId aid : fragment) position.insert(aid, position.size());
    }

    for (BondId bid : bondIds()) {
        AtomId a1 = -1, a2 = -1;
        if (!bondEndpoints(bid, a1, a2)) continue;
        if (!position.contains(a1) || !position.contains(a2)) continue;
        int i1 = position.value(a1), i2 = position.value(a2);
        auto it = bondCip.find({std::min(i1, i2), std::max(i1, i2)});
        if (it != bondCip.end()) result[bid] = QString(it->second);
    }
    return result;
}

QList<SGroupId> EditableMolecule::sgroupIds() const {
    return m_sgroupIdx.keys();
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
            int idx = indigoIndex(a);
            for (auto it = m_atomIdx.constBegin(); it != m_atomIdx.constEnd(); ++it) {
                if (it.value() == idx) { result.append(it.key()); break; }
            }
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
            int idx = indigoIndex(b);
            for (auto it = m_bondIdx.constBegin(); it != m_bondIdx.constEnd(); ++it) {
                if (it.value() == idx) { result.append(it.key()); break; }
            }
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
    if (m_mol < 0 || !m_bondIdx.contains(id)) return false;
    activateSession();
    if (bondOrder(id) != 1) return false;

    // Capture pre-mutation order BEFORE touching anything -- this is what makes the
    // post-reload remap below safe. See this method's own header comment for why these
    // order-list helpers are used instead of rebuildIndexTables() (sub-project 6b already
    // proved a sorted-by-id remap unreliable for this exact class of problem).
    QList<AtomId> oldAtomOrder = atomIdsInIndigoOrder();
    QList<BondId> oldBondOrder = bondIdsInIndigoOrder();
    QList<SGroupId> oldSgroupOrder = sgroupIdsInIndigoOrder();

    // Found by direct testing during this sub-project's own execution (not anticipated in the
    // approved spec): once a molecule has a REAL perceived stereocenter, Indigo's own
    // toMolfile()/indigoMolfile() switches to V3000 output on every SUBSEQUENT call, because
    // V2000 cannot represent the "enhanced stereo" (STERAC/STEABS) collection block Indigo
    // attaches once real chirality exists. Without forcing V2000 back on, the very first
    // setBondStereo call on a molecule succeeds (toMolfile() is still V2000 at that point), but
    // EVERY later call -- including undo/redo re-applying a direction, which is this feature's
    // core promised use case -- would hit the V3000 guard below and silently no-op. This option
    // forces V2000 output regardless of any enhanced-stereo collection Indigo would otherwise
    // attach; confirmed by direct probe (indigoSetOption returns 1/success in this vendored
    // build, and the previously-failing chained Up->Down->Either->None sequence passes with it).
    indigoSetOption("molfile-saving-mode", "2000");

    StringResult mf = toMolfile();
    indigoSetOption("molfile-saving-mode", "auto");
    if (!mf.success) return false;

    QStringList lines = mf.value.split(QLatin1Char('\n'));
    // V3000 guard: this method's line-patching below assumes V2000's fixed-width,
    // one-line-per-bond layout. Bail with no mutation rather than misinterpret a
    // differently-structured V3000 "M  V30 ..." block as if it were a V2000 bond line. Kept as a
    // defensive check even with the option above forcing V2000, in case some future molecule
    // shape (e.g. one this port can't yet construct) still triggers V3000 despite the option.
    if (lines.size() < 4 || !lines[3].contains(QStringLiteral("V2000"))) return false;

    int bondLineIndex = 4 + atomCount() + oldBondOrder.indexOf(id);
    if (bondLineIndex < 0 || bondLineIndex >= lines.size()) return false;

    const QString& line = lines[bondLineIndex];
    if (line.size() < 12) return false;
    // Fields are fixed 3-char-wide, right-justified: [0:3)=begin atom, [3:6)=end atom,
    // [6:9)=bond type, [9:12)=stereo (the one field this method changes). Kept byte-identical
    // otherwise so every other line -- other bonds, sgroup M blocks, coordinates -- passes
    // through untouched exactly as Indigo itself emitted it.
    QString patchedLine = line.left(9) + QStringLiteral("%1").arg(directionToV2000Code(dir), 3) + line.mid(12);
    lines[bondLineIndex] = patchedLine;

    QString patchedText = lines.join(QLatin1Char('\n'));
    // Setting a single wedge/hash/wavy bond flag on an atom that does not YET have a full
    // differentiated substituent pattern (e.g. a plain two-atom fragment the user just started
    // drawing) is completely normal mid-draw -- the flag is what LATER perception uses to
    // decide the atom is a stereocenter as the user keeps building, not a precondition for it.
    // Indigo's molfile loader disagrees by default: it runs full stereocenter perception on
    // load and throws "direction of bond #N makes no sense" the moment a stereo-flagged bond
    // doesn't yet form a valid stereocenter (confirmed by direct probe -- this is exactly what
    // silently dropped every wedge/hash/wavy bond drawn via the BOND_UP/DOWN/UPDOWN tools:
    // this reload failed, indigoLoadMoleculeFromString returned <0, this function returned
    // false, and the caller (DocumentState::addBond) never checks that return value, so the
    // bond silently stayed a plain unstyled single bond with no error shown anywhere).
    // "ignore-stereochemistry-errors" (indigo_options.cpp) is Indigo's own documented escape
    // hatch for exactly this: molfile_loader_postload.cpp's stereocenter-validation pass skips
    // the throw and calls addStereocentersIgnoreBad() instead when this option is set, which is
    // the right semantics for a live editor. Scoped tightly around just this one reload and
    // restored to strict afterward so it doesn't loosen validation for anything else loaded on
    // this document's session later (e.g. a pasted fragment or an imported file with a
    // genuinely malformed stereo bond should still be caught).
    indigoSetOptionBool("ignore-stereochemistry-errors", 1);
    int newHandle = indigoLoadMoleculeFromString(patchedText.toUtf8().constData());
    indigoSetOptionBool("ignore-stereochemistry-errors", 0);
    if (newHandle < 0) {
        m_lastError = QString::fromUtf8(indigoGetLastError());
        return false;
    }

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

    return true;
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

QList<int> EditableMolecule::rgroupNumbers() const { return m_ext.rgroups.keys(); }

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

