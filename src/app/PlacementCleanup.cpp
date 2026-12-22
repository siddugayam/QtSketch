// src/app/PlacementCleanup.cpp
#include "PlacementCleanup.h"

#include <QHash>
#include <QSet>
#include <cmath>
#include <algorithm>
#include <QDebug>

// Find pairs of atoms that are too close together
QList<std::pair<AtomId, AtomId>> PlacementCleanup::findNearCoincidentPairs(
    EditableMolecule& mol, const QList<AtomId>& newlyPlacedAtoms, double minSeparation) {
    QList<std::pair<AtomId, AtomId>> closePairs;
    QSet<AtomId> newAtomSet(newlyPlacedAtoms.begin(), newlyPlacedAtoms.end());

    // Only check pairs among newly placed atoms
    for (int i = 0; i < newlyPlacedAtoms.size(); ++i) {
        AtomId id1 = newlyPlacedAtoms[i];
        double x1 = 0, y1 = 0;
        if (!mol.atomPos(id1, x1, y1)) continue;

        for (int j = i + 1; j < newlyPlacedAtoms.size(); ++j) {
            AtomId id2 = newlyPlacedAtoms[j];
            double x2 = 0, y2 = 0;
            if (!mol.atomPos(id2, x2, y2)) continue;

            double dx = x2 - x1;
            double dy = y2 - y1;
            double dist = std::sqrt(dx * dx + dy * dy);

            if (dist < minSeparation) {
                closePairs.append({id1, id2});
            }
        }
    }

    return closePairs;
}

// Nudge an atom to achieve target bond length
// atomToMove: the atom to move
// fixedAtom: the atom to stay fixed
// targetLength: the desired bond length
// tolerance: acceptable deviation
// Returns true if the atom was moved
bool PlacementCleanup::nudgeToBondLength(EditableMolecule& mol, AtomId atomToMove, AtomId fixedAtom,
                                        double targetLength, double tolerance) {
    double fx = 0, fy = 0;
    if (!mol.atomPos(fixedAtom, fx, fy)) return false;

    double mx = 0, my = 0;
    if (!mol.atomPos(atomToMove, mx, my)) return false;

    double dx = mx - fx;
    double dy = my - fy;
    double currentLength = std::sqrt(dx * dx + dy * dy);

    if (currentLength == 0) {
        // Atoms are coincident, move atomToMove to a default position
        mol.setAtomPos(atomToMove, fx + targetLength, fy);
        return true;
    }

    if (std::abs(currentLength - targetLength) < tolerance) {
        return false;  // Already close enough
    }

    // Scale the vector to the target length
    double scale = targetLength / currentLength;
    double newX = fx + dx * scale;
    double newY = fy + dy * scale;

    mol.setAtomPos(atomToMove, newX, newY);
    return true;
}

// Run cleanup on newly placed atoms
// Only modifies atoms in newlyPlacedAtoms, not any pre-existing atoms
QList<AtomId> PlacementCleanup::cleanupPlacement(EditableMolecule& mol, 
                                                const QList<AtomId>& newlyPlacedAtoms,
                                                double targetBondLength,
                                                EditableMolecule::MergeResult* outMergeResult,
                                                bool keepNewAtomsApart) {
    QList<AtomId> movedAtoms;
    if (newlyPlacedAtoms.size() <= 1) {
        // Single atom placements don't need cleanup
        if (outMergeResult) *outMergeResult = EditableMolecule::MergeResult{};
        return movedAtoms;
    }

    // Capture pre-existing atoms before merge to check invariants
    QSet<AtomId> preExistingAtoms;
    for (AtomId id : mol.atomIds()) {
        if (!newlyPlacedAtoms.contains(id)) {
            preExistingAtoms.insert(id);
        }
    }

    // Step 1: Fix near-coincident atoms, scoped to newly placed atoms so
    // pre-existing atoms in the document are never merged with each other
    EditableMolecule::MergeResult mergeResult = mol.mergeOverlappingAtoms(0.1, newlyPlacedAtoms, keepNewAtomsApart);
    if (outMergeResult) *outMergeResult = mergeResult;

    // Chemistry-invariant verification: assert/warn if any pre-existing atom was merged away
    for (auto it = mergeResult.mergedAway.constBegin(); it != mergeResult.mergedAway.constEnd(); ++it) {
        AtomId doomed = it.key();
        if (preExistingAtoms.contains(doomed)) {
            qWarning() << "PlacementCleanup: chemistry invariant violated, pre-existing atom"
                       << doomed << "was merged away";
        }
    }

    // Filter newlyPlacedAtoms to surviving atoms (excluding those merged away)
    QList<AtomId> survivingNewAtoms;
    for (AtomId id : newlyPlacedAtoms) {
        if (!mergeResult.mergedAway.contains(id)) {
            survivingNewAtoms.append(id);
        }
    }

    // Step 2: Fix attachment-bond lengths for surviving newly placed atoms.
    //
    // Only the attachment bond -- the connection between the newly placed structure and the
    // pre-existing document -- is normalized. Bonds where BOTH endpoints are newly placed
    // belong to the tool/template that built them (ring/chain geometry already uses
    // targetBondLength by construction; a template graft's internal bonds are deliberately
    // its OWN lengths) and must not change. Moving only the attaching atom would stretch or
    // squash those internal bonds, so the whole newly placed fragment attached through that
    // bond is translated rigidly instead. A multi-atom fragment with more than one attachment
    // bond cannot be corrected by a translation without breaking another attachment, so it
    // is left as placed.
    const QSet<AtomId> survivingNewSet(survivingNewAtoms.cbegin(), survivingNewAtoms.cend());
    QHash<AtomId, QList<AtomId>> newNeighbors;           // new-new bonds only
    QHash<AtomId, QList<AtomId>> attachments;            // new atom -> pre-existing partners
    for (BondId bid : mol.bondIds()) {
        AtomId a1 = -1, a2 = -1;
        if (!mol.bondEndpoints(bid, a1, a2)) continue;
        const bool new1 = survivingNewSet.contains(a1), new2 = survivingNewSet.contains(a2);
        if (new1 && new2) {
            newNeighbors[a1].append(a2);
            newNeighbors[a2].append(a1);
        } else if (new1 && preExistingAtoms.contains(a2)) {
            attachments[a1].append(a2);
        } else if (new2 && preExistingAtoms.contains(a1)) {
            attachments[a2].append(a1);
        }
    }

    QSet<AtomId> handled;
    for (AtomId newAtom : survivingNewAtoms) {
        if (handled.contains(newAtom) || !attachments.contains(newAtom)) continue;

        // Newly placed fragment containing newAtom, connected through new-new bonds.
        QList<AtomId> fragment{newAtom};
        QSet<AtomId> inFragment{newAtom};
        for (int i = 0; i < fragment.size(); ++i) {
            for (AtomId nb : newNeighbors.value(fragment[i])) {
                if (!inFragment.contains(nb)) { inFragment.insert(nb); fragment.append(nb); }
            }
        }
        int attachmentCount = 0;
        for (AtomId id : fragment) attachmentCount += attachments.value(id).size();
        for (AtomId id : fragment) handled.insert(id);

        if (fragment.size() == 1) {
            // A lone new atom has no internal bonds to preserve: nudge each attachment.
            for (AtomId otherAtom : attachments.value(newAtom)) {
                if (nudgeToBondLength(mol, newAtom, otherAtom, targetBondLength, BOND_LENGTH_TOLERANCE)
                    && !movedAtoms.contains(newAtom)) {
                    movedAtoms.append(newAtom);
                }
            }
            continue;
        }
        if (attachmentCount != 1) continue;

        double ox = 0, oy = 0;
        if (!mol.atomPos(newAtom, ox, oy)) continue;
        if (!nudgeToBondLength(mol, newAtom, attachments.value(newAtom).first(),
                               targetBondLength, BOND_LENGTH_TOLERANCE)) continue;
        double nx = 0, ny = 0;
        mol.atomPos(newAtom, nx, ny);
        const double dx = nx - ox, dy = ny - oy;
        for (AtomId id : fragment) {
            if (id != newAtom) {
                double x = 0, y = 0;
                if (mol.atomPos(id, x, y)) mol.setAtomPos(id, x + dx, y + dy);
            }
            if (!movedAtoms.contains(id)) movedAtoms.append(id);
        }
    }

    return movedAtoms;
}
