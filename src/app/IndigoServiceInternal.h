#pragma once

#include "IndigoService.h"
#include "IndigoLoad.h"
#include "indigo.h"
#include <QCoreApplication>
#include <QMetaObject>
#include <QPointer>
#include <QPointF>
#include <QRegularExpression>
#include <QString>
#include <functional>

// Strips cosmetic "M  SDS" (Sgroup display/expanded-state) lines before re-parsing a molfile
// for analysis. These lines are display-only (contracted vs. expanded Sgroup brackets) and
// never affect atoms/bonds/properties -- but a batched multi-index "M  SDS EXP" line (more than
// one Sgroup per line) breaks Indigo's strict fixed-column V2000 reader if the count field spills
// past its 3-character width (happens once 10+ Sgroups share a line), which the app's own
// re-serialization of an expanded biopolymer document can produce. Safe to drop outright for
// this read-only analysis pass since only the original document (unaffected) is ever displayed
// or saved -- this sanitized copy is used solely for indigoLoadMoleculeFromString here.
inline QString sanitizeMolfileForAnalysis(const QString &molfile) {
    static const QRegularExpression sdsLine(
        QStringLiteral("^M  SDS.*$\\n?"),
        QRegularExpression::MultilineOption);
    QString out = molfile;
    out.remove(sdsLine);
    return out;
}

// The worker's MOL serializer switches to $RXN (reaction) format whenever the
// structure has a reaction arrow — indigoLoadMoleculeFromString() cannot parse
// that (it expects a single-molecule counts line, not "$RXN"'s multi-$MOL
// header) and fails with a scanner "end of stream" error. Molecule-level
// properties/stereo-descriptors/validation don't have a single well-defined
// value for a whole multi-molecule reaction scheme, so these are skipped
// gracefully here rather than attempted — same treatment as an empty molfile.
inline bool isReactionFormat(const QString &data) {
    const QString trimmed = data.trimmed();
    if (trimmed.startsWith(QLatin1String("$RXN"))) {
        return true;
    }
    if (trimmed.contains(QLatin1String("M  END")) ||
        trimmed.contains(QLatin1String("V2000")) ||
        trimmed.contains(QLatin1String("V3000")) ||
        trimmed.startsWith(QLatin1String("{"))) {
        return false;
    }
    return !trimmed.contains(QLatin1Char('\n')) && trimmed.contains(QLatin1String(">>"));
}

// QPointer's guard is documented as safe only when checked from the pointed-to
// object's own thread (or with extra synchronization) -- checking it directly from
// a QtConcurrent background thread and then emitting on it is a real, if narrow,
// race against ~IndigoService() running concurrently on the GUI thread (mainly at
// app shutdown, if a slow Indigo call is still in flight). This posts the
// check-and-emit onto the GUI thread instead, where both the check and any
// concurrent destruction are serialized by the same single-threaded event loop.
inline void emitOnGuiThread(QPointer<IndigoService> self, std::function<void(IndigoService *)> fn) {
    if (!qApp) return;
    QMetaObject::invokeMethod(qApp, [self, fn]() {
        if (self) fn(self.data());
    }, Qt::QueuedConnection);
}

// indigoLayout/indigoClean2d relayout atoms around whatever origin the algorithm
// picks internally (typically near 0,0), which silently relocates the whole
// structure on the page even though only its geometry, not its position, was
// asked to change. Averages atom xyz (molecule) or every reaction molecule's
// atoms (reaction) into one centroid so callers can shift the result back.
inline QPointF indigoCentroid(int mol, bool isRxn) {
    double sumX = 0, sumY = 0;
    int count = 0;
    auto accumulate = [&](int m) {
        int it = indigoIterateAtoms(m);
        if (it < 0) return;
        int a;
        while ((a = indigoNext(it)) > 0) {
            float* xyz = indigoXYZ(a);
            if (xyz) {
                sumX += xyz[0];
                sumY += xyz[1];
                count++;
            }
            indigoFree(a);
        }
        indigoFree(it);
    };
    if (isRxn) {
        int mit = indigoIterateMolecules(mol);
        if (mit >= 0) {
            int m;
            while ((m = indigoNext(mit)) > 0) { accumulate(m); indigoFree(m); }
            indigoFree(mit);
        }
    } else {
        accumulate(mol);
    }
    if (count == 0) return QPointF(0, 0);
    return QPointF(sumX / count, sumY / count);
}

// Shifts every atom (and, for reactions, every molecule's atoms) by (dx, dy).
inline void indigoShiftAll(int mol, bool isRxn, double dx, double dy) {
    if (dx == 0.0 && dy == 0.0) return;
    auto shift = [&](int m) {
        int it = indigoIterateAtoms(m);
        if (it < 0) return;
        int a;
        while ((a = indigoNext(it)) > 0) {
            float* xyz = indigoXYZ(a);
            if (xyz) indigoSetXYZ(a, xyz[0] + static_cast<float>(dx), xyz[1] + static_cast<float>(dy), xyz[2]);
            indigoFree(a);
        }
        indigoFree(it);
    };
    if (isRxn) {
        int mit = indigoIterateMolecules(mol);
        if (mit >= 0) {
            int m;
            while ((m = indigoNext(mit)) > 0) { shift(m); indigoFree(m); }
            indigoFree(mit);
        }
    } else {
        shift(mol);
    }
}

// Indigo's pKa model returns a number for any molecule (about 10.5 for hexane). Report a pKa
// only when there is something to ionise: a nitrogen, or O/S/P/Se/As carrying a hydrogen.
inline bool hasIonisableGroup(int mol) {
    bool found = false;
    const int it = indigoIterateAtoms(mol);
    if (it < 0) return true;  // cannot tell: keep Indigo's value
    for (int a = indigoNext(it); a > 0; a = indigoNext(it)) {
        if (!found) {
            const int z = indigoAtomicNumber(a);
            if (z == 7) {
                found = true;
            } else if (z == 8 || z == 15 || z == 16 || z == 33 || z == 34) {
                int h = 0;
                if (indigoCountHydrogens(a, &h) >= 0 && h > 0) found = true;
            }
        }
        indigoFree(a);
    }
    indigoFree(it);
    return found;
}
