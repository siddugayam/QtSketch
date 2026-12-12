#pragma once

#include "indigo.h"

// Loading helpers for structures that may carry a wedge, hash or wavy bond on an atom that is not
// a stereocenter. Such drawings are legal on the canvas (EditableMolecule::setBondStereo allows
// them) and common in files from other editors, but Indigo's loader rejects them by default with
// "direction of bond #N makes no sense". The strict load runs first, so everything that loaded
// before behaves exactly as before; only a failed load is retried with stereo errors ignored.
// Both must be called with the target Indigo session active.

template <typename LoadFn>
inline int indigoLoadIgnoringBadStereo(LoadFn load, const char* text) {
    const int handle = load(text);
    if (handle >= 0) return handle;
    int previous = 0;
    if (indigoGetOptionBool("ignore-stereochemistry-errors", &previous) < 0) previous = 0;
    if (previous) return handle;
    indigoSetOptionBool("ignore-stereochemistry-errors", 1);
    const int retried = load(text);
    indigoSetOptionBool("ignore-stereochemistry-errors", 0);
    return retried;
}

inline int loadMoleculeTolerant(const char* text) {
    return indigoLoadIgnoringBadStereo(indigoLoadMoleculeFromString, text);
}

inline int loadReactionTolerant(const char* text) {
    return indigoLoadIgnoringBadStereo(indigoLoadReactionFromString, text);
}

// True when a structure has no drawing to show: no coordinates, or 3D ones (a conformer from an
// SDF file), whose x/y projection can put atoms on top of each other.
inline bool needs2dLayout(int mol) {
    return indigoHasCoord(mol) <= 0 || indigoHasZCoord(mol) > 0;
}
