#ifndef BONDSTEREOPERCEPTION_H
#define BONDSTEREOPERCEPTION_H

#include <QChar>
#include <map>
#include <set>
#include <utility>

// Maps each stereo-defined double bond (keyed by its two atom indices, min first)
// to its E/Z CIP descriptor, read directly from Indigo's KET JSON "cip" bond field.
// Shared between IupacNamer.cpp (name generation), IndigoService::calcStereoDescriptors
// (UI bond-label display), and EditableMolecule::allBondCipLabels (canvas rendering) --
// see IUPAC Blue Book Coverage.md item 8. Must be called within an active Indigo session.
//
// Lives in its own small translation unit (mirroring BondAngleSuggester.h/.cpp's
// pattern) rather than in IupacNamer.cpp, specifically so molecule_model (which
// EditableMolecule.cpp is part of) can link it without also pulling in the whole
// naming engine -- IupacNamer.cpp is separately compiled directly into both sketch
// and iupac_namer_test, so adding it to molecule_model's own sources would produce
// duplicate-symbol link errors for sketch.exe (which links both).
std::map<std::pair<int,int>, QChar> computeIndigoBondCIP(int mol);

// Native-only Indigo bond CIP extractor (no fallback overrides). Returns false
// if Indigo's native CIP calculator fails on any component.
bool computeNativeIndigoBondCIP(int mol, std::map<std::pair<int, int>, QChar> &outBonds);

// Pure-C++ IUPAC 2013 CIP helpers. Keys are Indigo atom indices (or
// sorted atom-index pairs for double bonds).
std::map<int, QChar> computeFallbackAtomCIP(int mol);
std::map<std::pair<int,int>, QChar> computeFallbackBondCIP(int mol);

// Primary IUPAC-2013 digraph CIP atom resolver (falls back to Indigo only for
// any unresolved INDIGO_ABS stereocenter). Keys are Indigo atom indices.
std::map<int, QChar> computeAtomCIP(int mol, bool *outBoundedRefused = nullptr);

// Returns true if any INDIGO_ABS stereocenter in `mol` is missing from `resolvedIndigoCip`
// (or if stereocenter iteration fails).
bool hasUnresolvedAbsStereocenter(int mol,
                                  const std::map<int, QChar> &resolvedIndigoCip);

// Graph-indexed counterpart to hasUnresolvedAbsStereocenter; if `subsetGraphIds` is
// non-null, only INDIGO_ABS centers whose graph id is in that set are checked.
bool hasUnresolvedGraphAbsCenter(int mol,
                                 const std::map<int, int> &indigoToGraphIdx,
                                 const std::map<int, QChar> &stereoByGraphId,
                                 const std::set<int> *subsetGraphIds = nullptr);

// Estimated work for Indigo's CIP ranking, in comparison steps over all stereocenters and stereo
// double bonds; counting stops at `cap`.
long cipRankingCost(int mol, long cap);

// indigoAddCIPStereoDescriptors with a guard. Indigo has no time limit for the ranking, and on
// symmetric cages (the C20H20 library template, for one) it never returns. Such structures are
// refused here: the result is -1 and the molecule keeps no CIP labels.
int addCipDescriptorsBounded(int mol);

#endif // BONDSTEREOPERCEPTION_H
