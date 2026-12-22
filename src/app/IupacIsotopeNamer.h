#pragma once

#include <QString>
#include <cstddef>
#include <map>
#include <set>
#include <tuple>
#include <vector>

// Isotope nomenclature helpers extracted verbatim from IupacNamer.cpp (Phase 13 WS1).

QString isotopeElementSymbol(int atomicNumber);
QString isoMultiPrefix(size_t k);
QString insertUniqueHeteroatomIsotopeDescriptor(const QString &baseName,
                                               int atomicNumber,
                                               const QString &isoDesc);
QString tryFormatDeuteratedSubstituentName(
    int mol,
    const std::vector<std::tuple<int, int, int>> &dAtoms,
    const QString &baseName);
bool iupacIsotopeStrippingPreservesStereo(int origMol, int strippedSameIdxMol);
bool iupacRemoveAtomsAndVerifySurvivingStereo(int origMol,
                                              int cloneMol,
                                              const std::map<int, int> &srcToClonePre,
                                              const std::set<int> &remHeavySrc,
                                              const std::vector<int> &atomsToRemove);
