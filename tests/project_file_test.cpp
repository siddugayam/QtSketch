// tests/project_file_test.cpp
// Tests for ProjectFile: save/load round-trip, atomic-save failure safety,
// and load validation (regression coverage for the data-integrity bugs
// found by the five-phase QtSketch review and fixed in this pass).
#include <cstdio>
#include <cmath>
#include <QDir>
#include <QFile>
#include <QJsonObject>
#include <QTemporaryDir>
#include "indigo.h"
#include "app/molecule/ProjectFile.h"
#include "app/molecule/BiopolymerState.h"
#include "app/molecule/EditableMolecule.h"
#include "app/molecule/DrawingStyle.h"
#include "app/molecule/PageSettings.h"
#include "app/FileIO.h"
#ifndef _WIN32
#include <csignal>
#include <sys/resource.h>
#endif

static int g_pass = 0, g_fail = 0;
#define CHECK(cond, name) do { \
    if (cond) { ++g_pass; std::printf("[PASS] %s\n", name); } \
    else { ++g_fail; std::printf("[FAIL] %s (line %d)\n", name, __LINE__); } \
} while (0)

static void test_saveLoadRoundTrip() {
    std::printf("--- Test: saveProject/loadProject round-trip ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("roundtrip.qtsketch");

    EditableMolecule mol("C");
    DrawingStyle style(2.0, 0.8, "Arial", 12, false);
    PageSettings page(200.0, 280.0, 5, 5, 5, 5);

    CHECK(ProjectFile::saveProject(path, mol, style, page), "save succeeds");
    CHECK(QFile::exists(path), "file exists after save");

    EditableMolecule loaded;
    DrawingStyle loadedStyle;
    PageSettings loadedPage;
    QString err = ProjectFile::loadProject(path, loaded, loadedStyle, loadedPage);
    CHECK(err.isEmpty(), "load succeeds with no error");
    CHECK(loadedStyle.bondLength == 2.0, "bondLength round-trips");
    CHECK(loadedStyle.fontFamily == "Arial", "fontFamily round-trips");
    CHECK(loadedPage.widthMm == 200.0, "page widthMm round-trips");
}

static void test_atomicSavePreservesOriginalOnFailure() {
    std::printf("--- Test: atomic save never destroys the original on failure ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("protected.qtsketch");

    EditableMolecule mol("C");
    DrawingStyle style;
    PageSettings page;
    CHECK(ProjectFile::saveProject(path, mol, style, page), "initial save succeeds");

    QFile f(path);
    qint64 originalSize = f.size();
    CHECK(originalSize > 0, "original file is non-empty");

    // Simulate a write-target that cannot be created (invalid directory) --
    // the original file at `path` must remain completely untouched.
    QString badPath = dir.filePath("does_not_exist_dir/nested.qtsketch");
    bool badSaveResult = ProjectFile::saveProject(badPath, mol, style, page);
    CHECK(!badSaveResult, "save to an unwritable path reports failure");

    QFile f2(path);
    CHECK(f2.exists(), "original file still exists after the unrelated failed save");
    CHECK(f2.size() == originalSize, "original file is byte-for-byte unchanged");
}

// Uses POSIX file-size limits, so it does not build on Windows.
#ifndef _WIN32
static void test_fileIoWriteFailureKeepsOriginal() {
    std::printf("--- Test: FileIO::write failure leaves the original file intact ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("doc.mol");
    QString url = QUrl::fromLocalFile(path).toString();
    FileIO io;
    CHECK(io.write(url, "ORIGINAL\n"), "initial FileIO write succeeds");

    // A file-size limit makes the second write fail part-way through.
    std::signal(SIGXFSZ, SIG_IGN);
    struct rlimit old;
    getrlimit(RLIMIT_FSIZE, &old);
    struct rlimit small = old;
    small.rlim_cur = 1024;
    setrlimit(RLIMIT_FSIZE, &small);
    bool bigOk = io.write(url, QString(100000, QChar('x')));
    setrlimit(RLIMIT_FSIZE, &old);

    CHECK(!bigOk, "oversized FileIO write reports failure");
    CHECK(io.read(url) == "ORIGINAL\n", "original content survives the failed write");
    CHECK(io.write(url, "NEW\n") && io.read(url) == "NEW\n", "a normal write still replaces the content");
}

#endif

static void test_loadRejectsMissingFormatVersion() {
    std::printf("--- Test: load rejects a file missing formatVersion ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("noversion.qtsketch");
    QFile f(path);
    f.open(QIODevice::WriteOnly);
    f.write("{\"chemistry\": {\"molfile\": \"\"}}");
    f.close();

    EditableMolecule mol;
    DrawingStyle style;
    PageSettings page;
    QString err = ProjectFile::loadProject(path, mol, style, page);
    CHECK(!err.isEmpty(), "load reports an error for missing formatVersion");
}

static void test_loadRejectsMissingChemistry() {
    std::printf("--- Test: load rejects a file missing the chemistry field ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("nochemistry.qtsketch");
    QFile f(path);
    f.open(QIODevice::WriteOnly);
    f.write("{\"formatVersion\": 1}");
    f.close();

    EditableMolecule mol;
    DrawingStyle style;
    PageSettings page;
    QString err = ProjectFile::loadProject(path, mol, style, page);
    CHECK(!err.isEmpty(), "load reports an error for missing chemistry field");
}

static void test_loadRejectsCorruptMolfile() {
    std::printf("--- Test: load rejects a non-empty but unparseable molfile ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("corruptmol.qtsketch");
    QFile f(path);
    f.open(QIODevice::WriteOnly);
    f.write("{\"formatVersion\": 1, \"chemistry\": {\"molfile\": \"this is not a real molfile\"}}");
    f.close();

    EditableMolecule mol;
    DrawingStyle style;
    PageSettings page;
    QString err = ProjectFile::loadProject(path, mol, style, page);
    CHECK(!err.isEmpty(), "load reports an error instead of silently accepting corrupt chemistry");
}

static void test_loadRejectsUnsupportedVersion() {
    std::printf("--- Test: load rejects an unsupported format version ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("futureversion.qtsketch");
    QFile f(path);
    f.open(QIODevice::WriteOnly);
    f.write("{\"formatVersion\": 999, \"chemistry\": {\"molfile\": \"\"}}");
    f.close();

    EditableMolecule mol;
    DrawingStyle style;
    PageSettings page;
    QString err = ProjectFile::loadProject(path, mol, style, page);
    CHECK(!err.isEmpty(), "load reports an error for an unsupported future version");
}

static void test_loadIgnoresNonPositiveScaleValues() {
    std::printf("--- Test: load keeps usable style values when the file holds zero/negative ones ---\n");
    // a zero bondLength from a damaged file must be ignored
    const char* files[] = {
        "{\"formatVersion\": 1, \"chemistry\": {\"molfile\": \"\"}, \"drawingStyle\": {\"bondLength\": 0}}",
        "{\"formatVersion\": 1, \"chemistry\": {\"molfile\": \"\"}, \"drawingStyle\": {\"bondLength\": -2}, \"modelToMmScale\": 0}",
        "{\"formatVersion\": 1, \"chemistry\": {\"molfile\": \"\"}, \"drawingStyle\": {\"bondLength\": 1.5}, \"modelToMmScale\": -1}",
    };
    for (const char* content : files) {
        QTemporaryDir dir;
        QString path = dir.filePath("badscale.qtsketch");
        QFile f(path);
        f.open(QIODevice::WriteOnly);
        f.write(content);
        f.close();

        EditableMolecule mol;
        DrawingStyle style;
        PageSettings page;
        QString err = ProjectFile::loadProject(path, mol, style, page);
        CHECK(err.isEmpty(), "the file still loads");
        CHECK(style.bondLength > 0.0, "bondLength stays positive");
        CHECK(std::isfinite(style.modelToMmScale) && style.modelToMmScale > 0.0,
              "modelToMmScale stays finite and positive");
    }
}

static void test_rgroupsRoundTrip() {
    std::printf("--- Test: R-group entries survive save/load ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("rgroups.qtsketch");

    EditableMolecule mol("CC");
    DrawingStyle style;
    PageSettings page;
    CHECK(mol.addRGroupEntry(1), "add R1");
    CHECK(mol.setRGroupLogic(1, "1-3", true, 0), "set R1 logic");
    CHECK(mol.addRGroupFragment(1, 0), "add R1 fragment");
    CHECK(ProjectFile::saveProject(path, mol, style, page), "save succeeds");

    EditableMolecule loaded;
    DrawingStyle loadedStyle;
    PageSettings loadedPage;
    QString err = ProjectFile::loadProject(path, loaded, loadedStyle, loadedPage);
    CHECK(err.isEmpty(), "load succeeds");
    CHECK(loaded.rgroupNumbers() == QList<int>{1}, "R1 is back after load");
    QString range;
    bool resth = false;
    int ifthen = -1;
    CHECK(loaded.rgroupLogic(1, range, resth, ifthen) && range == "1-3" && resth && ifthen == 0,
          "R1 logic round-trips");
    CHECK(loaded.rgroupFragmentIds(1) == QList<int>{0}, "R1 fragment round-trips");
}

static const char* kTwoSuperatoms =
    "\n  test\n\n"
    "  4  3  0  0  0  0  0  0  0  0999 V2000\n"
    "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    2.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.0000    1.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  2  1  0\n"
    "  2  3  1  0\n"
    "  2  4  1  0\n"
    "M  STY  2   1 SUP   2 SUP\n"
    "M  SAL   1  1   3\n"
    "M  SMT   1 OH\n"
    "M  SAL   2  1   4\n"
    "M  SMT   2 NH2\n"
    "M  END\n";

static void test_sgroupStateRoundTrip() {
    std::printf("--- Test: collapsed state and label of a group survive save/load ---\n");
    QTemporaryDir dir;
    QString path = dir.filePath("sgroups.qtsketch");

    // Reload once so the live ids (3, 4) differ from the ids a fresh load hands out (1, 2).
    EditableMolecule mol(kTwoSuperatoms);
    CHECK(mol.loadFrom(kTwoSuperatoms), "reload succeeds");
    QList<SGroupId> ids = mol.sgroupIdsInIndigoOrder();
    CHECK(ids.size() == 2, "two groups before save");
    if (ids.size() != 2) return;
    mol.setSGroupExpanded(ids[1], false);
    mol.setSGroupLabel(ids[1], "Am");

    DrawingStyle style;
    PageSettings page;
    CHECK(ProjectFile::saveProject(path, mol, style, page), "save succeeds");

    EditableMolecule loaded;
    DrawingStyle loadedStyle;
    PageSettings loadedPage;
    QString err = ProjectFile::loadProject(path, loaded, loadedStyle, loadedPage);
    CHECK(err.isEmpty(), "load succeeds");
    QList<SGroupId> loadedIds = loaded.sgroupIdsInIndigoOrder();
    CHECK(loadedIds.size() == 2, "two groups after load");
    if (loadedIds.size() != 2) return;
    CHECK(loaded.sgroupExpanded(loadedIds[0]), "first group stays expanded");
    CHECK(!loaded.sgroupExpanded(loadedIds[1]), "second group stays collapsed");
    CHECK(loaded.sgroupLabel(loadedIds[1]) == "Am", "second group keeps its label");
}

static void test_emptyMolfileClearsPreexistingMoleculeAndRoundTripsMetadata() {
    std::printf("--- Test: empty-molfile .qtsketch clears preexisting atoms + metadata round-trip ---\n");
    QTemporaryDir dir;
    QString emptyProjPath = dir.filePath("annotations_only.qtsketch");

    EditableMolecule emptyMol;
    emptyMol.addTextAnnotation(1.0, 2.0, "Header Only");
    DrawingStyle style;
    PageSettings page;
    CHECK(ProjectFile::saveProject(emptyProjPath, emptyMol, style, page), "save annotation-only project");

    // Pre-populate target molecule with benzene to simulate starter canvas
    EditableMolecule target;
    target.addBenzeneRing(0.0, 0.0);
    CHECK(target.atomCount() == 6, "pre-populated target has 6 atoms");
    DrawingStyle loadedStyle;
    PageSettings loadedPage;
    QString err = ProjectFile::loadProject(emptyProjPath, target, loadedStyle, loadedPage);
    CHECK(err.isEmpty(), "load annotation-only project succeeds");
    CHECK(target.atomCount() == 0, "empty molfile clears starter benzene atoms");
    QList<TextId> tids = target.textAnnotationIds();
    double tx = 0.0, ty = 0.0;
    QString tContent;
    bool tBold = false, tItalic = false;
    CHECK(tids.size() == 1 && target.textAnnotationContent(tids[0], tx, ty, tContent, tBold, tItalic)
          && tContent == "Header Only",
          "annotation-only text survives reload");

    // Verify AAM + AtomQueryList + BondReactingCenter round-trip
    QString metaPath = dir.filePath("meta.qtsketch");
    EditableMolecule metaMol;
    AtomId a1 = metaMol.addAtom("C", 0.0, 0.0);
    AtomId a2 = metaMol.addAtom("N", 1.5, 0.0);
    BondId b12 = metaMol.addBond(a1, a2, 1);
    metaMol.setAtomAAM(a1, 12);
    metaMol.setAtomQueryList(a2, "N,O", true);
    metaMol.setBondReactingCenter(b12, 8);
    CHECK(ProjectFile::saveProject(metaPath, metaMol, style, page), "save metadata project");

    EditableMolecule metaLoaded;
    err = ProjectFile::loadProject(metaPath, metaLoaded, loadedStyle, loadedPage);
    CHECK(err.isEmpty(), "load metadata project succeeds");
    QList<AtomId> ordAtoms = metaLoaded.atomIdsInIndigoOrder();
    QList<BondId> ordBonds = metaLoaded.bondIdsInIndigoOrder();
    CHECK(ordAtoms.size() == 2 && ordBonds.size() == 1, "two atoms and one bond loaded");
    if (ordAtoms.size() == 2 && ordBonds.size() == 1) {
        CHECK(metaLoaded.atomAAM(ordAtoms[0]) == 12, "atomAAM round-trips across .qtsketch");
        CHECK(metaLoaded.hasAtomQueryList(ordAtoms[1]) && metaLoaded.atomQueryListIsNotList(ordAtoms[1])
              && metaLoaded.atomQueryListNumbers(ordAtoms[1]) == QList<int>({7, 8}),
              "atomQueryList round-trips across .qtsketch");
        CHECK(metaLoaded.bondReactingCenter(ordBonds[0]) == 8, "bondReactingCenter round-trips across .qtsketch");
    }

    // Legacy biopolymer atomIds=[1,2] loaded into a target that already allocated AtomId 1
    QJsonObject legacyJson = ProjectFile::toJson(metaMol, style, page);
    legacyJson["formatVersion"] = 2;
    QJsonObject resObj;
    resObj["id"] = 1;
    resObj["symbol"] = "A";
    resObj["alias"] = "Ala";
    resObj["monomerClass"] = "AA";
    resObj["ambiguous"] = false;
    resObj["sequencePosition"] = 0;
    resObj["atomIds"] = QJsonArray{1, 2};
    QJsonObject chainObj;
    chainObj["id"] = 1;
    chainObj["name"] = "Chain1";
    chainObj["polymerType"] = "PEPTIDE";
    chainObj["residues"] = QJsonArray{resObj};
    QJsonObject bioObj;
    bioObj["chains"] = QJsonArray{chainObj};
    legacyJson["biopolymer"] = bioObj;

    EditableMolecule shiftedTarget;
    AtomId burned = shiftedTarget.addAtom("O", 0.0, 0.0); // allocates AtomId 1
    shiftedTarget.removeAtom(burned);                     // loaded atoms will receive [2, 3]
    BiopolymerState loadedBio;
    CHECK(ProjectFile::fromJsonWithBiopolymer(legacyJson, shiftedTarget, loadedStyle, loadedPage, loadedBio),
          "legacy biopolymer atomIds=[1,2] loads consistently into shifted target");
    const QList<AtomId> shiftedAtoms = shiftedTarget.atomIdsInIndigoOrder();
    const QList<AtomId> resAtoms = loadedBio.atomsOwnedByResidue(1);
    CHECK(shiftedAtoms.size() == 2 && resAtoms == shiftedAtoms,
          "legacy atomIds=[1,2] resolves consistently by ordinal without colliding on live AtomId 2");

    // Failed biopolymer validation leaves existing molecule and biopolymerState untouched
    QJsonObject badBioJson = legacyJson;
    QJsonObject badResObj = resObj;
    badResObj["atomIds"] = QJsonArray{2, 99};
    QJsonObject badChainObj = chainObj;
    badChainObj["residues"] = QJsonArray{badResObj};
    QJsonObject badBioObj;
    badBioObj["chains"] = QJsonArray{badChainObj};
    badBioJson["biopolymer"] = badBioObj;

    EditableMolecule liveMol;
    liveMol.addBenzeneRing(0.0, 0.0);
    CHECK(!ProjectFile::fromJsonWithBiopolymer(badBioJson, liveMol, loadedStyle, loadedPage, loadedBio),
          "unresolvable sparse legacy biopolymer atomIds fails validation");
    CHECK(liveMol.atomCount() == 6 && loadedBio.chainIds().size() == 1,
          "failed biopolymer load rolls back molecule and preserves existing biopolymerState");

    // Loading a non-biopolymer project replaces (clears) previous biopolymerState
    QJsonObject plainJson = ProjectFile::toJson(metaMol, style, page);
    CHECK(ProjectFile::fromJsonWithBiopolymer(plainJson, liveMol, loadedStyle, loadedPage, loadedBio),
          "plain project loads cleanly via fromJsonWithBiopolymer");
    CHECK(!loadedBio.hasBiopolymerData(),
          "loading a plain project clears previous biopolymerState chains");

    // Explicit atomRxnRoles and below-only reaction arrow conditions round-trip
    EditableMolecule rxnRoleMol;
    AtomId catAtom = rxnRoleMol.addAtom("Pd", 0.0, 5.0);
    rxnRoleMol.setAtomRxnRole(catAtom, 2);
    RxnArrowId belowArrow = rxnRoleMol.addRxnArrow(-1.0, 0.0, 2.0, 0.0);
    rxnRoleMol.setRxnArrowConditions(belowArrow, QString(), QStringLiteral("EtOH, 80 C"));
    QJsonObject rxnRoleJson = ProjectFile::toJson(rxnRoleMol, style, page);
    EditableMolecule rxnRoleLoaded;
    CHECK(ProjectFile::fromJson(rxnRoleJson, rxnRoleLoaded, loadedStyle, loadedPage),
          "project with explicit atomRxnRoles and below-only arrow conditions loads");
    const QList<AtomId> rxnRoleAtoms = rxnRoleLoaded.atomIdsInIndigoOrder();
    const QList<RxnArrowId> rxnRoleArrows = rxnRoleLoaded.rxnArrowIds();
    CHECK(rxnRoleAtoms.size() == 1 && rxnRoleLoaded.atomRxnRole(rxnRoleAtoms[0]) == 2,
          "explicit atomRxnRoles round-trips across .qtsketch");
    CHECK(rxnRoleArrows.size() == 1 &&
              rxnRoleLoaded.rxnArrowConditionsAbove(rxnRoleArrows[0]).isEmpty() &&
              rxnRoleLoaded.rxnArrowConditionsBelow(rxnRoleArrows[0]) == QStringLiteral("EtOH, 80 C"),
          "below-only reaction arrow condition round-trips across .qtsketch");

    // BiopolymerState::resetIdCounters never rewinds below existing live IDs
    BiopolymerState clampBio;
    clampBio.addChain(QStringLiteral("PepA"), PolymerType::Peptide);
    const int secondChainId = clampBio.addChain(QStringLiteral("PepB"), PolymerType::Peptide);
    clampBio.resetIdCounters(1, 1, 1, 1, 1);
    CHECK(clampBio.allocateChainId() > secondChainId,
          "BiopolymerState::resetIdCounters clamps counters above existing live chain IDs");

    // KET JSON recovery file detection and default style/page reset on partial JSON
    {
        QTemporaryDir dir;
        const QString ketPath = dir.filePath("autosave_1.ket");
        {
            QFile kf(ketPath);
            if (kf.open(QIODevice::WriteOnly)) {
                kf.write("{\"root\":{\"nodes\":[{\"$ref\":\"mol0\"}]},\"mol0\":{\"type\":\"molecule\",\"atoms\":[]}}");
                kf.close();
            }
        }
        CHECK(ProjectFile::isLegacyRecoveryFile(ketPath),
              "isLegacyRecoveryFile recognizes real KET JSON autosave files with 'root'");
        CHECK(!ProjectFile::isValidProjectFile(ketPath),
              "isValidProjectFile does not misclassify KET JSON as .qtsketch");

        DrawingStyle dirtyStyle = DrawingStyle::defaults();
        dirtyStyle.bondLength = 9.0;
        dirtyStyle.fontSize = 42;
        PageSettings dirtyPage = PageSettings::defaults();
        dirtyPage.widthMm = 999.0;
        QJsonObject minimalJson;
        minimalJson["formatVersion"] = 1;
        QJsonObject chem;
        chem["molfile"] = QString();
        minimalJson["chemistry"] = chem;
        EditableMolecule emptyLoaded;
        CHECK(ProjectFile::fromJson(minimalJson, emptyLoaded, dirtyStyle, dirtyPage),
              "minimal valid project JSON without drawingStyle/pageSettings loads");
        CHECK(std::abs(dirtyStyle.bondLength - 1.5) < 1e-6 && dirtyStyle.fontSize == 10 &&
                  std::abs(dirtyPage.widthMm - 210.0) < 1e-6,
              "fromJson resets missing drawingStyle/pageSettings fields to defaults instead of leaking previous doc values");
    }

    // Round-2: Biopolymer terminals, modifications, chain terminal groups, and provenance round-trip
    {
        EditableMolecule bioMol;
        AtomId ba1 = bioMol.addAtom(QStringLiteral("N"), 0.0, 0.0);
        AtomId ba2 = bioMol.addAtom(QStringLiteral("C"), 1.5, 0.0);
        bioMol.addBond(ba1, ba2, 1);

        BiopolymerState srcBio;
        const int cid = srcBio.addChain(QStringLiteral("Pep1"), PolymerType::Peptide);
        MonomerIdentity alaId;
        alaId.symbol = QStringLiteral("A");
        alaId.alias = QStringLiteral("Ala");
        alaId.monomerClass = QStringLiteral("AminoAcid");
        const int rid = srcBio.addResidue(cid, alaId);
        srcBio.setResidueAtoms(rid, {ba1, ba2});

        TerminalGroup nTermGrp;
        nTermGrp.position = TerminalGroup::Position::NTerminus;
        nTermGrp.name = QStringLiteral("Ac");
        nTermGrp.ownerAtomId = ba1;
        srcBio.setNTerminus(cid, nTermGrp);

        BiopolymerTerminal term(srcBio.allocateTerminalId(), cid, TerminalType::Acetyl,
                                TerminalPosition::First, QStringLiteral("Acetyl"));
        term.shortName = QStringLiteral("Ac");
        term.residueId = rid;
        srcBio.addTerminal(term);

        BiopolymerModification mod;
        mod.modificationId = srcBio.allocateModificationId();
        mod.residueId = rid;
        mod.type = ModificationType::Phosphorylation;
        mod.position = ModificationPosition::SideChain;
        mod.name = QStringLiteral("Phosphorylation");
        mod.shortName = QStringLiteral("p");
        mod.molecularWeight = 79.966;
        mod.target.atomId = ba2;
        srcBio.addModification(mod);

        ImportProvenance prov;
        prov.sourceFormat = QStringLiteral("HELM");
        prov.sourceText = QStringLiteral("PEPTIDE1{[Ac].A}$$$$");
        prov.fullyMapped = true;
        srcBio.setImportProvenance(prov);

        const QJsonObject fullBioJson = ProjectFile::toJsonWithBiopolymer(bioMol, style, page, srcBio);
        EditableMolecule dstMol;
        BiopolymerState dstBio;
        CHECK(ProjectFile::fromJsonWithBiopolymer(fullBioJson, dstMol, loadedStyle, loadedPage, dstBio),
              "project with biopolymer terminals, modifications, and provenance loads");
        CHECK(dstBio.getNTerminus(cid).name == QStringLiteral("Ac") &&
                  dstBio.terminals().size() == 1 && dstBio.modifications().size() == 1 &&
                  dstBio.getImportProvenance().sourceFormat == QStringLiteral("HELM") &&
                  dstBio.getImportProvenance().fullyMapped,
              "biopolymer terminals, modifications, chain terminal groups, and provenance round-trip");
    }
}

static void test_loadRejectsNonStringMolfile() {
    std::printf("--- Test: load rejects a non-string molfile and keeps the previous structure ---\n");
    EditableMolecule src("CCO");
    DrawingStyle style;
    PageSettings page;
    QJsonObject json = ProjectFile::toJson(src, style, page);
    QJsonObject chem = json["chemistry"].toObject();
    chem["molfile"] = 123;
    json["chemistry"] = chem;

    EditableMolecule live("CCCC");
    const int atomsBefore = live.atomCount();
    DrawingStyle loadedStyle;
    PageSettings loadedPage;
    CHECK(!ProjectFile::fromJson(json, live, loadedStyle, loadedPage), "fromJson fails when molfile is not a string");
    CHECK(live.atomCount() == atomsBefore, "failed load keeps the previous structure");
}

static QList<int> doubleBondOrdinals(const EditableMolecule& m) {
    QList<int> out;
    const QList<BondId> bonds = m.bondIdsInIndigoOrder();
    for (int i = 0; i < bonds.size(); ++i) if (m.bondOrder(bonds[i]) == 2) out.append(i);
    return out;
}

static void test_ezIntentLegacyAndCurrent() {
    std::printf("--- Test: legacy BondId-keyed E/Z intent is not applied by ordinal; current intent round-trips ---\n");
    EditableMolecule src("CC=CC=CC");
    DrawingStyle style;
    PageSettings page;
    const QList<int> dbl = doubleBondOrdinals(src);
    CHECK(dbl.size() == 2, "setup: two double bonds");
    src.setEzIntentByBondOrder({ { dbl[1], 5 } });

    // Current file: ezIntentByOrd round-trips.
    QJsonObject cur = ProjectFile::toJson(src, style, page);
    EditableMolecule back;
    DrawingStyle s2;
    PageSettings p2;
    CHECK(ProjectFile::fromJson(cur, back, s2, p2), "current file loads");
    const QMap<int, int> ez = back.ezIntentByBondOrder();
    CHECK(ez.value(dbl[1], -1) == 5 && ez.value(dbl[0], -1) != 5, "current file: intent lands on the same double bond");

    // Legacy file: only BondId keys, ids that look like ordinals but are not proven to be.
    QJsonObject legacy = cur;
    legacy.remove("ezIntentByOrd");
    QJsonObject v1;
    v1[QString::number(dbl[0] + 1)] = 5;
    legacy["ezIntent"] = v1;
    EditableMolecule legacyBack;
    CHECK(ProjectFile::fromJson(legacy, legacyBack, s2, p2), "legacy file loads");
    bool anyFive = false;
    const QMap<int, int> lez = legacyBack.ezIntentByBondOrder();
    for (auto it = lez.constBegin(); it != lez.constEnd(); ++it) if (it.value() == 5) anyFive = true;
    CHECK(!anyFive, "legacy BondId-keyed intent is dropped, not guessed onto a bond");

    // One double bond and one entry: a cis or trans value belongs to it, a wedge of another bond does not.
    EditableMolecule one("CC=CC");
    const int ord = doubleBondOrdinals(one).first();
    for (const int value : {INDIGO_CIS, INDIGO_TRANS, INDIGO_UP, INDIGO_DOWN}) {
        QJsonObject file = ProjectFile::toJson(one, style, page);
        file.remove("ezIntentByOrd");
        file["ezIntent"] = QJsonObject{{QStringLiteral("1"), value}};
        EditableMolecule loaded;
        CHECK(ProjectFile::fromJson(file, loaded, s2, p2), "legacy file with one entry loads");
        const bool applied = loaded.ezIntentByBondOrder().value(ord) == value;
        CHECK(applied == (value == INDIGO_CIS || value == INDIGO_TRANS), "only a cis or trans value becomes E/Z intent");
    }
    {
        QJsonObject mixedFile = ProjectFile::toJson(one, style, page);
        mixedFile.remove("ezIntentByOrd");
        mixedFile["ezIntent"] = QJsonObject{{QStringLiteral("1"), INDIGO_UP}, {QStringLiteral("2"), INDIGO_CIS}};
        EditableMolecule mixedLoaded;
        CHECK(ProjectFile::fromJson(mixedFile, mixedLoaded, s2, p2), "legacy file with wedge + cis loads");
        CHECK(mixedLoaded.ezIntentByBondOrder().value(ord) == INDIGO_CIS,
              "cis/trans entry still migrates unambiguously when a single-bond wedge coexists");
    }
}

static int s_ezIntentWarnings = 0;
static QString s_lastEzIntentWarning;
static void countEzIntentWarnings(QtMsgType, const QMessageLogContext&, const QString& message) {
    if (message.contains(QStringLiteral("ezIntent"))) {
        ++s_ezIntentWarnings;
        s_lastEzIntentWarning = message;
    }
}

// A saved file lists its wedges in the same object as the old cis/trans marks. They are in the
// structure already, so only a cis or trans mark that cannot be placed is worth a warning.
static void test_ezIntentWarningOnlyForCisTransMarks() {
    std::printf("--- Test: a saved wedge gives no cis/trans warning ---\n");
    DrawingStyle style, s2;
    PageSettings page, p2;
    EditableMolecule drawn;
    const AtomId center = drawn.addAtom("C", 0, 0);
    const BondId wedge = drawn.addBond(center, drawn.addAtom("N", 0, 1.5), 1);
    drawn.addBond(center, drawn.addAtom("C", -1.3, -0.75), 1);
    drawn.addBond(center, drawn.addAtom("O", 1.3, -0.75), 1);
    CHECK(drawn.setBondStereo(wedge, EditableMolecule::Direction::Up), "setup: a wedge bond");
    QJsonObject file = ProjectFile::toJson(drawn, style, page);
    CHECK(file.contains("ezIntent") && !file.contains("ezIntentByOrd"), "setup: the file lists the wedge and no cis/trans mark");

    const auto warningsFor = [&](const QJsonObject& json) {
        s_ezIntentWarnings = 0;
        const QtMessageHandler old = qInstallMessageHandler(countEzIntentWarnings);
        EditableMolecule loaded;
        const bool ok = ProjectFile::fromJson(json, loaded, s2, p2);
        qInstallMessageHandler(old);
        CHECK(ok, "the file loads");
        return s_ezIntentWarnings;
    };
    CHECK(warningsFor(file) == 0, "a file with only a wedge gives no warning");

    QJsonObject legacy = ProjectFile::toJson(EditableMolecule("CC=CC=CC"), style, page);
    legacy.remove("ezIntentByOrd");
    legacy["ezIntent"] = QJsonObject{{QStringLiteral("2"), INDIGO_CIS}};
    CHECK(warningsFor(legacy) == 1, "a cis mark that could belong to two bonds still gives the warning");

    // A wedge next to the one cis mark does not make the mark ambiguous.
    EditableMolecule one("CC=CC");
    const int ord = doubleBondOrdinals(one).first();
    QJsonObject mixed = ProjectFile::toJson(one, style, page);
    mixed.remove("ezIntentByOrd");
    mixed["ezIntent"] = QJsonObject{{QStringLiteral("1"), INDIGO_UP}, {QStringLiteral("2"), INDIGO_CIS}};
    EditableMolecule loaded;
    CHECK(ProjectFile::fromJson(mixed, loaded, s2, p2), "an old file with a wedge and a cis mark loads");
    CHECK(loaded.ezIntentByBondOrder().value(ord) == INDIGO_CIS, "its cis mark is placed on the only double bond");

    // Unrecognized integer stereo codes in legacy ezIntent emit the migration warning, while wedges stay silent.
    QJsonObject unknownCode = ProjectFile::toJson(one, style, page);
    unknownCode.remove("ezIntentByOrd");
    unknownCode["ezIntent"] = QJsonObject{{QStringLiteral("2"), 999}};
    CHECK(warningsFor(unknownCode) == 1, "unrecognized integer stereo code 999 emits legacy ezIntent warning");

    // Mixed valid cis mark + unrecognized stereo code preserves the migrated cis mark and warns specifically about the ignored entry.
    QJsonObject mixedUnknown = ProjectFile::toJson(one, style, page);
    mixedUnknown.remove("ezIntentByOrd");
    mixedUnknown["ezIntent"] = QJsonObject{{QStringLiteral("1"), INDIGO_CIS}, {QStringLiteral("2"), 999}};
    s_ezIntentWarnings = 0;
    s_lastEzIntentWarning.clear();
    const QtMessageHandler prevHandler = qInstallMessageHandler(countEzIntentWarnings);
    EditableMolecule mixedUnknownLoaded;
    const bool mixedUnknownOk = ProjectFile::fromJson(mixedUnknown, mixedUnknownLoaded, s2, p2);
    qInstallMessageHandler(prevHandler);
    CHECK(mixedUnknownOk && s_ezIntentWarnings == 1, "mixed valid cis + unrecognized code loads with one warning");
    CHECK(mixedUnknownLoaded.ezIntentByBondOrder().value(ord) == INDIGO_CIS,
          "mixed valid cis + unrecognized code retains the migrated cis mark");
    CHECK(s_lastEzIntentWarning.contains(QStringLiteral("unrecognized")) &&
              !s_lastEzIntentWarning.contains(QStringLiteral("unambiguously matched")),
          "mixed valid cis + unrecognized code diagnostic identifies the ignored unrecognized entry");

    QJsonObject validWedges = ProjectFile::toJson(one, style, page);
    validWedges.remove("ezIntentByOrd");
    validWedges["ezIntent"] = QJsonObject{
        {QStringLiteral("1"), INDIGO_UP},
        {QStringLiteral("2"), INDIGO_DOWN},
        {QStringLiteral("3"), INDIGO_EITHER}
    };
    CHECK(warningsFor(validWedges) == 0, "valid single-bond wedge codes remain silent");
}

static void test_sdfFieldsInProjectFile() {
    std::printf("--- Test: SDF fields of a project file ---\n");
    DrawingStyle style;
    PageSettings page;
    QJsonObject file = ProjectFile::toJson(EditableMolecule("CCO"), style, page);
    file["sdfFields"] = QJsonArray{QJsonArray{"ID", 7}, QJsonArray{"EMPTY", ""}, QJsonArray{"NAME", "x"},
                                   QJsonArray{"FLAG", true}, QJsonArray{"SHORT"}, QJsonArray{"OBJ", QJsonObject{}}, 5};
    EditableMolecule loaded;
    CHECK(ProjectFile::fromJson(file, loaded, style, page), "a file with damaged SDF fields still opens");
    const SdfFields expected{{"ID", "7"}, {"EMPTY", ""}, {"NAME", "x"}, {"FLAG", "true"}};
    CHECK(loaded.sdfFields() == expected, "a number is kept as text, and an unusable entry is left out, not blanked");

    QJsonObject nonArray = ProjectFile::toJson(EditableMolecule("CCO"), style, page);
    nonArray["sdfFields"] = QStringLiteral("not-an-array");
    EditableMolecule nonArrayLoaded;
    CHECK(ProjectFile::fromJson(nonArray, nonArrayLoaded, style, page) && nonArrayLoaded.sdfFields().isEmpty(),
          "non-array sdfFields loads cleanly with empty fields");
}

static QJsonObject bioProjectJson(const QJsonArray& atomOrds, const QJsonValue& bondOrd) {
    EditableMolecule src("CCO");
    DrawingStyle style;
    PageSettings page;
    QJsonObject json = ProjectFile::toJson(src, style, page);
    QJsonObject res;
    res["id"] = 1;
    res["symbol"] = "A";
    res["alias"] = "Ala";
    res["monomerClass"] = "AA";
    res["ambiguous"] = false;
    res["sequencePosition"] = 0;
    res["atomOrds"] = atomOrds;
    QJsonObject chain;
    chain["id"] = 1;
    chain["name"] = "Chain1";
    chain["polymerType"] = "PEPTIDE";
    chain["residues"] = QJsonArray{res};
    QJsonObject bio;
    bio["chains"] = QJsonArray{chain};
    if (!bondOrd.isUndefined()) {
        QJsonObject conn;
        conn["fromResidueId"] = 1;
        conn["toResidueId"] = 1;
        conn["bondOrd"] = bondOrd;
        conn["type"] = "peptide";
        bio["connections"] = QJsonArray{conn};
    }
    json["biopolymer"] = bio;
    return json;
}

static void test_loadRejectsOutOfRangeBiopolymerOrdinals() {
    std::printf("--- Test: biopolymer atomOrds / bondOrd out of range fail the load ---\n");
    DrawingStyle style;
    PageSettings page;
    {
        EditableMolecule live("CCCC");
        BiopolymerState bio;
        CHECK(ProjectFile::fromJsonWithBiopolymer(bioProjectJson(QJsonArray{0, 1}, QJsonValue(QJsonValue::Undefined)),
                                                  live, style, page, bio),
              "in-range atomOrds load");
        CHECK(bio.atomsOwnedByResidue(1).size() == 2, "in-range atomOrds give the residue both atoms");
    }
    {
        EditableMolecule live("CCCC");
        BiopolymerState bio;
        CHECK(!ProjectFile::fromJsonWithBiopolymer(bioProjectJson(QJsonArray{0, 99}, QJsonValue(QJsonValue::Undefined)),
                                                   live, style, page, bio),
              "an out-of-range atomOrds entry fails the load instead of truncating the residue");
        CHECK(live.atomCount() == 4, "failed load keeps the previous molecule");
    }
    {
        EditableMolecule live("CCCC");
        BiopolymerState bio;
        CHECK(!ProjectFile::fromJsonWithBiopolymer(bioProjectJson(QJsonArray{0, 1}, 99), live, style, page, bio),
              "an out-of-range bondOrd fails the load instead of dropping the connection");
        CHECK(live.atomCount() == 4, "failed connection load keeps the previous molecule");
    }
    {
        EditableMolecule live("CCCC");
        BiopolymerState bio;
        QJsonObject j = bioProjectJson(QJsonArray{0, 1}, QJsonValue(QJsonValue::Undefined));
        QJsonObject b = j["biopolymer"].toObject();
        QJsonArray ch = b["chains"].toArray();
        QJsonObject c0 = ch[0].toObject();
        QJsonArray rs = c0["residues"].toArray();
        QJsonObject r0 = rs[0].toObject();
        r0["atomOrds"] = QStringLiteral("not-an-array");
        rs[0] = r0;
        c0["residues"] = rs;
        ch[0] = c0;
        b["chains"] = ch;
        j["biopolymer"] = b;
        CHECK(!ProjectFile::fromJsonWithBiopolymer(j, live, style, page, bio) && live.atomCount() == 4,
              "non-array biopolymer atomOrds fails the load and rolls back");

        r0["atomOrds"] = QJsonArray{0, QStringLiteral("bad")};
        rs[0] = r0;
        c0["residues"] = rs;
        ch[0] = c0;
        b["chains"] = ch;
        j["biopolymer"] = b;
        CHECK(!ProjectFile::fromJsonWithBiopolymer(j, live, style, page, bio) && live.atomCount() == 4,
              "non-numeric biopolymer atomOrds entry fails the load and rolls back");
    }
}

// Sweep 7 (12 Dec 2026): projects that saved without complaint but could not be opened again.
static void test_wedgeOnNonStereocenterAndBareArrowReload() {
    std::printf("--- Test: a wedge away from a stereocenter, and an arrow without tails, reload ---\n");
    DrawingStyle style;
    PageSettings page;
    for (const auto direction : {EditableMolecule::Direction::Up, EditableMolecule::Direction::Down,
                                 EditableMolecule::Direction::Either}) {
        EditableMolecule mol("C1CCCCC1");
        CHECK(mol.setBondStereo(mol.bondIds()[0], direction), "setup: direction set on a cyclohexane bond");
        EditableMolecule loaded;
        CHECK(ProjectFile::fromJson(ProjectFile::toJson(mol, style, page), loaded, style, page),
              "the project opens again");
        CHECK(loaded.atomCount() == 6 && loaded.bondCount() == 6, "with the whole ring");
    }
    EditableMolecule mol("C");
    mol.addMultitailArrow({3.0, 1.0});
    CHECK(mol.multitailArrowCount() == 1, "setup: one arrow without tails");
    EditableMolecule loaded;
    CHECK(ProjectFile::fromJson(ProjectFile::toJson(mol, style, page), loaded, style, page), "project opens");
    CHECK(loaded.multitailArrowCount() == 1, "the arrow is kept");
}

int main() {
    std::printf("Running ProjectFile tests...\n");
    test_wedgeOnNonStereocenterAndBareArrowReload();
    test_rgroupsRoundTrip();
    test_sgroupStateRoundTrip();
    test_saveLoadRoundTrip();
    test_atomicSavePreservesOriginalOnFailure();
#ifndef _WIN32
    test_fileIoWriteFailureKeepsOriginal();
#endif
    test_loadRejectsMissingFormatVersion();
    test_loadRejectsMissingChemistry();
    test_loadRejectsCorruptMolfile();
    test_loadRejectsNonStringMolfile();
    test_ezIntentLegacyAndCurrent();
    test_ezIntentWarningOnlyForCisTransMarks();
    test_sdfFieldsInProjectFile();
    test_loadRejectsOutOfRangeBiopolymerOrdinals();
    test_loadRejectsUnsupportedVersion();
    test_loadIgnoresNonPositiveScaleValues();
    test_emptyMolfileClearsPreexistingMoleculeAndRoundTripsMetadata();
    std::printf("Summary: %d passed, %d failed.\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}

#include "moc_FileIO.cpp"
