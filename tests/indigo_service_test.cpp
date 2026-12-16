// Sequence, FASTA, HELM and IDT import, and batch files, through IndigoService.
#include <algorithm>
#include <cstdio>
#include <functional>
#include <cmath>
#include <QElapsedTimer>
#include <QEventLoop>
#include <QFile>
#include <QHash>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QPointF>
#include <QTemporaryDir>
#include <QUrl>
#include <QGuiApplication>
#include <QTimer>
#include "app/IndigoService.h"
#include "indigo.h"

static int g_pass = 0, g_fail = 0;
#define CHECK(cond, name) do { \
    if (cond) { ++g_pass; std::printf("[PASS] %s\n", name); } \
    else { ++g_fail; std::printf("[FAIL] %s (line %d)\n", name, __LINE__); } \
} while (0)

// One service for the whole run, as in the app: its destructor closes the session of this thread.
static IndigoService* g_service = nullptr;

// Gross formula of the imported structure, or the error text.
static QString import(const std::function<void(IndigoService&)>& start, bool* spread = nullptr,
                      QString* smiles = nullptr) {
    IndigoService& service = *g_service;
    QString molfile, error = QStringLiteral("no answer");
    QEventLoop loop;
    QObject::connect(&service, &IndigoService::biopolymerLoaded, &loop, [&](const QString& m) { molfile = m; loop.quit(); });
    QObject::connect(&service, &IndigoService::biopolymerLoadError, &loop, [&](const QString& e) { error = e; loop.quit(); });
    QTimer::singleShot(60000, &loop, &QEventLoop::quit);
    QTimer::singleShot(0, &loop, [&]() { start(service); });
    loop.exec();
    if (molfile.isEmpty()) return error;
    const int mol = indigoLoadMoleculeFromString(molfile.toUtf8().constData());
    if (mol < 0) return QString::fromUtf8(indigoGetLastError());
    if (spread) {
        double lo = 1e9, hi = -1e9;
        const int atoms = indigoIterateAtoms(mol);
        int atom;
        while ((atom = indigoNext(atoms)) > 0) {
            if (const float* xyz = indigoXYZ(atom)) { lo = std::min<double>(lo, xyz[0]); hi = std::max<double>(hi, xyz[0]); }
            indigoFree(atom);
        }
        indigoFree(atoms);
        *spread = hi - lo > 5.0;
    }
    if (smiles) *smiles = QString::fromUtf8(indigoCanonicalSmiles(mol));
    const int formula = indigoGrossFormula(mol);
    const QString text = QString::fromUtf8(indigoToString(formula));
    indigoFree(formula);
    indigoFree(mol);
    return text;
}

// Records and note from a batch file, as the main window receives them.
static QJsonArray batch(const std::function<void(IndigoService&)>& start, QString* note) {
    IndigoService& service = *g_service;
    QJsonArray records;
    *note = QStringLiteral("no answer");
    QEventLoop loop;
    QObject::connect(&service, &IndigoService::batchParsed, &loop, [&](int count, const QString& e) {
        *note = e;
        for (const SdfBatch::BatchRecord& r : service.takeParsedBatch()) {
            QJsonObject fields;
            for (const auto& f : r.props) fields[f.first] = f.second;
            records.append(QJsonObject{{"molfile", r.molfileText}, {"label", r.label}, {"fields", fields}});
        }
        CHECK(count == records.size(), "the count is the number of records handed over");
        loop.quit();
    });
    QTimer::singleShot(60000, &loop, &QEventLoop::quit);
    QTimer::singleShot(0, &loop, [&]() { start(service); });
    loop.exec();
    return records;
}

static QString writeFile(const QTemporaryDir& dir, const char* name, const QByteArray& bytes) {
    const QString path = dir.filePath(QString::fromLatin1(name));
    QFile f(path);
    if (f.open(QIODevice::WriteOnly)) f.write(bytes);
    return path;
}

// Mean bond length, and the angle of the first bond in degrees, of a molfile record.
static QPair<double, double> bondLengthAndAngle(const QString& molfile) {
    const int mol = indigoLoadMoleculeFromString(molfile.toUtf8().constData());
    if (mol < 0) return {-1, 0};
    double sum = 0, angle = 0;
    int count = 0;
    const int bonds = indigoIterateBonds(mol);
    int bond;
    while ((bond = indigoNext(bonds)) > 0) {
        const int a = indigoSource(bond), b = indigoDestination(bond);
        const QPointF pa(indigoXYZ(a)[0], indigoXYZ(a)[1]), pb(indigoXYZ(b)[0], indigoXYZ(b)[1]);
        if (count == 0) angle = std::atan2(pb.y() - pa.y(), pb.x() - pa.x()) * 180.0 / M_PI;
        sum += std::hypot(pb.x() - pa.x(), pb.y() - pa.y());
        ++count;
        indigoFree(a); indigoFree(b); indigoFree(bond);
    }
    indigoFree(bonds);
    indigoFree(mol);
    return {count ? sum / count : 0, angle};
}

// Position of the first atom in a molfile record.
static QPointF firstAtom(const QString& molfile) {
    const int mol = indigoLoadMoleculeFromString(molfile.toUtf8().constData());
    if (mol < 0) return QPointF(1e9, 1e9);
    const int atom = indigoGetAtom(mol, 0);
    const float* xyz = indigoXYZ(atom);
    const QPointF p(xyz[0], xyz[1]);
    indigoFree(atom);
    indigoFree(mol);
    return p;
}

static void testBatchFiles() {
    QTemporaryDir dir;
    QString note;

    // A SMILES file with two lines Indigo cannot read.
    const QString smi = writeFile(dir, "b.smi", "CCO ethanol\nC1CC bad\nc1ccccc1 benzene\nXx(=O nonsense\nCCN\n");
    QJsonArray records = batch([&](IndigoService& s) { s.parseIndigoBatchFile(QUrl::fromLocalFile(smi), "smiles"); }, &note);
    std::printf("  smiles note: %s\n", note.toUtf8().constData());
    CHECK(records.size() == 3, "the three readable SMILES lines are loaded");
    CHECK(note.contains("2 of 5 records could not be read"), "the two unreadable lines are counted in a note");
    const QPointF e0 = firstAtom(records.at(0).toObject().value("molfile").toString());
    const QPointF e1 = firstAtom(records.at(2).toObject().value("molfile").toString());
    CHECK(e0 != QPointF(0, 0) || e1 != QPointF(0, 0), "SMILES records are still laid out");
    const QString good = writeFile(dir, "g.smi", "CCO\nCCN\n");
    records = batch([&](IndigoService& s) { s.parseIndigoBatchFile(QUrl::fromLocalFile(good), "smiles"); }, &note);
    CHECK(records.size() == 2 && note.isEmpty(), "a clean SMILES file loads with no note");

    // Windows Notepad puts a byte-order mark in front of the first line.
    const QString bom = writeFile(dir, "bom.smi", "\xEF\xBB\xBF" "CCO\nCCN\n");
    records = batch([&](IndigoService& s) { s.parseIndigoBatchFile(QUrl::fromLocalFile(bom), "smiles"); }, &note);
    CHECK(records.size() == 2 && note.isEmpty(), "a SMILES file with a byte-order mark keeps its first line");

    // More records than the picker lists are still loaded, as from an SDF file.
    QByteArray many;
    for (int i = 0; i < 620; ++i) many += "CCO\n";
    const QString big = writeFile(dir, "big.smi", many);
    records = batch([&](IndigoService& s) { s.parseIndigoBatchFile(QUrl::fromLocalFile(big), "smiles"); }, &note);
    CHECK(records.size() == 620 && note.isEmpty(), "620 SMILES lines give 620 records");
    QByteArray tooMany;
    for (int i = 0; i < IndigoService::kBatchRecordLimit + 1; ++i) tooMany += "C\n";
    const QString huge = writeFile(dir, "huge.smi", tooMany);
    QElapsedTimer timer;
    timer.start();
    records = batch([&](IndigoService& s) { s.parseIndigoBatchFile(QUrl::fromLocalFile(huge), "smiles"); }, &note);
    std::printf("  %d records in %lld ms\n", int(records.size()), timer.elapsed());
    CHECK(records.size() == IndigoService::kBatchRecordLimit && note.contains("Only the first"),
          "a file beyond the limit is cut with a note");

    // SDF text is read on a worker thread; data fields come along and broken records are counted.
    const QByteArray atomBlock = "\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
                                 "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";
    const QByteArray sdf = atomBlock + ">  <ID>\n42\n\n$$$$\nbroken\n\n\nnot a molecule\nM  END\n$$$$\n" + atomBlock + "$$$$\n";
    bool answeredInCall = false;
    records = batch([&](IndigoService& s) {
        const auto c = QObject::connect(&s, &IndigoService::batchParsed, [&]() { answeredInCall = true; });
        s.parseSdfBatch(QString::fromUtf8(sdf));
        QObject::disconnect(c);
    }, &note);
    CHECK(!answeredInCall, "the call returns before the file is read");
    CHECK(records.size() == 2 && records.at(0).toObject()["fields"].toObject()["ID"].toString() == QLatin1String("42"),
          "SDF records arrive with their data fields");
    CHECK(note.contains("1 of 3 records could not be read"), "the broken SDF record is counted in a note");
    records = batch([&](IndigoService& s) { s.parseSdfBatch("   "); }, &note);
    CHECK(records.isEmpty() && !note.isEmpty(), "an empty SDF text is answered with a message");

    // A CML record that was drawn keeps its shape and turn, at the standard bond length.
    // The test drawing is a layout turned by 90 degrees and doubled in size.
    int mol = indigoLoadMoleculeFromString("C[C@H](N)C(=O)O");
    indigoLayout(mol);
    const QPair<double, double> laidOut = bondLengthAndAngle(QString::fromUtf8(indigoMolfile(mol)));
    int atoms = indigoIterateAtoms(mol), atom;
    while ((atom = indigoNext(atoms)) > 0) {
        const float* p = indigoXYZ(atom);
        indigoSetXYZ(atom, -p[1] * 2 + 7, p[0] * 2 - 3, 0);
        indigoFree(atom);
    }
    indigoFree(atoms);
    const QPair<double, double> drawn = bondLengthAndAngle(QString::fromUtf8(indigoMolfile(mol)));
    const QString cml = writeFile(dir, "c.cml", indigoCml(mol));
    const QString cdx = dir.filePath("c.cdx");
    indigoSaveCdxToFile(mol, cdx.toUtf8().constData());
    indigoFree(mol);
    auto turn = [](double a, double b) { double d = std::fmod(std::abs(a - b), 360.0); return d > 180 ? 360 - d : d; };
    for (const char* format : {"cml", "cdx"}) {
        const QString path = QLatin1String(format) == QLatin1String("cml") ? cml : cdx;
        records = batch([&](IndigoService& s) { s.parseIndigoBatchFile(QUrl::fromLocalFile(path), format); }, &note);
        const QPair<double, double> got = records.isEmpty() ? qMakePair(-1.0, 0.0)
            : bondLengthAndAngle(records.at(0).toObject().value("molfile").toString());
        std::printf("  %s: drawn bond %.2f at %.0f deg, layout would give %.0f deg, loaded bond %.2f at %.0f deg\n",
                    format, drawn.first, drawn.second, laidOut.second, got.first, got.second);
        CHECK(records.size() == 1 && turn(got.second, drawn.second) < 1.0 && turn(got.second, laidOut.second) > 45.0,
              QLatin1String(format) == QLatin1String("cml") ? "a drawn CML record keeps its orientation"
                                                             : "a drawn CDX record keeps its orientation");
        CHECK(std::abs(got.first - 1.0) < 0.02, QLatin1String(format) == QLatin1String("cml")
              ? "a drawn CML record opens at the standard bond length" : "a drawn CDX record opens at the standard bond length");
    }

    // An RDF file of reactions gives reaction records.
    const int rxn = indigoLoadReactionFromString("CC(=O)O.OCC>>CC(=O)OCC.O");
    indigoLayout(rxn);
    const QByteArray rxnfile = indigoRxnfile(rxn);
    indigoFree(rxn);
    const QString rdf = writeFile(dir, "a.rdf", "$RDFILE 1\n$DATM 12/14/26\n$RFMT\n" + rxnfile + "$RFMT\n" + rxnfile);
    records = batch([&](IndigoService& s) { s.parseRdfBatch(QUrl::fromLocalFile(rdf)); }, &note);
    CHECK(records.size() == 2 && records.at(0).toObject().value("molfile").toString().startsWith("$RXN") && note.isEmpty(),
          "an RDF file of reactions gives reaction records");
}

// A reply carries the number of its request, so two requests that overlap cannot be mixed up.
static void testRequestNumbers() {
    IndigoService& service = *g_service;
    QHash<int, QString> names, searches;
    QEventLoop loop;
    auto done = [&]() { if (names.size() == 3 && searches.size() == 3) loop.quit(); };
    QObject::connect(&service, &IndigoService::iupacNameReady, &loop,
                     [&](const QString& name, const QString& error, int id) { names[id] = name + error; done(); });
    QObject::connect(&service, &IndigoService::substructureSearchFinished, &loop,
                     [&](const QString& result, int id) {
                         const QJsonObject o = QJsonDocument::fromJson(result.toUtf8()).object();
                         searches[id] = o.contains("error") ? QStringLiteral("error") : QString::number(o["matchCount"].toInt());
                         done();
                     });
    QTimer::singleShot(60000, &loop, &QEventLoop::quit);
    QTimer::singleShot(0, &loop, [&]() {
        service.generateIupacName("CCO", 11);
        service.generateIupacName("CC", 12);
        service.generateIupacName("", 13);
        service.substructureSearch("CCO", "[#6]", 21);
        service.substructureSearch("CCCCC", "[#6]", 22);
        service.substructureSearch("CCO", "", 23);
    });
    loop.exec();
    CHECK(names.value(11) == QLatin1String("ethanol") && names.value(12) == QLatin1String("ethane"),
          "each name comes back with the number of its request");
    CHECK(!names.value(13).isEmpty(), "a refused name request is answered with its number too");
    CHECK(searches.value(21) == QLatin1String("2") && searches.value(22) == QLatin1String("5"),
          "each search result comes back with the number of its request");
    CHECK(searches.value(23) == QLatin1String("error"), "a refused search is answered with its number too");
}

int main(int argc, char** argv) {
    qputenv("QT_QPA_PLATFORM", "offscreen");
    QGuiApplication app(argc, argv);
    IndigoService service;
    g_service = &service;
    indigoSetSessionId(indigoAllocSessionId());

    // Ala-Cys-Asp-Glu: residues C3H7NO2 + C3H7NO2S + C4H7NO4 + C5H9NO4 minus three waters.
    const QString acde = QStringLiteral("C15 H24 N4 O9 S");
    bool spread = false;
    QString got = import([](IndigoService& s) { s.loadBioSequence("ACDE", "PEPTIDE"); }, &spread);
    std::printf("  sequence: %s\n", got.toUtf8().constData());
    CHECK(got == acde, "peptide sequence is imported as atoms");
    CHECK(spread, "imported atoms are laid out");
    got = import([](IndigoService& s) { s.loadBioFasta(">sp|X|Y test\nACDE\n", "PEPTIDE"); });
    std::printf("  FASTA: %s\n", got.toUtf8().constData());
    CHECK(got == acde, "FASTA with a header line is imported as atoms");
    got = import([](IndigoService& s) { s.loadBioHelm("PEPTIDE1{A.C.D.E}$$$$V2.0"); });
    std::printf("  HELM: %s\n", got.toUtf8().constData());
    CHECK(got == acde, "HELM is imported as atoms");
    // The strict load inside import() already fails when a wedge contradicts its stereocenter.
    QString dnaSmiles, monomerSmiles;
    const QString dna = import([](IndigoService& s) { s.loadBioSequence("ACGT", "DNA"); }, nullptr, &dnaSmiles);
    got = import([](IndigoService& s) { s.loadBioIdt("ACGT"); });
    std::printf("  DNA: %s, IDT: %s\n", dna.toUtf8().constData(), got.toUtf8().constData());
    CHECK(dna.startsWith("C39 "), "DNA sequence is imported as atoms");
    CHECK(got == dna, "IDT gives the same DNA");
    // Each 2-deoxyribose of natural DNA is 2R,3S,5R.
    import([](IndigoService& s) { s.loadBioSequence("A", "DNA"); }, nullptr, &monomerSmiles);
    auto sugarCenters = [](const QString& smiles) {
        int r = 0, sCount = 0;
        const int mol = indigoLoadMoleculeFromString(smiles.toUtf8().constData());
        indigoAddCIPStereoDescriptors(mol);
        const int atoms = indigoIterateAtoms(mol);
        int atom;
        while ((atom = indigoNext(atoms)) > 0) {
            const int cip = indigoStereocenterCIPDescriptor(atom);   // 4 = S, 5 = R
            if (cip == 5) ++r;
            if (cip == 4) ++sCount;
            indigoFree(atom);
        }
        indigoFree(atoms);
        indigoFree(mol);
        std::printf("  %d R, %d S\n", r, sCount);
        return QPair<int, int>(r, sCount);
    };
    CHECK(sugarCenters(monomerSmiles) == qMakePair(2, 1), "deoxyadenosine has the natural sugar");
    CHECK(sugarCenters(dnaSmiles) == qMakePair(8, 4), "all four sugars of ACGT are natural");
    got = import([](IndigoService& s) { s.loadBioSequence("", "DNA"); });
    CHECK(got.contains("empty"), "an empty sequence is refused with a message");

    testBatchFiles();
    testRequestNumbers();

    std::printf("\nSummary: %d passed, %d failed.\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
