// Sequence, FASTA, HELM and IDT import through IndigoService, down to the atoms that arrive.
#include <algorithm>
#include <cstdio>
#include <functional>
#include <QEventLoop>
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

    std::printf("\nSummary: %d passed, %d failed.\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
