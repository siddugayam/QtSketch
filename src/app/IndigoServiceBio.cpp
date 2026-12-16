#include "IndigoServiceInternal.h"
#include "BioInputGuards.h"
#include <QDebug>
#include <QDir>
#include <QFile>
#include <QSet>
#include <QtConcurrent>
#include <mutex>

// Read the monomer_library.ket once at first use; cache the bytes.
// Must be called with an active Indigo session — returns a library handle or -1.
static const QByteArray& monomerLibraryContent() {
    static QByteArray content;
    static std::once_flag flag;
    std::call_once(flag, []() {
        const QString rel = QStringLiteral("/indigo/data/molecules/basic/monomer_library.ket");
        const QString assetRel = QStringLiteral("/assets/monomer_library.ket");
        const QString appDir = QCoreApplication::applicationDirPath();
        const QString cwd    = QDir::currentPath();
        QStringList candidates = {
            QDir::cleanPath(appDir + QStringLiteral("/../Resources") + rel),
            QDir::cleanPath(appDir + QStringLiteral("/../Resources/monomer_library.ket")),
            QDir::cleanPath(appDir + QStringLiteral("/../share/qtsketch/monomer_library.ket")),
            QDir::cleanPath(appDir + QStringLiteral("/../share/qtsketch") + rel),
        };
        QDir walk(appDir);
        for (int i = 0; i < 6; ++i) {
            const QString base = walk.absolutePath();
            candidates << QDir::cleanPath(base + assetRel)
                       << QDir::cleanPath(base + rel);
            if (!walk.cdUp()) break;
        }
        candidates << QDir::cleanPath(cwd + assetRel)
                   << QDir::cleanPath(cwd + rel)
                   << QDir::cleanPath(cwd + QStringLiteral("/..") + assetRel)
                   << QDir::cleanPath(cwd + QStringLiteral("/..") + rel);
        for (const QString& path : candidates) {
            QFile f(path);
            if (f.open(QIODevice::ReadOnly)) {
                content = f.readAll();
                return;
            }
        }
        qWarning() << "Indigo: monomer library not found. Tried:" << candidates;
    });
    return content;
}

// The vendored indigo.dll silently crashes the whole process (not a catchable C++ exception --
// confirmed empirically: an unrecognized character like a digit produces a clean "Invalid
// symbols" error, but a real IUPAC ambiguity code like 'X' or 'B' crashes with zero exception/
// stderr output) when a sequence/FASTA load contains an IUPAC ambiguity code. Root cause is
// inside the prebuilt binary (built from a fork that doesn't match the vendored v1.45.0
// reference source available for reading), so it can't be fixed there -- reject unsafe input
// before it ever reaches Indigo instead.
static bool validateBioSequenceAlphabet(const QString &text, const QString &seqType, bool isFasta, QString &badChars) {
    static const QSet<QChar> peptideSafe = {
        'A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y'
    };
    static const QSet<QChar> rnaSafe = { 'A','C','G','U' };
    static const QSet<QChar> dnaSafe = { 'A','C','G','T' };

    const QSet<QChar>* safe = &peptideSafe;
    if (seqType == QLatin1String("RNA")) safe = &rnaSafe;
    else if (seqType == QLatin1String("DNA")) safe = &dnaSafe;

    QString body = text;
    if (isFasta) {
        // Strip FASTA header lines (start with '>') before validating -- their free-text
        // content (e.g. ">seq1") is not sequence data and must not be checked against the
        // residue alphabet. Same convention as src/worker/70-biopolymer.js's own FASTA handling.
        QStringList kept;
        for (const QString &line : text.split(QLatin1Char('\n'))) {
            if (line.trimmed().startsWith(QLatin1Char('>'))) continue;
            kept << line;
        }
        body = kept.join(QLatin1Char('\n'));
    }

    QSet<QChar> bad;
    for (QChar rawCh : body) {
        QChar ch = rawCh.toUpper();
        if (!ch.isLetter()) continue; // non-letters (digits, '-', etc.) already produce a clean,
                                       // catchable Indigo error -- confirmed safe, don't touch them
        if (!safe->contains(ch)) bad.insert(ch);
    }
    if (bad.isEmpty()) return true;

    QStringList list;
    for (QChar c : bad) list << QString(c);
    badChars = list.join(QLatin1Char(','));
    return false;
}

static int loadMonomerLibrary() {
    const QByteArray& bytes = monomerLibraryContent();
    if (bytes.isEmpty()) return -1;
    return indigoLoadMonomerLibraryFromString(bytes.constData());
}

// Shared helper: expand monomer handles to atoms, run layout, export molfile.
// Must be called with the correct Indigo session already set.
static QString indigoBioExpand(int mol, QString* outError = nullptr) {
    if (mol < 0) return QString();
    QString result;
    // indigoExpandedMonomersToAtoms refuses a molecule that comes straight from the sequence, FASTA,
    // HELM or IDT loader ("<KetDocument> can not have properties") and accepts the same molecule
    // read back from its JSON. It returns a new molecule and leaves its argument as it was.
    const char* json = indigoJson(mol);
    const int reread = json ? indigoLoadMoleculeFromString(json) : -1;
    int atoms = reread >= 0 ? indigoExpandedMonomersToAtoms(reread) : -1;
    // Laying the result out directly gives wrong wedges on the sugar rings of DNA and RNA from
    // four bases up. The same structure read back from SMILES keeps every stereocenter.
    if (const char* smiles = atoms >= 0 ? indigoSmiles(atoms) : nullptr) {
        const int plain = indigoLoadMoleculeFromString(smiles);
        if (plain >= 0) { indigoFree(atoms); atoms = plain; }
    }
    if (atoms >= 0) {
        // Without a layout every atom would sit at the origin, so a failure is reported instead.
        const char* mf = indigoLayout(atoms) >= 0 ? indigoMolfile(atoms) : nullptr;
        if (mf) result = QString::fromUtf8(mf);
    }
    if (result.isEmpty() && outError && outError->isEmpty()) *outError = QString::fromUtf8(indigoGetLastError());
    if (atoms >= 0) indigoFree(atoms);
    if (reread >= 0) indigoFree(reread);
    indigoFree(mol);
    return result;
}

// ── Biopolymer loading ────────────────────────────────────────────────────────
// Each function: parse notation → expand monomers to atoms → 2D layout → molfile
void IndigoService::loadBioSequence(const QString &text, const QString &seqType) {
    // The caller has already marked the app busy, so always answer.
    if (text.isEmpty()) { emit biopolymerLoadError("SEQUENCE loader: the input is empty."); return; }
    QString badChars;
    if (!validateBioSequenceAlphabet(text, seqType, /*isFasta=*/false, badChars)) {
        emit biopolymerLoadError(QString("SEQUENCE loader: Invalid symbols in the sequence: %1").arg(badChars));
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, text, seqType]() {
        QString result; QString err;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib < 0) { err = "Monomer library could not be loaded."; }
            else {
                int mol = indigoLoadSequenceFromString(
                    text.toUtf8().constData(), seqType.toUtf8().constData(), lib);
                if (mol >= 0) result = indigoBioExpand(mol, &err);
                else err = QString::fromUtf8(indigoGetLastError());
                indigoFree(lib);
            }
        } catch (const std::exception &e) { err = QString::fromUtf8(e.what()); } catch (...) { err = QStringLiteral("Unknown exception during biopolymer load."); }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, err](IndigoService *s) {
            if (!result.isEmpty()) emit s->biopolymerLoaded(result);
            else emit s->biopolymerLoadError(err.isEmpty() ? "Failed to parse sequence." : err);
        });
    });
}

void IndigoService::loadBioFasta(const QString &text, const QString &seqType) {
    // The caller has already marked the app busy, so always answer.
    if (text.isEmpty()) { emit biopolymerLoadError("FASTA loader: the input is empty."); return; }
    QString badChars;
    if (!validateBioSequenceAlphabet(text, seqType, /*isFasta=*/true, badChars)) {
        emit biopolymerLoadError(QString("FASTA loader: Invalid symbols in the sequence: %1").arg(badChars));
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, text, seqType]() {
        QString result; QString err;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib < 0) { err = "Monomer library could not be loaded."; }
            else {
                int mol = indigoLoadFastaFromString(
                    text.toUtf8().constData(), seqType.toUtf8().constData(), lib);
                if (mol >= 0) result = indigoBioExpand(mol, &err);
                else err = QString::fromUtf8(indigoGetLastError());
                indigoFree(lib);
            }
        } catch (const std::exception &e) { err = QString::fromUtf8(e.what()); } catch (...) { err = QStringLiteral("Unknown exception during biopolymer load."); }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, err](IndigoService *s) {
            if (!result.isEmpty()) emit s->biopolymerLoaded(result);
            else emit s->biopolymerLoadError(err.isEmpty() ? "Failed to parse FASTA." : err);
        });
    });
}

void IndigoService::loadBioHelm(const QString &text) {
    // The caller has already marked the app busy, so always answer.
    if (text.isEmpty()) { emit biopolymerLoadError("HELM loader: the input is empty."); return; }
    if (!BioInputGuards::helmIsSafe(text)) {
        emit biopolymerLoadError("HELM loader: mixtures and alternatives such as (A,G) or (A+C) are not supported, and quoted text must be closed.");
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, text]() {
        QString result; QString err;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib < 0) { err = "Monomer library could not be loaded."; }
            else {
                int mol = indigoLoadHelmFromString(text.toUtf8().constData(), lib);
                if (mol >= 0) result = indigoBioExpand(mol, &err);
                else err = QString::fromUtf8(indigoGetLastError());
                indigoFree(lib);
            }
        } catch (const std::exception &e) { err = QString::fromUtf8(e.what()); } catch (...) { err = QStringLiteral("Unknown exception during biopolymer load."); }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, err](IndigoService *s) {
            if (!result.isEmpty()) emit s->biopolymerLoaded(result);
            else emit s->biopolymerLoadError(err.isEmpty() ? "Failed to parse HELM." : err);
        });
    });
}

void IndigoService::loadBioIdt(const QString &text) {
    // The caller has already marked the app busy, so always answer.
    if (text.isEmpty()) { emit biopolymerLoadError("IDT loader: the input is empty."); return; }
    QString badChars;
    if (!BioInputGuards::idtIsSafe(text, badChars)) {
        if (badChars == QLatin1String("/")) {
            emit biopolymerLoadError("IDT loader: a '/' modification marker is not closed.");
            return;
        }
        emit biopolymerLoadError(QString("IDT loader: Invalid symbols in the sequence: %1 (ambiguity codes are not supported)").arg(badChars));
        return;
    }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, text]() {
        QString result; QString err;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib < 0) { err = "Monomer library could not be loaded."; }
            else {
                int mol = indigoLoadIdtFromString(text.toUtf8().constData(), lib);
                if (mol >= 0) result = indigoBioExpand(mol, &err);
                else err = QString::fromUtf8(indigoGetLastError());
                indigoFree(lib);
            }
        } catch (const std::exception &e) { err = QString::fromUtf8(e.what()); } catch (...) { err = QStringLiteral("Unknown exception during biopolymer load."); }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, err](IndigoService *s) {
            if (!result.isEmpty()) emit s->biopolymerLoaded(result);
            else emit s->biopolymerLoadError(err.isEmpty() ? "Failed to parse IDT." : err);
        });
    });
}

void IndigoService::loadBioAxoLabs(const QString &text) {
    // The caller has already marked the app busy, so always answer.
    if (text.isEmpty()) { emit biopolymerLoadError("AxoLabs loader: the input is empty."); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, text]() {
        QString result; QString err;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib < 0) { err = "Monomer library could not be loaded."; }
            else {
                int mol = indigoLoadAxoLabsFromString(text.toUtf8().constData(), lib);
                if (mol >= 0) result = indigoBioExpand(mol, &err);
                else err = QString::fromUtf8(indigoGetLastError());
                indigoFree(lib);
            }
        } catch (const std::exception &e) { err = QString::fromUtf8(e.what()); } catch (...) { err = QStringLiteral("Unknown exception during biopolymer load."); }
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result, err](IndigoService *s) {
            if (!result.isEmpty()) emit s->biopolymerLoaded(result);
            else emit s->biopolymerLoadError(err.isEmpty() ? "Failed to parse AxoLabs." : err);
        });
    });
}

// ── Biopolymer export ─────────────────────────────────────────────────────────
// Each function: load molfile → call Indigo serialiser → emit ready signal

static int loadBioMoleculeHandle(const QString &molfile) {
    if (molfile.trimmed().isEmpty() || isReactionFormat(molfile)) return -1;
    int mol = loadMoleculeTolerant(molfile.toUtf8().constData());
    if (mol < 0) {
        const QString cleaned = sanitizeMolfileForAnalysis(molfile);
        if (cleaned != molfile) {
            mol = loadMoleculeTolerant(cleaned.toUtf8().constData());
        }
    }
    return mol;
}

void IndigoService::exportBioSequence(const QString &molfile) {
    if (molfile.trimmed().isEmpty() || isReactionFormat(molfile)) { emit bioSequenceReady(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib >= 0) {
                int mol = loadBioMoleculeHandle(molfile);
                if (mol >= 0) {
                    const char* s = indigoSequence(mol, lib);
                    if (s) result = QString::fromUtf8(s);
                    indigoFree(mol);
                }
                indigoFree(lib);
            }
        } catch (...) {}
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->bioSequenceReady(result); });
    });
}

void IndigoService::exportBioFasta(const QString &molfile) {
    if (molfile.trimmed().isEmpty() || isReactionFormat(molfile)) { emit bioFastaReady(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib >= 0) {
                int mol = loadBioMoleculeHandle(molfile);
                if (mol >= 0) {
                    const char* s = indigoFasta(mol, lib);
                    if (s) result = QString::fromUtf8(s);
                    indigoFree(mol);
                }
                indigoFree(lib);
            }
        } catch (...) {}
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->bioFastaReady(result); });
    });
}

void IndigoService::exportBioHelm(const QString &molfile) {
    if (molfile.trimmed().isEmpty() || isReactionFormat(molfile)) { emit bioHelmReady(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib >= 0) {
                int mol = loadBioMoleculeHandle(molfile);
                if (mol >= 0) {
                    const char* s = indigoHelm(mol, lib);
                    if (s) result = QString::fromUtf8(s);
                    indigoFree(mol);
                }
                indigoFree(lib);
            }
        } catch (...) {}
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->bioHelmReady(result); });
    });
}

void IndigoService::exportBioIdt(const QString &molfile) {
    if (molfile.trimmed().isEmpty() || isReactionFormat(molfile)) { emit bioIdtReady(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib >= 0) {
                int mol = loadBioMoleculeHandle(molfile);
                if (mol >= 0) {
                    const char* s = indigoIdt(mol, lib);
                    if (s) result = QString::fromUtf8(s);
                    indigoFree(mol);
                }
                indigoFree(lib);
            }
        } catch (...) {}
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->bioIdtReady(result); });
    });
}

void IndigoService::exportBioAxoLabs(const QString &molfile) {
    if (molfile.trimmed().isEmpty() || isReactionFormat(molfile)) { emit bioAxoLabsReady(""); return; }
    QPointer<IndigoService> self = this;
    (void)QtConcurrent::run([self, molfile]() {
        QString result;
        unsigned long long sid = indigoAllocSessionId();
        indigoSetSessionId(sid);
        try {
            int lib = loadMonomerLibrary();
            if (lib >= 0) {
                int mol = loadBioMoleculeHandle(molfile);
                if (mol >= 0) {
                    const char* s = indigoAxoLabs(mol, lib);
                    if (s) result = QString::fromUtf8(s);
                    indigoFree(mol);
                }
                indigoFree(lib);
            }
        } catch (...) {}
        indigoFreeAllObjects();
        indigoReleaseSessionId(sid);
        emitOnGuiThread(self, [result](IndigoService *s) { emit s->bioAxoLabsReady(result); });
    });
}

