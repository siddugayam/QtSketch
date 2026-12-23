// src/app/molecule/ProjectFile.cpp
#include "ProjectFile.h"
#include "EditableMolecule.h"
#include "BiopolymerState.h"
#include "indigo.h"
#include <cmath>
#include <QFile>
#include <QSaveFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonArray>
#include <QDebug>
#include <QRegularExpression>

namespace {
    // Keys for JSON serialization
    const QString kFormatVersion = QStringLiteral("formatVersion");
    const QString kChemistry = QStringLiteral("chemistry");
    const QString kMolfile = QStringLiteral("molfile");
    const QString kDrawingStyle = QStringLiteral("drawingStyle");
    const QString kPageSettings = QStringLiteral("pageSettings");
    const QString kModelToMmScale = QStringLiteral("modelToMmScale");
    const QString kEzIntent = QStringLiteral("ezIntent");
    const QString kEzIntentByOrd = QStringLiteral("ezIntentByOrd");
    const QString kSgroups = QStringLiteral("sgroups");
    const QString kAnnotations = QStringLiteral("annotations");
    const QString kImages = QStringLiteral("images");
    const QString kRxnArrows = QStringLiteral("rxnArrows");
    const QString kRxnPluses = QStringLiteral("rxnPluses");
    const QString kMultitailArrows = QStringLiteral("multitailArrows");
    const QString kRGroups = QStringLiteral("rGroups");
    const QString kBrackets = QStringLiteral("brackets");
    const QString kName = QStringLiteral("name");
    const QString kStereoFlags = QStringLiteral("stereoFlags");
    const QString kAtomAAM = QStringLiteral("atomAAM");
    const QString kAtomQueryLists = QStringLiteral("atomQueryLists");
    const QString kBondReactingCenters = QStringLiteral("bondReactingCenters");
    const QString kSdfFields = QStringLiteral("sdfFields");
    
    // DrawingStyle keys
    const QString kBondLength = QStringLiteral("bondLength");
    const QString kLineWidth = QStringLiteral("lineWidth");
    const QString kFontFamily = QStringLiteral("fontFamily");
    const QString kFontSize = QStringLiteral("fontSize");
    const QString kMonochrome = QStringLiteral("monochrome");
    
    // PageSettings keys
    const QString kWidthMm = QStringLiteral("widthMm");
    const QString kHeightMm = QStringLiteral("heightMm");
    const QString kMarginLeftMm = QStringLiteral("marginLeftMm");
    const QString kMarginRightMm = QStringLiteral("marginRightMm");
    const QString kMarginTopMm = QStringLiteral("marginTopMm");
    const QString kMarginBottomMm = QStringLiteral("marginBottomMm");
    
    // Annotation keys
    const QString kType = QStringLiteral("type");
    const QString kId = QStringLiteral("id");
    const QString kX = QStringLiteral("x");
    const QString kY = QStringLiteral("y");
    const QString kContent = QStringLiteral("content");
    const QString kBold = QStringLiteral("bold");
    const QString kItalic = QStringLiteral("italic");
    const QString kW = QStringLiteral("w");
    const QString kH = QStringLiteral("h");
    const QString kData = QStringLiteral("data");
    const QString kPoints = QStringLiteral("points");
    const QString kMode = QStringLiteral("mode");
    const QString kAbove = QStringLiteral("above");
    const QString kBelow = QStringLiteral("below");
    const QString kNumber = QStringLiteral("number");
    const QString kRange = QStringLiteral("range");
    const QString kResth = QStringLiteral("resth");
    const QString kIfthen = QStringLiteral("ifthen");
    const QString kFragments = QStringLiteral("fragments");
    const QString kAtoms = QStringLiteral("atoms");
    const QString kExpanded = QStringLiteral("expanded");
    const QString kLabel = QStringLiteral("label");
    const QString kMinX = QStringLiteral("minX");
    const QString kMinY = QStringLiteral("minY");
    const QString kMaxX = QStringLiteral("maxX");
    const QString kMaxY = QStringLiteral("maxY");
    
    // Biopolymer keys (format version 2)
    const QString kBiopolymer = QStringLiteral("biopolymer");
    const QString kChains = QStringLiteral("chains");
    const QString kResidues = QStringLiteral("residues");
    const QString kConnections = QStringLiteral("connections");
    const QString kNextIds = QStringLiteral("nextIds");
    const QString kPolymerType = QStringLiteral("polymerType");
    const QString kSequencePosition = QStringLiteral("sequencePosition");
    const QString kSymbol = QStringLiteral("symbol");
    const QString kAlias = QStringLiteral("alias");
    const QString kMonomerClass = QStringLiteral("monomerClass");
    const QString kAmbiguous = QStringLiteral("ambiguous");
    const QString kAtomIds = QStringLiteral("atomIds");
    const QString kFromResidueId = QStringLiteral("fromResidueId");
    const QString kToResidueId = QStringLiteral("toResidueId");
    const QString kBondId = QStringLiteral("bondId");
    const QString kNextResidueId = QStringLiteral("residue");
    const QString kNextChainId = QStringLiteral("chain");
    const QString kNextConnectionId = QStringLiteral("connection");
    
    // Terminal group keys
    const QString kNTerminus = QStringLiteral("nTerminus");
    const QString kCTerminus = QStringLiteral("cTerminus");
    const QString kPhosphate5Prime = QStringLiteral("phosphate5Prime");
    const QString kPhosphate3Prime = QStringLiteral("phosphate3Prime");
    const QString kPosition = QStringLiteral("position");
    const QString kOwnerAtomId = QStringLiteral("ownerAtomId");
    
    // Import provenance keys
    const QString kImportProvenance = QStringLiteral("importProvenance");
    const QString kSourceFormat = QStringLiteral("sourceFormat");
    const QString kSourceText = QStringLiteral("sourceText");
    const QString kUnsupportedFeatures = QStringLiteral("unsupportedFeatures");
    const QString kFullyMapped = QStringLiteral("fullyMapped");
    const QString kTerminals = QStringLiteral("terminals");
    const QString kModifications = QStringLiteral("modifications");
    const QString kNextTerminalId = QStringLiteral("terminal");
    const QString kNextModificationId = QStringLiteral("modification");

    QJsonObject serializeTerminalGroupObj(const TerminalGroup& tg, const QHash<AtomId, int>& atomToOrd) {
        QJsonObject o;
        o[kName] = tg.name;
        o[kOwnerAtomId] = tg.ownerAtomId;
        if (atomToOrd.contains(tg.ownerAtomId)) o[QStringLiteral("ownerAtomOrd")] = atomToOrd.value(tg.ownerAtomId);
        return o;
    }

    TerminalGroup deserializeTerminalGroupObj(const QJsonObject& o, TerminalGroup::Position pos,
                                              const QList<AtomId>& loadedAtoms) {
        TerminalGroup tg;
        tg.position = pos;
        tg.name = o[kName].toString();
        if (o.contains(QStringLiteral("ownerAtomOrd"))) {
            const int ord = o[QStringLiteral("ownerAtomOrd")].toInt(-1);
            if (ord >= 0 && ord < loadedAtoms.size()) tg.ownerAtomId = loadedAtoms[ord];
        } else {
            tg.ownerAtomId = o[kOwnerAtomId].toInt(-1);
        }
        return tg;
    }

    QString atomRoleToJson(AtomRole role) {
        switch (role) {
            case AtomRole::Backbone: return QStringLiteral("backbone");
            case AtomRole::SideChain: return QStringLiteral("sidechain");
            case AtomRole::AlphaCarbon: return QStringLiteral("alpha_carbon");
            case AtomRole::Carbonyl: return QStringLiteral("carbonyl");
            case AtomRole::Amine: return QStringLiteral("amine");
            case AtomRole::RGroup: return QStringLiteral("rgroup");
            case AtomRole::Phosphorus: return QStringLiteral("phosphorus");
            case AtomRole::Sugar: return QStringLiteral("sugar");
            case AtomRole::Base: return QStringLiteral("base");
            case AtomRole::Custom: return QStringLiteral("custom");
            default: return QStringLiteral("none");
        }
    }

    AtomRole atomRoleFromJson(const QString& s) {
        const QString k = s.trimmed().toLower();
        if (k == QLatin1String("backbone")) return AtomRole::Backbone;
        if (k == QLatin1String("sidechain")) return AtomRole::SideChain;
        if (k == QLatin1String("alpha_carbon")) return AtomRole::AlphaCarbon;
        if (k == QLatin1String("carbonyl")) return AtomRole::Carbonyl;
        if (k == QLatin1String("amine")) return AtomRole::Amine;
        if (k == QLatin1String("rgroup")) return AtomRole::RGroup;
        if (k == QLatin1String("phosphorus")) return AtomRole::Phosphorus;
        if (k == QLatin1String("sugar")) return AtomRole::Sugar;
        if (k == QLatin1String("base")) return AtomRole::Base;
        if (k == QLatin1String("custom")) return AtomRole::Custom;
        return AtomRole::None;
    }

    void serializeModificationDetails(QJsonObject& mo, const BiopolymerModification& m,
                                      const QHash<AtomId, int>& atomToOrd) {
        if (m.target.atomId >= 0 || m.target.role != AtomRole::None || !m.target.atomName.isEmpty()) {
            QJsonObject tgt;
            tgt[QStringLiteral("atomId")] = m.target.atomId;
            if (atomToOrd.contains(m.target.atomId)) tgt[QStringLiteral("atomOrd")] = atomToOrd.value(m.target.atomId);
            tgt[QStringLiteral("role")] = atomRoleToJson(m.target.role);
            if (!m.target.atomName.isEmpty()) tgt[QStringLiteral("atomName")] = m.target.atomName;
            mo[QStringLiteral("target")] = tgt;
        }
        if (m.targetRole != AtomRole::None) mo[QStringLiteral("targetRole")] = atomRoleToJson(m.targetRole);
        if (!m.reference.isEmpty()) mo[QStringLiteral("reference")] = m.reference;
        if (!m.properties.isEmpty()) {
            QJsonObject props;
            for (auto it = m.properties.constBegin(); it != m.properties.constEnd(); ++it) {
                props[it.key()] = it.value();
            }
            mo[QStringLiteral("properties")] = props;
        }
    }

    void deserializeModificationDetails(const QJsonObject& mo, const QList<AtomId>& loadedAtoms,
                                        BiopolymerModification& m) {
        if (mo.contains(QStringLiteral("target")) && mo[QStringLiteral("target")].isObject()) {
            const QJsonObject tgt = mo[QStringLiteral("target")].toObject();
            if (tgt.contains(QStringLiteral("atomOrd"))) {
                const int ord = tgt[QStringLiteral("atomOrd")].toInt(-1);
                if (ord >= 0 && ord < loadedAtoms.size()) m.target.atomId = loadedAtoms[ord];
            } else {
                m.target.atomId = tgt[QStringLiteral("atomId")].toInt(-1);
            }
            m.target.role = atomRoleFromJson(tgt[QStringLiteral("role")].toString());
            m.target.atomName = tgt[QStringLiteral("atomName")].toString();
        }
        if (mo.contains(QStringLiteral("targetRole"))) {
            m.targetRole = atomRoleFromJson(mo[QStringLiteral("targetRole")].toString());
        }
        m.reference = mo[QStringLiteral("reference")].toString();
        if (mo.contains(QStringLiteral("properties")) && mo[QStringLiteral("properties")].isObject()) {
            const QJsonObject props = mo[QStringLiteral("properties")].toObject();
            for (auto it = props.constBegin(); it != props.constEnd(); ++it) {
                m.properties.insert(it.key(), it.value().toString());
            }
        }
    }

    void serializeBiopolymerExtras(QJsonObject& biopolymer, const BiopolymerState& state,
                                   const QHash<AtomId, int>& atomToOrd) {
        QJsonArray termsArr;
        for (const BiopolymerTerminal& t : state.terminals()) {
            QJsonObject to;
            to[kId] = t.terminalId;
            to[QStringLiteral("chainId")] = t.chainId;
            to[kType] = terminalTypeToString(t.type);
            to[kPosition] = terminalPositionToString(t.position);
            to[kName] = t.name;
            to[QStringLiteral("shortName")] = t.shortName;
            to[QStringLiteral("chemicalFormula")] = t.chemicalFormula;
            to[QStringLiteral("molecularWeight")] = t.molecularWeight;
            to[QStringLiteral("residueId")] = t.residueId;
            to[QStringLiteral("isSupported")] = t.isSupported;
            to[QStringLiteral("description")] = t.description;
            termsArr.append(to);
        }
        if (!termsArr.isEmpty()) biopolymer[kTerminals] = termsArr;

        QJsonArray modsArr;
        for (const BiopolymerModification& m : state.modifications()) {
            QJsonObject mo;
            mo[kId] = m.modificationId;
            mo[QStringLiteral("residueId")] = m.residueId;
            mo[kType] = modificationTypeToString(m.type);
            mo[kPosition] = modificationPositionToString(m.position);
            mo[kName] = m.name;
            mo[QStringLiteral("shortName")] = m.shortName;
            mo[QStringLiteral("chemicalFormula")] = m.chemicalFormula;
            mo[QStringLiteral("molecularWeight")] = m.molecularWeight;
            mo[QStringLiteral("targetResidueId")] = m.targetResidueId;
            mo[QStringLiteral("targetChainId")] = m.targetChainId;
            mo[QStringLiteral("isCyclic")] = m.isCyclic;
            mo[QStringLiteral("cyclePartnerResidueId")] = m.cyclePartnerResidueId;
            mo[QStringLiteral("isBranchPoint")] = m.isBranchPoint;
            QJsonArray branchArr;
            for (int br : m.branchResidues) branchArr.append(br);
            if (!branchArr.isEmpty()) mo[QStringLiteral("branchResidues")] = branchArr;
            mo[QStringLiteral("isSupported")] = m.isSupported;
            mo[QStringLiteral("description")] = m.description;
            serializeModificationDetails(mo, m, atomToOrd);
            modsArr.append(mo);
        }
        if (!modsArr.isEmpty()) biopolymer[kModifications] = modsArr;

        const ImportProvenance prov = state.getImportProvenance();
        if (!prov.sourceFormat.isEmpty() || !prov.sourceText.isEmpty() ||
            !prov.unsupportedFeatures.isEmpty() || prov.fullyMapped) {
            QJsonObject po;
            po[kSourceFormat] = prov.sourceFormat;
            po[kSourceText] = prov.sourceText;
            if (prov.importTime.isValid()) po[QStringLiteral("importTime")] = prov.importTime.toString(Qt::ISODate);
            QJsonArray feats;
            for (const QString& f : prov.unsupportedFeatures) feats.append(f);
            po[kUnsupportedFeatures] = feats;
            po[kFullyMapped] = prov.fullyMapped;
            biopolymer[kImportProvenance] = po;
        }
    }

    void deserializeBiopolymerExtras(const QJsonObject& biopolymer,
                                     const QHash<int, int>& chainIdRemap,
                                     const QHash<int, int>& residueIdRemap,
                                     const QList<AtomId>& loadedAtoms,
                                     BiopolymerState& nextBioState) {
        if (biopolymer.contains(kTerminals)) {
            for (const QJsonValue& tv : biopolymer[kTerminals].toArray()) {
                const QJsonObject to = tv.toObject();
                BiopolymerTerminal t;
                t.terminalId = to[kId].toInt(-1);
                const int savedChain = to[QStringLiteral("chainId")].toInt(-1);
                t.chainId = chainIdRemap.value(savedChain, savedChain);
                t.type = terminalTypeFromString(to[kType].toString());
                t.position = terminalPositionFromString(to[kPosition].toString());
                t.name = to[kName].toString();
                t.shortName = to[QStringLiteral("shortName")].toString();
                t.chemicalFormula = to[QStringLiteral("chemicalFormula")].toString();
                t.molecularWeight = to[QStringLiteral("molecularWeight")].toDouble();
                const int savedRes = to[QStringLiteral("residueId")].toInt(-1);
                t.residueId = savedRes >= 0 ? residueIdRemap.value(savedRes, savedRes) : -1;
                t.isSupported = to[QStringLiteral("isSupported")].toBool(true);
                t.description = to[QStringLiteral("description")].toString();
                nextBioState.addTerminal(t);
            }
        }
        if (biopolymer.contains(kModifications)) {
            for (const QJsonValue& mv : biopolymer[kModifications].toArray()) {
                const QJsonObject mo = mv.toObject();
                BiopolymerModification m;
                m.modificationId = mo[kId].toInt(-1);
                const int savedRes = mo[QStringLiteral("residueId")].toInt(-1);
                m.residueId = residueIdRemap.value(savedRes, savedRes);
                m.type = modificationTypeFromString(mo[kType].toString());
                m.position = modificationPositionFromString(mo[kPosition].toString());
                m.name = mo[kName].toString();
                m.shortName = mo[QStringLiteral("shortName")].toString();
                m.chemicalFormula = mo[QStringLiteral("chemicalFormula")].toString();
                m.molecularWeight = mo[QStringLiteral("molecularWeight")].toDouble();
                const int savedTgtRes = mo[QStringLiteral("targetResidueId")].toInt(-1);
                m.targetResidueId = savedTgtRes >= 0 ? residueIdRemap.value(savedTgtRes, savedTgtRes) : -1;
                const int savedTgtCh = mo[QStringLiteral("targetChainId")].toInt(-1);
                m.targetChainId = savedTgtCh >= 0 ? chainIdRemap.value(savedTgtCh, savedTgtCh) : -1;
                m.isCyclic = mo[QStringLiteral("isCyclic")].toBool();
                const int savedCyc = mo[QStringLiteral("cyclePartnerResidueId")].toInt(-1);
                m.cyclePartnerResidueId = savedCyc >= 0 ? residueIdRemap.value(savedCyc, savedCyc) : -1;
                m.isBranchPoint = mo[QStringLiteral("isBranchPoint")].toBool();
                for (const QJsonValue& bv : mo[QStringLiteral("branchResidues")].toArray()) {
                    const int bId = bv.toInt(-1);
                    if (bId >= 0) m.branchResidues.append(residueIdRemap.value(bId, bId));
                }
                m.isSupported = mo[QStringLiteral("isSupported")].toBool(true);
                m.description = mo[QStringLiteral("description")].toString();
                deserializeModificationDetails(mo, loadedAtoms, m);
                nextBioState.addModification(m);
            }
        }
        if (biopolymer.contains(kImportProvenance)) {
            const QJsonObject po = biopolymer[kImportProvenance].toObject();
            ImportProvenance prov;
            prov.sourceFormat = po[kSourceFormat].toString();
            prov.sourceText = po[kSourceText].toString();
            if (po.contains(QStringLiteral("importTime"))) {
                prov.importTime = QDateTime::fromString(po[QStringLiteral("importTime")].toString(), Qt::ISODate);
            }
            for (const QJsonValue& fv : po[kUnsupportedFeatures].toArray()) {
                prov.unsupportedFeatures.insert(fv.toString());
            }
            prov.fullyMapped = po[kFullyMapped].toBool();
            nextBioState.setImportProvenance(prov);
        }
    }
    
    // Check if a string looks like a valid molfile (has atom/bond counts)
    bool looksLikeMolfile(const QString& data) {
        if (data.contains(QStringLiteral("M  END")) || data.contains(QStringLiteral("V2000"))
            || data.contains(QStringLiteral("V3000")) || data.contains(QStringLiteral("$RXN"))) {
            return true;
        }
        QRegularExpression molfilePattern(R"(^\s*\d+\s+\d+\s+\d+)", QRegularExpression::MultilineOption);
        return molfilePattern.match(data).hasMatch();
    }
}

bool ProjectFile::saveProject(const QString& filePath,
                              const EditableMolecule& molecule,
                              const DrawingStyle& drawingStyle,
                              const PageSettings& pageSettings) {
    BiopolymerState emptyBiopolymerState;
    return saveProjectWithBiopolymer(filePath, molecule, drawingStyle, pageSettings, emptyBiopolymerState);
}

bool ProjectFile::saveProjectWithBiopolymer(const QString& filePath,
                                            const EditableMolecule& molecule,
                                            const DrawingStyle& drawingStyle,
                                            const PageSettings& pageSettings,
                                            const BiopolymerState& biopolymerState) {
    QJsonObject json = toJsonWithBiopolymer(molecule, drawingStyle, pageSettings, biopolymerState);
    if (json.isEmpty()) {
        qWarning() << "ProjectFile::saveProject: Refusing to overwrite file because molecule serialization failed:" << filePath;
        return false;
    }
    QByteArray bytes = QJsonDocument(json).toJson(QJsonDocument::Indented);

    // QSaveFile writes to its own temp file and only replaces the real
    // destination in commit() once the full write is confirmed -- unlike the
    // old manual temp-file-then-rename dance, it never deletes the existing
    // file up front, so a write/commit failure always leaves the previous
    // project exactly as it was.
    QSaveFile file(filePath);
    if (!file.open(QIODevice::WriteOnly | QIODevice::Text)) {
        qWarning() << "ProjectFile::saveProject: Failed to open for writing:" << filePath;
        return false;
    }

    const qint64 written = file.write(bytes);
    if (written != bytes.size()) {
        qWarning() << "ProjectFile::saveProject: Partial or failed write to:" << filePath
                   << "(" << written << "of" << bytes.size() << "bytes)";
        file.cancelWriting();
        return false;
    }

    if (!file.commit()) {
        qWarning() << "ProjectFile::saveProject: Failed to commit:" << filePath
                   << "-" << file.errorString();
        return false;
    }

    return true;
}

QString ProjectFile::loadProject(const QString& filePath,
                                  EditableMolecule& molecule,
                                  DrawingStyle& drawingStyle,
                                  PageSettings& pageSettings) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
        return QStringLiteral("Failed to open file: ") + filePath;
    }
    
    QByteArray data = file.readAll();
    file.close();
    
    QJsonParseError parseError;
    QJsonDocument doc = QJsonDocument::fromJson(data, &parseError);
    
    if (parseError.error != QJsonParseError::NoError) {
        return QStringLiteral("Invalid JSON in file: ") + parseError.errorString();
    }
    
    if (!doc.isObject()) {
        return QStringLiteral("File does not contain a JSON object");
    }
    
    QJsonObject json = doc.object();

    // Validate the full schema before touching any live state -- a
    // structurally invalid file (missing version, missing chemistry) must
    // never reach fromJson's mutations at all.
    QString validationError;
    if (!validateProjectJson(json, validationError)) {
        return validationError;
    }

    if (!fromJson(json, molecule, drawingStyle, pageSettings)) {
        return QStringLiteral("Failed to parse project data from file");
    }
    
    return QString(); // Success
}

QString ProjectFile::loadProjectWithBiopolymer(const QString& filePath,
                                           EditableMolecule& molecule,
                                           DrawingStyle& drawingStyle,
                                           PageSettings& pageSettings,
                                           BiopolymerState& biopolymerState) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
        return QStringLiteral("Failed to open file: ") + filePath;
    }
    
    QByteArray data = file.readAll();
    file.close();
    
    QJsonParseError parseError;
    QJsonDocument doc = QJsonDocument::fromJson(data, &parseError);
    
    if (parseError.error != QJsonParseError::NoError) {
        return QStringLiteral("Invalid JSON in file: ") + parseError.errorString();
    }
    
    if (!doc.isObject()) {
        return QStringLiteral("File does not contain a JSON object");
    }
    
    QJsonObject json = doc.object();

    // Validate the full schema before touching any live state
    QString validationError;
    if (!validateProjectJson(json, validationError)) {
        return validationError;
    }

    // Try to load with biopolymer support (commits state only after full validation succeeds)
    if (!fromJsonWithBiopolymer(json, molecule, drawingStyle, pageSettings, biopolymerState)) {
        return QStringLiteral("Failed to parse project data from file");
    }

    return QString(); // Success
}

QJsonObject ProjectFile::toJson(const EditableMolecule& molecule,
                               const DrawingStyle& drawingStyle,
                               const PageSettings& pageSettings) {
    // Legacy version 1 - callers that want biopolymer support should use toJsonWithBiopolymer
    QJsonObject json;
    
    // Format version
    json[kFormatVersion] = LegacyFormatVersion;
    
    // Chemistry (molfile)
    if (!molecule.isValid()) {
        return QJsonObject();
    }
    QJsonObject chemistry;
    StringResult molResult = molecule.toMolfile();
    if (molResult.success) {
        chemistry[kMolfile] = molResult.value;
    } else if (molecule.atomCount() > 0) {
        return QJsonObject();
    } else {
        chemistry[kMolfile] = QString();
    }
    // Also include name if present
    if (!molecule.name().isEmpty()) {
        chemistry[kName] = molecule.name();
    }
    json[kChemistry] = chemistry;
    
    // Drawing style
    QJsonObject style;
    style[kBondLength] = drawingStyle.bondLength;
    style[kLineWidth] = drawingStyle.lineWidth;
    style[kFontFamily] = drawingStyle.fontFamily;
    style[kFontSize] = drawingStyle.fontSize;
    style[kMonochrome] = drawingStyle.monochrome;
    json[kDrawingStyle] = style;
    
    // Page settings
    QJsonObject page;
    page[kWidthMm] = pageSettings.widthMm;
    page[kHeightMm] = pageSettings.heightMm;
    page[kMarginLeftMm] = pageSettings.marginLeftMm;
    page[kMarginRightMm] = pageSettings.marginRightMm;
    page[kMarginTopMm] = pageSettings.marginTopMm;
    page[kMarginBottomMm] = pageSettings.marginBottomMm;
    json[kPageSettings] = page;
    
    // Fixed physical scale
    json[kModelToMmScale] = drawingStyle.modelToMmScale;
    
    // E/Z intent: preserve legacy v1 BondId-keyed `ezIntent` AND emit 0-based `ezIntentByOrd`
    QJsonObject ezIntentV1;
    for (BondId bondId : molecule.bondIds()) {
        const int stereo = molecule.bondStereoDirection(bondId);
        if (stereo != 0) {
            ezIntentV1[QString::number(bondId)] = stereo;
        }
    }
    if (!ezIntentV1.isEmpty()) {
        json[kEzIntent] = ezIntentV1;
    }

    QJsonObject ezIntentOrd;
    const QMap<int, int> ezByOrd = molecule.ezIntentByBondOrder();
    for (auto it = ezByOrd.constBegin(); it != ezByOrd.constEnd(); ++it) {
        ezIntentOrd[QString::number(it.key())] = it.value();
    }
    if (!ezIntentOrd.isEmpty()) {
        json[kEzIntentByOrd] = ezIntentOrd;
    }

    // Atom AAM and query lists keyed by 0-based ordinal position in atomIdsInIndigoOrder()
    const QList<AtomId> orderedAtoms = molecule.atomIdsInIndigoOrder();
    QJsonObject atomAamObj;
    QJsonObject queryListsObj;
    for (int ord = 0; ord < orderedAtoms.size(); ++ord) {
        const AtomId aid = orderedAtoms[ord];
        const int aam = molecule.atomAAM(aid);
        if (aam > 0) {
            atomAamObj[QString::number(ord)] = aam;
        }
        if (molecule.hasAtomQueryList(aid)) {
            QJsonObject ql;
            QJsonArray nums;
            for (int z : molecule.atomQueryListNumbers(aid)) nums.append(z);
            ql["numbers"] = nums;
            ql["notList"] = molecule.atomQueryListIsNotList(aid);
            queryListsObj[QString::number(ord)] = ql;
        }
    }
    if (!atomAamObj.isEmpty()) json[kAtomAAM] = atomAamObj;
    if (!queryListsObj.isEmpty()) json[kAtomQueryLists] = queryListsObj;

    // Bond reacting-center flags keyed by 0-based ordinal position in bondIdsInIndigoOrder()
    const QList<BondId> orderedBonds = molecule.bondIdsInIndigoOrder();
    QJsonObject bondRcObj;
    for (int ord = 0; ord < orderedBonds.size(); ++ord) {
        const int rc = molecule.bondReactingCenter(orderedBonds[ord]);
        if (rc != 0) {
            bondRcObj[QString::number(ord)] = rc;
        }
    }
    if (!bondRcObj.isEmpty()) json[kBondReactingCenters] = bondRcObj;

    // SDF data fields as [name, value] pairs, in file order
    QJsonArray sdfFields;
    for (const auto& field : molecule.sdfFields()) sdfFields.append(QJsonArray{field.first, field.second});
    if (!sdfFields.isEmpty()) json[kSdfFields] = sdfFields;

    // Explicit reaction component roles keyed by 0-based atom ordinal
    const QList<AtomId> orderedAtomsForRoles = molecule.atomIdsInIndigoOrder();
    QJsonObject rxnRoleObj;
    for (int ord = 0; ord < orderedAtomsForRoles.size(); ++ord) {
        const int role = molecule.atomRxnRole(orderedAtomsForRoles[ord]);
        if (role >= 0) {
            rxnRoleObj[QString::number(ord)] = role;
        }
    }
    if (!rxnRoleObj.isEmpty()) json[QStringLiteral("atomRxnRoles")] = rxnRoleObj;
    
    // S-group state
    QJsonArray sgroups;
    // Indigo order: load matches entries to groups by position, since ids are reassigned.
    for (SGroupId sgId : molecule.sgroupIdsInIndigoOrder()) {
        QJsonObject sg;
        sg[kId] = sgId;
        sg[kExpanded] = molecule.sgroupExpanded(sgId);
        sg[kLabel] = molecule.sgroupLabel(sgId);
        
        // Get member atoms
        QJsonArray atoms;
        for (AtomId atomId : molecule.sgroupMemberAtomIds(sgId)) {
            atoms.append(atomId);
        }
        sg[kAtoms] = atoms;
        sgroups.append(sg);
    }
    if (!sgroups.isEmpty()) {
        json[kSgroups] = sgroups;
    }
    
    // Annotations (text)
    QJsonArray annotations;
    for (TextId textId : molecule.textAnnotationIds()) {
        double x = 0, y = 0;
        QString content;
        bool bold = false, italic = false;
        if (molecule.textAnnotationContent(textId, x, y, content, bold, italic)) {
            QJsonObject ann;
            ann[kId] = textId;
            ann[kX] = x;
            ann[kY] = y;
            ann[kContent] = content;
            ann[kBold] = bold;
            ann[kItalic] = italic;
            annotations.append(ann);
        }
    }
    if (!annotations.isEmpty()) {
        json[kAnnotations] = annotations;
    }
    
    // Images
    QJsonArray images;
    for (ImageId imageId : molecule.imageIds()) {
        double x = 0, y = 0, w = 0, h = 0;
        QByteArray pngData;
        if (molecule.imageData(imageId, x, y, w, h, pngData)) {
            QJsonObject img;
            img[kId] = imageId;
            img[kX] = x;
            img[kY] = y;
            img[kW] = w;
            img[kH] = h;
            img[kData] = QString::fromLatin1(pngData.toBase64());
            images.append(img);
        }
    }
    if (!images.isEmpty()) {
        json[kImages] = images;
    }
    
    // Reaction arrows
    QJsonArray rxnArrows;
    for (RxnArrowId arrowId : molecule.rxnArrowIds()) {
        double x1 = 0, y1 = 0, x2 = 0, y2 = 0;
        if (molecule.rxnArrowEndpoints(arrowId, x1, y1, x2, y2)) {
            QJsonObject arrow;
            arrow[kId] = arrowId;
            arrow[kX + "1"] = x1;
            arrow[kY + "1"] = y1;
            arrow[kX + "2"] = x2;
            arrow[kY + "2"] = y2;
            arrow[kMode] = molecule.rxnArrowMode(arrowId);
            arrow[kAbove] = molecule.rxnArrowConditionsAbove(arrowId);
            arrow[kBelow] = molecule.rxnArrowConditionsBelow(arrowId);
            
            // Curvature
            double cx = 0, cy = 0;
            if (molecule.rxnArrowCurvature(arrowId, cx, cy)) {
                arrow["curveX"] = cx;
                arrow["curveY"] = cy;
            }
            rxnArrows.append(arrow);
        }
    }
    if (!rxnArrows.isEmpty()) {
        json[kRxnArrows] = rxnArrows;
    }
    
    // Reaction pluses
    QJsonArray rxnPluses;
    for (RxnPlusId plusId : molecule.rxnPlusIds()) {
        double x = 0, y = 0;
        if (molecule.rxnPlusPos(plusId, x, y)) {
            QJsonObject plus;
            plus[kId] = plusId;
            plus[kX] = x;
            plus[kY] = y;
            rxnPluses.append(plus);
        }
    }
    if (!rxnPluses.isEmpty()) {
        json[kRxnPluses] = rxnPluses;
    }
    
    // Multitail arrows
    QJsonArray multitailArrows;
    for (MultitailArrowId mtaId : molecule.multitailArrowIds()) {
        QList<double> points = molecule.multitailArrowPoints(mtaId);
        if (!points.isEmpty()) {
            QJsonObject mta;
            mta[kId] = mtaId;
            QJsonArray pts;
            for (double p : points) {
                pts.append(p);
            }
            mta[kPoints] = pts;
            multitailArrows.append(mta);
        }
    }
    if (!multitailArrows.isEmpty()) {
        json[kMultitailArrows] = multitailArrows;
    }
    
    // R-groups
    QJsonArray rGroups;
    for (int rgroupNumber : molecule.rgroupNumbers()) {
        QString range;
        bool resth = false;
        int ifthen = 0;
        if (molecule.rgroupLogic(rgroupNumber, range, resth, ifthen)) {
            QJsonObject rg;
            rg[kNumber] = rgroupNumber;
            QJsonObject logic;
            logic[kRange] = range;
            logic[kResth] = resth;
            logic[kIfthen] = ifthen;
            rg["logic"] = logic;
            
            QList<int> frags = molecule.rgroupFragmentIds(rgroupNumber);
            QJsonArray fragments;
            for (int frag : frags) {
                fragments.append(frag);
            }
            rg[kFragments] = fragments;
            rGroups.append(rg);
        }
    }
    if (!rGroups.isEmpty()) {
        json[kRGroups] = rGroups;
    }
    
    // Brackets
    QJsonArray brackets;
    int bracketCount = molecule.bracketCount();
    for (int i = 0; i < bracketCount; ++i) {
        double minX = 0, minY = 0, maxX = 0, maxY = 0;
        if (molecule.bracketAt(i, minX, minY, maxX, maxY)) {
            QJsonObject bracket;
            bracket[kMinX] = minX;
            bracket[kMinY] = minY;
            bracket[kMaxX] = maxX;
            bracket[kMaxY] = maxY;
            brackets.append(bracket);
        }
    }
    if (!brackets.isEmpty()) {
        json[kBrackets] = brackets;
    }
    
    // Stereo flags
    QJsonObject stereoFlags;
    stereoFlags["type"] = molecule.stereoFlagsType();
    stereoFlags["groupId"] = molecule.stereoFlagsGroupId();
    json[kStereoFlags] = stereoFlags;
    
    return json;
}

QJsonObject ProjectFile::toJsonWithBiopolymer(const EditableMolecule& molecule,
                                            const DrawingStyle& drawingStyle,
                                            const PageSettings& pageSettings,
                                            const BiopolymerState& biopolymerState) {
    QJsonObject json = toJson(molecule, drawingStyle, pageSettings);
    
    if (json.isEmpty()) {
        return json;
    }
    // Update to current format version
    json[kFormatVersion] = CurrentFormatVersion;
    
    if (!biopolymerState.hasBiopolymerData()) {
        return json;
    }

    QHash<AtomId, int> atomToOrd;
    const QList<AtomId> orderedAtoms = molecule.atomIdsInIndigoOrder();
    for (int i = 0; i < orderedAtoms.size(); ++i) atomToOrd.insert(orderedAtoms[i], i);

    QHash<BondId, int> bondToOrd;
    const QList<BondId> orderedBonds = molecule.bondIdsInIndigoOrder();
    for (int i = 0; i < orderedBonds.size(); ++i) bondToOrd.insert(orderedBonds[i], i);

    QJsonObject biopolymer;

    // Serialize chains
    QJsonArray chainsArray;
    for (int chainId : biopolymerState.chainIds()) {
        const BiopolymerChain* chain = biopolymerState.chain(chainId);
        if (!chain) continue;

        QJsonObject chainObj;
        chainObj[kId] = chainId;
        chainObj[kName] = chain->name;
        chainObj[kPolymerType] = BiopolymerState::polymerTypeToString(chain->polymerType);

        // Serialize residues
        QJsonArray residuesArray;
        for (int residueId : chain->residueIds) {
            const BiopolymerResidue* residue = biopolymerState.residue(residueId);
            if (!residue) continue;

            QJsonObject residueObj;
            residueObj[kId] = residueId;
            residueObj[kSymbol] = residue->identity.symbol;
            residueObj[kAlias] = residue->identity.alias;
            residueObj[kMonomerClass] = residue->identity.monomerClass;
            residueObj[kAmbiguous] = residue->identity.ambiguous;
            residueObj[kSequencePosition] = residue->sequencePosition;

            QJsonArray atomIdsArray;
            QJsonArray atomOrdsArray;
            for (AtomId atomId : residue->ownedAtomIds) {
                atomIdsArray.append(atomId);
                if (atomToOrd.contains(atomId)) atomOrdsArray.append(atomToOrd.value(atomId));
            }
            residueObj[kAtomIds] = atomIdsArray;
            if (!atomOrdsArray.isEmpty()) residueObj["atomOrds"] = atomOrdsArray;

            residuesArray.append(residueObj);
        }
        chainObj[kResidues] = residuesArray;
        if (!chain->nTerminus.name.isEmpty()) chainObj[kNTerminus] = serializeTerminalGroupObj(chain->nTerminus, atomToOrd);
        if (!chain->cTerminus.name.isEmpty()) chainObj[kCTerminus] = serializeTerminalGroupObj(chain->cTerminus, atomToOrd);
        if (!chain->phosphate5Prime.name.isEmpty()) chainObj[kPhosphate5Prime] = serializeTerminalGroupObj(chain->phosphate5Prime, atomToOrd);
        if (!chain->phosphate3Prime.name.isEmpty()) chainObj[kPhosphate3Prime] = serializeTerminalGroupObj(chain->phosphate3Prime, atomToOrd);
        chainsArray.append(chainObj);
    }
    biopolymer[kChains] = chainsArray;

    // Serialize connections
    QJsonArray connectionsArray;
    for (const BiopolymerConnection& conn : biopolymerState.allConnections()) {
        QJsonObject connObj;
        connObj[kId] = conn.id;
        connObj[kFromResidueId] = conn.fromResidueId;
        connObj[kToResidueId] = conn.toResidueId;
        connObj[kBondId] = conn.bondId;
        if (bondToOrd.contains(conn.bondId)) connObj["bondOrd"] = bondToOrd.value(conn.bondId);
        connObj[kType] = conn.type;
        connectionsArray.append(connObj);
    }
    biopolymer[kConnections] = connectionsArray;
    serializeBiopolymerExtras(biopolymer, biopolymerState, atomToOrd);

    // Serialize next ID counters
    QJsonObject nextIds;
    BiopolymerState::AllIdCounters counters = biopolymerState.allIdCounters();
    nextIds[kNextResidueId] = counters.nextResidueId;
    nextIds[kNextChainId] = counters.nextChainId;
    nextIds[kNextConnectionId] = counters.nextConnectionId;
    nextIds[kNextTerminalId] = counters.nextTerminalId;
    nextIds[kNextModificationId] = counters.nextModificationId;
    biopolymer[kNextIds] = nextIds;
    
    json[kBiopolymer] = biopolymer;
    
    return json;
}

bool ProjectFile::fromJson(const QJsonObject& json,
                          EditableMolecule& molecule,
                          DrawingStyle& drawingStyle,
                          PageSettings& pageSettings) {
    QString validationError;
    if (!validateProjectJson(json, validationError)) {
        return false;
    }

    const MoleculeSnapshot prevMol = molecule.snapshot();
    const DrawingStyle prevStyle = drawingStyle;
    const PageSettings prevPage = pageSettings;
    
    // Load chemistry
    if (json.contains(kChemistry)) {
        QJsonObject chemistry = json[kChemistry].toObject();
        if (chemistry.contains(kMolfile) && !chemistry[kMolfile].isString()) {
            molecule.restore(prevMol);
            drawingStyle = prevStyle;
            pageSettings = prevPage;
            qWarning() << "ProjectFile::fromJson: molfile is not a string";
            return false;
        }
        if (chemistry.contains(kMolfile)) {
            QString molfile = chemistry[kMolfile].toString();
            if (!molfile.isEmpty()) {
                if (!molecule.loadFrom(molfile, false)) {
                    molecule.restore(prevMol);
                    drawingStyle = prevStyle;
                    pageSettings = prevPage;
                    qWarning() << "ProjectFile::fromJson: Failed to load molfile";
                    return false;
                }
            } else {
                // Empty molfile: clear whatever structure was previously on the canvas
                // (e.g. starter benzene) so empty/annotation-only .qtsketch files don't
                // retain residual atoms.
                molecule.loadFrom(QString(), false);
            }
        } else {
            molecule.loadFrom(QString(), false);
        }
        if (chemistry.contains(kName)) {
            molecule.setName(chemistry[kName].toString());
        }
    }

    // Load drawing style (reset to defaults first so reused documents don't leak stale settings)
    drawingStyle = DrawingStyle::defaults();
    if (json.contains(kDrawingStyle)) {
        QJsonObject style = json[kDrawingStyle].toObject();
        // used as divisors later; ignore non-positive or non-numeric values
        if (style.contains(kBondLength)) {
            const double v = style[kBondLength].toDouble();
            if (std::isfinite(v) && v > 0.0) drawingStyle.bondLength = v;
        }
        if (style.contains(kLineWidth)) {
            const double lw = style[kLineWidth].toDouble();
            if (std::isfinite(lw) && lw > 0.0) drawingStyle.lineWidth = lw;
        }
        if (style.contains(kFontFamily)) {
            drawingStyle.fontFamily = style[kFontFamily].toString();
        }
        if (style.contains(kFontSize)) {
            const int fs = style[kFontSize].toInt();
            if (fs > 0) drawingStyle.fontSize = fs;
        }
        if (style.contains(kMonochrome)) {
            drawingStyle.monochrome = style[kMonochrome].toBool();
        }
    }

    // Compute modelToMmScale even when kDrawingStyle is omitted
    const double fileScale = json.contains(kModelToMmScale) ? json[kModelToMmScale].toDouble() : 0.0;
    if (std::isfinite(fileScale) && fileScale > 0.0) {
        drawingStyle.modelToMmScale = fileScale;
    } else if (json.contains(kDrawingStyle)) {
        drawingStyle.modelToMmScale = 5.08 / drawingStyle.bondLength;
    }
    
    // Load page settings
    pageSettings = PageSettings::defaults();
    if (json.contains(kPageSettings)) {
        QJsonObject page = json[kPageSettings].toObject();
        if (page.contains(kWidthMm)) {
            const double v = page[kWidthMm].toDouble();
            if (std::isfinite(v) && v > 0.0) pageSettings.widthMm = v;
        }
        if (page.contains(kHeightMm)) {
            const double v = page[kHeightMm].toDouble();
            if (std::isfinite(v) && v > 0.0) pageSettings.heightMm = v;
        }
        if (page.contains(kMarginLeftMm)) {
            const double v = page[kMarginLeftMm].toDouble();
            if (std::isfinite(v) && v >= 0.0) pageSettings.marginLeftMm = v;
        }
        if (page.contains(kMarginRightMm)) {
            const double v = page[kMarginRightMm].toDouble();
            if (std::isfinite(v) && v >= 0.0) pageSettings.marginRightMm = v;
        }
        if (page.contains(kMarginTopMm)) {
            const double v = page[kMarginTopMm].toDouble();
            if (std::isfinite(v) && v >= 0.0) pageSettings.marginTopMm = v;
        }
        if (page.contains(kMarginBottomMm)) {
            const double v = page[kMarginBottomMm].toDouble();
            if (std::isfinite(v) && v >= 0.0) pageSettings.marginBottomMm = v;
        }
    }
    
    // Load E/Z intent: use 0-based `ezIntentByOrd`
    if (json.contains(kEzIntentByOrd)) {
        const QJsonObject ezIntentOrd = json[kEzIntentByOrd].toObject();
        QMap<int, int> ordToStereo;
        for (auto it = ezIntentOrd.constBegin(); it != ezIntentOrd.constEnd(); ++it) {
            bool ok = false;
            const int ord = it.key().toInt(&ok);
            if (ok) ordToStereo.insert(ord, it.value().toInt(0));
        }
        molecule.setEzIntentByBondOrder(ordToStereo);
    } else if (json.contains(kEzIntent)) {
        // Legacy BondId-keyed `ezIntent`: migrate unambiguously when there is a single double bond
        // and a single cis or trans entry; otherwise warn instead of guessing sparse IDs onto the
        // wrong bond. The same list holds the wedges of single bonds, which the structure has already.
        QList<int> doubleBondOrds;
        const QList<BondId> loadedBonds = molecule.bondIdsInIndigoOrder();
        for (int i = 0; i < loadedBonds.size(); ++i) {
            if (molecule.bondOrder(loadedBonds[i]) == 2) doubleBondOrds.append(i);
        }
        const QJsonObject ezIntentV1 = json[kEzIntent].toObject();
        bool badEntry = false;
        bool hasUnrecognizedStereo = false;
        QList<int> cisTransValues;
        for (auto it = ezIntentV1.constBegin(); it != ezIntentV1.constEnd(); ++it) {
            bool ok = false;
            it.key().toInt(&ok);
            if (!ok || !it.value().isDouble()) { badEntry = true; continue; }
            const double rawVal = it.value().toDouble();
            const int stereo = it.value().toInt(0);
            if (rawVal != static_cast<double>(stereo)) { badEntry = true; continue; }
            if (stereo == INDIGO_CIS || stereo == INDIGO_TRANS) {
                cisTransValues.append(stereo);
            } else if (stereo != INDIGO_EITHER && stereo != INDIGO_UP && stereo != INDIGO_DOWN) {
                hasUnrecognizedStereo = true;
            }
        }
        if (!badEntry && doubleBondOrds.size() == 1 && cisTransValues.size() == 1) {
            molecule.setEzIntentByBondOrder({{doubleBondOrds[0], cisTransValues[0]}});
            if (hasUnrecognizedStereo) {
                qWarning() << "ProjectFile::fromJson: legacy ezIntent could not be unambiguously matched to a double bond and was ignored";
            }
        } else if (badEntry || !cisTransValues.isEmpty() || hasUnrecognizedStereo) {
            qWarning() << "ProjectFile::fromJson: legacy ezIntent could not be unambiguously matched to a double bond and was ignored";
        }
    }

    const QList<AtomId> loadedAtoms = molecule.atomIdsInIndigoOrder();
    if (json.contains(kAtomAAM)) {
        const QJsonObject aamObj = json[kAtomAAM].toObject();
        for (auto it = aamObj.constBegin(); it != aamObj.constEnd(); ++it) {
            bool ok = false;
            const int ord = it.key().toInt(&ok);
            if (ok && ord >= 0 && ord < loadedAtoms.size()) {
                molecule.setAtomAAM(loadedAtoms[ord], it.value().toInt(0));
            }
        }
    }
    if (json.contains(kAtomQueryLists)) {
        const QJsonObject qlObj = json[kAtomQueryLists].toObject();
        for (auto it = qlObj.constBegin(); it != qlObj.constEnd(); ++it) {
            bool ok = false;
            const int ord = it.key().toInt(&ok);
            if (ok && ord >= 0 && ord < loadedAtoms.size()) {
                const QJsonObject entry = it.value().toObject();
                QList<int> nums;
                for (const QJsonValue& nv : entry["numbers"].toArray()) nums.append(nv.toInt());
                molecule.setAtomQueryListFromNumbers(loadedAtoms[ord], nums, entry["notList"].toBool(false));
            }
        }
    }
    if (json.contains(kBondReactingCenters)) {
        const QList<BondId> loadedBonds = molecule.bondIdsInIndigoOrder();
        const QJsonObject rcObj = json[kBondReactingCenters].toObject();
        for (auto it = rcObj.constBegin(); it != rcObj.constEnd(); ++it) {
            bool ok = false;
            const int ord = it.key().toInt(&ok);
            if (ok && ord >= 0 && ord < loadedBonds.size()) {
                molecule.setBondReactingCenter(loadedBonds[ord], it.value().toInt(0));
            }
        }
    }
    SdfFields sdfFields;
    if (json.contains(kSdfFields)) {
        if (!json[kSdfFields].isArray()) {
            qWarning() << "ProjectFile::fromJson: sdfFields is not an array and was left out";
        } else {
            for (const QJsonValue& v : json[kSdfFields].toArray()) {
                if (!v.isArray()) {
                    qWarning() << "ProjectFile::fromJson: an SDF data field is not a name with a text value and was left out";
                    continue;
                }
                const QJsonArray pair = v.toArray();
                if (pair.size() != 2 || !pair.at(0).isString()) {
                    qWarning() << "ProjectFile::fromJson: an SDF data field is not a name with a text value and was left out";
                    continue;
                }
                const QJsonValue value = pair.at(1);
                // A number or a truth value is kept as its text.
                if (value.isString() || value.isDouble() || value.isBool())
                    sdfFields.append({pair.at(0).toString(), value.toVariant().toString()});
                else
                    qWarning() << "ProjectFile::fromJson: an SDF data field is not a name with a text value and was left out";
            }
        }
    }
    molecule.setSdfFields(sdfFields);
    if (json.contains(QStringLiteral("atomRxnRoles"))) {
        const QJsonObject roleObj = json[QStringLiteral("atomRxnRoles")].toObject();
        for (auto it = roleObj.constBegin(); it != roleObj.constEnd(); ++it) {
            bool ok = false;
            const int ord = it.key().toInt(&ok);
            if (ok && ord >= 0 && ord < loadedAtoms.size()) {
                molecule.setAtomRxnRole(loadedAtoms[ord], it.value().toInt(-1));
            }
        }
    }
    
    // Load S-group state
    if (json.contains(kSgroups)) {
        QJsonArray sgroups = json[kSgroups].toArray();
        const QList<SGroupId> loadedIds = molecule.sgroupIdsInIndigoOrder();
        for (int i = 0; i < sgroups.size() && i < loadedIds.size(); ++i) {
            QJsonObject sg = sgroups[i].toObject();
            SGroupId sgId = loadedIds[i];
            if (sg.contains(kExpanded)) {
                molecule.setSGroupExpanded(sgId, sg[kExpanded].toBool());
            }
            if (sg.contains(kLabel)) {
                molecule.setSGroupLabel(sgId, sg[kLabel].toString());
            }
        }
    }
    
    // Load annotations
    if (json.contains(kAnnotations)) {
        QJsonArray annotations = json[kAnnotations].toArray();
        for (const QJsonValue& val : annotations) {
            QJsonObject ann = val.toObject();
            double x = ann[kX].toDouble();
            double y = ann[kY].toDouble();
            if (!std::isfinite(x) || !std::isfinite(y)) continue;
            QString content = ann[kContent].toString();
            bool bold = ann[kBold].toBool(false);
            bool italic = ann[kItalic].toBool(false);
            int newId = molecule.addTextAnnotation(x, y, content);
            if (newId >= 0 && (bold || italic)) {
                molecule.setTextAnnotation(newId, content, bold, italic);
            }
        }
    }
    
    // Load images
    if (json.contains(kImages)) {
        QJsonArray images = json[kImages].toArray();
        for (const QJsonValue& val : images) {
            QJsonObject img = val.toObject();
            double x = img[kX].toDouble();
            double y = img[kY].toDouble();
            double w = img[kW].toDouble();
            double h = img[kH].toDouble();
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(w) || !std::isfinite(h) || w <= 0.0 || h <= 0.0) {
                continue;
            }
            QString dataBase64 = img[kData].toString();
            QByteArray pngData = QByteArray::fromBase64(dataBase64.toLatin1());
            if (!pngData.isEmpty()) {
                molecule.addImage(x, y, w, h, pngData);
            }
        }
    }
    
    // Load reaction arrows
    if (json.contains(kRxnArrows)) {
        QJsonArray arrows = json[kRxnArrows].toArray();
        for (const QJsonValue& val : arrows) {
            QJsonObject arrow = val.toObject();
            double x1 = arrow[kX + "1"].toDouble();
            double y1 = arrow[kY + "1"].toDouble();
            double x2 = arrow[kX + "2"].toDouble();
            double y2 = arrow[kY + "2"].toDouble();
            if (!std::isfinite(x1) || !std::isfinite(y1) || !std::isfinite(x2) || !std::isfinite(y2)) continue;
            RxnArrowId id = molecule.addRxnArrow(x1, y1, x2, y2);
            if (id >= 0) {
                if (arrow.contains(kMode)) {
                    molecule.setRxnArrowMode(id, arrow[kMode].toString());
                }
                if (arrow.contains(kAbove) || arrow.contains(kBelow)) {
                    molecule.setRxnArrowConditions(id, arrow[kAbove].toString(), arrow[kBelow].toString());
                }
                if (arrow.contains("curveX") && arrow.contains("curveY")) {
                    const double cx = arrow["curveX"].toDouble();
                    const double cy = arrow["curveY"].toDouble();
                    if (std::isfinite(cx) && std::isfinite(cy)) {
                        molecule.setRxnArrowCurvature(id, cx, cy);
                    }
                }
            }
        }
    }
    
    // Load reaction pluses
    if (json.contains(kRxnPluses)) {
        QJsonArray pluses = json[kRxnPluses].toArray();
        for (const QJsonValue& val : pluses) {
            QJsonObject plus = val.toObject();
            double x = plus[kX].toDouble();
            double y = plus[kY].toDouble();
            if (std::isfinite(x) && std::isfinite(y)) {
                molecule.addRxnPlus(x, y);
            }
        }
    }
    
    // Load multitail arrows
    if (json.contains(kMultitailArrows)) {
        QJsonArray mtas = json[kMultitailArrows].toArray();
        for (const QJsonValue& val : mtas) {
            QJsonObject mta = val.toObject();
            QJsonArray ptsArray = mta[kPoints].toArray();
            QList<double> points;
            bool allFinite = true;
            for (const QJsonValue& pval : ptsArray) {
                const double pv = pval.toDouble(std::numeric_limits<double>::quiet_NaN());
                if (!std::isfinite(pv)) { allFinite = false; break; }
                points.append(pv);
            }
            // Head point first; an arrow placed and not yet given a tail has only that one point.
            if (allFinite && points.size() >= 2 && (points.size() % 2 == 0)) {
                molecule.addMultitailArrow(points);
            }
        }
    }
    
    // Load R-groups
    if (json.contains(kRGroups)) {
        QJsonArray rgs = json[kRGroups].toArray();
        for (const QJsonValue& val : rgs) {
            QJsonObject rg = val.toObject();
            int rgroupNumber = rg[kNumber].toInt();
            molecule.addRGroupEntry(rgroupNumber);
            if (rg.contains("logic")) {
                QJsonObject logic = rg["logic"].toObject();
                QString range = logic[kRange].toString();
                bool resth = logic[kResth].toBool(false);
                int ifthen = logic[kIfthen].toInt(0);
                molecule.setRGroupLogic(rgroupNumber, range, resth, ifthen);
            }
            if (rg.contains(kFragments)) {
                QJsonArray frags = rg[kFragments].toArray();
                for (const QJsonValue& fval : frags) {
                    int fragId = fval.toInt();
                    molecule.addRGroupFragment(rgroupNumber, fragId);
                }
            }
        }
    }
    
    // Load brackets
    if (json.contains(kBrackets)) {
        QJsonArray brs = json[kBrackets].toArray();
        for (const QJsonValue& val : brs) {
            QJsonObject br = val.toObject();
            double minX = br[kMinX].toDouble();
            double minY = br[kMinY].toDouble();
            double maxX = br[kMaxX].toDouble();
            double maxY = br[kMaxY].toDouble();
            if (!std::isfinite(minX) || !std::isfinite(minY) || !std::isfinite(maxX) || !std::isfinite(maxY)) continue;
            molecule.pushBracket(minX, minY, maxX, maxY);
        }
    }
    
    // Load stereo flags
    if (json.contains(kStereoFlags)) {
        QJsonObject stereoFlags = json[kStereoFlags].toObject();
        QString type = stereoFlags["type"].toString();
        int groupId = stereoFlags["groupId"].toInt();
        molecule.setStereoFlagsDocument(type, groupId);
    }
    
    return true;
}

bool ProjectFile::fromJsonWithBiopolymer(const QJsonObject& json,
                                       EditableMolecule& molecule,
                                       DrawingStyle& drawingStyle,
                                       PageSettings& pageSettings,
                                       BiopolymerState& biopolymerState) {
    const MoleculeSnapshot prevMol = molecule.snapshot();
    const DrawingStyle prevStyle = drawingStyle;
    const PageSettings prevPage = pageSettings;
    auto rollbackBase = [&]() {
        molecule.restore(prevMol);
        drawingStyle = prevStyle;
        pageSettings = prevPage;
    };

    // First, load the base molecule data using the regular fromJson
    if (!fromJson(json, molecule, drawingStyle, pageSettings)) {
        return false;
    }
    
    // Check if biopolymer data exists; replace destination state cleanly when absent
    if (!json.contains(kBiopolymer)) {
        biopolymerState = BiopolymerState();
        return true;
    }
    
    BiopolymerState nextBioState;
    QJsonObject biopolymer = json[kBiopolymer].toObject();
    const QList<AtomId> loadedAtoms = molecule.atomIdsInIndigoOrder();
    const QList<BondId> loadedBonds = molecule.bondIdsInIndigoOrder();
    const QSet<AtomId> validAtomSet(loadedAtoms.begin(), loadedAtoms.end());
    const QSet<BondId> validBondSet(loadedBonds.begin(), loadedBonds.end());
    QHash<int, int> residueIdRemap;

    // Determine one consistent payload-wide legacy ID resolution mode for residues lacking atomOrds
    bool hasLegacyAtomIds = false;
    bool allLegacyAtomsLive = true;
    bool allLegacyAtomsOrdinal = true;
    if (biopolymer.contains(kChains)) {
        for (const QJsonValue& chainVal : biopolymer[kChains].toArray()) {
            const QJsonObject chainObj = chainVal.toObject();
            if (!chainObj.contains(kResidues)) continue;
            for (const QJsonValue& residueVal : chainObj[kResidues].toArray()) {
                const QJsonObject residueObj = residueVal.toObject();
                if (residueObj.contains("atomOrds") || !residueObj.contains(kAtomIds)) continue;
                for (const QJsonValue& atomIdVal : residueObj[kAtomIds].toArray()) {
                    hasLegacyAtomIds = true;
                    const int savedId = atomIdVal.toInt(-1);
                    if (!validAtomSet.contains(savedId)) allLegacyAtomsLive = false;
                    if (savedId < 1 || savedId > loadedAtoms.size()) allLegacyAtomsOrdinal = false;
                }
            }
        }
    }
    if (hasLegacyAtomIds && !allLegacyAtomsLive && !allLegacyAtomsOrdinal) {
        rollbackBase();
        qWarning() << "ProjectFile::fromJsonWithBiopolymer: Cannot consistently resolve sparse legacy residue atomIds";
        return false;
    }

    bool hasLegacyBondIds = false;
    bool allLegacyBondsLive = true;
    bool allLegacyBondsOrdinal = true;
    if (biopolymer.contains(kConnections)) {
        for (const QJsonValue& connVal : biopolymer[kConnections].toArray()) {
            const QJsonObject connObj = connVal.toObject();
            if (connObj.contains("bondOrd") || !connObj.contains(kBondId)) continue;
            hasLegacyBondIds = true;
            const int savedBond = connObj[kBondId].toInt(-1);
            if (!validBondSet.contains(savedBond)) allLegacyBondsLive = false;
            if (savedBond < 1 || savedBond > loadedBonds.size()) allLegacyBondsOrdinal = false;
        }
    }
    if (hasLegacyBondIds && !allLegacyBondsLive && !allLegacyBondsOrdinal) {
        rollbackBase();
        qWarning() << "ProjectFile::fromJsonWithBiopolymer: Cannot consistently resolve sparse legacy connection bondIds";
        return false;
    }

    // Load chains and residues into temporary state
    QHash<int, int> chainIdRemap;
    if (biopolymer.contains(kChains)) {
        QJsonArray chainsArray = biopolymer[kChains].toArray();

        for (const QJsonValue& chainVal : chainsArray) {
            QJsonObject chainObj = chainVal.toObject();

            const int savedChainId = chainObj[kId].toInt(-1);
            QString name = chainObj[kName].toString();
            QString polymerTypeStr = chainObj[kPolymerType].toString();
            PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);

            int chainId = nextBioState.addChain(name, type);
            if (savedChainId >= 0) chainIdRemap.insert(savedChainId, chainId);
            if (chainObj.contains(kNTerminus)) {
                nextBioState.setNTerminus(chainId, deserializeTerminalGroupObj(
                    chainObj[kNTerminus].toObject(), TerminalGroup::Position::NTerminus, loadedAtoms));
            }
            if (chainObj.contains(kCTerminus)) {
                nextBioState.setCTerminus(chainId, deserializeTerminalGroupObj(
                    chainObj[kCTerminus].toObject(), TerminalGroup::Position::CTerminus, loadedAtoms));
            }
            if (chainObj.contains(kPhosphate5Prime)) {
                nextBioState.setPhosphate5Prime(chainId, deserializeTerminalGroupObj(
                    chainObj[kPhosphate5Prime].toObject(), TerminalGroup::Position::Phosphate5Prime, loadedAtoms));
            }
            if (chainObj.contains(kPhosphate3Prime)) {
                nextBioState.setPhosphate3Prime(chainId, deserializeTerminalGroupObj(
                    chainObj[kPhosphate3Prime].toObject(), TerminalGroup::Position::Phosphate3Prime, loadedAtoms));
            }

            if (chainObj.contains(kResidues)) {
                QJsonArray residuesArray = chainObj[kResidues].toArray();

                for (const QJsonValue& residueVal : residuesArray) {
                    QJsonObject residueObj = residueVal.toObject();

                    int savedResidueId = residueObj[kId].toInt();
                    MonomerIdentity identity;
                    identity.symbol = residueObj[kSymbol].toString();
                    identity.alias = residueObj[kAlias].toString();
                    identity.monomerClass = residueObj[kMonomerClass].toString();
                    identity.ambiguous = residueObj[kAmbiguous].toBool();
                    int sequencePosition = residueObj[kSequencePosition].toInt();

                    int newResidueId = nextBioState.addResidue(chainId, identity, sequencePosition);
                    residueIdRemap.insert(savedResidueId, newResidueId);

                    QList<AtomId> atomIds;
                    if (residueObj.contains("atomOrds")) {
                        if (!residueObj["atomOrds"].isArray()) {
                            rollbackBase();
                            qWarning() << "ProjectFile::fromJsonWithBiopolymer: residue atomOrds is not an array";
                            return false;
                        }
                        for (const QJsonValue& ordVal : residueObj["atomOrds"].toArray()) {
                            const int ord = ordVal.isDouble() ? ordVal.toInt(-1) : -1;
                            if (ord < 0 || ord >= loadedAtoms.size()) {
                                rollbackBase();
                                qWarning() << "ProjectFile::fromJsonWithBiopolymer: residue atomOrds entry" << ord << "is out of range";
                                return false;
                            }
                            atomIds.append(loadedAtoms[ord]);
                        }
                    } else if (residueObj.contains(kAtomIds)) {
                        for (const QJsonValue& atomIdVal : residueObj[kAtomIds].toArray()) {
                            const int savedId = atomIdVal.toInt(-1);
                            if (allLegacyAtomsLive) {
                                atomIds.append(savedId);
                            } else if (allLegacyAtomsOrdinal) {
                                atomIds.append(loadedAtoms[savedId - 1]);
                            }
                        }
                    }
                    if (!atomIds.isEmpty()) {
                        nextBioState.setResidueAtoms(newResidueId, atomIds);
                    }
                }
            }
        }
    }

    // Load connections into temporary state
    if (biopolymer.contains(kConnections)) {
        QJsonArray connectionsArray = biopolymer[kConnections].toArray();

        for (const QJsonValue& connVal : connectionsArray) {
            QJsonObject connObj = connVal.toObject();

            int fromResidueId = residueIdRemap.value(connObj[kFromResidueId].toInt(), connObj[kFromResidueId].toInt());
            int toResidueId = residueIdRemap.value(connObj[kToResidueId].toInt(), connObj[kToResidueId].toInt());
            BondId bondId = -1;
            if (connObj.contains("bondOrd")) {
                const int ord = connObj["bondOrd"].toInt(-1);
                if (ord < 0 || ord >= loadedBonds.size()) {
                    rollbackBase();
                    qWarning() << "ProjectFile::fromJsonWithBiopolymer: connection bondOrd" << ord << "is out of range";
                    return false;
                }
                bondId = loadedBonds[ord];
            } else if (connObj.contains(kBondId)) {
                const int savedBond = connObj[kBondId].toInt(-1);
                if (allLegacyBondsLive) bondId = savedBond;
                else if (allLegacyBondsOrdinal) bondId = loadedBonds[savedBond - 1];
            }
            QString type = connObj[kType].toString();

            if (bondId >= 0) {
                nextBioState.setResidueConnection(fromResidueId, toResidueId, bondId, type);
            }
        }
    }
    
    deserializeBiopolymerExtras(biopolymer, chainIdRemap, residueIdRemap, loadedAtoms, nextBioState);

    // Load next ID counters
    if (biopolymer.contains(kNextIds)) {
        QJsonObject nextIds = biopolymer[kNextIds].toObject();
        const BiopolymerState::AllIdCounters cur = nextBioState.allIdCounters();
        int nextResidueId = std::max(cur.nextResidueId, nextIds[kNextResidueId].toInt(cur.nextResidueId));
        int nextChainId = std::max(cur.nextChainId, nextIds[kNextChainId].toInt(cur.nextChainId));
        int nextConnectionId = std::max(cur.nextConnectionId, nextIds[kNextConnectionId].toInt(cur.nextConnectionId));
        int nextTerminalId = std::max(cur.nextTerminalId, nextIds[kNextTerminalId].toInt(cur.nextTerminalId));
        int nextModificationId = std::max(cur.nextModificationId, nextIds[kNextModificationId].toInt(cur.nextModificationId));
        nextBioState.resetIdCounters(nextResidueId, nextChainId, nextConnectionId, nextTerminalId, nextModificationId);
    }
    
    // Finalize after deserialization and atomically replace destination biopolymerState
    nextBioState.finalizeAfterDeserialization();
    biopolymerState = std::move(nextBioState);
    
    return true;
}

bool ProjectFile::isValidProjectFile(const QString& filePath) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
        return false;
    }
    
    QByteArray data = file.readAll();
    file.close();
    
    QJsonParseError parseError;
    QJsonDocument doc = QJsonDocument::fromJson(data, &parseError);
    
    if (parseError.error != QJsonParseError::NoError) {
        return false;
    }
    
    if (!doc.isObject()) {
        return false;
    }
    
    QJsonObject json = doc.object();
    QString validationError;
    return validateProjectJson(json, validationError);
}

bool ProjectFile::isLegacyRecoveryFile(const QString& filePath) {
    // Check if it's a .ket file
    if (filePath.endsWith(".ket", Qt::CaseInsensitive)) {
        QFile file(filePath);
        if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
            return false;
        }
        
        QByteArray data = file.readAll();
        file.close();
        
        QJsonParseError parseError;
        QJsonDocument doc = QJsonDocument::fromJson(data, &parseError);
        if (parseError.error == QJsonParseError::NoError && doc.isObject() && doc.object().contains(QStringLiteral("root"))) {
            return true;
        }
        QString content = QString::fromUtf8(data);
        return looksLikeMolfile(content);
    }
    return false;
}

int ProjectFile::getFormatVersion(const QString& filePath) {
    QFile file(filePath);
    if (!file.open(QIODevice::ReadOnly | QIODevice::Text)) {
        return -1;
    }
    
    QByteArray data = file.readAll();
    file.close();
    
    QJsonParseError parseError;
    QJsonDocument doc = QJsonDocument::fromJson(data, &parseError);
    
    if (parseError.error != QJsonParseError::NoError) {
        return -1;
    }
    
    if (!doc.isObject()) {
        return -1;
    }
    
    QJsonObject json = doc.object();
    
    if (json.contains(kFormatVersion)) {
        return json[kFormatVersion].toInt();
    }
    
    return -1;
}

bool ProjectFile::validateProjectJson(const QJsonObject& json, QString& errorMessage) {
    if (!json.contains(kFormatVersion) || !json[kFormatVersion].isDouble()) {
        errorMessage = QStringLiteral("Missing or non-numeric formatVersion field");
        return false;
    }

    const double rawVersion = json[kFormatVersion].toDouble(-1.0);
    const int version = json[kFormatVersion].toInt(-1);
    if (rawVersion != static_cast<double>(version) ||
        version < MinimumSupportedVersion || version > CurrentFormatVersion) {
        errorMessage = QStringLiteral("Unsupported format version: ") + QString::number(version);
        return false;
    }

    // Check for required chemistry object field
    if (!json.contains(kChemistry) || !json[kChemistry].isObject()) {
        errorMessage = QStringLiteral("Missing or invalid chemistry field");
        return false;
    }

    return true;
}
