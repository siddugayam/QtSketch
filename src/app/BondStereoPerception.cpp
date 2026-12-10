#include "BondStereoPerception.h"
#include "indigo.h"
#include <QByteArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonArray>
#include <QString>
#include <algorithm>

// Compute E/Z CIP bond descriptors component-by-component so cross-component
// S-groups (which cause indigoJson(mol) to merge disconnected components into
// a single KET "molecule" node) never drop or shift bond atom indices.
std::map<std::pair<int,int>, QChar> computeIndigoBondCIP(int mol) {
    std::map<std::pair<int,int>, QChar> result;
    if (mol < 0) return result;
    const int nComp = indigoCountComponents(mol);
    if (nComp <= 0) return result;

    int prevOpt = 0;
    if (indigoGetOptionBool("json-saving-add-stereo-desc", &prevOpt) < 0) prevOpt = 0;

    for (int ci = 0; ci < nComp; ++ci) {
        int comp = indigoComponent(mol, ci);
        if (comp < 0) continue;
        QList<int> compAtoms;
        int iter = indigoIterateAtoms(comp);
        if (iter >= 0) {
            for (int a = indigoNext(iter); a > 0; a = indigoNext(iter)) {
                compAtoms.append(indigoIndex(a));
                indigoFree(a);
            }
            indigoFree(iter);
        }
        if (compAtoms.size() < 2) {
            indigoFree(comp);
            continue;
        }
        int sub = indigoClone(comp);
        indigoFree(comp);
        if (sub < 0) continue;

        // Indigo's CIP ranking needs Kekule bonds (aromatic bonds get no duplicate atoms).
        indigoDearomatize(sub);
        indigoAddCIPStereoDescriptors(sub);
        indigoSetOptionBool("json-saving-add-stereo-desc", 1);
        const char* ketStr = indigoJson(sub);
        const QByteArray ketBytes = ketStr ? QByteArray(ketStr) : QByteArray();
        indigoSetOptionBool("json-saving-add-stereo-desc", prevOpt);
        indigoFree(sub);
        if (ketBytes.isEmpty()) continue;

        const QJsonObject ketRoot = QJsonDocument::fromJson(ketBytes).object();
        const QJsonArray nodes = ketRoot.value("root").toObject().value("nodes").toArray();
        for (const QJsonValue &nodeVal : nodes) {
            const QString ref = nodeVal.toObject().value("$ref").toString();
            const QJsonObject molObj = ketRoot.value(ref).toObject();
            if (molObj.value("type").toString() != QLatin1String("molecule")) continue;
            if (molObj.value("atoms").toArray().size() != compAtoms.size()) continue;
            const QJsonArray bonds = molObj.value("bonds").toArray();
            for (const QJsonValue &bondVal : bonds) {
                const QJsonObject bondObj = bondVal.toObject();
                const QString label = bondObj.value("cip").toString();
                if (label != QLatin1String("E") && label != QLatin1String("Z")) continue;
                const QJsonArray bondAtoms = bondObj.value("atoms").toArray();
                if (bondAtoms.size() != 2) continue;
                const int l1 = bondAtoms.at(0).toInt(-1);
                const int l2 = bondAtoms.at(1).toInt(-1);
                if (l1 < 0 || l2 < 0 || l1 >= compAtoms.size() || l2 >= compAtoms.size()) continue;
                const int a1 = compAtoms.at(l1);
                const int a2 = compAtoms.at(l2);
                result[{std::min(a1, a2), std::max(a1, a2)}] = (label == QLatin1String("Z")) ? QChar('Z') : QChar('E');
            }
            break;
        }
    }
    return result;
}
