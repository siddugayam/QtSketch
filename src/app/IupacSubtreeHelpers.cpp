#include "IupacCoreInternal.h"
#include "BondStereoPerception.h"
#include "FusedRingOrientation.h"
#include "FusedRingDirectionDetector.h"
#include "BareFusedHydrocarbonNamer.h"
#include "PeripheralNumbering.h"
#include "NameAssembly.h"
#include "IupacIsotopeNamer.h"
#include "IupacVonBaeyerNamer.h"
#include "IupacSpiroPeripheralNamer.h"
#include "IupacRingClassifier.h"
#include "IupacFusionNamer.h"
#include "IupacSpecialtyFunctionalNamer.h"
#include "RetainedRingMatcher.h"
#include "indigo.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <cctype>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace iupac_core {

QString formatAlkoxycarbonylSubstituent(const QString &alkylName) {
    if (alkylName.isEmpty()) return QString();
    if (alkylName.endsWith("yl")) {
        QString s = alkylName;
        s.chop(2);
        return s + "oxycarbonyl";
    }
    if (alkylName.startsWith("(") && alkylName.endsWith(")")) {
        QString inner = alkylName.mid(1, alkylName.length() - 2);
        if (inner.endsWith("yl")) {
            inner.chop(2);
            return "(" + inner + "oxycarbonyl)";
        }
        return "[(" + inner + ")oxycarbonyl]";
    }
    return wrapCompoundSuffix(alkylName, "oxycarbonyl");
}

bool isSingleEnclosed(const QString &s) {
    if (s.length() < 2) return false;
    QChar open = s[0], close = s[s.length() - 1];
    if (!((open == '(' && close == ')') || (open == '[' && close == ']'))) return false;
    int depth = 0;
    for (int i = 0; i < s.length(); ++i) {
        QChar ch = s[i];
        if (ch == open) ++depth;
        else if (ch == close) {
            --depth;
            if (depth == 0 && i < s.length() - 1) return false;
        }
    }
    return depth == 0;
}

QString formatNSubstitutedAmideGroup(
    const QString &suffix,
    int nNode,
    int attachFromN,
    const std::set<int> &nextForbidden,
    SubstituentContext &ctx)
{
    const Graph &g = ctx.g;
    bool nInRing = false;
    for (const auto &r : ctx.allIndependentRings) {
        if (r.count(nNode)) { nInRing = true; break; }
    }
    if (nInRing) {
        QString ringSuffix;
        if (suffix == "carbamoyl") ringSuffix = "carbonyl";
        else if (suffix == "carbamothioyl") ringSuffix = "carbothioyl";
        else if (suffix == "carbamimidoyl") ringSuffix = "carbonimidoyl";
        else if (suffix == "hydrazinylidene") ringSuffix = "imino";
        else if (suffix == "sulfamoyl") ringSuffix = "sulfonyl";
        else if (suffix == "sulfinamoyl") ringSuffix = "sulfinyl";
        else return QString();

        QString ringSub = nameSubstituentSubtree(nNode, attachFromN, nextForbidden, ctx);
        if (ringSub.isEmpty()) return QString();
        bool alreadyWrapped = isSingleEnclosed(ringSub);
        if (ringSub.contains('[')) {
            return "(" + (alreadyWrapped ? ringSub : ("[" + ringSub + "]")) + ringSuffix + ")";
        }
        return "[" + (alreadyWrapped ? ringSub : ("(" + ringSub + ")")) + ringSuffix + "]";
    }
    std::vector<int> nSubs;
    for (int nei : g.nodes[nNode].neighbors) {
        if (nei != attachFromN && g.nodes[nei].atomicNumber > 1) nSubs.push_back(nei);
    }
    if (nSubs.empty()) return suffix;
    if (nSubs.size() > 2) return QString();

    std::set<int> nForbidden = nextForbidden;
    nForbidden.insert(nNode);
    std::vector<QString> subNames;
    for (int s : nSubs) {
        QString nm = nameSubstituentSubtree(s, nNode, nForbidden, ctx);
        if (nm.isEmpty()) return QString();
        subNames.push_back(nm);
    }
    if (subNames.size() == 1) {
        return "(" + subNames[0] + suffix + ")";
    }

    auto stripWrap = [](const QString &s) -> QString {
        if ((s.startsWith("(") && s.endsWith(")")) || (s.startsWith("[") && s.endsWith("]"))) {
            return s.mid(1, s.length() - 2);
        }
        return s;
    };
    QString clean1 = stripWrap(subNames[0]), clean2 = stripWrap(subNames[1]);
    if (clean1 == clean2) {
        bool needsWrap = subNames[0].startsWith("(") || subNames[0].startsWith("[");
        if (!needsWrap) {
            for (QChar c : clean1) {
                if (c.isDigit()) { needsWrap = true; break; }
            }
        }
        return "(" + (needsWrap ? ("bis(" + clean1 + ")") : ("di" + clean1)) + suffix + ")";
    }
    bool firstBefore = alphabetizationKey(clean1).toLower() < alphabetizationKey(clean2).toLower();
    QString a = firstBefore ? subNames[0] : subNames[1];
    QString b = firstBefore ? subNames[1] : subNames[0];
    QString bWrapped = isEntirelyBracketEnclosed(b) ? b : ("(" + b + ")");
    QString raw = a + bWrapped + suffix;
    if (raw.contains('{')) return "(" + raw + ")";
    if (raw.contains('[')) return "{" + raw + "}";
    if (raw.contains('(')) return "[" + raw + "]";
    return "(" + raw + ")";
}

bool isTerminalSulfonylAlkylCarbon(const Graph &g, int cRoot, int attachNode)
{
    if (cRoot < 0 || cRoot >= static_cast<int>(g.nodes.size()) || g.nodes[cRoot].atomicNumber != 6) {
        return false;
    }
    int nonAttachCarbonNeighbors = 0;
    for (int nei : g.nodes[cRoot].neighbors) {
        if (nei == attachNode) continue;
        if (g.nodes[nei].atomicNumber == 6) {
            ++nonAttachCarbonNeighbors;
            if (nonAttachCarbonNeighbors > 1) return false;
        }
    }
    return true;
}

QString tryNameSulfonamidoSubstituent(
    int nNode,
    int fromNode,
    const std::set<int> &nextForbidden,
    SubstituentContext &ctx)
{
    const Graph &g = ctx.g;
    if (nNode < 0 || g.nodes[nNode].atomicNumber != 7) return QString();
    std::vector<int> heavyNeis;
    for (int nei : g.nodes[nNode].neighbors) {
        if (nei != fromNode && g.nodes[nei].atomicNumber > 1) heavyNeis.push_back(nei);
    }
    if (heavyNeis.size() != 1) return QString();
    int sNode = heavyNeis[0];
    if (g.nodes[sNode].atomicNumber != 16) return QString();
    for (size_t k = 0; k < g.nodes[nNode].neighbors.size(); ++k) {
        if (g.nodes[nNode].neighbors[k] == sNode && g.nodes[nNode].bondOrders[k] != 1) return QString();
    }

    int dblO = 0, sglO = 0, sglC = 0, cRoot = -1;
    for (size_t k = 0; k < g.nodes[sNode].neighbors.size(); ++k) {
        int nei = g.nodes[sNode].neighbors[k];
        if (nei == nNode) continue;
        int ord = g.nodes[sNode].bondOrders[k];
        int nz = g.nodes[nei].atomicNumber;
        if (nz == 8 && ord == 2) dblO++;
        else if (nz == 8 && ord == 1) sglO++;
        else if (nz == 6 && ord == 1) { sglC++; cRoot = nei; }
    }
    if (sglO != 0 || sglC != 1 || cRoot == -1) return QString();
    QString suffix;
    if (dblO == 2 && g.nodes[sNode].neighbors.size() == 4) suffix = "sulfonamido";
    else if (dblO == 1 && g.nodes[sNode].neighbors.size() == 3) suffix = "sulfinamido";
    else return QString();

    QString alk = isTerminalSulfonylAlkylCarbon(g, cRoot, sNode)
        ? nameAcyclicChainParentWithSubstituents({g, {cRoot}, {cRoot}, {sNode}, {}, GroupType::NONE, -1, ctx.mol})
        : QString();
    if (!alk.isEmpty()) return alk + suffix;

    std::set<int> sForbidden = nextForbidden;
    sForbidden.insert(sNode);
    QString cName = nameSubstituentSubtree(cRoot, sNode, sForbidden, ctx);
    if (cName.isEmpty()) return QString();
    if (cName == "phenyl") return "benzene" + suffix;
    if (cName.startsWith("(") && cName.endsWith(")")) {
        QString inner = cName.mid(1, cName.length() - 2);
        if (inner.endsWith("phenyl")) {
            inner.chop(6);
            return "(" + inner + "benzene" + suffix + ")";
        }
    }
    return wrapCompoundSuffix(cName, suffix);
}

QString lookupSubtreeBondStereo(
    int u,
    int v,
    const SubstituentContext &ctx)
{
    if (u < 0 || v < 0) return QString();
    auto bKey = std::make_pair(std::min(u, v), std::max(u, v));
    if (ctx.branchBondStereo) {
        auto it = ctx.branchBondStereo->find(bKey);
        if (it != ctx.branchBondStereo->end()) {
            return QString(it->second);
        }
    }
    if (ctx.mol >= 0 && u < static_cast<int>(ctx.g.nodes.size()) &&
        v < static_cast<int>(ctx.g.nodes.size()) && molHasStereoOrCisTrans(ctx.mol)) {
        const auto raw = computeIndigoBondCIP(ctx.mol);
        auto iKey = std::make_pair(std::min(ctx.g.nodes[u].indigoIdx, ctx.g.nodes[v].indigoIdx),
                                   std::max(ctx.g.nodes[u].indigoIdx, ctx.g.nodes[v].indigoIdx));
        auto rIt = raw.find(iKey);
        if (rIt != raw.end()) {
            return QString(rIt->second);
        }
    }
    return QString();
}

QString prependDescriptorWithEnclosure(const QString &descriptor, const QString &name)
{
    if (descriptor.isEmpty() || name.isEmpty()) return name;
    QString inner = name;
    if ((inner.startsWith("(") && inner.endsWith(")")) ||
        (inner.startsWith("[") && inner.endsWith("]")) ||
        (inner.startsWith("{") && inner.endsWith("}"))) {
        inner = inner.mid(1, inner.length() - 2);
    }
    if (inner.contains('[') || inner.contains('{')) {
        return QString("{(%1)-%2}").arg(descriptor, inner);
    }
    return QString("[(%1)-%2]").arg(descriptor, inner);
}

QString nameDoubleBondedCarbonYlidene(
    int cImine,
    int fromAtom,
    const std::set<int> &forbiddenNodes,
    SubstituentContext &ctx)
{
    const Graph &g = ctx.g;
    if (cImine < 0 || fromAtom < 0 ||
        cImine >= static_cast<int>(g.nodes.size()) ||
        fromAtom >= static_cast<int>(g.nodes.size()) ||
        g.nodes[cImine].atomicNumber != 6) {
        return QString();
    }

    QString ylid;
    int nonHCount = 0;
    for (int nei : g.nodes[cImine].neighbors) {
        if (nei != fromAtom && g.nodes[nei].atomicNumber > 1) nonHCount++;
    }
    if (nonHCount == 0 && g.nodes[cImine].neighbors.size() == 1) {
        ylid = QStringLiteral("methylidene");
    } else {
        Graph gSingle = g;
        for (auto &gb : gSingle.bonds) {
            if ((gb.u == fromAtom && gb.v == cImine) || (gb.u == cImine && gb.v == fromAtom)) {
                gb.order = 1;
            }
        }
        for (size_t k = 0; k < gSingle.nodes[fromAtom].neighbors.size(); ++k) {
            if (gSingle.nodes[fromAtom].neighbors[k] == cImine) gSingle.nodes[fromAtom].bondOrders[k] = 1;
        }
        for (size_t k = 0; k < gSingle.nodes[cImine].neighbors.size(); ++k) {
            if (gSingle.nodes[cImine].neighbors[k] == fromAtom) gSingle.nodes[cImine].bondOrders[k] = 1;
        }
        gSingle.nodes[cImine].totalH += 1;

        SubstituentContext singleCtx{
            gSingle, ctx.mol, ctx.allIndependentRings, ctx.chalc,
            ctx.carbonSulfonamide, ctx.carbonSulfinamide,
            ctx.stereoByGraphId, ctx.ensureStereoFn, ctx.handledBranchStereoIds,
            ctx.branchBondStereo, ctx.handledBranchBonds,
            ctx.parentSystemNodes, ctx.outErr, false
        };
        std::set<int> localForbid = forbiddenNodes;
        localForbid.insert(fromAtom);
        QString base = nameSubstituentSubtree(cImine, fromAtom, localForbid, singleCtx);
        if (base.isEmpty() || !convertAttachPrefixByBondOrder(base, 2)) {
            return QString();
        }
        ylid = base;
    }

    QString ez = lookupSubtreeBondStereo(fromAtom, cImine, ctx);
    if (!ez.isEmpty()) {
        if (ctx.handledBranchBonds) {
            ctx.handledBranchBonds->insert(std::make_pair(std::min(fromAtom, cImine), std::max(fromAtom, cImine)));
        }
        ylid = prependDescriptorWithEnclosure(ez, ylid);
    }
    return ylid;
}

} // namespace iupac_core
