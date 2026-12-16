#include "NameAssembly.h"
#include <QRegularExpression>
#include <QStringList>
#include <algorithm>
#include <map>
#include <utility>
#include <vector>

// Chain length root prefixes C1..C100 (IUPAC P-21.2.1 / P-14.2.1)
QString chainRoot(int len) {
    static const QString roots[] = {
        "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec",
        "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec",
        "octadec", "nonadec", "icos"
    };
    if (len >= 1 && len <= 20) return roots[len];
    if (len == 21) return "henicos";
    if (len >= 22 && len <= 99) {
        static const QString units[] = {
            "", "hen", "do", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona"
        };
        static const QString tens[] = {
            "", "", "cos", "triacont", "tetracont", "pentacont", "hexacont", "heptacont", "octacont", "nonacont"
        };
        int u = len % 10;
        int t = len / 10;
        return units[u] + tens[t];
    }
    if (len == 100) return "hect";
    return "";
}

// Multiplying prefixes (2..100, IUPAC P-14.2.1)
QString multiPrefix(int count) {
    static const QString prefixes[] = {
        "", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca",
        "undeca", "dodeca", "trideca", "tetradeca", "pentadeca", "hexadeca", "heptadeca",
        "octadeca", "nonadeca", "icosa"
    };
    if (count >= 2 && count <= 20) return prefixes[count];
    if (count >= 21 && count <= 100) {
        QString root = chainRoot(count);
        return root.isEmpty() ? "" : (root + "a");
    }
    return "";
}

// Helper: check if character is a vowel
bool isVowel(QChar c) {
    c = c.toLower();
    return (c == 'a' || c == 'e' || c == 'i' || c == 'o' || c == 'u');
}

// Alphabetization key for substituent-citation sorting and numbering-tiebreak scoring.
// Strips wrapping brackets a substituent name may carry (from compound-substituent or
// stereo-prefix wrapping), then a leading stereo-descriptor parenthetical like "(1R)-", then
// a leading locant-digit(s)-hyphen sequence like "1-", down to the true alphabetic root --
// e.g. "[(1R)-1-chloroethyl]" -> "chloroethyl". Plain names like "bromo" pass through
// unchanged.
QString alphabetizationKey(const QString &pName) {
    QString s = pName;
    auto matchingClose = [](const QString &str, int pos) -> int {
        if (pos < 0 || pos >= str.length()) return -1;
        const QChar o = str[pos];
        if (o != '(' && o != '[' && o != '{') return -1;
        const QChar expectedClose = (o == '(') ? QChar(')') : ((o == '[') ? QChar(']') : QChar('}'));
        int depth = 0;
        for (int k = pos; k < str.length(); ++k) {
            const QChar c = str[k];
            if (c == '(' || c == '[' || c == '{') depth++;
            else if (c == ')' || c == ']' || c == '}') {
                depth--;
                if (depth == 0) return (c == expectedClose) ? k : -1;
            }
        }
        return -1;
    };
    auto stripLeadingLocant = [](QString &str) -> bool {
        int i = 0;
        while (i < str.length() &&
               (str[i].isDigit() || str[i] == ',' ||
                (i > 0 && str[i - 1].isDigit() && str[i] >= 'a' && str[i] <= 'z'))) {
            i++;
        }
        if (i > 0 && i < str.length() && str[i] == '-') {
            str = str.mid(i + 1);
            return true;
        }
        return false;
    };
    if (s.startsWith('{')) {
        const int mc = matchingClose(s, 0);
        s = (mc == s.length() - 1) ? s.mid(1, s.length() - 2) : s.mid(1);
        bool changed = true;
        while (changed && !s.isEmpty()) {
            changed = false;
            if (s.startsWith('(') || s.startsWith('[') || s.startsWith('{')) {
                if (s.startsWith('(')) {
                    const int cp = s.indexOf(')');
                    if (cp != -1 && cp + 1 < s.length() && s[cp + 1] == '-') {
                        s = s.mid(cp + 2);
                        changed = true;
                        continue;
                    }
                }
                s = s.mid(1);
                changed = true;
                continue;
            }
            if (stripLeadingLocant(s)) changed = true;
        }
        return s;
    }
    const int mc = matchingClose(s, 0);
    if ((s.startsWith('(') || s.startsWith('[')) && mc == s.length() - 1) {
        s = s.mid(1, s.length() - 2);
    } else if (s.startsWith('[')) {
        s = s.mid(1);
    } else if (s.startsWith('(')) {
        const bool isStereoPrefix = (mc != -1 && mc + 1 < s.length() && s[mc + 1] == '-');
        if (!isStereoPrefix) s = s.mid(1);
    }
    if (s.startsWith('(')) {
        const int cp = s.indexOf(')');
        if (cp != -1 && cp + 1 < s.length() && s[cp + 1] == '-') {
            s = s.mid(cp + 2);
        }
    }
    stripLeadingLocant(s);
    return s;
}


bool hasBalancedDelimiters(const QString &s) {
    QString stack;
    for (QChar ch : s) {
        if (ch == '(' || ch == '[' || ch == '{') {
            stack.append(ch);
        } else if (ch == ')' || ch == ']' || ch == '}') {
            if (stack.isEmpty()) return false;
            QChar top = stack.back();
            if ((ch == ')' && top != '(') || (ch == ']' && top != '[') || (ch == '}' && top != '{')) {
                return false;
            }
            stack.chop(1);
        }
    }
    return stack.isEmpty();
}

QString upgradeNestedDelimiters(const QString &inner) {
    // Re-normalize enclosure hierarchy inside a newly wrapped sub-expression if needed:
    // keep simple outer wrapping clean without breaking existing well-formed strings.
    return inner;
}

QString wrapComplexTokenForInsertion(const QString &tok) {
    if (!tok.contains('-') && !tok.contains('(') && !tok.contains('[') && !tok.contains('{') && !tok.contains(',')) {
        return tok;
    }
    if (tok.length() >= 2) {
        auto isFullOuter = [&](QChar o, QChar c) {
            if (tok.front() != o || tok.back() != c) return false;
            int d = 0;
            for (int i = 0; i < tok.length(); ++i) {
                if (tok[i] == '(' || tok[i] == '[' || tok[i] == '{') d++;
                else if (tok[i] == ')' || tok[i] == ']' || tok[i] == '}') {
                    d--;
                    if (d == 0 && i < tok.length() - 1) return false;
                }
            }
            return d == 0;
        };
        if (isFullOuter('(', ')') || isFullOuter('[', ']') || isFullOuter('{', '}')) return tok;
    }
    if (tok.contains('[')) return "{" + tok + "}";
    if (tok.contains('(')) return "[" + tok + "]";
    return "(" + tok + ")";
}


QString multPrefixForCount(int k) {
    switch (k) {
        case 1: return QString();
        case 2: return QStringLiteral("di");
        case 3: return QStringLiteral("tri");
        case 4: return QStringLiteral("tetra");
        case 5: return QStringLiteral("penta");
        case 6: return QStringLiteral("hexa");
        case 7: return QStringLiteral("hepta");
        case 8: return QStringLiteral("octa");
        default: return QString();
    }
}


QString insertSubstituentSortedInSpan(const QString &baseName,
                                                int spanStart,
                                                int spanEnd,
                                                const QString &newLocSubTok,
                                                const QString &removeExactTok,
                                                const QString &extraReplaceTok) {
    if (spanStart < 0 || spanEnd < spanStart || spanEnd > baseName.length()) return QString();
    const QString span = baseName.mid(spanStart, spanEnd - spanStart);
    std::vector<QString> tokens;
    int i = 0;
    while (i < span.length()) {
        int j = i;
        int brDepth = 0;
        // Advance past locant- prefix
        while (j < span.length() && span[j] != '-') {
            j++;
        }
        if (j < span.length() && span[j] == '-') j++;
        while (j < span.length()) {
            QChar c = span[j];
            if (c == '(' || c == '[' || c == '{') brDepth++;
            else if (c == ')' || c == ']' || c == '}') brDepth = std::max(0, brDepth - 1);
            else if (c == '-' && brDepth == 0) {
                break;
            }
            j++;
        }
        QString tok = span.mid(i, j - i);
        if (!tok.isEmpty()) tokens.push_back(tok);
        i = (j < span.length() && span[j] == '-') ? (j + 1) : j;
    }

    if (!removeExactTok.isEmpty()) {
        auto it = std::find(tokens.begin(), tokens.end(), removeExactTok);
        if (it == tokens.end()) return QString();
        tokens.erase(it);
    }
    if (!newLocSubTok.isEmpty()) tokens.push_back(newLocSubTok);
    if (!extraReplaceTok.isEmpty()) tokens.push_back(extraReplaceTok);

    std::sort(tokens.begin(), tokens.end(), [](const QString &a, const QString &b) {
        auto subSortKey = [](const QString &tok) -> QString {
            QString s = tok;
            static const QRegularExpression reLeadLoc(QStringLiteral(
                "^((?:\\d+[a-z]?|N\\d*)(?:,(?:\\d+[a-z]?|N\\d*))*)\\-"));
            auto lm = reLeadLoc.match(s);
            bool multiLoc = false;
            if (lm.hasMatch()) {
                multiLoc = lm.captured(1).contains(',');
                s = s.mid(lm.capturedLength());
            }
            if (multiLoc) {
                static const QRegularExpression reMult(QStringLiteral(
                    "^(?:di|bis|tris|tetrakis|pentakis|hexakis|tri|tetra|penta|hexa|hepta|octa)"));
                auto mm = reMult.match(s);
                if (mm.hasMatch()) s = s.mid(mm.capturedLength());
            }
            return alphabetizationKey(alphabetizationKey(s)).toLower();
        };
        const QString ka = subSortKey(a);
        const QString kb = subSortKey(b);
        if (ka != kb) return ka < kb;
        return a < b;
    });

    const bool needTrailDash = (spanEnd < baseName.length() &&
                                !baseName[spanEnd].isLetter() &&
                                baseName[spanEnd] != '-' &&
                                baseName[spanEnd] != ')' &&
                                baseName[spanEnd] != ']' &&
                                baseName[spanEnd] != '}' &&
                                baseName[spanEnd] != ' ');
    QString rebuilt = tokens.empty()
                          ? QString()
                          : (QStringList(tokens.begin(), tokens.end()).join('-') + (needTrailDash ? QStringLiteral("-") : QString()));
    return baseName.left(spanStart) + rebuilt + baseName.mid(spanEnd);
}


QString replaceAndUpgradeEnclosingBrackets(const QString &src,
                                                    int repStart,
                                                    int repLen,
                                                    const QString &replacement) {
    QString work = src;
    work.replace(repStart, repLen, replacement);
    if (!replacement.contains('(')) {
        return hasBalancedDelimiters(work) ? work : QString();
    }
    // Walk outward from repStart: if immediately enclosed by (...), upgrade that pair to [...];
    // if that creates [...] inside [...], upgrade the enclosing [...] to {...}.
    std::vector<int> openStack;
    std::vector<std::pair<int, int>> enclosingPairs;
    for (int i = 0; i < work.length(); ++i) {
        QChar c = work[i];
        if (c == '(' || c == '[' || c == '{') {
            openStack.push_back(i);
        } else if (c == ')' || c == ']' || c == '}') {
            if (openStack.empty()) return QString();
            int op = openStack.back();
            openStack.pop_back();
            if (op < repStart && i >= repStart + replacement.length()) {
                enclosingPairs.emplace_back(op, i);
            }
        }
    }
    if (!openStack.empty()) return QString();

    for (const auto &pr : enclosingPairs) {
        const int op = pr.first;
        const int cl = pr.second;
        if (work[op] == '(' && work[cl] == ')') {
            bool hasInnerParen = false;
            for (int k = op + 1; k < cl; ++k) {
                if (work[k] == '(' || work[k] == ')') { hasInnerParen = true; break; }
            }
            if (hasInnerParen) {
                work[op] = '[';
                work[cl] = ']';
            }
        } else if (work[op] == '[' && work[cl] == ']') {
            bool hasInnerBracket = false;
            for (int k = op + 1; k < cl; ++k) {
                if (work[k] == '[' || work[k] == ']') { hasInnerBracket = true; break; }
            }
            if (hasInnerBracket) {
                work[op] = '{';
                work[cl] = '}';
            }
        }
    }
    return hasBalancedDelimiters(work) ? work : QString();
}

// P-14.4(j): Group substituents by alphabetical sort key and collect ascending locants
// so lowest-locant comparison resolves ties beyond the single first substituent.
std::vector<std::pair<std::pair<QString, QString>, std::vector<int>>>
buildAlphabeticalLocantKey(const std::vector<std::pair<QString, int>> &named) {
    std::map<std::pair<QString, QString>, std::vector<int>> grouped;
    for (const auto &ns : named) {
        grouped[{alphabetizationKey(ns.first).toLower(), ns.first}].push_back(ns.second);
    }
    std::vector<std::pair<std::pair<QString, QString>, std::vector<int>>> out;
    out.reserve(grouped.size());
    for (auto &kv : grouped) {
        std::sort(kv.second.begin(), kv.second.end());
        out.push_back(std::move(kv));
    }
    return out;
}

std::vector<std::pair<QString, std::vector<int>>>
buildConstitutionalAlphabeticalLocantKey(const std::vector<std::pair<QString, int>> &named) {
    std::map<QString, std::vector<int>> grouped;
    for (const auto &ns : named) {
        grouped[alphabetizationKey(ns.first).toLower()].push_back(ns.second);
    }
    std::vector<std::pair<QString, std::vector<int>>> out;
    out.reserve(grouped.size());
    for (auto &kv : grouped) {
        std::sort(kv.second.begin(), kv.second.end());
        out.push_back(std::move(kv));
    }
    return out;
}

int stereoDescriptorRank(QChar ch) {
    if (ch == QChar('R')) return 0;
    if (ch == QChar('S')) return 1;
    if (ch == QChar('r')) return 2;
    if (ch == QChar('s')) return 3;
    return 4;
}

std::vector<std::pair<int, int>>
buildAtomListStereoKey(const std::vector<int> &atoms, const std::map<int, QChar> &stereoByGraphId) {
    std::vector<std::pair<int, int>> out;
    if (stereoByGraphId.empty()) return out;
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        auto it = stereoByGraphId.find(atoms[i]);
        if (it != stereoByGraphId.end()) {
            out.push_back({i + 1, stereoDescriptorRank(it->second)});
        }
    }
    return out;
}

bool locantLess(const QString &a, const QString &b) {
    int numA = 0, numB = 0;
    int i = 0, j = 0;
    while (i < a.length() && a[i].isDigit()) numA = numA * 10 + (a[i++].toLatin1() - '0');
    while (j < b.length() && b[j].isDigit()) numB = numB * 10 + (b[j++].toLatin1() - '0');
    if (numA != numB) return numA < numB;
    return a.mid(i) < b.mid(j);
}

bool isEntirelyBracketEnclosed(const QString &s) {
    if (s.size() < 2) return false;
    static const QString kOpens = QStringLiteral("([{");
    static const QString kCloses = QStringLiteral(")]}");
    const int topKind = kOpens.indexOf(s.front());
    if (topKind < 0 || s.back() != kCloses[topKind]) return false;
    int depth = 0;
    for (int i = 0; i < s.size(); ++i) {
        const QChar c = s[i];
        if (kOpens.contains(c)) {
            ++depth;
        } else if (kCloses.contains(c)) {
            --depth;
            if (depth <= 0 && i < s.size() - 1) return false;
        }
    }
    return depth == 0;
}

QString joinLocantsAndSubstituent(const QStringList &locStrs, const QString &pName) {
    QString base = locStrs.join(",") + "-";
    if (locStrs.size() <= 1) return base + pName;
    if (pName.contains('(') || pName.contains('[') || pName.contains('-')) {
        QString mult = multiPrefix(locStrs.size());
        if (locStrs.size() == 2) mult = "bis";
        else if (locStrs.size() == 3) mult = "tris";
        else if (locStrs.size() == 4) mult = "tetrakis";
        else if (locStrs.size() == 5) mult = "pentakis";
        else if (locStrs.size() == 6) mult = "hexakis";
        QString wrapped = isEntirelyBracketEnclosed(pName) ? pName : ("(" + pName + ")");
        return base + mult + wrapped;
    }
    return base + multiPrefix(locStrs.size()) + pName;
}
