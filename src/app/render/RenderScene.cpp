// src/app/render/RenderScene.cpp
#include "RenderScene.h"
#include <QPainter>
#include <QPolygonF>
#include <QPainterPath>
#include <QStringList>
#include <QFontDatabase>
#include <QDebug>
#include <QFile>
#include <QImage>
#include <algorithm>
#include <cmath>
#include "molecule/RenderPrimitives.h"

namespace {
    // Constants for rendering
    const double kMmPerInch = 25.4;
    const double kPtsPerInch = 72.0;
    const double kDefaultDPI = 72.0;
    
    // Bond length constants (from chem-core.js)
    const double kStandardBondLength = 1.5;  // model units
    // Second line of a double bond, as on the canvas: StyleSheets.qml doubleBondSpacing over
    // baseBondLength (0.18 in every sheet but RSC), and 15% shorter at each end (MoleculeLayer.qml).
    const double kBondSpacing = 0.18;
    const double kDoubleBondShrink = 0.15;
    const double kBondLineWidth = 0.6;  // points
    
    // Atom rendering
    const double kSgroupPillRadius = 0.8;
    const double kRGroupCircleRadius = 0.7;
    
    // Arrow rendering
    const double kArrowheadSize = 0.5;
    const double kEquilibriumHeadSize = 0.4;  // 0.8 of a normal head, as on the canvas
    const double kArrowLineWidth = 0.6;
    const double kPlusSignSize = 0.6;

    // Head of an arrow that ends at `tip`: one wing, the tip, the other wing. The wings are pulled
    // back along the shaft, so nothing extends past the end point (matches MoleculeLayer.qml).
    // Filled heads draw it as a polygon, open heads as a line.
    QPolygonF arrowheadPolygon(const QPointF& tip, const QPointF& from, double size) {
        QPointF dir = tip - from;
        const double length = std::hypot(dir.x(), dir.y());
        if (length < 0.001) return {};
        dir /= length;
        const QPointF back = tip - dir * size;
        const QPointF wing = QPointF(-dir.y(), dir.x()) * (size * 0.6);
        return QPolygonF() << back + wing << tip << back - wing;
    }

    // Shaft of a straight arrow, cut back at each end so that it stops inside a filled head.
    // Null when the arrow is too short to leave a shaft.
    QLineF shortenedShaft(const QPointF& p1, const QPointF& p2, double cutStart, double cutEnd) {
        const QPointF d = p2 - p1;
        const double length = std::hypot(d.x(), d.y());
        if (length <= cutStart + cutEnd || length < 0.001) return QLineF();
        return QLineF(p1 + d * (cutStart / length), p2 - d * (cutEnd / length));
    }

    // Arrow kinds offered on the canvas; an empty mode means filled-triangle there too.
    bool isEquilibriumMode(const QString& mode) {
        return mode == QStringLiteral("equilibrium-FF") || mode == QStringLiteral("equilibrium-FH");
    }

    // Short crossbar of a retrosynthetic arrow, 25% along the shaft, perpendicular to it.
    QLineF retroCrossbar(const QPointF& p1, const QPointF& p2, double halfLen) {
        const QPointF d = p2 - p1;
        const double len = std::hypot(d.x(), d.y());
        if (len < 0.001) return QLineF();
        const QPointF perp(-d.y() / len, d.x() / len);
        const QPointF c = p1 + d * 0.25;
        return QLineF(c + perp * halfLen, c - perp * halfLen);
    }

    // Open V head stroked from wing to apex to wing.
    void drawOpenArrowhead(QPainter* painter, const QPointF& tip, const QPointF& from, double size) {
        const QPolygonF head = arrowheadPolygon(tip, from, size);
        if (head.size() != 3) return;
        painter->save();
        painter->setBrush(Qt::NoBrush);
        painter->drawPolyline(head);
        painter->restore();
    }
    
    // Bracket rendering
    const double kBracketPadding = 0.3;
    const double kBracketLineWidth = 0.6;

    // Wedge/hash stereo bond rendering. wedgeTaperRatio mirrors the live
    // canvas's own constant (MoleculeLayer.qml / StyleSheets.qml -- 0.139 is
    // the value shared by every built-in style sheet except RSC's 0.128) and
    // is a ratio of the bond's own length, so it is scale-invariant and
    // carries over to model-unit space unchanged. The live canvas instead
    // picks its hash count from a style-sheet pixel-spacing constant
    // calibrated for screen space at a given zoom; that constant has no
    // well-defined equivalent in model-unit export space, so a fixed count
    // is used here instead -- still a genuine tapered fan, just not
    // length-adaptive the way the live canvas's is.
    const double kWedgeTaperRatio = 0.139;
    const int kHashCount = 6;
    // Theme.wavyWaveSpacing and the usual StyleSheets wavyAmplitude, in points.
    const double kWavySpacingPt = 5.0;
    const double kWavyAmplitudePt = 1.44;

    // Mirrors LabelLayer.qml / MoleculeLayer.qml skeletal-formula convention:
    // plain uncharged/unlabelled skeletal carbons ("C") omit their element text
    // so C-C bonds meet cleanly at vertices instead of being hidden under "C",
    // and left-facing heteroatom groups (e.g. -OH, -NH2) place hydrogens on the left.
    QString effectiveAtomLabel(const AtomPrim& atom) {
        if (atom.isSgroup) return {};
        if (atom.element == QStringLiteral("C")
            && atom.label == QStringLiteral("C")
            && atom.charge == 0
            && atom.isotope <= 0
            && atom.radical <= 0
            && atom.explicitValence < 0
            && atom.attachmentPoints <= 0) {
            return {};
        }
        if (atom.hOnLeft && atom.implicitHCount > 0
            && !atom.isAtomList && !atom.isRGroup
            && atom.element != QStringLiteral("C")
            && atom.element != QStringLiteral("H")) {
            const QString hPart = (atom.implicitHCount == 1)
                ? QStringLiteral("H")
                : (QStringLiteral("H") + QString::number(atom.implicitHCount));
            if (atom.label == atom.element + hPart) {
                return hPart + atom.element;
            }
        }
        return atom.label;
    }

    // Middle of the text beside an arrow, as an offset in points from the middle of the arrow.
    // The text stays horizontal and moves sideways from the line, to the same side as on the
    // canvas, until its box clears the line by gapPt.
    QPointF arrowTextOffsetPt(const QPointF& p1, const QPointF& p2, const QSizeF& textPt, bool above) {
        const double gapPt = 2.0;
        const QPointF d = p2 - p1;
        const double length = std::hypot(d.x(), d.y());
        QPointF normal = length < 0.001 ? QPointF(0, -1) : QPointF(d.y() / length, -d.x() / length);
        if (!above) normal = -normal;
        return normal * (gapPt + std::abs(normal.x()) * textPt.width() / 2
                               + std::abs(normal.y()) * textPt.height() / 2);
    }

    // Direction from an atom to the middle of the widest gap between its bonds.
    QPointF widestGapDirection(QList<double> bondAngles) {
        const double pi = std::acos(-1.0);
        if (bondAngles.isEmpty()) return QPointF(std::cos(-pi / 4), std::sin(-pi / 4));
        std::sort(bondAngles.begin(), bondAngles.end());
        double best = -1.0, angle = 0.0;
        for (int i = 0; i < bondAngles.size(); ++i) {
            const double next = i + 1 < bondAngles.size() ? bondAngles[i + 1] : bondAngles[0] + 2 * pi;
            if (next - bondAngles[i] > best + 1e-6) { best = next - bondAngles[i]; angle = (next + bondAngles[i]) / 2; }
        }
        return QPointF(std::cos(angle), std::sin(angle));
    }
}

RenderScene::RenderScene(QObject* parent) 
    : QObject(parent)
    , m_modelToMmScale(5.08 / 1.5)  // Default: 1.5 model units = 5.08 mm
    , m_fontSubstituted(false)
    , m_regularFontMetrics(QFont())
    , m_boldFontMetrics(QFont())
    , m_mapFontMetrics(QFont())
{
}

RenderScene::~RenderScene() {
    clear();
}

bool RenderScene::build(const RenderPrimitives& prims,
                        const DrawingStyle& drawingStyle,
                        const PageSettings& pageSettings) {
    clear();
    
    m_prims = prims;
    m_drawingStyle = drawingStyle;
    m_pageSettings = pageSettings;
    m_modelToMmScale = drawingStyle.modelToMmScale;
    
    // Build model bounds from primitives
    if (prims.bbox.valid) {
        m_modelBounds = QRectF(
            prims.bbox.minX, prims.bbox.minY,
            prims.bbox.maxX - prims.bbox.minX,
            prims.bbox.maxY - prims.bbox.minY
        );
    } else {
        // Compute from atoms
        double minX = 0, minY = 0, maxX = 0, maxY = 0;
        bool first = true;
        for (const AtomPrim& atom : prims.atoms) {
            if (first) {
                minX = maxX = atom.x;
                minY = maxY = atom.y;
                first = false;
            } else {
                if (atom.x < minX) minX = atom.x;
                if (atom.x > maxX) maxX = atom.x;
                if (atom.y < minY) minY = atom.y;
                if (atom.y > maxY) maxY = atom.y;
            }
        }
        if (!first) {
            m_modelBounds = QRectF(minX, minY, maxX - minX, maxY - minY);
        }
    }
    
    // Set up fonts
    m_requestedFontFamily = drawingStyle.fontFamily;
    
    // Try to create the font
    m_regularFont = QFont(m_requestedFontFamily, drawingStyle.fontSize);
    m_boldFont = QFont(m_requestedFontFamily, drawingStyle.fontSize, QFont::Bold);
    m_mapFont = m_regularFont;
    m_mapFont.setPointSizeF(drawingStyle.fontSize * 0.7);
    
    // Check if font family was substituted
    QFontInfo regularInfo(m_regularFont);
    m_resolvedFontFamily = regularInfo.family();
    m_fontSubstituted = (m_requestedFontFamily != m_resolvedFontFamily);
    
    if (m_fontSubstituted) {
        m_fontWarnings.append(
            QStringLiteral("Font '%1' not available, using '%2'").arg(m_requestedFontFamily, m_resolvedFontFamily)
        );
    }
    
    // Measure on a 72 dpi device so metrics are in points.
    QImage pointDevice(1, 1, QImage::Format_ARGB32);
    pointDevice.setDotsPerMeterX(qRound(kPtsPerInch / 0.0254));
    pointDevice.setDotsPerMeterY(qRound(kPtsPerInch / 0.0254));
    m_regularFontMetrics = QFontMetricsF(m_regularFont, &pointDevice);
    m_boldFontMetrics = QFontMetricsF(m_boldFont, &pointDevice);
    m_mapFontMetrics = QFontMetricsF(m_mapFont, &pointDevice);

    // Expand bounds to cover every painted primitive, not just atom
    // positions -- an annotation, image, or bracket placed away from the
    // molecule (or an atom's own label, wider than a zero-size point) used
    // to be silently excluded and clipped in export. Requires fonts to
    // already be set up (measureText), so this runs after the block above.
    bool haveBounds = !m_prims.atoms.isEmpty() || prims.bbox.valid;
    auto includePoint = [&](double x, double y) {
        if (!haveBounds) {
            m_modelBounds = QRectF(x, y, 0, 0);
            haveBounds = true;
        } else {
            if (x < m_modelBounds.left()) m_modelBounds.setLeft(x);
            if (x > m_modelBounds.right()) m_modelBounds.setRight(x);
            if (y < m_modelBounds.top()) m_modelBounds.setTop(y);
            if (y > m_modelBounds.bottom()) m_modelBounds.setBottom(y);
        }
    };
    auto includeRect = [&](double x0, double y0, double x1, double y1) {
        includePoint(x0, y0);
        includePoint(x1, y1);
    };

    // Label boxes: points -> mm -> model units.
    const double ptToModelUnits = (m_modelToMmScale > 0.0)
        ? (kMmPerInch / kPtsPerInch) / m_modelToMmScale : 0.0;
    auto includeBox = [&](double cx, double cy, const QSizeF& sizePt) {
        const double hw = sizePt.width() * ptToModelUnits / 2.0;
        const double hh = sizePt.height() * ptToModelUnits / 2.0;
        includeRect(cx - hw, cy - hh, cx + hw, cy + hh);
    };
    for (const AtomPrim& atom : m_prims.atoms) {
        if (atom.isSgroup) continue;
        const QString visLabel = effectiveAtomLabel(atom);
        const double halfLabelPt = visLabel.isEmpty() ? 0.0 : measureText(visLabel).width() / 2;
        if (!visLabel.isEmpty())
            includeBox(atom.x, atom.y, measureText(visLabel));
        // Charge and isotope, placed above atom.y (-Y in Y-down canvas/model coordinates, matching paintAtoms).
        const double superY = atom.y - m_regularFontMetrics.ascent() / 2 * ptToModelUnits;
        if (atom.charge != 0) {
            const QSizeF sz = measureText(QString(std::abs(atom.charge), atom.charge > 0 ? '+' : '-'));
            includeBox(atom.x + (halfLabelPt + sz.width() / 2) * ptToModelUnits, superY, sz);
        }
        if (atom.isotope > 0) {
            const QSizeF sz = measureText(QString::number(atom.isotope));
            includeBox(atom.x - (halfLabelPt + sz.width() / 2) * ptToModelUnits, superY, sz);
        }
        if (atom.aam > 0) {
            const QPointF at = mapNumberOffsetPt(atom) * ptToModelUnits;
            includeBox(atom.x + at.x(), atom.y + at.y(),
                       m_mapFontMetrics.size(Qt::TextSingleLine, QString::number(atom.aam)));
        }
        if (atom.isRGroup) {
            const double radius = kRGroupCircleRadius * 0.5;
            includeRect(atom.x - radius, atom.y - radius, atom.x + radius, atom.y + radius);
        }
        if (atom.radical > 0 && ptToModelUnits > 0.0) {
            const double dotR = std::max(0.035, 1.5 * ptToModelUnits);
            const double dotY = atom.y - (m_regularFontMetrics.height() * 0.5 + 2.0) * ptToModelUnits - dotR;
            double halfSpan = dotR;
            if (atom.radical == 101 || atom.radical == 2) {
                halfSpan = dotR * 2.1;
            } else if (atom.radical != 102 && atom.radical != 1) {
                halfSpan = dotR * 3.0;
            }
            includeRect(atom.x - halfSpan, dotY - dotR, atom.x + halfSpan, dotY + dotR);
        }
    }
    for (const SgroupPrim& sg : m_prims.sgroups) {
        const QSizeF labelModel = measureText(sg.label) * ptToModelUnits;
        const double halfW = labelModel.width() * 0.5 + kSgroupPillRadius;
        const double halfH = std::max(labelModel.height() * 0.5, kSgroupPillRadius);
        includeRect(sg.x - halfW, sg.y - halfH, sg.x + halfW, sg.y + halfH);
    }
    for (const TextPrim& text : m_prims.texts) {
        // Left/top anchored, one line per '\n' at 1.25x the font size (matches LabelLayer.qml).
        const QStringList lines = text.content.split(QLatin1Char('\n'));
        double maxWidthPt = 0.0;
        // Measured with the face that paintTexts uses, so a wide italic line is not clipped.
        QFont italicFont = text.bold ? m_boldFont : m_regularFont;
        italicFont.setItalic(true);
        const QFontMetricsF italicMetrics(italicFont, &pointDevice);
        for (const QString& line : lines) {
            const double widthPt = text.italic ? italicMetrics.size(Qt::TextSingleLine, line).width()
                                               : measureText(line, text.bold).width();
            maxWidthPt = std::max(maxWidthPt, widthPt);
        }
        const double lineStepPt = m_regularFont.pointSizeF() * 1.25;
        const double heightPt = (lines.size() - 1) * lineStepPt + m_regularFontMetrics.height();
        // Extra 2 pt of width covers italic overhang.
        includeRect(text.x, text.y,
                    text.x + (maxWidthPt + 2.0) * ptToModelUnits,
                    text.y + heightPt * ptToModelUnits);
    }
    for (const ImagePrim& img : m_prims.images) {
        includeRect(img.x, img.y, img.x + img.w, img.y + img.h);
    }
    for (const BracketPrim& br : m_prims.brackets) {
        includeRect(br.minX - kBracketPadding, br.minY - kBracketPadding,
                    br.maxX + kBracketPadding, br.maxY + kBracketPadding);
    }
    for (const RxnArrowPrim& arrow : m_prims.rxnArrows) {
        includePoint(arrow.p1x, arrow.p1y);
        includePoint(arrow.p2x, arrow.p2y);
        // Arrowhead tip and wing vertices, plus outline stroke.
        const QPointF d(arrow.p2x - arrow.p1x, arrow.p2y - arrow.p1y);
        const double len = std::hypot(d.x(), d.y());
        const double halfStroke = kArrowLineWidth * ptToModelUnits / 2.0;
        const bool curved = arrow.mode == QStringLiteral("curved-mechanism") && arrow.hasCurvature;
        const bool equilibrium = isEquilibriumMode(arrow.mode);
        const QPointF p1(arrow.p1x, arrow.p1y);
        const QPointF p2(arrow.p2x, arrow.p2y);
        const QPointF ctrl(arrow.curvatureX, arrow.curvatureY);
        auto includeHead = [&](const QPointF& tipPt, const QPointF& fromPt) {
            for (const QPointF& vertex : arrowheadPolygon(tipPt, fromPt, kArrowheadSize)) {
                includeRect(vertex.x() - halfStroke, vertex.y() - halfStroke,
                            vertex.x() + halfStroke, vertex.y() + halfStroke);
            }
        };
        if (curved) {
            includeRect(ctrl.x() - halfStroke, ctrl.y() - halfStroke,
                        ctrl.x() + halfStroke, ctrl.y() + halfStroke);
            includeHead(p2, ctrl);
        }
        if (len > 1e-9) {
            if (!curved) includeHead(p2, p1);
            if (equilibrium) includeHead(p1, p2);
            if (arrow.mode == QStringLiteral("retrosynthetic")) {
                // A very short arrow has no crossbar; its null line would add (0,0).
                const QLineF bar = retroCrossbar(p1, p2, kArrowheadSize * 0.625);
                if (!bar.isNull()) {
                    includePoint(bar.x1(), bar.y1());
                    includePoint(bar.x2(), bar.y2());
                }
            }
        }
        const QPointF mid = (p1 + p2) / 2;
        auto includeText = [&](const QString& text, bool above) {
            if (text.isEmpty()) return;
            const QSizeF size = measureText(text);
            const QPointF at = mid + arrowTextOffsetPt(p1, p2, size, above) * ptToModelUnits;
            includeBox(at.x(), at.y(), size);
        };
        includeText(arrow.conditionsAbove, true);
        includeText(arrow.conditionsBelow, false);
    }
    for (const RxnPlusPrim& plus : m_prims.rxnPluses) {
        const double r = kPlusSignSize * 0.5 + kArrowLineWidth * ptToModelUnits * 0.5;
        includeRect(plus.x - r, plus.y - r, plus.x + r, plus.y + r);
    }
    for (const MultitailArrowPrim& ma : m_prims.multitailArrows) {
        includePoint(ma.headX, ma.headY);
        includePoint(ma.headX, ma.headY + ma.height);
        if (ma.headOffsetX != 0.0 || ma.headOffsetY != 0.0) {
            const double tipX = ma.headX + ma.headOffsetX;
            const double tipY = ma.headY + ma.headOffsetY;
            includePoint(tipX, tipY);
            const QPolygonF head = arrowheadPolygon(QPointF(tipX, tipY), QPointF(ma.headX, ma.headY),
                                                    kArrowheadSize);
            // The default bevel join stays within half a pen width of the vertices.
            const double halfStroke = kArrowLineWidth * ptToModelUnits / 2;
            for (const QPointF& vertex : head) {
                includeRect(vertex.x() - halfStroke, vertex.y() - halfStroke,
                            vertex.x() + halfStroke, vertex.y() + halfStroke);
            }
        }
        for (const QPointF& tail : ma.tails) {
            includePoint(tail.x(), tail.y());
            includePoint(ma.headX, tail.y());
        }
    }
    // Include stereo wedge/hash wide-end vertices and double/triple-bond offset lines
    // so tapered stereo bonds and outer multiple-bond strokes never clip at frame edges.
    for (const BondPrim& bond : m_prims.bonds) {
        const bool wavy = bond.stereo == 3 || bond.stereo == 4;
        if (bond.stereo != 1 && bond.stereo != 6 && !wavy && bond.type != 2 && bond.type != 3) continue;
        QPointF p0, p1;
        bool f0 = false, f1 = false;
        for (const AtomPrim& atom : m_prims.atoms) {
            if (atom.id == bond.begin && atom.isSgroup == bond.beginIsSgroup) { p0 = QPointF(atom.x, atom.y); f0 = true; }
            if (atom.id == bond.end && atom.isSgroup == bond.endIsSgroup)     { p1 = QPointF(atom.x, atom.y); f1 = true; }
        }
        if (!f0 || !f1) {
            for (const SgroupPrim& sg : m_prims.sgroups) {
                if (!f0 && bond.beginIsSgroup && sg.id == bond.begin) { p0 = QPointF(sg.x, sg.y); f0 = true; }
                if (!f1 && bond.endIsSgroup && sg.id == bond.end)     { p1 = QPointF(sg.x, sg.y); f1 = true; }
            }
        }
        if (!f0 || !f1) continue;

        if (bond.stereo == 1 || bond.stereo == 6) {
            const QPointF d = p1 - p0;
            const double len = std::hypot(d.x(), d.y());
            if (len > 1e-9) {
                const double w = kWedgeTaperRatio * len;
                const QPointF n(d.y() / len * w, -d.x() / len * w);
                includePoint(p1.x() + n.x(), p1.y() + n.y());
                includePoint(p1.x() - n.x(), p1.y() - n.y());
            }
        } else if (wavy) {
            // A quadratic curve reaches at most half of its control point's offset.
            const double amp = kWavyAmplitudePt * ptToModelUnits / 2.0;
            includeRect(std::min(p0.x(), p1.x()) - amp, std::min(p0.y(), p1.y()) - amp,
                        std::max(p0.x(), p1.x()) + amp, std::max(p0.y(), p1.y()) + amp);
        } else if (bond.type == 2) {
            QPointF offset = computeDoubleBondOffset(p0, p1, m_drawingStyle.bondLength);
            if (bond.hasRingCenter) {
                const QPointF mid = (p0 + p1) * 0.5;
                const QPointF toRing(bond.ringCenterX - mid.x(), bond.ringCenterY - mid.y());
                if (toRing.x() * offset.x() + toRing.y() * offset.y() < 0.0) {
                    offset = -offset;
                }
            }
            includePoint(p0.x() + offset.x(), p0.y() + offset.y());
            includePoint(p1.x() + offset.x(), p1.y() + offset.y());
        } else if (bond.type == 3) {
            const QPointF offset = computeDoubleBondOffset(p0, p1, m_drawingStyle.bondLength);
            includePoint(p0.x() + offset.x(), p0.y() + offset.y());
            includePoint(p1.x() + offset.x(), p1.y() + offset.y());
            includePoint(p0.x() - offset.x(), p0.y() - offset.y());
            includePoint(p1.x() - offset.x(), p1.y() - offset.y());
        }
    }

    for (const RGroupPrim& rg : m_prims.rgroups) {
        if (rg.range.isEmpty()) continue;
        double minX = std::numeric_limits<double>::max();
        double minY = std::numeric_limits<double>::max();
        for (const RGroupMemberPrim& member : rg.members) {
            for (AtomId atomId : member.atomIds) {
                for (const AtomPrim& atom : m_prims.atoms) {
                    if (atom.id == atomId && !atom.isSgroup) {
                        minX = std::min(minX, atom.x);
                        minY = std::min(minY, atom.y);
                    }
                }
            }
        }
        if (minX != std::numeric_limits<double>::max()) {
            const QString label = QStringLiteral("R") + QString::number(rg.number)
                                + QStringLiteral(" (") + rg.range + QStringLiteral(")");
            const QSizeF lblSize = measureText(label);
            const double wModel = lblSize.width() * ptToModelUnits;
            const double hModel = lblSize.height() * ptToModelUnits;
            includeRect(minX, minY - hModel * 2.0, minX + wModel, minY);
        }
    }

    // Pad slightly for stroke cap width so edge-aligned bonds/rings are not shaved by 1px.
    // QPen defaults to square caps, whose corners reach width * sqrt(2)/2 from the line end.
    if (haveBounds && ptToModelUnits > 0.0) {
        const double strokePad = (m_drawingStyle.lineWidth * 0.7071 + 0.25) * ptToModelUnits;
        m_modelBounds = m_modelBounds.marginsAdded(QMarginsF(strokePad, strokePad, strokePad, strokePad));
    }

    // A single atom, or atoms that are exactly collinear (e.g. a flat
    // horizontal 2-atom molecule), legitimately produce a zero-width and/or
    // zero-height bounds -- real geometry, not an error. But a degenerate
    // (zero-area) rect still allocates a degenerate (often zero-pixel)
    // export canvas despite there being real, visible content (the bond
    // line itself, line width, atom labels already accounted for above).
    // Pad by half the document's own bond length so every export has a
    // sane minimum extent.
    if (haveBounds) {
        const double minPad = m_drawingStyle.bondLength / 2.0;
        if (m_modelBounds.width() < minPad) {
            double cx = m_modelBounds.center().x();
            m_modelBounds.setLeft(cx - minPad / 2.0);
            m_modelBounds.setRight(cx + minPad / 2.0);
        }
        if (m_modelBounds.height() < minPad) {
            double cy = m_modelBounds.center().y();
            m_modelBounds.setTop(cy - minPad / 2.0);
            m_modelBounds.setBottom(cy + minPad / 2.0);
        }
    }

    return true;
}

QRectF RenderScene::mmBounds() const {
    return QRectF(
        m_modelBounds.left() * m_modelToMmScale,
        m_modelBounds.top() * m_modelToMmScale,
        m_modelBounds.width() * m_modelToMmScale,
        m_modelBounds.height() * m_modelToMmScale
    );
}

QRectF RenderScene::pxBounds(double dpi) const {
    const double mmToPx = dpi / kMmPerInch;
    QRectF mm = mmBounds();
    return QRectF(
        mm.left() * mmToPx,
        mm.top() * mmToPx,
        mm.width() * mmToPx,
        mm.height() * mmToPx
    );
}

void RenderScene::clear() {
    m_prims = RenderPrimitives();
    m_modelBounds = QRectF();
    m_requestedFontFamily.clear();
    m_resolvedFontFamily.clear();
    m_fontSubstituted = false;
    m_fontWarnings.clear();
}

void RenderScene::paint(QPainter* painter) const {
    if (!painter || !painter->isActive()) {
        return;
    }
    
    // Save painter state
    painter->save();
    
    // Set up coordinate system
    // Model coordinates are directly used, with scale applied
    // The caller is responsible for any additional transformations
    
    // Point-valued widths (DrawingStyle::lineWidth, kArrowLineWidth,
    // kBracketLineWidth, and the few hardcoded pen widths below) are stroke
    // widths in real points, NOT model units. The caller (Exporter) has
    // already scaled this painter's CTM by model-unit-to-device-unit before
    // calling paint(), so a raw point value handed straight to QPen would be
    // multiplied by that same scale again, inflating a 0.6pt stroke to
    // several points. ptToModel converts a point value into the painter's
    // current logical (model-unit) space so the CTM's scaling brings it back
    // to the correct absolute device width: points -> device units (via the
    // device's own DPI) -> model units (dividing by the CTM's own scale).
    const double ctmScale = qAbs(painter->worldTransform().m11());
    const double deviceDpi = painter->device()->logicalDpiX();
    const double unfittedCtm = m_modelToMmScale * (deviceDpi / kMmPerInch);
    const double fitScale = (unfittedCtm > 1e-9 && ctmScale > 0.0 && ctmScale < unfittedCtm - 1e-6)
        ? (ctmScale / unfittedCtm)
        : 1.0;
    const double ptToModel = (ctmScale > 1e-9)
        ? ((deviceDpi / kPtsPerInch) / ctmScale) * fitScale
        : 1.0;

    // Paint in the correct order (matching QML layering):
    // 1. Bonds (behind atoms)
    // 2. Rings
    // 3. Atoms
    // 4. Brackets
    // 5. R-group labels
    // 6. S-groups
    // 7. Text annotations
    // 8. Images
    // 9. Reaction arrows
    // 10. Reaction pluses
    // 11. Multitail arrows
    
    paintBonds(painter, ptToModel);
    paintRings(painter, ptToModel);
    paintAtoms(painter, ptToModel);
    paintBrackets(painter, ptToModel);
    paintRGroups(painter);
    paintSGroups(painter, ptToModel);
    paintTexts(painter);
    paintImages(painter, ptToModel);
    paintRxnArrows(painter, ptToModel);
    paintRxnPluses(painter, ptToModel);
    paintMultitailArrows(painter, ptToModel);
    
    // Restore painter state
    painter->restore();
}

void RenderScene::paintAtoms(QPainter* painter, double ptToModel) const {
    if (m_prims.atoms.isEmpty()) return;

    const double lineWidth = m_drawingStyle.lineWidth * ptToModel;
    const bool monochrome = m_drawingStyle.monochrome;
    
    for (const AtomPrim& atom : m_prims.atoms) {
        if (atom.isSgroup) {
            // S-group contracted atoms are handled in paintSGroups
            continue;
        }
        
        const QPointF pos(atom.x, atom.y);
        const QString visLabel = effectiveAtomLabel(atom);

        // Draw R-group circle behind R-group atom label so the label text remains legible
        if (atom.isRGroup) {
            painter->save();
            const QColor badgeColor = monochrome ? Qt::black : QColor(QStringLiteral("#7B68EE"));
            painter->setBrush(Qt::white);
            painter->setPen(QPen(badgeColor, lineWidth));
            const double radius = kRGroupCircleRadius * 0.5;
            painter->drawEllipse(pos, radius, radius);
            painter->restore();
        }

        // Draw atom label
        if (!visLabel.isEmpty()) {
            painter->save();
            QColor color = monochrome
                ? Qt::black
                : (atom.isRGroup ? QColor(QStringLiteral("#7B68EE"))
                                 : (!atom.color.isEmpty() ? QColor(atom.color) : Qt::black));
            painter->setPen(QPen(color, lineWidth));
            drawLabel(painter, m_regularFont, pos, visLabel, Qt::AlignHCenter | Qt::AlignVCenter);
            painter->restore();
        }

        // Charge and isotope sit at the label's upper corners.
        const double halfLabelPt = visLabel.isEmpty() ? 0.0 : measureText(visLabel).width() / 2;
        const double superPt = -m_regularFontMetrics.ascent() / 2;
        
        // Draw charge, isotope, radical markers
        if (atom.charge != 0) {
            // Draw charge marker
            painter->save();
            QString chargeStr;
            if (atom.charge > 0) {
                chargeStr = QString(atom.charge, '+');
            } else {
                chargeStr = QString(-atom.charge, '-');
            }
            drawLabel(painter, m_regularFont, pos, chargeStr, Qt::AlignLeft | Qt::AlignVCenter,
                      QPointF(halfLabelPt, superPt));
            painter->restore();
        }
        
        if (atom.isotope > 0) {
            // Draw isotope number
            painter->save();
            QString isoStr = QString::number(atom.isotope);
            drawLabel(painter, m_regularFont, pos, isoStr, Qt::AlignRight | Qt::AlignVCenter,
                      QPointF(-halfLabelPt, superPt));
            painter->restore();
        }

        if (atom.aam > 0) {
            // Atom-map number, small and beside the atom. R/S labels and attachment-point marks
            // are editing aids and are left out of an export.
            painter->save();
            painter->setPen(monochrome ? QColor(Qt::black) : QColor(QStringLiteral("#B7540A"))); // Theme.badgeAam
            drawLabel(painter, m_mapFont, pos, QString::number(atom.aam),
                      Qt::AlignHCenter | Qt::AlignVCenter, mapNumberOffsetPt(atom));
            painter->restore();
        }

        if (atom.radical > 0) {
            painter->save();
            const QColor rColor = monochrome ? Qt::black
                                             : (!atom.color.isEmpty() ? QColor(atom.color) : Qt::black);
            painter->setPen(Qt::NoPen);
            painter->setBrush(rColor);
            const double dotR = std::max(0.035, 1.5 * ptToModel);
            const double dotY = pos.y() - (m_regularFontMetrics.height() * 0.5 + 2.0) * ptToModel - dotR;
            if (atom.radical == 102 || atom.radical == 1) {
                painter->drawEllipse(QPointF(pos.x(), dotY), dotR, dotR);
            } else if (atom.radical == 101 || atom.radical == 2) {
                const double sep = dotR * 2.2;
                painter->drawEllipse(QPointF(pos.x() - sep * 0.5, dotY), dotR, dotR);
                painter->drawEllipse(QPointF(pos.x() + sep * 0.5, dotY), dotR, dotR);
            } else {
                const double sep = dotR * 4.0;
                painter->drawEllipse(QPointF(pos.x() - sep * 0.5, dotY), dotR, dotR);
                painter->drawEllipse(QPointF(pos.x() + sep * 0.5, dotY), dotR, dotR);
            }
            painter->restore();
        }
    }
}

QPointF RenderScene::mapNumberOffsetPt(const AtomPrim& atom) const {
    // The number goes into the widest gap between the bonds, where it touches neither of them.
    QList<double> angles;
    for (const BondPrim& bond : m_prims.bonds) {
        const bool begins = bond.begin == atom.id && !bond.beginIsSgroup;
        const bool ends = bond.end == atom.id && !bond.endIsSgroup;
        if (!begins && !ends) continue;
        const AtomId other = begins ? bond.end : bond.begin;
        const bool otherIsSgroup = begins ? bond.endIsSgroup : bond.beginIsSgroup;
        for (const AtomPrim& a : m_prims.atoms) {
            if (a.id == other && a.isSgroup == otherIsSgroup) {
                angles.append(std::atan2(a.y - atom.y, a.x - atom.x));
                break;
            }
        }
    }
    const QPointF dir = widestGapDirection(angles);
    const QSizeF number = m_mapFontMetrics.size(Qt::TextSingleLine, QString::number(atom.aam));
    const double gapPt = 2.0;

    // Half size of what is drawn at the atom itself, on the side the number goes to.
    const QString label = effectiveAtomLabel(atom);
    double halfW = label.isEmpty() ? 0.0 : measureText(label).width() / 2;
    double halfH = label.isEmpty() ? 0.0 : m_regularFontMetrics.ascent() / 2;
    if (atom.charge != 0 && dir.x() > 0.0 && dir.y() < 0.3) {
        halfW += measureText(QString(std::abs(atom.charge), atom.charge > 0 ? '+' : '-')).width();
        halfH = m_regularFontMetrics.ascent();
    }
    if (atom.isotope > 0 && dir.x() < 0.0 && dir.y() < 0.3) {
        halfW += measureText(QString::number(atom.isotope)).width();
        halfH = m_regularFontMetrics.ascent();
    }
    if (atom.radical > 0 && dir.y() < 0.0) halfH = m_regularFontMetrics.height() / 2 + 6.0; // dots above the label
    if (atom.isRGroup && m_modelToMmScale > 0.0) {
        const double radiusPt = kRGroupCircleRadius * 0.5 * m_modelToMmScale * kPtsPerInch / kMmPerInch;
        halfW = std::max(halfW, radiusPt);
        halfH = std::max(halfH, radiusPt);
    }
    if (halfW <= 0.0 && halfH <= 0.0) {
        return dir * (gapPt + std::abs(dir.x()) * number.width() / 2 + std::abs(dir.y()) * number.height() / 2);
    }
    // Move out until the box of the number clears the box of the label.
    const double alongX = (halfW + number.width() / 2 + gapPt) / std::max(1e-6, std::abs(dir.x()));
    const double alongY = (halfH + m_mapFontMetrics.ascent() / 2 + gapPt) / std::max(1e-6, std::abs(dir.y()));
    return dir * std::min(alongX, alongY);
}

void RenderScene::paintBonds(QPainter* painter, double ptToModel) const {
    if (m_prims.bonds.isEmpty()) return;

    const double lineWidth = m_drawingStyle.lineWidth * ptToModel;
    const bool monochrome = m_drawingStyle.monochrome;
    const double bondLength = m_drawingStyle.bondLength;
    
    for (const BondPrim& bond : m_prims.bonds) {
        // Get atom positions
        QPointF startPos, endPos;
        QString startLabel, endLabel;
        bool startFound = false, endFound = false;

        for (const AtomPrim& atom : m_prims.atoms) {
            if (atom.id == bond.begin && atom.isSgroup == bond.beginIsSgroup) {
                startPos = QPointF(atom.x, atom.y);
                startLabel = effectiveAtomLabel(atom);
                startFound = true;
            }
            if (atom.id == bond.end && atom.isSgroup == bond.endIsSgroup) {
                endPos = QPointF(atom.x, atom.y);
                endLabel = effectiveAtomLabel(atom);
                endFound = true;
            }
        }

        // Also check synthetic sgroup atoms
        if (!startFound || !endFound) {
            for (const SgroupPrim& sg : m_prims.sgroups) {
                if (!startFound && bond.beginIsSgroup && sg.id == bond.begin) {
                    startPos = QPointF(sg.x, sg.y);
                    startFound = true;
                }
                if (!endFound && bond.endIsSgroup && sg.id == bond.end) {
                    endPos = QPointF(sg.x, sg.y);
                    endFound = true;
                }
            }
        }
        
        if (!startFound || !endFound) continue;

        // Stop the bond at the edge of a label box so it does not cross the text.
        // Returns the fraction of the bond hidden under the label.
        const QPointF d = endPos - startPos;
        auto hidden = [&](const QString& label) {
            if (label.isEmpty()) return 0.0;
            const double padPt = 1.0;
            const double hw = (measureText(label).width() / 2 + padPt) * ptToModel;
            const double hh = (m_regularFontMetrics.ascent() / 2 + padPt) * ptToModel;
            const double tx = std::abs(d.x()) > 1e-9 ? hw / std::abs(d.x()) : 1e9;
            const double ty = std::abs(d.y()) > 1e-9 ? hh / std::abs(d.y()) : 1e9;
            return std::min(tx, ty);
        };
        const double t0 = hidden(startLabel);
        const double t1 = hidden(endLabel);
        if (t0 + t1 >= 1.0) continue;
        endPos = startPos + d * (1.0 - t1);
        startPos = startPos + d * t0;

        painter->save();

        // Determine bond color
        QColor color = monochrome ? Qt::black : Qt::black;

        if (bond.stereo == 1) {
            // Wedge bond (up): a filled triangle, narrow at the begin atom and
            // widening toward the end atom -- matches the live canvas's own
            // wedge geometry (MoleculeLayer.qml), not a thick solid line.
            QPointF d = endPos - startPos;
            double len = std::sqrt(d.x() * d.x() + d.y() * d.y());
            double w = kWedgeTaperRatio * len;
            QPointF n = (len > 1e-9) ? QPointF(d.y() / len * w, -d.x() / len * w) : QPointF();
            QPolygonF wedge;
            wedge << startPos << (endPos + n) << (endPos - n);
            painter->setPen(Qt::NoPen);
            painter->setBrush(color);
            painter->drawPolygon(wedge);
        } else if (bond.stereo == 6) {
            // Hash bond (down): a fan of perpendicular marks widening toward
            // the end atom -- matches the live canvas's own hash geometry,
            // not a thick dashed line.
            QPointF d = endPos - startPos;
            double len = std::sqrt(d.x() * d.x() + d.y() * d.y());
            double maxW = kWedgeTaperRatio * len;
            painter->setPen(QPen(color, lineWidth));
            for (int j = 1; j <= kHashCount; ++j) {
                double t = double(j) / kHashCount;
                QPointF c = startPos + d * t;
                double hw = t * maxW;
                QPointF hn = (len > 1e-9) ? QPointF(d.y() / len * hw, -d.x() / len * hw) : QPointF();
                painter->drawLine(c + hn, c - hn);
            }
        } else if (bond.stereo == 3 || bond.stereo == 4) {
            // Wavy bond (unspecified configuration): the same alternating curves as the live
            // canvas (MoleculeLayer.qml).
            const QPointF d = endPos - startPos;
            const double len = std::hypot(d.x(), d.y());
            const int waves = ptToModel > 0.0
                ? std::clamp(static_cast<int>(len / (kWavySpacingPt * ptToModel)), 2, 200) : 2;
            const double amp = kWavyAmplitudePt * ptToModel;
            const QPointF n = (len > 1e-9) ? QPointF(d.y() / len * amp, -d.x() / len * amp) : QPointF();
            QPainterPath path(startPos);
            for (int j = 0; j < waves; ++j) {
                path.quadTo(startPos + d * ((j + 0.5) / waves) + (j % 2 == 0 ? n : -n),
                            startPos + d * (double(j + 1) / waves));
            }
            painter->setPen(QPen(color, lineWidth));
            painter->setBrush(Qt::NoBrush);
            painter->drawPath(path);
        } else {
            // Plain, double, or triple bond: unchanged QPen-based line(s).
            QPen pen(color, lineWidth);
            painter->setPen(pen);
            painter->drawLine(startPos, endPos);

            if (bond.type == 2) {
                QPointF offset = computeDoubleBondOffset(startPos, endPos, bondLength);
                if (bond.hasRingCenter) {
                    const QPointF mid = (startPos + endPos) * 0.5;
                    const QPointF toRing(bond.ringCenterX - mid.x(), bond.ringCenterY - mid.y());
                    if (toRing.x() * offset.x() + toRing.y() * offset.y() < 0.0) {
                        offset = -offset;
                    }
                }
                const QPointF cut = (endPos - startPos) * kDoubleBondShrink;
                painter->drawLine(startPos + offset + cut, endPos + offset - cut);
            }
            if (bond.type == 3) {
                QPointF offset1 = computeDoubleBondOffset(startPos, endPos, bondLength);
                QPointF offset2 = -offset1;
                painter->drawLine(startPos + offset1, endPos + offset1);
                painter->drawLine(startPos + offset2, endPos + offset2);
            }
        }

        painter->restore();
    }
}

QPointF RenderScene::computeDoubleBondOffset(const QPointF& start, const QPointF& end, double bondLength) const {
    QPointF dir = end - start;
    double length = std::sqrt(dir.x() * dir.x() + dir.y() * dir.y());
    if (length < 0.001) return QPointF();
    
    // Normalize
    dir /= length;
    
    // Perpendicular direction (rotated 90 degrees)
    QPointF perp(-dir.y(), dir.x());
    
    // Scale by spacing
    return perp * kBondSpacing;
}

void RenderScene::paintRings(QPainter* painter, double ptToModel) const {
    if (m_prims.rings.isEmpty()) return;

    const double lineWidth = m_drawingStyle.lineWidth * ptToModel;
    const bool monochrome = m_drawingStyle.monochrome;
    
    for (const RingPrim& ring : m_prims.rings) {
        if (ring.hasBondType4) {
            // Draw inscribed aromatic ring circle (matching MoleculeLayer.qml's 0.65 * radius)
            painter->save();
            QColor color = monochrome ? Qt::black : Qt::black;
            painter->setPen(QPen(color, lineWidth));
            painter->setBrush(Qt::NoBrush);
            const double r = ring.radius * 0.65;
            painter->drawEllipse(QPointF(ring.x, ring.y), r, r);
            painter->restore();
        }
    }
}

void RenderScene::paintSGroups(QPainter* painter, double ptToModel) const {
    if (m_prims.sgroups.isEmpty()) return;
    
    const bool monochrome = m_drawingStyle.monochrome;
    
    for (const SgroupPrim& sg : m_prims.sgroups) {
        painter->save();
        
        // Draw sgroup pill
        QColor bgColor = QColor(200, 200, 200);  // Light gray
        QColor textColor = Qt::black;
        
        if (monochrome) {
            bgColor = Qt::black;
            textColor = Qt::white;
        }
        
        painter->setBrush(bgColor);
        painter->setPen(Qt::NoPen);
        
        // Calculate pill size based on label
        QSizeF labelSize = measureText(sg.label) * ptToModel;
        const double pillWidth = labelSize.width() + kSgroupPillRadius * 2;
        const double pillHeight = std::max(labelSize.height(), kSgroupPillRadius * 2);
        
        // Draw rounded rectangle (pill)
        QRectF pillRect(
            sg.x - pillWidth / 2,
            sg.y - pillHeight / 2,
            pillWidth,
            pillHeight
        );
        
        painter->drawRoundedRect(pillRect, kSgroupPillRadius, kSgroupPillRadius);
        
        // Draw label
        painter->setPen(QPen(textColor, 0.5 * ptToModel));
        drawLabel(painter, m_regularFont, QPointF(sg.x, sg.y), sg.label,
                  Qt::AlignHCenter | Qt::AlignVCenter);
        
        painter->restore();
    }
}

void RenderScene::paintTexts(QPainter* painter) const {
    if (m_prims.texts.isEmpty()) return;
    
    for (const TextPrim& text : m_prims.texts) {
        painter->save();
        
        QFont font = text.bold ? m_boldFont : m_regularFont;
        if (text.italic) {
            font.setItalic(true);
        }
        painter->setPen(Qt::black);
        // Left/top anchored like the canvas; lines are 1.25x the font size apart.
        const QStringList lines = text.content.split(QLatin1Char('\n'));
        const double lineStepPt = font.pointSizeF() * 1.25;
        for (int i = 0; i < lines.size(); ++i) {
            drawLabel(painter, font, QPointF(text.x, text.y), lines[i],
                      Qt::AlignLeft | Qt::AlignTop, QPointF(0, i * lineStepPt));
        }
        
        painter->restore();
    }
}

void RenderScene::paintImages(QPainter* painter, double ptToModel) const {
    if (m_prims.images.isEmpty()) return;

    for (const ImagePrim& image : m_prims.images) {
        const QRectF targetRect(image.x, image.y, image.w, image.h);
        QByteArray raw = image.bitmap;
        const int commaIdx = raw.indexOf(',');
        if (raw.startsWith("data:image/") && commaIdx >= 0) {
            raw = QByteArray::fromBase64(raw.mid(commaIdx + 1));
        } else if (!raw.isEmpty() && !raw.startsWith("\x89PNG") && !raw.startsWith("\xFF\xD8")) {
            const QByteArray maybeDecoded = QByteArray::fromBase64(raw);
            if (!maybeDecoded.isEmpty()) raw = maybeDecoded;
        }
        QImage decoded;
        if (!raw.isEmpty() && decoded.loadFromData(raw)) {
            painter->drawImage(targetRect, decoded);
        } else {
            painter->save();
            painter->setBrush(QColor(220, 220, 220));
            painter->setPen(QPen(Qt::gray, 0.5 * ptToModel));
            painter->drawRect(targetRect);
            painter->restore();
        }
    }
}

void RenderScene::paintRxnArrows(QPainter* painter, double ptToModel) const {
    if (m_prims.rxnArrows.isEmpty()) return;

    const double arrowheadSize = kArrowheadSize;
    const double lineWidth = kArrowLineWidth * ptToModel;
    
    for (const RxnArrowPrim& arrow : m_prims.rxnArrows) {
        QPointF p1(arrow.p1x, arrow.p1y);
        QPointF p2(arrow.p2x, arrow.p2y);
        
        painter->save();
        painter->setPen(QPen(Qt::black, lineWidth));
        painter->setBrush(Qt::black);
        
        // Same kinds as the canvas; an empty or unknown mode gets the default filled triangle.
        const QString& mode = arrow.mode;
        const bool curved = mode == QStringLiteral("curved-mechanism") && arrow.hasCurvature;
        const QPointF ctrl(arrow.curvatureX, arrow.curvatureY);

        // Draw line
        if (curved) {
            QPainterPath shaft(p1);
            shaft.quadTo(ctrl, p2);
            painter->setBrush(Qt::NoBrush);
            painter->drawPath(shaft);
            painter->setBrush(Qt::black);
        } else if (mode == QStringLiteral("curved-mechanism") || mode == QStringLiteral("open-angle")) {
            painter->drawLine(p1, p2);
        } else {
            // The shaft stops inside a filled head, so its square end does not show at the tip.
            const QLineF shaft = isEquilibriumMode(mode)
                ? shortenedShaft(p1, p2, arrowheadSize * 0.6, arrowheadSize * 0.6)
                : shortenedShaft(p1, p2, 0.0, arrowheadSize * 0.9);
            if (!shaft.isNull()) painter->drawLine(shaft);
        }

        // Draw arrowhead(s)
        if (mode == QStringLiteral("curved-mechanism") || mode == QStringLiteral("open-angle")) {
            drawOpenArrowhead(painter, p2, curved ? ctrl : p1, arrowheadSize);
        } else if (mode == QStringLiteral("equilibrium-FF")) {
            drawArrowhead(painter, p2, p1, kEquilibriumHeadSize);
            drawArrowhead(painter, p1, p2, kEquilibriumHeadSize);
        } else if (mode == QStringLiteral("equilibrium-FH")) {
            drawArrowhead(painter, p2, p1, arrowheadSize);
            drawOpenArrowhead(painter, p1, p2, kEquilibriumHeadSize);
        } else {
            drawArrowhead(painter, p2, p1, arrowheadSize);
            if (mode == QStringLiteral("retrosynthetic")) {
                const QLineF bar = retroCrossbar(p1, p2, arrowheadSize * 0.625);
                if (!bar.isNull()) painter->drawLine(bar);
            }
        }
        
        const QPointF mid = (p1 + p2) / 2;
        auto drawText = [&](const QString& text, bool above) {
            if (text.isEmpty()) return;
            drawLabel(painter, m_regularFont, mid, text, Qt::AlignHCenter | Qt::AlignVCenter,
                      arrowTextOffsetPt(p1, p2, measureText(text), above));
        };
        drawText(arrow.conditionsAbove, true);
        drawText(arrow.conditionsBelow, false);
        
        painter->restore();
    }
}

void RenderScene::paintRxnPluses(QPainter* painter, double ptToModel) const {
    if (m_prims.rxnPluses.isEmpty()) return;

    const double plusSize = kPlusSignSize;
    const double lineWidth = kArrowLineWidth * ptToModel;
    
    for (const RxnPlusPrim& plus : m_prims.rxnPluses) {
        QPointF center(plus.x, plus.y);
        double halfSize = plusSize / 2;
        
        painter->save();
        painter->setPen(QPen(Qt::black, lineWidth));
        
        // Draw plus sign
        painter->drawLine(
            center + QPointF(-halfSize, 0),
            center + QPointF(halfSize, 0)
        );
        painter->drawLine(
            center + QPointF(0, -halfSize),
            center + QPointF(0, halfSize)
        );
        
        painter->restore();
    }
}

void RenderScene::paintMultitailArrows(QPainter* painter, double ptToModel) const {
    if (m_prims.multitailArrows.isEmpty()) return;

    const double lineWidth = kArrowLineWidth * ptToModel;
    
    for (const MultitailArrowPrim& arrow : m_prims.multitailArrows) {
        const QPointF spineTop(arrow.headX, arrow.headY);
        const QPointF spineBot(arrow.headX, arrow.headY + arrow.height);
        
        painter->save();
        painter->setPen(QPen(Qt::black, lineWidth));
        painter->setBrush(Qt::black);
        
        // Vertical spine
        painter->drawLine(spineTop, spineBot);
        
        // Horizontal tails into spine
        for (const QPointF& tail : arrow.tails) {
            painter->drawLine(tail, QPointF(arrow.headX, tail.y()));
        }

        // Arrow shaft + filled arrowhead from spine top to head offset
        if (arrow.headOffsetX != 0.0 || arrow.headOffsetY != 0.0) {
            const QPointF headTip(arrow.headX + arrow.headOffsetX, arrow.headY + arrow.headOffsetY);
            painter->drawLine(spineTop, headTip);
            drawArrowhead(painter, headTip, spineTop, kArrowheadSize);
        }
        
        painter->restore();
    }
}

void RenderScene::paintBrackets(QPainter* painter, double ptToModel) const {
    if (m_prims.brackets.isEmpty()) return;

    const double lineWidth = kBracketLineWidth * ptToModel;
    const double padding = kBracketPadding;
    
    for (const BracketPrim& bracket : m_prims.brackets) {
        QRectF rect(bracket.minX, bracket.minY, bracket.maxX - bracket.minX, bracket.maxY - bracket.minY);
        rect = rect.marginsAdded(QMarginsF(padding, padding, padding, padding));
        const double arm = std::min(0.3, std::max(0.1, rect.width() * 0.15));
        
        painter->save();
        painter->setPen(QPen(Qt::black, lineWidth));
        painter->setBrush(Qt::NoBrush);
        
        // Left square bracket '['
        painter->drawLine(QPointF(rect.left() + arm, rect.top()), QPointF(rect.left(), rect.top()));
        painter->drawLine(QPointF(rect.left(), rect.top()), QPointF(rect.left(), rect.bottom()));
        painter->drawLine(QPointF(rect.left(), rect.bottom()), QPointF(rect.left() + arm, rect.bottom()));

        // Right square bracket ']'
        painter->drawLine(QPointF(rect.right() - arm, rect.top()), QPointF(rect.right(), rect.top()));
        painter->drawLine(QPointF(rect.right(), rect.top()), QPointF(rect.right(), rect.bottom()));
        painter->drawLine(QPointF(rect.right(), rect.bottom()), QPointF(rect.right() - arm, rect.bottom()));
        
        painter->restore();
    }
}

void RenderScene::paintRGroups(QPainter* painter) const {
    if (m_prims.rgroups.isEmpty()) return;

    for (const RGroupPrim& rg : m_prims.rgroups) {
        // Brackets are drawn in paintBrackets; here only the label's anchor is needed.
        double minX = std::numeric_limits<double>::max();
        double minY = std::numeric_limits<double>::max();
        for (const RGroupMemberPrim& member : rg.members) {
            for (AtomId atomId : member.atomIds) {
                for (const AtomPrim& atom : m_prims.atoms) {
                    if (atom.id == atomId && !atom.isSgroup) {
                        minX = std::min(minX, atom.x);
                        minY = std::min(minY, atom.y);
                    }
                }
            }
        }

        // Label goes above the top-left (minX, minY in +Y-down coordinates) of the member atoms.
        if (!rg.range.isEmpty() && minX != std::numeric_limits<double>::max()) {
            QString label = QStringLiteral("R") + QString::number(rg.number)
                          + QStringLiteral(" (") + rg.range + QStringLiteral(")");
            painter->save();
            painter->setPen(Qt::black);
            drawLabel(painter, m_regularFont, QPointF(minX, minY), label,
                      Qt::AlignLeft | Qt::AlignBottom, QPointF(0, -m_regularFontMetrics.height()));
            painter->restore();
        }
    }
}

void RenderScene::drawArrowhead(QPainter* painter, const QPointF& tip, const QPointF& from, double size) const {
    const QPolygonF triangle = arrowheadPolygon(tip, from, size);
    if (!triangle.isEmpty()) painter->drawPolygon(triangle);
}

void RenderScene::drawLabel(QPainter* painter, const QFont& font, const QPointF& modelPos,
                            const QString& text, Qt::Alignment align,
                            const QPointF& offsetPt) const {
    // Fonts are in points, so draw in device space instead of the scaled, y-flipped model space.
    // If the caller shrunk the CTM below 1:1 physical scale (e.g. PdfExporter fitFactor < 1 on
    // >5080 mm drawings), scale glyph size and point offsets by the same fitScale.
    const double ctmScale = qAbs(painter->worldTransform().m11());
    const double unfittedCtm = m_modelToMmScale * (painter->device()->logicalDpiX() / kMmPerInch);
    const double fitScale = (unfittedCtm > 1e-9 && ctmScale > 0.0 && ctmScale < unfittedCtm - 1e-6)
        ? (ctmScale / unfittedCtm)
        : 1.0;
    const double ptToDevice = painter->device()->logicalDpiY() / kPtsPerInch;
    const QPointF anchor = painter->worldTransform().map(modelPos) + offsetPt * (ptToDevice * fitScale);
    const QFontMetricsF fm(font, painter->device());

    double dx = 0.0;
    if (align & Qt::AlignHCenter) dx -= fm.horizontalAdvance(text) / 2;
    else if (align & Qt::AlignRight) dx -= fm.horizontalAdvance(text);

    double dy = 0.0;
    if (align & Qt::AlignVCenter) dy += (fm.ascent() - fm.descent()) / 2;
    else if (align & Qt::AlignTop) dy += fm.ascent();
    else if (align & Qt::AlignBottom) dy -= fm.descent();

    painter->save();
    painter->resetTransform();
    painter->translate(anchor);
    if (fitScale < 1.0) {
        painter->scale(fitScale, fitScale);
    }
    painter->setFont(font);
    painter->drawText(QPointF(dx, dy), text);
    painter->restore();
}

QSizeF RenderScene::measureText(const QString& text, bool bold) const {
    const QFontMetricsF& metrics = bold ? m_boldFontMetrics : m_regularFontMetrics;
    return metrics.size(Qt::TextSingleLine, text);
}
