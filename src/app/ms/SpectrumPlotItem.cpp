#include "SpectrumPlotItem.h"

#include <QFontMetricsF>
#include <QHoverEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QPolygonF>
#include <QWheelEvent>
#include <algorithm>
#include <cmath>

namespace {

double niceTickStep(double span, int targetTicks) {
    if (span <= 0.0 || !std::isfinite(span)) return 1.0;
    const double raw = span / std::max(1, targetTicks);
    const double mag = std::pow(10.0, std::floor(std::log10(raw)));
    const double norm = raw / mag;
    double mult = 1.0;
    if (norm >= 5.0) mult = 5.0;
    else if (norm >= 2.0) mult = 2.0;
    return mult * mag;
}

} // namespace

SpectrumPlotItem::SpectrumPlotItem(QQuickItem* parent)
    : QQuickPaintedItem(parent) {
    setAntialiasing(true);
    setAcceptedMouseButtons(Qt::LeftButton | Qt::RightButton | Qt::MiddleButton);
    setAcceptHoverEvents(true);
}

void SpectrumPlotItem::setSpectrum(std::shared_ptr<const ms::MSSpectrum> spectrum) {
    m_spectrum = std::move(spectrum);
    m_sortedPeaks.clear();
    m_selectedPeakId = -1;
    m_hoveredPeakId = -1;
    m_dragMode = DragMode::None;

    if (m_spectrum && !m_spectrum->peaks.empty()) {
        m_sortedPeaks = m_spectrum->peaks;
        if (!std::is_sorted(m_sortedPeaks.begin(), m_sortedPeaks.end(),
                            [](const ms::MSPeak& a, const ms::MSPeak& b) { return a.mz < b.mz; })) {
            std::sort(m_sortedPeaks.begin(), m_sortedPeaks.end(),
                      [](const ms::MSPeak& a, const ms::MSPeak& b) { return a.mz < b.mz; });
        }
        const double rawMin = m_sortedPeaks.front().mz;
        const double rawMax = m_sortedPeaks.back().mz;
        const double span = std::max(1.0, rawMax - rawMin);
        const double pad = span * 0.04;
        m_fullMinMz = std::max(0.0, rawMin - pad);
        m_fullMaxMz = rawMax + pad;
        if (m_fullMaxMz <= m_fullMinMz) {
            m_fullMaxMz = m_fullMinMz + 10.0;
        }

        double maxInt = 0.0;
        for (const ms::MSPeak& pk : m_sortedPeaks) {
            if (pk.intensity > maxInt) maxInt = pk.intensity;
        }
        m_globalMaxIntensity = (maxInt > 0.0) ? maxInt : 1.0;
    } else {
        m_fullMinMz = 0.0;
        m_fullMaxMz = 500.0;
        m_globalMaxIntensity = 1.0;
    }

    m_viewMinMz = m_fullMinMz;
    m_viewMaxMz = m_fullMaxMz;
    m_isZoomed = false;

    emit spectrumChanged();
    emit selectedPeakIdChanged();
    emit viewRangeChanged();
    update();
}

void SpectrumPlotItem::setRelativeIntensity(bool rel) {
    if (m_relativeIntensity == rel) return;
    m_relativeIntensity = rel;
    emit relativeIntensityChanged();
    update();
}

void SpectrumPlotItem::setSelectedPeakId(qint64 id) {
    if (m_selectedPeakId == id) return;
    m_selectedPeakId = id;
    emit selectedPeakIdChanged();
    update();
}

bool SpectrumPlotItem::isProfile() const {
    return m_spectrum && m_spectrum->representation == ms::MSSpectrumRepresentation::Profile;
}

int SpectrumPlotItem::pointCount() const {
    return static_cast<int>(m_sortedPeaks.size());
}

void SpectrumPlotItem::resetZoom() {
    m_viewMinMz = m_fullMinMz;
    m_viewMaxMz = m_fullMaxMz;
    m_isZoomed = false;
    emit viewRangeChanged();
    update();
}

void SpectrumPlotItem::zoomToMzRange(double minMz, double maxMz) {
    if (!std::isfinite(minMz) || !std::isfinite(maxMz)) return;
    if (maxMz < minMz) std::swap(minMz, maxMz);
    const double minSpan = 0.01;
    if (maxMz - minMz < minSpan) {
        const double mid = 0.5 * (minMz + maxMz);
        minMz = mid - minSpan * 0.5;
        maxMz = mid + minSpan * 0.5;
    }
    m_viewMinMz = std::max(0.0, minMz);
    m_viewMaxMz = maxMz;
    m_isZoomed = (std::abs(m_viewMinMz - m_fullMinMz) > 1e-6 || std::abs(m_viewMaxMz - m_fullMaxMz) > 1e-6);
    emit viewRangeChanged();
    update();
}

QRectF SpectrumPlotItem::plotAreaRect() const {
    const double leftPad = 58.0;
    const double rightPad = 14.0;
    const double topPad = 16.0;
    const double bottomPad = 32.0;
    const double w = std::max(20.0, width() - leftPad - rightPad);
    const double h = std::max(20.0, height() - topPad - bottomPad);
    return QRectF(leftPad, topPad, w, h);
}

double SpectrumPlotItem::visibleMaxIntensity() const {
    if (m_sortedPeaks.empty()) return 1.0;
    auto itBegin = std::lower_bound(
        m_sortedPeaks.begin(), m_sortedPeaks.end(), m_viewMinMz,
        [](const ms::MSPeak& pk, double mz) { return pk.mz < mz; });
    auto itEnd = std::upper_bound(
        itBegin, m_sortedPeaks.end(), m_viewMaxMz,
        [](double mz, const ms::MSPeak& pk) { return mz < pk.mz; });

    double maxVis = 0.0;
    for (auto it = itBegin; it != itEnd; ++it) {
        if (it->intensity > maxVis) maxVis = it->intensity;
    }
    return (maxVis > 0.0) ? maxVis : m_globalMaxIntensity;
}

double SpectrumPlotItem::xToMz(double x, const QRectF& plotRect) const {
    if (plotRect.width() <= 1.0) return m_viewMinMz;
    const double t = (x - plotRect.left()) / plotRect.width();
    return m_viewMinMz + t * (m_viewMaxMz - m_viewMinMz);
}

double SpectrumPlotItem::mzToX(double mz, const QRectF& plotRect) const {
    const double span = m_viewMaxMz - m_viewMinMz;
    if (span <= 1e-12) return plotRect.left();
    return plotRect.left() + ((mz - m_viewMinMz) / span) * plotRect.width();
}

qint64 SpectrumPlotItem::hitTestPeak(const QPointF& pos, const QRectF& plotRect) const {
    if (m_sortedPeaks.empty() || !plotRect.contains(pos)) return -1;
    const double maxInt = visibleMaxIntensity();
    const double yScale = (maxInt > 0.0) ? (plotRect.height() * 0.90 / maxInt) : 1.0;

    const double mzLeft = xToMz(pos.x() - 8.0, plotRect);
    const double mzRight = xToMz(pos.x() + 8.0, plotRect);
    auto itBegin = std::lower_bound(
        m_sortedPeaks.begin(), m_sortedPeaks.end(), mzLeft,
        [](const ms::MSPeak& pk, double mz) { return pk.mz < mz; });
    auto itEnd = std::upper_bound(
        itBegin, m_sortedPeaks.end(), mzRight,
        [](double mz, const ms::MSPeak& pk) { return mz < pk.mz; });

    qint64 bestId = -1;
    double bestScore = 1e9;
    for (auto it = itBegin; it != itEnd; ++it) {
        const double px = mzToX(it->mz, plotRect);
        const double topY = plotRect.bottom() - it->intensity * yScale;
        if (pos.y() < topY - 10.0) continue;
        const double dx = std::abs(px - pos.x());
        if (dx < bestScore) {
            bestScore = dx;
            bestId = it->id;
        }
    }
    return bestId;
}

void SpectrumPlotItem::paint(QPainter* painter) {
    if (!painter) return;
    painter->save();
    painter->setRenderHint(QPainter::Antialiasing, true);
    painter->setRenderHint(QPainter::TextAntialiasing, true);

    const QRectF fullRect(0.0, 0.0, width(), height());
    painter->fillRect(fullRect, QColor(0xFF, 0xFF, 0xFF));

    const QRectF plotRect = plotAreaRect();
    painter->setPen(QPen(QColor(0xE5, 0xE5, 0xE5), 1.0));
    painter->drawRect(plotRect);

    QFont labelFont = painter->font();
    labelFont.setPixelSize(11);
    painter->setFont(labelFont);
    const QFontMetricsF fm(labelFont);

    if (!m_spectrum || m_sortedPeaks.empty()) {
        painter->setPen(QColor(0x76, 0x76, 0x76));
        const QString msg = m_spectrum
            ? QStringLiteral("Scan contains 0 peaks")
            : QStringLiteral("No spectrum loaded — import an mzML, MGF, DTA, or MSP file");
        painter->drawText(plotRect, Qt::AlignCenter, msg);
        painter->restore();
        return;
    }

    const double visMaxInt = visibleMaxIntensity();
    const double yMaxDisplay = m_relativeIntensity
        ? (visMaxInt / m_globalMaxIntensity) * 100.0
        : visMaxInt;
    const double safeYMax = (yMaxDisplay > 0.0) ? (yMaxDisplay / 0.90) : 100.0;

    // Horizontal Y gridlines & labels
    const double yStep = niceTickStep(safeYMax, 4);
    for (double yVal = 0.0; yVal <= safeYMax * 1.0001; yVal += yStep) {
        const double py = plotRect.bottom() - (yVal / safeYMax) * plotRect.height();
        if (py < plotRect.top() - 1.0) break;
        if (yVal > 0.0) {
            painter->setPen(QPen(QColor(0xF0, 0xF0, 0xF0), 1.0));
            painter->drawLine(QPointF(plotRect.left(), py), QPointF(plotRect.right(), py));
        }
        painter->setPen(QColor(0x5D, 0x5D, 0x5D));
        const QString yLbl = m_relativeIntensity
            ? QString::number(yVal, 'f', yStep < 1.0 ? 1 : 0) + QLatin1Char('%')
            : QString::number(yVal, 'g', 3);
        painter->drawText(QRectF(2.0, py - 8.0, plotRect.left() - 6.0, 16.0),
                          Qt::AlignRight | Qt::AlignVCenter, yLbl);
    }

    // Vertical X (m/z) ticks & labels
    const double mzSpan = std::max(1e-6, m_viewMaxMz - m_viewMinMz);
    const int targetXTicks = std::max(3, static_cast<int>(plotRect.width() / 90.0));
    const double xStep = niceTickStep(mzSpan, targetXTicks);
    const double firstTick = std::ceil(m_viewMinMz / xStep) * xStep;
    const int decimals = (xStep < 0.01) ? 4 : (xStep < 0.1) ? 3 : (xStep < 1.0) ? 2 : (xStep < 10.0) ? 1 : 0;

    for (double mzTick = firstTick; mzTick <= m_viewMaxMz + xStep * 0.001; mzTick += xStep) {
        const double px = mzToX(mzTick, plotRect);
        if (px < plotRect.left() - 0.5 || px > plotRect.right() + 0.5) continue;
        painter->setPen(QPen(QColor(0xF3, 0xF3, 0xF3), 1.0));
        painter->drawLine(QPointF(px, plotRect.top()), QPointF(px, plotRect.bottom()));
        painter->setPen(QPen(QColor(0x88, 0x88, 0x88), 1.0));
        painter->drawLine(QPointF(px, plotRect.bottom()), QPointF(px, plotRect.bottom() + 4.0));
        painter->setPen(QColor(0x5D, 0x5D, 0x5D));
        const QString xLbl = QString::number(mzTick, 'f', decimals);
        painter->drawText(QRectF(px - 36.0, plotRect.bottom() + 5.0, 72.0, 16.0),
                          Qt::AlignHCenter | Qt::AlignTop, xLbl);
    }

    // Axis title
    painter->setPen(QColor(0x5D, 0x5D, 0x5D));
    painter->drawText(QRectF(plotRect.right() - 40.0, plotRect.bottom() + 16.0, 40.0, 15.0),
                      Qt::AlignRight | Qt::AlignVCenter, QStringLiteral("m/z"));

    // Clip to plot area for peaks / profile curve
    painter->save();
    painter->setClipRect(plotRect);

    auto intensityToY = [&](double rawIntensity) -> double {
        const double disp = m_relativeIntensity
            ? (rawIntensity / m_globalMaxIntensity) * 100.0
            : rawIntensity;
        return plotRect.bottom() - (disp / safeYMax) * plotRect.height();
    };

    auto itBegin = std::lower_bound(
        m_sortedPeaks.begin(), m_sortedPeaks.end(), m_viewMinMz,
        [](const ms::MSPeak& pk, double mz) { return pk.mz < mz; });
    auto itEnd = std::upper_bound(
        itBegin, m_sortedPeaks.end(), m_viewMaxMz,
        [](double mz, const ms::MSPeak& pk) { return mz < pk.mz; });

    const bool profileMode = isProfile();
    std::vector<const ms::MSPeak*> labelCandidates;

    if (profileMode) {
        // Include 1 flanking point on each side so edge segments connect smoothly
        auto profStart = (itBegin != m_sortedPeaks.begin()) ? std::prev(itBegin) : itBegin;
        auto profEnd = (itEnd != m_sortedPeaks.end()) ? std::next(itEnd) : itEnd;
        const ptrdiff_t visCount = std::distance(profStart, profEnd);
        const int plotWidthPx = std::max(1, static_cast<int>(std::ceil(plotRect.width())));

        QPolygonF poly;
        if (visCount <= static_cast<ptrdiff_t>(plotWidthPx) * 2) {
            poly.reserve(static_cast<qsizetype>(visCount));
            for (auto it = profStart; it != profEnd; ++it) {
                poly.append(QPointF(mzToX(it->mz, plotRect), intensityToY(it->intensity)));
            }
        } else {
            // Per-pixel-column min/max envelope binning so 100k+ profile spectra
            // render in <1 ms without losing narrow peak apexes.
            struct Bin {
                bool used = false;
                double firstX = 0.0, firstY = 0.0;
                double lastX = 0.0, lastY = 0.0;
                double minY = 0.0, maxY = 0.0;
                double minYx = 0.0, maxYx = 0.0;
            };
            std::vector<Bin> bins(static_cast<size_t>(plotWidthPx + 2));
            for (auto it = profStart; it != profEnd; ++it) {
                const double px = mzToX(it->mz, plotRect);
                const double py = intensityToY(it->intensity);
                const int col = std::clamp(static_cast<int>(px - plotRect.left()), 0, plotWidthPx + 1);
                Bin& b = bins[static_cast<size_t>(col)];
                if (!b.used) {
                    b.used = true;
                    b.firstX = b.lastX = b.minYx = b.maxYx = px;
                    b.firstY = b.lastY = b.minY = b.maxY = py;
                } else {
                    b.lastX = px;
                    b.lastY = py;
                    if (py < b.minY) { b.minY = py; b.minYx = px; } // Note: smaller Y = higher apex!
                    if (py > b.maxY) { b.maxY = py; b.maxYx = px; }
                }
            }
            poly.reserve(static_cast<qsizetype>(plotWidthPx * 4));
            for (const Bin& b : bins) {
                if (!b.used) continue;
                poly.append(QPointF(b.firstX, b.firstY));
                if (b.minY < b.firstY && b.minY < b.lastY) {
                    poly.append(QPointF(b.minYx, b.minY));
                }
                if (b.maxY > b.firstY && b.maxY > b.lastY) {
                    poly.append(QPointF(b.maxYx, b.maxY));
                }
                if (b.lastX != b.firstX || b.lastY != b.firstY) {
                    poly.append(QPointF(b.lastX, b.lastY));
                }
            }
        }

        // Subtle fill under profile curve + crisp stroke
        if (poly.size() >= 2) {
            QPolygonF filled = poly;
            filled.prepend(QPointF(poly.first().x(), plotRect.bottom()));
            filled.append(QPointF(poly.last().x(), plotRect.bottom()));
            painter->setPen(Qt::NoPen);
            painter->setBrush(QColor(0, 103, 192, 24));
            painter->drawPolygon(filled);
        }
        painter->setBrush(Qt::NoBrush);
        painter->setPen(QPen(QColor(0x00, 0x67, 0xC0), 1.3));
        painter->drawPolyline(poly);

        // Highlight selected point if any
        if (m_selectedPeakId >= 0) {
            for (auto it = itBegin; it != itEnd; ++it) {
                if (it->id == m_selectedPeakId) {
                    const QPointF pt(mzToX(it->mz, plotRect), intensityToY(it->intensity));
                    painter->setPen(QPen(QColor(0xC4, 0x2B, 0x1C), 1.5));
                    painter->setBrush(QColor(0xC4, 0x2B, 0x1C));
                    painter->drawEllipse(pt, 3.5, 3.5);
                    labelCandidates.push_back(&(*it));
                    break;
                }
            }
        }
    } else {
        // Centroid stick spectrum (also bin per pixel column when > 4 * plotWidthPx)
        const ptrdiff_t visCount = std::distance(itBegin, itEnd);
        const int plotWidthPx = std::max(1, static_cast<int>(std::ceil(plotRect.width())));
        painter->setPen(QPen(QColor(0x1B, 0x1B, 0x1B), 1.2));

        if (visCount <= static_cast<ptrdiff_t>(plotWidthPx) * 4) {
            labelCandidates.reserve(static_cast<size_t>(visCount));
            for (auto it = itBegin; it != itEnd; ++it) {
                const double px = mzToX(it->mz, plotRect);
                const double py = intensityToY(it->intensity);
                if (it->id != m_selectedPeakId && it->id != m_hoveredPeakId) {
                    painter->drawLine(QPointF(px, plotRect.bottom()), QPointF(px, py));
                }
                labelCandidates.push_back(&(*it));
            }
        } else {
            std::vector<const ms::MSPeak*> colBest(static_cast<size_t>(plotWidthPx + 2), nullptr);
            for (auto it = itBegin; it != itEnd; ++it) {
                const double px = mzToX(it->mz, plotRect);
                const int col = std::clamp(static_cast<int>(px - plotRect.left()), 0, plotWidthPx + 1);
                const ms::MSPeak*& slot = colBest[static_cast<size_t>(col)];
                if (!slot || it->intensity > slot->intensity) {
                    slot = &(*it);
                }
            }
            for (const ms::MSPeak* pk : colBest) {
                if (!pk) continue;
                const double px = mzToX(pk->mz, plotRect);
                const double py = intensityToY(pk->intensity);
                painter->drawLine(QPointF(px, plotRect.bottom()), QPointF(px, py));
                labelCandidates.push_back(pk);
            }
        }

        // Draw hovered / selected sticks on top
        for (auto it = itBegin; it != itEnd; ++it) {
            if (it->id == m_hoveredPeakId && it->id != m_selectedPeakId) {
                const double px = mzToX(it->mz, plotRect);
                const double py = intensityToY(it->intensity);
                painter->setPen(QPen(QColor(0x00, 0x78, 0xD4), 2.0));
                painter->drawLine(QPointF(px, plotRect.bottom()), QPointF(px, py));
            }
            if (it->id == m_selectedPeakId) {
                const double px = mzToX(it->mz, plotRect);
                const double py = intensityToY(it->intensity);
                painter->setPen(QPen(QColor(0x00, 0x67, 0xC0), 2.4));
                painter->drawLine(QPointF(px, plotRect.bottom()), QPointF(px, py));
                painter->setBrush(QColor(0x00, 0x67, 0xC0));
                painter->drawEllipse(QPointF(px, py), 3.0, 3.0);
            }
        }
    }

    // Precursor m/z diamond marker on baseline for MS2+ scans
    if (m_spectrum->msLevel >= 2 && !m_spectrum->precursors.empty()) {
        const double precMz = m_spectrum->precursors.front().effectivePrecursorMz();
        if (precMz >= m_viewMinMz && precMz <= m_viewMaxMz) {
            const double px = mzToX(precMz, plotRect);
            const double by = plotRect.bottom() - 4.0;
            QPolygonF diamond;
            diamond << QPointF(px, by - 5.0)
                    << QPointF(px + 4.5, by)
                    << QPointF(px, by + 5.0)
                    << QPointF(px - 4.5, by);
            painter->setPen(QPen(QColor(0xB7, 0x54, 0x0A), 1.2));
            painter->setBrush(QColor(0xB7, 0x54, 0x0A));
            painter->drawPolygon(diamond);
        }
    }

    // Non-overlapping m/z apex labels (selected peak first, then top-intensity centroid peaks)
    if (!labelCandidates.empty()) {
        std::sort(labelCandidates.begin(), labelCandidates.end(),
                  [this](const ms::MSPeak* a, const ms::MSPeak* b) {
                      if ((a->id == m_selectedPeakId) != (b->id == m_selectedPeakId)) {
                          return a->id == m_selectedPeakId;
                      }
                      return a->intensity > b->intensity;
                  });

        std::vector<QRectF> placedBoxes;
        int placedCount = 0;
        const int maxLabels = 10;
        for (const ms::MSPeak* pk : labelCandidates) {
            if (placedCount >= maxLabels) break;
            if (pk->id != m_selectedPeakId && pk->intensity < visMaxInt * 0.04) break;
            const double px = mzToX(pk->mz, plotRect);
            const double py = intensityToY(pk->intensity);
            const QString txt = QString::number(pk->mz, 'f', 4);
            const double tw = fm.horizontalAdvance(txt) + 6.0;
            const double th = fm.height();
            QRectF box(px - tw * 0.5, std::max(plotRect.top() + 1.0, py - th - 3.0), tw, th);
            if (box.left() < plotRect.left() + 2.0) box.moveLeft(plotRect.left() + 2.0);
            if (box.right() > plotRect.right() - 2.0) box.moveRight(plotRect.right() - 2.0);

            bool overlaps = false;
            for (const QRectF& existing : placedBoxes) {
                if (existing.adjusted(-3.0, -1.0, 3.0, 1.0).intersects(box)) {
                    overlaps = true;
                    break;
                }
            }
            if (overlaps) continue;
            placedBoxes.push_back(box);
            ++placedCount;

            painter->setPen(pk->id == m_selectedPeakId ? QColor(0x00, 0x67, 0xC0) : QColor(0x33, 0x33, 0x33));
            painter->drawText(box, Qt::AlignCenter, txt);
        }
    }

    // Rubber-band zoom box
    if (m_dragMode == DragMode::RubberBandZoom) {
        const double x0 = std::clamp(std::min(m_dragStartPos.x(), m_dragCurrentPos.x()), plotRect.left(), plotRect.right());
        const double x1 = std::clamp(std::max(m_dragStartPos.x(), m_dragCurrentPos.x()), plotRect.left(), plotRect.right());
        if (x1 - x0 >= 3.0) {
            const QRectF band(x0, plotRect.top(), x1 - x0, plotRect.height());
            painter->fillRect(band, QColor(0x00, 0x78, 0xD4, 32));
            painter->setPen(QPen(QColor(0x00, 0x78, 0xD4), 1.0, Qt::DashLine));
            painter->drawRect(band);
        }
    }

    painter->restore(); // clipRect
    painter->restore();
}

void SpectrumPlotItem::wheelEvent(QWheelEvent* event) {
    if (!event || m_sortedPeaks.empty()) return;
    const QRectF plotRect = plotAreaRect();
    if (!plotRect.contains(event->position())) {
        event->ignore();
        return;
    }
    const double delta = event->angleDelta().y();
    if (std::abs(delta) < 1e-3) return;

    const double factor = (delta > 0.0) ? 0.80 : 1.25;
    const double anchorMz = xToMz(event->position().x(), plotRect);
    const double curSpan = m_viewMaxMz - m_viewMinMz;
    const double fullSpan = std::max(1.0, m_fullMaxMz - m_fullMinMz);
    const double newSpan = std::clamp(curSpan * factor, 0.02, fullSpan);

    if (newSpan >= fullSpan - 1e-6) {
        resetZoom();
    } else {
        const double rel = (anchorMz - m_viewMinMz) / std::max(1e-9, curSpan);
        double newMin = anchorMz - rel * newSpan;
        double newMax = newMin + newSpan;
        if (newMin < m_fullMinMz) {
            newMin = m_fullMinMz;
            newMax = newMin + newSpan;
        }
        if (newMax > m_fullMaxMz) {
            newMax = m_fullMaxMz;
            newMin = std::max(m_fullMinMz, newMax - newSpan);
        }
        zoomToMzRange(newMin, newMax);
    }
    event->accept();
}

void SpectrumPlotItem::mousePressEvent(QMouseEvent* event) {
    if (!event || m_sortedPeaks.empty()) return;
    const QRectF plotRect = plotAreaRect();
    if (!plotRect.contains(event->position())) {
        event->ignore();
        return;
    }
    m_dragStartPos = event->position();
    m_dragCurrentPos = event->position();
    if (event->button() == Qt::RightButton || event->button() == Qt::MiddleButton ||
        (event->modifiers() & Qt::ShiftModifier)) {
        m_dragMode = DragMode::Pan;
        m_panStartMinMz = m_viewMinMz;
        m_panStartMaxMz = m_viewMaxMz;
    } else if (event->button() == Qt::LeftButton) {
        m_dragMode = DragMode::RubberBandZoom;
    }
    event->accept();
}

void SpectrumPlotItem::mouseMoveEvent(QMouseEvent* event) {
    if (!event || m_dragMode == DragMode::None) return;
    const QRectF plotRect = plotAreaRect();
    m_dragCurrentPos = event->position();

    if (m_dragMode == DragMode::Pan && plotRect.width() > 1.0) {
        const double span = m_panStartMaxMz - m_panStartMinMz;
        const double dMz = -((m_dragCurrentPos.x() - m_dragStartPos.x()) / plotRect.width()) * span;
        double newMin = m_panStartMinMz + dMz;
        double newMax = m_panStartMaxMz + dMz;
        if (newMin < m_fullMinMz) {
            newMin = m_fullMinMz;
            newMax = newMin + span;
        }
        if (newMax > m_fullMaxMz) {
            newMax = m_fullMaxMz;
            newMin = std::max(m_fullMinMz, newMax - span);
        }
        zoomToMzRange(newMin, newMax);
    } else if (m_dragMode == DragMode::RubberBandZoom) {
        update();
    }
    event->accept();
}

void SpectrumPlotItem::mouseReleaseEvent(QMouseEvent* event) {
    if (!event || m_dragMode == DragMode::None) return;
    const QRectF plotRect = plotAreaRect();
    const double dx = std::abs(event->position().x() - m_dragStartPos.x());

    if (m_dragMode == DragMode::RubberBandZoom) {
        m_dragMode = DragMode::None;
        if (dx >= 6.0) {
            const double mz0 = xToMz(std::clamp(m_dragStartPos.x(), plotRect.left(), plotRect.right()), plotRect);
            const double mz1 = xToMz(std::clamp(event->position().x(), plotRect.left(), plotRect.right()), plotRect);
            zoomToMzRange(mz0, mz1);
        } else {
            const qint64 hitId = hitTestPeak(event->position(), plotRect);
            setSelectedPeakId(hitId);
            if (hitId >= 0) {
                for (const ms::MSPeak& pk : m_sortedPeaks) {
                    if (pk.id == hitId) {
                        emit peakActivated(pk.id, pk.mz, pk.intensity);
                        break;
                    }
                }
            }
            update();
        }
    } else {
        m_dragMode = DragMode::None;
    }
    event->accept();
}

void SpectrumPlotItem::mouseDoubleClickEvent(QMouseEvent* event) {
    if (!event) return;
    resetZoom();
    event->accept();
}

void SpectrumPlotItem::hoverMoveEvent(QHoverEvent* event) {
    if (!event || m_sortedPeaks.empty()) return;
    const QRectF plotRect = plotAreaRect();
    if (!plotRect.contains(event->position())) {
        if (m_hoverActive || m_hoveredPeakId != -1) {
            m_hoverActive = false;
            const bool hadHoverPeak = (m_hoveredPeakId != -1);
            m_hoveredPeakId = -1;
            emit hoverChanged();
            if (hadHoverPeak) update();
        }
        return;
    }

    m_hoverActive = true;
    m_hoverMz = xToMz(event->position().x(), plotRect);
    const qint64 hitId = hitTestPeak(event->position(), plotRect);
    if (hitId >= 0) {
        for (const ms::MSPeak& pk : m_sortedPeaks) {
            if (pk.id == hitId) {
                m_hoverMz = pk.mz;
                m_hoverIntensity = pk.intensity;
                m_hoverRelIntensity = (pk.intensity / m_globalMaxIntensity) * 100.0;
                break;
            }
        }
    } else {
        const double safeMax = visibleMaxIntensity() / 0.90;
        const double frac = std::clamp((plotRect.bottom() - event->position().y()) / plotRect.height(), 0.0, 1.0);
        m_hoverIntensity = frac * safeMax;
        m_hoverRelIntensity = (m_hoverIntensity / m_globalMaxIntensity) * 100.0;
    }

    const bool peakChanged = (m_hoveredPeakId != hitId);
    m_hoveredPeakId = hitId;
    emit hoverChanged();
    if (peakChanged) update();
}

void SpectrumPlotItem::hoverLeaveEvent(QHoverEvent* event) {
    Q_UNUSED(event);
    const bool hadHoverPeak = (m_hoveredPeakId != -1);
    m_hoverActive = false;
    m_hoveredPeakId = -1;
    emit hoverChanged();
    if (hadHoverPeak) update();
}
