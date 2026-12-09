#include "SpectrumPlotItem.h"

#include <QHoverEvent>
#include <QMouseEvent>
#include <QWheelEvent>
#include <algorithm>
#include <cmath>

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
    if (!event) return;
    forceActiveFocus(Qt::MouseFocusReason);
    if (m_sortedPeaks.empty() || m_dragMode != DragMode::None) return;
    const QRectF plotRect = plotAreaRect();
    if (!plotRect.contains(event->position())) {
        event->ignore();
        return;
    }
    m_dragStartPos = event->position();
    m_dragCurrentPos = event->position();
    if (event->button() == Qt::RightButton || event->button() == Qt::MiddleButton ||
        (event->button() == Qt::LeftButton && (event->modifiers() & Qt::ShiftModifier))) {
        m_dragMode = DragMode::Pan;
        m_dragButton = event->button();
        m_panStartMinMz = m_viewMinMz;
        m_panStartMaxMz = m_viewMaxMz;
    } else if (event->button() == Qt::LeftButton) {
        m_dragMode = DragMode::RubberBandZoom;
        m_dragButton = event->button();
    } else {
        event->ignore();
        return;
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
    if (!event || m_dragMode == DragMode::None || event->button() != m_dragButton) return;
    const QRectF plotRect = plotAreaRect();
    const double clampedStartX = std::clamp(m_dragStartPos.x(), plotRect.left(), plotRect.right());
    const double clampedEndX = std::clamp(event->position().x(), plotRect.left(), plotRect.right());
    const double dx = std::abs(clampedEndX - clampedStartX);

    if (m_dragMode == DragMode::RubberBandZoom) {
        m_dragMode = DragMode::None;
        m_dragButton = Qt::NoButton;
        if (dx >= 6.0) {
            const double mz0 = xToMz(clampedStartX, plotRect);
            const double mz1 = xToMz(clampedEndX, plotRect);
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
        m_dragButton = Qt::NoButton;
    }
    event->accept();
}

void SpectrumPlotItem::mouseDoubleClickEvent(QMouseEvent* event) {
    if (!event || event->button() != Qt::LeftButton || m_sortedPeaks.empty() ||
        !plotAreaRect().contains(event->position())) {
        return;
    }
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
        const double safeMax = std::min(visibleMaxIntensity(), 1e300) / 0.90;
        const double frac = std::clamp((plotRect.bottom() - event->position().y()) / plotRect.height(), 0.0, 1.0);
        m_hoverIntensity = frac * safeMax;
        m_hoverRelIntensity = (m_globalMaxIntensity > 0.0) ? ((m_hoverIntensity / m_globalMaxIntensity) * 100.0) : 0.0;
    }

    const bool peakChanged = (m_hoveredPeakId != hitId);
    m_hoveredPeakId = hitId;
    emit hoverChanged();
    if (peakChanged) update();
}

void SpectrumPlotItem::mouseUngrabEvent() {
    if (m_dragMode != DragMode::None) {
        m_dragMode = DragMode::None;
        m_dragButton = Qt::NoButton;
        update();
    }
}

void SpectrumPlotItem::hoverLeaveEvent(QHoverEvent* event) {
    Q_UNUSED(event);
    const bool hadHoverPeak = (m_hoveredPeakId != -1);
    m_hoverActive = false;
    m_hoveredPeakId = -1;
    emit hoverChanged();
    if (hadHoverPeak) update();
}
