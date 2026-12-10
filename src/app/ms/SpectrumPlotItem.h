#pragma once

#include "MSTypes.h"
#include <QPointF>
#include <QPointer>
#include <QQuickPaintedItem>
#include <QtQml/qqml.h>
#include <memory>
#include <vector>

class MSFacade;

class SpectrumPlotItem : public QQuickPaintedItem {
    Q_OBJECT
    QML_ELEMENT

    Q_PROPERTY(bool relativeIntensity READ relativeIntensity WRITE setRelativeIntensity NOTIFY relativeIntensityChanged)
    Q_PROPERTY(qint64 selectedPeakId READ selectedPeakId WRITE setSelectedPeakId NOTIFY selectedPeakIdChanged)
    Q_PROPERTY(double viewMinMz READ viewMinMz NOTIFY viewRangeChanged)
    Q_PROPERTY(double viewMaxMz READ viewMaxMz NOTIFY viewRangeChanged)
    Q_PROPERTY(bool isZoomed READ isZoomed NOTIFY viewRangeChanged)
    Q_PROPERTY(bool isProfile READ isProfile NOTIFY spectrumChanged)
    Q_PROPERTY(int pointCount READ pointCount NOTIFY spectrumChanged)
    Q_PROPERTY(bool hoverActive READ hoverActive NOTIFY hoverChanged)
    Q_PROPERTY(double hoverMz READ hoverMz NOTIFY hoverChanged)
    Q_PROPERTY(double hoverIntensity READ hoverIntensity NOTIFY hoverChanged)
    Q_PROPERTY(double hoverRelIntensity READ hoverRelIntensity NOTIFY hoverChanged)

public:
    explicit SpectrumPlotItem(QQuickItem* parent = nullptr);
    ~SpectrumPlotItem() override;

    void setSpectrum(std::shared_ptr<const ms::MSSpectrum> spectrum);
    std::shared_ptr<const ms::MSSpectrum> spectrum() const { return m_spectrum; }
    MSFacade* attachedFacade() const;
    void setAttachedFacade(MSFacade* facade);

    bool relativeIntensity() const { return m_relativeIntensity; }
    void setRelativeIntensity(bool rel);

    qint64 selectedPeakId() const { return m_selectedPeakId; }
    void setSelectedPeakId(qint64 id);

    double viewMinMz() const { return m_viewMinMz; }
    double viewMaxMz() const { return m_viewMaxMz; }
    bool isZoomed() const { return m_isZoomed; }
    bool isProfile() const;
    int pointCount() const;

    bool hoverActive() const { return m_hoverActive; }
    double hoverMz() const { return m_hoverMz; }
    double hoverIntensity() const { return m_hoverIntensity; }
    double hoverRelIntensity() const { return m_hoverRelIntensity; }

    Q_INVOKABLE void clearSpectrum();
    Q_INVOKABLE void resetZoom();
    Q_INVOKABLE void zoomToMzRange(double minMz, double maxMz);

    void paint(QPainter* painter) override;

signals:
    void relativeIntensityChanged();
    void selectedPeakIdChanged();
    void viewRangeChanged();
    void spectrumChanged();
    void hoverChanged();
    void peakActivated(qint64 peakId, double mz, double intensity);

protected:
    void wheelEvent(QWheelEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseUngrabEvent() override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;
    void hoverMoveEvent(QHoverEvent* event) override;
    void hoverLeaveEvent(QHoverEvent* event) override;

private:
    QRectF plotAreaRect() const;
    double visibleMaxIntensity() const;
    double xToMz(double x, const QRectF& plotRect) const;
    double mzToX(double mz, const QRectF& plotRect) const;
    qint64 hitTestPeak(const QPointF& pos, const QRectF& plotRect) const;

    std::shared_ptr<const ms::MSSpectrum> m_spectrum;
    std::vector<ms::MSPeak> m_sortedPeaks;
    double m_fullMinMz = 0.0;
    double m_fullMaxMz = 100.0;
    double m_globalMaxIntensity = 1.0;

    double m_viewMinMz = 0.0;
    double m_viewMaxMz = 100.0;
    bool m_isZoomed = false;
    bool m_relativeIntensity = true;

    qint64 m_selectedPeakId = -1;
    qint64 m_hoveredPeakId = -1;
    bool m_hoverActive = false;
    double m_hoverMz = 0.0;
    double m_hoverIntensity = 0.0;
    double m_hoverRelIntensity = 0.0;

    enum class DragMode { None, RubberBandZoom, Pan };
    DragMode m_dragMode = DragMode::None;
    Qt::MouseButton m_dragButton = Qt::NoButton;
    QPointF m_dragStartPos;
    QPointF m_dragCurrentPos;
    double m_panStartMinMz = 0.0;
    double m_panStartMaxMz = 0.0;
    QPointer<MSFacade> m_attachedFacade;
};
