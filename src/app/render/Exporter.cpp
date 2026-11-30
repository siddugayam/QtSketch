// src/app/render/Exporter.cpp
#include "Exporter.h"
#include <QPdfWriter>
#include <QSvgGenerator>
#include <QImage>
#include <QPainter>
#include <QFile>
#include <QDebug>

// ============================================================================
// PdfExporter
// ============================================================================

PdfExporter::PdfExporter(QObject* parent)
    : Exporter(parent)
    , m_pageSizeMm(210, 297)  // A4
    , m_landscape(false)
{
}

PdfExporter::~PdfExporter() {
}

bool PdfExporter::exportToFile(const RenderScene& scene, const QString& filePath) {
    clearError();
    
    // Get scene bounds in millimeters
    QRectF sceneBoundsMm = scene.mmBounds();
    
    // Create PDF writer
    QPdfWriter writer(filePath);
    
    // Set page size and per-side margins based on scene's PageSettings unless overridden
    const PageSettings& ps = scene.pageSettings();
    const QMarginsF effMargins = m_hasMarginsOverride
        ? QMarginsF(std::max(0.0, m_marginsMm.left()),
                    std::max(0.0, m_marginsMm.top()),
                    std::max(0.0, m_marginsMm.right()),
                    std::max(0.0, m_marginsMm.bottom()))
        : QMarginsF(std::max(0.0, ps.marginLeftMm),
                    std::max(0.0, ps.marginTopMm),
                    std::max(0.0, ps.marginRightMm),
                    std::max(0.0, ps.marginBottomMm));
    const double totalMarginW = effMargins.left() + effMargins.right();
    const double totalMarginH = effMargins.top() + effMargins.bottom();

    QSizeF pageSizeMm = m_pageSizeMm;
    if (!m_hasPageSizeOverride && ps.widthMm > 0.0 && ps.heightMm > 0.0) {
        pageSizeMm = QSizeF(ps.widthMm, ps.heightMm);
    }
    if (m_hasOrientationOverride && m_landscape != (pageSizeMm.width() > pageSizeMm.height())) {
        pageSizeMm.transpose();
    }

    // If scene is larger than usable page box, expand the page preserving per-side margins
    if (sceneBoundsMm.width() > pageSizeMm.width() - totalMarginW ||
        sceneBoundsMm.height() > pageSizeMm.height() - totalMarginH) {
        pageSizeMm = QSizeF(
            std::max(pageSizeMm.width(), sceneBoundsMm.width() + totalMarginW),
            std::max(pageSizeMm.height(), sceneBoundsMm.height() + totalMarginH)
        );
    }
    
    // Set page size directly in mm
    writer.setPageSize(QPageSize(QSizeF(pageSizeMm.width(), pageSizeMm.height()), QPageSize::Millimeter));

    // Set resolution (DPI)
    writer.setResolution(300);

    // Create painter
    QPainter painter(&writer);
    if (!painter.isActive()) {
        setError(QStringLiteral("Failed to create PDF painter"));
        return false;
    }

    // Query the painter's REAL device DPI rather than assuming a fixed 72 --
    // QPdfWriter's painter coordinate space tracks setResolution() above, so
    // hardcoding 72/25.4 here would silently scale everything wrong whenever
    // the resolution is anything other than 72 (same pattern RenderScene::
    // paint() itself already uses for its own line-width calculation).
    const double mmToPoints = painter.device()->logicalDpiX() / 25.4;
    
    // Set up coordinate system
    // PDF coordinates: origin at top-left, y increases downward
    // Model coordinates: origin at center, y increases upward
    // We need to transform
    
    // Calculate scale to fit scene in page
    QRectF pageRectMm(0, 0, pageSizeMm.width(), pageSizeMm.height());
    QRectF centeredScene = sceneBoundsMm;
    
    // Convert mm to device coordinates
    // In PDF, the coordinate system is already in points
    // But we need to scale from mm to the PDF page
    // For now, use a simple approach: scale to fit
    
    painter.save();

    // Both ChemCanvas.qml (chemY * f + offsetY) and PDF device coordinates use +Y downward:
    // keep +Y downward without vertical reflection so exported molecules and stereocenters
    // match the live canvas 1:1 instead of inverting (R) <-> (S).
    const double usableLeftPt = effMargins.left() * mmToPoints;
    const double usableTopPt = effMargins.top() * mmToPoints;
    const double usableWidthPt = writer.width() - totalMarginW * mmToPoints;
    const double usableHeightPt = writer.height() - totalMarginH * mmToPoints;
    painter.translate(
        usableLeftPt + (usableWidthPt - sceneBoundsMm.width() * mmToPoints) / 2.0 - sceneBoundsMm.left() * mmToPoints,
        usableTopPt + (usableHeightPt - sceneBoundsMm.height() * mmToPoints) / 2.0 - sceneBoundsMm.top() * mmToPoints
    );

    const double modelToPoints = scene.modelToMmScale() * mmToPoints;
    painter.scale(modelToPoints, modelToPoints);

    // Paint the scene
    scene.paint(&painter);

    painter.restore();
    painter.end();

    return true;
}

QVariantMap PdfExporter::exportOptions() const {
    QVariantMap options;
    options["pageWidthMm"] = m_pageSizeMm.width();
    options["pageHeightMm"] = m_pageSizeMm.height();
    options["landscape"] = m_landscape;
    return options;
}

void PdfExporter::setExportOptions(const QVariantMap& options) {
    if (options.contains("pageWidthMm")) {
        m_pageSizeMm.setWidth(options["pageWidthMm"].toDouble());
        m_hasPageSizeOverride = true;
    }
    if (options.contains("pageHeightMm")) {
        m_pageSizeMm.setHeight(options["pageHeightMm"].toDouble());
        m_hasPageSizeOverride = true;
    }
    if (options.contains("landscape")) {
        m_landscape = options["landscape"].toBool();
        m_hasOrientationOverride = true;
    }
}

void PdfExporter::setPageSize(const QSizeF& sizeMm) {
    m_pageSizeMm = sizeMm;
    m_hasPageSizeOverride = true;
}

void PdfExporter::setMargins(const QMarginsF& marginsMm) {
    m_marginsMm = marginsMm;
    m_hasMarginsOverride = true;
}

void PdfExporter::setOrientation(bool landscape) {
    m_landscape = landscape;
    m_hasOrientationOverride = true;
}

// ============================================================================
// SvgExporter
// ============================================================================

SvgExporter::SvgExporter(QObject* parent)
    : Exporter(parent)
    , m_addMetadata(true)
    , m_textSelectable(true)
{
}

SvgExporter::~SvgExporter() {
}

bool SvgExporter::exportToFile(const RenderScene& scene, const QString& filePath) {
    clearError();
    
    // Get scene bounds in millimeters
    QRectF sceneBoundsMm = scene.mmBounds();
    
    // Create SVG generator
    QSvgGenerator generator;
    generator.setFileName(filePath);

    // Query the generator's own logical DPI rather than assuming a fixed 72
    // -- QSvgGenerator does not necessarily default to 72 (same reasoning as
    // PdfExporter's identical fix: never hardcode a DPI a device didn't
    // confirm it's actually using).
    const double mmToPoints = generator.logicalDpiX() / 25.4;
    const double rawPtW = sceneBoundsMm.width() * mmToPoints;
    const double rawPtH = sceneBoundsMm.height() * mmToPoints;
    if (!std::isfinite(rawPtW) || !std::isfinite(rawPtH) || rawPtW <= 0.0 || rawPtH <= 0.0) {
        setError(QStringLiteral("Cannot export empty or invalid scene bounds to SVG"));
        return false;
    }
    constexpr double maxSvgDimension = 1000000.0;
    if (rawPtW > maxSvgDimension || rawPtH > maxSvgDimension) {
        setError(QStringLiteral("SVG export dimensions exceed the supported limit"));
        return false;
    }
    QSize sizePt(
        std::max(1, static_cast<int>(std::ceil(rawPtW))),
        std::max(1, static_cast<int>(std::ceil(rawPtH)))
    );
    generator.setSize(sizePt);
    
    // the painter maps the scene to (0,0)-(width,height)
    generator.setViewBox(QRectF(
        0, 0,
        rawPtW,
        rawPtH
    ));
    
    // Add metadata if requested
    if (m_addMetadata) {
        // Add description with font information
        QString description = QStringLiteral("QtSketch Chemical Structure");
        if (scene.fontSubstituted()) {
            description += QStringLiteral(" - Font substituted: ") + 
                          scene.requestedFontFamily() + QStringLiteral(" -> ") + 
                          scene.resolvedFontFamily();
        }
        
        // SVG metadata would be added here
        // For now, we'll just note the font substitution in the console
        if (scene.fontSubstituted()) {
            qWarning() << "Font substitution:" << scene.requestedFontFamily()
                       << "->" << scene.resolvedFontFamily();
        }
    }
    
    // Create painter
    QPainter painter;
    if (!painter.begin(&generator)) {
        setError(QStringLiteral("Failed to create SVG painter"));
        return false;
    }
    
    // Set up coordinate system
    // SVG: origin at top-left, y increases downward
    // Model: origin can be anywhere, y increases upward
    // We need to flip Y
    
    painter.save();

    // Both ChemCanvas.qml and SVG use +Y downward -- preserve orientation without Y-inversion.
    const double modelToPoints = scene.modelToMmScale() * mmToPoints;
    painter.scale(modelToPoints, modelToPoints);
    painter.translate(-sceneBoundsMm.left() / scene.modelToMmScale(),
                      -sceneBoundsMm.top() / scene.modelToMmScale());

    // Paint the scene
    scene.paint(&painter);
    
    painter.restore();
    painter.end();
    
    return true;
}

QVariantMap SvgExporter::exportOptions() const {
    QVariantMap options;
    options["addMetadata"] = m_addMetadata;
    options["textSelectable"] = m_textSelectable;
    return options;
}

void SvgExporter::setExportOptions(const QVariantMap& options) {
    if (options.contains("addMetadata")) {
        m_addMetadata = options["addMetadata"].toBool();
    }
    if (options.contains("textSelectable")) {
        m_textSelectable = options["textSelectable"].toBool();
    }
}

void SvgExporter::setAddMetadata(bool add) {
    m_addMetadata = add;
}

void SvgExporter::setTextSelectable(bool selectable) {
    m_textSelectable = selectable;
}

// ============================================================================
// PngExporter
// ============================================================================

PngExporter::PngExporter(QObject* parent)
    : Exporter(parent)
    , m_dpi(600)
    , m_backgroundColor(Qt::white)
{
}

PngExporter::~PngExporter() {
}

bool PngExporter::exportToFile(const RenderScene& scene, const QString& filePath) {
    clearError();
    if (m_dpi <= 0 || m_dpi > 2400) {
        setError(QStringLiteral("Invalid PNG export resolution (%1 DPI)").arg(m_dpi));
        return false;
    }
    
    // Get scene bounds in pixels at the specified DPI
    QRectF sceneBoundsPx = scene.pxBounds(m_dpi);
    const double rawW = std::ceil(sceneBoundsPx.width());
    const double rawH = std::ceil(sceneBoundsPx.height());
    if (!std::isfinite(rawW) || !std::isfinite(rawH) || rawW <= 0.0 || rawH <= 0.0) {
        setError(QStringLiteral("Cannot export empty or invalid scene bounds to PNG"));
        return false;
    }
    constexpr double kMaxSidePx = 16384.0;
    constexpr double kMaxTotalPx = 67108864.0; // 64 MP (~256 MB ARGB32)
    if (rawW > kMaxSidePx || rawH > kMaxSidePx || (rawW * rawH) > kMaxTotalPx) {
        setError(QStringLiteral("Requested PNG dimensions (%1x%2 px) exceed safety limit").arg(rawW, 0, 'f', 0).arg(rawH, 0, 'f', 0));
        return false;
    }
    
    // Round to integer dimensions
    QSize imageSize(static_cast<int>(rawW), static_cast<int>(rawH));
    
    // Create image
    QImage image(imageSize, QImage::Format_ARGB32);
    if (image.isNull()) {
        setError(QStringLiteral("Failed to allocate PNG image buffer"));
        return false;
    }
    image.fill(m_backgroundColor);
    // Point sizes (fonts, pen widths) scale by the image's DPI, which defaults to 96.
    image.setDotsPerMeterX(qRound(m_dpi / 0.0254));
    image.setDotsPerMeterY(qRound(m_dpi / 0.0254));
    
    // Create painter
    QPainter painter(&image);
    if (!painter.isActive()) {
        setError(QStringLiteral("Failed to create PNG painter"));
        return false;
    }
    
    // Set up coordinate system
    // PNG: origin at top-left, y increases downward
    // Model: y increases upward
    // We need to flip Y
    
    painter.save();
    
    // Set DPI for the painter
    painter.setRenderHint(QPainter::TextAntialiasing);
    painter.setRenderHint(QPainter::Antialiasing);
    
    // Scale with the Y flip, then shift so the scene's left/top edge is at pixel 0.
    // scene.paint() works in raw model units -- the full chain to pixels is
    // modelUnit -> mm (modelToMmScale) -> pixels (dpi / 25.4). A bare
    // scale(1, -1) (Y-flip only, no actual magnification) was the most
    // severe of the three exporters' unit bugs: every export came out at
    // 1 pixel per model unit regardless of the requested DPI.
    // Both ChemCanvas.qml and QImage use +Y downward -- preserve orientation without Y-inversion.
    const double pxPerModelUnit = scene.modelToMmScale() * (m_dpi / 25.4);
    painter.scale(pxPerModelUnit, pxPerModelUnit);
    painter.translate(-scene.modelBounds().left(), -scene.modelBounds().top());

    // Paint the scene
    scene.paint(&painter);
    
    painter.restore();
    painter.end();
    
    // Save image
    if (!image.save(filePath, "PNG")) {
        setError(QStringLiteral("Failed to save PNG file"));
        return false;
    }
    
    return true;
}

QVariantMap PngExporter::exportOptions() const {
    QVariantMap options;
    options["dpi"] = m_dpi;
    options["backgroundColor"] = m_backgroundColor.name();
    return options;
}

void PngExporter::setExportOptions(const QVariantMap& options) {
    if (options.contains("dpi")) {
        m_dpi = options["dpi"].toInt();
    }
    if (options.contains("backgroundColor")) {
        m_backgroundColor = QColor(options["backgroundColor"].toString());
    }
}

void PngExporter::setResolution(int dpi) {
    m_dpi = dpi;
}

void PngExporter::setBackgroundColor(const QColor& color) {
    m_backgroundColor = color;
}
