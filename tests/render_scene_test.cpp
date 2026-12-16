// tests/render_scene_test.cpp
// Tests for RenderScene class
#include <cstdio>
#include <cmath>
#include <QGuiApplication>
#include <QImage>
#include <QPainter>
#include <QFontDatabase>
#include <QFontInfo>
#include "app/render/RenderScene.h"
#include "app/render/Exporter.h"
#include "app/molecule/RenderPrimitives.h"
#include "app/molecule/DrawingStyle.h"
#include "app/molecule/PageSettings.h"
#include <QTemporaryDir>
#include <QFile>
#include <QFileInfo>
#include <QSvgRenderer>
#include <QBuffer>

static int g_pass = 0, g_fail = 0;
#define CHECK(cond, name) do { \
    if (cond) { ++g_pass; std::printf("[PASS] %s\n", name); } \
    else { ++g_fail; std::printf("[FAIL] %s (line %d)\n", name, __LINE__); } \
} while (0)

int main(int argc, char** argv) {
    // RenderScene constructs real QFont/QFontMetricsF and paints via QPainter --
    // this needs the GUI platform plugin initialized (QGuiApplication), not just
    // QCoreApplication or no Application object at all (confirmed real crash,
    // 0xC0000602 fail-fast, before this fix).
    QGuiApplication app(argc, argv);
    std::printf("--- RenderScene Tests ---\n\n");

    // Test 1: build with minimal RenderPrimitives returns true
    std::printf("--- Test 1: build with minimal primitives ---\n");
    RenderScene scene;
    
    // Create minimal RenderPrimitives with 2 atoms and 1 bond
    RenderPrimitives prims;
    
    AtomPrim atom1;
    atom1.id = 0;
    atom1.x = 0.0;
    atom1.y = 0.0;
    atom1.label = "C";
    atom1.element = "C";
    prims.atoms.append(atom1);
    
    AtomPrim atom2;
    atom2.id = 1;
    atom2.x = 1.5;
    atom2.y = 0.0;
    atom2.label = "C";
    atom2.element = "C";
    prims.atoms.append(atom2);
    
    BondPrim bond1;
    bond1.id = 0;
    bond1.begin = 0;
    bond1.end = 1;
    bond1.type = 1;
    prims.bonds.append(bond1);
    
    DrawingStyle style;
    style.modelToMmScale = 5.08 / 1.5;
    
    PageSettings page;
    
    bool built = scene.build(prims, style, page);
    CHECK(built, "build returns true with valid primitives");
    
    // Check model bounds. Both atoms sit on y=0 (a flat, collinear 2-atom
    // molecule), so the bounding box has zero height -- a legitimate shape,
    // not an error -- which makes QRectF::isEmpty() (width<=0 || height<=0)
    // the wrong check here. Width is the meaningful invariant for this fixture.
    const QRectF& bounds = scene.modelBounds();
    CHECK(bounds.width() > 0.0, "modelBounds has non-zero width");
    CHECK(bounds.left() <= 0.0, "modelBounds left is correct");
    CHECK(bounds.top() <= 0.0, "modelBounds top is correct");
    CHECK(bounds.right() >= 1.5, "modelBounds right is correct");
    CHECK(bounds.bottom() >= 0.0, "modelBounds bottom is correct");

    // A wavy bond is drawn as a wave, not as the plain line of an ordinary bond.
    {
        RenderPrimitives plainPrims = prims;
        for (AtomPrim& atom : plainPrims.atoms) atom.label.clear();
        RenderPrimitives wavyPrims = plainPrims;
        wavyPrims.bonds[0].stereo = 4;
        auto inkRows = [&](const RenderPrimitives& p) {
            RenderScene s;
            s.build(p, style, page);
            // 1200 DPI at the true size, so that widths given in points have their real proportion.
            const double pxPerUnit = s.modelToMmScale() * 1200.0 / 25.4;
            QImage img(int(1.5 * pxPerUnit) + 100, 200, QImage::Format_RGB32);
            img.setDotsPerMeterX(int(1200 / 0.0254));
            img.setDotsPerMeterY(int(1200 / 0.0254));
            img.fill(Qt::white);
            QPainter painter(&img);
            painter.translate(50, 100);
            painter.scale(pxPerUnit, pxPerUnit);
            s.paint(&painter);
            painter.end();
            // Number of pixel rows with ink: the line width for a straight bond.
            int rows = 0;
            for (int y = 0; y < img.height(); ++y) {
                bool ink = false;
                for (int x = 60; x < img.width() - 60 && !ink; ++x) ink = qGray(img.pixel(x, y)) < 128;
                rows += ink;
            }
            return rows;
        };
        const int plain = inkRows(plainPrims), wavy = inkRows(wavyPrims);
        CHECK(plain > 0 && wavy > plain + 10, "a wavy bond is painted as a wave");
        RenderScene plainScene, wavyScene;
        style.bondLength = 0.01;   // keeps the minimum frame size below the wave
        plainScene.build(plainPrims, style, page);
        wavyScene.build(wavyPrims, style, page);
        CHECK(wavyScene.modelBounds().height() > plainScene.modelBounds().height(), "the frame includes the height of the wave");
        style.bondLength = DrawingStyle().bondLength;
    }

    // Test 2: mmBounds scales modelBounds by modelToMmScale
    std::printf("--- Test 2: mmBounds scaling ---\n");
    QRectF mmBounds = scene.mmBounds();
    double scale = scene.modelToMmScale();
    
    // Check that mmBounds dimensions are scaled versions of modelBounds
    double expectedWidthMm = bounds.width() * scale;
    double expectedHeightMm = bounds.height() * scale;
    
    // Allow for floating point comparison with tolerance
    double tolerance = 0.001 * std::max(expectedWidthMm, expectedHeightMm);
    CHECK(std::abs(mmBounds.width() - expectedWidthMm) < tolerance, 
          "mmBounds width matches modelBounds width * scale");
    CHECK(std::abs(mmBounds.height() - expectedHeightMm) < tolerance, 
          "mmBounds height matches modelBounds height * scale");

    // Test 3: pxBounds scales mmBounds by DPI
    std::printf("--- Test 3: pxBounds scaling ---\n");
    double dpi = 72.0;
    QRectF pxBounds = scene.pxBounds(dpi);
    
    const double kMmPerInch = 25.4;
    const double mmToPx = dpi / kMmPerInch;
    
    expectedWidthMm = mmBounds.width() * mmToPx;
    expectedHeightMm = mmBounds.height() * mmToPx;
    
    tolerance = 0.001 * std::max(expectedWidthMm, expectedHeightMm);
    CHECK(std::abs(pxBounds.width() - expectedWidthMm) < tolerance, 
          "pxBounds width matches mmBounds width * mmToPx");
    CHECK(std::abs(pxBounds.height() - expectedHeightMm) < tolerance, 
          "pxBounds height matches mmBounds height * mmToPx");

    // Test 4: Font substitution detection
    std::printf("--- Test 4: Font substitution ---\n");
    RenderScene scene2;
    RenderPrimitives prims2;
    
    AtomPrim atom3;
    atom3.id = 0;
    atom3.x = 0.0;
    atom3.y = 0.0;
    atom3.label = "C";
    atom3.element = "C";
    prims2.atoms.append(atom3);
    
    DrawingStyle style2;
    style2.fontFamily = "ThisFontDoesNotExist12345";
    style2.fontSize = 10;
    style2.modelToMmScale = 5.08 / 1.5;
    
    scene2.build(prims2, style2, page);
    CHECK(scene2.fontSubstituted(), "fontSubstituted is true for nonexistent font");
    CHECK(scene2.requestedFontFamily() == "ThisFontDoesNotExist12345", 
          "requestedFontFamily matches what we set");
    CHECK(!scene2.resolvedFontFamily().isEmpty(), "resolvedFontFamily is not empty");
    CHECK(scene2.requestedFontFamily() != scene2.resolvedFontFamily(), 
          "requested and resolved font families differ");
    CHECK(!scene2.fontWarnings().isEmpty(), "fontWarnings is non-empty");

    // Test 5: No font substitution for real font
    std::printf("--- Test 5: No font substitution for real font ---\n");
    RenderScene scene3;
    RenderPrimitives prims3;
    
    AtomPrim atom4;
    atom4.id = 0;
    atom4.x = 0.0;
    atom4.y = 0.0;
    atom4.label = "C";
    atom4.element = "C";
    prims3.atoms.append(atom4);
    
    DrawingStyle style3;
    // Arial is not installed on every Linux machine; fall back to whatever
    // family the system resolves for the default font.
    style3.fontFamily = QFontDatabase::families().contains("Arial")
        ? QStringLiteral("Arial") : QFontInfo(QFont()).family();
    style3.fontSize = 10;
    style3.modelToMmScale = 5.08 / 1.5;
    
    scene3.build(prims3, style3, page);
    CHECK(!scene3.fontSubstituted(), "fontSubstituted is false for real font");

    // Test 6: paint on QImage does not crash
    std::printf("--- Test 6: paint on QImage ---\n");
    QImage image(100, 100, QImage::Format_ARGB32);
    image.fill(Qt::white);
    
    QPainter painter(&image);
    bool painterActive = painter.isActive();
    CHECK(painterActive, "QPainter is active on QImage");
    
    scene.paint(&painter);
    painter.end();
    
    CHECK(!image.isNull(), "QImage is still valid after painting");

    // Test 7: clear resets bounds and font tracking
    std::printf("--- Test 7: clear resets state ---\n");
    RenderScene scene4;
    scene4.build(prims, style, page);
    CHECK(scene4.modelBounds().width() > 0.0, "modelBounds has non-zero width before clear");
    
    scene4.clear();
    CHECK(scene4.modelBounds().isEmpty(), "modelBounds is empty after clear");
    CHECK(scene4.requestedFontFamily().isEmpty(), "requestedFontFamily is empty after clear");
    CHECK(scene4.resolvedFontFamily().isEmpty(), "resolvedFontFamily is empty after clear");
    CHECK(!scene4.fontSubstituted(), "fontSubstituted is false after clear");
    CHECK(scene4.fontWarnings().isEmpty(), "fontWarnings is empty after clear");

    // Test 8: build with more complex primitives
    std::printf("--- Test 8: build with complex primitives ---\n");
    RenderScene scene5;
    RenderPrimitives prims5;
    
    // Add 3 atoms in a triangle
    AtomPrim atom5;
    atom5.id = 0;
    atom5.x = 0.0;
    atom5.y = 0.0;
    atom5.label = "C";
    atom5.element = "C";
    prims5.atoms.append(atom5);
    
    AtomPrim atom6;
    atom6.id = 1;
    atom6.x = 1.5;
    atom6.y = 0.0;
    atom6.label = "C";
    atom6.element = "C";
    prims5.atoms.append(atom6);
    
    AtomPrim atom7;
    atom7.id = 2;
    atom7.x = 0.75;
    atom7.y = 1.3;
    atom7.label = "C";
    atom7.element = "C";
    prims5.atoms.append(atom7);
    
    // Add 3 bonds (triangle)
    BondPrim bond2;
    bond2.id = 0;
    bond2.begin = 0;
    bond2.end = 1;
    bond2.type = 1;
    prims5.bonds.append(bond2);
    
    BondPrim bond3;
    bond3.id = 1;
    bond3.begin = 1;
    bond3.end = 2;
    bond3.type = 1;
    prims5.bonds.append(bond3);
    
    BondPrim bond4;
    bond4.id = 2;
    bond4.begin = 2;
    bond4.end = 0;
    bond4.type = 1;
    prims5.bonds.append(bond4);
    
    built = scene5.build(prims5, style, page);
    CHECK(built, "build returns true with complex primitives");
    
    const QRectF& bounds5 = scene5.modelBounds();
    CHECK(!bounds5.isEmpty(), "modelBounds is non-empty for complex primitives");

    // Test 9: PngExporter actually applies modelToMmScale when painting,
    // not just when allocating the image. Regression test for a real bug:
    // the exporter's painter transform used to be a bare Y-flip with no
    // magnification at all, so painted content came out ~1/modelToMmScale
    // the size the allocated canvas expected (here, modelToMmScale is
    // 5.08/1.5 =~ 3.39x) -- everything exported miniature and offset
    // instead of filling the frame.
    std::printf("--- Test 9: PngExporter applies modelToMmScale to painted content ---\n");
    {
        QTemporaryDir dir;
        QString pngPath = dir.filePath("scale_check.png");
        PngExporter exporter;
        exporter.setResolution(300);
        bool exported = exporter.exportToFile(scene5, pngPath);
        CHECK(exported, "PngExporter::exportToFile succeeds");

        QImage img(pngPath);
        CHECK(!img.isNull(), "exported PNG loads back as a valid image");

        int minX = img.width(), maxX = -1, minY = img.height(), maxY = -1;
        for (int y = 0; y < img.height(); ++y) {
            for (int x = 0; x < img.width(); ++x) {
                if (img.pixelColor(x, y) != Qt::white) {
                    if (x < minX) minX = x;
                    if (x > maxX) maxX = x;
                    if (y < minY) minY = y;
                    if (y > maxY) maxY = y;
                }
            }
        }
        bool foundPaintedContent = maxX >= minX && maxY >= minY;
        CHECK(foundPaintedContent, "image contains non-background (painted) pixels");

        if (foundPaintedContent) {
            int paintedWidthPx = maxX - minX + 1;
            // Expected: modelBounds width (1.5 units) * modelToMmScale (~3.39)
            // * dpi/25.4 (300/25.4 =~ 11.8) =~ 60px. A bug that skips
            // modelToMmScale entirely would produce ~1.5 * 11.8 =~ 18px --
            // well below this floor.
            CHECK(paintedWidthPx > 40, "painted content spans the full scaled width, not ~1/3.39 of it");
        }
    }

    // Test 10: export stays inside the frame wherever the scene sits.
    std::printf("--- Test 10: PNG/SVG export frames a scene that is away from the model origin ---\n");
    {
        const double offsets[][2] = {{0.0, 0.0}, {0.0, -0.75}, {10.0, 7.0}, {-7.0, -9.0}};
        for (const auto& off : offsets) {
            RenderPrimitives p;
            const double pts[3][2] = {{off[0] + 3.0, off[1]}, {off[0], off[1]}, {off[0], off[1] + 1.5}};
            for (int i = 0; i < 3; ++i) {
                AtomPrim a; a.id = i; a.x = pts[i][0]; a.y = pts[i][1]; a.element = "C";
                p.atoms.append(a);
            }
            for (int i = 0; i < 2; ++i) {
                BondPrim b; b.id = i; b.begin = i; b.end = i + 1; b.type = 1;
                p.bonds.append(b);
            }
            RenderScene s;
            s.build(p, style, page);

            auto inkBox = [](const QImage& img, int& minX, int& maxX, int& minY, int& maxY) {
                minX = img.width(); maxX = -1; minY = img.height(); maxY = -1;
                for (int y = 0; y < img.height(); ++y)
                    for (int x = 0; x < img.width(); ++x) {
                        if (img.pixelColor(x, y) != Qt::white) {
                            minX = qMin(minX, x); maxX = qMax(maxX, x);
                            minY = qMin(minY, y); maxY = qMax(maxY, y);
                        }
                    }
            };

            QTemporaryDir dir;
            const QString pngPath = dir.filePath("offset.png");
            PngExporter png;
            png.setResolution(300);
            png.exportToFile(s, pngPath);
            QImage img(pngPath);
            int minX, maxX, minY, maxY;
            inkBox(img, minX, maxX, minY, maxY);
            // 3.0 x 1.5 model units at 300 dpi is about 120 x 60 px.
            CHECK(maxX - minX > img.width() * 0.9 && maxY - minY > img.height() * 0.9,
                  "PNG: both bonds are drawn across the full frame");

            const QString svgPath = dir.filePath("offset.svg");
            SvgExporter svg;
            svg.exportToFile(s, svgPath);
            QSvgRenderer renderer(svgPath);
            QImage svgImg(240, 120, QImage::Format_ARGB32);
            svgImg.fill(Qt::white);
            { QPainter sp(&svgImg); renderer.render(&sp); }
            inkBox(svgImg, minX, maxX, minY, maxY);
            CHECK(renderer.isValid() && maxX - minX > svgImg.width() * 0.9 && maxY - minY > svgImg.height() * 0.9,
                  "SVG: both bonds are visible across the full viewBox");
        }
    }

    // Test 11: atom labels reach the exported file at a readable size.
    std::printf("--- Test 11: PNG/SVG export draws atom labels ---\n");
    {
        RenderPrimitives p;
        AtomPrim o; o.id = 0; o.x = 4.0; o.y = 2.0; o.element = "O"; o.label = "O";
        p.atoms.append(o);
        RenderScene s;
        s.build(p, style, page);

        auto inkBox = [](const QImage& img, int& minX, int& maxX, int& minY, int& maxY) {
            minX = img.width(); maxX = -1; minY = img.height(); maxY = -1;
            for (int y = 0; y < img.height(); ++y)
                for (int x = 0; x < img.width(); ++x)
                    if (qGray(img.pixel(x, y)) < 128) {
                        minX = qMin(minX, x); maxX = qMax(maxX, x);
                        minY = qMin(minY, y); maxY = qMax(maxY, y);
                    }
        };

        QTemporaryDir dir;
        const QString pngPath = dir.filePath("label.png");
        PngExporter png;
        png.setResolution(300);
        CHECK(png.exportToFile(s, pngPath), "PNG export succeeds");
        QImage img(pngPath);
        int minX, maxX, minY, maxY;
        inkBox(img, minX, maxX, minY, maxY);
        CHECK(maxX >= minX, "PNG: the O label is drawn");
        // 10 pt at 300 dpi is about 42 px per em; a capital O is roughly 30 px tall.
        const int h = maxY - minY + 1;
        CHECK(h > 15 && h < 60, "PNG: the label is drawn at its point size");
        CHECK(minX > 0 && minY > 0 && maxX < img.width() - 1 && maxY < img.height() - 1,
              "PNG: the label is not clipped by the frame");

        const QString svgPath = dir.filePath("label.svg");
        SvgExporter svg;
        CHECK(svg.exportToFile(s, svgPath), "SVG export succeeds");
        QSvgRenderer renderer(svgPath);
        QImage svgImg(renderer.defaultSize() * 4, QImage::Format_ARGB32);
        svgImg.fill(Qt::white);
        { QPainter sp(&svgImg); renderer.render(&sp); }
        inkBox(svgImg, minX, maxX, minY, maxY);
        CHECK(renderer.isValid() && maxX >= minX, "SVG: the O label is drawn");

        const QString pdfPath = dir.filePath("label.pdf");
        PdfExporter pdf;
        CHECK(pdf.exportToFile(s, pdfPath), "PDF export succeeds");
        QFile pf(pdfPath);
        CHECK(pf.open(QIODevice::ReadOnly) && pf.read(5) == "%PDF-", "PDF: the file has a PDF header");
    }

    // Test 12: outer double/triple bond offset lines on unlabelled carbons stay unclipped.
    std::printf("--- Test 12: outer triple-bond offset lines included in bounds ---\n");
    {
        RenderPrimitives p;
        // Bent carbon chain with a horizontal triple bond along the top edge (y = 1.5):
        // the upper offset line sits at y = 1.5 + 0.15 = 1.65, above any atom center.
        const double pts[3][2] = {{0.0, 0.0}, {0.75, 1.5}, {2.25, 1.5}};
        for (int i = 0; i < 3; ++i) {
            AtomPrim a; a.id = i; a.x = pts[i][0]; a.y = pts[i][1];
            a.element = "C"; a.label = "C";
            p.atoms.append(a);
        }
        BondPrim b0; b0.id = 0; b0.begin = 0; b0.end = 1; b0.type = 1;
        BondPrim b1; b1.id = 1; b1.begin = 1; b1.end = 2; b1.type = 3;
        p.bonds.append(b0);
        p.bonds.append(b1);

        RenderScene s;
        CHECK(s.build(p, style, page), "scene builds with outer horizontal triple bond");
        CHECK(s.modelBounds().bottom() > 1.65,
              "modelBounds includes outer triple-bond offset line (+0.15 model units) plus stroke");

        QTemporaryDir dir;
        const QString pngPath = dir.filePath("triple_edge.png");
        PngExporter png;
        png.setResolution(300);
        CHECK(png.exportToFile(s, pngPath), "PNG export of outer triple bond succeeds");
        QImage img(pngPath);
        bool topRowClear = true;
        bool bottomRowClear = true;
        for (int x = 0; x < img.width(); ++x) {
            if (qGray(img.pixel(x, 0)) < 128) { topRowClear = false; break; }
        }
        for (int x = 0; x < img.width(); ++x) {
            if (qGray(img.pixel(x, img.height() - 1)) < 128) { bottomRowClear = false; break; }
        }
        CHECK(!img.isNull() && topRowClear && bottomRowClear,
              "PNG top and bottom pixel rows are unclipped past outer triple-bond line");
    }

    // Test 13: Export preserves +Y-down canvas orientation (no vertical stereocenter flip)
    // and resolves collapsed superatom bonds cleanly when AtomId == 1 exists.
    std::printf("--- Test 13: Y-down orientation preserved & disjoint superatom bond rendered ---\n");
    {
        RenderPrimitives p;
        // Wide horizontal bar at top (y = -2.0) and single stem at bottom (y = +2.0)
        AtomPrim t0; t0.id = 1; t0.x = -5.0; t0.y = -2.0; t0.element = "C"; t0.label = "C";
        AtomPrim t1; t1.id = 2; t1.x =  0.0; t1.y = -2.0; t1.element = "C"; t1.label = "C";
        AtomPrim t2; t2.id = 3; t2.x =  5.0; t2.y = -2.0; t2.element = "C"; t2.label = "C";
        AtomPrim btm; btm.id = 1; btm.x = 0.0; btm.y = 2.0; btm.isSgroup = true; btm.label = "Me";
        p.atoms.append(t0); p.atoms.append(t1); p.atoms.append(t2); p.atoms.append(btm);

        BondPrim bTopL; bTopL.id = 1; bTopL.begin = 1; bTopL.end = 2; bTopL.type = 1;
        BondPrim bTopR; bTopR.id = 2; bTopR.begin = 2; bTopR.end = 3; bTopR.type = 1;
        BondPrim bStem; bStem.id = 3; bStem.begin = 2; bStem.end = 1; bStem.type = 1; bStem.endIsSgroup = true;
        p.bonds.append(bTopL); p.bonds.append(bTopR); p.bonds.append(bStem);

        SgroupPrim sg; sg.id = 1; sg.label = "Me"; sg.x = 0.0; sg.y = 2.0; sg.attachAtomId = 2;
        p.sgroups.append(sg);

        RenderScene s;
        CHECK(s.build(p, style, page), "T-shaped scene with collapsed superatom builds");
        QTemporaryDir dir;
        const QString pngPath = dir.filePath("ydown_t.png");
        PngExporter png;
        png.setResolution(150);
        CHECK(png.exportToFile(s, pngPath), "PNG export of T-shaped scene succeeds");
        QImage img(pngPath);
        int topQuarterMinX = img.width(), topQuarterMaxX = -1;
        int botQuarterMinX = img.width(), botQuarterMaxX = -1;
        for (int y = 0; y < img.height() / 3; ++y) {
            for (int x = 0; x < img.width(); ++x) {
                if (qGray(img.pixel(x, y)) < 200) {
                    topQuarterMinX = std::min(topQuarterMinX, x);
                    topQuarterMaxX = std::max(topQuarterMaxX, x);
                }
            }
        }
        for (int y = (img.height() * 2) / 3; y < img.height(); ++y) {
            for (int x = 0; x < img.width(); ++x) {
                if (qGray(img.pixel(x, y)) < 200) {
                    botQuarterMinX = std::min(botQuarterMinX, x);
                    botQuarterMaxX = std::max(botQuarterMaxX, x);
                }
            }
        }
        int midStemInkPixels = 0;
        for (int y = img.height() / 3; y < (img.height() * 2) / 3; ++y) {
            for (int x = img.width() / 4; x < (img.width() * 3) / 4; ++x) {
                if (qGray(img.pixel(x, y)) < 200) ++midStemInkPixels;
            }
        }
        const int topSpan = topQuarterMaxX - topQuarterMinX;
        const int botSpan = botQuarterMaxX - botQuarterMinX;
        CHECK(topSpan > botSpan && botQuarterMaxX >= botQuarterMinX,
              "wide y=-2.0 bar renders at the top of PNG and collapsed superatom renders at the bottom");
        CHECK(midStemInkPixels > 0,
              "connecting stem bond between molecule and collapsed superatom renders ink in middle corridor");
    }

    // Test 14: R-group atom label remains legible (not obliterated by badge) & PngExporter guards extreme DPI
    std::printf("--- Test 14: R-group badge legibility, multitail bounds, and PngExporter DPI guard ---\n");
    {
        RenderPrimitives p;
        AtomPrim rg;
        rg.id = 1;
        rg.x = 0.0;
        rg.y = 0.0;
        rg.label = QStringLiteral("R1");
        rg.element = QStringLiteral("R1");
        rg.isRGroup = true;
        p.atoms.append(rg);

        MultitailArrowPrim ma;
        ma.id = 1;
        ma.headX = 2.0;
        ma.headY = 0.0;
        ma.height = 4.5;
        ma.headOffsetX = 3.0;
        ma.headOffsetY = 0.0;
        ma.tails.append(QPointF(-1.0, 2.0));
        p.multitailArrows.append(ma);

        DrawingStyle colorStyle = style;
        colorStyle.monochrome = false;
        RenderScene s;
        CHECK(s.build(p, colorStyle, page), "scene with R-group atom and multitail arrow builds");
        CHECK(s.modelBounds().right() >= 5.0 && s.modelBounds().bottom() >= 4.5,
              "modelBounds covers multitail arrow head offset and spine height");

        QTemporaryDir dir;
        PngExporter badPng;
        badPng.setResolution(100000);
        CHECK(!badPng.exportToFile(s, dir.filePath("huge.png")),
              "PngExporter rejects out-of-range DPI cleanly without overflow");

        PngExporter okPng;
        okPng.setResolution(300);
        const QString rgPath = dir.filePath("rgroup.png");
        CHECK(okPng.exportToFile(s, rgPath), "PngExporter renders R-group + multitail scene at 300 DPI");
        QImage img(rgPath);
        int whiteInterior = 0, purpleInk = 0;
        for (int y = 0; y < img.height(); ++y) {
            for (int x = 0; x < img.width() / 2; ++x) {
                const QColor c = img.pixelColor(x, y);
                if (c.red() > 245 && c.green() > 245 && c.blue() > 245) ++whiteInterior;
                if (c.blue() > c.green() + 30 && c.red() < 200) ++purpleInk;
            }
        }
        CHECK(!img.isNull() && whiteInterior > 20 && purpleInk > 10,
              "R-group badge renders purple stroke/text over white interior instead of solid obliterating circle");
    }

    // Multitail head bounds and the zero-offset spine case.
    {
        RenderPrimitives p;
        MultitailArrowPrim ma{};
        ma.height = 4.0;
        ma.headOffsetX = 3.0;
        ma.headOffsetY = -4.0;
        p.multitailArrows.append(ma);
        RenderScene s;
        CHECK(s.build(p, style, page), "diagonal multitail arrow builds");
        const QRectF bounds = s.modelBounds();
        CHECK(bounds.right() > 3.0 && bounds.right() < 3.15 && bounds.top() < -4.0 && bounds.top() > -4.15,
              "multitail arrow bounds end at the tip and its stroke");
        // The vertical head has wings extending past both sides of its shaft.
        p.multitailArrows[0].headOffsetX = 0.0;
        DrawingStyle arrowStyle = style;
        arrowStyle.bondLength = 0.5;
        CHECK(s.build(p, arrowStyle, page), "vertical multitail arrow builds");
        CHECK(s.modelBounds().left() < -0.3 && s.modelBounds().right() > 0.3,
              "multitail arrow bounds include both wings and their stroke");
        p.multitailArrows[0].headOffsetY = 0.0;
        CHECK(s.build(p, arrowStyle, page), "spine-only multitail arrow builds");
        CHECK(s.modelBounds().top() <= 0.0 && s.modelBounds().top() > -0.3
                  && s.modelBounds().bottom() >= 4.0 && s.modelBounds().bottom() < 4.3
                  && s.modelBounds().width() < 0.6,
              "zero head offset bounds only the spine");
    }

    {
        RenderPrimitives p;
        BracketPrim bracket;
        bracket.minX = bracket.minY = 0;
        bracket.maxX = 1e7;
        bracket.maxY = 1;
        p.brackets.append(bracket);
        RenderScene s;
        CHECK(s.build(p, style, page), "scene wider than the SVG limit builds");
        QTemporaryDir dir;
        SvgExporter svg;
        const QString path = dir.filePath("oversize.svg");
        CHECK(dir.isValid() && !svg.exportToFile(s, path) && !svg.lastError().isEmpty()
                  && !QFile::exists(path), "oversize SVG fails without creating a clipped file");

        PdfExporter pdf;
        PageSettings hugePage = page;
        hugePage.widthMm = 8000.0;
        hugePage.heightMm = 4000.0;
        RenderPrimitives smallPrims;
        AtomPrim c0; c0.id = 0; c0.x = 0.0; c0.y = 0.0; c0.element = "C"; c0.label = "C";
        AtomPrim c1; c1.id = 1; c1.x = 1.5; c1.y = 0.0; c1.element = "O"; c1.label = "O";
        BondPrim b01; b01.id = 0; b01.begin = 0; b01.end = 1; b01.type = 1;
        smallPrims.atoms.append(c0);
        smallPrims.atoms.append(c1);
        smallPrims.bonds.append(b01);
        RxnArrowPrim arr;
        arr.id = 0; arr.p1x = 0.0; arr.p1y = 0.0; arr.p2x = 3.0; arr.p2y = 0.0;
        arr.mode = QStringLiteral("filled-triangle");
        smallPrims.rxnArrows.append(arr);
        RenderScene arrowScene;
        CHECK(arrowScene.build(smallPrims, style, hugePage), "scene with horizontal reaction arrow builds");
        CHECK(arrowScene.modelBounds().height() > 0.25,
              "horizontal reaction arrow bounds include filled-triangle arrowhead wings");
        const QString pdfPath = dir.filePath("capped_mediabox.pdf");
        CHECK(pdf.exportToFile(arrowScene, pdfPath) && QFileInfo(pdfPath).size() > 100,
              "PdfExporter caps >5080 mm pages within PDF 1.4 MediaBox limit and exports cleanly");

        // R-group range label bounds scale pt->model units rather than inflating bounds ~10x
        RenderPrimitives rgRangePrims;
        AtomPrim rgA0; rgA0.id = 10; rgA0.x = 0.0; rgA0.y = 0.0; rgA0.element = "C"; rgA0.label = "C";
        AtomPrim rgA1; rgA1.id = 11; rgA1.x = 1.5; rgA1.y = 0.0; rgA1.element = "O"; rgA1.label = "O";
        BondPrim rgB; rgB.id = 1; rgB.begin = 10; rgB.end = 11; rgB.type = 1;
        rgRangePrims.atoms.append(rgA0);
        rgRangePrims.atoms.append(rgA1);
        rgRangePrims.bonds.append(rgB);
        RGroupPrim rgDef;
        rgDef.number = 1;
        rgDef.range = QStringLiteral("1-3");
        rgDef.members.append(RGroupMemberPrim{0, {10, 11}});
        rgRangePrims.rgroups.append(rgDef);
        RenderScene rgRangeScene;
        CHECK(rgRangeScene.build(rgRangePrims, style, page) && rgRangeScene.modelBounds().width() < 8.0,
              "R-group range label bounds convert text points to model units without 10x inflation");

        // PngExporter downscales raster DPI cleanly on wide ±5000 canvas scenes within 16384 px
        RenderPrimitives widePrims;
        AtomPrim w0; w0.id = 0; w0.x = -900.0; w0.y = 0.0; w0.element = "C"; w0.label = "C";
        AtomPrim w1; w1.id = 1; w1.x = 900.0; w1.y = 10.0; w1.element = "O"; w1.label = "O";
        BondPrim wb; wb.id = 0; wb.begin = 0; wb.end = 1; wb.type = 1;
        widePrims.atoms.append(w0);
        widePrims.atoms.append(w1);
        widePrims.bonds.append(wb);
        RenderScene wideScene;
        PngExporter widePng;
        widePng.setResolution(300);
        const QString widePngPath = dir.filePath("wide_canvas.png");
        CHECK(wideScene.build(widePrims, style, page) && widePng.exportToFile(wideScene, widePngPath),
              "PngExporter automatically downscales wide canvas scenes instead of failing >16384 px");
        QImage wideImg(widePngPath);
        CHECK(!wideImg.isNull() && wideImg.width() <= 16384 && wideImg.height() <= 16384,
              "downscaled wide PNG stays within 16384 px raster dimension cap");
    }

    // Test 15: text annotation bounds, arrow-kind bounds, background fallback, write failures
    std::printf("--- Test 15: text/arrow export fixes and exporter error paths ---\n");
    {
        QTemporaryDir dir;
        CHECK(dir.isValid(), "temp dir for Test 15");

        auto textScene = [&](const QString& content, RenderScene& out) {
            RenderPrimitives p;
            TextPrim t; t.id = 0; t.x = 10.0; t.y = 10.0; t.content = content; t.bold = false; t.italic = false;
            p.texts.append(t);
            return out.build(p, style, page);
        };
        RenderScene oneLine, threeLines;
        CHECK(textScene(QStringLiteral("Hello"), oneLine) && textScene(QStringLiteral("Hello\nHello\nHello"), threeLines),
              "text-only scenes build");
        CHECK(oneLine.modelBounds().left() > 9.0 && oneLine.modelBounds().left() <= 10.0,
              "text annotation bounds are left-anchored at x, not centred");
        CHECK(threeLines.modelBounds().height() > oneLine.modelBounds().height() * 2.0,
              "multi-line text bounds cover every line");

        auto arrowScene = [&](const QString& mode, RenderScene& out) {
            RenderPrimitives p;
            RxnArrowPrim a; a.id = 0; a.p1x = 0.0; a.p1y = 0.0; a.p2x = 3.0; a.p2y = 0.0; a.mode = mode;
            p.rxnArrows.append(a);
            return out.build(p, style, page);
        };
        RenderScene filled, equilibrium, openAngle;
        CHECK(arrowScene(QStringLiteral("filled-triangle"), filled)
                  && arrowScene(QStringLiteral("equilibrium-FF"), equilibrium)
                  && arrowScene(QStringLiteral("open-angle"), openAngle),
              "arrow-kind scenes build");
        // Every head ends at the arrow's own end point, as on the canvas.
        CHECK(filled.modelBounds().right() > 3.0 && filled.modelBounds().right() < 3.15
                  && equilibrium.modelBounds().left() < 0.0 && equilibrium.modelBounds().left() > -0.15,
              "filled arrowheads do not extend past the end points");
        CHECK(equilibrium.modelBounds().height() > 0.4, "equilibrium arrow bounds include the head wings");
        CHECK(openAngle.modelBounds().right() > 3.0 && openAngle.modelBounds().right() < 3.15 &&
                  openAngle.modelBounds().top() < -0.29 &&
                  openAngle.modelBounds().bottom() > 0.29,
              "open-angle arrow places its apex at the endpoint and includes rear wings");

        // ---- What the painted picture holds (points are in model units) ----
        PngExporter painter300;
        painter300.setResolution(300);
        auto inkAt = [](const RenderScene& sc, const QImage& img, double x, double y) {
            const double k = sc.modelToMmScale() * 300.0 / 25.4;
            const int px = qRound((x - sc.modelBounds().left()) * k), py = qRound((y - sc.modelBounds().top()) * k);
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx)
                    if (img.rect().contains(px + dx, py + dy) && qGray(img.pixel(px + dx, py + dy)) < 128) return true;
            return false;
        };
        auto inkInRect = [&](const RenderScene& sc, const QImage& img, double x0, double y0, double x1, double y1) {
            for (double y = y0; y <= y1; y += 0.02)
                for (double x = x0; x <= x1; x += 0.02)
                    if (inkAt(sc, img, x, y)) return true;
            return false;
        };
        {
            const QImage img = painter300.exportToImage(equilibrium);
            CHECK(!img.isNull() && inkAt(equilibrium, img, 1.5, 0.0), "the equilibrium arrow has a shaft");
            CHECK(inkAt(equilibrium, img, 0.30, 0.1) && inkAt(equilibrium, img, 2.70, 0.1),
                  "both equilibrium heads lie inside the arrow");
        }
        // Text beside an arrow: always next to the line, never across it.
        auto textArrow = [&](double x2, double y2, RenderScene& out) {
            RenderPrimitives p;
            RxnArrowPrim a; a.id = 0; a.p1x = 0.0; a.p1y = 0.0; a.p2x = x2; a.p2y = y2;
            a.mode = QStringLiteral("filled-triangle");
            a.conditionsAbove = QStringLiteral("reagent");
            p.rxnArrows.append(a);
            return out.build(p, style, page);
        };
        {
            RenderScene vertical, slanted;
            CHECK(textArrow(0.0, 6.0, vertical) && textArrow(6.0, 6.0, slanted), "arrows with text build");
            const QImage img = painter300.exportToImage(vertical);
            CHECK(!inkInRect(vertical, img, 0.08, 2.0, 0.13, 4.0) && !inkInRect(vertical, img, -1.0, 2.0, -0.08, 4.0)
                      && inkInRect(vertical, img, 0.2, 2.5, 1.5, 3.5),
                  "text of a vertical arrow stands beside the line");
            const QImage diag = painter300.exportToImage(slanted);
            bool clear = true;
            for (double t = 1.5; t < 4.5; t += 0.02)
                if (inkAt(slanted, diag, t + 0.08, t - 0.08) || inkAt(slanted, diag, t - 0.08, t + 0.08)) clear = false;
            CHECK(clear, "text of a slanted arrow does not touch the line");
            CHECK(vertical.modelBounds().right() > 1.0 && vertical.modelBounds().left() > -0.45,
                  "the bounds follow the text to its side of the arrow");
        }
        // Double bond: second line 0.18 from the first and 15% shorter at each end, as on the canvas.
        auto twoCarbons = [&](int order, int aam, const QString& label) {
            RenderPrimitives p;
            AtomPrim a0; a0.id = 1; a0.x = 0.0; a0.y = 0.0; a0.element = label; a0.label = label; a0.aam = aam;
            AtomPrim a1; a1.id = 2; a1.x = 1.5; a1.y = 0.0; a1.element = "C"; a1.label = "C";
            BondPrim b; b.id = 1; b.begin = 1; b.end = 2; b.type = order;
            p.atoms = {a0, a1};
            p.bonds.append(b);
            return p;
        };
        {
            RenderScene s2;
            s2.build(twoCarbons(2, 0, QStringLiteral("C")), style, page);
            const QImage img = painter300.exportToImage(s2);
            CHECK(inkAt(s2, img, 0.75, 0.18) && inkAt(s2, img, 0.28, 0.18) && inkAt(s2, img, 1.22, 0.18),
                  "the second line of a double bond lies 0.18 from the first");
            CHECK(!inkAt(s2, img, 0.14, 0.18) && !inkAt(s2, img, 1.36, 0.18),
                  "the second line of a double bond is shortened at both ends");
        }
        // Map numbers are exported; R/S labels and attachment-point marks are not.
        {
            RenderScene plain, mapped, hetero, heteroMapped, marks;
            plain.build(twoCarbons(1, 0, QStringLiteral("C")), style, page);
            mapped.build(twoCarbons(1, 12, QStringLiteral("C")), style, page);
            hetero.build(twoCarbons(1, 0, QStringLiteral("N")), style, page);
            heteroMapped.build(twoCarbons(1, 12, QStringLiteral("N")), style, page);
            const QImage plainImg = painter300.exportToImage(plain);
            const QImage mappedImg = painter300.exportToImage(mapped);
            CHECK(mapped.modelBounds().width() > plain.modelBounds().width() + 0.1,
                  "the bounds include the map number of a plain carbon");
            CHECK(inkInRect(mapped, mappedImg, -0.9, -0.3, -0.06, 0.3), "a plain carbon shows its map number");
            CHECK(heteroMapped.modelBounds().top() <= hetero.modelBounds().top()
                      && painter300.exportToImage(heteroMapped) != painter300.exportToImage(hetero),
                  "a labelled atom shows its map number");
            RenderPrimitives p = twoCarbons(1, 0, QStringLiteral("N"));
            p.atoms[0].cipLabel = QStringLiteral("R");
            p.atoms[0].attachmentPoints = 1;
            marks.build(p, style, page);
            CHECK(painter300.exportToImage(marks) == painter300.exportToImage(hetero),
                  "R/S labels and attachment-point marks are left out");
            CHECK(!plainImg.isNull(), "setup: the plain picture renders");
        }

        // Curved mechanism arrow with coinciding endpoints still includes control point & head bounds.
        {
            RenderPrimitives p;
            RxnArrowPrim a; a.id = 0; a.p1x = 0.0; a.p1y = 0.0; a.p2x = 0.0; a.p2y = 0.0;
            a.mode = QStringLiteral("curved-mechanism");
            a.hasCurvature = true; a.curvatureX = 0.0; a.curvatureY = -3.0;
            p.rxnArrows.append(a);
            RenderScene curvedLoop;
            CHECK(curvedLoop.build(p, style, page) && curvedLoop.modelBounds().top() <= -3.0,
                  "coincident-endpoint curved arrow includes its control point in bounds");
        }

        // A retrosynthetic arrow too short for a crossbar, far from the origin: the
        // bounds must stay near the arrow and not reach back to (0,0).
        {
            RenderPrimitives p;
            RxnArrowPrim a; a.id = 0; a.p1x = 100.0; a.p1y = 100.0; a.p2x = 100.0001; a.p2y = 100.0;
            a.mode = QStringLiteral("retrosynthetic");
            p.rxnArrows.append(a);
            RenderScene tiny;
            CHECK(tiny.build(p, style, page) && tiny.modelBounds().left() > 90.0 && tiny.modelBounds().top() > 90.0,
                  "a very short retrosynthetic arrow does not stretch the bounds to the origin");
        }

        // An italic annotation builds and exports. Its width is measured with the italic
        // face; whether that differs from the upright face depends on the font, so the
        // width itself is not asserted here.
        {
            RenderPrimitives p;
            TextPrim t; t.id = 0; t.x = 10.0; t.y = 10.0; t.content = QString(60, QLatin1Char('W')); t.bold = false; t.italic = true;
            p.texts.append(t);
            RenderScene italic;
            PngExporter png;
            const QString path = dir.filePath("italic.png");
            CHECK(italic.build(p, style, page) && png.exportToFile(italic, path) && !QImage(path).isNull(),
                  "an italic text annotation builds and exports");
        }

        PngExporter bgPng;
        QVariantMap opts;
        opts["backgroundColor"] = QStringLiteral("not-a-colour");
        bgPng.setExportOptions(opts);
        const QString bgPath = dir.filePath("bad_bg.png");
        CHECK(bgPng.exportToFile(filled, bgPath), "PNG export with an invalid background colour succeeds");
        QImage bgImg(bgPath);
        CHECK(!bgImg.isNull() && bgImg.pixelColor(0, 0) == QColor(Qt::white),
              "invalid PNG background colour falls back to white, not black");

        const QString badSvg = dir.filePath("no_such_dir/out.svg");
        const QString badPdf = dir.filePath("no_such_dir/out.pdf");
        SvgExporter svgBad;
        PdfExporter pdfBad;
        CHECK(!svgBad.exportToFile(filled, badSvg) && !svgBad.lastError().isEmpty(),
              "SVG export to an unwritable path returns false with an error");
        CHECK(!pdfBad.exportToFile(filled, badPdf) && !pdfBad.lastError().isEmpty(),
              "PDF export to an unwritable path returns false with an error");

        PngExporter pngExp;
        const QImage img = pngExp.exportToImage(filled);
        CHECK(!img.isNull() && img.width() > 0 && img.height() > 0 && pngExp.lastError().isEmpty(),
              "PngExporter::exportToImage renders a non-empty QImage");

        // #10: Huge ~304800 mm scene (paintDpi < 1.0) must not crop right/bottom content in exportToImage.
        {
            QImage blackPx(1, 1, QImage::Format_ARGB32);
            blackPx.fill(Qt::black);
            QByteArray blackPng;
            { QBuffer buf(&blackPng); buf.open(QIODevice::WriteOnly); blackPx.save(&buf, "PNG"); }
            RenderPrimitives hp;
            hp.images = {
                ImagePrim{0, 0.0, 0.0, 10000.0, 10000.0, blackPng},
                ImagePrim{1, 80000.0, 80000.0, 10000.0, 10000.0, blackPng},
            };
            RenderScene hugeScene;
            CHECK(hugeScene.build(hp, style, page), "huge ~304800 mm scene builds");
            PngExporter hugePng;
            hugePng.setResolution(300);
            const QImage hugeImg = hugePng.exportToImage(hugeScene);
            CHECK(!hugeImg.isNull() && hugeImg.width() > 4000 && hugeImg.height() > 4000,
                  "huge ~304800 mm scene allocates downscaled raster image");
            const int probeX = (hugeImg.width() * 19) / 20;
            const int probeY = (hugeImg.height() * 19) / 20;
            CHECK(qGray(hugeImg.pixel(probeX, probeY)) < 128,
                  "huge scene with m_dpi*rasterScale < 1 keeps painting aligned to image without right/bottom crop");
        }
    }

    std::printf("\nSummary: %d passed, %d failed.\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
