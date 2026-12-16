// The plain JavaScript helpers behind the main window (js/*.js), run without a window.
#include <cstdio>
#include <QCoreApplication>
#include <QFile>
#include <QJSEngine>

static int g_pass = 0, g_fail = 0;
#define CHECK(cond, name) do { \
    if (cond) { ++g_pass; std::printf("[PASS] %s\n", name); } \
    else { ++g_fail; std::printf("[FAIL] %s (line %d)\n", name, __LINE__); } \
} while (0)

// Loads one helper file; ".pragma library" is QML syntax and is left out.
static bool load(QJSEngine& engine, const QString& name) {
    QFile file(QStringLiteral(SKETCH_SOURCE_DIR "/js/") + name);
    if (!file.open(QIODevice::ReadOnly)) return false;
    QString text = QString::fromUtf8(file.readAll());
    text.remove(QStringLiteral(".pragma library"));
    const QJSValue result = engine.evaluate(text, name);
    if (result.isError()) std::printf("%s: %s\n", qPrintable(name), qPrintable(result.toString()));
    return !result.isError();
}

static QString run(QJSEngine& engine, const char* code) {
    return engine.evaluate(QString::fromUtf8(code)).toString();
}

static void test_pageSizes() {
    QJSEngine js;
    CHECK(load(js, QStringLiteral("PageSizes.js")), "PageSizes.js loads");
    CHECK(run(js, "nameFor(210, 297)") == QLatin1String("A4"), "210 x 297 is A4");
    CHECK(run(js, "nameFor(215.9, 279.4)") == QLatin1String("Letter"), "215.9 x 279.4 is Letter");
    CHECK(run(js, "nameFor(297, 210)").isEmpty(), "a landscape page is not reported as the portrait one");
    CHECK(run(js, "nameFor(180, 120)").isEmpty(), "a custom page has no name");
    CHECK(run(js, "label(297, 210)") == QLatin1String("A4 landscape"), "label of a landscape page");
    CHECK(run(js, "label(180, 120.5)") == QString::fromUtf8("180 × 120.5 mm"), "label of a custom page");
    CHECK(run(js, "names().length === 4 && names().every(n => nameFor(sizeMm(n).w, sizeMm(n).h) === n)") == QLatin1String("true"),
          "every name gives a size that has that name");
}

static void test_recentFiles() {
    QJSEngine js;
    CHECK(load(js, QStringLiteral("RecentFiles.js")), "RecentFiles.js loads");
    CHECK(run(js, "parse('').length + parse('[]').length + parse('not json').length + parse('{}').length") == QLatin1String("0"),
          "an empty or damaged setting gives an empty list");
    CHECK(run(js, "parse(add(add('[]', 'file:///a|b.mol'), 'file:///c.mol')).join(' ; ')")
              == QLatin1String("file:///c.mol ; file:///a%7Cb.mol"), "a | in a name does not split the entry");
    CHECK(run(js, "parse(add(add('[]', 'file:///a|b.mol'), 'file:///a%7Cb.mol')).length") == QLatin1String("1"),
          "both spellings of | are one file");
    CHECK(run(js, "displayName('file:///x/a%7Cb.mol')") == QLatin1String("a|b.mol"), "the menu shows the | again");
    CHECK(run(js, "parse(add(add(add('[]', 'a'), 'b'), 'a')).join()") == QLatin1String("a,b"), "a file is listed once");
    CHECK(run(js, "let s = '[]'; for (const f of 'abcdefg') s = add(s, f); parse(s).join()") == QLatin1String("g,f,e,d,c"),
          "five files are kept");
    CHECK(run(js, "parse(remove(add(add('[]', 'a'), 'b'), 'a')).join()") == QLatin1String("b"), "a file can be removed");
    CHECK(run(js, "parse(fromJoined('file:///a%7Cb.mol|file:///c%20d.mol')).join(' ; ')")
              == QLatin1String("file:///a%7Cb.mol ; file:///c%20d.mol"), "the old joined setting is converted");
    CHECK(run(js, "fromJoined('')") == QLatin1String("[]"), "an empty old setting gives an empty list");
    CHECK(run(js, "displayName('file:///x/c%20d.mol')") == QLatin1String("c d.mol"), "the menu shows the file name");
}

int main(int argc, char** argv) {
    QCoreApplication app(argc, argv);
    test_pageSizes();
    test_recentFiles();
    std::printf("\nSummary: %d passed, %d failed.\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
