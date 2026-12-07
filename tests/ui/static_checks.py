import glob
import os
import re
import sys
import xml.etree.ElementTree as ET

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RULES = []


def rule(fn):
    RULES.append(fn)
    return fn


def read(relpath):
    path = os.path.join(ROOT, relpath.replace("/", os.sep))
    with open(path, encoding="utf-8") as f:
        return f.read()


def all_qml_files():
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d != "build" and not d.startswith(".")]
        for fn in filenames:
            if fn.endswith(".qml"):
                rel = os.path.relpath(os.path.join(dirpath, fn), ROOT).replace("\\", "/")
                out.append(rel)
    return sorted(out)


@rule
def iconcell_exposes_checked_state():
    src = read("components/IconCell.qml")
    assert "Accessible.checkable: true" in src and "Accessible.checked: root.selected" in src


@rule
def native_text_rendering():
    assert "setTextRenderType(QQuickWindow::NativeTextRendering)" in read("src/app/main.cpp")


@rule
def no_press_scale_or_rest_opacity():
    assert "scale:" not in read("components/IconCell.qml")
    for rel in all_qml_files():
        src = read(rel)
        assert "restOpacity" not in src and "hoverOpacity" not in src, f"stale opacity token in {rel}"


@rule
def icon_fills_uniform():
    bad = []
    for p in glob.glob(os.path.join(ROOT, "icons", "*.svg")):
        with open(p, encoding="utf-8") as f:
            if "#605e5c" in f.read().lower():
                bad.append(os.path.basename(p))
    assert not bad, f"light-fill icons remain: {bad}"


@rule
def toolpanel_has_no_text_icons():
    src = read("ToolPanel.qml")
    bad = [m for m in re.findall(r'icon:\s*"([^"]+)"', src) if not m.endswith(".svg")]
    assert not bad, f"text placeholders still used as icons: {bad}"
    assert 'glyph: "S&S"' not in src


NEW_ICONS = ["select-ring.svg", "select-chain.svg", "text-numbering.svg", "pyridine.svg", "salts-solvents.svg"]


@rule
def new_icons_follow_spec():
    # Only the icons this plan adds; legacy icons may use other viewBoxes.
    for name in NEW_ICONS:
        text = read("icons/" + name)
        root = ET.fromstring(text)
        assert root.attrib.get("viewBox") == "0 0 48 48", f"{name}: viewBox {root.attrib.get('viewBox')!r}"
        assert "#605e5c" not in text.lower(), f"{name}: light fill"
        assert "<text" not in text, f"{name}: uses <text>; draw glyphs as paths"


@rule
def reaction_tools_not_in_menu():
    assert "RXN_ARROW" not in read("AppMenus.qml")


@rule
def charge_not_in_status_bar():
    assert "CHARGE_PLUS" not in read("MainWindow.qml")


@rule
def query_menu_gone():
    src = read("AppMenus.qml")
    assert 'text: "Query"' not in src and 'ATOM_A"' not in src


@rule
def status_bar_not_monospace():
    src = read("MainWindow.qml")
    assert '"Tool: "' not in src and '"Atoms: "' not in src


@rule
def no_settings_in_toolbar():
    tb = read("MainToolbar.qml")
    assert "letterSpacing" not in tb and "pageSizeCombo" not in tb and "stereoFlagsCombo" not in tb
    assert "pageSizeCombo" not in read("MainWindow.qml")


@rule
def palette_names_match_menus():
    src = read("CommandPalette.qml")
    assert '"Copy:' not in src and '"Tools: Compare Similarity' in src


def main():
    failed = 0
    for fn in RULES:
        try:
            fn()
            print(f"PASS {fn.__name__}")
        except Exception as e:
            print(f"FAIL {fn.__name__} - {e}")
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
