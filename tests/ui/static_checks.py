import glob
import os
import re
import sys
import xml.etree.ElementTree as ET


def require(condition, message=""):
    """Fail the current check. Unlike assert, this still runs under python -O."""
    if not condition:
        raise AssertionError(message)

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
    excluded = {"dist", "archive", "indigo", "imago", "zlib", "Testing"}
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [
            d for d in dirnames
            if not d.startswith("build") and not d.startswith(".") and d not in excluded
        ]
        for fn in filenames:
            if fn.endswith(".qml"):
                rel = os.path.relpath(os.path.join(dirpath, fn), ROOT).replace("\\", "/")
                out.append(rel)
    return sorted(out)


@rule
def iconcell_exposes_checked_state():
    src = read("components/IconCell.qml")
    require("Accessible.checkable: true" in src and "Accessible.checked: root.selected" in src)


@rule
def native_text_rendering():
    require("setTextRenderType(QQuickWindow::NativeTextRendering)" in read("src/app/main.cpp"))


@rule
def no_press_scale_or_rest_opacity():
    require("scale:" not in read("components/IconCell.qml"))
    for rel in all_qml_files():
        src = read(rel)
        require("restOpacity" not in src and "hoverOpacity" not in src, f"stale opacity token in {rel}")


@rule
def icon_fills_uniform():
    bad = []
    for p in glob.glob(os.path.join(ROOT, "icons", "*.svg")):
        with open(p, encoding="utf-8") as f:
            if "#605e5c" in f.read().lower():
                bad.append(os.path.basename(p))
    require(not bad, f"light-fill icons remain: {bad}")


@rule
def toolpanel_has_no_text_icons():
    src = read("ToolPanel.qml")
    bad = [m for m in re.findall(r'icon:\s*"([^"]+)"', src) if not m.endswith(".svg")]
    require(not bad, f"text placeholders still used as icons: {bad}")
    require('glyph: "S&S"' not in src)


NEW_ICONS = ["select-ring.svg", "select-chain.svg", "text-numbering.svg", "pyridine.svg", "salts-solvents.svg"]


@rule
def new_icons_follow_spec():
    # Only the icons this plan adds; legacy icons may use other viewBoxes.
    for name in NEW_ICONS:
        text = read("icons/" + name)
        root = ET.fromstring(text)
        require(root.attrib.get("viewBox") == "0 0 48 48", f"{name}: viewBox {root.attrib.get('viewBox')!r}")
        require("#605e5c" not in text.lower(), f"{name}: light fill")
        require("<text" not in text, f"{name}: uses <text>; draw glyphs as paths")


@rule
def reaction_tools_not_in_menu():
    require("RXN_ARROW" not in read("AppMenus.qml"))


@rule
def charge_not_in_status_bar():
    require("CHARGE_PLUS" not in read("MainWindow.qml"))


@rule
def query_menu_gone():
    src = read("AppMenus.qml")
    require('text: "Query"' not in src and 'ATOM_A"' not in src)


@rule
def status_bar_not_monospace():
    src = read("MainWindow.qml")
    require('"Tool: "' not in src and '"Atoms: "' not in src)


@rule
def no_settings_in_toolbar():
    tb = read("MainToolbar.qml")
    require("letterSpacing" not in tb and "pageSizeCombo" not in tb and "stereoFlagsCombo" not in tb)
    require("pageSizeCombo" not in read("MainWindow.qml"))


@rule
def palette_names_match_menus():
    src = read("CommandPalette.qml")
    require('"Copy:' not in src and '"Tools: Compare Similarity' in src)


@rule
def menubar_popup_closes_on_item_click():
    menu_item = read("components/AppMenuBarItem.qml")
    require("function close() { popup.close() }" in menu_item)
    tool_panel = read("ToolPanel.qml")
    require("function close() { templatesPopup.close() }" in tool_panel)


@rule
def property_panel_body_is_scrollable():
    panel = read("PropertyPanel.qml")
    require("ScrollView {" in panel and "id: propScroll" in panel)


@rule
def tool_labels_cover_all_palette_tools():
    labels_js = read("js/ToolLabels.js")
    declared = set(re.findall(r"^\s*([A-Za-z0-9_]+)\s*:", labels_js, flags=re.MULTILINE))
    for qml in ("ToolPanel.qml", "AtomBar.qml"):
        src = read(qml)
        for tool_id in re.findall(r'\{\s*id:\s*"([^"]+)"', src):
            if tool_id.startswith("ATOM_R"):
                continue
            require(tool_id in declared, f"{qml} tool {tool_id!r} missing from js/ToolLabels.js")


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
