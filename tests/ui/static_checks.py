import glob
import os
import sys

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
