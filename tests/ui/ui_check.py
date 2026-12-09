import ctypes
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager


def require(condition, message=""):
    """Fail the current check. Unlike assert, this still runs under python -O."""
    if not condition:
        raise AssertionError(message)

if sys.platform == "win32":
    import ctypes.wintypes
    import winreg
    from PIL import Image, ImageGrab
    from pywinauto import Application

    ctypes.windll.user32.PostMessageW.argtypes = [
        ctypes.wintypes.HWND,
        ctypes.wintypes.UINT,
        ctypes.c_size_t,
        ctypes.c_size_t,
    ]
    ctypes.windll.user32.PostMessageW.restype = ctypes.wintypes.BOOL
    ctypes.windll.user32.ScreenToClient.argtypes = [
        ctypes.wintypes.HWND,
        ctypes.POINTER(ctypes.wintypes.POINT),
    ]
    ctypes.windll.user32.ScreenToClient.restype = ctypes.wintypes.BOOL
    ctypes.windll.user32.MoveWindow.argtypes = [
        ctypes.wintypes.HWND,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.wintypes.BOOL,
    ]
    ctypes.windll.user32.MoveWindow.restype = ctypes.wintypes.BOOL

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EXE = os.environ.get("SKETCH_EXE") or os.path.join(ROOT, "build", "sketch.exe")
BASELINE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "baseline.json")
SETTINGS_KEY = r"Software\sketch\sketch"   # QSettings org "sketch", app "sketch" (main.cpp)
DEFAULT_SCRATCH = os.path.join(ROOT, "Testing")
CHECKS = {}


def check(fn):
    CHECKS[fn.__name__] = fn
    return fn


def dpi_scale():
    try:
        ctypes.windll.shcore.SetProcessDpiAwareness(2)  # Per-monitor DPI aware
    except Exception:
        pass
    hdc = ctypes.windll.user32.GetDC(0)
    dpi = ctypes.windll.gdi32.GetDeviceCaps(hdc, 88)    # LOGPIXELSX
    ctypes.windll.user32.ReleaseDC(0, hdc)
    return dpi / 96.0


def _delete_tree(root, path):
    try:
        with winreg.OpenKey(root, path, 0, winreg.KEY_ALL_ACCESS) as k:
            while True:
                try:
                    sub = winreg.EnumKey(k, 0)
                except OSError:
                    break
                _delete_tree(root, path + "\\" + sub)
        winreg.DeleteKey(root, path)
    except FileNotFoundError:
        pass


def delete_settings_group(name):
    _delete_tree(winreg.HKEY_CURRENT_USER, SETTINGS_KEY + "\\" + name)


def get_setting(group, key):
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, SETTINGS_KEY + "\\" + group) as k:
            val, _ = winreg.QueryValueEx(k, key)
            return val
    except FileNotFoundError:
        return None


def set_setting(group, key, value):
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, SETTINGS_KEY + "\\" + group) as k:
        winreg.SetValueEx(k, key, 0, winreg.REG_SZ, value)


@contextmanager
def _ui_setting(key, temp_value=None):
    """Snapshot a single key under the 'ui' group, optionally override it, and restore afterwards."""
    path = SETTINGS_KEY + "\\ui"
    saved = None
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, path) as k:
            saved = winreg.QueryValueEx(k, key)
    except FileNotFoundError:
        pass
    if temp_value is not None:
        set_setting("ui", key, temp_value)
    try:
        yield
    finally:
        if saved is None:
            try:
                with winreg.OpenKey(winreg.HKEY_CURRENT_USER, path, 0, winreg.KEY_SET_VALUE) as k:
                    winreg.DeleteValue(k, key)
            except FileNotFoundError:
                pass
        else:
            with winreg.CreateKey(winreg.HKEY_CURRENT_USER, path) as k:
                winreg.SetValueEx(k, key, 0, saved[1], saved[0])


@contextmanager
def clean_settings_group(name):
    """Snapshot a flat settings group, clear it for the test, and restore afterwards."""
    saved = {}
    path = SETTINGS_KEY + "\\" + name
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, path) as k:
            i = 0
            while True:
                try:
                    kname, kval, ktype = winreg.EnumValue(k, i)
                    saved[kname] = (kval, ktype)
                    i += 1
                except OSError:
                    break
    except FileNotFoundError:
        pass
    delete_settings_group(name)
    try:
        yield
    finally:
        delete_settings_group(name)
        if saved:
            with winreg.CreateKey(winreg.HKEY_CURRENT_USER, path) as k:
                for kname, (kval, ktype) in saved.items():
                    winreg.SetValueEx(k, kname, 0, ktype, kval)   # keep original registry type


@contextmanager
def _stash_recovery():
    """Temporarily move autosave recovery files aside so no modal recovery prompt blocks UIA."""
    appdata = os.environ.get("APPDATA", "")
    recovery_dir = os.path.join(appdata, "sketch", "sketch", "recovery") if appdata else ""
    moved = []
    pre_existing = set()
    stash = None
    if recovery_dir and os.path.isdir(recovery_dir):
        files = glob.glob(os.path.join(recovery_dir, "*"))
        pre_existing = set(files)
        if files:
            stash = tempfile.mkdtemp(prefix="sketch_recovery_stash_")
            for f in files:
                dst = os.path.join(stash, os.path.basename(f))
                try:
                    shutil.move(f, dst)
                    moved.append((dst, f))
                except OSError:
                    pass
    try:
        yield
    finally:
        if recovery_dir:
            if moved:
                os.makedirs(recovery_dir, exist_ok=True)
            if os.path.isdir(recovery_dir):
                for f in glob.glob(os.path.join(recovery_dir, "*")):
                    if f not in pre_existing:
                        try:
                            os.remove(f)
                        except OSError:
                            pass
                for dst, orig in moved:
                    if os.path.exists(dst):
                        try:
                            if os.path.exists(orig):
                                os.remove(orig)
                            shutil.move(dst, orig)
                        except OSError:
                            pass
        if stash and os.path.isdir(stash) and not os.listdir(stash):
            shutil.rmtree(stash, ignore_errors=True)


def _print_window_capture(hwnd, rect):
    """Capture a window via PrintWindow(PW_RENDERFULLCONTENT=2) when BitBlt/screen grab is unavailable."""
    user32 = ctypes.windll.user32
    gdi32 = ctypes.windll.gdi32
    user32.GetWindowDC.argtypes = [ctypes.wintypes.HWND]
    user32.GetWindowDC.restype = ctypes.wintypes.HDC
    user32.ReleaseDC.argtypes = [ctypes.wintypes.HWND, ctypes.wintypes.HDC]
    user32.ReleaseDC.restype = ctypes.c_int
    user32.PrintWindow.argtypes = [ctypes.wintypes.HWND, ctypes.wintypes.HDC, ctypes.wintypes.UINT]
    user32.PrintWindow.restype = ctypes.wintypes.BOOL
    gdi32.CreateCompatibleDC.argtypes = [ctypes.wintypes.HDC]
    gdi32.CreateCompatibleDC.restype = ctypes.wintypes.HDC
    gdi32.CreateCompatibleBitmap.argtypes = [ctypes.wintypes.HDC, ctypes.c_int, ctypes.c_int]
    gdi32.CreateCompatibleBitmap.restype = ctypes.wintypes.HBITMAP
    gdi32.SelectObject.argtypes = [ctypes.wintypes.HDC, ctypes.c_void_p]
    gdi32.SelectObject.restype = ctypes.c_void_p
    gdi32.DeleteObject.argtypes = [ctypes.c_void_p]
    gdi32.DeleteObject.restype = ctypes.wintypes.BOOL
    gdi32.DeleteDC.argtypes = [ctypes.wintypes.HDC]
    gdi32.DeleteDC.restype = ctypes.wintypes.BOOL
    gdi32.GetDIBits.argtypes = [
        ctypes.wintypes.HDC, ctypes.wintypes.HBITMAP, ctypes.wintypes.UINT, ctypes.wintypes.UINT,
        ctypes.c_void_p, ctypes.c_void_p, ctypes.wintypes.UINT,
    ]
    gdi32.GetDIBits.restype = ctypes.c_int
    w, h = rect.width(), rect.height()

    class BITMAPINFOHEADER(ctypes.Structure):
        _fields_ = [
            ("biSize", ctypes.c_uint32), ("biWidth", ctypes.c_int32), ("biHeight", ctypes.c_int32),
            ("biPlanes", ctypes.c_uint16), ("biBitCount", ctypes.c_uint16), ("biCompression", ctypes.c_uint32),
            ("biSizeImage", ctypes.c_uint32), ("biXPelsPerMeter", ctypes.c_int32), ("biYPelsPerMeter", ctypes.c_int32),
            ("biClrUsed", ctypes.c_uint32), ("biClrImportant", ctypes.c_uint32),
        ]

    hdc_win = user32.GetWindowDC(hwnd)
    hdc_mem = gdi32.CreateCompatibleDC(hdc_win)
    hbmp = gdi32.CreateCompatibleBitmap(hdc_win, w, h)
    old = gdi32.SelectObject(hdc_mem, hbmp)
    user32.PrintWindow(hwnd, hdc_mem, 2)
    bmi = BITMAPINFOHEADER()
    bmi.biSize = ctypes.sizeof(BITMAPINFOHEADER)
    bmi.biWidth = w
    bmi.biHeight = -h
    bmi.biPlanes = 1
    bmi.biBitCount = 32
    bmi.biCompression = 0
    buf = ctypes.create_string_buffer(w * h * 4)
    gdi32.GetDIBits(hdc_mem, hbmp, 0, h, buf, ctypes.byref(bmi), 0)
    gdi32.SelectObject(hdc_mem, old)
    gdi32.DeleteObject(hbmp)
    gdi32.DeleteDC(hdc_mem)
    user32.ReleaseDC(hwnd, hdc_win)
    return Image.frombuffer("RGBA", (w, h), buf, "raw", "BGRA", 0, 1).convert("RGB")


class Sketch:
    def __init__(self, env_extra=None):
        dpi_scale()
        env = dict(os.environ)
        env["PATH"] = os.path.dirname(EXE) + ";" + env["PATH"]
        env.update(env_extra or {})
        self.proc = subprocess.Popen([EXE], env=env)
        try:
            self.app = Application(backend="uia").connect(process=self.proc.pid, timeout=20)
            deadline = time.time() + 20
            main_win = None
            while time.time() < deadline:
                wins = [
                    w for w in self.app.windows()
                    if "UAC" not in w.class_name()
                    and w.window_text() != "Properties"
                    and ("MainWindow" in w.class_name() or w.rectangle().width() > 400)
                ]
                if wins:
                    main_win = wins[0]
                    break
                time.sleep(0.25)
            require(main_win is not None, f"main window not found; windows={[ (w.window_text(), w.class_name()) for w in self.app.windows(visible_only=False) ]}")
            self.win = self.app.window(handle=main_win.handle)
            self.win.wait("visible ready", timeout=20)
            time.sleep(2)                      # first QML scene paint
        except BaseException:
            self.close()
            raise

    def close(self):
        # Close cleanly first so QSettings flushes pending writes on Component.onDestruction.
        # A dirty document may raise a save prompt; answer "Don't save" so close never blocks.
        try:
            if hasattr(self, "win"):
                self.win.close()
            for _ in range(10):
                if self.proc.poll() is not None:
                    return
                if hasattr(self, "app"):
                    for w in self.app.windows():
                        for b in w.descendants(control_type="Button"):
                            label = b.window_text().replace("&", "")
                            if label in ("Don't Save", "Don't save", "Discard", "No"):
                                self.click(b)
                                break
                time.sleep(0.3)
            self.proc.wait(timeout=2)
        except Exception:
            self.proc.kill()
            self.proc.wait()
        except BaseException:
            self.proc.kill()
            self.proc.wait()
            raise

    def controls(self, control_type):
        return [c for c in self.win.descendants(control_type=control_type) if c.is_visible()]

    def menu_items(self):
        # FluentWinUI3 Menu popups may be top-level Popup.Window siblings of self.win.
        items = []
        for w in self.app.windows():
            if w.is_visible():
                items.extend(c for c in w.descendants(control_type="MenuItem") if c.is_visible())
        return items

    def button(self, name):
        m = [c for c in self.controls("Button") if c.window_text() == name]
        require(len(m) == 1, f"expected 1 visible button {name!r}, found {len(m)}")
        return m[0]

    def shot(self):
        self.win.set_focus()
        time.sleep(0.4)
        try:
            img = self.win.capture_as_image()
        except OSError:
            img = _print_window_capture(self.win.handle, self.win.rectangle())
        require(max(lum(p) for p in _pixels(img.convert("RGB"))) > 200, "window screenshot capture is blank/black")
        return img

    def local(self, rect):
        w = self.win.rectangle()
        return (rect.left - w.left, rect.top - w.top, rect.right - w.left, rect.bottom - w.top)

    def move_window(self, x, y, w, h):
        ctypes.windll.user32.MoveWindow(self.win.handle, x, y, w, h, True)

    def _is_locked(self):
        return ctypes.windll.user32.GetForegroundWindow() == 0

    def _target_hwnd_for_point(self, sx, sy):
        for w in self.app.windows():
            if (
                w.handle != self.win.handle
                and w.is_visible()
                and "UAC" not in w.class_name()
                and w.window_text() != "Properties"
            ):
                wr = w.rectangle()
                if wr.left <= sx < wr.right and wr.top <= sy < wr.bottom:
                    return w.handle
        return self.win.handle

    def click(self, ctrl, coords=None):
        if not self._is_locked():
            if coords is None:
                ctrl.click_input()
            else:
                ctrl.click_input(coords=coords)
            return
        r = ctrl.rectangle()
        sx = (r.left + coords[0]) if coords is not None else ((r.left + r.right) // 2)
        sy = (r.top + coords[1]) if coords is not None else ((r.top + r.bottom) // 2)
        hwnd = self._target_hwnd_for_point(sx, sy)
        user32 = ctypes.windll.user32
        pt = ctypes.wintypes.POINT(sx, sy)
        user32.ScreenToClient(hwnd, ctypes.byref(pt))
        lp = ((pt.y & 0xFFFF) << 16) | (pt.x & 0xFFFF)
        user32.PostMessageW(hwnd, 0x0200, 0, lp)       # WM_MOUSEMOVE
        user32.PostMessageW(hwnd, 0x0201, 1, lp)       # WM_LBUTTONDOWN
        time.sleep(0.03)
        user32.PostMessageW(hwnd, 0x0202, 0, lp)       # WM_LBUTTONUP

    def keys(self, target, seq):
        if not self._is_locked():
            target.type_keys(seq)
            return
        vk_map = {
            "DOWN": 0x28, "RIGHT": 0x27, "LEFT": 0x25, "UP": 0x26,
            "ENTER": 0x0D, "RETURN": 0x0D, "SPACE": 0x20,
            "ESC": 0x1B, "ESCAPE": 0x1B, "HOME": 0x24, "TAB": 0x09,
        }
        user32 = ctypes.windll.user32
        hwnd = self.win.handle
        for w in self.app.windows():
            if (
                w.handle != self.win.handle
                and w.is_visible()
                and "UAC" not in w.class_name()
                and w.window_text() != "Properties"
            ):
                hwnd = w.handle
                break
        i = 0
        while i < len(seq):
            if seq[i] == "{":
                end = seq.index("}", i)
                tok = seq[i + 1:end].upper()
                i = end + 1
                vk = vk_map[tok]
            else:
                ch = seq[i]
                i += 1
                vk = user32.VkKeyScanW(ord(ch)) & 0xFF
            sc = user32.MapVirtualKeyW(vk, 0)
            ext = 0x01000000 if vk in (0x24, 0x25, 0x26, 0x27, 0x28) else 0
            user32.PostMessageW(hwnd, 0x0100, vk, (sc << 16) | ext | 1)
            user32.PostMessageW(hwnd, 0x0101, vk, (sc << 16) | ext | 0xC0000001)
            time.sleep(0.03)


@contextmanager
def sketch(env_extra=None):
    with _stash_recovery(), _ui_setting("panelState", "docked"):
        s = Sketch(env_extra)
        try:
            yield s
        finally:
            s.close()


def lum(px):
    r, g, b = px[:3]
    return 0.299 * r + 0.587 * g + 0.114 * b


def _crop(img, box):
    l, t, r, b = box
    require(r > l and b > t, f"invalid crop box {box}")
    return img.crop(box).convert("RGB")


def _pixels(crop):
    return crop.get_flattened_data() if hasattr(crop, "get_flattened_data") else crop.getdata()


def min_lum(img, box):
    return min(lum(p) for p in _pixels(_crop(img, box)))


def solid_ratio(img, box):
    ink = [lum(p) for p in _pixels(_crop(img, box)) if lum(p) < 235]
    return sum(1 for l in ink if l < 100) / max(1, len(ink))


def ink_runs(img, y, x0, x1, threshold=200):
    rgb = img.convert("RGB")
    runs, n = [], 0
    for x in range(x0, x1):
        if lum(rgb.getpixel((x, y))) < threshold:
            n += 1
        elif n:
            runs.append(n)
            n = 0
    if n:
        runs.append(n)
    return runs


@check
def check_launch_and_selected_state():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        require(s.win.window_text() != "")
        s.button("Open")
        require(s.button("Selection tool (S)").get_toggle_state() == 1)
        require(s.button("Single bond (B)").get_toggle_state() == 0)


@check
def check_icons_full_strength():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        img = s.shot()
        for name in ("Open", "Single bond (B)", "Selection tool (S)"):
            l, t, r, b = s.local(s.button(name).rectangle())
            require(min_lum(img, (l + 2, t + 2, r - 2, b - 2)) < 60, f"{name} icon too light")


@check
def check_text_sharper_than_baseline():
    with open(BASELINE, encoding="utf-8") as f:
        base = json.load(f)["text_solid_ratio"]
    with sketch() as s:
        img = s.shot()
        cb = [c for c in s.controls("CheckBox") if c.window_text() == "Show Hydrogens"][0]
        l, t, r, b = s.local(cb.rectangle())
        label_box = (l + (b - t), t, r, b)   # exclude checkbox square
        ratio = solid_ratio(img, label_box)
        require(ratio > base + 0.05, f"solid ratio {ratio:.3f} not above baseline {base:.3f}")


def _ruler_tick_widths(s):
    img = s.shot()
    ruler = [c for c in s.controls("Image") if c.window_text() == "Horizontal ruler"][0]
    l, t, r, b = s.local(ruler.rectangle())
    return ink_runs(img, b - 3, l + 2, r - 2)


@check
def check_ruler_ticks_one_pixel():
    with sketch() as s:
        runs = _ruler_tick_widths(s)
        require(runs and max(runs) == 1, f"tick widths {sorted(set(runs))}")


@check
def check_ruler_ticks_one_pixel_at_150():
    factor = f"{1.5 / max(0.5, dpi_scale()):.8f}"
    with sketch({"QT_SCALE_FACTOR": factor}) as s:
        runs = _ruler_tick_widths(s)
        require(runs and max(runs) == 1, f"tick widths {sorted(set(runs))}")


@check
def check_ruler_ticks_one_pixel_at_100():
    factor = f"{1.0 / max(0.5, dpi_scale()):.8f}"
    with sketch({"QT_SCALE_FACTOR": factor}) as s:
        runs = _ruler_tick_widths(s)
        require(runs and max(runs) == 1, f"tick widths {sorted(set(runs))}")


def open_flyout(s, name):
    b = s.button(name)
    r = b.rectangle()
    s.click(b, coords=(r.width() - 3, r.height() - 3))
    time.sleep(0.4)


@check
def check_text_tools_render_inside_cells():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        def check_cell(name, img):
            l, t, r, b = s.local(s.button(name).rectangle())
            require(min_lum(img, (l + 2, t + 2, r - 2, b - 2)) < 60, f"{name}: no dark icon pixels")
            require(min_lum(img, (l - 4, t + 4, l - 1, b - 4)) > 200, f"{name}: content spills left of its cell")

        open_flyout(s, "Selection tool (S)")
        img = s.shot()
        check_cell("Ring Selection tool", img)
        check_cell("Chain Selection tool", img)
        s.keys(s.win, "{ESC}")
        time.sleep(0.3)

        open_flyout(s, "Benzene (R)")
        check_cell("Pyridine", s.shot())
        s.keys(s.win, "{ESC}")
        time.sleep(0.3)

        open_flyout(s, "Text annotation (click canvas)")
        check_cell("Auto-numbering annotation", s.shot())
        s.keys(s.win, "{ESC}")


PALETTE = [
    "Selection tool (S)", "Erase tool (E)", "Hand tool - drag to pan canvas (H)",
    "Single bond (B)", "Draw carbon chain (drag)", "Benzene (R)", "Templates",
    "Charge Plus", "Text annotation (click canvas)", "Insert image",
    "Reaction Arrow", "Reaction Plus", "Atom-Atom Mapping",
]


def _palette(s):
    ruler = [c for c in s.controls("Image") if c.window_text() == "Vertical ruler"][0]
    rrect = ruler.rectangle()
    edge = rrect.left
    btns = [
        b for b in s.controls("Button")
        if b.rectangle().right <= edge
        and rrect.top - 40 < b.rectangle().top
        and b.rectangle().bottom <= rrect.bottom + 10
    ]
    return [b.window_text() for b in sorted(btns, key=lambda b: b.rectangle().top)], btns


@check
def check_palette_order():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        names, _ = _palette(s)
        require(names == PALETTE, names)


@check
def check_palette_fits_small_window():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        scale = dpi_scale()
        s.move_window(0, 0, int(1024 * scale), int(700 * scale))
        time.sleep(1)
        w = s.win.rectangle()
        vruler = next(c for c in s.controls("Image") if c.window_text() == "Vertical ruler").rectangle()
        _, btns = _palette(s)
        require(len(btns) == len(PALETTE), [b.window_text() for b in btns])
        for b in btns:
            r = b.rectangle()
            require(r.top >= w.top and r.bottom <= vruler.bottom + 2, f"{b.window_text()} clipped")


ATOMS = [
    "Hydrogen", "Carbon", "Nitrogen", "Oxygen", "Sulfur", "Phosphorus", "Fluorine",
    "Chlorine", "Bromine", "Iodine", "Periodic Table", "Any atom", "R-group R1",
]


def _atom_bar(s):
    ruler = [c for c in s.controls("Image") if c.window_text() == "Horizontal ruler"][0]
    right = ruler.rectangle().right
    btns = [b for b in s.controls("Button") if b.rectangle().left >= right - 2 and b.window_text() in ATOMS]
    return sorted(btns, key=lambda b: b.rectangle().top)


@check
def check_atom_bar():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        require([b.window_text() for b in _atom_bar(s)] == ATOMS, [b.window_text() for b in _atom_bar(s)])
        require(sum(1 for b in s.controls("Button") if b.window_text() == "Carbon") == 1)
        s.click(s.button("Bromine"))
        time.sleep(0.3)
        require(s.button("Bromine").get_toggle_state() == 1)


@check
def check_atom_bar_fits_small_window():
    with clean_settings_group("toolFlyouts"), sketch() as s:
        scale = dpi_scale()
        s.move_window(0, 0, int(1024 * scale), int(700 * scale))
        time.sleep(1)
        w = s.win.rectangle()
        vruler = next(c for c in s.controls("Image") if c.window_text() == "Vertical ruler").rectangle()
        bars = _atom_bar(s)
        require(len(bars) == len(ATOMS), [b.window_text() for b in bars])
        for b in bars:
            r = b.rectangle()
            require(w.left <= r.left and r.right <= w.right and r.bottom <= vruler.bottom + 2, f"{b.window_text()} clipped")


@check
def check_status_bar_texts():
    with sketch() as s:
        texts = [t.window_text() for t in s.controls("Text")]
        require(any(re.fullmatch(r"\d+ atoms? \u00b7 \d+ bonds?", t) for t in texts), texts)
        require(not any(t.startswith("Tool:") for t in texts))
        require("Selection" in texts)


@check
def check_density_toggle_visible():
    with sketch() as s:
        img = s.shot()
        btn = [b for b in s.controls("Button") if b.window_text().startswith("Switch to")][0]
        l, t, r, b = s.local(btn.rectangle())
        require(min_lum(img, (l + 2, t + 2, r - 2, b - 2)) < 100, "density toggle renders blank")


def _combo(s, name):
    m = [c for c in s.controls("ComboBox") if c.window_text() == name]
    require(len(m) == 1, f"combo {name!r}: {len(m)}")
    return m[0]


def _combo_text(s, name):
    cb = _combo(s, name)
    return cb.selected_text() or (cb.texts() or [""])[0]


COMBO_OPTIONS = {
    "Drawing style": ["ACD/ChemSketch", "Beilstein", "JCE", "ACS 1996", "RSC"],
    "Stereo flag": ["Absolute", "Relative"],
    "Page size": ["A4", "A3", "A5", "Letter"],
}


def _pick(s, name, item):
    # QML ComboBox list items are not exposed to UIA until the popup is open, so UIA
    # .select() is unreliable. Open the popup, then click the item by name; fall back
    # to keyboard selection if the item still is not exposed.
    s.click(_combo(s, name))
    time.sleep(0.4)
    hits = [
        c for w in s.app.windows() for c in w.descendants()
        if c.is_visible() and c.window_text() == item
        and c.element_info.control_type in ("ListItem", "MenuItem", "Button")
    ]
    if hits:
        s.click(hits[0])
    elif name in COMBO_OPTIONS and item in COMBO_OPTIONS[name]:
        idx = COMBO_OPTIONS[name].index(item)
        s.keys(s.win, "{HOME}" + ("{DOWN}" * idx) + "{ENTER}")
    else:
        s.keys(s.win, "{ESC}")
        time.sleep(0.15)
        cb = _combo(s, name)
        cb.set_focus()
        s.keys(cb, "{HOME}")
        for _ in range(10):
            if _combo_text(s, name) == item:
                break
            s.keys(cb, "{DOWN}")
            time.sleep(0.1)
    time.sleep(0.4)
    require(_combo_text(s, name) == item, f"{name}: could not select {item!r}")


@check
def check_document_settings_in_panel():
    # Never wipe the "ui" group: it holds the developer's real recent files and density.
    # Snapshot only panelState (ensure docked for the check) and pageSize.
    with _ui_setting("panelState", "docked"), _ui_setting("pageSize", "A4"):
        with sketch() as s:
            require(not any(b.window_text() == "ACD/ChemSketch" for b in s.controls("Button")))
            ruler = [c for c in s.controls("Image") if c.window_text() == "Horizontal ruler"][0]
            for n in ("Drawing style", "Stereo flag", "Page size"):
                require(_combo(s, n).rectangle().left > ruler.rectangle().right)
            _pick(s, "Page size", "A3")
            time.sleep(0.6)   # let QtCore Settings write
        with sketch() as s:
            require(_combo_text(s, "Page size") == "A3")


@check
def check_stereo_flag_per_document():
    with _ui_setting("panelState", "docked"):
        with sketch() as s:
            _pick(s, "Stereo flag", "Relative")
            s.click(s.button("New document"))
            time.sleep(1)
            require(_combo_text(s, "Stereo flag") == "Absolute")
            # Switch back to the first tab and verify the flag follows the document
            tabs = [t for t in s.controls("TabItem")]
            require(len(tabs) >= 2)
            s.click(tabs[0])
            time.sleep(0.4)
            require(_combo_text(s, "Stereo flag") == "Relative")


TOOLBAR = ["Open", "Save", "Undo", "Redo", "Cut", "Copy", "Paste", "Clean 2D", "Layout",
           "Aromatize", "Validate structure", "R-Groups\u2026 (Ctrl+R)", "Arrange"]


@check
def check_toolbar():
    with sketch() as s:
        top = s.button("Open").rectangle().top
        row = sorted([b for b in s.controls("Button") if abs(b.rectangle().top - top) < 6
                      and b.window_text() not in ("Minimize", "Maximize", "Close")],
                     key=lambda b: b.rectangle().left)
        require([b.window_text() for b in row] == TOOLBAR, [b.window_text() for b in row])
        s.click(s.button("Arrange"))
        time.sleep(0.4)
        items = [m.window_text() for m in s.menu_items()]
        require("Align left edges" in items and "Flip selection vertically" in items, items)


@check
def check_menu_bar_order():
    with sketch() as s:
        top = [m for m in s.controls("MenuItem")]
        names = [m.window_text() for m in sorted(top, key=lambda m: m.rectangle().left)]
        require(names == ["File", "Edit", "View", "Structure", "Reaction", "Tools", "Help"], names)


@check
def check_title_and_new_tab_button():
    with sketch() as s:
        require(s.win.window_text() == "Untitled 1 \u2014 Sketch", s.win.window_text())
        w = s.win.rectangle()
        require(s.button("New document").rectangle().left - w.left < 0.4 * w.width())


@check
def check_new_tab_button_with_many_tabs():
    with sketch() as s:
        for _ in range(7):
            s.click(s.button("New document"))
            time.sleep(0.4)
        w = s.win.rectangle()
        r = s.button("New document").rectangle()
        require(w.left <= r.left and r.right <= w.right)


@check
def check_bond_flyout_pick_and_remember():
    with clean_settings_group("toolFlyouts"):
        with sketch() as s:
            names = [b.window_text() for b in s.controls("Button")]
            require("Single bond (B)" in names and "Wedge bond" not in names)   # variants hidden
            b = s.button("Single bond (B)")
            r = b.rectangle()
            s.click(b, coords=(r.width() - 3, r.height() - 3))                # corner
            time.sleep(0.4)
            s.click(s.button("Wedge bond"))
            time.sleep(0.4)
            require(s.button("Wedge bond").get_toggle_state() == 1)
        with sketch() as s:                                                   # remembered after restart
            s.button("Wedge bond")


@check
def check_flyout_bad_saved_id_falls_back():
    with clean_settings_group("toolFlyouts"):
        set_setting("toolFlyouts", "bonds", "BOND_DOES_NOT_EXIST")
        with sketch() as s:
            s.button("Single bond (B)")


@check
def check_flyout_keyboard():
    with clean_settings_group("toolFlyouts"):
        with sketch() as s:
            b = s.button("Single bond (B)")
            b.set_focus()
            s.keys(b, "{DOWN}")
            time.sleep(0.4)
            # Navigate inside the popup using keyboard only (no UIA focus jump)
            s.keys(s.win, "{RIGHT}{RIGHT}{ENTER}")
            time.sleep(0.4)
            require(s.button("Triple bond").get_toggle_state() == 1)


def _capture_baseline():
    scratch_dir = os.environ.get("SKETCH_UI_SCRATCH", DEFAULT_SCRATCH)
    os.makedirs(scratch_dir, exist_ok=True)
    with sketch() as s:
        img = s.shot()
        before_path = os.path.join(scratch_dir, "ui_before.png")
        img.save(before_path)
        cbs = [c for c in s.controls("CheckBox") if c.window_text() == "Show Hydrogens"]
        require(len(cbs) == 1, f"expected 1 'Show Hydrogens' CheckBox, found {len(cbs)}")
        l, t, r, b = s.local(cbs[0].rectangle())
        label_box = (l + (b - t), t, r, b)   # exclude checkbox square
        ratio = solid_ratio(img, label_box)
    with open(BASELINE, "w", encoding="utf-8") as f:
        json.dump({"text_solid_ratio": ratio}, f, indent=2)
        f.write("\n")
    print(f"Wrote {BASELINE}: text_solid_ratio={ratio:.4f}, before screenshot={before_path}")


def main():
    if sys.platform != "win32":
        print("SKIP ui_check: requires Windows UI Automation (pywinauto)")
        return 0

    args = sys.argv[1:]
    if "--baseline" in args:
        _capture_baseline()
        return 0

    selected = [CHECKS[name] for name in args] if args else list(CHECKS.values())
    failed = 0
    for fn in selected:
        try:
            fn()
            print(f"PASS {fn.__name__}")
        except Exception as e:
            print(f"FAIL {fn.__name__} - {e}")
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
