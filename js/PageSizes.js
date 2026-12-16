.pragma library

// Named page sizes in millimetres, portrait. A document stores its own width and height
// (PageSettings); a name is only a label for four common sizes.
const SIZES = {
    "A4": { w: 210, h: 297 },
    "A3": { w: 297, h: 420 },
    "A5": { w: 148, h: 210 },
    "Letter": { w: 215.9, h: 279.4 }
}

// The order of the page-size box. A function, as a QML file cannot read a "const" of this file.
function names() { return ["A4", "A3", "A5", "Letter"] }

function sizeMm(name) {
    const s = SIZES[name] || SIZES["A4"]
    return { w: s.w, h: s.h }
}

function close(a, b) { return Math.abs(a - b) < 0.6 }

// Name of a portrait page of this size, or "" for a landscape or custom page.
function nameFor(w, h) {
    for (const name of names()) {
        if (close(w, SIZES[name].w) && close(h, SIZES[name].h)) return name
    }
    return ""
}

// What the page-size box shows: "A4", "A4 landscape" or "180 × 120 mm".
function label(w, h) {
    const portrait = nameFor(w, h)
    if (portrait) return portrait
    const landscape = nameFor(h, w)
    if (landscape) return landscape + " landscape"
    const round = v => String(Math.round(v * 10) / 10)
    return round(w) + " × " + round(h) + " mm"
}
