#!/bin/bash
# Wraps dist/QtSketch.app in a compressed disk image with an Applications link. Run make_app.sh first.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
APP="$ROOT/dist/QtSketch.app"
VER="${QTSKETCH_VERSION:-0.1}"
OUT="$ROOT/dist/QtSketch-${VER}-$(uname -m).dmg"
[ -d "$APP" ] || { echo "run make_app.sh first"; exit 1; }
codesign --verify --deep --strict "$APP"
S="$(mktemp -d)"; trap 'rm -rf "$S"' EXIT; cp -R "$APP" "$S/"; ln -s /Applications "$S/Applications"
rm -f "$OUT" "$OUT.sha256"
created=0
for _try in 1 2 3; do
    if hdiutil create -volname QtSketch -srcfolder "$S" -ov -format ULMO "$OUT" >/dev/null 2>&1 \
        || hdiutil create -volname QtSketch -srcfolder "$S" -ov -format UDZO -imagekey zlib-level=9 "$OUT" >/dev/null 2>&1; then
        created=1
        break
    fi
    sleep 2
done
[ "$created" -eq 1 ] || { echo "hdiutil create failed for $OUT"; exit 1; }
hdiutil verify "$OUT" >/dev/null
(cd "$ROOT/dist" && shasum -a 256 "$(basename "$OUT")" | tee "$(basename "$OUT").sha256")
