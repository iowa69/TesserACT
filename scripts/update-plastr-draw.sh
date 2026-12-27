#!/usr/bin/env bash
# update-plastr-draw.sh PLASTR_SOURCE_DIR
# Renews src/plastr_draw_js.inc, the drawing script report.html carries, from a Plastr source tree
# (needs Node.js). The engine is built from the file as it is; only this script needs Plastr.
set -euo pipefail
[ $# -eq 1 ] || { echo "usage: $0 PLASTR_SOURCE_DIR" >&2; exit 2; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "${tmp:?}"' EXIT
node "$1/src/plastr/draw/bundle.mjs" "$tmp/draw.js"
node -e '
const fs = require("fs");
const js = fs.readFileSync(process.argv[1], "utf8");
if (js.includes(")PLASTR\"")) throw new Error("the script holds the end mark of the string literal");
const out = ["// Made by scripts/update-plastr-draw.sh from Plastr " + process.argv[3] + " (MIT licence). Do not edit."];
let part = "";
for (const line of js.split(/(?<=\n)/)) {
  if (part.length + line.length > 12000) { out.push("R\"PLASTR(" + part + ")PLASTR\","); part = ""; }
  part += line;
}
out.push("R\"PLASTR(" + part + ")PLASTR\",");
fs.writeFileSync(process.argv[2], out.join("\n") + "\n");
' "$tmp/draw.js" "$here/src/plastr_draw_js.inc" "$(git -C "$1" describe --always 2>/dev/null || echo unknown)"
ls -la "$here/src/plastr_draw_js.inc"
