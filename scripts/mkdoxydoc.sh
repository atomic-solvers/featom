#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

cd apidocs
curl -fsSL https://github.com/HaoZeke/doxyYoda/releases/download/v0.3.1/doxyYoda_0.3.1.tar.gz \
  -o doxyYoda_0.3.1.tar.gz
echo "232e97d51d9cce2ee53b7de3f6b903a1c37a0e67e9c33befc90d955744b50aee  doxyYoda_0.3.1.tar.gz" | sha256sum -c -
tar -xf doxyYoda_0.3.1.tar.gz
rm -f doxyYoda_0.3.1.tar.gz
python3 - <<'PY'
from pathlib import Path
p = Path("doxyYoda/html/header.html")
text = p.read_text()
bare = '<script defer src="https://antics-api.turtletech.us/antics.js"></script>'
token = '<script defer src="https://antics-api.turtletech.us/antics.js" data-token="5172993cd7f74675a9384d226aa77a98"></script>'
snapper = '<script defer src="https://snapper.turtletech.us/sembr.js"></script>'
if text.count(bare) != 1:
    raise SystemExit("Expected one Antics script in the doxyYoda header")
if snapper not in text:
    raise SystemExit("Snapper sembr.js missing from header")
text = text.replace(bare, token, 1)
marker = "<!-- doxyyoda:head-extra -->"
if marker not in text:
    raise SystemExit("doxyyoda head-extra marker missing")
extra = """<!-- doxyyoda:head-extra -->
<link rel="icon" href="$relpath^favicon.svg" type="image/svg+xml"/>
<link rel="icon" href="$relpath^favicon-48x48.png" type="image/png" sizes="48x48"/>
<link rel="apple-touch-icon" href="$relpath^apple-touch-icon.png"/>
<meta property="og:title" content="featom"/>
<meta property="og:description" content="Radial finite element solvers for the Schrodinger and Dirac equations."/>
<meta property="og:type" content="website"/>
<meta property="og:url" content="https://atomic-solvers.github.io/featom/"/>
<meta property="og:image" content="https://atomic-solvers.github.io/featom/og-card.png"/>
<meta name="twitter:card" content="summary_large_image"/>
<meta name="twitter:title" content="featom"/>
<meta name="twitter:description" content="Radial finite element solvers for the Schrodinger and Dirac equations."/>
<meta name="twitter:image" content="https://atomic-solvers.github.io/featom/og-card.png"/>
"""
text = text.replace(marker, extra, 1)
p.write_text(text)
PY
python3 - <<'PY'
from pathlib import Path
footer = Path("doxyYoda/html/footer.html").read_text(encoding="utf-8")
credits = Path("credits.html").read_text(encoding="utf-8").strip() + "\n"
marker = '<div class="doxyyoda-attrib"'
start = footer.find(marker)
if start < 0:
    raise SystemExit("doxyYoda footer is missing doxyyoda-attrib")
i = start
depth = 0
end = -1
while i < len(footer):
    if footer.startswith("<div", i):
        depth += 1
        gt = footer.find(">", i)
        if gt < 0:
            break
        i = gt + 1
        continue
    if footer.startswith("</div>", i):
        depth -= 1
        i += len("</div>")
        if depth == 0:
            end = i
            break
        continue
    i += 1
if end < 0:
    raise SystemExit("doxyYoda attrib div is not closed")
Path("doxyYoda/html/featom-footer.html").write_text(
    footer[:start] + credits + footer[end:], encoding="utf-8"
)
PY
cd ../
doxygen apidocs/Doxygen-featom.cfg
mkdir -p html/badges
cp -a images/badges/. html/badges/
test -f html/index.html
test -f html/featom-hero.svg
test -f html/badges/antics-badge.svg
test -f html/badges/meerkat-badge.svg
test -f html/badges/snapper-badge.svg
test -f html/badges/ookcite-badge.svg
grep -F -q 'data-token="5172993cd7f74675a9384d226aa77a98"' html/index.html
grep -F -q 'https://snapper.turtletech.us/sembr.js' html/index.html
python3 -m http.server --bind 0.0.0.0 8000 -d html
