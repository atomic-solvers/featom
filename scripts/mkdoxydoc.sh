#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

cd apidocs
curl -fsSL --retry 3 --retry-delay 2 \
  https://github.com/HaoZeke/doxyYoda/releases/download/v0.4.0/doxyYoda_0.4.0.tar.gz \
  -o doxyYoda_0.4.0.tar.gz
if command -v sha256sum >/dev/null 2>&1; then
  echo "55e289c16748e3e8105fb5299aed625b515d8ecc71dbcb82a8690a13205a6391  doxyYoda_0.4.0.tar.gz" | sha256sum -c -
else
  echo "55e289c16748e3e8105fb5299aed625b515d8ecc71dbcb82a8690a13205a6391  doxyYoda_0.4.0.tar.gz" | shasum -a 256 -c -
fi
tar -xf doxyYoda_0.4.0.tar.gz
rm -f doxyYoda_0.4.0.tar.gz
python3 - <<'PY'
from pathlib import Path
p = Path("doxyYoda/html/header.html")
text = p.read_text(encoding="utf-8")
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
<link rel="service-doc" href="https://atomic-solvers.github.io/featom/llms.txt"/>
<link rel="icon" href="$relpath^favicon.svg" type="image/svg+xml"/>
<link rel="icon" href="$relpath^favicon-48x48.png" type="image/png" sizes="48x48"/>
<link rel="apple-touch-icon" href="$relpath^apple-touch-icon.png"/>
"""
text = text.replace(marker, extra, 1)
p.write_text(text, encoding="utf-8")
footer = Path("doxyYoda/html/footer.html").read_text(encoding="utf-8")
credits = Path("credits.html").read_text(encoding="utf-8").strip() + "\n"
fmarker = '<div class="doxyyoda-attrib"'
start = footer.find(fmarker)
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
rm -rf html
doxygen apidocs/Doxygen-featom.cfg
mkdir -p html/badges
cp -a images/badges/. html/badges/
if [ -d apidocs/doxyYoda/fonts ]; then
  mkdir -p html/fonts
  cp -a apidocs/doxyYoda/fonts/. html/fonts/
fi
mkdir -p html/.well-known
cp apidocs/.well-known/security.txt html/.well-known/security.txt
python3 apidocs/publish_manual.py
test -f html/index.html
test -f html/featom-hero.svg
test -f html/badges/antics-badge.svg
test -f html/badges/meerkat-badge.svg
test -f html/badges/snapper-badge.svg
test -f html/badges/ookcite-badge.svg
test -f html/.nojekyll
test -f html/robots.txt
test -f html/llms.txt
test -f html/sitemap.xml
test -f html/.well-known/security.txt
test -f html/.well-known/agent-skills/index.json
test -f html/.well-known/agent-skills/featom/SKILL.md
test -f html/fonts/atkinson-hyperlegible-next-latin-wght-normal.woff2
grep -F -q 'doxyyoda-hero' html/index.html
grep -F -q 'data-token="5172993cd7f74675a9384d226aa77a98"' html/index.html
grep -F -q 'https://snapper.turtletech.us/sembr.js' html/index.html
python3 -m http.server --bind 127.0.0.1 8000 -d html
