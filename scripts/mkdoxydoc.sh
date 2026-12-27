#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
(
    cd apidocs
    archive=doxyYoda_0.2.2.tar.gz
    curl -fsSL "https://github.com/HaoZeke/doxyYoda/releases/download/v0.2.2/$archive" -o "$archive"
    echo "edbd5f13cd2a611cccd5a8e020df3298b084056f48cb8b5ae07c461ecc97ae3a  $archive" | sha256sum -c -
    tar xf "$archive"
)
doxygen apidocs/Doxygen-featom.cfg
python3 apidocs/publish_manual.py
python3 -m http.server --bind 127.0.0.1 8000 -d html
