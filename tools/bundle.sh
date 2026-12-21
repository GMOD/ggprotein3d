#!/usr/bin/env bash
# Builds inst/js/ggprotein3d.js from the g2p_mapper and p2s_mapper releases
# pinned in package.json, with their versions in its header.
set -euo pipefail
cd "$(dirname "$0")/.."
v() { node -p "require('./node_modules/$1/package.json').version"; }
pnpm exec esbuild tools/bridge.js --bundle --format=iife --target=es2020 \
  --legal-comments=inline \
  --banner:js="// ggprotein3d bundle: g2p_mapper $(v g2p_mapper), p2s_mapper $(v p2s_mapper). Built by tools/bundle.sh; do not edit." \
  --outfile=inst/js/ggprotein3d.js
