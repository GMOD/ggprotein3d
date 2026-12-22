#!/usr/bin/env bash
# Moves the bundled packages, g2p_mapper and p2s_mapper, to their latest
# releases, and esbuild with them, then rebuilds inst/js/ggprotein3d.js.
# pnpm-workspace.yaml's minimumReleaseAge holds a release back three days,
# except the two mappers. Prints what changed, one `name old -> new` per line.
set -euo pipefail
cd "$(dirname "$0")/.."

# in files, since the two trees are too long to pass as arguments
lists=$(mktemp -d)
trap 'rm -rf "$lists"' EXIT
pnpm list --depth Infinity --json > "$lists/before.json"
# molstar stays at the plugin's version: tests/conformance compares against
# the Mol* the plugin ships, not the newest
pnpm update --latest --silent '!molstar'
tools/bundle.sh >&2
pnpm list --depth Infinity --json > "$lists/after.json"

node -e '
  const fs = require("node:fs")
  const walk = (tree, out = new Map()) => {
    for (const [name, dep] of Object.entries(tree ?? {})) {
      out.set(name, dep.version)
      walk(dep.dependencies, out)
    }
    return out
  }
  const [before, after] = process.argv.slice(1).map(file => {
    const [project] = JSON.parse(fs.readFileSync(file, "utf8"))
    return walk({ ...project.dependencies, ...project.devDependencies })
  })
  for (const [name, version] of after) {
    if (before.get(name) !== version) {
      console.log(`${name} ${before.get(name) ?? "(new)"} -> ${version}`)
    }
  }
' "$lists/before.json" "$lists/after.json"
