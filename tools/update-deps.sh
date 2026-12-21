#!/usr/bin/env bash
# Moves the bundled packages, g2p_mapper and p2s_mapper, to their latest
# releases, and esbuild with them, then rebuilds inst/js/ggprotein3d.js.
# pnpm-workspace.yaml's minimumReleaseAge holds a release back three days,
# except the two mappers. Prints what changed, one `name old -> new` per line.
set -euo pipefail
cd "$(dirname "$0")/.."

before=$(pnpm list --depth Infinity --json)
# molstar stays at the plugin's version: tests/conformance compares against
# the Mol* the plugin ships, not the newest
pnpm update --latest --silent '!molstar'
tools/bundle.sh >&2
after=$(pnpm list --depth Infinity --json)

node -e '
  const walk = (tree, out = new Map()) => {
    for (const [name, dep] of Object.entries(tree ?? {})) {
      out.set(name, dep.version)
      walk(dep.dependencies, out)
    }
    return out
  }
  const [before, after] = process.argv.slice(1).map(json => {
    const [project] = JSON.parse(json)
    return walk({ ...project.dependencies, ...project.devDependencies })
  })
  for (const [name, version] of after) {
    if (before.get(name) !== version) {
      console.log(`${name} ${before.get(name) ?? "(new)"} -> ${version}`)
    }
  }
' "$before" "$after"
