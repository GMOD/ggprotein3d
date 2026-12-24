// Validates each spec tools/specs.R wrote against the protein3d plugin's
// ProteinViewLaunch schema and with the plugin's own checks, which refuse what
// the schema cannot say, such as a lookup column named as a field of the view
// is, and with --shots, opens each in JBrowse Web and screenshots the protein
// view the plugin draws.
//   node tools/check-specs.mjs <spec dir> [--shots]
// PROTEIN3D names the plugin checkout, ~/src/jb2plugins/jbrowse-plugin-protein3d
// by default.
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import Ajv2020 from 'ajv/dist/2020.js'
import { build } from 'esbuild'

const [dir, flag] = process.argv.slice(2)
const plugin =
  process.env.PROTEIN3D ??
  path.join(os.homedir(), 'src/jb2plugins/jbrowse-plugin-protein3d')
const schema = JSON.parse(
  fs.readFileSync(path.join(plugin, 'schema/ProteinViewLaunch.schema.json'), 'utf8'),
)
const validate = new Ajv2020({ allErrors: true, strict: false }).compile(schema)
// the checks a launch makes, bundled from the checkout's source
const bundled = await build({
  stdin: {
    contents: `export { settingRefusals } from './src/ProteinView/color/setting'
export { checkedFigure } from './src/ProteinView/markProblems'`,
    resolveDir: plugin,
  },
  bundle: true,
  format: 'esm',
  platform: 'node',
  write: false,
})
const { settingRefusals, checkedFigure } = await import(
  `data:text/javascript;base64,${Buffer.from(bundled.outputFiles[0].contents).toString('base64')}`
)
function refusals(view) {
  const lines = settingRefusals(view)
  try {
    checkedFigure(view, view.structures)
  } catch (e) {
    lines.push(e.message)
  }
  return lines
}
const files = fs.readdirSync(dir).filter(f => f.endsWith('.json'))
let failed = false
for (const f of files) {
  const spec = JSON.parse(fs.readFileSync(path.join(dir, f), 'utf8'))
  const [view] = spec.views
  const problems = [
    ...(validate(view) ? [] : [JSON.stringify(validate.errors, null, 1)]),
    ...refusals(view),
  ]
  failed ||= problems.length > 0
  console.log(f, problems.length > 0 ? problems.join('\n') : 'valid')
}
if (flag === '--shots') {
  const { default: puppeteer } = await import('puppeteer')
  const browser = await puppeteer.launch({
    headless: true,
    // no GPU here: Mol* needs software WebGL, which Chrome now gives only
    // when asked
    args: ['--no-sandbox', '--disable-setuid-sandbox', '--enable-unsafe-swiftshader',
      '--user-agent=Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/141.0.0.0 Safari/537.36'],
    defaultViewport: { width: 1000, height: 760 },
  })
  for (const f of files) {
    const spec = fs.readFileSync(path.join(dir, f), 'utf8')
    const url = `https://jbrowse.org/code/jb2/main/#config=${encodeURIComponent('/ucsc/hg38/config.json')}&session=spec-${encodeURIComponent(spec.trim())}`
    const page = await browser.newPage()
    const problems = []
    page.on('pageerror', e => problems.push(e.message))
    await page.goto(url, { waitUntil: 'domcontentloaded', timeout: 60000 })
    await page.waitForSelector('[data-testid="protein-view-ready"]', { timeout: 120000 })
    // Mol* settles a moment after the view reports ready
    await new Promise(r => setTimeout(r, 4000))
    // below JBrowse's menu bar
    await page.screenshot({
      path: path.join(dir, f.replace('.json', '-protein3d.png')),
      clip: { x: 0, y: 48, width: 1000, height: 712 },
    })
    const notices = await page.evaluate(() =>
      (window.JBrowseRootModel?.session?.views ?? [])
        .filter(v => v.type === 'ProteinView')
        .flatMap(v => [...(v.shownNotices ?? [])].map(String)),
    )
    for (const n of [...problems, ...notices]) {
      failed = true
      console.log(f, 'problem:', n)
    }
    await page.close()
  }
  await browser.close()
}
process.exit(failed ? 1 : 0)
