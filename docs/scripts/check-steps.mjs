#!/usr/bin/env node
/**
 * check-steps.mjs — lint `<Instruction>` instructions in the English pages (src/markdown/steps.mjs).
 *
 *   node scripts/check-steps.mjs [dir]           # default: src/content/docs
 *   node scripts/check-steps.mjs --dist dist     # also check built pages against their steps.json
 *
 * Checks unknown or non-literal props, `file` paths missing from the course's scripts folder, `line`,
 * `terminal` and `id` values, and duplicate pinned IDs. Computed IDs contain a `/` and pinned ones can't,
 * so the two never collide. With --dist, each built page's `data-step-id`s must equal its steps.json.
 * Run from docs/. Exit code 1 on any problem.
 */
import { readdirSync, readFileSync, statSync } from 'node:fs';
import { join, relative, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { mdxToJs } from 'satteri';
import { translatedLocales } from '../src/locales.mjs';
import { checkStep, scriptDir, steps } from '../src/markdown/steps.mjs';

const args = process.argv.slice(2);
const distFlag = args.indexOf('--dist');
const DIST = distFlag === -1 ? undefined : args[distFlag + 1];
const ROOT = args.find((a, i) => !a.startsWith('--') && (distFlag === -1 || i !== distFlag + 1)) ?? 'src/content/docs';
const repoRoot = pathToFileURL(`${resolve('..')}/`);

const problems = [];
const walk = function* (dir, test) {
  for (const entry of readdirSync(dir)) {
    const path = join(dir, entry);
    if (statSync(path).isDirectory()) yield* walk(path, test);
    else if (test(path)) yield path;
  }
};

for (const file of walk(ROOT, (p) => p.endsWith('.mdx'))) {
  const id = relative(ROOT, file).replace(/\.mdx$/, '');
  if (translatedLocales.includes(id.split('/')[0])) continue;
  const source = readFileSync(file, 'utf8');
  if (!source.includes('<Instruction')) continue;
  const { data } = await mdxToJs(source, {
    hastPlugins: [steps()],
    features: { headingAttributes: true },
    data: { astro: { frontmatter: {} } },
  });
  const dir = scriptDir(id, repoRoot);
  const pinned = new Set();
  for (const { text, props } of data.astro.frontmatter.steps ?? []) {
    const errors = checkStep(props, dir, repoRoot);
    if (pinned.has(props.id)) errors.push(`duplicate id "${props.id}"`);
    if (typeof props.id === 'string') pinned.add(props.id);
    for (const e of errors) problems.push(`${file}: "${text}": ${e}`);
  }
}

if (DIST) {
  for (const json of walk(DIST, (p) => p.endsWith('/steps.json') && relative(DIST, p) !== 'steps.json')) {
    const expected = JSON.parse(readFileSync(json, 'utf8')).sections.flatMap((s) => s.steps.map((st) => st.id));
    const html = readFileSync(json.replace(/steps\.json$/, 'index.html'), 'utf8');
    const rendered = [...html.matchAll(/<label class="nf-step"[^>]*?data-step-id="([^"]*)"/g)].map((m) => m[1]);
    const boxes = html.match(/<label class="nf-step"/g)?.length ?? 0;
    if (boxes !== expected.length || rendered.join('\n') !== expected.join('\n')) {
      problems.push(
        `${json}: page has ${boxes} steps (${rendered.length} with IDs), steps.json has ${expected.length}`,
      );
    }
  }
}

for (const p of problems) console.log(p);
console.log(problems.length ? `\n${problems.length} problem(s)` : 'Steps OK');
process.exit(problems.length ? 1 : 0);
