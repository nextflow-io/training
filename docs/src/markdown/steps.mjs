/**
 * `<Instruction>` instructions (components/Instruction.astro): the Sätteri hast plugin that finds them, and the step IDs.
 *
 * The plugin records each block-level `<Instruction>` in document order, with its props, its plain text and the
 * heading it follows, in `frontmatter.steps` (`remarkPluginFrontmatter` from `render(entry)`). It also
 * gives each `<Instruction>` its position as a `stepIndex` prop. Heading slugs don't exist yet when user plugins
 * run, so a step stores the heading's index; `resolveSteps()` turns that into the rendered slug. The page
 * (Instruction.astro) and the manifest (pages/[...slug]/steps.json.ts) both call it on the same data.
 */
import { existsSync } from 'node:fs';

export const STEP_PROPS = ['file', 'line', 'terminal', 'id'];
const HEADING = /^h[1-6]$/;
const SECTION = /^h[2-4]$/;

/** `"x"` → "x", `{33}` → 33, bare → true. Anything else is kept as its source text for the linter. */
function attrValue(value) {
  if (value === null || value === undefined) return true;
  if (typeof value === 'string') return value;
  try {
    return JSON.parse(value.value);
  } catch {
    return { expression: value.value };
  }
}

export function steps() {
  return {
    name: 'nf-steps',
    after(root, ctx) {
      const found = [];
      let headings = 0;
      let section = { heading: -1 };
      const walk = (node) => {
        if (node.type === 'element' && HEADING.test(node.tagName)) {
          if (SECTION.test(node.tagName)) section = { heading: headings, headingText: ctx.textContent(node) };
          headings++;
        }
        if (node.type === 'mdxJsxFlowElement' && node.name === 'Instruction') {
          const props = {};
          for (const a of node.attributes) {
            if (a.type === 'mdxJsxAttribute') props[a.name] = attrValue(a.value);
            else props['{...}'] = true;
          }
          ctx.setAttribute(node, 'stepIndex', String(found.length));
          found.push({ ...section, text: ctx.textContent(node).replace(/\s+/g, ' ').trim(), props });
        }
        for (const child of node.children ?? []) walk(child);
      };
      walk(root);
      if (found.length && ctx.data.astro) ctx.data.astro.frontmatter.steps = found;
    },
  };
}

/**
 * Step IDs from the plugin's records and the page's rendered headings (`render(entry).headings`):
 * the section's slug + `/` + the step's 1-based position in that section, unless `id` pins it.
 * Steps before the first section use Starlight's title anchor, `_top`.
 */
export function resolveSteps(headings, records = []) {
  const counts = new Map();
  const seen = new Set();
  return records.map(({ heading, headingText, text, props }, i) => {
    const h = heading >= 0 ? headings[heading] : { slug: '_top' };
    if (!h || (heading >= 0 && h.text !== headingText)) {
      throw new Error(`Step ${i + 1} ("${text}"): heading ${heading} is "${h?.text}", expected "${headingText}"`);
    }
    const n = (counts.get(h.slug) ?? 0) + 1;
    counts.set(h.slug, n);
    const id = typeof props.id === 'string' ? props.id : `${h.slug}/${n}`;
    if (seen.has(id)) throw new Error(`Duplicate step ID "${id}" ("${text}")`);
    seen.add(id);
    return {
      id,
      heading,
      text,
      ...Object.fromEntries(STEP_PROPS.filter((k) => k !== 'id' && k in props).map((k) => [k, props[k]])),
    };
  });
}

/** The scripts folder a page's `file` props are relative to: `hello_nextflow/…` → `hello-nextflow`, plus a matching subfolder (`nf4-science/genomics`). */
export function scriptDir(pageId, repoRoot) {
  const [top, sub] = pageId.split('/');
  const dir = top.replace(/_/g, '-');
  const nested = [sub, sub?.replace(/_/g, '-')].find((s) => s && existsSync(new URL(`${dir}/${s}/`, repoRoot)));
  return nested ? `${dir}/${nested}` : dir;
}

/** Problems with one step's props, as messages. */
export function checkStep(props, dir, repoRoot) {
  const errors = [];
  for (const [k, v] of Object.entries(props)) {
    if (!STEP_PROPS.includes(k)) errors.push(`unknown prop "${k}"`);
    else if (v?.expression !== undefined) errors.push(`${k}={${v.expression}} is not a literal`);
  }
  const { file, line, terminal, id } = props;
  if (file !== undefined && (typeof file !== 'string' || !existsSync(new URL(`${dir}/${file}`, repoRoot)))) {
    errors.push(`file "${file}" not found in ${dir}/`);
  }
  if (line !== undefined && !(Number.isInteger(line) && line > 0) && !/^\d+-\d+$/.test(line)) {
    errors.push(`line must be a number or "from-to", got ${JSON.stringify(line)}`);
  }
  if (line !== undefined && file === undefined) errors.push('line without file');
  if (terminal !== undefined && typeof terminal !== 'string' && terminal !== true)
    errors.push('terminal must be a command or bare');
  if (id !== undefined && (typeof id !== 'string' || !/^[^\s/]+$/.test(id)))
    errors.push('id must be a string without spaces or "/"');
  return errors;
}
