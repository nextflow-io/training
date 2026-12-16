// Step manifests for the VS Code extension: `<page>/steps.json` for each English page with `<Instruction>`s,
// and `/steps.json`, the courses and their pages in sidebar order. See src/markdown/steps.mjs.
import type { APIRoute, GetStaticPaths } from 'astro';
import { getCollection, render, type CollectionEntry } from 'astro:content';
import { pathToFileURL } from 'node:url';
import { getCatalog } from '../../catalog';
import { translatedLocales } from '../../locales.mjs';
import { resolveSteps, scriptDir } from '../../markdown/steps.mjs';

type Section = { anchor: string; title: string; depth: number; steps: object[] };

// Builds run in docs/.
const repoRoot = pathToFileURL(`${process.cwd()}/../`);
const url = (id: string) => `${import.meta.env.BASE_URL}${id}/`;

async function manifest(entry: CollectionEntry<'docs'>) {
  const { headings, remarkPluginFrontmatter } = await render(entry);
  if (!remarkPluginFrontmatter.steps) return;
  const sections: Section[] = [];
  for (const { heading, ...step } of resolveSteps(headings, remarkPluginFrontmatter.steps)) {
    const h = headings[heading] ?? { slug: '_top', text: entry.data.title, depth: 1 };
    if (sections.at(-1)?.anchor !== h.slug) sections.push({ anchor: h.slug, title: h.text, depth: h.depth, steps: [] });
    sections.at(-1)!.steps.push(step);
  }
  return { page: entry.id, title: entry.data.title, url: url(entry.id), dir: scriptDir(entry.id, repoRoot), sections };
}

export const getStaticPaths = (async () => {
  const lang = new RegExp(`^(${translatedLocales.join('|')})/`);
  const entries = new Map((await getCollection('docs')).filter((e) => !lang.test(e.id)).map((e) => [e.id, e]));
  const manifests = new Map<string, object>();
  for (const entry of entries.values()) {
    const m = entry.body?.includes('<Instruction') && (await manifest(entry));
    if (m) manifests.set(entry.id, m);
  }

  const page = (slug: string) => ({
    page: slug,
    title: entries.get(slug)!.data.title,
    url: url(slug),
    ...(manifests.has(slug) && { steps: `${url(slug)}steps.json` }),
  });
  const course = (id: string, title: string, slugs: (string | undefined)[]) => ({
    id,
    title,
    url: url(id),
    dir: scriptDir(id, repoRoot),
    pages: slugs.filter((s): s is string => !!s).map(page),
  });
  const { courses, sideQuests } = await getCatalog();
  const index = {
    courses: [
      ...courses.map((c) => course(c.id, c.title, [c.start, ...c.parts.map((p) => p.slug)])),
      ...sideQuests.groups.flatMap((g) =>
        g.quests.map((q) =>
          course(
            q.slug,
            q.title,
            q.parts.map((p) => p.slug),
          ),
        ),
      ),
    ],
  };

  return [
    { params: { slug: undefined }, props: { body: index } },
    ...[...manifests].map(([slug, body]) => ({ params: { slug }, props: { body } })),
  ];
}) satisfies GetStaticPaths;

export const GET: APIRoute = ({ props }) => Response.json(props.body);
