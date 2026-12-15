// YAML frontmatter for each page's Markdown version, keyed by the .md file's path in the build.
// The page-markdown integration writes it into the .md files, then deletes this file.
import type { APIRoute } from 'astro';
import { getCollection } from 'astro:content';
import { pageContext } from '../catalog';
import { locales } from '../locales.mjs';

const translated = Object.keys(locales).filter((l) => l !== 'root');

export const GET: APIRoute = async ({ site }) => {
  const entries = await getCollection('docs');
  const ids = new Set(entries.map((e) => e.id));
  const localeOf = (id: string) => translated.find((l) => id === l || id.startsWith(`${l}/`));
  const abs = (path: string) => new URL(`${import.meta.env.BASE_URL}/${path}`.replace(/\/{2,}/g, '/'), site).href;

  const out: Record<string, string> = {};
  for (const entry of entries) {
    const own = localeOf(entry.id);
    // An English page also stands in for each translation that is missing.
    const routes = own
      ? [{ id: entry.id, locale: own }]
      : [
          { id: entry.id, locale: undefined },
          ...translated
            .map((l) => ({ id: entry.id === 'index' ? l : `${l}/${entry.id}`, locale: l }))
            .filter((r) => !ids.has(r.id)),
        ];
    for (const route of routes) {
      const ctx = await pageContext(route);
      const { title, description, duration, video } = entry.data;
      const fields = {
        title,
        description,
        url: abs(route.id === 'index' ? '' : `${route.id}/`),
        site: 'Nextflow Training',
        language: own ?? 'en',
        course: ctx.course && {
          title: ctx.course.title,
          url: new URL(ctx.href(ctx.course.id), site).href,
          part: ctx.partIndex >= 0 ? ctx.partIndex + 1 : undefined,
          parts: ctx.partIndex >= 0 ? ctx.course.parts.length : undefined,
        },
        duration_minutes: duration,
        video_walkthrough: video && `https://www.youtube.com/watch?v=${video}`,
        share_image: abs(`og/${entry.id}.png`),
      };
      out[`${route.id}.md`] = `---\n${yaml(fields)}---\n\n`;
    }
  }
  return new Response(JSON.stringify(out));
};

// JSON scalars are valid YAML.
function yaml(fields: Record<string, unknown>, indent = ''): string {
  return Object.entries(fields)
    .filter(([, v]) => v !== undefined)
    .map(([k, v]) =>
      v && typeof v === 'object'
        ? `${indent}${k}:\n${yaml(v as Record<string, unknown>, `${indent}  `)}`
        : `${indent}${k}: ${JSON.stringify(v)}\n`,
    )
    .join('');
}
