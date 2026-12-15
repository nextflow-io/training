/**
 * Sätteri hast plugin: every `<Diagram>` and every image that stands alone in its paragraph becomes a
 * numbered figure.
 *
 * The number is the closest numbered heading above it plus a letter: the second image after
 * `### 1.4. …` is 1.4b, with the id `fig-1-4b`. Images before the first numbered heading are
 * Intro-a, Intro-b, …; on a page with no numbered headings they are 1, 2, 3. The label adds the course
 * (or Side Quest) and the part: "Hello Nextflow Figure 2-1.4b", and "Hello Nextflow Figure 2-a" for the
 * first intro figure. Ids stay page-local. An image title
 * (`![alt](src "Caption")`) or a Diagram's `caption` becomes the caption after the number. Without one, the
 * label sits below the figure and always shows; the caption text, if any, follows the number.
 */
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { courses, sideQuests } from '../courses.mjs';
import { translatedLocales } from '../locales.mjs';
import { sidebar } from '../sidebar.mjs';

const HEADING = /^h[1-6]$/;
const NUMBER = /^\s*(\d+(?:\.\d+)*)\.?\s/;
const isElement = (node, tag) => node?.type === 'element' && (!tag || node.tagName === tag);
const isBlank = (node) => node.type === 'text' && !node.value.trim();
// Astro may already have moved the src into its image marker.
const imageSrc = (img) => String(img.properties?.src ?? img.properties?.__ASTRO_IMAGE_ ?? '');

/** 0 → a, 25 → z, 26 → aa */
export function letters(n) {
  let s = '';
  for (n += 1; n > 0; n = Math.floor((n - 1) / 26)) s = String.fromCharCode(97 + ((n - 1) % 26)) + s;
  return s;
}

/**
 * Figure numbers and ids in page order, from each figure's section number (null before the first).
 * With a chapter, numbers start `<chapter>-`, and intro figures are `<chapter>-a`.
 */
export function figureNumbers(sections, chapter = '') {
  const numbered = sections.some((s) => s !== null);
  const counts = new Map();
  return sections.map((section, i) => {
    if (!numbered) {
      const n = String(i + 1);
      return { label: chapter ? `${chapter}-${n}` : n, id: `fig-${n}` };
    }
    const n = counts.get(section) ?? 0;
    counts.set(section, n + 1);
    const local = `${section ?? 'Intro-'}${letters(n)}`;
    const label = chapter ? `${chapter}-${section ?? ''}${letters(n)}` : local;
    return { label, id: `fig-${local.toLowerCase().replaceAll('.', '-')}` };
  });
}

// Same rules as catalog.ts: a part is a numbered lesson other than 00_.
const leaf = (s) => s.slice(s.lastIndexOf('/') + 1);
const isPart = (slug) => /^\d\d_/.test(leaf(slug)) && !/^00_/.test(leaf(slug));
const flatten = (items) =>
  items.flatMap((i) => (typeof i === 'string' ? [i] : i.items ? flatten(i.items) : i.slug ? [i.slug] : []));
const has = (item, id) => (typeof item === 'string' ? item === id : item.slug === id);
function findGroup(items, id) {
  for (const item of items) {
    if (typeof item === 'string' || !item.items) continue;
    if (item.items.some((i) => has(i, id))) return item;
    const found = findGroup(item.items, id);
    if (found) return found;
  }
}

/**
 * The name and chapter that start a page's figure labels: a course's sidebar label and the page's
 * part number, or a Side Quest's label (its page title when it is one page) and part number.
 */
export function figureContext(slug, pageTitle = '') {
  const chapterIn = (slugs) => {
    const i = slugs.filter(isPart).indexOf(slug);
    return i >= 0 ? String(i + 1) : '';
  };
  for (const course of courses) {
    const group = findGroup(sidebar, course.id);
    const slugs = group ? flatten(group.items) : [];
    if (slugs.includes(slug)) return { name: group.label, chapter: chapterIn(slugs) };
  }
  const sq = findGroup(sidebar, sideQuests.id);
  if (!sq || !flatten(sq.items).includes(slug)) return { name: '', chapter: '' };
  for (const category of sq.items) {
    for (const quest of typeof category === 'string' ? [] : (category.items ?? [])) {
      if (typeof quest === 'string') {
        if (quest === slug) return { name: pageTitle.replace(/^Part \d+:\s*/i, ''), chapter: '' };
      } else if (flatten(quest.items ?? []).includes(slug)) {
        return { name: quest.label, chapter: chapterIn(flatten(quest.items)) };
      }
    }
  }
  return { name: sq.label, chapter: '' };
}

/** The page's slug, without its language folder: `hello_nextflow/02_hello_channels`. */
function pageSlug(fileURL) {
  if (!fileURL) return '';
  const path = fileURLToPath(fileURL).replaceAll('\\', '/');
  const i = path.lastIndexOf('/content/docs/');
  if (i === -1) return '';
  return path
    .slice(i + '/content/docs/'.length)
    .replace(new RegExp(`^(${translatedLocales.join('|')})/`), '')
    .replace(/\.mdx?$/, '')
    .toLowerCase()
    .replace(/(^|\/)index$/, '');
}

const words = new Map();
/** The word "Figure" in the page's language (`nf.figure` in src/content/i18n/<lang>.json). */
function figureWord(fileURL) {
  const path = fileURL ? fileURLToPath(fileURL) : '';
  const lang =
    new RegExp(`[/\\\\]content[/\\\\]docs[/\\\\](${translatedLocales.join('|')})[/\\\\]`).exec(path)?.[1] ?? 'en';
  if (!words.has(lang)) {
    let word = 'Figure';
    try {
      word =
        JSON.parse(readFileSync(new URL(`../content/i18n/${lang}.json`, import.meta.url), 'utf8'))['nf.figure'] ?? word;
    } catch {}
    words.set(lang, word);
  }
  return words.get(lang);
}

export function figures() {
  return {
    name: 'nf-figures',
    after(root, ctx) {
      // Document order: numbered headings set the section, lone images are figures.
      const found = [];
      let section = null;
      const walk = (node) => {
        if (isElement(node) && HEADING.test(node.tagName)) {
          const m = NUMBER.exec(ctx.textContent(node));
          if (m) section = m[1];
          return;
        }
        if (node.type === 'mdxJsxFlowElement' && node.name === 'Diagram') {
          const attr = node.attributes.find((a) => a.type === 'mdxJsxAttribute' && a.name === 'caption');
          const attributes = node.attributes.filter((a) => a !== attr);
          found.push({ node, content: { ...node, attributes }, caption: attr?.value, section });
          return;
        }
        if (isElement(node, 'img') && /\.drawio\.svg\b/.test(imageSrc(node))) {
          const page = ctx.fileURL ? fileURLToPath(ctx.fileURL) : 'a page';
          throw new Error(
            `${page}: draw.io diagram as a Markdown image (${imageSrc(node)}). Use <Diagram src="<course>/img/<name>.drawio.svg" />, which sizes it and inverts it in dark mode.`,
          );
        }
        if (isElement(node, 'p')) {
          const kids = node.children.filter((c) => !isBlank(c));
          if (kids.length === 1 && isElement(kids[0], 'img')) {
            const { title, ...properties } = kids[0].properties ?? {};
            found.push({ node, content: { ...kids[0], properties }, caption: title, section });
          }
        }
        for (const child of node.children ?? []) walk(child);
      };
      walk(root);
      if (!found.length) return;

      const word = figureWord(ctx.fileURL);
      const { name, chapter } = figureContext(pageSlug(ctx.fileURL), ctx.data.astro?.frontmatter?.title);
      const numbers = figureNumbers(
        found.map((f) => f.section),
        chapter,
      );
      found.forEach(({ node, content, caption: text }, i) => {
        const { label, id } = numbers[i];
        const caption = [
          {
            type: 'element',
            tagName: 'a',
            // The short label ("Figure 2-1a"); the full one, with the course, shows on hover.
            properties: {
              href: `#${id}`,
              className: ['nf-figure-number'],
              title: `${name ? `${name} ` : ''}${word} ${label}`,
            },
            children: [{ type: 'text', value: `${word} ${label}` }],
          },
        ];
        const hasText = typeof text === 'string' && text.trim() !== '';
        if (hasText) caption.push({ type: 'text', value: ` ${text}` });
        ctx.replaceNode(node, {
          type: 'element',
          tagName: 'figure',
          properties: { id, className: ['nf-figure'] },
          // The label follows the figure, so the text before it can introduce the figure; every figure shows its number.
          children: [content, { type: 'element', tagName: 'figcaption', properties: {}, children: caption }],
        });
      });
    },
  };
}
