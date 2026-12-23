// Build-time course catalogue: courses.mjs joined with sidebar.mjs and each page's frontmatter.
import { getCollection } from 'astro:content';
import { courses as courseConfig, groups, sideQuests as sqConfig } from './courses.mjs';
import { sidebar } from './sidebar.mjs';

export type Part = { slug: string; title: string; pageTitle: string; description?: string; minutes?: number };
/** A page after the numbered parts: the course summary, challenges, or another closing page. */
export type Extra = Part & { kind: 'summary' | 'challenges' | 'extra' };
export type Course = {
  id: string;
  title: string;
  description: string;
  group: keyof typeof groups;
  icon: string;
  blurb: string;
  intro?: string;
  short?: string;
  level?: string;
  buildsOn: string[];
  next: string[];
  start?: string;
  summary?: string;
  survey?: string;
  parts: Part[];
  /** In sidebar order, after the parts. Includes the summary. */
  extras: Extra[];
  minutes: number;
  /** Some parts have no `duration`, so `minutes` is a lower bound. */
  partial: boolean;
  /** Side Quests only: the sidebar category it is listed under. */
  category?: string;
  /** A one-page Side Quest: its overview page is also its only part. */
  single?: boolean;
};
export type QuestGroup = { label: string; quests: Course[] };
export type SideQuests = {
  id: string;
  title: string;
  description: string;
  group: keyof typeof groups;
  icon: string;
  start?: string;
  groups: QuestGroup[];
};
/** What the client store needs about each item a learner can add to My courses. */
export type ClientItem = {
  id: string;
  title: string;
  parts: string[];
  minutes: number;
  partial?: boolean;
  sq?: boolean;
  buildsOn?: string[];
};

type SidebarItem = string | { slug?: string; label?: string; link?: string; items?: SidebarItem[] };

const leaf = (s: string) => s.slice(s.lastIndexOf('/') + 1);
const isPart = (slug: string) => /^\d\d_/.test(leaf(slug)) && !/^00_/.test(leaf(slug));
const slugOf = (item: SidebarItem) => (typeof item === 'string' ? item : item.slug);
export const flatten = (items: SidebarItem[]): string[] =>
  items.flatMap((i) => (typeof i === 'string' ? [i] : i.items ? flatten(i.items) : i.slug ? [i.slug] : []));

/** The sidebar group whose items include the overview page `id`. Its label is the course's short title. */
function findGroup(items: SidebarItem[], id: string): { label?: string; items: SidebarItem[] } | undefined {
  for (const item of items) {
    if (typeof item === 'string' || !item.items) continue;
    if (item.items.some((i) => slugOf(i) === id)) return item as { label?: string; items: SidebarItem[] };
    const found = findGroup(item.items, id);
    if (found) return found;
  }
}

export const shortTitle = (title: string) => title.replace(/^Part \d+:\s*/i, '');

let cache: Promise<{ courses: Course[]; sideQuests: SideQuests }> | undefined;

export function getCatalog() {
  return (cache ??= build());
}

async function build() {
  const entries = new Map((await getCollection('docs')).map((e) => [e.id || 'index', e]));
  const page = (slug: string) => {
    const entry = entries.get(slug);
    if (!entry) throw new Error(`courses.mjs: no page for "${slug}"`);
    return entry.data as { title: string; description?: string; duration?: number; builds_on?: string[] };
  };
  const part = (slug: string): Part => ({
    slug,
    title: shortTitle(page(slug).title),
    pageTitle: page(slug).title,
    description: page(slug).description,
    minutes: page(slug).duration,
  });

  /** The pages of a course or Side Quest, in sidebar order; `slugs[0]` is its overview page. */
  const pagesOf = (slugs: string[], title: string) => {
    const [id] = slugs;
    const start = slugs.find((s) => /^0+_|^orientation$/.test(leaf(s)));
    const survey = slugs.find((s) => leaf(s) === 'survey');
    const parts = slugs.filter(isPart).map(part);
    // "Splitting and Grouping: Challenges" is listed as "Challenges".
    const prefix = `${title}: `;
    const extras: Extra[] = slugs
      .filter((s) => s !== id && s !== start && s !== survey && !isPart(s))
      .map((s) => {
        const p = part(s);
        const kind = leaf(s) === 'next_steps' ? 'summary' : /challenge/.test(leaf(s)) ? 'challenges' : 'extra';
        return { ...p, kind, title: p.title.startsWith(prefix) ? p.title.slice(prefix.length) : p.title };
      });
    return { start, survey, summary: slugs.find((s) => leaf(s) === 'next_steps'), parts, extras };
  };

  const courses: Course[] = courseConfig.map((c) => {
    const group = findGroup(sidebar, c.id);
    if (!group) throw new Error(`courses.mjs: "${c.id}" is not an overview page in sidebar.mjs`);
    const title = group.label ?? page(c.id).title;
    const pages = pagesOf(flatten(group.items), title);
    return {
      ...c,
      ...pages,
      group: c.group as Course['group'],
      next: c.next ?? [],
      buildsOn: c.buildsOn ?? [],
      title,
      description: page(c.id).description ?? '',
      minutes: pages.parts.reduce((n, p) => n + (p.minutes ?? 0), 0),
      partial: pages.parts.some((p) => !p.minutes),
    };
  });

  const sqGroup = findGroup(sidebar, sqConfig.id);
  const sqItems = sqGroup?.items;
  if (!sqItems) throw new Error(`courses.mjs: "${sqConfig.id}" is not an overview page in sidebar.mjs`);
  // Each Side Quest is a course of its own. Its first page's `duration` is the whole quest's.
  const quest = (item: SidebarItem, category: string): Course => {
    const slugs = typeof item === 'string' ? [item] : flatten(item.items ?? []);
    const id = slugs[0];
    const { title: pageTitle, description = '', duration, builds_on = [] } = page(id);
    const title = (typeof item !== 'string' && item.label) || shortTitle(pageTitle);
    const pages = pagesOf(slugs, title);
    const single = pages.parts.length === 0;
    const parts = single ? [part(id)] : pages.parts;
    return {
      ...pages,
      id,
      title,
      description,
      group: sqConfig.group as Course['group'],
      icon: sqConfig.icon,
      blurb: description,
      buildsOn: builds_on,
      next: [],
      parts,
      minutes: duration ?? parts.reduce((n, p) => n + (p.minutes ?? 0), 0),
      partial: !duration && parts.some((p) => !p.minutes),
      category,
      single,
    };
  };
  const questGroups: QuestGroup[] = sqItems
    .filter((i): i is Exclude<SidebarItem, string> => typeof i !== 'string' && !!i.items)
    .map((g) => ({ label: g.label ?? '', quests: g.items!.map((q) => quest(q, g.label ?? '')) }));

  const sideQuests: SideQuests = {
    ...sqConfig,
    group: sqConfig.group as SideQuests['group'],
    title: sqGroup!.label ?? page(sqConfig.id).title,
    description: page(sqConfig.id).description ?? '',
    start: flatten(sqItems).find((s) => leaf(s) === 'orientation'),
    groups: questGroups,
  };
  return { courses, sideQuests };
}

/** Courses then Side Quests, in canonical order: the shape the client store uses. */
export async function clientItems(): Promise<ClientItem[]> {
  const { courses, sideQuests } = await getCatalog();
  const items: ClientItem[] = [
    ...courses.map((c) => ({
      id: c.id,
      title: c.title,
      parts: c.parts.map((p) => p.slug),
      minutes: c.minutes,
      ...(c.partial && { partial: true }),
      ...(c.buildsOn.length > 0 && { buildsOn: c.buildsOn }),
    })),
    ...sideQuests.groups.flatMap((g) =>
      g.quests.map((q) => ({
        id: q.id,
        title: q.title,
        parts: q.parts.map((p) => p.slug),
        minutes: q.minutes,
        sq: true,
        ...(q.buildsOn.length > 0 && { buildsOn: q.buildsOn }),
      })),
    ),
  ];
  const ids = new Set(items.map((i) => i.id));
  for (const i of items)
    for (const b of i.buildsOn ?? []) if (!ids.has(b)) throw new Error(`"${i.id}" builds on unknown "${b}"`);
  return items;
}

export { formatMinutes } from './scripts/my-courses';

/** Where a page sits in the catalogue: its course and role, plus URL helpers for its language. */
export async function pageContext(route: { id: string; locale?: string | undefined }) {
  const { courses, sideQuests } = await getCatalog();
  const slug = route.locale ? route.id.replace(new RegExp(`^${route.locale}/?`), '') : route.id;
  const prefix = `${import.meta.env.BASE_URL.replace(/\/$/, '')}/${route.locale ? `${route.locale}/` : ''}`;
  const within = (id: string) => slug === id || slug.startsWith(`${id}/`);
  const course = [...courses, ...sideQuests.groups.flatMap((g) => g.quests)]
    .sort((a, b) => b.id.length - a.id.length)
    .find((c) => within(c.id));
  const partIndex = course ? course.parts.findIndex((p) => p.slug === slug) : -1;
  const role = !course
    ? undefined
    : slug === course.id && !course.single
      ? 'overview'
      : slug === course.start
        ? 'start'
        : slug === course.summary
          ? 'summary'
          : partIndex >= 0
            ? 'part'
            : 'other';
  return {
    slug,
    prefix,
    href: (s: string) => `${prefix}${s}/`,
    within,
    courses,
    sideQuests,
    course,
    role,
    partIndex,
    /** On a Side Quests page outside any one quest, such as the landing page. */
    inSideQuests: !course && within(sideQuests.id),
  };
}
