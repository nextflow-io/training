import * as vscode from 'vscode';

export interface CourseInfo {
  id: string;
  title: string;
  url: string;
  dir: string;
  pages: { page: string; title: string; url: string; steps?: string }[];
}

interface Manifest {
  page: string;
  title: string;
  url: string;
  dir: string;
  sections: {
    anchor: string;
    title: string;
    depth: number;
    steps: {
      id: string;
      text: string;
      file?: string;
      line?: number | string;
      terminal?: string | true;
    }[];
  }[];
}

export interface Step {
  /** Step IDs are only unique within a page. */
  key: string;
  id: string;
  page: string;
  pageTitle: string;
  url: string;
  dir: string;
  anchor: string;
  section: string;
  sectionTitle: string;
  text: string;
  file?: string;
  line?: number | string;
  terminal?: string | true;
}

export interface Course {
  id: string;
  title: string;
  dir: string;
  steps: Step[];
}

export function siteBase() {
  const url =
    vscode.workspace.getConfiguration('nextflowTraining').get<string>('siteUrl') ||
    'https://training.nextflow.io/latest/';
  return new URL(url.endsWith('/') ? url : `${url}/`);
}

async function get<T>(url: URL): Promise<T> {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${res.status} ${res.statusText} for ${url}`);
  return (await res.json()) as T;
}

/** Courses that have at least one page with instructions. */
export async function loadCourses() {
  const { courses } = await get<{ courses: CourseInfo[] }>(new URL('steps.json', siteBase()));
  return courses.filter((c) => c.pages.some((p) => p.steps));
}

export async function loadCourse(info: CourseInfo): Promise<Course> {
  const base = siteBase();
  const pages = await Promise.all(info.pages.filter((p) => p.steps).map((p) => get<Manifest>(new URL(p.steps!, base))));
  const steps = pages.flatMap((m) =>
    m.sections.flatMap((s) =>
      s.steps.map((step) => ({
        ...step,
        key: `${m.page}#${step.id}`,
        page: m.page,
        pageTitle: m.title,
        // Manifest URLs are root-relative and already include the site's base path.
        url: new URL(m.url, base).href,
        dir: m.dir,
        anchor: s.anchor,
        section: s.title.match(/^(\d+(?:\.\d+)*)\.?\s/)?.[1] ?? '',
        sectionTitle: s.title,
      })),
    ),
  );
  return { id: info.id, title: info.title, dir: info.dir, steps };
}

export const shortTitle = (pageTitle: string) => pageTitle.replace(/^Part \d+:\s*/, '');
