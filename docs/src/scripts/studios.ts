// Launching a training Studio. Every Platform call goes through the Router Worker's /api/studios
// (worker/src/studios.ts), which holds the Platform token: this page never sees it.
import aws from '../assets/ce/aws.svg?raw';
import azure from '../assets/ce/azure.svg?raw';
import google from '../assets/ce/google-cloud.svg?raw';
import seqera from '../assets/seqera-icon.svg?raw';
import { icon } from '../icons.mjs';
import { localBackend, loginEnabled } from './my-courses';
import { esc, readJSON, strings } from './ui';

export type View = 'launch' | 'configure' | 'advanced' | 'signin';
type Mode = 'cloud' | 'enterprise';
type ComputeEnv = { id: string; name: string; platform: string; primary?: true };
type Workspace = {
  orgName: string;
  workspaceId: number;
  workspaceName: string;
  orgLogo: string | null;
  /** 0: the learner chooses; null: the workspace's own default applies. */
  lifespanHours: number | null;
  computeEnvs: ComputeEnv[];
};
type Settings = {
  orgName: string;
  workspaceId: number;
  workspaceName: string;
  computeEnvId: string;
  computeEnvName?: string;
  computeEnvPlatform?: string;
  orgLogo?: string;
  lifespanHours?: number;
  isPrivate?: false;
};
type Studio = { sessionId: string; name: string; status: string; tag: string };

/** Opens the Studios dialog on any page that has one (the header renders it). */
export function openStudios(view: View) {
  document.dispatchEvent(new CustomEvent<View>('nf-studios', { detail: view }));
}

/**
 * Starts a training Studio, or just looks up a running one, and resolves to its URL. `body` names an
 * existing Studio (`sessionId`) or holds the new one's settings.
 */
async function launchStudio(body: Record<string, unknown>, settings = knownStudios()?.settings): Promise<string> {
  if (!settings) throw new Error('Studios are not set up');
  const { url } = await call<{ url: string }>('launch', {
    method: 'POST',
    body: {
      workspaceId: settings.workspaceId,
      orgName: settings.orgName,
      workspaceName: settings.workspaceName,
      ...body,
    },
  });
  const known = knownStudios();
  const studio = known?.studios.find((s) => s.sessionId === body.sessionId);
  if (known && studio) {
    if (STARTABLE.includes(studio.status)) {
      studio.status = 'starting';
      saveLaunch(known);
    }
  } else void refreshStudios();
  return url;
}

/**
 * Launches with `button` showing `label` and a spinner, then opens the Studio in a new tab. Resolves to the
 * URL when the browser blocked the tab, else null. On failure the button is restored and the error rethrown.
 */
export async function launchInTab(
  button: HTMLButtonElement,
  label: string,
  body: Record<string, unknown>,
  settings?: Settings,
): Promise<string | null> {
  const html = button.innerHTML;
  button.setAttribute('aria-busy', 'true');
  button.disabled = true;
  button.innerHTML = `<span class="nf-studios-spin"></span>${esc(label)}`;
  try {
    const url = await launchStudio(body, settings);
    const tab = window.open(url, '_blank');
    // Safari allows a new tab only during the click, and Platform can take seconds to answer.
    if (!tab) return url;
    tab.opener = null;
    return null;
  } catch (e) {
    button.removeAttribute('aria-busy');
    button.disabled = false;
    button.innerHTML = html;
    throw e;
  }
}

/** Studios can be used: a Seqera login or advanced mode, on a build with the Worker's /api. */
export function studiosOn(user: { via?: string } | null | undefined) {
  return loginEnabled && (user?.via === 'seqera' || enterpriseOn());
}

/** A Studio status in the learner's language, or as Platform names it when there is no translation. */
export function statusLabel(t: (key: string) => string, status: string) {
  const label = t(`status.${status}`);
  return label === `status.${status}` ? status : label;
}

/** The error needs the dialog: signing in, reconnecting or a new enterprise token. */
export function needsDialog(e: unknown) {
  return e instanceof ApiError && !!(e.body.reconnect || e.body.signin || e.body.enterprise);
}

/** Advanced mode is set up in this browser. The cookie holds no secret: the token is in an HttpOnly one. */
export function enterpriseOn() {
  return document.cookie.split('; ').includes('nf_studios_ent=1');
}

export const STARTABLE = ['stopped', 'errored'];
const DELETABLE = ['stopped', 'errored', 'buildFailed'];
const STOPPABLE = ['running', 'starting'];
const TAG = import.meta.env.PUBLIC_STUDIOS_TAG || 'latest';
const ENTERPRISE_KEY = 'nf-studios-enterprise';
// Bump the version when the Worker's workspace list changes shape, so browsers drop their old copy.
const OPTIONS_KEY = 'nf-studios-options-2';
const OPTIONS_AGE = 24 * 60 * 60 * 1000;

/** The workspace scan takes seconds, so it is kept for a day per account; Configure has a refresh button. */
function cachedOptions(who: string): Workspace[] | null {
  const c = readJSON<{ who: string; at: number; workspaces: Workspace[] }>(OPTIONS_KEY);
  return c?.who === who && Date.now() - c.at < OPTIONS_AGE ? c.workspaces : null;
}

function cacheOptions(who: string, workspaces: Workspace[]) {
  localStorage.setItem(OPTIONS_KEY, JSON.stringify({ who, at: Date.now(), workspaces }));
}

const LAUNCH_KEY = 'nf-studios-launch';

/** Writes the cached Studio list and, when it changed, tells the header menu and launch buttons to redraw. */
function saveLaunch(launch: Launch | null) {
  const json = launch && JSON.stringify(launch);
  // Unchanged: nothing to redraw, but a poll still has to be re-armed.
  if (json === localStorage.getItem(LAUNCH_KEY)) return watchStudios();
  if (json) localStorage.setItem(LAUNCH_KEY, json);
  else localStorage.removeItem(LAUNCH_KEY);
  document.dispatchEvent(new Event('nf-studios-changed'));
}

/** How many of the learner's training Studios are running and starting, as last seen; zero counts left out. */
export function activeStudios(): [status: 'running' | 'starting', n: number][] {
  const studios = knownStudios()?.studios ?? [];
  return (['running', 'starting'] as const)
    .map((status) => [status, studios.filter((s) => s.status === status).length] as [typeof status, number])
    .filter(([, n]) => n > 0);
}
/** `who` is the Worker's name for the account: a copy left by someone else on a shared browser is not shown. */
type Launch = { who: string; settings: Settings; studios: Studio[] };

/** The settings and the learner's training Studios as last seen, shown at once while a fresh copy loads. */
export function knownStudios() {
  const launch = readJSON<Launch>(LAUNCH_KEY);
  const sub = (localBackend.load() as { account?: { sub?: string } } | null)?.account?.sub;
  return launch && (launch.who?.startsWith('enterprise:') || launch.who === `cloud:${sub}`) ? launch : null;
}

/** The settings and Studio list, fetched and cached; null when Studios are not set up yet. */
async function fetchLaunch(): Promise<Launch | null> {
  const data = await call<{ mode: Mode; web: string; settings: Settings | null; who: string }>('settings');
  const settings = data.mode === 'cloud' ? data.settings : enterpriseSettings(data.web);
  if (!settings) {
    saveLaunch(null);
    return null;
  }
  const { studios } = await call<{ studios: Studio[] }>(`list?workspaceId=${settings.workspaceId}`);
  const fresh = { who: data.who, settings, studios };
  saveLaunch(fresh);
  return fresh;
}

/**
 * Refreshes the cached Studios; failures are left to the dialog to explain. A token that is gone or belongs
 * to another account drops the cache, which may hold someone else's Studios on a shared browser.
 */
export const refreshStudios = () =>
  fetchLaunch().catch((e) => {
    if (needsDialog(e)) saveLaunch(null);
    return null;
  });

const TRANSIENT = ['starting', 'stopping'];
let polling = 0;

/** While a Studio is starting or stopping, re-fetches the list now and then so every view catches up. */
function watchStudios() {
  if (polling || !knownStudios()?.studios.some((s) => TRANSIENT.includes(s.status))) return;
  polling = window.setTimeout(() => {
    polling = 0;
    if (document.hidden) watchStudios();
    // A failed fetch saves nothing, which ends the polling.
    else void refreshStudios();
  }, 12_000);
}
document.addEventListener('nf-studios-changed', watchStudios);
watchStudios();

/** Drops the cached workspaces and Studios: they name the learner's workspaces, so they go when they sign out. */
export function forgetStudios() {
  localStorage.removeItem(OPTIONS_KEY);
  saveLaunch(null);
}

const CE_ICONS: Record<string, string> = {
  'aws-cloud': aws,
  'google-cloud': google,
  'azure-cloud': azure,
  'seqeracompute-platform': seqera,
};

// Material Design Icons (Apache 2.0), as Seqera Platform shows Studio statuses.
const SLICE =
  'M12 2C17.5 2 22 6.5 22 12C22 17.5 17.5 22 12 22C6.5 22 2 17.5 2 12C2 6.5 6.5 2 12 2M12 4C7.58 4 4 7.58 4 12C4 16.42 7.58 20 12 20C16.42 20 20 16.42 20 12C20 7.58 16.42 4 12 4M12 5C15.87 5 19 8.13 19 12C19 13.93 18.22 15.68 16.95 16.95L12 12V5Z';
const STOP = 'M12,2A10,10 0 0,0 2,12A10,10 0 0,0 12,22A10,10 0 0,0 22,12A10,10 0 0,0 12,2M9,9H15V15H9';
const DOTS =
  'M16,12A2,2 0 0,1 18,10A2,2 0 0,1 20,12A2,2 0 0,1 18,14A2,2 0 0,1 16,12M10,12A2,2 0 0,1 12,10A2,2 0 0,1 14,12A2,2 0 0,1 12,14A2,2 0 0,1 10,12M4,12A2,2 0 0,1 6,10A2,2 0 0,1 8,12A2,2 0 0,1 6,14A2,2 0 0,1 4,12Z';
const WRENCH =
  'M22.7,19L13.6,9.9C14.5,7.6 14,4.9 12.1,3C10.1,1 7.1,0.6 4.7,1.7L9,6L6,9L1.6,4.7C0.4,7.1 0.9,10.1 2.9,12.1C4.8,14 7.5,14.5 9.8,13.6L18.9,22.7C19.3,23.1 19.9,23.1 20.3,22.7L22.6,20.4C23.1,20 23.1,19.3 22.7,19Z';
const ALERT =
  'M13,13H11V7H13M13,17H11V15H13M12,2A10,10 0 0,0 2,12A10,10 0 0,0 12,22A10,10 0 0,0 22,12A10,10 0 0,0 12,2Z';
const STATUS: Record<string, [tone: string, path: string]> = {
  running: ['blue', SLICE],
  stopped: ['grey', STOP],
  stopping: ['outlined', STOP],
  starting: ['outlined', DOTS],
  building: ['outlined', WRENCH],
  errored: ['red', ALERT],
  buildFailed: ['red', ALERT],
};

export function pill(status: string, label: string) {
  const [tone, d] = STATUS[status] ?? ['outlined', DOTS];
  return `<span class="nf-studios-pill is-${tone}"><svg viewBox="0 0 24 24" width="12" height="12" aria-hidden="true"><path fill="currentColor" d="${d}"/></svg>${esc(label)}</span>`;
}

/** The org's logo over its initial, which shows when there is no logo or it fails to load. */
function avatar(name: string, logo: string | null | undefined) {
  return (
    `<span class="nf-avatar" aria-hidden="true">${esc(name.charAt(0).toUpperCase())}` +
    (logo ? `<img src="/api/studios/avatar/?id=${encodeURIComponent(logo)}" alt="" loading="lazy">` : '') +
    `</span>`
  );
}

/** A styled stand-in for a select, whose options cannot show images. The hidden select keeps the value and fires change. */
function picker(
  select: HTMLSelectElement,
  iconFor: (value: string) => string = () => '',
  tagFor: (value: string) => string = () => '',
) {
  const labelId = select.getAttribute('aria-labelledby')!;
  const button = document.createElement('button');
  button.type = 'button';
  button.className = 'nf-picker';
  button.id = `nf-picker-${select.name}`;
  button.setAttribute('aria-haspopup', 'listbox');
  button.setAttribute('aria-expanded', 'false');
  button.setAttribute('aria-labelledby', `${labelId} ${button.id}`);
  const list = document.createElement('ul');
  list.className = 'nf-picker-list';
  list.setAttribute('role', 'listbox');
  list.setAttribute('aria-labelledby', labelId);
  list.tabIndex = -1;
  list.hidden = true;
  select.hidden = true;
  select.before(button, list);
  const row = (o: HTMLOptionElement) =>
    `${iconFor(o.value)}<span class="nf-picker-text">${esc(o.text)}</span>${tagFor(o.value)}`;
  const sync = () => {
    const o = select.selectedOptions[0];
    button.innerHTML = o ? row(o) : '';
    button.disabled = select.disabled;
  };
  new MutationObserver(sync).observe(select, { childList: true, attributes: true, subtree: true });
  sync();
  let active = 0;
  const mark = () => {
    [...list.children].forEach((li, i) => li.classList.toggle('is-active', i === active));
    const li = list.children[active];
    if (!li) return;
    list.setAttribute('aria-activedescendant', li.id);
    li.scrollIntoView({ block: 'nearest' });
  };
  // Fixed to the viewport, so the dialog's scrolling body neither clips the list nor grows with it.
  const place = () => {
    const r = button.getBoundingClientRect();
    const below = innerHeight - r.bottom - 12;
    const above = r.top - 12;
    const up = below < 200 && above > below;
    list.style.left = `${r.left}px`;
    list.style.width = `${r.width}px`;
    list.style.maxHeight = `${Math.min(260, up ? above : below)}px`;
    list.style.top = up ? '' : `${r.bottom + 4}px`;
    list.style.bottom = up ? `${innerHeight - r.top + 4}px` : '';
  };
  const moved = (e: Event) => {
    if (e.target !== list) close(false);
  };
  const open = () => {
    place();
    addEventListener('scroll', moved, true);
    addEventListener('resize', moved);
    list.innerHTML = [...select.options]
      .map((o, i) => `<li role="option" id="${button.id}-${i}" aria-selected="${o.selected}">${row(o)}</li>`)
      .join('');
    active = Math.max(0, select.selectedIndex);
    list.hidden = false;
    button.setAttribute('aria-expanded', 'true');
    list.focus();
    mark();
  };
  const close = (focus = true) => {
    removeEventListener('scroll', moved, true);
    removeEventListener('resize', moved);
    list.hidden = true;
    button.setAttribute('aria-expanded', 'false');
    if (focus) button.focus();
  };
  const choose = (i: number) => {
    if (select.selectedIndex !== i) {
      select.selectedIndex = i;
      sync();
      select.dispatchEvent(new Event('change', { bubbles: true }));
    }
    close();
  };
  button.addEventListener('click', () => (list.hidden ? open() : close()));
  button.addEventListener('keydown', (e) => {
    if (e.key !== 'ArrowDown' && e.key !== 'ArrowUp') return;
    e.preventDefault();
    open();
  });
  list.addEventListener('click', (e) => {
    const li = (e.target as Element).closest('li');
    if (li) choose([...list.children].indexOf(li));
  });
  list.addEventListener('focusout', (e) => {
    if (e.relatedTarget !== button) close(false);
  });
  list.addEventListener('keydown', (e) => {
    const n = list.children.length;
    if (e.key === 'ArrowDown') active = Math.min(n - 1, active + 1);
    else if (e.key === 'ArrowUp') active = Math.max(0, active - 1);
    else if (e.key === 'Home') active = 0;
    else if (e.key === 'End') active = n - 1;
    else if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault();
      return choose(active);
    } else if (e.key === 'Escape') {
      // Closes the list, not the dialog.
      e.preventDefault();
      e.stopPropagation();
      return close();
    } else if (e.key === 'Tab') return close(false);
    else if (e.key.length === 1) {
      const options = [...select.options];
      const next = [...options.slice(active + 1), ...options.slice(0, active + 1)].findIndex((o) =>
        o.text.toLowerCase().startsWith(e.key.toLowerCase()),
      );
      if (next < 0) return;
      active = (active + 1 + next) % n;
    } else return;
    e.preventDefault();
    mark();
  });
}

/** What a /api/studios call answered when it did not succeed. */
class ApiError extends Error {
  constructor(
    readonly status: number,
    readonly body: { reconnect?: boolean; signin?: boolean; enterprise?: string; error?: string },
  ) {
    super(body.error ?? `HTTP ${status}`);
  }
}

/** `path` without a trailing slash: one is added, as astro dev (trailingSlash: 'always') needs it to proxy to the Worker. */
async function call<T>(path: string, init: { method?: string; body?: unknown } = {}): Promise<T> {
  const [route, query] = path.split('?');
  const res = await fetch(`/api/studios/${route}/${query ? `?${query}` : ''}`, {
    method: init.method ?? 'GET',
    credentials: 'same-origin',
    headers: init.body === undefined ? {} : { 'Content-Type': 'application/json' },
    body: init.body === undefined ? undefined : JSON.stringify(init.body),
  });
  if (res.status === 204) return undefined as T;
  const body = await res.json().catch(() => ({}));
  if (!res.ok) throw new ApiError(res.status, body);
  return body as T;
}

/** Enterprise settings live in this browser, for the install they were made on. */
function enterpriseSettings(web: string): Settings | null {
  const saved = readJSON<{ web: string; settings: Settings }>(ENTERPRISE_KEY);
  return saved?.web === web ? saved.settings : null;
}

/** Seqera's sign-in, which comes back to this page with the dialog open on `view`. */
function connectHref(view: View, hash = '') {
  const back = new URL(location.href);
  back.searchParams.set('studios', view);
  return `/api/studios/connect/?return=${encodeURIComponent(back.pathname + back.search + hash)}`;
}

class StudiosDialog extends HTMLElement {
  t = strings(this);
  dialog = this.querySelector('dialog')!;
  body = this.querySelector<HTMLElement>('.nf-studios-body')!;
  /** Where to go after saving settings. */
  next: View | null = null;
  /** Opened on the way back from Seqera: asking again would reload the page forever. */
  returned = false;
  /** Choices made in Configure but not saved yet. */
  draft: Partial<Settings> | null = null;
  /** Counts renders, so a late answer does not replace a view the learner has moved on to. */
  renders = 0;

  connectedCallback() {
    document.addEventListener('nf-studios-changed', () => {
      const known = knownStudios();
      if (!known || !this.dialog.open || this.shown.renders !== this.renders) return;
      if (this.body.querySelector('[aria-busy]') || JSON.stringify(known.studios) === this.shown.studios) return;
      this.renderLaunch(known);
    });
    // A logo that fails to load gives way to the org's initial beneath it.
    this.body.addEventListener(
      'error',
      (e) => {
        if ((e.target as Element).matches('.nf-avatar img')) (e.target as Element).remove();
      },
      true,
    );
    // A new request from the learner, so a reconnect may go through Seqera again.
    document.addEventListener('nf-studios', (e) => {
      this.returned = false;
      this.show((e as CustomEvent<View>).detail);
    });
    // A drag that starts inside (selecting text in a field) and ends on the backdrop is not a click outside.
    let pressedOutside = false;
    this.dialog.addEventListener('pointerdown', (e) => (pressedOutside = e.target === this.dialog));
    this.dialog.addEventListener('click', (e) => {
      if ((e.target === this.dialog && pressedOutside) || (e.target as Element).closest('[data-act="close"]'))
        this.dialog.close();
    });
    // Back from the Seqera round trip that fetched a Platform token: carry on where the learner was.
    const url = new URL(location.href);
    const view = url.searchParams.get('studios') as View | null;
    if (view && ['launch', 'configure', 'advanced', 'signin'].includes(view)) {
      url.searchParams.delete('studios');
      history.replaceState(history.state, '', url);
      this.returned = true;
      this.show(view);
    }
  }

  show(view: View) {
    if (!this.dialog.open) this.dialog.showModal();
    if (view === 'signin') this.signin();
    else if (view === 'advanced') this.advanced();
    else if (view === 'configure') this.configure();
    else this.launch();
  }

  render(title: string, html: string) {
    this.renders++;
    this.body.innerHTML =
      `<header><h2 id="nf-studios-title">${esc(title)}</h2>` +
      `<button type="button" class="nf-studios-x" data-act="close" aria-label="${esc(this.t('close'))}">${icon('x', 18)}</button></header>` +
      html;
  }

  loading(title: string, message: string) {
    this.render(
      title,
      `<p class="nf-studios-loading" role="status"><span class="nf-studios-spin"></span>${esc(message)}</p>`,
    );
  }

  error(message: string) {
    const el = this.body.querySelector('.nf-studios-error');
    const html = `${icon('warn', 16)}<span>${esc(message)}</span>`;
    if (el) el.innerHTML = html;
    else this.body.insertAdjacentHTML('beforeend', `<p class="nf-studios-error" role="alert">${html}</p>`);
  }

  /** Answers to a failed call that send the learner elsewhere. True when handled. */
  handled(e: unknown, view: View): boolean {
    if (!(e instanceof ApiError)) return false;
    if (e.body.reconnect) {
      if (this.returned) this.error(this.t('errReconnect'));
      else this.reconnect(view);
      return true;
    }
    if (e.body.signin) {
      this.signin();
      return true;
    }
    if (e.body.enterprise) {
      this.advanced(this.t('errTokenExpired'));
      return true;
    }
    return false;
  }

  /** The Platform token is missing or expired: get a new one through Seqera, then come back to this view. */
  reconnect(view: View) {
    location.assign(connectHref(view, location.hash));
  }

  signin() {
    const href = connectHref('launch');
    this.render(
      this.t('signinTitle'),
      `<p>${esc(this.t('signinText'))}</p>` +
        `<div class="nf-studios-actions"><a class="nf-btn" href="${esc(href)}">${esc(this.t('signinButton'))}</a>` +
        `<button type="button" class="nf-text-btn nf-studios-end" data-go="advanced">${esc(this.t('enterpriseLink'))}</button></div>`,
    );
    this.bindGo();
  }

  async configure(refresh = false) {
    this.loading(this.t('configureTitle'), this.t('loadingSettings'));
    let data: { mode: Mode; web: string; workspaces: Workspace[]; settings: Settings | null };
    try {
      const quick = await call<{ mode: Mode; web: string; settings: Settings | null; who: string }>('settings');
      let workspaces = refresh ? null : cachedOptions(quick.who);
      if (!workspaces) {
        this.loading(this.t('configureTitle'), this.t('loading'));
        ({ workspaces } = await call<{ workspaces: Workspace[] }>('options'));
        cacheOptions(quick.who, workspaces);
      }
      data = { ...quick, workspaces };
    } catch (e) {
      if (!this.handled(e, 'configure')) this.error(this.t('errGeneric', { error: (e as Error).message }));
      return;
    }
    const settings = data.mode === 'cloud' ? data.settings : enterpriseSettings(data.web);
    // An unsaved choice from this page wins, so closing the dialog by accident loses nothing.
    const pick = this.draft ?? settings;
    const advancedLink = `<p class="nf-studios-foot"><button type="button" class="nf-text-btn" data-refresh>${esc(this.t('refresh'))}</button><button type="button" class="nf-text-btn" data-go="advanced">${esc(this.t(data.mode === 'enterprise' ? 'enterpriseManage' : 'enterpriseLink'))}</button></p>`;
    const bind = () => {
      this.bindGo();
      this.body.querySelector('[data-refresh]')!.addEventListener('click', () => this.configure(true));
    };
    if (!data.workspaces.length) {
      this.render(
        this.t('configureTitle'),
        `<p>${esc(this.t('none'))}</p><p class="nf-studios-help">${esc(this.t('noneHelp'))}</p>` +
          `<div class="nf-studios-actions"><a class="nf-btn" href="${esc(data.web)}" target="_blank" rel="noopener">${esc(this.t('noneLink'))}</a></div>` +
          advancedLink,
      );
      bind();
      return;
    }
    const orgs = [...new Set(data.workspaces.map((w) => w.orgName))];
    const logos = new Map(data.workspaces.map((w) => [w.orgName, w.orgLogo]));
    const field = (name: string, label: string, options = '') =>
      `<div class="nf-studios-field"><span id="nf-studios-${name}-label">${esc(label)}</span>` +
      `<select name="${name}" aria-labelledby="nf-studios-${name}-label">${options}</select></div>`;
    const orgOptions = orgs
      .map((o) => `<option value="${esc(o)}"${o === pick?.orgName ? ' selected' : ''}>${esc(o)}</option>`)
      .join('');
    this.render(
      this.t('configureTitle'),
      `<p>${esc(this.t(data.mode === 'cloud' ? 'configureLede' : 'configureLedeEnterprise'))}</p>` +
        `<form class="nf-studios-form">` +
        field('org', this.t('org'), orgOptions) +
        field('workspace', this.t('workspace')) +
        field('ce', this.t('computeEnv')) +
        `<p class="nf-studios-help nf-studios-ce-help">${esc(this.t('ceSupported'))}</p>` +
        `<div class="nf-studios-no-ce" hidden></div>` +
        `<div class="nf-studios-pair"><div class="nf-studios-field nf-studios-lifespan"></div>` +
        `<div class="nf-studios-field"><span id="nf-studios-private-label">${esc(this.t('private'))}</span>` +
        `<span class="nf-studios-toggle"><span aria-hidden="true" data-private="">${esc(this.t('shared'))}</span>` +
        `<input type="checkbox" role="switch" name="private" class="nf-studios-switch" aria-labelledby="nf-studios-private-label"${pick?.isPrivate === false ? '' : ' checked'}>` +
        `<span aria-hidden="true" data-private="1">${esc(this.t('private'))}</span></span>` +
        `<p class="nf-studios-help">${esc(this.t('privateHelp'))}</p></div></div>` +
        `<div class="nf-studios-actions"><button type="submit" class="nf-btn">${esc(this.t(this.next === 'launch' ? 'saveContinue' : 'save'))}</button></div>` +
        `</form>` +
        advancedLink,
    );
    bind();
    const form = this.body.querySelector('form')!;
    const orgSelect = form.elements.namedItem('org') as HTMLSelectElement;
    const wsSelect = form.elements.namedItem('workspace') as HTMLSelectElement;
    const ceSelect = form.elements.namedItem('ce') as HTMLSelectElement;
    const submit = form.querySelector<HTMLButtonElement>('button[type="submit"]')!;
    const pair = form.querySelector<HTMLElement>('.nf-studios-pair')!;
    const lifespan = form.querySelector<HTMLElement>('.nf-studios-lifespan')!;
    const noCe = form.querySelector<HTMLElement>('.nf-studios-no-ce')!;
    const privacy = form.elements.namedItem('private') as HTMLInputElement;
    for (const side of form.querySelectorAll<HTMLElement>('[data-private]')) {
      side.addEventListener('click', () => privacy.checked !== !!side.dataset.private && privacy.click());
    }
    const current = () => data.workspaces.find((w) => String(w.workspaceId) === wsSelect.value)!;
    picker(orgSelect, (org) => avatar(org, logos.get(org)));
    picker(wsSelect);
    const ceFor = (id: string) => current().computeEnvs.find((ce) => ce.id === id);
    picker(
      ceSelect,
      (id) => CE_ICONS[ceFor(id)?.platform ?? ''] ?? '',
      (id) => (ceFor(id)?.primary ? `<span class="nf-studios-pill is-tag">${esc(this.t('primary'))}</span>` : ''),
    );
    const fill = () => {
      const w = current();
      const none = !w.computeEnvs.length;
      ceSelect.disabled = submit.disabled = none;
      const preferred =
        w.computeEnvs.find((ce) => ce.id === pick?.computeEnvId) ?? w.computeEnvs.find((ce) => ce.primary);
      ceSelect.innerHTML = none
        ? `<option>${esc(this.t('noCe'))}</option>`
        : w.computeEnvs
            .map((ce) => `<option value="${esc(ce.id)}"${ce === preferred ? ' selected' : ''}>${esc(ce.name)}</option>`)
            .join('');
      const envsPage = `${data.web}/orgs/${encodeURIComponent(w.orgName)}/workspaces/${encodeURIComponent(w.workspaceName)}/compute-envs`;
      noCe.hidden = !none;
      noCe.innerHTML = none
        ? `<div class="nf-studios-warn">${icon('warn', 16)}<div><p><strong>${esc(this.t('noCe'))}</strong></p><p>${esc(this.t('noCeHelp'))}</p><p><a href="${esc(envsPage)}" target="_blank" rel="noopener">${esc(this.t('noCeLink'))}</a></p></div></div>`
        : '';
      pair.style.display = none ? 'none' : '';
      lifespan.innerHTML =
        w.lifespanHours === 0
          ? `<label>${esc(this.t('lifespan'))}<input type="number" name="lifespan" min="1" max="168" step="1" value="${pick?.workspaceId === w.workspaceId ? (pick.lifespanHours ?? '') : 8}"></label><p class="nf-studios-help">${esc(this.t('lifespanChoose'))}</p>`
          : `<span>${esc(this.t('lifespan'))}</span><p class="nf-studios-help">${esc(
              w.lifespanHours ? this.t('lifespanFixed', { h: w.lifespanHours }) : this.t('lifespanDefault'),
            )}</p>`;
    };
    const fillWorkspaces = () => {
      wsSelect.innerHTML = data.workspaces
        .filter((w) => w.orgName === orgSelect.value)
        .map(
          (w) =>
            `<option value="${esc(String(w.workspaceId))}"${w.workspaceId === pick?.workspaceId ? ' selected' : ''}>${esc(w.workspaceName)}</option>`,
        )
        .join('');
      fill();
    };
    const chosen = (): Settings | null => {
      const w = current();
      const ce = w.computeEnvs.find((c) => c.id === ceSelect.value);
      if (!ce) return null;
      const hours = (form.elements.namedItem('lifespan') as HTMLInputElement | null)?.valueAsNumber;
      return {
        orgName: w.orgName,
        workspaceId: w.workspaceId,
        workspaceName: w.workspaceName,
        computeEnvId: ce.id,
        computeEnvName: ce.name,
        computeEnvPlatform: ce.platform,
        ...(w.orgLogo && { orgLogo: w.orgLogo }),
        ...(hours && hours > 0 && { lifespanHours: Math.round(hours) }),
        ...(!privacy.checked && { isPrivate: false as const }),
      };
    };
    orgSelect.addEventListener('change', fillWorkspaces);
    wsSelect.addEventListener('change', fill);
    form.addEventListener('change', () => {
      const w = current();
      this.draft = chosen() ?? { orgName: w.orgName, workspaceId: w.workspaceId };
    });
    fillWorkspaces();
    form.addEventListener('submit', async (e) => {
      e.preventDefault();
      const picked = chosen();
      if (!picked) return;
      submit.disabled = true;
      try {
        if (data.mode === 'cloud') await call('settings', { method: 'PUT', body: picked });
        else localStorage.setItem(ENTERPRISE_KEY, JSON.stringify({ web: data.web, settings: picked }));
      } catch (err) {
        submit.disabled = false;
        if (!this.handled(err, 'configure')) this.error(this.t('errGeneric', { error: (err as Error).message }));
        return;
      }
      this.draft = null;
      const next = this.next;
      this.next = null;
      if (next === 'launch') this.launch();
      else this.dialog.close();
    });
  }

  async launch() {
    const cached = knownStudios();
    if (cached) this.renderLaunch(cached);
    else this.loading(this.t('launchTitle'), this.t('loadingStudios'));
    const shown = this.renders;
    let fresh: Launch | null;
    try {
      fresh = await fetchLaunch();
    } catch (e) {
      if (!this.handled(e, 'launch')) this.error(this.t('errGeneric', { error: (e as Error).message }));
      return;
    }
    // The learner moved on (another view, or a Studio launching) while this loaded.
    if (!this.dialog.open || this.renders !== shown || this.body.querySelector('[aria-busy]')) return;
    if (!fresh) {
      this.next = 'launch';
      return this.configure();
    }
    this.renderLaunch(fresh);
  }

  /** The Studio list on screen, so a background refresh redraws only when it changed. */
  shown = { renders: -1, studios: '' };

  renderLaunch({ who, settings, studios }: Launch) {
    const rows = studios
      .map(
        (s) =>
          `<li class="nf-studios-row"><span class="nf-studios-name">${esc(s.name)}` +
          `<span class="nf-studios-meta">${pill(s.status, statusLabel(this.t, s.status))}` +
          `${esc(this.t('version', { tag: s.tag }))}${s.tag !== TAG ? ` <span class="nf-studios-other">(${esc(this.t('otherVersion'))})</span>` : ''}</span></span>` +
          `<span class="nf-studios-row-actions">` +
          // Platform deletes only Studios that are not running.
          (DELETABLE.includes(s.status)
            ? `<button type="button" class="nf-studios-icon is-danger" data-delete="${esc(s.sessionId)}" data-name="${esc(s.name)}" aria-label="${esc(this.t('delete', { name: s.name }))}" data-tip="${esc(this.t('deleteTip'))}">${icon('trash', 16)}</button>`
            : STOPPABLE.includes(s.status)
              ? `<button type="button" class="nf-btn-2" data-stop="${esc(s.sessionId)}" aria-label="${esc(this.t('stop', { name: s.name }))}">${esc(this.t('stopButton'))}</button>`
              : '') +
          (STARTABLE.includes(s.status)
            ? `<button type="button" class="nf-btn-2" data-session="${esc(s.sessionId)}">${icon('play', 14)}${esc(this.t('start'))}</button>`
            : s.status === 'stopping'
              ? ''
              : `<button type="button" class="nf-btn" data-session="${esc(s.sessionId)}">${icon('popout', 14)}${esc(this.t('open'))}</button>`) +
          `</span></li>`,
      )
      .join('');
    this.render(
      this.t('launchTitle'),
      `<div class="nf-studios-where"><span class="nf-studios-place">${avatar(settings.orgName, settings.orgLogo)}${esc(settings.orgName)} / ${esc(settings.workspaceName)}</span>` +
        `<button type="button" class="nf-text-btn" data-go="configure" data-then="launch">${esc(this.t('change'))}</button></div>` +
        (rows ? `<h3>${esc(this.t('existing'))}</h3><ul class="nf-studios-list">${rows}</ul>` : '') +
        `<div class="nf-studios-actions"><button type="button" class="nf-btn" data-new>${icon('plus', 16)}${esc(this.t('newStudio'))}</button>` +
        `<button type="button" class="nf-studios-place nf-studios-ce" data-go="configure" data-then="launch" title="${esc(this.t('computeEnv'))}">${CE_ICONS[settings.computeEnvPlatform ?? ''] ?? ''}${esc(settings.computeEnvName ?? settings.computeEnvId)}</button></div>` +
        (rows ? '' : `<p class="nf-studios-help">${esc(this.t('launchHelp'))}</p>`),
    );
    this.shown = { renders: this.renders, studios: JSON.stringify(studios) };
    this.bindGo();
    const go = (body: Record<string, unknown>, button: HTMLButtonElement) => this.open(settings, body, button);
    this.body.querySelector<HTMLButtonElement>('[data-new]')!.addEventListener('click', (e) =>
      go(
        {
          computeEnvId: settings.computeEnvId,
          tag: TAG,
          ...(settings.lifespanHours && { lifespanHours: settings.lifespanHours }),
          isPrivate: settings.isPrivate,
        },
        e.currentTarget as HTMLButtonElement,
      ),
    );
    for (const b of this.body.querySelectorAll<HTMLButtonElement>('[data-session]')) {
      b.addEventListener('click', () => go({ sessionId: b.dataset.session }, b));
    }
    for (const b of this.body.querySelectorAll<HTMLButtonElement>('[data-stop], [data-delete]')) {
      const stop = b.dataset.stop !== undefined;
      const sessionId = b.dataset.stop ?? b.dataset.delete;
      b.addEventListener('click', async () => {
        if (!stop && !confirm(this.t('deleteConfirm', { name: b.dataset.name! }))) return;
        b.setAttribute('aria-busy', 'true');
        b.disabled = true;
        try {
          await call(stop ? 'stop' : 'delete', {
            method: 'POST',
            body: { workspaceId: settings.workspaceId, sessionId },
          });
          const after = stop
            ? studios.map((st) => (st.sessionId === sessionId ? { ...st, status: 'stopping' } : st))
            : studios.filter((st) => st.sessionId !== sessionId);
          saveLaunch({ who, settings, studios: after });
          this.launch();
        } catch (e) {
          b.removeAttribute('aria-busy');
          b.disabled = false;
          const key = stop ? 'errStop' : 'errDelete';
          if (!this.handled(e, 'launch')) this.error(this.t(key, { error: (e as Error).message }));
        }
      });
    }
  }

  async open(settings: Settings, body: Record<string, unknown>, button: HTMLButtonElement) {
    const buttons = [...this.body.querySelectorAll<HTMLButtonElement>('button')];
    for (const b of buttons) b.disabled = true;
    try {
      const url = await launchInTab(button, this.t('launching'), body, settings);
      if (!url) {
        this.dialog.close();
        return;
      }
      this.render(
        this.t('launchTitle'),
        `<p>${esc(this.t('ready'))}</p><div class="nf-studios-actions"><a class="nf-btn" href="${esc(url)}" target="_blank" rel="noopener" data-ready>${icon('popout', 16)}${esc(this.t('openStudio'))}</a></div>`,
      );
      this.body.querySelector('[data-ready]')!.addEventListener('click', () => this.dialog.close());
    } catch (e) {
      for (const b of buttons) b.disabled = false;
      if (!this.handled(e, 'launch')) this.error(this.t('errLaunch', { error: (e as Error).message }));
    }
  }

  advanced(message?: string) {
    const on = enterpriseOn();
    this.render(
      this.t('enterpriseTitle'),
      `<p>${esc(this.t('enterpriseLede'))}</p>` +
        `<div class="nf-studios-warn">${icon('warn', 16)}<div><p>${esc(this.t('enterpriseReach'))}</p><p>${esc(this.t('enterpriseToken'))}</p></div></div>` +
        `<form class="nf-studios-form">` +
        `<label>${esc(this.t('apiUrl'))}<input type="url" name="api" required placeholder="https://seqera.example.com/api" autocomplete="url"></label>` +
        `<label>${esc(this.t('webUrl'))}<input type="url" name="web" placeholder="https://seqera.example.com"><span class="nf-studios-help">${esc(this.t('webUrlHelp'))}</span></label>` +
        `<label>${esc(this.t('token'))}<input type="password" name="token" required autocomplete="off" spellcheck="false"></label>` +
        `<div class="nf-studios-actions"><button type="submit" class="nf-btn">${esc(this.t('connect'))}</button>` +
        (on ? `<button type="button" class="nf-btn-2" data-disconnect>${esc(this.t('disconnect'))}</button>` : '') +
        `</div></form>` +
        (on ? `<p class="nf-studios-help">${esc(this.t('enterpriseOn'))}</p>` : ''),
    );
    if (message) this.error(message);
    const form = this.body.querySelector('form')!;
    form.addEventListener('submit', async (e) => {
      e.preventDefault();
      const field = (name: string) => (form.elements.namedItem(name) as HTMLInputElement).value.trim();
      const button = form.querySelector<HTMLButtonElement>('button[type="submit"]')!;
      button.disabled = true;
      try {
        await call('enterprise', {
          method: 'POST',
          body: { api: field('api'), web: field('web'), token: field('token') },
        });
      } catch (err) {
        button.disabled = false;
        const code = err instanceof ApiError ? (err.body.error ?? '') : '';
        const key = ({ url: 'errUrl', token: 'errToken', unreachable: 'errUnreachable' } as Record<string, string>)[
          code
        ];
        this.error(key ? this.t(key) : this.t('errGeneric', { error: (err as Error).message }));
        return;
      }
      this.next = 'launch';
      this.configure();
    });
    this.body.querySelector('[data-disconnect]')?.addEventListener('click', async () => {
      await call('enterprise', { method: 'DELETE' }).catch(() => {});
      localStorage.removeItem(ENTERPRISE_KEY);
      forgetStudios();
      this.dialog.close();
    });
  }

  bindGo() {
    for (const b of this.body.querySelectorAll<HTMLElement>('[data-go]')) {
      b.addEventListener('click', () => {
        this.next = (b.dataset.then as View | undefined) ?? null;
        this.show(b.dataset.go as View);
      });
    }
  }
}

if (loginEnabled) customElements.define('nf-studios', StudiosDialog);
