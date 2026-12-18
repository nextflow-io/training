// Launching a training Studio on Seqera Platform. Pages only call these routes, never Platform: released
// versions of the site are frozen, and this Worker is not, so changes to Platform's API are handled here.
// Platform tokens live only in encrypted HttpOnly cookies, never in D1 or logs.
import { EncryptJWT, jwtDecrypt } from 'jose';
import { runName } from './names';
import {
  type ApiEnv,
  type User,
  cookie,
  json,
  noContent,
  readCookie,
  redirect,
  returnPath,
  session,
  text,
} from './api';

export interface StudiosEnv {
  /** Encrypts the Platform token cookies. Separate from AUTH_SECRET, so a leak of one is not a leak of both. */
  PLATFORM_KEY?: string;
  PLATFORM_API?: string;
  PLATFORM_URL?: string;
}

/** How to reach a Platform install as the learner. */
type Conn = { api: string; web: string; token: string };
type Sealed = { token: string; account?: string; api?: string; web?: string; userName?: string };

export const CLOUD_COOKIE = 'nf_platform';
const ENTERPRISE_COOKIE = 'nf_platform_ent';
/** Readable by pages, holds no secret: tells them advanced mode is on. */
const ENTERPRISE_MARKER = 'nf_studios_ent';
export const STUDIOS_PATH = '/api/studios';
const ENTERPRISE_AGE = 60 * 60 * 24 * 30;

// Studios run on these. AWS Batch can too, but Docker-in-Docker fails there until seqeralabs/connect#940.
const PLATFORMS = ['aws-cloud', 'google-cloud', 'azure-cloud', 'seqeracompute-platform'];
const ROLES = ['owner', 'admin', 'maintain'];
const IMAGE = 'ghcr.io/nextflow-io/training-studios';
// CPU and memory only apply on Seqera Compute (and AWS Batch); other platforms use their own defaults.
const CONFIGURATION = { cpu: 4, memory: 16384, gpu: 0 };
const NAME = /^[\w.-]{1,100}$/;

class PlatformError extends Error {
  constructor(
    readonly status: number,
    message: string,
  ) {
    super(message);
  }
}

export async function studios(request: Request, env: ApiEnv & StudiosEnv): Promise<Response> {
  const url = new URL(request.url);
  const route = `${request.method} ${url.pathname.replace(/\/$/, '')}`;
  if (!env.AUTH_SECRET || !env.PLATFORM_KEY) return text('Studios are not configured', 503);
  if (request.method !== 'GET' && request.headers.get('Origin') !== url.origin) return text('Forbidden', 403);

  if (route === 'GET /api/studios/connect') {
    const back = returnPath(url.searchParams.get('return'));
    return redirect(`/api/auth/login/?${new URLSearchParams({ studios: '1', return: back })}`);
  }
  if (route === 'POST /api/studios/enterprise') return enterprise(request, env, url);
  if (route === 'DELETE /api/studios/enterprise') {
    const res = noContent();
    clearEnterprise(res, url);
    return res;
  }

  const user = await session(request, new TextEncoder().encode(env.AUTH_SECRET));
  const found = await connection(request, env, user);
  if (found instanceof Response) {
    if (readCookie(request, ENTERPRISE_MARKER) && !readCookie(request, ENTERPRISE_COOKIE)) clearEnterprise(found, url);
    return found;
  }
  const { conn, mode, who } = found;
  // Enterprise settings stay in the browser: there may be no training account to keep them with.
  const saved = async () => {
    if (mode !== 'cloud') return null;
    const row = await env.DB.prepare('SELECT settings FROM studio_settings WHERE account_id = ?1')
      .bind(user!.sub)
      .first<string>('settings');
    return row ? (JSON.parse(row) as Settings) : null;
  };
  try {
    switch (route) {
      case 'GET /api/studios/options':
        return json({ workspaces: await options(conn) });
      case 'GET /api/studios/settings':
        return json({ mode, web: conn.web, settings: await saved(), who });
      case 'PUT /api/studios/settings': {
        if (mode !== 'cloud') return text('Not Found', 404);
        const settings = parseSettings(await body(request));
        if (!settings) return text('Bad settings', 400);
        await env.DB.prepare(
          'INSERT INTO studio_settings (account_id, settings, updated_at) VALUES (?1, ?2, ?3) ' +
            'ON CONFLICT (account_id) DO UPDATE SET settings = excluded.settings, updated_at = excluded.updated_at',
        )
          .bind(user!.sub, JSON.stringify(settings), new Date().toISOString())
          .run();
        return noContent();
      }
      case 'GET /api/studios/list': {
        const workspaceId = id(url.searchParams.get('workspaceId'));
        if (!workspaceId) return text('Bad workspace', 400);
        return json({ studios: await list(conn, workspaceId) });
      }
      case 'POST /api/studios/launch':
        return await launch(conn, await body(request));
      case 'GET /api/studios/avatar':
        return await avatar(conn, url.searchParams.get('id'));
      case 'POST /api/studios/delete':
        return await act(conn, await body(request), 'delete');
      case 'POST /api/studios/stop':
        return await act(conn, await body(request), 'stop');
    }
  } catch (e) {
    if (!(e instanceof PlatformError)) throw e;
    if (e.status === 401) {
      if (mode === 'enterprise') return json({ enterprise: 'invalid' }, 401);
      const res = json({ reconnect: true }, 401);
      clearCloud(res, url);
      return res;
    }
    return json({ error: e.message }, e.status === 403 ? 403 : 502);
  }
  return text('Not Found', 404);
}

/** The enterprise connection if set up in this browser (it wins), else the Cloud one for a Seqera session. */
async function connection(
  request: Request,
  env: ApiEnv & StudiosEnv,
  user: User | null,
): Promise<{ conn: Conn; mode: 'cloud' | 'enterprise'; who: string } | Response> {
  const ent = await unseal(env, readCookie(request, ENTERPRISE_COOKIE));
  if (ent?.api && ent.web) {
    const conn = { api: ent.api, web: ent.web, token: ent.token };
    return { conn, mode: 'enterprise', who: `enterprise:${ent.web}:${ent.userName ?? ''}` };
  }
  if (user?.via !== 'seqera') return json({ signin: true }, 401);
  const cloud = await unseal(env, readCookie(request, CLOUD_COOKIE));
  // Bound to the account, so a token left behind by someone else on a shared browser is not used.
  if (!cloud || cloud.account !== user.sub) return json({ reconnect: true }, 401);
  return { conn: { ...cloudUrls(env), token: cloud.token }, mode: 'cloud', who: `cloud:${user.sub}` };
}

function cloudUrls(env: StudiosEnv) {
  return { api: env.PLATFORM_API ?? 'https://api.cloud.seqera.io', web: env.PLATFORM_URL ?? 'https://cloud.seqera.io' };
}

async function enterprise(request: Request, env: ApiEnv & StudiosEnv, url: URL): Promise<Response> {
  const b = await body(request);
  const urls = enterpriseUrls(String(b.api ?? ''), b.web ? String(b.web) : undefined);
  if (!urls) return json({ error: 'url' }, 400);
  const token = String(b.token ?? '').trim();
  if (!token) return json({ error: 'token' }, 400);
  let info: UserInfo;
  try {
    info = await platform<UserInfo>({ ...urls, token }, '/user-info');
  } catch (e) {
    return json({ error: e instanceof PlatformError ? 'token' : 'unreachable' }, 400);
  }
  const res = json({ web: urls.web, userName: info.user.userName });
  const sealed = await sealPlatform(env, { token, ...urls, userName: info.user.userName }, ENTERPRISE_AGE);
  res.headers.append(
    'Set-Cookie',
    cookie(url, ENTERPRISE_COOKIE, sealed, ENTERPRISE_AGE, STUDIOS_PATH, true, 'Strict'),
  );
  res.headers.append('Set-Cookie', cookie(url, ENTERPRISE_MARKER, '1', ENTERPRISE_AGE, '/', false, 'Strict'));
  return res;
}

function clearEnterprise(res: Response, url: URL) {
  res.headers.append('Set-Cookie', cookie(url, ENTERPRISE_COOKIE, '', 0, STUDIOS_PATH, true, 'Strict'));
  res.headers.append('Set-Cookie', cookie(url, ENTERPRISE_MARKER, '', 0, '/', false, 'Strict'));
}

function clearCloud(res: Response, url: URL) {
  res.headers.append('Set-Cookie', cookie(url, CLOUD_COOKIE, '', 0, STUDIOS_PATH, true, 'Strict'));
}

/** Drops both Platform connections, Cloud and enterprise. */
export function clearStudios(res: Response, url: URL) {
  clearCloud(res, url);
  clearEnterprise(res, url);
}

/** The request's JSON body when it is an object, else an empty one. */
async function body(request: Request): Promise<Record<string, unknown>> {
  const raw: unknown = await request.json().catch(() => null);
  return raw && typeof raw === 'object' && !Array.isArray(raw) ? (raw as Record<string, unknown>) : {};
}

/**
 * The API and web URLs of an enterprise install, or null for one the Worker should not call: https only,
 * a public-looking host name (no IP literals, localhost, .local or single-label names), no credentials.
 */
export function enterpriseUrls(api: string, web?: string): { api: string; web: string } | null {
  const parse = (value: string) => {
    try {
      const u = new URL(value.trim());
      const host = u.hostname;
      const ok =
        u.protocol === 'https:' &&
        !u.username &&
        !u.password &&
        host.includes('.') &&
        !host.startsWith('[') &&
        !/^[\d.]+$/.test(host) &&
        !/(^|\.)localhost$|\.local$/.test(host);
      return ok ? `${u.origin}${u.pathname.replace(/\/+$/, '')}` : null;
    } catch {
      return null;
    }
  };
  const a = parse(api);
  if (!a) return null;
  if (web?.trim()) {
    const w = parse(web);
    return w ? { api: a, web: w } : null;
  }
  const u = new URL(a);
  const derived =
    u.hostname.startsWith('api.') && u.pathname === '/' ? `https://${u.host.slice(4)}` : a.replace(/\/api$/, '');
  return { api: a, web: derived.replace(/\/+$/, '') };
}

async function platformKey(env: StudiosEnv) {
  return new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(env.PLATFORM_KEY!)));
}

/** Encrypted (not just signed): the token inside must not be readable from the cookie. */
export async function sealPlatform(env: StudiosEnv, payload: Sealed, maxAge: number): Promise<string> {
  return new EncryptJWT({ ...payload })
    .setProtectedHeader({ alg: 'dir', enc: 'A256GCM' })
    .setIssuedAt()
    .setExpirationTime(Math.floor(Date.now() / 1000) + maxAge)
    .encrypt(await platformKey(env));
}

async function unseal(env: StudiosEnv, value: string | undefined): Promise<Sealed | null> {
  if (!value) return null;
  try {
    const { payload } = await jwtDecrypt(value, await platformKey(env));
    return typeof payload.token === 'string' ? (payload as unknown as Sealed) : null;
  } catch {
    return null;
  }
}

async function platform<T>(
  conn: Conn,
  path: string,
  init: { method?: string; body?: unknown } = {},
  attempt = 0,
): Promise<T> {
  const res = await fetch(`${conn.api}${path}`, {
    method: init.method ?? 'GET',
    headers: {
      Authorization: `Bearer ${conn.token}`,
      Accept: 'application/json',
      ...(init.body !== undefined && { 'Content-Type': 'application/json' }),
    },
    body: init.body === undefined ? undefined : JSON.stringify(init.body),
    // A redirect could carry the token to a host enterpriseUrls() never checked. Workers have no 'error' mode.
    redirect: 'manual',
  });
  // Platform limits the request rate per user, and a learner in many workspaces makes many requests at once.
  if (res.status === 429 && attempt < 3) {
    await new Promise((resolve) => setTimeout(resolve, 300 * 2 ** attempt));
    return platform(conn, path, init, attempt + 1);
  }
  if (res.status >= 300 && res.status < 400) throw new PlatformError(502, 'Seqera Platform answered with a redirect');
  if (!res.ok) {
    const message = await res
      .json()
      .then((b) => (b as { message?: string }).message)
      .catch(() => undefined);
    throw new PlatformError(res.status, message || `Seqera Platform answered ${res.status}`);
  }
  const body = await res.text();
  return (body ? JSON.parse(body) : undefined) as T;
}

type UserInfo = { user: { id: number; userName: string } };
type OrgWorkspace = {
  orgId: number;
  orgName: string;
  workspaceId: number | null;
  workspaceName: string | null;
  workspaceFullName: string | null;
  orgLogoUrl?: string | null;
  roles?: string[];
};
type ComputeEnv = { id: string; name: string; platform: string; status?: string; primary?: boolean | null };

/** Workspaces where the learner can create and start a Studio, each with the compute environments that can run one (maybe none). */
async function options(conn: Conn) {
  const { user } = await platform<UserInfo>(conn, '/user-info');
  const { orgsAndWorkspaces } = await platform<{ orgsAndWorkspaces: OrgWorkspace[] }>(
    conn,
    `/user/${user.id}/workspaces`,
  );
  const logos = new Map(
    orgsAndWorkspaces.flatMap((w) => {
      const logo = w.orgLogoUrl?.match(/\/avatars\/(\w+)$/)?.[1];
      return logo ? [[w.orgId, logo] as const] : [];
    }),
  );
  const usable = orgsAndWorkspaces.filter((w) => w.workspaceId && w.roles?.some((r) => ROLES.includes(r)));
  return mapLimit(usable, 6, async (w) => {
    const envs = await platform<{ computeEnvs: ComputeEnv[] }>(
      conn,
      `/compute-envs?workspaceId=${w.workspaceId}&status=AVAILABLE`,
    ).catch(unlessRefused({ computeEnvs: [] as ComputeEnv[] }));
    const computeEnvs = envs.computeEnvs
      .filter((e) => PLATFORMS.includes(e.platform))
      .map(({ id, name, platform, primary }) => ({ id, name, platform, ...(primary && { primary: true }) }));
    // 0 lets the learner choose; null means the workspace's own default applies (unreadable settings).
    const lifespanHours = !computeEnvs.length
      ? null
      : await platform<{ lifespanHours?: number | null }>(
          conn,
          `/orgs/${w.orgId}/workspaces/${w.workspaceId}/settings/studios`,
        )
          .then((s) => s.lifespanHours ?? null)
          .catch(unlessRefused(null));
    const { orgName, workspaceId, workspaceName } = w;
    return { orgName, workspaceId, workspaceName, orgLogo: logos.get(w.orgId) ?? null, lifespanHours, computeEnvs };
  });
}

/** A fallback for one workspace's failed call; a refused token still fails the whole request. */
const unlessRefused =
  <T>(fallback: T) =>
  (e: unknown): T => {
    if (e instanceof PlatformError && e.status === 401) throw e;
    return fallback;
  };

/** `Promise.all(items.map(fn))` with at most `limit` running at once. */
async function mapLimit<T, R>(items: T[], limit: number, fn: (item: T) => Promise<R>): Promise<R[]> {
  const out: R[] = new Array(items.length);
  let next = 0;
  const worker = async () => {
    while (next < items.length) {
      const i = next++;
      out[i] = await fn(items[i]);
    }
  };
  await Promise.all(Array.from({ length: Math.min(limit, items.length) }, worker));
  return out;
}

type Settings = {
  orgName: string;
  workspaceId: number;
  workspaceName: string;
  computeEnvId: string;
  /** For display only. */
  computeEnvName?: string;
  computeEnvPlatform?: string;
  orgLogo?: string;
  lifespanHours?: number;
  /** Stored only when the learner turned it off: Studios are private by default. */
  isPrivate?: false;
};

function parseSettings(s: Record<string, unknown>): Settings | null {
  const workspaceId = id(s.workspaceId);
  const lifespan = lifespanHours(s.lifespanHours);
  if (!workspaceId || lifespan === false) return null;
  if (![s.orgName, s.workspaceName, s.computeEnvId].every((v) => typeof v === 'string' && NAME.test(v))) return null;
  return {
    orgName: s.orgName as string,
    workspaceId,
    workspaceName: s.workspaceName as string,
    computeEnvId: s.computeEnvId as string,
    ...(typeof s.computeEnvName === 'string' && { computeEnvName: s.computeEnvName.slice(0, 200) }),
    ...(typeof s.computeEnvPlatform === 'string' &&
      PLATFORMS.includes(s.computeEnvPlatform) && { computeEnvPlatform: s.computeEnvPlatform }),
    ...(typeof s.orgLogo === 'string' && /^\w+$/.test(s.orgLogo) && { orgLogo: s.orgLogo }),
    ...(lifespan !== undefined && { lifespanHours: lifespan }),
    ...(s.isPrivate === false && { isPrivate: false as const }),
  };
}

/** A positive integer ID, from a number or a string of digits. */
function id(value: unknown): number | null {
  const n = typeof value === 'number' ? value : typeof value === 'string' && /^\d+$/.test(value) ? Number(value) : NaN;
  return Number.isSafeInteger(n) && n > 0 ? n : null;
}

/** `undefined` when not given, `false` when invalid. */
function lifespanHours(value: unknown): number | undefined | false {
  if (value === undefined || value === null) return undefined;
  return typeof value === 'number' && Number.isInteger(value) && value > 0 && value <= 24 * 365 ? value : false;
}

type Studio = {
  sessionId: string;
  name: string;
  template?: { repository?: string };
  statusInfo?: { status?: string };
  lastStarted?: string | null;
  user?: { userName?: string };
};

const isOwnTraining = (s: Studio, userName: string) =>
  !!s.template?.repository?.startsWith(`${IMAGE}:`) && s.user?.userName === userName;

/** The learner's own training Studios in a workspace, running ones first, then the most recently started. */
async function list(conn: Conn, workspaceId: number) {
  const { user } = await platform<UserInfo>(conn, '/user-info');
  const search = encodeURIComponent(`userName:${user.userName} training-studios`);
  const { studios } = await platform<{ studios: Studio[] }>(
    conn,
    `/studios?workspaceId=${workspaceId}&search=${search}&max=50`,
  );
  // The userName: keyword matches substrings, so `ann` also finds `joann`'s Studios.
  return studios
    .filter((s) => isOwnTraining(s, user.userName))
    .map((s) => ({
      sessionId: s.sessionId,
      name: s.name,
      status: s.statusInfo?.status ?? 'unknown',
      tag: s.template!.repository!.slice(IMAGE.length + 1),
      lastStarted: s.lastStarted ?? null,
    }))
    .sort(
      (a, b) =>
        Number(b.status === 'running') - Number(a.status === 'running') ||
        (b.lastStarted ?? '').localeCompare(a.lastStarted ?? ''),
    );
}

const STARTABLE = ['stopped', 'errored'];

async function launch(conn: Conn, b: Record<string, unknown>): Promise<Response> {
  const workspaceId = id(b.workspaceId);
  const names = [b.orgName, b.workspaceName];
  if (!workspaceId || !names.every((v) => typeof v === 'string' && NAME.test(v))) return text('Bad workspace', 400);
  const open = (sessionId: string) =>
    json({ url: `${conn.web}/orgs/${b.orgName}/workspaces/${b.workspaceName}/studios/${sessionId}/connect` });

  if (b.sessionId !== undefined) {
    if (typeof b.sessionId !== 'string' || !/^\w+$/.test(b.sessionId)) return text('Bad Studio', 400);
    const [{ user }, studio] = await Promise.all([
      platform<UserInfo>(conn, '/user-info'),
      platform<Studio>(conn, `/studios/${b.sessionId}?workspaceId=${workspaceId}`),
    ]);
    if (!isOwnTraining(studio, user.userName)) return text('Not Found', 404);
    if (STARTABLE.includes(studio.statusInfo?.status ?? '')) {
      await platform(conn, `/studios/${b.sessionId}/start?workspaceId=${workspaceId}`, { method: 'PUT' });
    }
    return open(b.sessionId);
  }

  const lifespan = lifespanHours(b.lifespanHours);
  if (typeof b.computeEnvId !== 'string' || !NAME.test(b.computeEnvId) || lifespan === false) {
    return text('Bad compute environment or lifespan', 400);
  }
  const tag = typeof b.tag === 'string' && /^\d+(\.\d+)*$/.test(b.tag) ? b.tag : 'latest';
  const create = () =>
    platform<{ studio: { sessionId: string } }>(conn, `/studios?workspaceId=${workspaceId}`, {
      method: 'POST',
      body: {
        name: `nextflow-training-${runName()}`,
        computeEnvId: b.computeEnvId,
        dataStudioToolUrl: `${IMAGE}:${tag}`,
        configuration: { ...CONFIGURATION, ...(lifespan && { lifespanHours: lifespan }) },
        isPrivate: b.isPrivate !== false,
      },
    });
  let created;
  try {
    created = await create();
  } catch (e) {
    // Names are unique per workspace: a clash with another learner's Studio gets one more try.
    if (!(e instanceof PlatformError && e.status === 409)) throw e;
    created = await create();
  }
  return open(created.studio.sessionId);
}

const AVATAR_TYPES = ['image/png', 'image/jpeg', 'image/gif', 'image/webp'];

/** An organization logo: Platform serves them only with a token. Never SVG, which could run script on this origin. */
async function avatar(conn: Conn, avatarId: string | null): Promise<Response> {
  if (!avatarId || !/^\w+$/.test(avatarId)) return text('Bad avatar', 400);
  const res = await fetch(`${conn.api}/avatars/${avatarId}`, {
    headers: { Authorization: `Bearer ${conn.token}` },
    redirect: 'manual',
  });
  const type = res.headers.get('Content-Type')?.split(';')[0].trim() ?? '';
  if (!res.ok || !AVATAR_TYPES.includes(type)) return text('Not Found', 404);
  return new Response(res.body, {
    headers: {
      'Content-Type': type,
      'Content-Security-Policy': "default-src 'none'",
      'X-Content-Type-Options': 'nosniff',
      'Cache-Control': 'private, max-age=86400',
    },
  });
}

/** Only the learner's own training Studios: a workspace admin's token could delete anyone's. */
async function act(conn: Conn, b: Record<string, unknown>, action: 'delete' | 'stop'): Promise<Response> {
  const workspaceId = id(b.workspaceId);
  if (!workspaceId || typeof b.sessionId !== 'string' || !/^\w+$/.test(b.sessionId)) return text('Bad Studio', 400);
  const [{ user }, studio] = await Promise.all([
    platform<UserInfo>(conn, '/user-info'),
    platform<Studio>(conn, `/studios/${b.sessionId}?workspaceId=${workspaceId}`),
  ]);
  if (!isOwnTraining(studio, user.userName)) return text('Not Found', 404);
  if (action === 'delete') {
    await platform(conn, `/studios/${b.sessionId}?workspaceId=${workspaceId}`, { method: 'DELETE' });
  } else await platform(conn, `/studios/${b.sessionId}/stop?workspaceId=${workspaceId}`, { method: 'PUT' });
  return noContent();
}
