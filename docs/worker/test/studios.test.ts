import { SignJWT } from 'jose';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import worker, { type Env } from '../src/index';
import { enterpriseUrls, sealPlatform } from '../src/studios';
import { testD1 } from './d1';

const API = 'https://api.platform.test';
const WEB = 'https://platform.test';
const ORIGIN = 'https://training.nextflow.io';
const prod = {
  BUCKET: {},
  DB: null,
  OIDC_ISSUER: 'https://login.example.com/',
  OIDC_CLIENT_ID: 'client',
  OIDC_CLIENT_SECRET: 'shh',
  AUTH_SECRET: 'x'.repeat(32),
  PLATFORM_KEY: 'p'.repeat(32),
  PLATFORM_API: API,
  PLATFORM_URL: WEB,
} as unknown as Env;
const ctx = { waitUntil() {} } as unknown as ExecutionContext;
let sqlite: ReturnType<typeof testD1>['sqlite'];

type Call = { method: string; url: string; auth: string | null; body: unknown; redirect?: string };
let calls: Call[];
/** Platform's answers, by `METHOD path?query` with the API origin removed. A function gets the call. */
let routes: Record<string, unknown>;

const row = (
  orgId: number,
  orgName: string,
  workspaceId: number | null,
  workspaceName: string | null,
  roles: string[],
) => ({
  orgId,
  orgName,
  workspaceId,
  workspaceName,
  workspaceFullName: workspaceName && `${workspaceName} full`,
  roles,
});

beforeEach(() => {
  ({ db: prod.DB, sqlite } = testD1());
  sqlite.prepare("INSERT INTO accounts (id, email, updated_at) VALUES (1, 'ada@example.com', 'now')").run();
  calls = [];
  routes = {
    'GET /user-info': { user: { id: 52, userName: 'ada' } },
    'GET /user/52/workspaces': {
      orgsAndWorkspaces: [
        { ...row(1, 'lab', null, null, ['owner']), orgLogoUrl: `${WEB}/api/avatars/logo1` },
        row(1, 'lab', 11, 'main', ['maintain']),
        row(1, 'lab', 12, 'viewing', ['view']),
        row(1, 'lab', 13, 'launching', ['launch']),
        row(2, 'other', 21, 'batch-only', ['admin']),
        row(2, 'other', 22, 'fixed', ['owner']),
      ],
    },
    'GET /compute-envs?workspaceId=11&status=AVAILABLE': {
      computeEnvs: [
        { id: 'ce1', name: 'seqera', platform: 'seqeracompute-platform', status: 'AVAILABLE' },
        { id: 'ce2', name: 'batch', platform: 'aws-batch', status: 'AVAILABLE' },
        { id: 'ce3', name: 'vm', platform: 'aws-cloud', status: 'AVAILABLE', primary: true },
      ],
    },
    'GET /compute-envs?workspaceId=21&status=AVAILABLE': {
      computeEnvs: [{ id: 'ce4', name: 'batch', platform: 'aws-batch', status: 'AVAILABLE' }],
    },
    'GET /compute-envs?workspaceId=22&status=AVAILABLE': {
      computeEnvs: [{ id: 'ce5', name: 'gcp', platform: 'google-cloud', status: 'AVAILABLE' }],
    },
    'GET /orgs/1/workspaces/11/settings/studios': { lifespanHours: 0 },
    'GET /orgs/2/workspaces/22/settings/studios': new Response('{"message":"Forbidden"}', { status: 403 }),
  };
  vi.stubGlobal('fetch', async (input: RequestInfo | URL, init?: RequestInit) => {
    const url = String(input instanceof Request ? input.url : input);
    const method = init?.method ?? 'GET';
    const headers = new Headers(init?.headers);
    calls.push({
      method,
      url,
      auth: headers.get('Authorization'),
      body: init?.body && JSON.parse(String(init.body)),
      redirect: init?.redirect,
    });
    const base = url.startsWith(API)
      ? API
      : url.startsWith('https://tower.acme.com/api')
        ? 'https://tower.acme.com/api'
        : '';
    const answer = routes[`${method} ${url.slice(base.length)}`];
    const value = typeof answer === 'function' ? answer(calls.at(-1)) : answer;
    if (value instanceof Response) return value.clone();
    if (value === undefined) return new Response(`{"message":"unexpected ${method} ${url}"}`, { status: 500 });
    return Response.json(value);
  });
});

async function sessionCookie(via: 'seqera' | 'email', sub = '1') {
  const token = await new SignJWT({ name: 'Ada', email: 'ada@example.com', via })
    .setProtectedHeader({ alg: 'HS256' })
    .setSubject(sub)
    .setIssuer('nextflow-training')
    .setIssuedAt()
    .setExpirationTime('1h')
    .sign(new TextEncoder().encode(prod.AUTH_SECRET!));
  return `nf_session=${token}`;
}

async function cloud(account = '1') {
  return `${await sessionCookie('seqera')}; nf_platform=${await sealPlatform(prod, { token: 'tok', account }, 3600)}`;
}

const call = (path: string, init: { method?: string; body?: unknown; cookie?: string; origin?: string } = {}) =>
  worker.fetch(
    new Request(`${ORIGIN}${path}`, {
      method: init.method ?? 'GET',
      body: init.body === undefined ? undefined : JSON.stringify(init.body),
      headers: {
        ...(init.cookie && { Cookie: init.cookie }),
        ...(init.body !== undefined && { 'Content-Type': 'application/json' }),
        ...(init.method && init.method !== 'GET' && { Origin: init.origin ?? ORIGIN }),
      },
    }),
    prod,
    ctx,
  );

const cookies = (res: Response) =>
  Object.fromEntries(res.headers.getSetCookie().map((c) => c.split(';')[0].split(/=(.*)/s).slice(0, 2)));

describe('enterpriseUrls', () => {
  it('normalises API URLs and derives the web URL', () => {
    expect(enterpriseUrls('https://api.cloud.seqera.io/')).toEqual({
      api: 'https://api.cloud.seqera.io',
      web: 'https://cloud.seqera.io',
    });
    expect(enterpriseUrls(' https://tower.acme.com/api ')).toEqual({
      api: 'https://tower.acme.com/api',
      web: 'https://tower.acme.com',
    });
    expect(enterpriseUrls('https://tower.acme.com/api', 'https://seqera.acme.com/')).toEqual({
      api: 'https://tower.acme.com/api',
      web: 'https://seqera.acme.com',
    });
  });

  it('refuses URLs the Worker should not call', () => {
    for (const bad of [
      'http://tower.acme.com/api',
      'https://10.0.0.1/api',
      'https://[::1]/api',
      'https://localhost/api',
      'https://tower.local/api',
      'https://intranet/api',
      'https://user:pw@tower.acme.com/api',
      'not a url',
    ]) {
      expect(enterpriseUrls(bad), bad).toBeNull();
    }
    expect(enterpriseUrls('https://tower.acme.com/api', 'http://tower.acme.com')).toBeNull();
  });
});

describe('connection', () => {
  it('asks to sign in without a Seqera session', async () => {
    let res = await call('/api/studios/options');
    expect(res.status).toBe(401);
    expect(await res.json()).toEqual({ signin: true });
    res = await call('/api/studios/options', { cookie: await sessionCookie('email') });
    expect(await res.json()).toEqual({ signin: true });
    expect(calls).toHaveLength(0);
  });

  it('asks to reconnect when the Platform token is missing, expired or for another account', async () => {
    const session = await sessionCookie('seqera');
    for (const cookie of [
      session,
      `${session}; nf_platform=${await sealPlatform(prod, { token: 'tok', account: '1' }, -10)}`,
      await cloud('2'),
      `${session}; nf_platform=garbage`,
    ]) {
      const res = await call('/api/studios/options', { cookie });
      expect(res.status).toBe(401);
      expect(await res.json()).toEqual({ reconnect: true });
    }
    expect(calls).toHaveLength(0);
  });

  it('asks to reconnect when Platform refuses the token', async () => {
    routes['GET /user-info'] = new Response('{"message":"Unauthorized"}', { status: 401 });
    const res = await call('/api/studios/options', { cookie: await cloud() });
    expect(res.status).toBe(401);
    expect(await res.json()).toEqual({ reconnect: true });
    expect(cookies(res).nf_platform).toBe('');
  });

  it('starts a Studios connect through the Seqera login', async () => {
    const res = await call('/api/studios/connect?return=/latest/x/?studios=launch');
    expect(res.status).toBe(302);
    expect(res.headers.get('Location')).toBe(
      `/api/auth/login/?studios=1&return=${encodeURIComponent('/latest/x/?studios=launch')}`,
    );
    const evil = await call('/api/studios/connect?return=//evil.com');
    expect(evil.headers.get('Location')).toBe(`/api/auth/login/?studios=1&return=${encodeURIComponent('/latest/')}`);
  });

  it('refuses cross-site writes', async () => {
    const cookie = await cloud();
    for (const [method, path] of [
      ['PUT', '/api/studios/settings'],
      ['POST', '/api/studios/launch'],
      ['POST', '/api/studios/enterprise'],
      ['DELETE', '/api/studios/enterprise'],
    ]) {
      expect((await call(path, { method, body: {}, cookie, origin: 'https://evil.com' })).status, path).toBe(403);
    }
  });
});

describe('options', () => {
  it('lists workspaces where the learner can run a Studio, with no compute environments where none fit', async () => {
    const res = await call('/api/studios/options', { cookie: await cloud() });
    expect(res.status).toBe(200);
    expect(res.headers.get('Cache-Control')).toBe('no-store');
    expect(await res.json()).toEqual({
      workspaces: [
        {
          orgName: 'lab',
          workspaceId: 11,
          workspaceName: 'main',
          orgLogo: 'logo1',
          lifespanHours: 0,
          computeEnvs: [
            { id: 'ce1', name: 'seqera', platform: 'seqeracompute-platform' },
            { id: 'ce3', name: 'vm', platform: 'aws-cloud', primary: true },
          ],
        },
        {
          orgName: 'other',
          workspaceId: 21,
          workspaceName: 'batch-only',
          orgLogo: null,
          lifespanHours: null,
          computeEnvs: [],
        },
        {
          orgName: 'other',
          workspaceId: 22,
          workspaceName: 'fixed',
          orgLogo: null,
          lifespanHours: null,
          computeEnvs: [{ id: 'ce5', name: 'gcp', platform: 'google-cloud' }],
        },
      ],
    });
    // Only workspaces with a role that can create Studios are queried.
    expect(calls.filter((c) => c.url.includes('/compute-envs')).map((c) => c.url)).toEqual([
      `${API}/compute-envs?workspaceId=11&status=AVAILABLE`,
      `${API}/compute-envs?workspaceId=21&status=AVAILABLE`,
      `${API}/compute-envs?workspaceId=22&status=AVAILABLE`,
    ]);
    expect(calls.some((c) => c.url.includes('/workspaces/21/settings'))).toBe(false);
    expect(calls.every((c) => c.auth === 'Bearer tok')).toBe(true);
  });

  it('waits and retries when Platform limits the request rate', async () => {
    let n = 0;
    routes['GET /orgs/1/workspaces/11/settings/studios'] = () =>
      n++ < 2 ? new Response('{"message":"Maximum request rate exceeded"}', { status: 429 }) : { lifespanHours: 0 };
    const res = await call('/api/studios/options', { cookie: await cloud() });
    const body = (await res.json()) as { workspaces: { workspaceId: number; lifespanHours: number | null }[] };
    expect(body.workspaces.find((w) => w.workspaceId === 11)!.lifespanHours).toBe(0);
    expect(n).toBe(3);
  });

  it('lists no compute environments for a workspace whose list fails to load', async () => {
    routes['GET /compute-envs?workspaceId=11&status=AVAILABLE'] = new Response('{}', { status: 500 });
    const res = await call('/api/studios/options', { cookie: await cloud() });
    const body = (await res.json()) as { workspaces: { workspaceId: number; computeEnvs: unknown[] }[] };
    expect(body.workspaces.map((w) => [w.workspaceId, w.computeEnvs.length])).toEqual([
      [11, 0],
      [21, 0],
      [22, 1],
    ]);
  });

  it('asks to reconnect when Platform refuses the token during the scan', async () => {
    routes['GET /compute-envs?workspaceId=22&status=AVAILABLE'] = new Response('{}', { status: 401 });
    const res = await call('/api/studios/options', { cookie: await cloud() });
    expect(res.status).toBe(401);
    expect(await res.json()).toEqual({ reconnect: true });
  });

  it('never follows a redirect from Platform', async () => {
    routes['GET /user-info'] = new Response(null, { status: 302, headers: { Location: 'http://10.0.0.1/' } });
    const res = await call('/api/studios/options', { cookie: await cloud() });
    expect(res.status).toBe(502);
    expect(calls.every((c) => c.redirect === 'manual')).toBe(true);
    expect(calls.map((c) => c.url)).toEqual([`${API}/user-info`]);
  });

  it('saves and returns settings for a Cloud learner', async () => {
    const cookie = await cloud();
    const settings = {
      orgName: 'lab',
      workspaceId: 11,
      workspaceName: 'main',
      computeEnvId: 'ce1',
      computeEnvName: 'Seqera Compute (eu-west-1)',
      computeEnvPlatform: 'seqeracompute-platform',
      orgLogo: 'logo1',
      lifespanHours: 4,
      isPrivate: false,
    };
    expect((await call('/api/studios/settings', { method: 'PUT', body: settings, cookie })).status).toBe(204);
    calls = [];
    const quick = await call('/api/studios/settings', { cookie });
    expect(await quick.json()).toEqual({ mode: 'cloud', web: WEB, settings, who: 'cloud:1' });
    expect(calls).toHaveLength(0);
    expect(JSON.stringify(sqlite.prepare('SELECT * FROM studio_settings').all())).not.toContain('tok');
  });

  it('drops display fields it does not trust', async () => {
    const cookie = await cloud();
    const base = { orgName: 'lab', workspaceId: 11, workspaceName: 'main', computeEnvId: 'ce1' };
    await call('/api/studios/settings', {
      method: 'PUT',
      body: { ...base, computeEnvPlatform: 'evil', orgLogo: '../x' },
      cookie,
    });
    const res = await call('/api/studios/settings', { cookie });
    expect(((await res.json()) as { settings: unknown }).settings).toEqual(base);
  });

  it('refuses malformed settings', async () => {
    const cookie = await cloud();
    for (const bad of [{}, { orgName: 'lab', workspaceId: 'x', workspaceName: 'main', computeEnvId: 'ce1' }, [1]]) {
      expect((await call('/api/studios/settings', { method: 'PUT', body: bad, cookie })).status).toBe(400);
    }
  });
});

describe('enterprise', () => {
  const ent = 'https://tower.acme.com/api';

  it('checks the token, then keeps it in an encrypted cookie', async () => {
    routes['GET /user-info'] = (c: Call) =>
      c.auth === 'Bearer pat' ? { user: { id: 52, userName: 'ada' } } : new Response('{}', { status: 401 });
    const bad = await call('/api/studios/enterprise', { method: 'POST', body: { api: ent, token: 'nope' } });
    expect(bad.status).toBe(400);
    expect(await bad.json()).toEqual({ error: 'token' });
    expect(bad.headers.getSetCookie()).toEqual([]);

    const res = await call('/api/studios/enterprise', { method: 'POST', body: { api: `${ent}/`, token: 'pat' } });
    expect(res.status).toBe(200);
    expect(await res.json()).toEqual({ web: 'https://tower.acme.com', userName: 'ada' });
    const set = res.headers.getSetCookie();
    expect(set.find((c) => c.startsWith('nf_platform_ent='))).toMatch(
      /Path=\/api\/studios; Max-Age=2592000; SameSite=Strict; HttpOnly; Secure/,
    );
    expect(set.find((c) => c.startsWith('nf_platform_ent='))).not.toContain('pat;');
    expect(set.find((c) => c.startsWith('nf_studios_ent=1'))).toMatch(/Path=\/; .*SameSite=Strict; Secure$/);

    // Works without a training login, and wins over a Cloud one.
    const { nf_platform_ent } = cookies(res);
    const both = `${await cloud()}; nf_platform_ent=${nf_platform_ent}`;
    const mode = await call('/api/studios/settings', { cookie: both });
    expect(((await mode.json()) as { mode: string }).mode).toBe('enterprise');
    await call('/api/studios/options', { cookie: both });
    expect(calls.at(-1)!.auth).toBe('Bearer pat');
    expect(calls.at(-1)!.url.startsWith(ent)).toBe(true);

    // Names whose cached workspace list the page may show, without giving away the token.
    const quick = (await (
      await call('/api/studios/settings', { cookie: `nf_platform_ent=${nf_platform_ent}` })
    ).json()) as {
      who: string;
    };
    expect(quick.who).toBe('enterprise:https://tower.acme.com:ada');
  });

  it('refuses unsafe or unreachable URLs', async () => {
    let res = await call('/api/studios/enterprise', {
      method: 'POST',
      body: { api: 'http://tower.acme.com', token: 'pat' },
    });
    expect(await res.json()).toEqual({ error: 'url' });
    routes['GET /user-info'] = () => {
      throw new TypeError('fetch failed');
    };
    res = await call('/api/studios/enterprise', { method: 'POST', body: { api: ent, token: 'pat' } });
    expect(await res.json()).toEqual({ error: 'unreachable' });
  });

  it('is removed, along with the marker', async () => {
    const res = await call('/api/studios/enterprise', { method: 'DELETE' });
    expect(res.status).toBe(204);
    expect(cookies(res)).toEqual({ nf_platform_ent: '', nf_studios_ent: '' });
  });

  it('clears a stale marker when its token has gone', async () => {
    const res = await call('/api/studios/options', { cookie: 'nf_studios_ent=1' });
    expect(res.status).toBe(401);
    expect(cookies(res).nf_studios_ent).toBe('');
  });

  it('asks for the token again when Platform refuses it', async () => {
    const value = await sealPlatform(prod, { token: 'pat', api: ent, web: 'https://tower.acme.com' }, 3600);
    routes['GET /user-info'] = new Response('{}', { status: 401 });
    const res = await call('/api/studios/options', { cookie: `nf_platform_ent=${value}` });
    expect(res.status).toBe(401);
    expect(await res.json()).toEqual({ enterprise: 'invalid' });
  });
});

const studio = (
  sessionId: string,
  status: string,
  tag = 'latest',
  lastStarted: string | null = null,
  repo?: string,
) => ({
  sessionId,
  name: `nextflow-training-${sessionId}`,
  template: { repository: repo ?? `ghcr.io/nextflow-io/training-studios:${tag}` },
  statusInfo: { status },
  computeEnv: { id: 'ce1', name: 'seqera', platform: 'seqeracompute-platform' },
  lastStarted,
  user: { userName: 'ada' },
});

describe('list', () => {
  it("returns the learner's training Studios, running first", async () => {
    routes[`GET /studios?workspaceId=11&search=${encodeURIComponent('userName:ada training-studios')}&max=50`] = {
      studios: [
        studio('a', 'stopped', '4.0', '2026-12-01T00:00:00Z'),
        studio('b', 'running', 'latest', '2026-11-01T00:00:00Z'),
        studio('c', 'stopped', 'latest', '2026-12-10T00:00:00Z'),
        studio('d', 'running', 'x', null, 'public.cr.seqera.io/platform/data-studio-vscode:1.0'),
        // The userName: search matches substrings, so Platform also returns other learners' Studios.
        { ...studio('e', 'running'), user: { userName: 'adam' } },
      ],
    };
    const res = await call('/api/studios/list?workspaceId=11', { cookie: await cloud() });
    expect(res.status).toBe(200);
    const body = (await res.json()) as { studios: { sessionId: string; tag: string; status: string }[] };
    expect(body.studios.map((s) => [s.sessionId, s.status, s.tag])).toEqual([
      ['b', 'running', 'latest'],
      ['c', 'stopped', 'latest'],
      ['a', 'stopped', '4.0'],
    ]);
  });

  it('needs a numeric workspace', async () => {
    expect((await call('/api/studios/list?workspaceId=abc', { cookie: await cloud() })).status).toBe(400);
  });
});

describe('launch', () => {
  const where = { workspaceId: 11, orgName: 'lab', workspaceName: 'main' };

  it('creates a Studio with a generated name, the image for this version and the default size', async () => {
    routes['POST /studios?workspaceId=11'] = (c: Call) => ({
      studio: { sessionId: 'new1', name: (c.body as { name: string }).name },
    });
    const res = await call('/api/studios/launch', {
      method: 'POST',
      body: { ...where, computeEnvId: 'ce1', tag: '4.0' },
      cookie: await cloud(),
    });
    expect(res.status).toBe(200);
    expect(await res.json()).toEqual({ url: `${WEB}/orgs/lab/workspaces/main/studios/new1/connect` });
    const body = calls.at(-1)!.body as Record<string, unknown>;
    expect(body.name).toMatch(/^nextflow-training-[a-z]+-[a-z]+$/);
    expect(body).toMatchObject({
      computeEnvId: 'ce1',
      dataStudioToolUrl: 'ghcr.io/nextflow-io/training-studios:4.0',
      configuration: { cpu: 4, memory: 16384, gpu: 0 },
      isPrivate: true,
    });
    expect(body.configuration as object).not.toHaveProperty('lifespanHours');
  });

  it('never takes an image from the page', async () => {
    routes['POST /studios?workspaceId=11'] = { studio: { sessionId: 'new1' } };
    const cookie = await cloud();
    for (const tag of ['../evil', 'evil/image:1', '', undefined]) {
      await call('/api/studios/launch', { method: 'POST', body: { ...where, computeEnvId: 'ce1', tag }, cookie });
      expect((calls.at(-1)!.body as { dataStudioToolUrl: string }).dataStudioToolUrl).toBe(
        'ghcr.io/nextflow-io/training-studios:latest',
      );
    }
  });

  it('sends a lifespan only when one was chosen', async () => {
    routes['POST /studios?workspaceId=11'] = { studio: { sessionId: 'new1' } };
    await call('/api/studios/launch', {
      method: 'POST',
      body: { ...where, computeEnvId: 'ce1', lifespanHours: 6 },
      cookie: await cloud(),
    });
    expect((calls.at(-1)!.body as { configuration: object }).configuration).toEqual({
      cpu: 4,
      memory: 16384,
      gpu: 0,
      lifespanHours: 6,
    });
  });

  it('creates a shared Studio only when asked', async () => {
    routes['POST /studios?workspaceId=11'] = { studio: { sessionId: 'new1' } };
    const cookie = await cloud();
    for (const [isPrivate, sent] of [
      [false, false],
      [true, true],
      ['no', true],
    ] as const) {
      await call('/api/studios/launch', { method: 'POST', body: { ...where, computeEnvId: 'ce1', isPrivate }, cookie });
      expect((calls.at(-1)!.body as { isPrivate: boolean }).isPrivate).toBe(sent);
    }
  });

  it('retries once with a new name when the name is taken', async () => {
    let n = 0;
    routes['POST /studios?workspaceId=11'] = () =>
      n++ === 0
        ? new Response('{"message":"A studio with name \'x\' already exists in this workspace"}', { status: 409 })
        : { studio: { sessionId: 'new2' } };
    const res = await call('/api/studios/launch', {
      method: 'POST',
      body: { ...where, computeEnvId: 'ce1' },
      cookie: await cloud(),
    });
    expect(await res.json()).toEqual({ url: `${WEB}/orgs/lab/workspaces/main/studios/new2/connect` });
    const names = calls.filter((c) => c.method === 'POST').map((c) => (c.body as { name: string }).name);
    expect(names).toHaveLength(2);
    expect(names[0]).not.toBe(names[1]);
  });

  it("passes Platform's error on", async () => {
    routes['POST /studios?workspaceId=11'] = new Response('{"message":"Maximum number of running studios reached"}', {
      status: 400,
    });
    const res = await call('/api/studios/launch', {
      method: 'POST',
      body: { ...where, computeEnvId: 'ce1' },
      cookie: await cloud(),
    });
    expect(res.status).toBe(502);
    expect(await res.json()).toEqual({ error: 'Maximum number of running studios reached' });
  });

  it('starts a stopped Studio and opens a running one', async () => {
    routes['GET /studios/s1?workspaceId=11'] = studio('s1', 'stopped');
    routes['PUT /studios/s1/start?workspaceId=11'] = { jobSubmitted: true };
    routes['GET /studios/s2?workspaceId=11'] = studio('s2', 'running');
    const cookie = await cloud();
    let res = await call('/api/studios/launch', { method: 'POST', body: { ...where, sessionId: 's1' }, cookie });
    expect(await res.json()).toEqual({ url: `${WEB}/orgs/lab/workspaces/main/studios/s1/connect` });
    expect(calls.some((c) => c.method === 'PUT' && c.url.endsWith('/studios/s1/start?workspaceId=11'))).toBe(true);
    calls = [];
    res = await call('/api/studios/launch', { method: 'POST', body: { ...where, sessionId: 's2' }, cookie });
    expect(await res.json()).toEqual({ url: `${WEB}/orgs/lab/workspaces/main/studios/s2/connect` });
    expect(calls.some((c) => c.method === 'PUT')).toBe(false);
  });

  it("never starts another learner's Studio or one that is not for training", async () => {
    routes['GET /studios/s2?workspaceId=11'] = { ...studio('s2', 'stopped'), user: { userName: 'adam' } };
    routes['GET /studios/s3?workspaceId=11'] = studio('s3', 'stopped', 'x', null, 'example.com/other:1');
    const cookie = await cloud();
    for (const id of ['s2', 's3']) {
      const res = await call('/api/studios/launch', { method: 'POST', body: { ...where, sessionId: id }, cookie });
      expect(res.status).toBe(404);
    }
    expect(calls.some((c) => c.method === 'PUT')).toBe(false);
  });

  it('validates the request', async () => {
    const cookie = await cloud();
    for (const bad of [
      { ...where, workspaceName: '../x', computeEnvId: 'ce1' },
      { ...where, orgName: 'a/b', computeEnvId: 'ce1' },
      { ...where },
      { ...where, workspaceId: 'x', computeEnvId: 'ce1' },
      { ...where, sessionId: '../x' },
      { ...where, computeEnvId: 'ce1', lifespanHours: -1 },
    ]) {
      expect(
        (await call('/api/studios/launch', { method: 'POST', body: bad, cookie })).status,
        JSON.stringify(bad),
      ).toBe(400);
    }
    expect(calls).toHaveLength(0);
  });
});

describe('delete', () => {
  const body = (sessionId: unknown) => ({ workspaceId: 11, sessionId });

  it("deletes the learner's own training Studio", async () => {
    routes['GET /studios/s1?workspaceId=11'] = studio('s1', 'stopped');
    routes['DELETE /studios/s1?workspaceId=11'] = new Response(null, { status: 204 });
    const res = await call('/api/studios/delete', { method: 'POST', body: body('s1'), cookie: await cloud() });
    expect(res.status).toBe(204);
    expect(calls.some((c) => c.method === 'DELETE' && c.url === `${API}/studios/s1?workspaceId=11`)).toBe(true);
  });

  it("never deletes another learner's Studio or one that is not for training", async () => {
    routes['GET /studios/s2?workspaceId=11'] = { ...studio('s2', 'stopped'), user: { userName: 'bob' } };
    routes['GET /studios/s3?workspaceId=11'] = studio('s3', 'stopped', 'x', null, 'example.com/other:1');
    const cookie = await cloud();
    for (const id of ['s2', 's3']) {
      expect((await call('/api/studios/delete', { method: 'POST', body: body(id), cookie })).status).toBe(404);
    }
    expect(calls.some((c) => c.method === 'DELETE')).toBe(false);
  });

  it('validates the request', async () => {
    const cookie = await cloud();
    for (const bad of [body('../x'), body(undefined), { workspaceId: 'x', sessionId: 's1' }]) {
      expect((await call('/api/studios/delete', { method: 'POST', body: bad, cookie })).status).toBe(400);
    }
    expect(calls).toHaveLength(0);
  });
});

describe('avatar', () => {
  it("serves an organization's logo with the learner's token, never script", async () => {
    routes['GET /avatars/logo1'] = new Response(new Uint8Array([137, 80, 78, 71]), {
      headers: { 'Content-Type': 'image/png' },
    });
    const res = await call('/api/studios/avatar?id=logo1', { cookie: await cloud() });
    expect(res.status).toBe(200);
    expect(res.headers.get('Content-Type')).toBe('image/png');
    expect(res.headers.get('Content-Security-Policy')).toBe("default-src 'none'");
    expect(res.headers.get('Cache-Control')).toMatch(/^private/);
    expect(calls.at(-1)!.auth).toBe('Bearer tok');
    routes['GET /avatars/logo2'] = new Response('<svg onload="alert(1)"/>', {
      headers: { 'Content-Type': 'image/svg+xml' },
    });
    expect((await call('/api/studios/avatar?id=logo2', { cookie: await cloud() })).status).toBe(404);
  });

  it('validates the id', async () => {
    expect((await call('/api/studios/avatar?id=../x', { cookie: await cloud() })).status).toBe(400);
    expect(calls).toHaveLength(0);
  });
});

describe('stop', () => {
  it("stops the learner's own training Studio, and no one else's", async () => {
    routes['GET /studios/s1?workspaceId=11'] = studio('s1', 'running');
    routes['PUT /studios/s1/stop?workspaceId=11'] = { jobSubmitted: true };
    routes['GET /studios/s2?workspaceId=11'] = { ...studio('s2', 'running'), user: { userName: 'bob' } };
    const cookie = await cloud();
    const stop = (sessionId: string) =>
      call('/api/studios/stop', { method: 'POST', body: { workspaceId: 11, sessionId }, cookie });
    expect((await stop('s1')).status).toBe(204);
    expect(calls.some((c) => c.method === 'PUT' && c.url === `${API}/studios/s1/stop?workspaceId=11`)).toBe(true);
    expect((await stop('s2')).status).toBe(404);
    expect(calls.some((c) => c.url.includes('/studios/s2/stop'))).toBe(false);
  });
});
