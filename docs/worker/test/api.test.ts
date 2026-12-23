import { SignJWT, exportJWK, generateKeyPair, jwtDecrypt } from 'jose';
import { beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import worker, { type Env } from '../src/index';
import { normalEmail, returnPath } from '../src/api';
import { testD1 } from './d1';

const ISSUER = 'https://login.example.com/';
let sqlite: ReturnType<typeof testD1>['sqlite'];
const sent: { to: string; subject: string; text: string; html: string }[] = [];
const prod = {
  BUCKET: {},
  DB: null,
  EMAIL: { send: async (m: (typeof sent)[number]) => void sent.push(m) },
  EMAIL_FROM: 'training@example.com',
  OIDC_ISSUER: ISSUER,
  OIDC_CLIENT_ID: 'client',
  OIDC_CLIENT_SECRET: 'shh',
  AUTH_SECRET: 'x'.repeat(32),
  PLATFORM_KEY: 'p'.repeat(32),
} as unknown as Env;
const ctx = { waitUntil() {} } as unknown as ExecutionContext;

let signer: CryptoKey;
let idTokenClaims: Record<string, unknown>;
let cacheUsed: boolean;

beforeAll(async () => {
  const { privateKey, publicKey } = await generateKeyPair('RS256');
  signer = privateKey;
  const jwk = { ...(await exportJWK(publicKey)), kid: 'k1', alg: 'RS256' };
  vi.stubGlobal('fetch', async (input: RequestInfo | URL, init?: RequestInit) => {
    const url = String(input instanceof Request ? input.url : input);
    if (url === `${ISSUER}.well-known/openid-configuration`) {
      return Response.json({
        issuer: ISSUER,
        authorization_endpoint: `${ISSUER}authorize`,
        token_endpoint: `${ISSUER}oauth/token`,
        jwks_uri: `${ISSUER}.well-known/jwks.json`,
      });
    }
    if (url === `${ISSUER}.well-known/jwks.json`) return Response.json({ keys: [jwk] });
    if (url === `${ISSUER}oauth/token`) {
      const body = new URLSearchParams(String(init?.body));
      if (body.get('code') !== 'good' || body.get('code_verifier') !== 'v') return new Response('bad', { status: 400 });
      const { aud = 'client', sub = 'seqera|123', ...claims } = idTokenClaims;
      const idToken = await new SignJWT(claims)
        .setProtectedHeader({ alg: 'RS256', kid: 'k1' })
        .setIssuer(ISSUER)
        .setAudience(aud as string)
        .setSubject(sub as string)
        .setIssuedAt()
        .setExpirationTime('5m')
        .sign(signer);
      return Response.json({ id_token: idToken, access_token: 'platform-access-token', expires_in: 3600 });
    }
    return new Response('unexpected fetch', { status: 500 });
  });
});

beforeEach(() => {
  ({ db: prod.DB, sqlite } = testD1());
  sent.length = 0;
  idTokenClaims = { name: 'Ada Lovelace', email: 'ada@example.com' };
  cacheUsed = false;
  vi.stubGlobal('caches', {
    default: {
      match: async () => {
        cacheUsed = true;
      },
      put: async () => {
        cacheUsed = true;
      },
    },
  });
});

const call = (
  path: string,
  init: { method?: string; body?: string; headers?: Record<string, string> } = {},
  env = prod,
  origin = 'https://training.nextflow.io',
) => worker.fetch(new Request(`${origin}${path}`, init), env, ctx);

const cookies = (res: Response) =>
  Object.fromEntries(res.headers.getSetCookie().map((c) => c.split(';')[0].split(/=(.*)/s).slice(0, 2)));

async function logIn(): Promise<string> {
  const start = await call('/api/auth/login?return=/latest/hello_nextflow/');
  const oauth = cookies(start).nf_oauth;
  const state = new URL(start.headers.get('Location')!).searchParams.get('state');
  const saved = JSON.parse(decodeURIComponent(oauth));
  const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ ...saved, verifier: 'v' }))}`;
  const res = await call(`/api/auth/callback?code=good&state=${state}`, { headers: { Cookie: cookie } });
  expect(res.headers.get('Location')).toBe('/latest/hello_nextflow/');
  return `nf_session=${cookies(res).nf_session}`;
}

describe('auth', () => {
  it('starts the code flow with PKCE', async () => {
    const res = await call('/api/auth/login?return=/latest/');
    expect(res.status).toBe(302);
    const to = new URL(res.headers.get('Location')!);
    expect(to.origin + to.pathname).toBe(`${ISSUER}authorize`);
    expect(to.searchParams.get('code_challenge_method')).toBe('S256');
    expect(to.searchParams.get('redirect_uri')).toBe('https://training.nextflow.io/api/auth/callback');
    expect(to.searchParams.get('scope')).toBe('openid profile email');
    expect(res.headers.getSetCookie()[0]).toMatch(
      /^nf_oauth=.*Path=\/api\/auth; Max-Age=600; SameSite=Lax; HttpOnly; Secure$/,
    );
  });

  it('logs in, setting the session and the page marker', async () => {
    const start = await call('/api/auth/login');
    const state = new URL(start.headers.get('Location')!).searchParams.get('state');
    const saved = JSON.parse(decodeURIComponent(cookies(start).nf_oauth));
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ ...saved, verifier: 'v' }))}`;
    const res = await call(`/api/auth/callback?code=good&state=${state}`, { headers: { Cookie: cookie } });
    expect(res.status).toBe(302);
    expect(res.headers.get('Location')).toBe('/latest/');
    const set = res.headers.getSetCookie();
    expect(set.find((c) => c.startsWith('nf_session='))).toMatch(
      /Path=\/api; Max-Age=2592000; SameSite=Lax; HttpOnly; Secure/,
    );
    expect(set.find((c) => c.startsWith('nf_login=1'))).not.toMatch(/HttpOnly/);
    expect(set.find((c) => c.startsWith('nf_oauth='))).toMatch(/Max-Age=0/);
  });

  it('rejects a callback whose state does not match', async () => {
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ state: 'a', verifier: 'v', back: '/' }))}`;
    expect((await call('/api/auth/callback?code=good&state=b', { headers: { Cookie: cookie } })).status).toBe(400);
    expect((await call('/api/auth/callback?code=good&state=a')).status).toBe(400);
  });

  it('falls back to preferred_username, then email for the display name', async () => {
    const name = async (claims: Record<string, unknown>) => {
      idTokenClaims = claims;
      const cookie = await logIn();
      const res = await call('/api/progress', { headers: { Cookie: cookie } });
      return ((await res.json()) as { user: { name: string } }).user.name;
    };
    expect(await name({ preferred_username: 'ada', email: 'ada@example.com' })).toBe('ada');
    expect(await name({ email: 'Ada@Example.com ' })).toBe('ada@example.com');
  });

  it('refuses a Seqera login without an email', async () => {
    idTokenClaims = { name: 'Ada' };
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ state: 'a', verifier: 'v', back: '/' }))}`;
    expect((await call('/api/auth/callback?code=good&state=a', { headers: { Cookie: cookie } })).status).toBe(401);
  });

  it('rejects an ID token for another client', async () => {
    idTokenClaims = { ...idTokenClaims, aud: 'someone-else' };
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ state: 'a', verifier: 'v', back: '/' }))}`;
    expect((await call('/api/auth/callback?code=good&state=a', { headers: { Cookie: cookie } })).status).toBe(401);
  });

  it('only returns to paths on this site', () => {
    expect(returnPath('/latest/x/?a=1')).toBe('/latest/x/?a=1');
    expect(returnPath('//evil.com/')).toBe('/latest/');
    expect(returnPath('/\\evil.com/')).toBe('/latest/');
    expect(returnPath('https://evil.com/')).toBe('/latest/');
    expect(returnPath(null)).toBe('/latest/');
  });

  it('logs out', async () => {
    const res = await call('/api/auth/logout?return=//evil.com/');
    expect(res.headers.get('Location')).toBe('/latest/');
    expect(res.headers.getSetCookie().every((c) => c.includes('Max-Age=0'))).toBe(true);
  });

  it('keeps the Platform token only for a Studios connect, encrypted and tied to the account', async () => {
    const start = await call('/api/auth/login?studios=1&return=/latest/x/?studios=launch');
    const state = new URL(start.headers.get('Location')!).searchParams.get('state');
    const saved = JSON.parse(decodeURIComponent(cookies(start).nf_oauth));
    expect(saved.studios).toBe(true);
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ ...saved, verifier: 'v' }))}`;
    const res = await call(`/api/auth/callback?code=good&state=${state}`, { headers: { Cookie: cookie } });
    expect(res.headers.get('Location')).toBe('/latest/x/?studios=launch');
    const set = res.headers.getSetCookie().find((c) => c.startsWith('nf_platform='))!;
    expect(set).toMatch(/Path=\/api\/studios; Max-Age=3600; SameSite=Strict; HttpOnly; Secure/);
    const value = set.split(';')[0].slice('nf_platform='.length);
    expect(value).not.toContain('platform-access-token');
    const key = new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode('p'.repeat(32))));
    const { payload } = await jwtDecrypt(value, key);
    expect(payload).toMatchObject({ token: 'platform-access-token', account: '1' });
  });

  it('keeps no Platform token on a plain login', async () => {
    const start = await call('/api/auth/login');
    const state = new URL(start.headers.get('Location')!).searchParams.get('state');
    const saved = JSON.parse(decodeURIComponent(cookies(start).nf_oauth));
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ ...saved, verifier: 'v' }))}`;
    const res = await call(`/api/auth/callback?code=good&state=${state}`, { headers: { Cookie: cookie } });
    expect(cookies(res).nf_platform).toBeUndefined();
  });

  it('clears the Platform tokens on logout', async () => {
    const res = await call('/api/auth/logout');
    const set = res.headers.getSetCookie();
    expect(set.find((c) => c.startsWith('nf_platform='))).toMatch(/Path=\/api\/studios; Max-Age=0/);
    expect(set.find((c) => c.startsWith('nf_platform_ent='))).toMatch(/Path=\/api\/studios; Max-Age=0/);
    expect(set.find((c) => c.startsWith('nf_studios_ent='))).toMatch(/Path=\/; Max-Age=0/);
  });

  it('has no Seqera login without an issuer, as in local dev', async () => {
    const local = { ...prod, OIDC_ISSUER: '' } as Env;
    expect((await call('/api/auth/login', {}, local, 'http://localhost:4321')).status).toBe(503);
    expect((await call('/api/auth/login', {}, { ...prod, AUTH_SECRET: undefined } as Env)).status).toBe(503);
  });
});

describe('progress', () => {
  const put = (body: string, cookie: string, headers: Record<string, string> = {}) =>
    call('/api/progress', {
      method: 'PUT',
      body,
      headers: {
        Cookie: cookie,
        Origin: 'https://training.nextflow.io',
        'Content-Type': 'application/json',
        ...headers,
      },
    });

  it('needs a session', async () => {
    const res = await call('/api/progress');
    expect(res.status).toBe(401);
    expect(res.headers.getSetCookie()[0]).toMatch(/^nf_login=; .*Max-Age=0/);
    expect((await call('/api/progress', { headers: { Cookie: 'nf_session=forged' } })).status).toBe(401);
    expect((await put('{}', '')).status).toBe(401);
  });

  it('saves and loads the state', async () => {
    const cookie = await logIn();
    const empty = await call('/api/progress', { headers: { Cookie: cookie } });
    expect(await empty.json()).toEqual({
      user: { sub: '1', name: 'Ada Lovelace', email: 'ada@example.com', via: 'seqera' },
      state: null,
    });
    expect(empty.headers.get('Cache-Control')).toBe('no-store');
    expect((await put('{"basket":["hello_nextflow"]}', cookie)).status).toBe(204);
    const res = await call('/api/progress', { headers: { Cookie: cookie } });
    expect(((await res.json()) as { state: unknown }).state).toEqual({ basket: ['hello_nextflow'] });
    expect(sqlite.prepare('SELECT id, email, platform_sub FROM accounts').all()).toEqual([
      { id: 1, email: 'ada@example.com', platform_sub: 'seqera|123' },
    ]);
  });

  it('validates saves', async () => {
    const cookie = await logIn();
    expect((await put('{}', cookie, { Origin: 'https://evil.com' })).status).toBe(403);
    expect((await put('{}', cookie, { Origin: '' })).status).toBe(403);
    expect((await put('{}', cookie, { 'Content-Type': 'text/plain' })).status).toBe(415);
    expect((await put(`{"x":"${'a'.repeat(40000)}"}`, cookie)).status).toBe(413);
    expect((await put('[1]', cookie)).status).toBe(400);
    expect((await put('null', cookie)).status).toBe(400);
    expect((await put('{', cookie)).status).toBe(400);
    expect(sqlite.prepare('SELECT state FROM accounts').get()).toEqual({ state: null });
  });

  it('bypasses the cache', async () => {
    const cookie = await logIn();
    await call('/api/progress', { headers: { Cookie: cookie } });
    expect(cacheUsed).toBe(false);
  });

  it('is unavailable without a session secret', async () => {
    expect((await call('/api/progress', {}, { ...prod, AUTH_SECRET: undefined } as Env)).status).toBe(503);
  });
});

describe('accounts', () => {
  const progress = async (cookie: string) =>
    (await (await call('/api/progress', { headers: { Cookie: cookie } })).json()) as {
      user: { sub: string; email: string };
    };

  it('follows a Seqera user whose email changed', async () => {
    const first = await progress(await logIn());
    idTokenClaims = { name: 'Ada', email: 'ada@new.example.com' };
    const second = await progress(await logIn());
    expect(second.user).toMatchObject({ sub: first.user.sub, email: 'ada@new.example.com' });
    expect(sqlite.prepare('SELECT email FROM accounts').all()).toEqual([{ email: 'ada@new.example.com' }]);
  });

  it('links a Seqera login to the account an email link made', async () => {
    const byEmail = await progress(await emailLogIn('ada@example.com'));
    const bySeqera = await progress(await logIn());
    expect(bySeqera.user.sub).toBe(byEmail.user.sub);
    expect(sqlite.prepare('SELECT platform_sub FROM accounts').all()).toEqual([{ platform_sub: 'seqera|123' }]);
  });

  it('refuses an email that belongs to another Seqera user', async () => {
    await logIn();
    idTokenClaims = { name: 'Eve', email: 'ada@example.com', sub: 'seqera|666' };
    const cookie = `nf_oauth=${encodeURIComponent(JSON.stringify({ state: 'a', verifier: 'v', back: '/' }))}`;
    expect((await call('/api/auth/callback?code=good&state=a', { headers: { Cookie: cookie } })).status).toBe(409);
  });
});

const form = (path: string, fields: Record<string, string>, origin = 'https://training.nextflow.io') =>
  call(path, {
    method: 'POST',
    body: new URLSearchParams({ page: '/latest/sign-in/', ...fields }).toString(),
    headers: { Origin: origin, 'Content-Type': 'application/x-www-form-urlencoded' },
  });

const sentLink = () => new URL(sent.at(-1)!.text.match(/https:\S+/)![0]);
const sentToken = () => sentLink().searchParams.get('token')!;
const location = (res: Response) => res.headers.get('Location');

async function emailLogIn(email: string): Promise<string> {
  await form('/api/auth/email', { email, return: '/latest/x/' });
  const res = await form('/api/auth/email/verify', { token: sentToken() });
  expect(location(res)).toBe('/latest/x/');
  return `nf_session=${cookies(res).nf_session}`;
}

describe('email sign-in', () => {
  it('emails a link to the sign-in page, which signs in once', async () => {
    const res = await form('/api/auth/email', { email: ' Ada@Example.com', return: '/latest/x/' });
    expect(location(res)).toBe('/latest/sign-in/?sent=1&email=ada%40example.com&return=%2Flatest%2Fx%2F');
    expect(sent).toHaveLength(1);
    expect(sent[0]).toMatchObject({ to: 'ada@example.com', from: { email: 'training@example.com' } });
    const link = sentLink();
    expect(link.origin + link.pathname).toBe('https://training.nextflow.io/latest/sign-in/');
    expect(sent[0].html).toContain(`token=${sentToken()}`);

    const token = sentToken();
    const signIn = await form('/api/auth/email/verify', { token });
    expect(location(signIn)).toBe('/latest/x/');
    expect(cookies(signIn).nf_login).toBe('1');
    expect(signIn.headers.getSetCookie().find((c) => c.startsWith('nf_welcome=1'))).toMatch(
      /Path=\/; Max-Age=60; SameSite=Lax; Secure/,
    );
    expect(location(await form('/api/auth/email/verify', { token }))).toBe('/latest/sign-in/?error=expired');
  });

  it('records an email sign-in in the session', async () => {
    const cookie = await emailLogIn('ada@example.com');
    const res = await call('/api/progress', { headers: { Cookie: cookie } });
    expect(((await res.json()) as { user: { via: string } }).user.via).toBe('email');
  });

  it('keeps the sign-in page of the version or locale it was sent from', async () => {
    await form('/api/auth/email', { email: 'ada@example.com', page: '/development/fr/sign-in/' });
    expect(sentLink().pathname).toBe('/development/fr/sign-in/');
    const res = await form('/api/auth/email', { email: 'ada@example.com', page: 'https://evil.com/sign-in/' });
    expect(location(res)).toMatch(/^\/latest\/sign-in\/\?/);
  });

  it('expires links', async () => {
    await form('/api/auth/email', { email: 'ada@example.com' });
    sqlite.prepare('UPDATE login_tokens SET created_at = created_at - 16 * 60000').run();
    expect(location(await form('/api/auth/email/verify', { token: sentToken() }))).toBe(
      '/latest/sign-in/?error=expired',
    );
  });

  it('limits emails per address without saying so', async () => {
    for (let i = 0; i < 7; i++) {
      expect(location(await form('/api/auth/email', { email: 'ada@example.com' }))).toContain('sent=1');
    }
    expect(sent).toHaveLength(5);
  });

  it('validates requests', async () => {
    expect((await form('/api/auth/email', { email: 'ada@example.com' }, 'https://evil.com')).status).toBe(403);
    expect((await form('/api/auth/email/verify', { token: 'x' }, 'https://evil.com')).status).toBe(403);
    expect(location(await form('/api/auth/email', { email: 'not-an-email' }))).toContain('error=invalid');
    expect(sent).toHaveLength(0);
    expect(normalEmail(`${'a'.repeat(250)}@x.io`)).toBe('');
    expect(normalEmail('a b@x.io')).toBe('');
  });

  it('reports a failed or missing sender', async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    const failing = { ...prod, EMAIL: { send: async () => Promise.reject(new Error('down')) } } as unknown as Env;
    const none = { ...prod, EMAIL: undefined } as unknown as Env;
    const post = (env: Env) =>
      call(
        '/api/auth/email',
        {
          method: 'POST',
          body: 'email=a%40b.io',
          headers: { Origin: 'https://training.nextflow.io', 'Content-Type': 'application/x-www-form-urlencoded' },
        },
        env,
      );
    expect(location(await post(failing))).toContain('error=send');
    expect(location(await post(none))).toContain('error=config');
  });
});
