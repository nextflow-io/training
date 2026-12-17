// Optional login (Seqera via OIDC code flow with PKCE, or an emailed link) and synced My courses progress.
import { SignJWT, createRemoteJWKSet, jwtVerify } from 'jose';
import { LINK_MINUTES, signInEmail } from './email';
import { CLOUD_COOKIE, STUDIOS_PATH, clearEnterprise, sealPlatform, type StudiosEnv } from './studios';

export interface ApiEnv {
  DB: D1Database;
  OIDC_ISSUER?: string;
  OIDC_CLIENT_ID?: string;
  OIDC_CLIENT_SECRET?: string;
  AUTH_SECRET?: string;
  EMAIL?: SendEmail;
  EMAIL_FROM?: string;
  EMAIL_LIMIT?: RateLimit;
}

/** `sub` is the account ID. `via` is missing in sessions from before it was recorded. */
export type User = { sub: string; name: string; email: string; via?: 'seqera' | 'email' };

const SESSION = 'nf_session';
/** Readable by page scripts: tells them to sync, so logged-out visitors make no API calls. */
const MARKER = 'nf_login';
const OAUTH = 'nf_oauth';
/** Read once by the My courses menu, which shows a "Logged in" toast. */
const WELCOME = 'nf_welcome';
const MAX_AGE = 60 * 60 * 24 * 30;
const MAX_BODY = 32 * 1024;
const EMAILS_PER_HOUR = 5;

export async function api(request: Request, env: ApiEnv & StudiosEnv): Promise<Response> {
  const url = new URL(request.url);
  const route = `${request.method} ${url.pathname.replace(/\/$/, '')}`;
  if (!env.AUTH_SECRET) return text('Login is not configured', 503);
  const key = new TextEncoder().encode(env.AUTH_SECRET);

  switch (route) {
    case 'GET /api/auth/login': {
      const back = returnPath(url.searchParams.get('return'));
      // A Studios connect: the callback also keeps the Platform access token (studios.ts).
      const studios = url.searchParams.get('studios') === '1';
      if (!env.OIDC_ISSUER || !env.OIDC_CLIENT_ID) return text('Login is not configured', 503);
      const oidc = await discover(env.OIDC_ISSUER);
      const state = random();
      const verifier = random();
      const target = new URL(oidc.authorization_endpoint);
      target.search = new URLSearchParams({
        response_type: 'code',
        client_id: env.OIDC_CLIENT_ID,
        redirect_uri: `${url.origin}/api/auth/callback`,
        scope: 'openid profile email',
        state,
        code_challenge: base64url(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(verifier))),
        code_challenge_method: 'S256',
      }).toString();
      const res = redirect(target.href);
      res.headers.append(
        'Set-Cookie',
        cookie(url, OAUTH, encodeURIComponent(JSON.stringify({ state, verifier, back, studios })), 600, '/api/auth'),
      );
      return res;
    }

    case 'GET /api/auth/callback': {
      let saved: { state?: string; verifier?: string; back?: string; studios?: boolean } = {};
      try {
        saved = JSON.parse(decodeURIComponent(readCookie(request, OAUTH) ?? '{}'));
      } catch {}
      const code = url.searchParams.get('code');
      if (!code || !saved.state || !saved.verifier || url.searchParams.get('state') !== saved.state) {
        return text('Login failed: the request has expired or did not start here. Try again.', 400);
      }
      if (!env.OIDC_ISSUER || !env.OIDC_CLIENT_ID || !env.OIDC_CLIENT_SECRET) {
        return text('Login is not configured', 503);
      }
      const oidc = await discover(env.OIDC_ISSUER);
      const tokens = await fetch(oidc.token_endpoint, {
        method: 'POST',
        headers: { 'Content-Type': 'application/x-www-form-urlencoded', Accept: 'application/json' },
        body: new URLSearchParams({
          grant_type: 'authorization_code',
          code,
          code_verifier: saved.verifier,
          redirect_uri: `${url.origin}/api/auth/callback`,
          client_id: env.OIDC_CLIENT_ID,
          client_secret: env.OIDC_CLIENT_SECRET,
        }),
      });
      const body = tokens.ok
        ? ((await tokens.json()) as { id_token?: string; access_token?: string; expires_in?: number })
        : {};
      const idToken = body.id_token;
      if (!idToken) return text('Login failed', 502);
      let user: User;
      try {
        const { payload } = await jwtVerify(idToken, jwks(oidc.jwks_uri), {
          issuer: oidc.issuer,
          audience: env.OIDC_CLIENT_ID,
        });
        const str = (v: unknown) => (typeof v === 'string' ? v : '');
        const email = normalEmail(str(payload.email));
        if (!payload.sub || !email) throw new Error('No sub or email');
        const name = str(payload.name) || str(payload.preferred_username) || email;
        const id = await platformAccount(env.DB, payload.sub, email);
        if (!id) return text('Login failed: this email address belongs to another Seqera account.', 409);
        user = { sub: String(id), name, email, via: 'seqera' };
      } catch {
        return text('Login failed', 401);
      }
      const res = await signIn(url, user, key, returnPath(saved.back ?? null));
      res.headers.append('Set-Cookie', cookie(url, OAUTH, '', 0, '/api/auth'));
      if (saved.studios && body.access_token && env.PLATFORM_KEY) {
        const age = Math.min(body.expires_in ?? 3600, 3600);
        const sealed = await sealPlatform(env, { token: body.access_token, account: user.sub }, age);
        res.headers.append('Set-Cookie', cookie(url, CLOUD_COOKIE, sealed, age, STUDIOS_PATH, true, 'Strict'));
      }
      return res;
    }

    // The sign-in page is a site page (src/pages/[...lang]/sign-in.astro): these redirect back to it with the
    // next step in the query string. Redirect targets are paths, as wrangler dev rewrites full URLs.
    case 'POST /api/auth/email': {
      if (request.headers.get('Origin') !== url.origin) return text('Forbidden', 403);
      const form = await request.formData();
      const back = returnPath(String(form.get('return') ?? ''));
      const page = signInPage(form.get('page'));
      const to = (q: Record<string, string>) => redirect(`${page}?${new URLSearchParams({ ...q, return: back })}`);
      const email = normalEmail(String(form.get('email') ?? ''));
      if (!email) return to({ error: 'invalid' });
      const ip = request.headers.get('CF-Connecting-IP') ?? '';
      if (env.EMAIL_LIMIT && !(await env.EMAIL_LIMIT.limit({ key: ip })).success) return to({ error: 'limit' });
      const now = Date.now();
      await env.DB.prepare('DELETE FROM login_tokens WHERE created_at < ?1')
        .bind(now - 3600_000)
        .run();
      const recent = await env.DB.prepare('SELECT COUNT(*) AS n FROM login_tokens WHERE email = ?1')
        .bind(email)
        .first<number>('n');
      // Over the limit, the page still says "sent", so it can't be used to probe or flood an inbox.
      if ((recent ?? 0) < EMAILS_PER_HOUR) {
        if (!env.EMAIL) return to({ error: 'config' });
        const token = random();
        await env.DB.prepare('INSERT INTO login_tokens (hash, email, back, created_at) VALUES (?1, ?2, ?3, ?4)')
          .bind(await sha256(token), email, back, now)
          .run();
        // The link opens the sign-in page, whose script posts the token (see the page for why).
        const link = `${url.origin}${page}?${new URLSearchParams({ token })}`;
        try {
          await env.EMAIL.send({
            to: email,
            from: { email: env.EMAIL_FROM ?? 'training@nextflow.io', name: 'Nextflow Training' },
            ...signInEmail(link, email),
          });
        } catch (e) {
          console.error('Email sign-in send failed', (e as { code?: string }).code, (e as Error).message);
          return to({ error: 'send' });
        }
      }
      return to({ sent: '1', email });
    }

    case 'POST /api/auth/email/verify': {
      if (request.headers.get('Origin') !== url.origin) return text('Forbidden', 403);
      const form = await request.formData();
      const row = await env.DB.prepare(
        'DELETE FROM login_tokens WHERE hash = ?1 AND created_at > ?2 RETURNING email, back',
      )
        .bind(await sha256(String(form.get('token') ?? '')), Date.now() - LINK_MINUTES * 60_000)
        .first<{ email: string; back: string }>();
      if (!row) return redirect(`${signInPage(form.get('page'))}?error=expired`);
      const id = await emailAccount(env.DB, row.email);
      return signIn(
        url,
        { sub: String(id), name: row.email, email: row.email, via: 'email' },
        key,
        returnPath(row.back),
      );
    }

    case 'GET /api/auth/logout': {
      const res = redirect(returnPath(url.searchParams.get('return')));
      res.headers.append('Set-Cookie', cookie(url, SESSION, '', 0, '/api'));
      res.headers.append('Set-Cookie', cookie(url, MARKER, '', 0, '/', false));
      res.headers.append('Set-Cookie', cookie(url, CLOUD_COOKIE, '', 0, STUDIOS_PATH, true, 'Strict'));
      // On a shared computer the next learner must not launch Studios with this one's enterprise token.
      clearEnterprise(res, url);
      return res;
    }

    case 'GET /api/progress': {
      const user = await session(request, key);
      if (!user) return loggedOut(url);
      const row = await env.DB.prepare('SELECT state FROM accounts WHERE id = ?1')
        .bind(user.sub)
        .first<{ state: string | null }>();
      if (!row) return loggedOut(url);
      return json({ user, state: row.state ? JSON.parse(row.state) : null });
    }

    case 'PUT /api/progress': {
      const user = await session(request, key);
      if (!user) return loggedOut(url);
      if (request.headers.get('Origin') !== url.origin) return text('Forbidden', 403);
      if (!request.headers.get('Content-Type')?.startsWith('application/json')) return text('Expected JSON', 415);
      if (Number(request.headers.get('Content-Length') ?? 0) > MAX_BODY) return text('Too large', 413);
      const body = await request.text();
      if (body.length > MAX_BODY) return text('Too large', 413);
      let state: unknown;
      try {
        state = JSON.parse(body);
      } catch {}
      if (!state || typeof state !== 'object' || Array.isArray(state)) return text('Expected a JSON object', 400);
      const saved = await env.DB.prepare('UPDATE accounts SET state = ?1, updated_at = ?2 WHERE id = ?3')
        .bind(body, new Date().toISOString(), user.sub)
        .run();
      if (!saved.meta.changes) return loggedOut(url);
      return new Response(null, { status: 204, headers: { 'Cache-Control': 'no-store' } });
    }
  }
  return text('Not Found', 404);
}

/**
 * The account for a Seqera user. Found by their Seqera ID first, so a changed email in Seqera keeps
 * their progress; otherwise by email, which links an account made with an email link.
 * Returns null if the email already belongs to a different Seqera user.
 */
export async function platformAccount(db: D1Database, sub: string, email: string): Promise<number | null> {
  const linked = await db
    .prepare('SELECT id, email FROM accounts WHERE platform_sub = ?1')
    .bind(sub)
    .first<{ id: number; email: string }>();
  if (linked) {
    // ponytail: if the new email already has its own account, the two stay separate; merge their states if that happens.
    if (linked.email !== email) {
      await db
        .prepare(
          'UPDATE accounts SET email = ?1 WHERE id = ?2 AND NOT EXISTS (SELECT 1 FROM accounts WHERE email = ?1)',
        )
        .bind(email, linked.id)
        .run();
    }
    return linked.id;
  }
  return db
    .prepare(
      'INSERT INTO accounts (email, platform_sub, updated_at) VALUES (?1, ?2, ?3) ' +
        'ON CONFLICT (email) DO UPDATE SET platform_sub = excluded.platform_sub WHERE accounts.platform_sub IS NULL ' +
        'RETURNING id',
    )
    .bind(email, sub, new Date().toISOString())
    .first<number>('id');
}

async function emailAccount(db: D1Database, email: string): Promise<number> {
  const id = await db
    .prepare(
      'INSERT INTO accounts (email, updated_at) VALUES (?1, ?2) ON CONFLICT (email) DO UPDATE SET email = email RETURNING id',
    )
    .bind(email, new Date().toISOString())
    .first<number>('id');
  return id!;
}

export function normalEmail(value: string): string {
  const email = value.trim().toLowerCase();
  return email.length <= 254 && /^[^\s@]+@[^\s@]+\.[^\s@]+$/.test(email) ? email : '';
}

/** The sign-in page the form was sent from, so local dev (no /latest/ base) and every version work. */
function signInPage(value: unknown): string {
  const page = typeof value === 'string' ? value : '';
  return /^\/([\w.-]+\/)*sign-in\/$/.test(page) ? page : '/latest/sign-in/';
}

async function sha256(value: string): Promise<string> {
  return base64url(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(value)));
}

/** Only paths on this site, so the login can't be used to send people elsewhere. */
export function returnPath(value: string | null): string {
  return value && value.startsWith('/') && !value.startsWith('//') && !value.startsWith('/\\') ? value : '/latest/';
}

async function signIn(url: URL, user: User, key: Uint8Array, back: string): Promise<Response> {
  const token = await new SignJWT({ name: user.name, email: user.email, via: user.via })
    .setProtectedHeader({ alg: 'HS256' })
    .setSubject(user.sub)
    .setIssuer('nextflow-training')
    .setIssuedAt()
    .setExpirationTime(`${MAX_AGE}s`)
    .sign(key);
  // A path, not a URL: wrangler dev rewrites absolute redirects to its own port.
  const res = redirect(back);
  res.headers.append('Set-Cookie', cookie(url, SESSION, token, MAX_AGE, '/api'));
  res.headers.append('Set-Cookie', cookie(url, MARKER, '1', MAX_AGE, '/', false));
  res.headers.append('Set-Cookie', cookie(url, WELCOME, '1', 60, '/', false));
  return res;
}

export async function session(request: Request, key: Uint8Array): Promise<User | null> {
  const token = readCookie(request, SESSION);
  if (!token) return null;
  try {
    const { payload } = await jwtVerify(token, key, { issuer: 'nextflow-training', algorithms: ['HS256'] });
    const via = payload.via === 'seqera' || payload.via === 'email' ? payload.via : undefined;
    return {
      sub: payload.sub!,
      name: String(payload.name ?? ''),
      email: String(payload.email ?? ''),
      ...(via && { via }),
    };
  } catch {
    return null;
  }
}

/** Also clears the marker, so a page stops asking once the session has expired. */
function loggedOut(url: URL): Response {
  const res = text('Not logged in', 401);
  res.headers.append('Set-Cookie', cookie(url, MARKER, '', 0, '/', false));
  return res;
}

type Discovery = { issuer: string; authorization_endpoint: string; token_endpoint: string; jwks_uri: string };
const discovered = new Map<string, Promise<Discovery>>();

function discover(issuer: string): Promise<Discovery> {
  const base = issuer.replace(/\/?$/, '/');
  let found = discovered.get(base);
  if (!found) {
    found = fetch(`${base}.well-known/openid-configuration`).then((r) => {
      if (!r.ok) throw new Error(`OIDC discovery failed: ${r.status}`);
      return r.json() as Promise<Discovery>;
    });
    found.catch(() => discovered.delete(base));
    discovered.set(base, found);
  }
  return found;
}

const keySets = new Map<string, ReturnType<typeof createRemoteJWKSet>>();
function jwks(uri: string) {
  let set = keySets.get(uri);
  if (!set) keySets.set(uri, (set = createRemoteJWKSet(new URL(uri))));
  return set;
}

export function cookie(
  url: URL,
  name: string,
  value: string,
  maxAge: number,
  path: string,
  httpOnly = true,
  sameSite: 'Lax' | 'Strict' = 'Lax',
): string {
  return [
    `${name}=${value}`,
    `Path=${path}`,
    `Max-Age=${maxAge}`,
    `SameSite=${sameSite}`,
    httpOnly && 'HttpOnly',
    url.protocol === 'https:' && 'Secure',
  ]
    .filter(Boolean)
    .join('; ');
}

export function readCookie(request: Request, name: string): string | undefined {
  for (const part of (request.headers.get('Cookie') ?? '').split(';')) {
    const [k, ...v] = part.trim().split('=');
    if (k === name) return v.join('=');
  }
}

export function random(): string {
  return base64url(crypto.getRandomValues(new Uint8Array(32)));
}

function base64url(bytes: ArrayBuffer | Uint8Array): string {
  return btoa(String.fromCharCode(...new Uint8Array(bytes)))
    .replace(/\+/g, '-')
    .replace(/\//g, '_')
    .replace(/=+$/, '');
}

export function redirect(location: string): Response {
  return new Response(null, { status: 302, headers: { Location: location, 'Cache-Control': 'no-store' } });
}

export function json(body: unknown, status = 200): Response {
  return Response.json(body, { status, headers: { 'Cache-Control': 'no-store' } });
}

export function text(body: string, status: number): Response {
  return new Response(body, {
    status,
    headers: { 'Content-Type': 'text/plain; charset=utf-8', 'Cache-Control': 'no-store' },
  });
}
