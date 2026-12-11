// A D1 stand-in on Node's built-in SQLite, with the real migrations applied.
/// <reference types="node" />
import { readFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { DatabaseSync } from 'node:sqlite';

export function testD1() {
  const sqlite = new DatabaseSync(':memory:');
  const dir = join(import.meta.dirname, '../migrations');
  for (const f of readdirSync(dir).sort()) sqlite.exec(readFileSync(join(dir, f), 'utf8'));
  const db = {
    prepare: (sql: string) => ({
      bind: (...args: unknown[]) => {
        const stmt = () => sqlite.prepare(sql);
        return {
          first: async (col?: string) => {
            const row = stmt().get(...(args as never[])) as Record<string, unknown> | undefined;
            return row ? (col ? row[col] : row) : null;
          },
          run: async () => ({ meta: { changes: Number(stmt().run(...(args as never[])).changes) } }),
        };
      },
    }),
  };
  return { db: db as unknown as D1Database, sqlite };
}
