-- Accounts are keyed by email, so a Seqera login and an email link for the same address share one.
-- `progress` held no data when this replaced it.
DROP TABLE progress;

CREATE TABLE accounts (
    id INTEGER PRIMARY KEY,
    email TEXT NOT NULL UNIQUE,
    platform_sub TEXT UNIQUE,
    state TEXT,
    updated_at TEXT NOT NULL
);

CREATE TABLE login_tokens (
    hash TEXT PRIMARY KEY,
    email TEXT NOT NULL,
    back TEXT NOT NULL,
    created_at INTEGER NOT NULL
);
CREATE INDEX login_tokens_email ON login_tokens (email, created_at);
