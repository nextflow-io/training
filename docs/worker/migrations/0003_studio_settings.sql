-- Where a learner launches training Studios: non-secret IDs and names only. Platform tokens are never stored.
CREATE TABLE studio_settings (
    account_id INTEGER PRIMARY KEY REFERENCES accounts(id),
    settings TEXT NOT NULL,
    updated_at TEXT NOT NULL
);
