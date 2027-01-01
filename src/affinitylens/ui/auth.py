"""Small local sign-in for the demo app: accounts in a SQLite file, scrypt-hashed passwords.

This is a convenience layer for a local demo, not a hosted-grade identity system (no rate limits,
no e-mail verification, no password reset). A shared demo account is created on first use.
"""

from __future__ import annotations

import contextlib
import hashlib
import hmac
import os
import re
import sqlite3
from pathlib import Path

from affinitylens.discovery.sources import ROOT

DB = ROOT / "runs" / "app" / "users.db"
DEMO_EMAIL, DEMO_PASSWORD, DEMO_NAME = "demo@affinitylens.app", "demo-affinitylens", "Demo user"
_EMAIL = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")


def _connect(path: Path | None = None) -> sqlite3.Connection:
    p = path or DB
    p.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(p)
    con.execute(
        "CREATE TABLE IF NOT EXISTS users (email TEXT PRIMARY KEY, name TEXT, salt BLOB, hash BLOB)"
    )
    return con


def _hash(password: str, salt: bytes) -> bytes:
    return hashlib.scrypt(password.encode(), salt=salt, n=2**14, r=8, p=1, dklen=32)


def sign_up(email: str, name: str, password: str, path: Path | None = None) -> str:
    """Create an account; returns the display name. Raises ValueError with a plain message."""
    email = email.strip().lower()
    if not _EMAIL.match(email):
        raise ValueError("Enter a valid e-mail address.")
    if len(password) < 8:
        raise ValueError("Use a password of at least 8 characters.")
    salt = os.urandom(16)
    con = _connect(path)
    try:
        con.execute(
            "INSERT INTO users VALUES (?,?,?,?)",
            (email, name.strip() or email.split("@")[0], salt, _hash(password, salt)),
        )
        con.commit()
    except sqlite3.IntegrityError:
        raise ValueError("An account with this e-mail already exists.") from None
    finally:
        con.close()
    return name.strip() or email.split("@")[0]


def sign_in(email: str, password: str, path: Path | None = None) -> str | None:
    """Display name if the e-mail and password match, else ``None``."""
    con = _connect(path)
    try:
        row = con.execute(
            "SELECT name, salt, hash FROM users WHERE email=?", (email.strip().lower(),)
        ).fetchone()
    finally:
        con.close()
    if row is None:
        _hash(password, b"\0" * 16)  # keep timing similar whether or not the account exists
        return None
    return row[0] if hmac.compare_digest(_hash(password, row[1]), row[2]) else None


def ensure_demo(path: Path | None = None) -> None:
    if sign_in(DEMO_EMAIL, DEMO_PASSWORD, path) is None:
        with contextlib.suppress(ValueError):  # exists with another password: leave it alone
            sign_up(DEMO_EMAIL, DEMO_NAME, DEMO_PASSWORD, path)
