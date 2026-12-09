"""Who may use a running server: whoever holds its access token.

The server binds to 127.0.0.1, which every account on the machine can reach, and the
builder writes — it queues runs, switches the registry the whole app points at, edits
the library.  A token per user, kept in a file only that user can read, makes
"localhost" mean "this user" on a shared workstation (docs/gui/00_overview.md).

A browser presents it once as `?token=…` (the URL the server prints at start-up); the
server answers with a cookie and a redirect that drops it from the address bar.  Scripts
send the `X-Mofsbu-Token` header instead.
"""
from __future__ import annotations

import hmac
import os
import secrets
from pathlib import Path

from fastapi import FastAPI, Request
from fastapi.responses import HTMLResponse, JSONResponse, RedirectResponse

TOKEN_ENV = "MOFSBU_UI_TOKEN"
HEADER = "x-mofsbu-token"
QUERY = "token"


def token_file() -> Path:
    base = os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config"
    return Path(base) / "mofsbu" / "ui-token"


def cookie_name(port: int | None) -> str:
    """Per port, because a browser scopes cookies by host and ignores the port."""
    return f"mofsbu_token_{port}" if port else "mofsbu_token"


def load_or_create_token(path: Path | None = None) -> str:
    """This user's token: `MOFSBU_UI_TOKEN`, else the token file, created 0600 if absent.

    Kept across restarts so a browser's cookie stays valid; delete the file to revoke.
    """
    explicit = os.environ.get(TOKEN_ENV, "").strip()
    if explicit:
        return explicit
    p = Path(path or token_file())
    try:
        token = p.read_text(encoding="utf-8").strip()
    except FileNotFoundError:
        token = ""
    if token:
        os.chmod(p, 0o600)
        return token
    p.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    token = secrets.token_urlsafe(24)
    fd = os.open(p, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.write(token + "\n")
    return token


def _matches(given: str | None, token: str) -> bool:
    return bool(given) and hmac.compare_digest(given.encode(), token.encode())


_REFUSED_HTML = """<!doctype html><meta charset="utf-8"><title>mofsbu — access token needed</title>
<body style="font-family:system-ui,sans-serif;max-width:40em;margin:3em auto;line-height:1.5">
<h1 style="font-size:1.3em">This MolCluster server needs its access token</h1>
<p>Open the address the server printed when it started — it ends in <code>?token=…</code>.
After that this browser remembers it.</p>
<p>The token is in <code>~/.config/mofsbu/ui-token</code> of the account that started the
server. If this is not your server, you are on someone else's port: start your own.</p>
</body>"""


def install(app: FastAPI, token: str, cookie: str) -> None:
    """Refuse every request that does not carry `token` (cookie, header or query)."""

    @app.middleware("http")
    async def require_token(request: Request, call_next):
        if _matches(request.query_params.get(QUERY), token):
            target = request.url.remove_query_params(QUERY)
            response = RedirectResponse(
                target.path + (f"?{target.query}" if target.query else ""), status_code=303)
            response.set_cookie(cookie, token, httponly=True, samesite="strict",
                                max_age=365 * 24 * 3600, path="/")
            return response
        if (_matches(request.cookies.get(cookie), token)
                or _matches(request.headers.get(HEADER), token)):
            return await call_next(request)
        if "text/html" in request.headers.get("accept", ""):
            return HTMLResponse(_REFUSED_HTML, status_code=403)
        return JSONResponse({"detail": "access token required: open the URL the server "
                                       "printed at start-up, or send X-Mofsbu-Token"},
                            status_code=403)
