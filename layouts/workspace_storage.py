"""Separate public inputs from a browser session's private files."""

import os
from pathlib import Path
import re
import secrets
import tempfile

from flask import has_request_context, session


REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_ROOT = Path(os.environ.get("SV_EVIZ_DATA_DIR", REPO_ROOT / "uploaded_files")).resolve()
PRIVATE_ROOT = DATA_ROOT / ".sessions"
SESSION_ID = "workspace_id"


def configure_workspace_sessions(server):
    key = os.environ.get("SV_EVIZ_SECRET_KEY")
    if not key:
        PRIVATE_ROOT.mkdir(mode=0o700, parents=True, exist_ok=True)
        key_path = PRIVATE_ROOT / "session.key"
        if not key_path.exists():
            with tempfile.NamedTemporaryFile(dir=PRIVATE_ROOT) as temporary:
                temporary.write(secrets.token_bytes(32))
                temporary.flush()
                try:
                    os.link(temporary.name, key_path)
                except FileExistsError:
                    pass
        key = key_path.read_bytes()

    server.config.update(SECRET_KEY=key, SESSION_COOKIE_HTTPONLY=True, SESSION_COOKIE_SAMESITE="Lax")

    @server.before_request
    def initialize_workspace():
        if not session.get(SESSION_ID):
            session[SESSION_ID] = secrets.token_hex(24)


def session_path(path):
    """Return the request's private path, or the CLI workspace outside HTTP."""
    if not has_request_context():
        return os.fspath(path)
    workspace_id = session.get(SESSION_ID, "")
    if not re.fullmatch(r"[a-f0-9]{48}", workspace_id):
        raise RuntimeError("Missing workspace session.")
    relative = Path(path).absolute().relative_to(DATA_ROOT)
    return str(PRIVATE_ROOT / workspace_id / relative)


def is_under(path, root):
    if not isinstance(path, (str, os.PathLike)) or not path:
        return False
    try:
        resolved_path = Path(path).resolve()
        resolved_root = Path(root).resolve()
        return resolved_path != resolved_root and resolved_root in resolved_path.parents
    except (ValueError, OSError, RuntimeError):
        return False


def owned_file(path, root):
    """Resolve an existing file from the correct private tool workspace."""
    if not is_under(path, session_path(root)):
        return None
    resolved = Path(path).resolve()
    return str(resolved) if resolved.is_file() else None


def univar_path():
    configured = DATA_ROOT / "univar.vcf"
    return str(configured if configured.is_file() else REPO_ROOT / "uploaded_files" / "univar.vcf")
