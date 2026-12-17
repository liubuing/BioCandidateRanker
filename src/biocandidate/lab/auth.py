"""Access control for the workbench when other machines can reach it.

On ``127.0.0.1`` the person at the keyboard is the owner and nothing changes.
Bound to a LAN address, the server has no way to tell who is asking, so every
request must carry a session opened with one of two keys:

* ``owner`` — everything, including governance actions (changing a lane,
  re-training the working model, exporting);
* ``lab`` — upload, read feedback, and browse records.

Keys are generated once into ``keys.json`` under the laboratory root and
printed as login links at start-up. A login link carries the key in the URL
fragment, which a browser never sends to the server; the login page posts it
once and receives an ``HttpOnly`` ``SameSite=Strict`` cookie.

Two further checks do not depend on the keys. A ``Host`` header that is not a
loopback name, one of this machine's own addresses, or an explicitly allowed
name is refused (this blocks DNS rebinding against a localhost server), and a
state-changing request whose ``Origin`` is not the page's own origin is
refused.

Sessions live in memory: restarting the server logs everyone out.

中文：工作台可被局域网访问时的访问控制。仅绑定本机时，操作者即 owner，一切照旧；
绑定局域网地址后，每个请求都要带由 owner 或 lab 钥匙开启的会话。钥匙首次启动时
生成到实验室根目录的 keys.json，并以登录链接打印（钥匙放在浏览器不会发给服务器的
URL 片段里）。此外校验 Host 头（防 DNS 重绑定）与写请求的 Origin。
"""

from __future__ import annotations

import hmac
import json
import os
import re
import secrets
import socket
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

ROLES = ("owner", "lab")
ROLE_LABELS = {"owner": "负责人（全部权限）", "lab": "实验员（上传、查看反馈）"}
LOOPBACK_NAMES = frozenset({"127.0.0.1", "localhost", "::1", "[::1]"})
COOKIE_NAME = "bcr_session"
SESSION_SECONDS = 12 * 3600
_KEY_FILE = "keys.json"


class AccessError(ValueError):
    """A request that must be refused before it reaches any handler.

    中文：必须在到达任何处理函数之前拒绝的请求。
    """


def _now() -> float:
    return time.time()


def local_addresses() -> list[str]:
    """IPv4 addresses this machine answers on, without sending a packet.

    中文：本机的 IPv4 地址；不发送任何数据包。
    """
    found: list[str] = []
    try:
        for name in socket.gethostbyname_ex(socket.gethostname())[2]:
            if name not in found:
                found.append(name)
    except OSError:
        pass
    probe = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    try:
        probe.connect(("10.255.255.255", 1))  # UDP connect only picks a route
        address = probe.getsockname()[0]
        if address not in found:
            found.append(address)
    except OSError:
        pass
    finally:
        probe.close()
    return [address for address in found if not address.startswith("127.")]


def split_host(header: str | None) -> str:
    """Return the host part of a ``Host`` header, without the port.

    中文：返回 Host 头里的主机名部分（去掉端口）。
    """
    text = str(header or "").strip().lower()
    if text.startswith("["):
        return text[1:text.index("]")] if "]" in text else text
    return text.rsplit(":", 1)[0] if ":" in text else text


def parse_cookies(header: str | None) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in str(header or "").split(";"):
        if "=" in part:
            name, _, value = part.partition("=")
            out[name.strip()] = value.strip()
    return out


class AccessControl:
    """Keys, sessions, and the host and origin checks for one server.

    中文：一台服务器的钥匙、会话以及 Host 与 Origin 校验。
    """

    def __init__(self, keys: dict[str, str], *, lan: bool, allowed_hosts: Iterable[str] = (),
                 session_seconds: int = SESSION_SECONDS) -> None:
        # Keys only matter when the server can be reached from other machines;
        # a loopback-bound server needs none.
        missing = [role for role in ROLES if not keys.get(role)]
        if missing and lan:
            raise AccessError(f"keys are missing for roles: {missing}")
        self._keys = dict(keys)
        self.lan = lan
        self.allowed_hosts = set(LOOPBACK_NAMES) | {str(host).lower() for host in allowed_hosts}
        if lan:
            self.allowed_hosts |= set(local_addresses())
        self._sessions: dict[str, tuple[str, float]] = {}
        self._session_seconds = session_seconds
        self._lock = threading.Lock()

    @classmethod
    def create(cls, root: Path | str, *, lan: bool, extra_hosts: Iterable[str] = (),
               session_seconds: int = SESSION_SECONDS) -> "AccessControl":
        """Load the keys under ``root``, generating them the first time.

        中文：读取 root 下的钥匙，首次使用时生成。
        """
        directory = Path(root)
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / _KEY_FILE
        if path.is_file():
            try:
                keys = json.loads(path.read_text(encoding="utf-8"))
            except json.JSONDecodeError as error:
                raise AccessError(f"{path} is not valid JSON; repair it or remove it to "
                                  "generate new keys") from error
        else:
            keys = {"created_on": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    **{role: secrets.token_urlsafe(24) for role in ROLES}}
            body = (json.dumps(keys, indent=2) + "\n").encode("utf-8")
            try:
                descriptor = os.open(str(path), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            except FileExistsError:
                keys = json.loads(path.read_text(encoding="utf-8"))
            else:
                with os.fdopen(descriptor, "wb") as handle:
                    handle.write(body)
        return cls(keys, lan=lan, allowed_hosts=extra_hosts, session_seconds=session_seconds)

    # --- keys and sessions ---------------------------------------------------

    def login(self, key: str) -> str | None:
        """Return the role a key opens, or ``None``; constant-time on the keys.

        中文：返回钥匙对应的角色；不匹配返回 None。比较不因钥匙不同而耗时不同。
        """
        offered = str(key or "").strip()
        # compare_digest refuses non-ASCII text, and a pasted key may hold any character
        if not offered or not offered.isascii():
            return None
        for role in ROLES:
            if hmac.compare_digest(offered, self._keys.get(role) or ""):
                return role
        return None

    def open_session(self, role: str) -> str:
        if role not in ROLES:
            raise AccessError(f"unknown role {role!r}")
        token = secrets.token_urlsafe(32)
        with self._lock:
            now = _now()
            for stale in [name for name, (_, expiry) in self._sessions.items() if expiry < now]:
                self._sessions.pop(stale, None)
            self._sessions[token] = (role, now + self._session_seconds)
        return token

    def cookie(self, token: str) -> str:
        return (f"{COOKIE_NAME}={token}; HttpOnly; SameSite=Strict; Path=/; "
                f"Max-Age={self._session_seconds}")

    def clear_cookie(self) -> str:
        """A header value that expires the session cookie in the browser.

        中文：让浏览器里的会话 cookie 立即过期的响应头。
        """
        return f"{COOKIE_NAME}=; HttpOnly; SameSite=Strict; Path=/; Max-Age=0"

    def role(self, headers: dict[str, str]) -> str | None:
        """Role of the request: the owner on loopback, else a session or key.

        中文：请求的角色：本机访问即 owner；否则来自会话 cookie 或 Bearer 钥匙。
        """
        if not self.lan:
            return "owner"
        authorization = str(headers.get("Authorization") or "")
        if authorization.lower().startswith("bearer "):
            return self.login(authorization[7:])
        token = parse_cookies(headers.get("Cookie")).get(COOKIE_NAME)
        if not token:
            return None
        with self._lock:
            session = self._sessions.get(token)
        if session is None or session[1] < _now():
            with self._lock:
                self._sessions.pop(token, None)
            return None
        return session[0]

    def logout(self, headers: dict[str, str]) -> None:
        token = parse_cookies(headers.get("Cookie")).get(COOKIE_NAME)
        if token:
            with self._lock:
                self._sessions.pop(token, None)

    # --- request checks ------------------------------------------------------

    def check_host(self, header: str | None) -> None:
        host = split_host(header)
        if not host or host not in self.allowed_hosts:
            raise AccessError(f"Host '{header}' is not allowed")

    def check_origin(self, origin: str | None, host_header: str | None) -> None:
        """Refuse a cross-origin state-changing request.

        A request without an ``Origin`` (curl, a script) is not a browser and
        cannot be a forged one. The literal ``null`` origin comes from sandboxed
        pages and local files, never from these pages, so it is refused too.

        中文：拒绝跨源的写请求。不带 Origin 的请求来自脚本而不是浏览器，不可能是伪造；
        字面量 null（来自沙箱页面或本地文件）不是本站页面会发出的，同样拒绝。
        """
        if not origin:
            return
        match = re.match(r"^[a-z][a-z0-9+.-]*://([^/]+)", str(origin).lower())
        if match is None:
            raise AccessError(f"Origin '{origin}' cannot be read")
        if split_host(match.group(1)) != split_host(host_header):
            raise AccessError(f"Origin '{origin}' does not match Host '{host_header}'")

    def login_urls(self, port: int, scheme: str = "http") -> dict[str, list[str]]:
        """For each role, one login link per address this machine answers on.

        中文：每个角色一组登录链接（钥匙在片段中），本机每个地址一条。
        """
        if not self.lan:
            return {}
        addresses = self._lan_addresses()
        return {
            role: [f"{scheme}://{host}:{port}/login#k={self._keys[role]}" for host in addresses]
            for role in ROLES
        }

    def _lan_addresses(self) -> list[str]:
        """This machine's non-loopback IPv4 addresses, loopback if it has none.

        中文：本机的非回环 IPv4 地址；没有时退回回环地址。
        """
        found = [host for host in self.allowed_hosts
                 if host not in LOOPBACK_NAMES and _is_ipv4(host)]
        return found or ["127.0.0.1"]


def _is_ipv4(text: str) -> bool:
    parts = text.split(".")
    return len(parts) == 4 and all(part.isascii() and part.isdigit() for part in parts)
