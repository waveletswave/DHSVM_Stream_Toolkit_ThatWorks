"""Data that casewright fetches from public servers, and where they are kept.

What a request brings is kept in a folder of its own under the cache folder
of the configuration (case.cache_dir), so it is fetched once: a later build
with the same request reads that folder and needs no network. The name of the
folder is made from the whole request, and its record.json holds

    request   the product and every parameter of the request
    fetched   when, in UTC
    server    what the server said about its files: size, checksum, version
    files     the files of the folder, with their sha256

A folder is there complete or not at all. It is never changed and never
fetched again by itself, although the server may have other data by then: a
case that is built again shall come out the same. To fetch anew, delete it.
"""

import base64
import hashlib
import json
import ssl
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import certifi

from casewright.standard_case import CaseError, checksum, new_folder

RECORD = "record.json"
TRIES = 4           # of a request, where the server may answer later
WAIT = 1            # s before the second try, twice as long before each next
TIMEOUT = 60        # s
BUSY = (408, 429, 500, 502, 503, 504)       # answers that may change


class DownloadError(Exception):
    """Data that cannot be fetched, or not used; the message says why."""


@dataclass(frozen=True)
class Kept:
    """What a request brought."""

    folder: Path
    record: dict

    @property
    def day(self):
        """The day it was fetched, UTC, as text such as 2026-12-27."""
        return self.record["fetched"][:10]


def kept(cache, product, request, fetch):
    """The folder in ``cache`` with what ``request`` asks of ``product``.

    ``request`` holds every parameter, as JSON can hold them. If the folder is
    not there, ``fetch(folder)`` is called to write the files into it; it
    returns what the server said about its own.
    """
    request = json.loads(json.dumps({"product": product, **request}))
    key = hashlib.sha256(json.dumps(request, sort_keys=True).encode())
    folder = Path(cache) / f"{product}-{key.hexdigest()[:16]}"
    if not folder.exists():
        try:
            with new_folder(folder) as draft:
                record = {"request": request,
                          "fetched": datetime.now(timezone.utc).isoformat(
                              timespec="seconds"),
                          "server": fetch(draft)}
                record["files"] = {path.name: checksum(path)
                                   for path in sorted(draft.iterdir())}
                (draft / RECORD).write_text(
                    json.dumps(record, indent=2, ensure_ascii=False) + "\n",
                    encoding="utf-8")
        except (OSError, CaseError) as exc:
            if not folder.exists():     # else another build was first
                raise DownloadError(f"{folder}: cannot be written: {exc}") \
                    from exc
    return Kept(folder, _record(folder, request))


def _record(folder, request):
    """The record of a folder that is as it was when it was fetched."""
    again = f"; delete the folder {folder} to fetch it again"
    try:
        record = json.loads((folder / RECORD).read_text(encoding="utf-8"))
        files, asked = record["files"], record["request"]
    except (OSError, ValueError, KeyError) as exc:
        raise DownloadError(f"{folder / RECORD}: cannot be read: {exc}"
                            + again) from exc
    if asked != request:
        raise DownloadError(f"{folder}: holds another request than that of "
                            "its name" + again)
    for name, sha256 in files.items():
        path = folder / name
        if not path.is_file() or checksum(path) != sha256:
            raise DownloadError(f"{path} changed since it was fetched on "
                                f"{record['fetched'][:10]}" + again)
    return record


def about(address):
    """What a server says about a file without sending it: its size, its md5
    and its version ("" where it names none), and when it was changed."""
    said, _ = _ask(address, "HEAD")
    sums = dict(part.strip().split("=", 1) for line
                in said.get_all("x-goog-hash", []) for part in line.split(","))
    changed = said.get("Last-Modified")
    return {
        "bytes": int(said.get("Content-Length", 0)),
        "md5": base64.b64decode(sums.get("md5", "")).hex(),
        "generation": said.get("x-goog-generation", ""),
        "changed": changed and parsedate_to_datetime(changed).isoformat()}


def fetched(address):
    """What a server sends for an address, as bytes."""
    return _ask(address, "GET")[1]


def _ask(address, method):
    """The headers and the content of a server's answer. One that is busy,
    cannot be reached, breaks off or sends nothing is asked again; what it
    does not have is not asked for twice."""
    context = ssl.create_default_context()
    # Python on a Mac may have no list of authorities; rasterio takes this
    context.load_verify_locations(certifi.where())
    for number in range(TRIES):
        if number:
            time.sleep(WAIT * 2 ** (number - 1))
        try:
            with urlopen(Request(address, method=method), timeout=TIMEOUT,
                         context=context) as answer:
                said, content = answer.headers, answer.read()
            if content or method == "HEAD":
                return said, content
            reason = "the answer is empty"
        except HTTPError as exc:
            exc.close()
            reason = f"{exc.code} {exc.reason}"
            if exc.code not in BUSY:
                break
        except (OSError, HTTPException) as exc:     # URLError is an OSError
            reason = getattr(exc, "reason", None) or exc
    raise DownloadError(f"{address}: {reason}")
