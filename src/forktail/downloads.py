"""Data that Forktail fetches from public servers, and where they are kept.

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
import functools
import hashlib
import json
import re
import ssl
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import Request, urlopen
from xml.etree import ElementTree

import certifi
import rasterio
from rasterio.errors import RasterioError

from forktail.standard_case import CaseError, checksum, new_folder

RECORD = "record.json"
TRIES = 4           # of a request, where the server may answer later
WAIT = 1            # s before the second try, twice as long before each next
TIMEOUT = 60        # s
# s without a byte from the server before GDAL gives a request up; it makes up
# to four of them in one try to read a raster
SILENT = 20
BUSY = (408, 429, 500, 502, 503, 504)       # answers that may change


class DownloadError(Exception):
    """Data that cannot be fetched, or not used; the message says why."""


class NotThereError(DownloadError):
    """A file that a server does not have."""


class RefusedError(DownloadError):
    """A request that a server turns down, as it does where it does not know
    who asks."""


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
    folder, request = _place(cache, product, request)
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


def is_kept(cache, product, request):
    """Whether ``cache`` has a folder for the request."""
    return _place(cache, product, request)[0].exists()


def server_said(cache, product, request):
    """What the server said of the files that ``cache`` has for the request,
    {} if no record says so. The files are not looked at; ``kept`` does that.
    """
    record = _place(cache, product, request)[0] / RECORD
    try:
        return json.loads(record.read_text(encoding="utf-8"))["server"]
    except (OSError, ValueError, KeyError):
        return {}


def _place(cache, product, request):
    """The folder of a request, and the request as its record has it."""
    request = json.loads(json.dumps({"product": product, **request}))
    key = hashlib.sha256(json.dumps(request, sort_keys=True).encode())
    return Path(cache) / f"{product}-{key.hexdigest()[:16]}", request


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


def fetched(address, whole=None, token=None, tries=TRIES):
    """What a server sends for an address, as bytes; what is not
    ``whole(headers, content)`` is asked for again. ``token`` tells the server
    who asks. It is in no message, and it does not go along to another server
    that this one may point to."""
    return _ask(address, "GET", whole, token, tries)[1]


def bucket_file(address):
    """A file in a storage bucket of Amazon, as bytes, and what the bucket
    says about it: its size, its md5 and when it was changed.

    The bucket gives the md5 of a file that was put there in one part as its
    ETag; content that does not have it is asked for again. A file that was
    put there in several parts has another kind of ETag, with a dash in it.
    Of such a file only the size is sure, which the answer names."""
    def whole(said, content):
        md5 = said.get("ETag", "").strip('"')
        return "-" in md5 or md5 == hashlib.md5(content).hexdigest()
    said, content = _ask(address, "GET", whole)
    changed = said.get("Last-Modified")
    return content, {
        "bytes": len(content), "md5": hashlib.md5(content).hexdigest(),
        "changed": changed and parsedate_to_datetime(changed).isoformat()}


def bucket_list(address, prefix):
    """The files in a storage bucket of Amazon whose names begin with
    ``prefix``, in the order of the names, and what the bucket says about
    each: its size, its ETag and when it was changed."""
    address = f"{address}?list-type=2&prefix={quote(prefix)}"
    try:
        answer = ElementTree.fromstring(fetched(address))
        whole = answer.findtext("{*}IsTruncated")
        files = {item.findtext("{*}Key"): {
            "bytes": int(item.findtext("{*}Size")),
            "etag": item.findtext("{*}ETag").strip('"'),
            "changed": datetime.fromisoformat(
                item.findtext("{*}LastModified")).isoformat()}
                 for item in answer.iterfind("{*}Contents")}
    except (ElementTree.ParseError, AttributeError, TypeError,
            ValueError) as exc:
        raise DownloadError(f"{address}: the answer is no list of files"
                            ) from exc
    if whole is None:
        raise DownloadError(f"{address}: the answer is no list of files")
    if whole != "false":
        raise DownloadError(f"{address}: the bucket names only a part of its "
                            "files")
    return files


def raster(address, read):
    """What ``read`` returns for a raster on a server. It is given the open
    raster, and only the parts of the file that it reads are sent.

    ``read`` raises a DownloadError for a raster that it cannot take. A
    server that stops sending is asked again. GDAL looks for no other files
    beside this one and asks a busy server again. Where nothing comes it would
    wait without end, so it gives up after a while; and it keeps nothing of
    what came in its memory, or the next try would get the same half again.
    """
    name = address.partition("?")[0]
    with rasterio.Env(
            GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
            CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
            CPL_VSIL_CURL_NON_CACHED=f"/vsicurl/{name}",
            GDAL_HTTP_MAX_RETRY=str(TRIES - 1), GDAL_HTTP_RETRY_DELAY="1",
            GDAL_HTTP_CONNECTTIMEOUT=str(SILENT),
            GDAL_HTTP_LOW_SPEED_TIME=str(SILENT),
            GDAL_HTTP_LOW_SPEED_LIMIT="1"):         # bytes per second
        for _ in range(TRIES):
            begun = time.monotonic()
            try:
                with rasterio.open(f"/vsicurl/{address}") as src:
                    return read(src)
            except (RasterioError, DownloadError) as exc:
                said = exc
            # where GDAL gave up it does not always say so: a raster without
            # its head looks like one of another layout
            if time.monotonic() - begun < SILENT:
                raise DownloadError(f"{name}: {said}") from said
    raise DownloadError(
        f"{name}: the server does not answer, or stops half way, in {TRIES} "
        f"tries of {SILENT} s or more; the last: {said}")


@functools.cache
def _authorities():
    context = ssl.create_default_context()
    # Python on a Mac may have no list of authorities; rasterio takes this
    context.load_verify_locations(certifi.where())
    return context


def _without(token, content):
    """The bytes of an answer without the token, which a server may repeat."""
    return content if token is None else content.replace(token.encode(),
                                                         b"...")


def _words(answer, token):
    """What a server says for itself of a request that it does not serve. It
    may repeat what it was sent, so nothing as long as a token goes on."""
    try:
        text = _without(token, answer.read()).decode("utf-8", "replace")
    except (OSError, HTTPException):
        return ""
    text = " ".join(re.sub(r"[\w.~+/=-]{40,}", "...", text).split())
    return f": {text[:200]}" if text and not text.startswith("<") else ""


def _request(address, method, token):
    """A new request; where there is a proxy, urllib changes the one it gets.
    The token is in a header that urllib does not take along to the address
    that an answer points to."""
    request = Request(address, method=method)
    if token is not None:
        request.add_unredirected_header("Authorization", f"Bearer {token}")
    return request


def _ask(address, method, whole=None, token=None, tries=TRIES):
    """The headers and the content of a server's answer. One that is busy,
    cannot be reached, breaks off or sends nothing is asked again, and so is
    one that is not ``whole(headers, content)``; what it does not have is not
    asked for twice."""
    for number in range(tries):
        if number:
            time.sleep(WAIT * 2 ** (number - 1))
        try:
            with urlopen(_request(address, method, token), timeout=TIMEOUT,
                         context=_authorities()) as answer:
                said = answer.headers
                content = _without(token, answer.read())
            if method == "GET" and not content:
                reason = "the answer is empty"
            elif whole is not None and not whole(said, content):
                reason = "what came is not what the server says of the file"
            else:
                return said, content
        except HTTPError as exc:
            words = "" if token is None else _words(exc, token)
            exc.close()
            reason = f"{exc.code} {exc.reason}{words}"
            if exc.code == 404:
                raise NotThereError(f"{address}: {reason}") from exc
            if exc.code in (401, 403):
                raise RefusedError(f"{address}: {reason}") from exc
            if exc.code not in BUSY:
                break
        except (OSError, HTTPException) as exc:     # URLError is an OSError
            reason = getattr(exc, "reason", None) or exc
    raise DownloadError(f"{address}: {reason}")
