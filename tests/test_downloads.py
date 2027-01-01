"""Downloads: fetched once, kept with their record, refused when they changed.

The servers of these tests run on this computer; no test needs a network.
"""

import base64
import hashlib
import json
import socket
import threading
from datetime import datetime, timezone
from email.utils import formatdate
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit
from xml.sax.saxutils import escape

import numpy as np
import pytest
import rasterio
from rasterio.windows import Window

from forktail import downloads
from forktail.downloads import (DownloadError, NotThereError, RefusedError,
                                about, bucket_file, bucket_list, fetched,
                                is_kept, kept, raster, server_said)

REQUEST = {"address": "https://example.org/", "layers": ["a", "b"],
           "rows": [3, 9], "columns": [4, 5]}


class Server:
    """Serves the files of a folder as a storage bucket of Google does: parts
    of a file on request, its checksum and its version in the headers, and a
    version by number only while the file has it. It also lists its files as a
    bucket of Amazon does."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.asked = []         # (method, path) of every request
        self.busy = 0           # so many answers say 503 before the next
        self.empty = 0          # so many say 200 and have nothing in them
        self.cut = 0            # so many answers break off half way
        self.parts = 0          # requests for a part of a file so far
        self.silent = ()        # those of them that get no answer, from 1 on
        self.closed = threading.Event()
        server = self

        class Handler(BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"
            disable_nagle_algorithm = True      # 40 ms for each answer

            def do_HEAD(self):
                server.answer(self, body=False)

            def do_GET(self):
                server.answer(self, body=True)

            def log_message(self, *args):
                pass
        self.http = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.http.daemon_threads = True

    @property
    def address(self):
        return f"http://127.0.0.1:{self.http.server_port}/"

    def __enter__(self):
        threading.Thread(target=self.http.serve_forever, args=(0.01,),
                         daemon=True).start()
        return self

    def __exit__(self, *exc):
        self.closed.set()
        self.http.shutdown()
        self.http.server_close()

    def answer(self, request, body):
        self.asked.append((request.command, request.path))
        self.parts += "Range" in request.headers
        if "Range" in request.headers and self.parts in self.silent:
            self.closed.wait(30)        # then it hangs up, without a word
            request.close_connection = True
            return
        if self.busy:
            self.busy -= 1
            status, headers, content = 503, {}, b""
        elif self.empty:
            self.empty -= 1
            status, headers, content = 200, {}, b""
        else:
            status, headers, content = self.found(urlsplit(request.path),
                                                  request.headers)
        request.send_response(status)
        for name, value in headers.items():
            request.send_header(name, value)
        request.send_header("Content-Length", str(len(content)))
        request.end_headers()
        if body and content and self.cut:   # the line goes dead half way
            self.cut -= 1
            content = content[:len(content) // 2]
            request.close_connection = True
        if body:
            request.wfile.write(content)

    def found(self, address, asked):
        """Status, headers and content for an address."""
        if "list-type" in parse_qs(address.query):
            return 200, {}, self.listed(**parse_qs(address.query))
        path = self.folder / address.path.lstrip("/")
        if not path.is_file():
            return 404, {}, b""
        content = path.read_bytes()
        version = str(path.stat().st_mtime_ns)
        if parse_qs(address.query).get("generation", [version]) != [version]:
            return 404, {}, b""
        md5 = base64.b64encode(hashlib.md5(content).digest()).decode()
        headers = {
            "ETag": f'"{hashlib.md5(content).hexdigest()}"',
            "Accept-Ranges": "bytes",
            "Last-Modified": formatdate(path.stat().st_mtime, usegmt=True),
            "x-goog-generation": version,
            "x-goog-hash": f"crc32c=AAAAAA==,md5={md5}"}
        if "Range" not in asked:
            return 200, headers, content
        first, _, last = asked["Range"].partition("=")[2].partition("-")
        size = len(content)
        last = min(int(last or size), size - 1)
        headers["Content-Range"] = f"bytes {first}-{last}/{size}"
        return 206, headers, content[int(first):last + 1]

    def listed(self, prefix, more="false", **_):
        """The names that begin with a prefix, in their order."""
        items = []
        for path in sorted(self.folder.rglob("*")):
            name = path.relative_to(self.folder).as_posix()
            if path.is_file() and name.startswith(prefix[0]):
                when = datetime.fromtimestamp(int(path.stat().st_mtime),
                                              timezone.utc)
                md5 = hashlib.md5(path.read_bytes()).hexdigest()
                items.append(
                    f"<Contents><Key>{escape(name)}</Key><LastModified>"
                    f"{when:%Y-%m-%dT%H:%M:%S}.000Z</LastModified><ETag>"
                    f"&quot;{md5}&quot;</ETag><Size>{path.stat().st_size}"
                    "</Size><StorageClass>STANDARD</StorageClass></Contents>")
        return ('<?xml version="1.0" encoding="UTF-8"?>\n<ListBucketResult '
                'xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><Name>b'
                f"</Name><IsTruncated>{more}</IsTruncated>{''.join(items)}"
                "</ListBucketResult>").encode()


@pytest.fixture(autouse=True)
def no_waiting(monkeypatch):
    monkeypatch.setattr(downloads, "WAIT", 0)


def writes(calls, text="7"):
    """What a download does here: it writes one file and says what the
    server said."""
    def fetch(folder):
        calls.append(folder)
        (folder / "data.txt").write_text(text)
        return {"a.tif": {"md5": "0" * 32}}
    return fetch


# ----------------------------- the cache -------------------------------
def test_a_request_is_fetched_once(tmp_path):
    calls = []
    before = datetime.now(timezone.utc).replace(microsecond=0)
    first = kept(tmp_path / "cache", "soil", REQUEST, writes(calls))
    assert len(calls) == 1
    assert (first.folder / "data.txt").read_text() == "7"
    assert first.folder.parent == tmp_path / "cache"
    record = json.loads((first.folder / "record.json").read_text())
    assert record == first.record
    # the whole request, the time, what the server said and what is kept
    assert record["request"] == {"product": "soil", **REQUEST}
    fetched = datetime.fromisoformat(record["fetched"])
    assert before <= fetched <= datetime.now(timezone.utc)
    assert first.day == record["fetched"][:10]
    assert record["server"] == {"a.tif": {"md5": "0" * 32}}
    assert record["files"] == {
        "data.txt": hashlib.sha256(b"7").hexdigest()}
    again = kept(tmp_path / "cache", "soil", dict(reversed(REQUEST.items())),
                 writes(calls, "8"))
    assert len(calls) == 1
    assert (again.folder, again.record) == (first.folder, first.record)


@pytest.mark.parametrize("change", [
    {"address": "https://example.org/other/"}, {"layers": ["a"]},
    {"layers": ["b", "a"]}, {"rows": [3, 8]}, {"rows": [2, 9]},
    {"columns": [4, 6]}, {"version": "2"}])
def test_every_part_of_a_request_counts(change, tmp_path):
    calls = []
    first = kept(tmp_path, "soil", REQUEST, writes(calls))
    other = kept(tmp_path, "soil", {**REQUEST, **change}, writes(calls))
    assert len(calls) == 2 and other.folder != first.folder
    assert other.record["request"] == {"product": "soil", **REQUEST,
                                       **change}
    assert is_kept(tmp_path, "soil", dict(reversed(REQUEST.items())))
    assert not is_kept(tmp_path, "land", REQUEST)
    kept(tmp_path, "land", REQUEST, writes(calls))
    assert len(calls) == 3


def test_a_download_that_fails_leaves_nothing(tmp_path):
    def broken(folder):
        (folder / "data.txt").write_text("half")
        raise DownloadError("the line went dead")
    cache = tmp_path / "cache"
    with pytest.raises(DownloadError, match="the line went dead"):
        kept(cache, "soil", REQUEST, broken)
    assert list(cache.iterdir()) == []
    calls = []
    kept(cache, "soil", REQUEST, writes(calls))
    assert len(calls) == 1


def test_another_build_may_be_first(tmp_path):
    calls = []

    def fetch(folder):      # meanwhile another build fetches the same
        kept(tmp_path, "soil", REQUEST, writes(calls, "first"))
        return writes(calls, "second")(folder)
    found = kept(tmp_path, "soil", REQUEST, fetch)
    assert len(calls) == 2
    assert (found.folder / "data.txt").read_text() == "first"
    assert list(tmp_path.iterdir()) == [found.folder]


@pytest.mark.parametrize("damage, said", [
    (lambda f: (f / "data.txt").write_text("8"), "data.txt changed since"),
    (lambda f: (f / "data.txt").unlink(), "data.txt changed since"),
    (lambda f: (f / "record.json").write_text("{"), "cannot be read"),
    (lambda f: (f / "record.json").unlink(), "cannot be read"),
    (lambda f: (f / "record.json").write_text((
        f / "record.json").read_text().replace("example", "elsewhere")),
     "holds another request")])
def test_what_changed_since_is_refused(damage, said, tmp_path):
    calls = []
    folder = kept(tmp_path, "soil", REQUEST, writes(calls)).folder
    damage(folder)
    with pytest.raises(DownloadError, match=said) as found:
        kept(tmp_path, "soil", REQUEST, writes(calls))
    # never fetched again without being asked to
    assert len(calls) == 1
    assert f"delete the folder {folder} to fetch it again" in str(found.value)


def test_a_record_is_read_without_its_files(tmp_path):
    assert server_said(tmp_path, "soil", REQUEST) == {}
    folder = kept(tmp_path, "soil", REQUEST, writes([])).folder
    (folder / "data.txt").unlink()
    assert server_said(tmp_path, "soil", REQUEST) == {
        "a.tif": {"md5": "0" * 32}}
    for text in "{", "{}":
        (folder / "record.json").write_text(text)
        assert server_said(tmp_path, "soil", REQUEST) == {}


def test_a_cache_that_cannot_be_written(tmp_path):
    (tmp_path / "cache").write_text("a file")
    with pytest.raises(DownloadError, match=f"{tmp_path / 'cache'}.*cannot "
                                            "be written"):
        kept(tmp_path / "cache", "soil", REQUEST, writes([]))


# ----------------------------- the server ------------------------------
def test_what_a_server_says_about_a_file(tmp_path):
    (tmp_path / "a.tif").write_bytes(b"0123456789")
    with Server(tmp_path) as server:
        said = about(server.address + "a.tif")
        assert server.asked == [("HEAD", "/a.tif")]
    assert said == {
        "bytes": 10, "md5": hashlib.md5(b"0123456789").hexdigest(),
        "generation": str((tmp_path / "a.tif").stat().st_mtime_ns),
        "changed": datetime.fromtimestamp(
            int((tmp_path / "a.tif").stat().st_mtime),
            timezone.utc).isoformat()}


def test_a_busy_server_is_asked_again(tmp_path):
    (tmp_path / "a.tif").write_bytes(b"0")
    with Server(tmp_path) as server:
        server.busy = downloads.TRIES - 1
        assert about(server.address + "a.tif")["bytes"] == 1
        assert len(server.asked) == downloads.TRIES
        server.asked, server.busy = [], downloads.TRIES
        with pytest.raises(DownloadError, match="/a.tif: 503 Service"):
            about(server.address + "a.tif")
        assert len(server.asked) == downloads.TRIES
        # what is not there is not asked for again
        server.asked = []
        with pytest.raises(DownloadError, match="/b.tif: 404 Not Found"):
            about(server.address + "b.tif")
        assert len(server.asked) == 1


def test_what_a_server_sends(tmp_path):
    (tmp_path / "a.tif").write_bytes(b"0123456789")
    with Server(tmp_path) as server:
        assert fetched(server.address + "a.tif") == b"0123456789"
        assert server.asked == [("GET", "/a.tif")]
        # an answer that breaks off is no answer: it is asked for again
        server.asked, server.busy, server.cut = [], 1, 2
        assert fetched(server.address + "a.tif") == b"0123456789"
        assert len(server.asked) == 4
        server.asked, server.cut = [], downloads.TRIES
        with pytest.raises(DownloadError, match="/a.tif: .*5 bytes read, 5 "
                                                "more expected"):
            fetched(server.address + "a.tif")
        assert len(server.asked) == downloads.TRIES
        with pytest.raises(DownloadError, match="/b.tif: 404 Not Found"):
            fetched(server.address + "b.tif")


def test_an_empty_answer_is_asked_again(tmp_path):
    """The server of Annual NLCD says 200 now and then and sends nothing."""
    (tmp_path / "a.tif").write_bytes(b"0123456789")
    with Server(tmp_path) as server:
        server.empty = downloads.TRIES - 1
        assert fetched(server.address + "a.tif") == b"0123456789"
        assert len(server.asked) == downloads.TRIES
        server.asked, server.empty = [], downloads.TRIES
        with pytest.raises(DownloadError, match="/a.tif: the answer is empty"):
            fetched(server.address + "a.tif")
        assert len(server.asked) == downloads.TRIES


class Porter(Server):
    """Gives everybody the same answer, and keeps who asked."""

    def __init__(self, *answer):
        super().__init__("")
        self.says, self.tokens = answer, []

    def found(self, address, asked):
        self.tokens.append(asked["Authorization"])
        return self.says


def test_a_token_does_not_go_on_to_another_server():
    with Porter(200, {}, b"here") as other, Porter(
            302, {"Location": f"{other.address}there"}, b"") as first:
        assert fetched(first.address, token="abc.def") == b"here"
        assert fetched(first.address) == b"here"
    assert first.tokens == ["Bearer abc.def", None]
    assert other.tokens == [None, None]


@pytest.mark.parametrize("said, heard", [
    (b'{"message":\n  "Bad token"}', ': {"message": "Bad token"}'),
    (b"not with " + 40 * b"x" + b", sorry", ": not with ..., sorry"),
    (b"wait " * 100, ": " + ("wait " * 100)[:200]),
    (b"<html>a page</html>", ""), (b"\n", "")])
@pytest.mark.parametrize("code, kind, words", [
    (401, RefusedError, "Unauthorized"), (403, RefusedError, "Forbidden"),
    (404, NotThereError, "Not Found"), (400, DownloadError, "Bad Request")])
def test_what_a_server_says_to_who_has_a_token(code, kind, words, said, heard):
    """Its words help, for one where a token has ended. They may repeat the
    token. A server that is not given one says no more than before."""
    with Porter(code, {}, said) as server:
        for token, more in ((40 * "x", heard), (None, "")):
            with pytest.raises(kind) as raised:
                fetched(server.address, token=token)
            assert type(raised.value) is kind
            assert str(raised.value) == (f"{server.address}: {code} {words}"
                                         f"{more}")
    assert len(server.asked) == 2


def test_a_file_in_a_bucket_is_what_the_bucket_says(tmp_path, monkeypatch):
    path = tmp_path / "0.14.21"
    path.write_bytes(b"0123456789")
    said = {"bytes": 10, "md5": hashlib.md5(b"0123456789").hexdigest(),
            "changed": datetime.fromtimestamp(
                int(path.stat().st_mtime), timezone.utc).isoformat()}
    with Server(tmp_path) as server:
        address = server.address + "0.14.21"
        assert bucket_file(address) == (b"0123456789", said)
        # one bit is wrong on the way: it is asked for again
        found, wrong = server.found, [2]

        def answer(*request):
            status, headers, content = found(*request)
            if wrong[0]:
                wrong[0] -= 1
                content = b"0123456788"
            return status, headers, content
        monkeypatch.setattr(server, "found", answer)
        server.asked = []
        assert bucket_file(address) == (b"0123456789", said)
        assert len(server.asked) == 3
        # it stays wrong
        server.asked, wrong[0] = [], 10**6
        with pytest.raises(DownloadError, match="/0.14.21: what came is not "
                                                "what the server says of "):
            bucket_file(address)
        assert len(server.asked) == downloads.TRIES
        # a file that was put there in parts has no md5 as its tag
        monkeypatch.setattr(server, "found", lambda *request: (
            200, {"ETag": '"0a1b2c-2"'}, b"0123456789"))
        assert bucket_file(address) == (b"0123456789",
                                        {**said, "changed": None})
        monkeypatch.setattr(server, "found", found)
        with pytest.raises(NotThereError, match="/0.14.22: 404 Not Found"):
            bucket_file(server.address + "0.14.22")


def test_without_a_network():
    with socket.socket() as free:
        free.bind(("127.0.0.1", 0))
        port = free.getsockname()[1]    # nobody answers there
    with pytest.raises(DownloadError, match=f"http://127.0.0.1:{port}/a.tif: "
                                            ".*refused"):
        about(f"http://127.0.0.1:{port}/a.tif")
    with pytest.raises(DownloadError, match=".*refused"):
        fetched(f"http://127.0.0.1:{port}/a.tif")


def test_the_files_that_a_bucket_has(tmp_path, monkeypatch):
    (tmp_path / "a" / "b").mkdir(parents=True)
    for name in ("a/1 & 2.tif", "a/b/3.tif", "ab.tif", "c.tif"):
        (tmp_path / name).write_bytes(name.encode())
    when = datetime.fromtimestamp(
        int((tmp_path / "a/1 & 2.tif").stat().st_mtime), timezone.utc)
    with Server(tmp_path) as server:
        found = bucket_list(server.address, "a/")
        assert list(found) == ["a/1 & 2.tif", "a/b/3.tif"]
        assert found["a/1 & 2.tif"] == {
            "bytes": 11, "etag": hashlib.md5(b"a/1 & 2.tif").hexdigest(),
            "changed": when.isoformat()}
        assert server.asked == [("GET", "/?list-type=2&prefix=a/")]
        assert bucket_list(server.address, "d/") == {}
        # an answer that holds a part of the names, and one that is no list
        whole = server.listed
        monkeypatch.setattr(server, "listed", lambda **asked: whole(
            more="true", **asked))
        with pytest.raises(DownloadError, match="prefix=a/: the bucket names "
                                                "only a part of its files"):
            bucket_list(server.address, "a/")
        for wrong in (b"<html><p>busy</html>", b"<html/>"):
            monkeypatch.setattr(server, "listed", lambda **asked: wrong)
            with pytest.raises(DownloadError, match="is no list of files"):
                bucket_list(server.address, "a/")


# ------------------------- a part of a raster --------------------------
def test_a_part_of_a_raster_on_a_server(tmp_path):
    values = np.random.default_rng(1).integers(0, 255, (2048, 2048), "uint8")
    with rasterio.open(tmp_path / "a.tif", "w", driver="GTiff", count=1,
                       width=2048, height=2048, dtype="uint8", tiled=True,
                       blockxsize=256, blockysize=256) as out:
        out.write(values, 1)

    def part(src):
        return src.shape, src.read(1, window=Window(600, 300, 40, 30))
    with Server(tmp_path) as server:
        sent = []
        found = server.found

        def answer(address, asked):
            status, headers, content = found(address, asked)
            sent.append((status, len(content)))
            return status, headers, content
        server.found = answer
        shape, block = raster(server.address + "a.tif", part)
        assert shape == (2048, 2048)
        assert (block == values[300:330, 600:640]).all()
        # what is sent are parts of the file, and by far not all of it
        assert len(sent) == len(server.asked)
        parts = [size for (status, size), (method, _) in zip(
            sent, server.asked) if method == "GET" and status == 206]
        assert len(parts) == sum(m == "GET" for m, _ in server.asked)
        assert 0 < sum(parts) < 2048**2 / 4
        with pytest.raises(DownloadError, match=r"^http://127.*/b.tif: "):
            raster(server.address + "b.tif", part)


def test_a_raster_that_its_reader_does_not_take(tmp_path):
    """What the reader says of it comes with its address, and the server is
    not asked again."""
    with rasterio.open(tmp_path / "a.tif", "w", driver="GTiff", count=1,
                       width=9, height=9, dtype="uint8") as out:
        out.write(np.zeros((1, 9, 9), "uint8"))
    calls = []

    def read(src):
        calls.append(src.shape)
        raise DownloadError("is laid out in another way")
    with Server(tmp_path) as server:
        with pytest.raises(DownloadError) as said:
            raster(f"{server.address}a.tif?generation=", read)
        assert str(said.value) == (f"{server.address}a.tif: is laid out in "
                                   "another way")
    assert calls == [(9, 9)]
