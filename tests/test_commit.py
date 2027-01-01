"""From which commit the code of a build is."""

import base64
import hashlib
import json
import subprocess
from importlib.metadata import Distribution

import pytest

from forktail import ADDRESS, commit

OWN = '[build-system]\nrequires = []\n\n[project]\nname = "forktail"\n'


def git(folder, *arguments):
    return subprocess.run(
        ["git", "-C", str(folder), "-c", "user.name=a", "-c",
         "user.email=a@b.c", "-c", "commit.gpgsign=false", *arguments],
        check=True, capture_output=True, text=True).stdout.strip()


@pytest.fixture
def clone(tmp_path):
    """A repository that is laid out as that of the package."""
    package = tmp_path / "clone" / "src" / "forktail"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("one = 1\n")
    (tmp_path / "clone" / "README.md").write_text("read me\n")
    (tmp_path / "clone" / "pyproject.toml").write_text(OWN)
    git(tmp_path, "init", "-q", "clone")
    git(package, "add", "--all", ":/")
    git(package, "commit", "-q", "-m", "first")
    return package


def test_the_code_of_a_clone(clone):
    here = git(clone, "rev-parse", "HEAD")
    known = {"id": here, "changed": False, "public": False}
    assert commit.of_the_code(clone) == known
    assert len(here) == 40
    # what lies beside the package is no part of the code
    (clone.parents[1] / "README.md").write_text("read this\n")
    assert commit.of_the_code(clone) == known
    (clone / "__init__.py").write_text("one = 2\n")
    assert commit.of_the_code(clone) == known | {"changed": True}
    git(clone, "commit", "-q", "-a", "-m", "second")
    then = git(clone, "rev-parse", "HEAD")
    assert commit.of_the_code(clone) == known | {"id": then}
    assert then != here
    # a file that nobody has added is one that others do not have
    (clone / "more.py").touch()
    assert commit.of_the_code(clone) == {"id": then, "changed": True,
                                         "public": False}


HERE = ADDRESS.removeprefix("https://github.com/")
OLD = "waveletswave/DHSVM_Stream_Toolkit_ThatWorks"     # its name before


@pytest.mark.parametrize("address, public", [
    (ADDRESS, True), (f"{ADDRESS}.git", True), (f"{ADDRESS}/", True),
    (ADDRESS.upper(), True), (f"git@github.com:{HERE}.git", True),
    (f"ssh://git@github.com/{HERE}.git", True),
    (f"https://me:secret@github.com/{HERE}", True),
    # a clone from before the repository had this name
    (f"https://github.com/{OLD}", True), (f"git@github.com:{OLD}.git", True),
    (f"https://github.com/{OLD.lower()}", True),
    # that of somebody else, or on another computer
    (f"https://github.com/me/{HERE.split('/')[1]}", False),
    (f"https://github.com/me/{OLD.split('/')[1]}", False),
    (f"{ADDRESS}_too", False), (f"https://example.org/{HERE}", False),
    (f"https://github.com/{OLD}_too", False),
    (f"https://example.org/github.com/{HERE}", False),
    (f"https://example.org/me@github.com/{HERE}", False),
    (f"/home/me/github.com/{HERE}", False),
    (f"file:///home/me/github.com/{HERE}", False)])
def test_whether_everybody_can_get_the_commit(clone, address, public):
    """The page names a commit behind the address of the repository, and a
    commit of somebody's own is not there (review of #79)."""
    def known():
        return commit.of_the_code(clone)["public"]
    git(clone, "remote", "add", "theirs", address)
    assert not known()                  # nothing was fetched from there
    git(clone, "update-ref", "refs/remotes/theirs/main", "HEAD")
    assert known() is public
    git(clone, "commit", "-q", "--allow-empty", "-m", "of my own")
    assert not known()
    git(clone, "update-ref", "refs/remotes/theirs/a/branch", "HEAD")
    assert known() is public
    # one that others build on is still there
    git(clone, "update-ref", "-d", "refs/remotes/theirs/main")
    git(clone, "checkout", "-q", "--detach", "HEAD~")
    assert known() is public


def test_a_commit_that_another_repository_has(clone):
    """A clone can have more than one."""
    git(clone, "remote", "add", "origin", f"{ADDRESS}_of_mine")
    git(clone, "remote", "add", "up", f"{ADDRESS}.git")
    git(clone, "update-ref", "refs/remotes/up/main", "HEAD")
    git(clone, "commit", "-q", "--allow-empty", "-m", "of my own")
    git(clone, "update-ref", "refs/remotes/origin/main", "HEAD")
    # and a name can begin like that of another one
    git(clone, "remote", "add", "up2", f"{ADDRESS}_of_yours")
    git(clone, "update-ref", "refs/remotes/up2/main", "HEAD")
    assert not commit.of_the_code(clone)["public"]
    git(clone, "update-ref", "refs/remotes/up/next", "HEAD")
    assert commit.of_the_code(clone)["public"]


def test_the_clone_of_a_version(clone):
    """git clone --depth 1 --branch v0.1 has that version and no branch."""
    git(clone, "tag", "v0.1")
    assert not commit.of_the_code(clone)["public"]
    git(clone, "remote", "add", "origin", ADDRESS)
    assert commit.of_the_code(clone)["public"]
    git(clone, "commit", "-q", "--allow-empty", "-m", "of my own")
    assert not commit.of_the_code(clone)["public"]


def test_the_code_of_a_second_work_tree(clone, tmp_path):
    """git has a file .git there, and no folder."""
    git(clone, "worktree", "add", "-q", tmp_path / "second")
    there = tmp_path / "second" / "src" / "forktail"
    assert commit.of_the_code(there) == commit.of_the_code(clone)
    (there / "__init__.py").write_text("one = 2\n")
    assert commit.of_the_code(there)["changed"]
    assert not commit.of_the_code(clone)["changed"]


def test_a_look_at_the_clone_changes_nothing_in_it(clone):
    """git status writes the index anew where it may, and another program
    that works in the clone would find it locked."""
    index = clone.parents[1] / ".git" / "index"
    (clone / "__init__.py").touch()
    before = index.stat().st_mtime_ns, index.read_bytes()
    commit.of_the_code(clone)
    assert (index.stat().st_mtime_ns, index.read_bytes()) == before


def test_the_clone_of_a_hook_is_not_that_of_the_code(clone, monkeypatch,
                                                     tmp_path):
    """git names its own repository to the programs that it starts."""
    here = commit.of_the_code(clone)
    git(tmp_path, "init", "-q", "other")
    git(tmp_path / "other", "commit", "-q", "--allow-empty", "-m", "another")
    monkeypatch.setenv("GIT_DIR", str(tmp_path / "other" / ".git"))
    monkeypatch.setenv("GIT_WORK_TREE", str(tmp_path / "other"))
    assert here and commit.of_the_code(clone) == here


def test_code_that_lies_in_the_clone_of_something_else(clone):
    """In an environment inside of another repository, or copied into it, the
    commit would be that of the other."""
    root = clone.parents[1]
    copied = root / "env" / "site-packages" / "forktail"
    copied.mkdir(parents=True)
    (copied / "__init__.py").touch()
    assert commit.of_the_code(copied) is None
    about = root / "pyproject.toml"
    about.write_text(OWN.replace("forktail", "another")
                     + '[tool.another]\ncopy-name = "forktail"\n')
    git(root, "commit", "-q", "-a", "-m", "another package that has a copy")
    assert commit.of_the_code(clone) is None
    about.write_bytes(b'name = "\xe9"\n')
    assert commit.of_the_code(clone) is None
    about.unlink()
    assert commit.of_the_code(clone) is None
    about.mkdir()
    assert commit.of_the_code(clone) is None


def without_a_commit(folder):
    package = folder / "src" / "forktail"
    package.mkdir(parents=True)
    (package / "__init__.py").touch()
    (folder / "pyproject.toml").write_text(OWN)
    return package


def test_code_that_is_in_no_clone(tmp_path):
    """Such as that of the archive that GitHub gives."""
    assert commit.of_the_code(without_a_commit(tmp_path)) is None


def test_code_that_was_unpacked_in_the_clone_of_something_else(clone):
    package = without_a_commit(clone.parents[1] / "others")
    assert commit.of_the_code(package) is None


def test_a_clone_that_has_no_commit_yet(tmp_path):
    package = without_a_commit(tmp_path)
    git(tmp_path, "init", "-q", ".")
    git(tmp_path, "add", "--all")
    assert commit.of_the_code(package) is None


def test_a_computer_without_git(clone, monkeypatch, tmp_path):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert commit.of_the_code(clone) is None


@pytest.fixture
def installed(tmp_path, monkeypatch):
    """The package as pip installed it, with what pip wrote of it: from where
    it is, and the checksum of each file."""
    there = tmp_path / "environment" / "site-packages"
    package, about = there / "forktail", there / "forktail-0.1.dist-info"
    (package / "report").mkdir(parents=True)
    about.mkdir()
    files = {"forktail/__init__.py": "one = 1\n",
             "forktail/report/page.py": "two = 2\n",
             "../bin/forktail": f"#!{tmp_path}/bin/python\n"}
    lines = ["forktail-0.1.dist-info/RECORD,,",
             "forktail/__pycache__/__init__.cpython-312.pyc,,"]
    (there.parent / "bin").mkdir()
    for name, text in files.items():
        (there / name).write_text(text)
        made = base64.urlsafe_b64encode(hashlib.sha256(text.encode()).digest())
        lines.append(f"{name},sha256={made.decode().rstrip('=')},{len(text)}")
    (about / "RECORD").write_text("\n".join(lines) + "\n")
    (about / "METADATA").write_text("Name: forktail\nVersion: 0.1.0.dev0\n")
    monkeypatch.setattr(commit, "distribution", lambda name: {
        "forktail": Distribution.at(about)}[name])

    def written(said):
        if said is not None:
            (about / "direct_url.json").write_text(said)
        return commit.of_the_code(package)
    return written, package, about


def by_git(address):
    return json.dumps({"url": address, "vcs_info": {
        "vcs": "git", "requested_revision": "main", "commit_id": "ab" * 20}})


def test_of_a_clone_that_pip_made_git_says_it(clone, monkeypatch, tmp_path):
    """pip install --editable git+https://... The code may have changed since
    pip wrote the commit down."""
    there = commit.of_the_code(clone)
    about = clone.parent / "forktail-0.1.dist-info"
    about.mkdir()
    (about / "direct_url.json").write_text(by_git(ADDRESS))
    (about / "RECORD").write_text("forktail/__init__.py,,\n")
    monkeypatch.setattr(commit, "distribution",
                        lambda _: Distribution.at(about))
    assert commit.of_the_code(clone) == there
    (clone.parents[1] / ".git").rename(clone.parents[1] / "gone")
    assert commit.of_the_code(clone)["id"] == "ab" * 20


def test_a_package_that_pip_took_from_a_repository(installed, tmp_path):
    written, package, _ = installed
    known = {"id": "ab" * 20, "changed": False, "public": True}
    assert written(by_git(ADDRESS)) == known
    assert written(by_git("https://example.org/a.git")) == known | {
        "public": False}
    # the code that runs is another one than what pip installed
    elsewhere = tmp_path / "elsewhere" / "forktail"
    elsewhere.mkdir(parents=True)
    (elsewhere / "__init__.py").touch()
    assert commit.of_the_code(elsewhere) is None


def test_a_package_that_somebody_changed_after_pip(installed):
    """The commit alone would name another code than the one that ran (review
    of #79)."""
    written, package, about = installed
    said = by_git(ADDRESS)
    assert not written(said)["changed"]
    # what python makes of the code, and the script that starts it
    (package / "__pycache__").mkdir()
    (package / "__pycache__" / "__init__.cpython-312.pyc").touch()
    (package.parents[1] / "bin" / "forktail").write_text("#!/usr/bin/env\n")
    assert not written(said)["changed"]
    page = package / "report" / "page.py"
    page.write_text("two = 3\n")
    assert written(said)["changed"]
    page.write_text("two = 2\n")
    assert not written(said)["changed"]
    page.unlink()
    assert written(said)["changed"]
    # nobody can say it without the checksums
    (about / "RECORD").write_text("forktail/__init__.py\n")
    assert written(said) is None
    (about / "RECORD").unlink()
    assert written(said) is None


@pytest.mark.parametrize("said", [
    None, '{"url": "file:///home/me/clone", "dir_info": {"editable": true}}',
    '{"url": "https://example.org/a.tar.gz", "archive_info": {}}', "{", "[]"])
def test_a_package_of_which_pip_does_not_say_it(installed, said):
    assert installed[0](said) is None


@pytest.mark.parametrize("number", ("0.1.0", "0.10.12"))
def test_a_package_from_pypi(installed, number):
    """pip writes down no origin then. A version that is out has its number
    for itself, and the tag of the release names the commit."""
    written, package, about = installed
    assert written(None) is None        # a number for many commits
    (about / "METADATA").write_text(f"Name: forktail\nVersion: {number}\n")
    known = {"id": f"v{number}", "changed": False, "public": True}
    assert written(None) == known
    (package / "report" / "page.py").write_text("two = 3\n")
    assert written(None) == known | {"changed": True}
    # a folder of one's own can have that number as well
    assert written('{"url": "file:///home/me/clone", "dir_info": {}}') is None


def test_a_package_that_is_not_installed(monkeypatch, tmp_path):
    def gone(name):
        raise commit.PackageNotFoundError(name)
    monkeypatch.setattr(commit, "distribution", gone)
    assert commit.of_the_code(tmp_path) is None
