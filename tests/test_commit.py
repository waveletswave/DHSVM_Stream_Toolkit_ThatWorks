"""From which commit the code of a build is."""

import json
import subprocess
from types import SimpleNamespace

import pytest

from casewright import commit

OWN = '[build-system]\nrequires = []\n\n[project]\nname = "casewright"\n'


def git(folder, *arguments):
    return subprocess.run(
        ["git", "-C", str(folder), "-c", "user.name=a", "-c",
         "user.email=a@b.c", "-c", "commit.gpgsign=false", *arguments],
        check=True, capture_output=True, text=True).stdout.strip()


@pytest.fixture
def clone(tmp_path):
    """A repository that is laid out as that of the package."""
    package = tmp_path / "clone" / "src" / "casewright"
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
    assert commit.of_the_code(clone) == {"id": here, "changed": False}
    assert len(here) == 40
    # what lies beside the package is no part of the code
    (clone.parents[1] / "README.md").write_text("read this\n")
    assert commit.of_the_code(clone) == {"id": here, "changed": False}
    (clone / "__init__.py").write_text("one = 2\n")
    assert commit.of_the_code(clone) == {"id": here, "changed": True}
    git(clone, "commit", "-q", "-a", "-m", "second")
    then = git(clone, "rev-parse", "HEAD")
    assert commit.of_the_code(clone) == {"id": then, "changed": False}
    assert then != here
    # a file that nobody has added is one that others do not have
    (clone / "more.py").touch()
    assert commit.of_the_code(clone) == {"id": then, "changed": True}


def test_the_code_of_a_second_work_tree(clone, tmp_path):
    """git has a file .git there, and no folder."""
    git(clone, "worktree", "add", "-q", tmp_path / "second")
    there = tmp_path / "second" / "src" / "casewright"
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
    copied = root / "env" / "site-packages" / "casewright"
    copied.mkdir(parents=True)
    (copied / "__init__.py").touch()
    assert commit.of_the_code(copied) is None
    about = root / "pyproject.toml"
    about.write_text(OWN.replace("casewright", "another")
                     + '[tool.another]\ncopy-name = "casewright"\n')
    git(root, "commit", "-q", "-a", "-m", "another package that has a copy")
    assert commit.of_the_code(clone) is None
    about.write_bytes(b'name = "\xe9"\n')
    assert commit.of_the_code(clone) is None
    about.unlink()
    assert commit.of_the_code(clone) is None
    about.mkdir()
    assert commit.of_the_code(clone) is None


def without_a_commit(folder):
    package = folder / "src" / "casewright"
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
    """The package as pip installed it, with what pip wrote of its origin."""
    package = tmp_path / "site-packages" / "casewright"
    package.mkdir(parents=True)
    (package / "__init__.py").touch()

    def written(said, where=package.parent):
        monkeypatch.setattr(commit, "distribution", lambda name: {
            "casewright": SimpleNamespace(
                read_text={"direct_url.json": said}.get,
                locate_file=lambda path: where / path)}[name])
        return commit.of_the_code(package)
    return written


def test_of_a_clone_that_pip_made_git_says_it(clone, monkeypatch):
    """pip install --editable git+https://... The code may have changed since
    pip wrote the commit down."""
    there = commit.of_the_code(clone)
    said = json.dumps({"vcs_info": {"vcs": "git", "commit_id": "ab" * 20}})
    monkeypatch.setattr(commit, "distribution", lambda _: SimpleNamespace(
        read_text=lambda _: said, locate_file=lambda path:
        clone.parent / path))
    assert commit.of_the_code(clone) == there
    (clone.parents[1] / ".git").rename(clone.parents[1] / "gone")
    assert commit.of_the_code(clone)["id"] == "ab" * 20


def test_a_package_that_pip_took_from_a_repository(installed, tmp_path):
    said = json.dumps({"url": "https://example.org/a.git", "vcs_info": {
        "vcs": "git", "requested_revision": "main", "commit_id": "ab" * 20}})
    assert installed(said) == {"id": "ab" * 20, "changed": False}
    # the code that runs is another one than what pip installed
    assert installed(said, tmp_path / "elsewhere") is None


@pytest.mark.parametrize("said", [
    None, '{"url": "file:///home/me/clone", "dir_info": {"editable": true}}',
    '{"url": "https://example.org/a.tar.gz", "archive_info": {}}', "{", "[]"])
def test_a_package_of_which_pip_does_not_say_it(installed, said):
    assert installed(said) is None


def test_a_package_that_is_not_installed(monkeypatch, tmp_path):
    def gone(name):
        raise commit.PackageNotFoundError(name)
    monkeypatch.setattr(commit, "distribution", gone)
    assert commit.of_the_code(tmp_path) is None
