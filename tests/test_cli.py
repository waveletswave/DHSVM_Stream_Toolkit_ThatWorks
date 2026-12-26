"""The command line, run in process."""

import pytest

from casewright import __version__
from casewright.cli import main


def test_version(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert capsys.readouterr().out == f"casewright {__version__}\n"


def test_no_command_is_a_usage_error():
    with pytest.raises(SystemExit) as exc:
        main([])
    assert exc.value.code == 2


def test_init_then_validate(tmp_path, capsys):
    path = tmp_path / "case.yaml"
    assert main(["init", str(path)]) == 0

    # the template names two input files that are not there yet
    assert main(["validate", str(path)]) == 1
    err = capsys.readouterr().err
    assert "basin.polygon: no such file" in err
    assert "dem.path: no such file" in err

    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "basin.gpkg").touch()
    (tmp_path / "data" / "dem.tif").touch()
    assert main(["validate", str(path)]) == 0
    assert "8784 steps" in capsys.readouterr().out


def test_init_never_overwrites(tmp_path, capsys):
    path = tmp_path / "case.yaml"
    path.write_text("mine")
    assert main(["init", str(path)]) == 1
    assert path.read_text() == "mine"
    assert "cannot write" in capsys.readouterr().err


def test_validate_missing_configuration(tmp_path, capsys):
    assert main(["validate", str(tmp_path / "none.yaml")]) == 1
    assert "cannot read the file" in capsys.readouterr().err
