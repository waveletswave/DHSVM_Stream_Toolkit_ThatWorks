"""The pieces of HTML of a report (casewright/report/page.py)."""

from pathlib import Path

import pytest

from casewright.report.page import (NOTHING, Html, Paths, count, join,
                                    number, page, para, plain, share, signed,
                                    table, tag)


def test_what_comes_from_a_file_is_escaped():
    assert tag("p", "a < b & <b>c</b>") == \
        "<p>a &lt; b &amp; &lt;b&gt;c&lt;/b&gt;</p>"
    assert tag("p", tag("b", "x"), " & y") == "<p><b>x</b> &amp; y</p>"
    assert tag("a", "x", href='"><script>', class_=None) == \
        '<a href="&quot;&gt;&lt;script&gt;">x</a>'
    assert join("a", Html("<br>"), "b", by=" ") == "a <br> b"


def test_a_table():
    made = table("t", ("what", "how much", "why"), [
        ("a<b", 1, "d"), (para("c"), 2, "e")], "said", numbers=(1,))
    assert made.count("<tr>") == 3
    assert '<table id="t">' in made and "<caption>said</caption>" in made
    assert '<td>a&lt;b</td><td class="n">1</td>' in made
    assert "<td><p>c</p></td>" in made
    assert '<th class="n" scope="col">how much</th>' in made
    # it is not as wide as the page if it has two columns
    assert '<table id="t" class="slim">' in table("t", "ab", [(1, 2)])


def test_a_heading_between_the_rows_of_a_table():
    made = table("t", "abc", ["the <first>", (1, 2, 3), "the second"])
    assert '<tr class="group"><th colspan="3" scope="rowgroup">' \
        "the &lt;first&gt;</th></tr>" in made
    assert made.count('class="group"') == 2


def test_what_holds_for_several_rows_stands_there_once():
    made = table("t", "abc", [(1, 2, "x"), (3, 4, "x"), "hex", (5, 6, "x"),
                              (7, 8, "y"), (9, 0, "y"), (1, 1, "x")],
                 once=(2,), widths={0: 27})
    body = made.split("<tbody>")[1]
    assert body.startswith(
        '<tr><td>1</td><td>2</td><td rowspan="2">x</td></tr>'
        '<tr><td>3</td><td>4</td></tr><tr class="group">')
    assert '<tr><td>5</td><td>6</td><td>x</td></tr>' \
        '<tr><td>7</td><td>8</td><td rowspan="2">y</td></tr>' \
        '<tr><td>9</td><td>0</td></tr>' \
        '<tr><td>1</td><td>1</td><td>x</td></tr>' in body
    assert '<th scope="col" style="width:27%">a</th>' in made
    # two columns, each for itself. The third has the same number in all of
    # its rows, and nobody said that it is one number for them all
    made = table("t", "abc", [(1, 2, "x"), (1, 2, "y"), (1, 3, "y")],
                 once=(1, 2))
    assert made.split("<tbody>")[1].startswith(
        '<tr><td>1</td><td rowspan="2">2</td><td>x</td></tr>'
        '<tr><td>1</td><td rowspan="2">y</td></tr>'
        '<tr><td>1</td><td>3</td></tr>')


def test_a_long_word_may_break_in_a_table_and_a_short_one_not():
    word = "x" * 33
    made = table("t", "abc", [(word, "in routing.max_outlet_distance", 3)],
                 numbers=(2,))
    assert f'<td class="long">{word}</td>' in made
    assert "<td>in routing.max_outlet_distance</td>" in made


@pytest.mark.parametrize("value, decimals, said", [
    (1234.567, 1, "1,234.6"), (-0.04, 1, "0.0"), (0, 2, "0.00"),
    (None, 1, NOTHING), (float("nan"), 1, NOTHING), (-12, 0, "-12"),
    (55056, 0, "55,056")])
def test_numbers(value, decimals, said):
    assert number(value, decimals) == said


@pytest.mark.parametrize("part, said", [
    (0, "0.0"), (1, "100.0"), (0.0142, "1.4"), (1 / 4276, "< 0.1"),
    (0.0005, "0.1"), (0.00049, "< 0.1")])
def test_a_share_that_is_not_nothing_does_not_look_so(part, said):
    assert share(part) == said


def test_differences_have_their_sign():
    assert signed(4.4) == "+4.40"
    assert signed(-4.4) == "-4.40"
    assert signed(0.001) == "0.00" and signed(-0.001) == "0.00"
    assert signed(None) == NOTHING


def test_a_number_in_its_own_digits():
    assert plain(0.0001848) == "0.0001848"
    assert plain(0.00000523) == "0.00000523"
    assert plain(3e-06) == "0.000003"
    assert plain(5000.0) == "5000" and plain(1400000.0) == "1400000"
    assert plain(True) == "True" and plain("FIXED") == "FIXED"
    assert plain(-0.450848) == "-0.450848"
    assert plain(1e20) == "1e+20"


def test_one_and_many():
    assert count(1, "cell") == "1 cell" and count(0, "cell") == "0 cells"
    assert count(1234, "reach", "reaches") == "1,234 reaches"


@pytest.mark.parametrize("text, said", [
    ("wrote /data/my basins/cb/out/dhsvm", "wrote ./dhsvm"),
    ("wrote /data/my basins/cb/out", "wrote ."),
    ("reads /data/my basins/cb/dem.tif, twice", "reads ./dem.tif, twice"),
    ("in /srv/anna/runs/first/out: 3 files",
     "in \N{HORIZONTAL ELLIPSIS}/out: 3 files"),
    ("'/srv/anna/x.csv' and (/srv/anna/y.csv)",
     "'\N{HORIZONTAL ELLIPSIS}/x.csv' and (\N{HORIZONTAL ELLIPSIS}/y.csv)"),
    (r"C:\Users\anna\case\dem.tif is missing",
     "\N{HORIZONTAL ELLIPSIS}/dem.tif is missing"),
    (r"\\server\anna\dem.tif", "\N{HORIZONTAL ELLIPSIS}/dem.tif"),
    ("path=/srv/anna/x", "path=\N{HORIZONTAL ELLIPSIS}/x"),
    # what is no path of a file
    ("https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/2016.zarr", None),
    ("10/01/2016-00 and m/s, input/dem.bin, ../dem.tif", None),
    ("USGS 3DEP 1/3 arc-second, L0/L1 and/or", None),
    ("the coverage /vsicurl", None),
    ("GetMetData.c:45-58; VarID.c:49-280", None)])
def test_no_absolute_path_is_printed(text, said):
    clean = Paths({Path("/data/my basins/cb/out"): ".",
                   Path("/data/my basins/cb"): ".",
                   Path("/home/anna"): "~"})
    assert clean(text) == (text if said is None else said)


@pytest.mark.parametrize("text, said", [
    ("file:///srv/anna/secret/dem.tif", "*/dem.tif"),
    ("path=file://hydro01/share/anna/dem.tif, twice",
     "path=*/dem.tif, twice"),
    ("sftp://anna@hydro01:22/data/anna/dem.tif", "*/dem.tif"),
    ("smb://hydro01/Anna Maria/My data/dem.tif", "*/dem.tif"),
    ("anna@hydro01:/data/anna/dem.tif", "*/dem.tif"),
    ("anna@hydro01.univ.edu:runs/dem.tif", "runs/dem.tif"),
    ("made on anna@hydro01, by hand",
     "made on \N{HORIZONTAL ELLIPSIS}, by hand"),
    # a space in the name of a folder that no configuration names
    ("/Users/Anna Maria/My data/dem.tif", "*/dem.tif"),
    (r"C:\Users\Anna Maria\My data\dem.tif is missing",
     "*/dem.tif is missing"),
    ("/Users/anna/Dropbox (Univ of X)/dem.tif, twice", "*/dem.tif, twice"),
    ("(/Users/anna/My data/a.tif) and '/mnt/Big disk/b.tif'",
     "(*/a.tif) and '*/b.tif'"),
    ("/vsizip//srv/anna/x.zip/dem.tif", "*/dem.tif"),
    ("/Volumes/Anna's disk/dem.tif", "*/dem.tif"),
    ("/data/Anna Maria/dem.tif", "*/dem.tif"),
    ("~berta/data/dem.tif", "*/dem.tif"), ("~/dem.tif", None),
    ("file:/srv/anna/dem.tif", "file:*/dem.tif"),
    (r"\\server\My share\of Anna\dem.tif", "*/dem.tif"),
    # and none: the sentence goes on after the path
    ("reads /srv/anna/a.tif and writes /srv/anna/b.tif",
     "reads */a.tif and writes */b.tif"),
    ("in /srv/anna/a.tif 3 m or b/c", "in */a.tif 3 m or b/c"),
    ("in /srv/anna/runs the wind is 3 m/s", "in */runs the wind is 3 m/s"),
    ("in /home/anna/runs. The wind is 3 m/s",
     "in ~/runs. The wind is 3 m/s"),
    ("in /home/berta/runs. The wind is 3 m/s",
     "in */runs. The wind is 3 m/s"),
    # the folder of a person names the person
    ("/home/berta", "~"), ("/home/berta is full", "~ is full"),
    ("in /Users/berta, twice", "in ~, twice"), (r"C:\Users\Anna Maria", "~"),
    ("/cluster/home/berta", "~"), ("/home/berta/dem.tif", "*/dem.tif"),
    # what opens a door
    ("https://anna:pw@x.org/dem.tif", "https://x.org/dem.tif"),
    ("https://x.org/a.tif?token=SECRET123&v=2",
     "https://x.org/a.tif?token=\N{HORIZONTAL ELLIPSIS}&v=2"),
    ("https://x.org/a?v=2&X-Amz-Credential=AKIA%2F2026&X-Amz-Signature=0a1b",
     "https://x.org/a?v=2&X-Amz-Credential=\N{HORIZONTAL ELLIPSIS}"
     "&X-Amz-Signature=\N{HORIZONTAL ELLIPSIS}"),
    ("https://x.org/a?api_key=1&sig=2&key=3#top",
     "https://x.org/a?api_key=\N{HORIZONTAL ELLIPSIS}&sig="
     "\N{HORIZONTAL ELLIPSIS}&key=\N{HORIZONTAL ELLIPSIS}#top"),
    ("https://x.org/a?code=abc&pw=1&jwt=e.y.z&sas=2&sid=3",
     "https://x.org/a?code=*&pw=*&jwt=*&sas=*&sid=*"),
    ("https://x.org/a?user=berta&email=b%40x.org&login=b&year=2016",
     "https://x.org/a?user=*&email=*&login=*&year=2016"),
    # and what does not, or is no path
    ("https://www.mrlc.gov/geoserver/ows?SERVICE=WCS&BBOX=1,2&KEYWORD=snow",
     None),
    ("https://x.org/a?encode=1&epsgcode=32610&users=3", None),
    ("USGS 3DEP ~1/3 arc-second, ~10/20 m", None),
    ("s3://noaa-nws-aorc-v1-1-1km/2016.zarr", None),
    ("the data of anna@univ.edu: a table", None),
    ("about 10 m / 30 m, x @ y, 3 m3/s", None)])
def test_no_name_of_a_person_or_a_machine_is_printed(text, said):
    """* stands for the folders that are gone, or for what opens a door."""
    clean = Paths({Path("/home/anna"): "~"})
    assert clean(text) == (text if said is None else said.replace(
        "*", "\N{HORIZONTAL ELLIPSIS}"))


@pytest.mark.parametrize("text, said", [
    # at the end of a path below another folder than /home (N8 of the second
    # review), and in a path that does not begin at the root
    ("cache_dir: /scratch/anna", "cache_dir: */~"),
    ("in /scratch/anna.", "in */~."), ("/scratch/anna is full",
                                       "*/~ is full"),
    ("(/scratch/a.maria, /scratch/anna)", "(*/~, */~)"),
    ("runs/anna/dem.tif and anna/dem.tif", "runs/~/dem.tif and ~/dem.tif"),
    (r"..\anna\dem.tif", r"..\~\dem.tif"),
    # but not where it is no folder, or another one
    ("anna, by hand, for anna", None), ("runs/annabel/anna.tif", None),
    ("runs/anna-2/dem.tif and runs/a.maria.tif", None),
    # an address of the web is public
    ("https://github.com/anna/data and runs/anna/x",
     "https://github.com/anna/data and runs/~/x")])
def test_no_name_of_the_user_is_printed(tmp_path, monkeypatch, text, said):
    """That of the home folder and that of the login can be two."""
    monkeypatch.setattr(Path, "home", lambda: Path("/home/anna"))
    monkeypatch.setattr("getpass.getuser", lambda: "a.maria")
    clean = Paths.of(tmp_path / "out", tmp_path)
    assert clean(text) == (text if said is None else said.replace(
        "*", "\N{HORIZONTAL ELLIPSIS}"))


def test_a_user_with_the_name_of_a_folder_of_the_case(tmp_path, monkeypatch):
    """As "data" in a container (P4 of the third review). The path of a file
    is the right one, and says nothing of a user."""
    said = "given/dem.tif, input/dem.bin and precip/a.tif"
    for home, login in (("given", "input"), ("a.maria", "precip")):
        monkeypatch.setattr(Path, "home", lambda: tmp_path / "home" / home)
        monkeypatch.setattr("getpass.getuser", lambda: login)
        clean = Paths.of(tmp_path / "out", tmp_path)
        assert clean(said) == said.replace(f"{home}/", "~/").replace(
            f"{login}/", "~/")
        folders = ("given", "out/dhsvm/input", "out/ef5/precip")
        for folder in folders:
            (tmp_path / folder).mkdir(parents=True)
        clean = Paths.of(tmp_path / "out", tmp_path)
        assert clean(said) == said
        assert clean("a.maria/x, runs/given/x") == (
            "a.maria/x, runs/given/x" if home == "given" else
            "~/x, runs/given/x")
        for folder in folders:
            (tmp_path / folder).rmdir()
    # a folder of the case that is another one's too
    monkeypatch.setattr("getpass.getuser", lambda: "dhsvm")
    said = "../first/out/dhsvm/output"
    assert Paths.of(tmp_path / "out", tmp_path)(said) == said
    (tmp_path / "out" / "dhsvm").rmdir()
    assert Paths.of(tmp_path / "out", tmp_path)(said) == \
        "../first/out/~/output"
    # a file is no folder, and a path never begins with it
    (tmp_path / "out" / "dhsvm").touch()
    assert Paths.of(tmp_path / "out", tmp_path)(said) == \
        "../first/out/~/output"
    # a configuration beside the home folder of its user
    home = tmp_path / "anna"
    home.mkdir()
    monkeypatch.setattr(Path, "home", lambda: home)
    assert Paths.of(tmp_path / "out", tmp_path)("anna/dem.tif") == "~/dem.tif"


def test_a_user_without_a_name(tmp_path, monkeypatch):
    """As in a container that knows only a number."""
    def nobody():
        raise KeyError("getpwuid(): uid not found: 1234")
    monkeypatch.setattr("getpass.getuser", nobody)
    monkeypatch.setattr(Path, "home", lambda: Path("/"))
    clean = Paths.of(tmp_path / "out", tmp_path)
    assert clean("m s-1 or 3 / 4, a/b") == "m s-1 or 3 / 4, a/b"


def test_the_home_of_somebody_is_not_printed(tmp_path, monkeypatch):
    monkeypatch.setattr(Path, "home", lambda: Path("/home/anna"))
    clean = Paths.of(tmp_path / "out", tmp_path)
    assert clean("/home/anna/dem.tif") == "~/dem.tif"
    assert clean(f"{tmp_path}/out/dhsvm") == "./out/dhsvm"
    assert clean("/home/annabel/dem.tif") == \
        "\N{HORIZONTAL ELLIPSIS}/dem.tif"


def test_folders_of_the_configuration_with_a_space(tmp_path):
    """Whatever the build says of them, the space in a name is no end."""
    clean = Paths.of(tmp_path / "out", tmp_path, {
        "start": {"folder": "/data/Anna Maria/runs/states"},
        "stations": [{"path": "../Anna Maria/a.txt"}, {"path": "b.txt"}],
        "source": "SOLUS100 / USDA", "number": 3})
    gone = "\N{HORIZONTAL ELLIPSIS}"
    assert clean("from /data/Anna Maria/runs/states, and") == \
        f"from {gone}/states, and"
    assert clean("no /data/Anna Maria/runs/states/a/Soil.State") == \
        f"no {gone}/Soil.State"
    assert clean(f"{tmp_path.parent}/Anna Maria/a.txt has 3 lines") == \
        f"{gone}/a.txt has 3 lines"
    assert clean(f"{tmp_path}/b.txt") == "./b.txt"
    assert clean("SOLUS100 / USDA") == "SOLUS100 / USDA"


@pytest.mark.parametrize("named, text, said", [
    # a text names a file far below the folder of one of the configuration
    ("/data/dem.tif", "/data/clients/acme-secret/dem.tif", "*/dem.tif"),
    ("/data/dem.tif", "no /data/clients/acme-secret/dem.tif: it is gone",
     "no */dem.tif: it is gone"),
    ("/home/readme.txt", "/home/bob/x/y.tif", "*/y.tif"),
    ("/home/readme.txt", "/home/bob", "~"),
    ("/Users/readme.txt", "in /Users/bob: 3 files", "in ~: 3 files"),
    ("/cluster/dem.tif", "/cluster/home/bob/My very own data/dem.tif",
     "*/dem.tif"),
    # or in a folder that the configuration names as such
    ("/data", "/data/clients/acme-secret/dem.tif", "*/dem.tif"),
    ("/data/clients", "/data/clients/acme-secret/dem.tif", "*/dem.tif"),
    ("/data/clients", "/data/clients and /data/dem.tif",
     "*/clients and */dem.tif"),
    ("/data/dem.tif", "from /data/clients to /data/runs/a.tif",
     "from */clients to */a.tif"),
    ("/home/bob", "in /home/bob, twice", "in ~, twice"),
    # an ellipsis that somebody wrote says nothing of what is behind it
    ("/data/dem.tif", "数据来自…/home/alice/secret/dem_raw.tif",
     "数据来自**/dem_raw.tif"),
    ("/data/dem.tif", "copied (…/Users/alice/x/dem.tif)",
     "copied (**/dem.tif)"),
    ("/data/dem.tif", "…C:\\Users\\alice\\x\\dem.tif", "**/dem.tif"),
    ("/data/dem.tif", "…~anna/x/dem.tif and …/srv/x/dem.tif",
     "**/dem.tif and **/dem.tif"),
    ("/data/dem.tif", "as in …/data/clients/acme-secret/dem.tif",
     "as in **/dem.tif"),
    # nor do the letters that stand for one while a text is cleaned
    ("/data/dem.tif", "a\ue000/home/alice/x/dem.tif, a\ue001/home/alice",
     "a\ufffd*/dem.tif, a\ufffd~"),
    ("/data/dem.tif", "a\ue002b", "a\ufffdb")])
def test_what_is_told_behind_an_ellipsis(tmp_path, named, text, said):
    """Only what lies in the output (review of #86). The configuration
    named /data/dem.tif, and everything below /data was printed."""
    clean = Paths.of(tmp_path / "runs" / "out", tmp_path / "case",
                     {"dem": {"path": named}})
    assert clean(text) == said.replace("*", "\N{HORIZONTAL ELLIPSIS}")
    out = tmp_path / "runs" / "out"
    assert clean(f"{text}; from /srv/x/a to {out}/dhsvm/output/x.bin and "
                 f"{out}/home/x.bin") == (
        f"{said}; from */a to */out/dhsvm/output/x.bin and */out/home/x.bin"
        ).replace("*", "\N{HORIZONTAL ELLIPSIS}")


@pytest.mark.parametrize("folder", [
    "home", "Users", "data/home", "lab/O'Brien/home",
    "What Jane Doe sent me/Users"])
def test_a_file_beside_the_folders_of_people(tmp_path, folder):
    """The disk of a NAS can be called `home`. What is in it has the name of a
    person, but not a file of the configuration. The page had ~ for that one,
    or all folders above it if one had such a name (second look at #86)."""
    there, gone = tmp_path / folder, "\N{HORIZONTAL ELLIPSIS}"
    (there / "bob").mkdir(parents=True)
    (there / "dem.tif").touch()
    clean = Paths.of(tmp_path / "case" / "out", tmp_path / "case",
                     {"dem": {"path": f"{there}/dem.tif"},
                      "cache_dir": f"{there}/bob"})
    for text, said in (
            ("*/dem.tif", "+/dem.tif"),
            ("no */dem.tif: it is gone", "no +/dem.tif: it is gone"),
            ("数据来自*/dem.tif，已裁剪", "数据来自+/dem.tif，已裁剪"),
            ("*/bob", "~"), ("in */bob, twice", "in ~, twice"),
            ("*/bob/x/y.tif", "+/y.tif"), ("*/eve and more", "~ and more"),
            ("在*/eve，很大", "在~，很大"), ("from *", f"from +/{there.name}")):
        assert clean(text.replace("*", str(there))) == \
            said.replace("+", gone), text
    # and one that is not there any more could be a person
    (there / "dem.tif").unlink()
    clean = Paths.of(tmp_path / "case" / "out", tmp_path / "case",
                     {"dem": {"path": f"{there}/dem.tif"}})
    assert clean(f"no {there}/dem.tif") == "no ~"


def test_a_file_in_the_root_of_all_people(tmp_path, monkeypatch):
    """Nothing is above `/home`."""
    monkeypatch.setattr("os.path.isfile", lambda path: True)
    clean = Paths.of(tmp_path / "out", tmp_path, {"path": "/home/dem.tif"})
    assert clean("/home/dem.tif, /home/bob, /home") == \
        "\N{HORIZONTAL ELLIPSIS}/dem.tif, ~, /home"


def test_a_long_text_of_the_configuration_is_no_path(tmp_path):
    """To ask a disk for a name of more than 255 letters is an error."""
    text = f"made by hand, see /home/{'and so on ' * 40}"
    assert Paths.of(tmp_path / "out", tmp_path, {"preparation": text})(
        "in /home/bob") == "in ~"


def test_a_folder_of_the_configuration_that_is_reached_by_a_link(tmp_path):
    """A message can name it either way, and no other rule knows a name of so
    many words."""
    real, link = (tmp_path / name for name in (
        "What Anna Maria sent me", "What I got from Anna Maria"))
    real.mkdir()
    link.symlink_to(real)
    clean = Paths.of(tmp_path / "case" / "out", tmp_path / "case",
                     {"path": f"{link}/dem.tif"})
    for folder in (real, link):
        assert clean(f"no {folder}/dem.tif") == \
            "no \N{HORIZONTAL ELLIPSIS}/dem.tif"


@pytest.mark.parametrize("text, said", [
    ("数据来自/home/alice/secret/dem_raw.tif", "数据来自*/dem_raw.tif"),
    ("在/Users/alice/My data/a.tif里，很大", "在*/a.tif里，很大"),
    ("数据在/home/alice", "数据在~"), ("数据在/home/alice。", "数据在~。"),
    # the sentence goes on behind a Chinese mark (second look at #86)
    ("数据放在/home/alice，已按流域裁剪，单位是米",
     "数据放在~，已按流域裁剪，单位是米"),
    ("在/home/alice；/Users/bob、/home/eve！真的？", "在~；~、~！真的？"),
    (r"在C:\Users\alice，再见D:\data\x.tif", "在~，再见*/x.tif"),
    ("在/home/alice，见 /srv/x/a.tif", "在~，见 */a.tif"),
    ("在/data，很大；在/srv，很小", "在*，很大；在/srv，很小"),
    # but a mark can be in a name: that of a folder, if more is behind it
    ("在/home/张三，李四/x/a.tif", "在*/a.tif"),
    (r"在C:\Users\张三，李四 的\x\a.tif", "在*/a.tif"),
    ("在/home/张三（新），很大", "在~，很大"),
    (r"在C:\Users\张三（新）\x\a.tif", "在*/a.tif"),
    (r"来自C:\Users\alice\x\dem.tif", "来自*/dem.tif"),
    (r"在C:\Users\alice", "在~"),
    (r"来自\\server\alice\dem.tif", "来自*/dem.tif"),
    ("来自~alice/x/dem.tif", "来自*/dem.tif"),
    ("来自sftp://alice@hydro01/data/alice/dem.tif", "来自*/dem.tif"),
    ("来自file:///srv/alice/dem.tif", "来自*/dem.tif"),
    ("来自/data/clients/acme-secret/dem.tif", "来自*/dem.tif"),
    # the name of the user itself
    ("缓存在/scratch/anna，很大", "缓存在/scratch/~，很大"),
    ("缓存在 /scratch/anna里", "缓存在 */~里"),
    ("来自anna/dem.tif", "来自~/dem.tif"),
    ("见https://x.org/anna，来自anna/dem.tif",
     "见https://x.org/anna，来自~/dem.tif"),
    # a name below the configuration
    ("数据/地形/2016/dem.tif", None), ("./数据/地形/2016/dem.tif", None),
    ("雨和/或雪, 3 m/s", None)])
def test_a_path_in_a_sentence_without_spaces(tmp_path, monkeypatch, text,
                                             said):
    """As in Chinese: a letter can stand right before a path."""
    monkeypatch.setattr(Path, "home", lambda: Path("/home/anna"))
    monkeypatch.setattr("getpass.getuser", lambda: "anna")
    clean = Paths.of(tmp_path / "out", tmp_path,
                     {"dem": {"path": "/data/dem.tif"}})
    assert clean(text) == (text if said is None else said.replace(
        "*", "\N{HORIZONTAL ELLIPSIS}"))


@pytest.mark.parametrize("text, said", [
    ("/mnt/disk/home/bob", "~"), ("/mnt/c/Users/bob is full", "~ is full"),
    ("in /Volumes/Macintosh HD/Users/bob, twice", "in ~, twice"),
    ("/home/alice/home/bob and /media/usb//home//bob", "~ and ~"),
    (r"D:\Backup\Users\Jane Doe", "~"), (r"\\server\home\bob", "~"),
    ("'C:\\\\Users\\\\bob'", "'~'"),
    ("file:///home/bob", "~"), ("sftp://h/data/Users/bob: gone", "~: gone"),
    ("u@h:/mnt/x/home/bob", "~"), ("~bob/home/eve", "~"),
    (r"C:\Users\Jane Doe and /srv/x/a.tif", "~ */a.tif"),
    (r"in C:\Users\Jane (old), twice", "in ~, twice"),
    (r"C:\Users\Dr. Jane Doe\secret\x.tif", "*/x.tif"),
    (r"C:\Users\[bob]见/home/eve，C:\Users\[bob]/x.tif", "~，*/x.tif"),
    (r"C:\Users\bob D:\Users\eve，在 /srv/x/a.tif", "~ ~，在 */a.tif"),
    (r"in C:\Users\bob /data/x/dem.tif", "in ~ */dem.tif"),
    # and the folders of one, or of nobody
    ("/mnt/disk/home/bob/x.tif", "*/x.tif"), (r"D:\Users\bob\x", "*/x"),
    (r"C:\Users\bob's data\x\y.tif", "*/y.tif"), ("/mnt/home", "*/home"),
    (r"D:\runs\bob\x.tif and a/b.tif", "*/x.tif and a/b.tif"),
    ("/mnt/x/home/ is empty", "*/ is empty"),
    ("/mnt/x/homes/a.tif", "*/a.tif"), ("/srv/myhome/x", "*/x"),
    ("https://x.org/home/bob", "https://x.org/home/bob")])
def test_the_folder_of_a_person_at_the_end_of_a_path(tmp_path, text, said):
    """Wherever `home` is: on another disk, on a server, in Windows as Linux
    sees it. The page had the name of the person as the last part."""
    out = tmp_path / "runs" / "out"
    clean = Paths.of(out, tmp_path / "case", {"path": "/data/x/dem.tif"})
    assert clean(text) == said.replace("*", "\N{HORIZONTAL ELLIPSIS}")
    assert clean(rf"C:\Users\bob {out}/x") == \
        "~ \N{HORIZONTAL ELLIPSIS}/out/x"


@pytest.mark.parametrize("mark", "，。；：、！？")
def test_the_name_of_a_person_ends_at_a_chinese_mark(tmp_path, mark):
    clean = Paths.of(tmp_path / "out", tmp_path)
    for path in "/home/张三", r"C:\Users\张三 李四", tmp_path, "/mnt/x/home/a":
        assert clean(f"在{path}{mark}很大") == \
            f"在{'.' if path is tmp_path else '~'}{mark}很大"


@pytest.mark.parametrize("text", [
    "https://www.mrlc.gov/data/legends", "../data/dem.tif", "~/data/dem.tif",
    "given/data/dem.tif", "./data/dem.tif", "见./data/dem.tif",
    "见../data/dem.tif", "1/data/dem.tif"])
def test_a_known_folder_is_no_part_of_another_name(tmp_path, text):
    """The configuration names /data/soil.tif. The address of a source was
    https://www.mrlc.gov…/legends then."""
    clean = Paths.of(tmp_path / "out", tmp_path, {"path": "/data/soil.tif"})
    assert clean(text) == text
    assert clean(f"{text}, /data/soil.tif") == \
        f"{text}, \N{HORIZONTAL ELLIPSIS}/soil.tif"
    assert clean(f"{tmp_path}/out/data/x and 在/data/soil.tif") == \
        "./out/data/x and 在\N{HORIZONTAL ELLIPSIS}/soil.tif"


@pytest.mark.parametrize("text, said", [
    ("copied /srv/raw/dem to /home/bob/x/dem", "copied */dem to */dem"),
    ("copied /srv/raw/dem to +/runs/dem", "copied */dem to ./runs/dem"),
    ("/srv/raw/out and /mnt/x/b.nc differ", "*/out and */b.nc differ"),
    ("/srv/raw/out and /data/x/b.nc", "*/out and */b.nc"),
    ("/srv/raw/out and ~/x/b.nc", "*/out and ~/x/b.nc"),
    ("/srv/raw/out and ./x/b.nc", "*/out and ./x/b.nc"),
    ("/srv/raw/out (old) ../x/b.nc", "*/out (old) ../x/b.nc"),
    (r"/media/x/out is in C:\Users\bob\b.nc", "*/out is in */b.nc"),
    (r"C:\Users\bob\out is in /media/x/b.nc", "*/out is in */b.nc"),
    ("/srv/raw/out and u@host:/mnt/x/b.nc", "*/out and */b.nc"),
    (r"C:\runs\out and ..\x\b.nc", r"*/out and ..\x\b.nc"),
    # and one with a space in it
    ("/srv/my raw data/out in /home/bob", "*/out in ~"),
    ("/srv/raw and more/.x/b.nc", "*/b.nc"), ("/srv/my .x/b.nc", "*/b.nc")])
def test_two_paths_in_one_sentence(tmp_path, text, said):
    """The page had */b.nc for "/srv/raw/out and /mnt/x/b.nc"."""
    clean = Paths.of(tmp_path / "out", tmp_path, {"path": "/data/x/dem.tif"})
    assert clean(text.replace("+", str(tmp_path))) == \
        said.replace("*", "\N{HORIZONTAL ELLIPSIS}")


@pytest.mark.parametrize("text, said", [
    ("cc -I/home/bob/nc/include -L/home/bob/nc/lib", "cc -I*/include -L*/lib"),
    ("cc -I/data/x/include -L/data/x/lib", "cc -I*/include -L*/lib"),
    ("CFLAGS='-I/srv/y/include' make", "CFLAGS='-I*/include' make"),
    ("-L/srv/y/lib", "-L*/lib"), ("用-I/data/x/include编译", "用-I*/include编译"),
    ("tar -xzf/data/x/a.tgz -C/home/bob", "tar -xzf*/a.tgz -C~"),
    (r"cc -IC:\Users\bob\x\include", "cc -I*/include"),
    (r"cc -I\\server\bob\include", "cc -I*/include"),
    (r"C:\Users\bob -L/home/eve/x/lib", "~*/lib"),
    ("cc -IC:/nc/4/include -L~bob/x/lib", "cc -I*/include -L*/lib"),
    # and what is none
    ("see old-b/data/x/dem.tif", "see old-b/data/x/dem.tif"),
    ("see ./-b/data/x/dem.tif", "see ./-b/data/x/dem.tif"),
    ("-7 m/s, or -km/h", "-7 m/s, or -km/h"),
    ("https://x.org/-b/data/x", "https://x.org/-b/data/x")])
def test_a_path_right_behind_an_option(tmp_path, text, said):
    """How a program was compiled is a line that somebody copies."""
    clean = Paths.of(tmp_path / "out", tmp_path, {"path": "/data/x/dem.tif"})
    assert clean(text) == said.replace("*", "\N{HORIZONTAL ELLIPSIS}")


@pytest.mark.parametrize("text, said", [
    # in a folder that the configuration names
    ("-/home/alice/gis/soil.tif，重投影", "-*/soil.tif，重投影"),
    ("1./home/alice/gis/soil.tif，重投影", "1.*/soil.tif，重投影"),
    ("土壤图-/home/alice/gis/soil.tif", "土壤图-*/soil.tif"),
    ("DEM-/data/clients/acme/dem.tif", "DEM-*/dem.tif"),
    ("a./data/clients/acme/dem.tif", "a.*/dem.tif"),
    ("the DEM.../data/clients/acme/dem.tif", "the DEM...*/dem.tif"),
    ("old--/data/clients/acme", "old--*"),
    # and in one that it does not name
    ("-/home/bob/x/y.tif", "-*/y.tif"), ("- /srv/x/y.tif", "- */y.tif"),
    ("--/srv/x/y.tif, 3 m", "--*/y.tif, 3 m"),
    ("土壤图-/srv/x/y.tif", "土壤图-*/y.tif"),
    ("1./srv/x/y.tif 2./home/bob", "1.*/y.tif 2.~"),
    ("图12./srv/x/y.tif", "图12.*/y.tif"), ("1.2./srv/x/y.tif", "1.2.*/y.tif"),
    (r"-C:\Users\bob\x\y.tif", "-*/y.tif"),
    (r"1.\\server\bob\y.tif", "1.*/y.tif"),
    ("-~bob/x/y.tif", "-*/y.tif"), (".../home/bob/x/y.tif", "...*/y.tif"),
    ("见.../srv/x/y.tif, a...../srv/x/y.tif", "见...*/y.tif, a.....*/y.tif"),
    ("/home/bob/.../y.tif", "*/y.tif"),
    ("_/srv/x/y.tif_", "_*/y.tif_"), ("__/srv/x/y.tif__", "__*/y.tif__"),
    # behind a word or in another path, if the folder is that of a person
    ("from/home/alice/gis/soil.tif", "from*/soil.tif"),
    ("图1/home/alice/gis/soil.tif", "图1*/soil.tif"),
    ("已裁剪./home/alice/gis/soil.tif", "已裁剪.*/soil.tif"),
    ("_/home/alice/gis/soil.tif_", "_*/soil.tif_"),
    ("nas01/mnt/lab/dem.tif", "nas01*/dem.tif"),
    ("-1/home/alice/gis/soil.tif", "-1*/soil.tif"),
    ("from/cluster/home/carl/b.tif", "from*/b.tif"),
    ("from/cluster/home/bob/x.tif", "from*/x.tif"),
    ("../../home/alice/gis/soil.tif", "../..*/soil.tif"),
    ("~/old/x-1.d/home/alice/gis/a/b.tif", "~/old/x-1.d*/b.tif"),
    ("a/home/alice/gis/b/home/alice/gis/c.tif", "a*/c.tif"),
    ("/srv/old/home/alice/gis/soil.tif", "*/soil.tif"),
    ("https://x.org/home/alice/gis/a", None),
    # for anything else it can be a name that goes on
    ("given/data/clients/acme/x.tif", None), ("1./2. = 0.5", None),
    ("given/srv/myhome/x.tif", None),
    ("v1./srv/x/y.tif", None), ("-/-", None), ("1.~2 m", None),
    ("./.../srv/x", None)])
def test_a_path_right_behind_the_mark_of_a_list(tmp_path, text, said):
    """Or behind a word: only a space is missing. The page had the whole path
    with the name of the person (review of #89)."""
    clean = Paths.of(tmp_path / "out", tmp_path, {
        "dem": {"path": "/data/clients/acme/dem.tif"},
        "soil": {"path": "/home/alice/gis/soil.tif"},
        "more": [{"path": path} for path in (
            "/mnt/lab/dem.tif", "/cluster/home/carl/a.tif",
            "/cluster/home/a.tif", "/srv/myhome/a.tif")]})
    assert clean(text) == (text if said is None else said.replace(
        "*", "\N{HORIZONTAL ELLIPSIS}"))


@pytest.mark.parametrize("text, said", [
    ("高程：/srv/x/dem.tif；土壤：/lab/y/soil.tif",
     "高程：*/dem.tif；土壤：*/soil.tif"),
    ("见 /srv/x/dem.tif，/lab/y/soil.tif", "见 */dem.tif，*/soil.tif"),
    ("高程：/data/x/dem.tif；土壤：/home/alice/soil.tif；植被：/lab/z/a.tif，很大",
     "高程：*/dem.tif；土壤：*/soil.tif；植被：*/a.tif，很大"),
    ("见/data/x/a.tif，/data/x，m/s", "见*/a.tif，*，m/s"),
    ("高程：/srv/x/dem.tif；土壤：../y/soil.tif",
     "高程：*/dem.tif；土壤：../y/soil.tif"),
    ("高程：/srv/x/dem.tif；土壤：./y/soil.tif",
     "高程：*/dem.tif；土壤：./y/soil.tif"),
    ("高程：/srv/x/dem.tif；土壤：~/y/soil.tif",
     "高程：*/dem.tif；土壤：~/y/soil.tif"),
    ("高程：/srv/x/dem.tif；土壤：~bob/y/soil.tif",
     "高程：*/dem.tif；土壤：*/soil.tif"),
    ("高程：/srv/x/dem.tif；土壤：+/soil.tif", "高程：*/dem.tif；土壤：./soil.tif"),
    (r"在D:\x\dem.tif；土壤：/lab/y/soil.tif", "在*/dem.tif；土壤：*/soil.tif"),
    (r"见 /srv/x/dem.tif，\\server\y\soil.tif", "见 */dem.tif，*/soil.tif"),
    (r"在D:\x\dem.tif，\\server\y\soil.tif", "在*/dem.tif，*/soil.tif"),
    (r"在C:\Users\alice，/srv/x/a.tif", "在~，*/a.tif"),
    (r"在C:\Users\alice\x.tif，/srv/x/a.tif", "在*/x.tif，*/a.tif"),
    # behind a letter only what is known and what is a person's
    ("高程来自/data/x/dem.tif，土壤来自/data/x/soil.tif。",
     "高程来自*/dem.tif，土壤来自*/soil.tif。"),
    ("高程：/srv/x/dem.tif，土壤来自/data/x/soil.tif、/home/bob",
     "高程：*/dem.tif，土壤来自*/soil.tif、~"),
    ("高程：/srv/x/dem.tif，很大，土壤来自/home/bob/y/soil.tif",
     "高程：*/dem.tif，很大，土壤来自*/soil.tif"),
    ("高程：/srv/x/dem.tif，土壤来自+/soil.tif、../a.tif",
     "高程：*/dem.tif，土壤来自./soil.tif、../a.tif"),
    ("高程：/srv/x/dem.tif，土壤来自图1/home/bob/soil.tif", "高程：*/soil.tif"),
    ("高程：/srv/x/dem.tif，土壤来自~bob/soil.tif",
     "高程：*/dem.tif，土壤来自*/soil.tif"),
    ("高程：/srv/x/dem.tif，土壤来自/lab/y/soil.tif", "高程：*/soil.tif"),
    # and more of the sentence
    ("风速：/srv/x/wind.nc，单位 m/s", "风速：*/wind.nc，单位 m/s"),
    ("风速来自/data/x/wind.nc，单位 m/s，见 a/b.txt",
     "风速来自*/wind.nc，单位 m/s，见 a/b.txt"),
    # a name can have a mark in it, but not at its end
    ("/srv/甲，乙/x/a.tif", "*/a.tif"), ("/srv/甲，乙 丙/x/a.tif", "*/a.tif"),
    ("/srv/甲，乙/数据/home/bob/a.tif", "*/a.tif"),
    (r"D:\甲，乙\~x\a.tif", "*/a.tif"),
    (r"在C:\Users\[张三]，李四\x\a.tif", "在*/a.tif"),
    ("/srv/甲，/x/a.tif", "*/甲，*/a.tif")])
def test_two_paths_in_one_chinese_sentence(tmp_path, text, said):
    """What was between them was gone, and the soil map stood there as the
    source of the elevation (review of #89)."""
    clean = Paths.of(tmp_path / "out", tmp_path, {"path": "/data/x/dem.tif"})
    assert clean(text.replace("+", str(tmp_path))) == \
        said.replace("*", "\N{HORIZONTAL ELLIPSIS}")


def test_an_output_in_a_chinese_sentence(tmp_path):
    out, gone = tmp_path / "runs" / "out", "\N{HORIZONTAL ELLIPSIS}"
    clean = Paths.of(out, tmp_path / "case")
    assert clean(f"高程：/srv/x/dem.tif，结果在{out}/dhsvm/x.bin") == \
        f"高程：{gone}/dem.tif，结果在{gone}/out/dhsvm/x.bin"


def test_known_folders_that_are_in_each_other(tmp_path):
    odd, gone = tmp_path / "Jane O'Neill", "\N{HORIZONTAL ELLIPSIS}"
    clean = Paths.of(tmp_path / "runs" / "data", tmp_path / "home", {
        "a": "/data/x/a.tif", "b": "/data/b.tif", "c": f"{odd}/c.tif",
        "d": "dem.tif"})
    assert clean("/data/x/data/y.tif") == f"{gone}/y.tif"
    assert clean(f"file://{odd}/y.tif") == f"{gone}/y.tif"
    # the output, and a configuration that lies in a folder `home`
    assert clean(f"{tmp_path}/runs/data/x/y.bin") == f"{gone}/data/x/y.bin"
    (tmp_path / "home").mkdir()
    (tmp_path / "home" / "dem.tif").touch()
    clean = Paths.of(tmp_path / "a\\1", tmp_path / "home", {
        "d": "./dem.tif", "e": "./eve"})
    assert clean(f"{tmp_path}/home/dem.tif, {tmp_path}/home/eve") == \
        "./dem.tif, ./eve"
    # a name that is no template
    assert clean(f"{tmp_path}/a\\1/x") == f"{gone}/a\\1/x"


@pytest.mark.parametrize("real, link", [
    ("home", "case"), ("case", "home"), ("Users", "home")])
def test_a_configuration_in_a_folder_home_that_is_a_link(tmp_path, real, link):
    """What lies beside it is no person."""
    (tmp_path / real).mkdir()
    (tmp_path / link).symlink_to(tmp_path / real)
    clean = Paths.of(tmp_path / "out", tmp_path / link, {
        "d": "./dem.tif", "e": "./eve"})
    for base in tmp_path / real, tmp_path / link:
        assert clean(f"{base}/dem.tif, {base}/eve") == "./dem.tif, ./eve"


def test_a_home_on_another_disk_is_not_that_of_the_user(tmp_path,
                                                        monkeypatch):
    monkeypatch.setattr(Path, "home", lambda: Path("/home/anna"))
    clean = Paths.of(tmp_path / "out", tmp_path, {
        "path": "/mnt/disk/home/dem.tif"})
    assert clean("/mnt/disk/home/anna/x.tif, /home/anna/x.tif") == \
        "\N{HORIZONTAL ELLIPSIS}/x.tif, ~/x.tif"


def test_a_known_folder_ends_at_a_chinese_mark(tmp_path):
    """And one that begins like it is another one."""
    case, gone = tmp_path / "case", "\N{HORIZONTAL ELLIPSIS}"
    clean = Paths.of(case / "out", case, {"path": f"{tmp_path}/甲/dem.tif"})
    assert clean(f"在{case}，见{case}/out；很大") == "在.，见./out；很大"
    assert clean(f"在{tmp_path}/甲。") == f"在{gone}。"
    assert clean(f"in {tmp_path}/甲乙/x/a.tif") == f"in {gone}/a.tif"


def test_a_source_that_looks_like_a_path_stays(tmp_path, monkeypatch):
    """The command can be given in the folder of the case. The source of a
    map is still no path below it."""
    monkeypatch.chdir(tmp_path)
    clean = Paths.of("out", ".", {"source": "pnnl/DHSVM, input/dem.bin",
                                  "path": "../Anna Maria/dem.tif"})
    assert clean("pnnl/DHSVM, input/dem.bin") == "pnnl/DHSVM, input/dem.bin"
    assert clean(f"{tmp_path}/out/dhsvm and {tmp_path}/dem.tif") == \
        "./out/dhsvm and ./dem.tif"
    assert clean(f"{tmp_path.parent}/Anna Maria/dem.tif") == \
        "\N{HORIZONTAL ELLIPSIS}/dem.tif"


def test_a_folder_that_is_reached_by_a_link(tmp_path):
    """Some files name the place behind it."""
    real, link = tmp_path / "Anna Maria", tmp_path / "link"
    real.mkdir()
    link.symlink_to(real)
    clean = Paths.of(link / "out", link)
    for folder in (real, link):
        assert clean(f"{folder}/out/dhsvm, {folder}/a.tif") == \
            "./out/dhsvm, ./a.tif"
    # and where only the output is
    clean = Paths.of(link / "out", tmp_path / "case")
    for folder in (real, link):
        assert clean(f"{folder}/out/dhsvm") == \
            "\N{HORIZONTAL ELLIPSIS}/out/dhsvm"


@pytest.mark.parametrize("folder, said", [
    ("out", "./out"), ("runs/one/out", "./runs/one/out"), (".", "."),
    ("../out", "\N{HORIZONTAL ELLIPSIS}/out"),
    ("../../Anna Maria/first out", "\N{HORIZONTAL ELLIPSIS}/first out")])
def test_the_output_is_told_as_it_is_seen_from_the_configuration(
        tmp_path, folder, said):
    """It was called ".", as the folder of the configuration is. A reader of
    ./dhsvm/output, who had just gone into out/dhsvm, looked for it there
    (T19, the third reader)."""
    base = tmp_path / "cases" / "Jane Doe"
    base.mkdir(parents=True)
    there = (base / folder).resolve()
    clean = Paths.of(base / folder, base)
    assert clean(f"the output directory {there}/dhsvm/output exists") == \
        f"the output directory {said}/dhsvm/output exists"
    assert clean(f"{base}/given/dem.tif") == "./given/dem.tif"
    # also where the configuration names a file in it
    clean = Paths.of(base / folder, base, {"wader": f"{folder}/wader.json"})
    assert clean(f"{there}/dhsvm/output/x.bin and {there}/wader.json") == \
        f"{said}/dhsvm/output/x.bin and {said}/wader.json"


def test_a_case_in_the_root_of_a_disk():
    clean = Paths({Path("/"): "."})
    assert clean("m s-1 or 3 / 4") == "m s-1 or 3 / 4"


def test_the_page_stands_alone():
    made = page("camp <b>", [para("x")])
    assert made.startswith("<!DOCTYPE html>\n<html lang=\"en\">")
    assert "<title>camp &lt;b&gt;</title>" in made
    for word in ("<script", "http://", "https://", "url(", "@import",
                 "<link"):
        assert word not in made
