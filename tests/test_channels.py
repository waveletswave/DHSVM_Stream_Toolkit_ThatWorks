"""Slope, size and cut depth of the channels, short reaches, stream files."""

import numpy as np
import pytest
import yaml
from rasterio.crs import CRS
from test_config import GOOD, changed
from test_routing import both_engines, configuration

from casewright.channels import (CUT_FRACTION, REGIONS, HydraulicGeometry,
                                 bank_cut_depths, cut_depths, reach_slopes)
from casewright.cli import main
from casewright.config import load_config, parse_config
from casewright.dhsvm.streams import StreamFileError, write_streams
from casewright.grid import RegularGrid
from casewright.network import build_network
from casewright.routing import downstream_cell, route
from casewright.standard_case import read_case
from casewright.terrain import terrain_case

CELL = 10.0


def forked(shortest=0.0, to="south"):
    """A river in column 10 that flows south, one metre per cell. A channel
    enters it from both sides in almost every row, so that each of its
    reaches is one cell long. ``to`` turns it."""
    rows, cols = np.mgrid[0:41, 0:21].astype(float)
    dem = 200 - rows + 8 * np.abs(cols - 10)
    dem[20, :10] = 180 + (10 - np.arange(10)) * 0.5
    dem[22, 11:] = 178 + (np.arange(11, 21) - 10) * 0.5
    dem = {"south": dem, "north": dem[::-1], "east": dem.T,
           "west": dem.T[:, ::-1]}[to].copy()
    grid = RegularGrid(CRS.from_epsg(32617), 5e5, 4e6, CELL, CELL, *dem.shape)
    flow = route(dem.astype("float32"), grid, 800.0)
    mask = np.ones(dem.shape, dtype=bool)
    return dem, flow, build_network(flow, mask, dem, grid, ("dem",), shortest)


def sized(network):
    reaches = network.reaches
    reaches["slope"] = 0.01
    reaches["width"] = 2.0
    reaches["bank_height"] = 0.1 + 0.1 * np.arange(len(reaches))
    reaches["manning_n"] = 0.045
    return network


def soil_of(network, depth=1.0):
    return np.full((41, 21), depth, dtype="float32")


# ------------------------------ slope ----------------------------------
def test_slope_is_drop_over_length():
    dem, flow, network = forked()
    slopes = reach_slopes(network, dem, lambda r, c: downstream_cell(
        flow.direction, r, c), 1e-4)
    first = network.channel_cells.groupby("reach_id").first()
    river = network.reaches.reach_id.map(first.col).to_numpy() == 10
    assert river.sum() == 41
    assert slopes[river][:-1] == pytest.approx(0.1)
    # the last is a single cell from which the flow leaves the grid
    assert slopes[river][-1] == 1e-4
    # the banks: 8 m per cell, and two channels of 0.5 m with a step
    assert np.median(slopes[~river]) == pytest.approx(0.8)


def test_a_reach_that_rises_gets_the_smallest_slope():
    dem, flow, network = forked()
    assert reach_slopes(network, dem[::-1], lambda r, c: downstream_cell(
        flow.direction, r, c), 2e-4).min() == 2e-4


def test_the_end_of_the_flow():
    """Without a next cell the last step has no drop and no length."""
    dem, _, network = forked()
    slopes = reach_slopes(network, dem, lambda r, c: None, 1e-4)
    cells = network.channel_cells.groupby("reach_id")
    for reach, slope in zip(network.reaches.reach_id, slopes):
        part = cells.get_group(reach)
        if len(part) > 1 and (part.col == 10).all():
            assert slope == pytest.approx(0.1)
        if len(part) == 1:
            assert slope == 1e-4


# ------------------------------- size ----------------------------------
def test_hydraulic_geometry():
    us = REGIONS["conterminous_us"]
    assert us.width_at(1e6) == pytest.approx(2.70)
    assert us.depth_at(100e6) == pytest.approx(0.30 * 100 ** 0.213)
    assert HydraulicGeometry((1, 0.5), (2, 0)).width_at([4e6])[0] == 2
    for name, region in REGIONS.items():
        assert region.width_at(1e6) > region.depth_at(1e6), name


# ----------------------------- cut depth -------------------------------
def test_cut_depth_is_a_part_of_the_soil_depth():
    _, _, network = forked()
    sized(network)
    soil = soil_of(network, 0.5)
    soil[30:] = 2.0
    cells = network.channel_cells
    depth = cut_depths(network, soil)
    assert depth == pytest.approx(
        CUT_FRACTION * np.where(cells.row >= 30, 2.0, 0.5))
    bank = bank_cut_depths(network, soil)
    assert (bank <= depth).all()
    assert bank.min() == pytest.approx(0.1)
    for fraction in (0, 1.1, float("nan")):
        with pytest.raises(ValueError, match="a part of the soil depth"):
            cut_depths(network, soil, fraction)
    soil[cells.row[0], cells.col[0]] = np.nan
    with pytest.raises(ValueError, match="1 channel cells have no soil"):
        cut_depths(network, soil)


# --------------------------- short reaches -----------------------------
@pytest.mark.parametrize("to", ["south", "north", "east", "west"])
@pytest.mark.parametrize("shortest", [25.0, 50.0, 300.0])
def test_short_reaches_are_joined_to_the_one_above(to, shortest):
    """In every direction of flow: reaches are visited in another order."""
    _, flow, before = forked(to=to)
    _, _, after = forked(shortest, to)
    assert before.reaches.length.min() < shortest
    assert len(after.reaches) < len(before.reaches)
    # the same cells, each once, and the same outlet and total length
    where = ["row", "col", "length", "azimuth"]
    a, b = (n.channel_cells[where].sort_values(["row", "col"])
            .reset_index(drop=True) for n in (before, after))
    assert a.equals(b)
    assert (after.outlets[["row", "col"]].to_numpy()
            == before.outlets[["row", "col"]].to_numpy()).all()
    assert after.reaches.length.sum() == pytest.approx(
        before.reaches.length.sum())
    # what is still short starts at a channel head: no channel cell flows
    # into its first cell
    cells = after.channel_cells
    fed = {downstream_cell(flow.direction, int(r), int(c))
           for r, c in zip(cells.row, cells.col)}
    first = cells[cells.sequence == 0].set_index("reach_id")
    for reach in after.reaches.itertuples():
        start = first.loc[reach.reach_id]
        assert reach.length >= shortest or (start.row, start.col) not in fed
    # every reach is one unbroken way, and enters a later one
    for _, part in cells.groupby("reach_id"):
        way = part.sort_values("sequence")[["row", "col"]].to_numpy()
        assert [downstream_cell(flow.direction, *map(int, c))
                for c in way[:-1]] == [tuple(c) for c in way[1:]]
    down = after.reaches.downstream_id
    assert ((down == 0) | (down > after.reaches.reach_id)).all()
    # a reach took those above it only until it was long enough: without
    # the last one it took, the one at its top, it is shorter than the limit
    was = {(r, c): i for r, c, i in zip(before.channel_cells.row,
                                        before.channel_cells.col,
                                        before.channel_cells.reach_id)}
    joined = 0
    for _, part in cells.groupby("reach_id"):
        part = part.sort_values("sequence")
        pieces = np.array([was[cell] for cell in zip(part.row, part.col)])
        if len(set(pieces)) > 1:
            joined += 1
            assert part.length[pieces != pieces[0]].sum() < shortest
    assert joined


def test_a_row_of_short_reaches_does_not_become_one():
    """The river has 41 reaches of one cell, 10 m each. With a limit of 25 m
    three of them make a reach, counted from the outlet; the two that are
    left at the channel head stay short."""
    def river(network):
        cells = network.channel_cells
        return sorted(cells[cells.col == 10].groupby("reach_id").length.sum())

    _, _, before = forked()
    _, _, after = forked(shortest=25.0)
    assert river(before) == pytest.approx([10] * 41)
    assert river(after) == pytest.approx([20] + [30] * 13)


# ---------------------------- stream files -----------------------------
def test_stream_files(tmp_path):
    _, _, network = forked()
    sized(network)
    network.reaches["bank_height"] = 0.301
    network.reaches.loc[0, "bank_height"] = 0.299       # the same centimetre
    network.reaches.loc[1, "bank_height"] = 0.5
    soil = soil_of(network)
    network.channel_cells["cut_depth"] = cut_depths(network, soil)
    write_streams(network, soil, CELL**2, tmp_path, save={1: "head"})
    text = {name: (tmp_path / f"stream.{name}.dat").read_text()
            for name in ("class", "network", "map")}
    assert not any("e+" in t or "e-" in t for t in text.values())
    classes = [x.split() for x in text["class"].splitlines()[1:]]
    assert [c[2] for c in classes] == ["0.30", "0.50"]
    rows = [x.split() for x in text["network"].splitlines()]
    assert len(rows) == len(network.reaches)
    assert [r[4] for r in rows[:3]] == ["1", "2", "1"]
    assert rows[0][-2:] == ["SAVE", '"head"']
    assert sum("SAVE" in r for r in rows) == 1 + len(network.outlets)
    cells = [x.split() for x in text["map"].splitlines()[1:]]
    assert len(cells) == len(network.channel_cells)
    assert {c[4] for c in cells} == {"0.9500"}
    with pytest.raises(StreamFileError, match=r"no reach \[999\]"):
        write_streams(network, soil, CELL**2, tmp_path, save={999: "x"})


def test_a_channel_takes_at_most_most_of_its_cell(tmp_path):
    """DHSVM would go on with a negative share of soil."""
    _, _, network = forked()
    sized(network)
    soil = soil_of(network)
    network.channel_cells["cut_depth"] = 0.5
    assert write_streams(network, soil, CELL**2, tmp_path) == []
    network.reaches.loc[network.reaches.index[-3:], "width"] = 12.0
    wide = network.channel_cells.reach_id.isin(network.reaches.reach_id[-3:])
    notes = write_streams(network, soil, CELL**2, tmp_path)
    assert len(notes) == 1
    assert notes[0].startswith(f"{wide.sum()} of {len(wide)} channel cells")
    assert "up to 1.20 times" in notes[0]
    rows = np.loadtxt(tmp_path / "stream.map.dat", skiprows=1)
    share = rows[:, 3] * rows[:, 5] / CELL**2
    assert share.max() == pytest.approx(0.9, abs=1e-3)
    assert (share > 0.89).sum() == wide.sum()
    classes = np.loadtxt(tmp_path / "stream.class.dat", skiprows=1)
    assert classes[:, 1].max() == 12.0


def test_a_cut_depth_beyond_the_soil_is_refused(tmp_path):
    _, _, network = forked()
    sized(network)
    soil = soil_of(network)
    with pytest.raises(StreamFileError, match="cut_depth is missing"):
        write_streams(network, soil, CELL**2, tmp_path)
    for depth in (1.001, 0.0, 0.00001, np.nan):
        network.channel_cells["cut_depth"] = 0.5
        network.channel_cells.loc[3, "cut_depth"] = depth
        with pytest.raises(StreamFileError, match="1 channel cells have"):
            write_streams(network, soil, CELL**2, tmp_path)
    assert not list(tmp_path.iterdir())


# --------------------------- the whole way -----------------------------
@both_engines
def test_camp_branch(engine, tmp_path):
    path = configuration(tmp_path, engine=engine)
    data = yaml.safe_load(path.read_text())
    data["channels"] = {"hydraulic_geometry": "appalachian_highlands"}
    path.write_text(yaml.safe_dump(data))
    case, notes = terrain_case(load_config(path))
    reaches, cells = case.network.reaches, case.network.channel_cells
    assert reaches.slope.between(0.01, 1).all()
    outlet = reaches[reaches.downstream_id == 0].iloc[0]
    assert outlet.bank_height == reaches.bank_height.max()
    assert outlet.bank_height == pytest.approx(
        0.26 * (outlet.drainage_area / 1e6) ** 0.287)
    assert any("extrapolated" in n for n in notes)
    assert "10.1111/jawr.12282" in \
        case.parameters["channels.hydraulic_geometry"].reason
    soil = np.full(case.grid.shape, 0.8, dtype="float32")
    cells["cut_depth"] = cut_depths(case.network, soil)
    assert write_streams(case.network, soil, case.grid.dx * case.grid.dy,
                         tmp_path / "dhsvm") == []
    assert len((tmp_path / "dhsvm" / "stream.network.dat").read_text()
               .splitlines()) == len(reaches)


def test_the_case_keeps_the_channel_properties(tmp_path):
    path = configuration(tmp_path)
    assert main(["build", str(path)]) == 0
    case = read_case(tmp_path / "out" / "standard_case")
    for name in ("slope", "width", "bank_height", "manning_n"):
        assert (case.network.reaches[name] > 0).all()


# ---------------------------- configuration ----------------------------
def test_own_hydraulic_geometry(tmp_path):
    found = parse_config(changed("channels", {
        "hydraulic_geometry": {"width": [2, 0.4], "depth": [0.2, 0.3]},
        "shortest_reach_m": 60}), tmp_path).channels
    assert found.region == "configuration"
    assert found.geometry.width == (2, 0.4)
    assert found.shortest_reach == 60
    default = parse_config(GOOD, tmp_path).channels
    assert default.region == "conterminous_us"
    assert (default.manning_n, default.min_slope, default.shortest_reach) \
        == (0.045, 1e-4, 0)
