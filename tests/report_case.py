"""A small case for the tests of the report: a day of Camp Branch for DHSVM
and EF5, and what the two leave when they have run, written by hand in their
form. No model runs here."""

import json
import os
import re
from datetime import datetime, timedelta

import numpy as np
import yaml
from test_dhsvm_input import DHSVM, camp_branch
from test_ef5 import GOOD_LOG
from test_ef5_input import EF5, WEATHER
from test_forcing import table, weather

from casewright.cli import main

STEPS, HOUR = 24, timedelta(hours=1)
START = datetime(2016, 5, 31, 19)       # on DHSVM's clock, UTC-5
AHEAD = timedelta(hours=-5)
WAVE = 100 + 40 * np.sin(np.arange(STEPS) / 4)      # m3 in an hour, outlet
RAIN = np.where(np.arange(STEPS) < 9, 0.5, 0.0)     # mm in an hour
INTO = 0.835                    # mm, the ChannelInt of the balance below
PONDS = 0.008                   # mm, its Final Surface
MOVES = -0.021                  # mm, on its way in the soil at the end
F = np.float32
BALANCE = """
  ********************************               Depth
  Runoff Final Mass Balance                        mm
  ********************************        ------------
  Total Inflow ...................        {rain:.3f}
      Precip/Inflow ..............        {rain:.3f}
      SnowVaporFlux ..............        0.000
  Total Outflow ..................        3.189
      ET .........................        2.354
      ChannelInt .................        0.835
      RoadInt ....................        0.000
  Storage Change .................        {change:.3f}
      Initial Storage ............        {first:.3f}
      Final Storage ..............        {final:.3f}
          Final SWQ ..............        0.000
          Final Soil Moisture ....        {soil:.3f}
          Final Surface ..........        0.008
          Final Road Surface .....        0.000

  Mass added to glacier ..........        0.000
  ******************************************************
  Mass Error (mm).................        {error:.3f}
"""


def build(folder, report=None, **sections):
    """`casewright build` for both models; the folder with the case, and the
    path of the configuration. The whole can be copied elsewhere."""
    path = camp_branch(folder, **{
        "models": {"dhsvm": DHSVM, "ef5": EF5}, "forcing": WEATHER,
        **sections})
    table(folder / "valley.txt", weather(STEPS, precipitation=RAIN))
    data = yaml.safe_load(path.read_text())
    data["case"]["output_dir"] = "out"
    if report is not None:
        data["report"] = report
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    return folder / "out", path


def set_report(path, report):
    """Give the configuration at ``path`` another section `report`."""
    data = yaml.safe_load(path.read_text())
    data["report"] = report
    path.write_text(yaml.safe_dump(data))


def streamflow(path, flows, start=START, step=HOUR):
    """`Streamflow.Only` of DHSVM with these flows, m3 in each step."""
    lines = ["DATE " + " ".join(flows)]
    for number, row in enumerate(zip(*flows.values())):
        stamp = f"{start + number * step:%m.%d.%Y-%H:%M:%S} "
        lines.append(stamp if number == 0 else stamp + " ".join(
            f"{value:12.5g}" for value in row) + " ")
    path.write_text("\n".join(lines) + "\n")


def run_dhsvm(folder, flows=None, rain=RAIN.sum(), error=0.001, lost=0.0):
    """What DHSVM leaves in ``folder``/output when it comes to its end. The
    lines of the balance hang together as DHSVM's do, and so does the water
    of the channels, but for ``lost``, mm. The states have the water that the
    balance says, and its two sums are off by as much: so ``error`` is what
    does not add up without their rounding too."""
    change = rain - 3.189 + error
    output, flows = folder / "output", flows or {"outlet_1": WAVE}
    streamflow(output / "Streamflow.Only", flows)
    channels(folder, {name: flow for name, flow in flows.items()
                      if name.startswith("outlet")}, lost)
    first = states(folder, change - PONDS - MOVES)
    steps(output / "Mass.Balance", [0.0] * (STEPS - 1) + [MOVES / 1000])
    (output / "Mass.Final.Balance").write_text(BALANCE.format(
        rain=rain, first=first, change=change, final=first + change,
        soil=first + change - PONDS, error=error))
    later(output, folder)


def steps(path, moves):
    """`Mass.Balance` of DHSVM (MassBalance.c:93-120), with the water that is
    on its way in the soil at the end of each step, m."""
    names = ("Date NetWaterIn1(mm) NetWaterIn2(mm) Precip(m) Snow(m) "
             "IExcess(m) Swq   Melt TotalET CanopyInt TotSoilMoist SatFlow "
             "SnowVaporFlux CanopySnowVaporFlux ChannelInt RoadInt CulvertInt "
             "PixelShortIn PixelNetShort NetShort.Layer1 NetShort.Layer2 "
             "PixelNetRadiation Tair Error")
    path.write_text(names + "\n" + "".join(
        f"{START + number * HOUR:%m/%d/%Y-%H:%M:%S} 0 0 0 0 0 0 0 0 0 0.52 "
        f"{flow:g} 0       0 0 0 0 0 0 0 0 1 2 3e-08\n"
        for number, flow in enumerate(moves)))


def states(folder, more):
    """The states of DHSVM at the end, with ``more`` mm in the soil than at
    the start, all of it below the roots of the last hundred cells, and PONDS
    on the ground. Returns the water at the start, mm, as DHSVM adds it up."""
    cells = ground(folder)
    path, = (folder / "state").glob("Soil.State.*")
    soil = np.fromfile(path, "<f4").reshape(-1, *shape_of(folder))
    first = added_up(cells, soil)[0]
    # As many steps of this sum more in each of them. So each is rounded as
    # it was at the start, and the sum is off by as much at the end.
    step = np.spacing(first)
    for row, col, layers in cells[-100:]:
        thick, share = layers[-1]
        water = soil[len(layers) - 1, row, col] * thick * share + step * round(
            more / 1000 * len(cells) / min(len(cells), 100) / step)
        soil[len(layers) - 1, row, col] = water / (thick * share)
    soil[-1] = PONDS / 1000
    end = START + STEPS * HOUR
    for name in ("Interception", "Snow"):
        old, = (folder / "state").glob(f"{name}.State.*")
        (folder / "output" / f"{name}.State.{end:%m.%d.%Y.%H.%M.%S}.bin"
         ).write_bytes(old.read_bytes())
    soil.tofile(folder / "output" / f"Soil.State.{end:%m.%d.%Y.%H.%M.%S}.bin")
    return 1000 * float(first) / len(cells)


def added_up(cells, soil):
    """The water in the soil of all ``cells``, m, as DHSVM adds it up, in one
    number of 4 bytes and one layer after the other (Aggregate.c:58-153), and
    the same in 8 bytes. As slow as it is plain: what is tested does it
    in another way."""
    short, long = F(0), 0.0
    for row, col, layers in cells:
        for i, (thick, share) in enumerate(layers):
            water = soil[i, row, col] * thick * share
            assert isinstance(water, F)
            short += water
            long += float(soil[i, row, col]) * float(thick) * float(share)
    return short, long


def ground(folder):
    """The cells of the basin along the rows, as (row, column, [(m, share)]):
    each layer of the soil, and the share of it that no channel takes away
    (channel_grid.c:290-317, 440-490, AdjustStorage.c:55-80,
    CutBankGeometry.c:75-103)."""
    given = {key.strip(): value.split("#")[0].strip() for key, _, value in (
        line.partition("=") for line in (folder / "INPUT").read_text(
            ).splitlines() if line[:1] not in ("#", "["))}

    def the_map(key, kind):
        return np.fromfile(folder / given[key], kind).reshape(
            shape_of(folder))
    depth = the_map("Soil Depth File", "<f4")
    plants = the_map("Vegetation Map File", "u1")
    area, channels_ = F(given["Grid Spacing"]) ** 2, {}
    for line in (folder / given["Stream Map File"]).read_text().splitlines():
        if line[:1] != "#":
            col, row, _, length, cut, width, *_ = line.split()
            here, cut = (int(row), int(col)), float(cut)
            if cut > depth[here]:
                cut = 0.95 * float(depth[here])
            channels_.setdefault(here, []).append(
                (float(length), cut, float(width)))
    cells = []
    for row, col in np.argwhere(the_map("Basin Mask File", "u1")):
        zones = [F(zone) for zone in given[
            f"Root Zone Depths {plants[row, col]}"].split()]
        below, top, layers = depth[row, col], F(0), []
        for zone in zones:
            below -= zone
        here = channels_.get((row, col), [])
        length = sum(part[0] for part in here)
        bank = sum(part[0] * part[1] for part in here) / (length or 1)
        water = sum(part[0] * part[2] for part in here)
        for thick in (*zones, below):
            share = 1.0
            if bank > top:
                share = 1 - water * min(1, (bank - top) / thick) / area
            layers.append((thick, F(share)))
            top += thick
        cells.append((row, col, layers))
    return cells


def shape_of(folder):
    """The rows and columns of the maps, by the input of DHSVM."""
    return tuple(int(re.search(rf"(?m)^Number of {name} += (\d+)", (
        folder / "INPUT").read_text())[1]) for name in ("Rows", "Columns"))


def channels(folder, outlets, lost=0.0):
    """What DHSVM leaves of the water in its channels: in the first line of
    `Stream.Flow` the flow of the first step, and a state at the end. They
    hold then what ran into them and not out of them, m3, but for ``lost``,
    mm."""
    first = sum(flow[0] for flow in outlets.values())
    kept = (INTO - lost) * square_metres(folder) / 1000 - sum(
        np.nansum(flow) for flow in outlets.values())
    state, = (folder / "state").glob("Channel.State.*")
    water = [line.split() for line in state.read_text().splitlines()]
    end = START + STEPS * HOUR
    (folder / "output" / f"Channel.State.{end:%m.%d.%Y.%H.%M.%S}").write_text(
        "".join(f"{reach:>12s} {float(volume) + kept / len(water):12.9g}\n"
                for reach, volume in water))
    begins, goes_on = (f"{time:%m.%d.%Y-%H:%M:%S}"
                       for time in (START, START + HOUR))
    (folder / "output" / "Stream.Flow").write_text(
        f'{begins}          0         7000 {first:12.5g}            0'
        f'            0 {first - 7000:12.5g} "Totals"\n'
        f'{goes_on}          1            0         12.5         11.5'
        '            1   "reach_1"\n')


def square_metres(folder):
    """The area of the basin by the input of DHSVM."""
    size = re.search(r"(?m)^Grid Spacing = (\S+)", (
        folder / "INPUT").read_text())[1]
    return float(size) ** 2 * int(np.fromfile(
        folder / "input" / "mask.bin", "u1").sum())


def run_ef5(folder, flows=None, missing=0, log=GOOD_LOG):
    """What EF5 leaves in ``folder`` when it comes to its end; m3 in each
    step, by gauge."""
    output, flows = folder / "output", flows or {"outlet": WAVE}
    lines = [f"{START - AHEAD + (n + 1) * HOUR:%Y-%m-%d %H:%M},{gauge},"
             f"{values[n] / 3600:.6f}"
             for n in range(STEPS) for gauge, values in flows.items()]
    (output / "discharge.csv").write_text("\n".join(lines) + "\n")
    (output / "results.json").write_text(json.dumps(
        {"missingQPE": missing, "missingQPF": 0, "runTimeSeconds": 1.5}))
    if log is not None:
        (folder / "ef5.log").write_text(log)
    later(output, folder)


def later(output, folder, seconds=100):
    """Date the files of the output after every file of the input."""
    newest = max(path.stat().st_mtime for path in folder.rglob("*")
                 if path.is_file() and output not in path.parents)
    for path in output.iterdir():
        os.utime(path, (newest + seconds,) * 2)
