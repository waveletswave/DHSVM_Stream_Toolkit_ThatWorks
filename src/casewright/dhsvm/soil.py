"""DHSVM's soil class map and the class entries of [SOILS].

soil class map   one unsigned byte for each cell of the grid, rows from
                 north to south: the class of the cell, counted from 1
[SOILS]          `Number of Soil Types`, then 17 entries for each class

What DHSVM does with them (source, at e6f333d):

- It reads 17 keys for a class, `Soil Description` to `Thermal Capacity`
  (InitTables.c:81-99). `Residual Water Content` and `Mannings n`, which
  PNNL's examples carry, are not among them and are not written.
- A line of a layered key must hold as many numbers as the class has layers,
  no more and no fewer (GetInit.c:311-327).
- A class has `Number of Soil Layers` layers, a cell as many as its
  vegetation class has root zones; the two are never compared
  (InitTables.c:160-162, 377). The standard case has one set of layers, and
  the vegetation classes take the same.
- The class of every cell of the grid is looked up, outside the basin too
  (InitTerrainMaps.c:318-322). A number above the number of classes stops
  DHSVM (InitTerrainMaps.c:232-233); 0 does not, and the cell takes its
  values from the memory before the table.
- DHSVM stops when porosity is below field capacity or field capacity below
  the wilting point (InitTables.c:233-236). It accepts porosity equal to
  field capacity and then computes 0/0 for the water table
  (WaterTableDepth.c:128, 137), so the equal case is refused here, on the
  numbers as DHSVM holds them: 4-byte floats.
- `Capillary Drive` is read only with `Infiltration = DYNAMIC`
  (InitTables.c:151-155). It is written always.
- The thermal values are used only with `Sensible Heat Flux = TRUE`
  (MassEnergyBalance.c:558-577, SensibleHeatFlux.c:65-105).

Numbers are written in full, without exponents.
"""

import numpy as np

from casewright.standard_case import MAX_SOIL_CLASSES

# DHSVM's keys in the order of its table, and the values of the standard
# case behind them.
KEYS = (
    ("Lateral Conductivity", "lateral_conductivity"),
    ("Exponential Decrease", "exponential_decrease"),
    ("Depth Threshold", "depth_threshold"),
    ("Maximum Infiltration", "maximum_infiltration"),
    ("Capillary Drive", "capillary_drive"),
    ("Surface Albedo", "surface_albedo"),
    ("Number of Soil Layers", None),
    ("Porosity", "porosity"),
    ("Pore Size Distribution", "pore_size_distribution"),
    ("Bubbling Pressure", "bubbling_pressure"),
    ("Field Capacity", "field_capacity"),
    ("Wilting Point", "wilting_point"),
    ("Bulk Density", "bulk_density"),
    ("Vertical Conductivity", "vertical_conductivity"),
    ("Thermal Conductivity", "thermal_conductivity"),
    ("Thermal Capacity", "thermal_capacity"),
)


class SoilFileError(Exception):
    """The soil cannot be written for DHSVM."""


def soil_entries(soil):
    """The lines of [SOILS] that describe the classes of ``soil``."""
    count = len(soil.classes)
    if not 1 <= count <= MAX_SOIL_CLASSES:
        raise SoilFileError(f"DHSVM has soil classes 1 to "
                            f"{MAX_SOIL_CLASSES}; this case has {count}")
    layers = len(soil.layers)
    lines = [f"Number of Soil Types = {count}"]
    for number, item in enumerate(soil.classes, start=1):
        written = {name: _numbers(item.values[name])
                   for _, name in KEYS if name}
        _check(item.name, written)
        lines += ["", f"Soil Description {number} = {item.name}"]
        for key, name in KEYS:
            value = str(layers) if name is None else " ".join(written[name])
            lines.append(f"{key} {number} = {value}")
    return lines


def write_soil_map(case, path):
    """Write the soil class map of ``case`` as DHSVM reads it."""
    if case.soil is None:
        raise SoilFileError("the case has no soil")
    classes = case.fields["soil_class"].values
    count = len(case.soil.classes)
    if classes.dtype != "uint8" or classes.shape != case.grid.shape or (
            (classes < 1) | (classes > count)).any():
        raise SoilFileError("every cell of the grid needs a soil class "
                            f"from 1 to {count}, as one byte")
    classes.tofile(path)


def _numbers(value):
    """A value of a class as DHSVM's numbers: text without an exponent."""
    return [np.format_float_positional(v, trim="-")
            for v in (value if isinstance(value, list) else [value])]


def _check(name, written):
    """Compare the written numbers as DHSVM will."""
    porosity, capacity, wilting = (
        [np.float32(v) for v in written[key]]
        for key in ("porosity", "field_capacity", "wilting_point"))
    for layer, (p, f, w) in enumerate(zip(porosity, capacity, wilting),
                                      start=1):
        if not (p > f and f >= w):
            raise SoilFileError(
                f"soil class {name}, layer {layer}: DHSVM needs porosity "
                f"above field capacity and field capacity at least the "
                f"wilting point; it would read {p:g}, {f:g} and {w:g}")
