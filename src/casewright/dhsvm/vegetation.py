"""DHSVM's vegetation class map and the class entries of [VEGETATION].

vegetation class map   one unsigned byte for each cell of the grid, rows
                       from north to south: the class of the cell, counted
                       from 1
[VEGETATION]           `Number of Vegetation Types`, then the entries of
                       each class that DHSVM can read

What DHSVM does with them (source, at e6f333d):

- It looks for 35 keys for a class (InitTables.c:271-306, 334-338); a key
  that is not there is an empty text. Which of them it needs depends on the
  canopy layers of the class, on two options and on the impervious fraction
  (InitTables.c:355-615):

      always                 Vegetation Description, Overstory Present,
                             Understory Present, Impervious Fraction, Number
                             of Root Zones, Root Zone Depths
      with a canopy layer    Height, Maximum Resistance, Minimum Resistance,
                             Moisture Threshold, Vapor Pressure Deficit,
                             Rpc: a number for each layer the class has, the
                             overstory first; the root fraction, the monthly
                             leaf area index and the monthly albedo of each
                             layer
      with an overstory      Fractional Coverage, Trunk Space, Aerodynamic
                             Attenuation, Max Snow Int Capacity, Mass
                             Release Drip Ratio, Snow Interception Eff; and
                             Radiation Attenuation where `Variable Light
                             Transmittance` is FALSE, or Diffuse Radiation
                             Attenuation, Monthly Light Extinction and
                             Canopy View Adj Factor where it is TRUE

  All of these are written, also the ones an option leaves unread.
- With `Canopy radiation attenuation mode = VARIABLE` it needs five more
  keys of an overstory (InitTables.c:467-479). They are not written: the
  configuration of a case must say FIXED. In the variable mode the diffuse
  transmittance is computed from a leaf area that is never set
  (InitTables.c:433, InitNewMonth.c:144-149), so it is always 1.
- `Detention Fraction` and `Detention Decay` are read only with an
  impervious fraction above 0 (InitTables.c:384-393), and any such fraction
  needs a routing file for impervious surfaces (InitTables.c:618-624). The
  standard case has no impervious share yet, so 0.0 is written.
- A line must hold exactly as many numbers as DHSVM reads from it; one more
  stops it (GetInit.c:311-327). Where it reads none, as from `Height` of a
  class without canopy, it does not look at the line; such lines are not
  written. No line may have more than 253 characters (entries.py), which
  twelve numbers with 17 digits can exceed.
- "Diffuse Radiation Attenuation" is the share of the diffuse radiation that
  passes the overstory, not the share that is held back
  (RadiationBalance.c:311-312, data.h:565). `Rpc` is a light level in W/m2
  (MassEnergyBalance.c:346, CanopyResistance.c:60), though data.h:571 calls
  it a fraction.
- A class has `Number of Root Zones` root zones, and a cell of that class as
  many soil layers (InitTables.c:377; see soil.py). The standard case has
  one set of layers, so every class gets them as its root zones.
- The class of every cell of the grid is looked up, outside the basin too
  (InitTerrainMaps.c:664-670); 0 reads the memory before the table.
- For a class without canopy it asks the C library for arrays of no length
  and takes an empty answer for a lack of memory (InitTables.c:396-455). The
  C standard allows such an answer; glibc gives a pointer, and DHSVM runs.
- It stops when a class that occurs in the basin has an overstory with a
  leaf area index of 0 in any month (CheckOut.c:101-107). Such a class is
  refused here wherever it occurs.
- An understory with a leaf area index of 0 does not stop it. In such a
  month the understory takes up no water (the resistance of its stomata is
  the minimum over the leaf area, CanopyResistance.c:73), and the soil does
  not evaporate either, because that needs a class without understory
  (MassEnergyBalance.c:400). notes() says so.
- With an overstory it stops when the trunk space, the height of the
  overstory times `Trunk Space`, ends below 0.13 + 0.63 of the height of the
  understory (CalcAerodynamic.c:120-128; constants.h:26, 56). The comparison
  is made here as DHSVM makes it, on 4-byte floats. Without an understory
  the limit is the roughness of the ground, a constant of the configuration,
  and the wind profile needs a reference height above 0.13 + 0.63 of the
  tallest canopy (CalcAerodynamic.c:102-103, 131-137): both belong to the
  step that writes the configuration.
- A class whose name starts with GLACIER, in any case, is ice for DHSVM
  (InitTables.c:344-351): where a cell of it holds less than 1 m of snow
  water, it is set to 5 m (MassEnergyBalance.c:314-320). notes() names such
  classes.
- It has no key for the cover of an understory, which is the whole cell
  (InitTables.c:531, 545).

Numbers are written in full, without exponents.
"""

import numpy as np

from casewright.dhsvm import DhsvmFileError
from casewright.dhsvm.entries import check_lines, numbers
from casewright.standard_case import (CANOPY_LAYERS, MAX_VEGETATION_CLASSES,
                                      MONTHS)

OVERSTORY, UNDERSTORY = CANOPY_LAYERS
# DHSVM's keys of an overstory, and the values of the standard case behind
# them.
OVERSTORY_KEYS = (
    ("Fractional Coverage", "cover"),
    ("Trunk Space", "trunk_space"),
    ("Aerodynamic Attenuation", "wind_attenuation"),
    ("Radiation Attenuation", "radiation_attenuation"),
    ("Diffuse Radiation Attenuation", "diffuse_transmittance"),
    ("Max Snow Int Capacity", "snow_interception_capacity"),
    ("Mass Release Drip Ratio", "mass_release_drip_ratio"),
    ("Snow Interception Eff", "snow_interception_efficiency"),
)
# The keys with a number for each canopy layer.
LAYER_KEYS = (
    ("Height", "height"),
    ("Maximum Resistance", "maximum_resistance"),
    ("Minimum Resistance", "minimum_resistance"),
    ("Moisture Threshold", "moisture_threshold"),
    ("Vapor Pressure Deficit", "vapour_pressure_deficit"),
    ("Rpc", "rpc"),
)
# Roughness length and displacement height as shares of the height of a
# canopy (constants.h:56 and 26).
Z0_MULTIPLIER, D0_MULTIPLIER = 0.13, 0.63
GLACIER = "GLACIER"


class VegetationFileError(DhsvmFileError):
    """The vegetation cannot be written for DHSVM."""


def vegetation_entries(vegetation, soil):
    """The lines of [VEGETATION] that describe the classes of
    ``vegetation``; ``soil`` is the soil of the case, whose layers are the
    root zones."""
    count = len(vegetation.classes)
    if not 1 <= count <= MAX_VEGETATION_CLASSES:
        raise VegetationFileError(
            f"DHSVM has vegetation classes 1 to {MAX_VEGETATION_CLASSES}; "
            f"this case has {count}")
    zones = _text(list(soil.layers))
    lines = [f"Number of Vegetation Types = {count}"]
    for number, item in enumerate(vegetation.classes, start=1):
        _check(item)
        over = item.values.get(OVERSTORY)
        under = item.values.get(UNDERSTORY)
        layers = [values for values in (over, under) if values is not None]
        entries = [
            ("Vegetation Description", item.name),
            ("Overstory Present", "TRUE" if over else "FALSE"),
            ("Understory Present", "TRUE" if under else "FALSE")]
        if over:
            entries += [(key, _text(over[name]))
                        for key, name in OVERSTORY_KEYS]
        entries.append(("Impervious Fraction", "0.0"))
        if layers:
            entries += [(key, _text([values[name] for values in layers]))
                        for key, name in LAYER_KEYS]
        entries += [("Number of Root Zones", str(len(soil.layers))),
                    ("Root Zone Depths", zones)]
        if over:
            entries.append(("Overstory Root Fraction",
                            _text(over["root_fraction"])))
        if under:
            entries.append(("Understory Root Fraction",
                            _text(under["root_fraction"])))
        if over:
            entries += [
                ("Monthly Light Extinction", _text(over["light_extinction"])),
                ("Canopy View Adj Factor",
                 _text(over["canopy_view_adjustment"]))]
        for key, name in (("Monthly LAI", "lai"), ("Monthly Alb", "albedo")):
            if over:
                entries.append((f"Overstory {key}", _text(over[name])))
            if under:
                entries.append((f"Understory {key}", _text(under[name])))
        found = [f"{key} {number} = {value}" for key, value in entries]
        check_lines(found, f"vegetation class {item.name}",
                    VegetationFileError)
        lines += ["", *found]
    return lines


def notes(vegetation):
    """What a user should know about how DHSVM takes these classes."""
    found = []
    ice = [item.name for item in vegetation.classes
           if item.name.upper().startswith(GLACIER)]
    if ice:
        found.append(
            "note: DHSVM takes a vegetation class whose name starts with "
            "glacier for ice, and sets the snow on a cell of it to 5 m of "
            "water wherever less than 1 m is left "
            "(MassEnergyBalance.c:314-320): " + ", ".join(ice))
    for item in vegetation.classes:
        under = item.values.get(UNDERSTORY)
        months = [] if under is None else [
            str(month) for month, value in enumerate(under["lai"], start=1)
            if np.float32(value) == 0]
        if months:
            found.append(
                f"note: vegetation class {item.name}: the understory has no "
                f"leaf area in month{'s' if len(months) > 1 else ''} "
                + ", ".join(months) + ". DHSVM lets the soil evaporate only "
                "where a class has no understory, so there neither the "
                "understory nor the soil gives off water in that time "
                "(MassEnergyBalance.c:400)")
    return found


def write_vegetation_map(case, path):
    """Write the vegetation class map of ``case`` as DHSVM reads it."""
    if case.vegetation is None:
        raise VegetationFileError("the case has no vegetation")
    classes = case.fields["vegetation_class"].values
    count = len(case.vegetation.classes)
    if classes.dtype != "uint8" or classes.shape != case.grid.shape or (
            (classes < 1) | (classes > count)).any():
        raise VegetationFileError("every cell of the grid needs a "
                                  f"vegetation class from 1 to {count}, as "
                                  "one byte")
    classes.tofile(path)


def _text(value):
    return " ".join(numbers(value))


def _single(value):
    """One number of a class as DHSVM holds it: in 4 bytes, read from the
    text that is written."""
    return np.float32(numbers(value)[0])


def _check(item):
    """Stop at a class that would stop DHSVM, on the numbers as it reads
    them."""
    over = item.values.get(OVERSTORY)
    under = item.values.get(UNDERSTORY)
    if over is None:
        return
    leafless = [month for month in range(1, MONTHS + 1)
                if np.float32(numbers(over["lai"])[month - 1]) == 0]
    if leafless:
        raise VegetationFileError(
            f"vegetation class {item.name}: the overstory has no leaf area "
            f"in month {leafless[0]}, and DHSVM stops at such a class "
            "(CheckOut.c:101-107). Give a small leaf area index for a "
            "canopy without leaves, such as that of its stems")
    if under is None:
        return
    # as CalcAerodynamic.c:120-127 computes them: products with a constant
    # in 8 bytes, stored in 4; the rest in 4 bytes
    trunk_space = _single(over["trunk_space"]) * _single(over["height"])
    lower = _single(under["height"])
    limit = (np.float32(Z0_MULTIPLIER * float(lower))
             + np.float32(D0_MULTIPLIER * float(lower)))
    if trunk_space < limit:
        raise VegetationFileError(
            f"vegetation class {item.name}: the trunk space of the "
            f"overstory ends at {trunk_space:g} m, and DHSVM stops where "
            f"that is below {Z0_MULTIPLIER + D0_MULTIPLIER:g} of the height "
            f"of the understory, here {limit:g} m "
            "(CalcAerodynamic.c:120-128)")
