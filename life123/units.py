from dataclasses import dataclass

"""
    EARLY implementation of a unified, standardized approach to deal with units in Life123
"""


@dataclass(frozen=True)
class Unit:
    name: str       # EXAMPLE: "Celsius"
    symbol: str     # EXAMPLE: "°C"

    dimension: str  # The type of quantity.  EXAMPLES: "temperature", "molar energy"
    standard: bool  # True if this unit is a standard one for Life123 internal use

    factor: float   # The 1st step (multiplicative) in converting to the Life123 standard internal units
    offset: float   # The 2nd step (additive) in converting to the Life123 standard internal units;
                    #   i.e. value in internal Life123 units = (value is this units) * factor + offset



def show_standard_units(quantity_name :str) -> str:
    """
    Return the name of Life123's internal standard units for the quantity of interest,
    or None if no units name is found

    :param quantity_name:
            Standard Life123 name of a quantity of interest;
            EXAMPLE: "delta_G"
    :return:
            The name of Life123's internal standard units for the above quantity;
            or None if not present
    """
    # TODO: synchronize to the rest of the module
    MAPPING = { "delta_G": "kJ/mol",
                "delta_H": "kJ/mol",
                "delta_S": "J/(mol·K)",
                "temp": "K"}

    return MAPPING.get(quantity_name)



def standardize_units(value: float | tuple[float, Unit], dimension=None) -> float:
    """
    If a numerical value is given, simply pass it thru.
    Otherwise, if a pair such as (25, C) is passed, convert the numeric part
    into the Life123 standard internal units

    :param value:
        Either a number,
        or a pair such as (25, C) ; note that the second element in the pair must be a dataclass of type "Unit"
    :param dimension:
            [OPTIONAL] If passed, it must be a standard string
            such as "temperature" or "molar energy";
            and the units (if specified) are validated against it
    :return:
            The value converted to the internal standard units;
            if no units were specified, the value is assumed to already be in those units
    """
    if type(value) != tuple:
        return value

    assert len(value) == 2, \
        f"standardize_units(): if the argument `value` contains units, it must be passed as a pair.  " \
        f"EXAMPLE:  value=(32, F)"

    value, units = value    # Unpack

    assert type(units) is Unit, \
        f"standardize_units(): the second element of the pair passed to the argument `value` " \
        f"must be a \"Unit\" dataclass; the value passed was of type {type(units)}"

    if dimension is not None:
        assert units.dimension == dimension, \
            f"standardize_units(): {units.name} ({units.symbol}) is not a valid unit for `{dimension}`"

    return value * units.factor + units.offset



def convert(quantity :float, from_unit :Unit, to_unit :Unit):
    """
    EXAMPLE:  convert(quantity=37, from_unit=C, to_unit=K)

    :param quantity:    The numerical value of the quantity of interest, in the given units
    :param from_unit:   Name of a "Unit" dataclass.  EXAMPLE:  C
    :param to_unit:     Name of a "Unit" dataclass.  EXAMPLE:  K
    :return:            The numerical value, converted to the new units
    """
    assert from_unit.dimension == to_unit.dimension, \
        f"convert(): cannot convert a `{from_unit.dimension}` unit ({from_unit.symbol}) " \
        f"to a `{to_unit.dimension}` unit ({to_unit.symbol})"

    standard_value = standardize_units(value=(quantity, from_unit))
    return (standard_value - to_unit.offset) / to_unit.factor





##################################################################################


###   This is our internal standard unit for temperatures
K = Unit(
    standard=True,

    name="Kelvin",
    symbol="K",

    dimension="temperature",

    # To standardize to the internal standard degree Kelvin
    factor=1,
    offset=0
)

C = Unit(
    standard=False,

    name="Celsius",
    symbol="°C",

    dimension="temperature",

    # To standardize to the internal standard degree Kelvin
    factor=1,
    offset=273.15
)

F = Unit(
    standard=False,

    name="Fahrenheit",
    symbol="°F",

    dimension="temperature",

    # To standardize to the internal standard degree Kelvin
    factor=5/9,
    offset=255.3722222222222
)


### This is our internal standard unit for molar energy
KJ_PER_MOL = Unit(
    standard=True,

    name="kiloJoules per mol",
    symbol="kJ/mol",

    dimension="molar energy",

    # To standardize to the internal standard kJ/mol
    factor=1,
    offset=0
)

J_PER_MOL = Unit(
    standard=False,

    name="Joules per mol",
    symbol="J/mol",

    dimension="molar energy",

    # To standardize to the internal standard kJ/mol
    factor=1/1000,
    offset=0
)


### This is our internal standard unit for molar concentration
M = Unit(
    standard=True,

    name="Moles per liter",
    symbol="M",

    dimension="molar concentration",

    # To standardize to the internal standard M
    factor=1,
    offset=0
)

mM = Unit(
    standard=False,

    name="Millimoles per liter",
    symbol="mM",

    dimension="molar concentration",

    # To standardize to the internal standard M
    factor=1e-3,
    offset=0
)

uM = Unit(
    standard=False,

    name="Micromoles per liter",
    symbol="μM",

    dimension="molar concentration",

    # To standardize to the internal standard M
    factor=1e-6,
    offset=0
)

nM = Unit(
    standard=False,

    name="Nanomoles per liter",
    symbol="nM",

    dimension="molar concentration",

    # To standardize to the internal standard M
    factor=1e-9,
    offset=0
)

pM = Unit(
    standard=False,

    name="Picomoles per liter",
    symbol="pM",

    dimension="molar concentration",

    # To standardize to the internal standard M
    factor=1e-12,
    offset=0
)



##################################################################################


# The complete catalog of units supported by Life123
UNIT_CATALOG = (
    K, C, F,
    KJ_PER_MOL, J_PER_MOL,
    M, mM, uM, nM, pM
    # ... other units as they are introduced
)


def validate_unit_catalog(catalog=UNIT_CATALOG) -> None:
    """
    Raise an error if the units catalog fails
    some validation

    :return:    None
    """
    dimensions = {u.dimension for u in catalog}

    for dim in dimensions:
        matches = [
            u for u in catalog
            if u.dimension == dim and u.standard
        ]

        if len(matches) != 1:
            raise ValueError(
                f"Invalid unit catalog: dimension '{dim}' "
                f"must have exactly one standard unit; "
                f"found {len(matches)}"
            )
