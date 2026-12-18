import pytest
import numpy as np
from life123.units import K, C, F, KJ_PER_MOL, J_PER_MOL, \
                    show_standard_units, standardize_units, convert, \
                    validate_unit_catalog



def test_show_standard_units():
    assert show_standard_units("delta_G") == "kJ/mol"
    assert show_standard_units("delta_H") == "kJ/mol"
    assert show_standard_units("delta_S") == "J/(mol·K)"
    assert show_standard_units("temp") == "K"



def test_standardize_units():

    result = standardize_units(value=3)
    assert result == 3

    result = standardize_units(value=(3, K))
    assert np.allclose(result, 3)

    result = standardize_units(value=(0, C))
    assert np.allclose(result, 273.15)

    result = standardize_units(value=(32, F))
    assert np.allclose(result, 273.15)


    result = standardize_units(value=(5, KJ_PER_MOL))
    assert np.allclose(result, 5)

    result = standardize_units(value=(13000, J_PER_MOL))
    assert np.allclose(result, 13)

    with pytest.raises(Exception):
        standardize_units(value=(1, C, F))      # Not a pair

    with pytest.raises(Exception):
        standardize_units(value=(666, "impostor_unit"))



def test_convert():

    result = convert(quantity=212, from_unit=F, to_unit=C)
    assert np.allclose(result, 100)

    result = convert(quantity=37, from_unit=C, to_unit=C)
    assert np.allclose(result, 37)

    result = convert(quantity=13000, from_unit=J_PER_MOL, to_unit=KJ_PER_MOL)
    assert np.allclose(result, 13)

    with pytest.raises(Exception):
        convert(quantity=37, from_unit=C, to_unit=J_PER_MOL)    # Nonsensical



def test_unit_catalog_rejects_missing_standard():

    validate_unit_catalog()

    # TODO: also test with a deliberately invalid catalog
