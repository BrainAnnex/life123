import math

import numpy as np
import pytest

from life123.reactions import Stoichiometry
from life123.kinetics import OrderedBiBi_Model


def _new_model():
    stoich = Stoichiometry(
        vector={"A": -1, "B": -1, "P": 1, "Q": 1},
        catalysts=["E"],
    )
    return OrderedBiBi_Model(stoichiometry=stoich)



def test_constructor_and_parameter_metadata():
    model = _new_model()
    assert model.A == "A"
    assert model.B == "B"
    assert model.P == "P"
    assert model.Q == "Q"
    assert model.E == "E"
    assert model.supports_equilibrium_constant is False

    model.set_parameters({"kcat": 4.0, "K_A": 2.0, "K_B": 3.0})
    assert model.get_parameters() == {
        "kcat": 4.0,
        "K_A": 2.0,
        "K_B": 3.0,
        "Substrate A (binds first)": "A",
        "Substrate B (binds second)": "B",
        "Enzyme": "E",
        "Product P": "P",
        "Product Q": "Q",
    }



def test_rate():
    model = _new_model()
    model.set_parameters({"kcat": 4.0, "K_A": 2.0, "K_B": 3.0})

    # denominator = 2*3 + 3*6 + 6*5 = 54
    # numerator   = 4 * 0.5 * 6 * 5 = 60
    assert np.isclose(
        model.rate({"A": 6.0, "B": 5.0, "E": 0.5}),
        60.0 / 54.0,
    )



def test_rate_is_zero_without_enzyme_or_either_substrate():
    model = _new_model()
    model.set_parameters({"kcat": 4.0, "K_A": 2.0, "K_B": 3.0})

    assert model.rate({"A": 6.0, "B": 5.0, "E": 0.0}) == 0.0
    assert model.rate({"A": 0.0, "B": 5.0, "E": 0.5}) == 0.0
    assert model.rate({"A": 6.0, "B": 0.0, "E": 0.5}) == 0.0



def test_rate_requires_all_parameters():
    model = _new_model()
    model.set_parameters({"kcat": 4.0, "K_A": 2.0})
    with pytest.raises(ValueError, match="kcat, K_A, and K_B"):
        model.rate({"A": 6.0, "B": 5.0, "E": 0.5})



@pytest.mark.parametrize(
    "parameters, exception",
    [
        ({"K_A": 0.0}, ValueError),
        ({"K_A": -1.0}, ValueError),
        ({"K_B": 0.0}, ValueError),
        ({"kcat": -1.0}, ValueError),
        ({"kcat": math.inf}, ValueError),
        ({"K_A": math.nan}, ValueError),
        ({"kcat": True}, TypeError),
        ({"K_B": "2"}, TypeError),
        ({"unknown": 1.0}, TypeError),
    ],
)
def test_parameter_validation(parameters, exception):
    model = _new_model()
    with pytest.raises(exception):
        model.set_parameters(parameters)



def test_parameter_update_is_transactional():
    model = _new_model()
    model.set_parameters({"kcat": 4.0, "K_A": 2.0, "K_B": 3.0})
    old_parameters = model.get_parameters().copy()
    old_derived = model.derived_pars.copy()

    with pytest.raises(ValueError):
        model.set_parameters({"K_A": 0.0})

    assert model.get_parameters() == old_parameters
    assert model.derived_pars == old_derived



@pytest.mark.parametrize(
    "vector, catalysts",
    [
        ({"A": -1, "B": -1, "P": 1, "Q": 1}, []),
        ({"A": -1, "B": -1, "C": -1, "P": 1, "Q": 1}, ["E"]),
        ({"A": -2, "B": -1, "P": 1, "Q": 1}, ["E"]),
        ({"A": -1, "B": -1, "P": 2}, ["E"]),
        ({"A": -1, "B": -1, "P": 1, "Q": 1}, ["E", "F"]),
    ],
)
def test_rejects_unsupported_stoichiometry(vector, catalysts):
    model_stoich = Stoichiometry(vector=vector, catalysts=catalysts)
    with pytest.raises(ValueError):
        OrderedBiBi_Model(stoichiometry=model_stoich)



def test_rate_returns_zero_for_nonpositive_substrate_concentrations():

    model = _new_model()    # Use the existing test fixture/setup

    model.set_parameters({"kcat": 4.0, "K_A": 2.0, "K_B": 3.0})

    conc = {
        model.A: -0.1,
        model.B: 0.2,
        model.E: 0.00005
    }

    assert model.rate(conc) == 0.0
