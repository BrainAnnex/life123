import numpy as np
import math
import pytest
from life123.reactions import Stoichiometry
from life123.kinetics import MassAction_Model


def _new_mass_action_model():
    # "Factory" helper function
    st = Stoichiometry({"A": -1, "B": 1})
    return MassAction_Model(stoichiometry=st)


###########################################################################

def test_reset_parameters():

    ma = _new_mass_action_model()

    # Initial setup: kF and K_c supplied; kR derived.
    ma.set_parameters({"kF": 6., "K_c": 3.})

    assert ma.get_parameters() == {
        "kF": 6.,
        "kR": 2.,
        "K_c": 3.,
        "reversible": True
    }
    assert ma.derived_pars == {"kR", "reversible"}

    # Reset with a different combination: K_c now derived.
    ma.reset_parameters({"kF": 8., "kR": 4.})

    assert ma.get_parameters() == {
        "kF": 8.,
        "kR": 4.,
        "K_c": 2.,
        "reversible": True
    }
    assert ma.derived_pars == {"K_c", "reversible"}


def test_reset_parameters_no_partial_update_on_error():

    ma = _new_mass_action_model()

    ma.set_parameters({"kF": 7., "kR": 3.})

    old_parameters = ma.get_parameters().copy()
    old_derived = ma.derived_pars.copy()

    with pytest.raises(ValueError, match="Both kF and kR cannot be zero"):
        ma.reset_parameters({"kF": 0., "kR": 0.})

    assert ma.get_parameters() == old_parameters
    assert ma.derived_pars == old_derived



def test_set_parameters():

    ma = _new_mass_action_model()

    ma.set_parameters({"kF": 8., "kR": 4.})

    assert ma.get_parameters() == {
        "kF": 8.,
        "kR": 4.,
        "K_c": 2.,
        "reversible": True
    }

    assert ma.derived_pars == {"K_c", "reversible"}


def test_set_parameters_no_partial_update_on_error():

    ma = _new_mass_action_model()

    ma.set_parameters(
        {"kF": 7., "kR": 3.},
        derived_pars={"upstream"}
    )

    old_parameters = ma.get_parameters().copy()
    old_derived = ma.derived_pars.copy()

    with pytest.raises(ValueError, match="Both kF and kR cannot be zero"):
        ma.set_parameters(
            {"kF": 0., "kR": 0.},
            derived_pars={"should_not_be_added"}
        )

    assert ma.get_parameters() == old_parameters
    assert ma.derived_pars == old_derived




def test_rate():

    # Reaction  P <-> R
    st = Stoichiometry({"P": -1, "R": 1})

    ma = MassAction_Model(stoichiometry=st)
    ma.set_parameters({"kF": 7., "kR": 3.})

    result = ma.rate(conc_dict={"P": 6, "R": 11.})
    assert np.allclose(result, 7. * 6 - 3. * 11.)   # 9.


    # Reaction  2A <-> B
    st = Stoichiometry({"A": -2, "B": 1})

    ma = MassAction_Model(stoichiometry=st)
    ma.set_parameters({"kF": 5., "kR": 2.})

    result = ma.rate(conc_dict={"A": 4.5, "B": 6.})
    assert np.allclose(result, 5. * 4.5 **2 - 2. * 6.)      # 89.25

    ma.reset_parameters({"kF": 5.})     # No reverse reaction
    result = ma.rate(conc_dict={"A": 4.5, "B": 6.})
    assert np.allclose(result, 5. * 4.5 **2)                # 101.25   (irreversible reaction)

    ma.reset_parameters({"kF": 3., "kR": 2.})       # A different kR from the first run
    result = ma.rate(conc_dict={"A": 5., "B": 8.})
    assert np.allclose(result, 59.)     # 3. * 5 **2 - 2. * 8.


    # Reaction  B <-> 2C
    st = Stoichiometry({"B": -1, "C": 2})

    ma = MassAction_Model(stoichiometry=st)
    ma.set_parameters({"kF": 4., "kR": 2.})

    result = ma.rate(conc_dict={"B": 5., "C": 4})
    assert np.allclose(result, 4. * 5. - 2. * 4. **2)       # -12.0


    # Reaction A + B <-> C + D , HYPOTHETICALLY with mass-action kinetics (1st-order kinetics for each species)
    st = Stoichiometry({"A": -1, "B": -1, "C": 1, "D": 1})

    ma = MassAction_Model(stoichiometry=st)
    ma.set_parameters({"kF": 5., "kR": 2.})

    result = ma.rate( conc_dict={"A": 5., "B": 8., "C": 15., "D": 7.})
    assert np.allclose(result, -10.)




######################################################################

@pytest.mark.parametrize(
    "kF, kR, K_c, expected, expected_derived",
    [
        # Derive K_c
        (6., 3., None,
         {"kF": 6., "kR": 3., "K_c": 2.}, "K_c"),

        # Derive kR
        (6., None, 2.,
         {"kF": 6., "kR": 3., "K_c": 2.}, "kR"),

        # Derive kF
        (None, 3., 2.,
         {"kF": 6., "kR": 3., "K_c": 2.}, "kF"),

        # Derive K_c = 0
        (0., 3., None,
         {"kF": 0., "kR": 3., "K_c": 0.}, "K_c"),

        # Derive K_c = infinity
        (4., 0., None,
         {"kF": 4., "kR": 0., "K_c": math.inf}, "K_c"),

        # Derive kR = 0
        (4., None, math.inf,
         {"kF": 4., "kR": 0., "K_c": math.inf}, "kR"),

        # Derive kF = 0
        (None, 3., 0.,
         {"kF": 0., "kR": 3., "K_c": 0.}, "kF"),

        # Nothing can be derived: kF and K_c given
        (0., None, 0.,
         {"kF": 0., "kR": None, "K_c": 0.}, None),

        # Nothing can be derived: kR and K_c given (consistent)
        (None, 0., math.inf,
         {"kF": None, "kR": 0., "K_c": math.inf}, None),

        # All three given and consistent
        (6., 3., 2.,
         {"kF": 6., "kR": 3., "K_c": 2.}, None),

        # All three given and consistent, including K_c = 0
        (0., 3., 0.,
         {"kF": 0., "kR": 3., "K_c": 0.}, None),
    ]
)
def test_harmonize_parameters(
        kF, kR, K_c, expected, expected_derived):

    ma = _new_mass_action_model()

    resolved, derived = ma._harmonize_parameters(kF, kR, K_c)

    assert resolved == expected
    assert derived == expected_derived

    # The helper must NOT change the object
    assert ma.derived_pars == set()
    assert ma.get_parameters() == {
        "kF": None,
        "kR": None,
        "K_c": None,
        "reversible": False
    }


def test_harmonize_parameters_inconsistent():
    # Test for "ordinary" inconsistency
    ma = _new_mass_action_model()

    with pytest.raises(ValueError, match="Inconsistent kinetic parameters"):
        ma._harmonize_parameters(kF=16., kR=3., K_c=3.)


@pytest.mark.parametrize("K_c", [None, 1., math.inf])
def test_harmonize_parameters_rejects_both_zero(K_c):
    # Catch invalid cases where BOTH kF and kR are zero
    ma = _new_mass_action_model()

    with pytest.raises(ValueError, match="Both kF and kR cannot be zero"):
        ma._harmonize_parameters(kF=0., kR=0., K_c=K_c)


@pytest.mark.parametrize(
    "kF, kR, K_c",
    [
        (0., None, 2.),     # Would derive kR = 0
        (None, 0., 2.),     # Would derive kF = 0
    ]
)
def test_harmonize_parameters_rejects_derived_both_zero(kF, kR, K_c):
    # Test the two cases where deriving the missing parameter
    # would produce the forbidden combination of both kF and kR being zero
    ma = _new_mass_action_model()

    with pytest.raises(ValueError, match="Both kF and kR cannot be zero"):
        ma._harmonize_parameters(kF, kR, K_c)