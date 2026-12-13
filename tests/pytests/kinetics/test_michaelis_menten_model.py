import math
import numpy as np
import pytest
from life123.reactions import Stoichiometry
from life123.kinetics import MichaelisMenten_Model


def _new_michaelis_menten_model():
    # "Factory" helper function
    st = Stoichiometry(
        vector={"S": -1, "P": 1},
        catalysts=["E"]
    )

    return MichaelisMenten_Model(stoichiometry=st)


#######################################################################################


def test_set_parameters():

    mm = _new_michaelis_menten_model()

    mm.set_parameters({
        "k1_F": 2.,
        "k1_R": 3.,
        "k2_F": 1.
    })

    assert mm.get_parameters() == {
        "kM": 2.,       # (3 + 1) / 2
        "kcat": 1.,
        "k1_F": 2.,
        "k1_R": 3.,
        "k2_F": 1.,
        "use_morrison": False,
        "Substrate": "S",
        "Enzyme": "E",
        "Product": "P"
    }

    assert mm.derived_pars == {"kM", "kcat"}


def test_set_parameters_incremental_update():
    # Test the invalidation of previously derived values
    mm = _new_michaelis_menten_model()

    mm.set_parameters({
        "k1_F": 2.,
        "k1_R": 3.,
        "k2_F": 1.
    })

    assert mm.kM == 2.
    assert mm.kcat == 1.

    # Change k1_F;
    # the previously derived kM must be recalculated
    mm.set_parameters({"k1_F": 4.})

    assert mm.kM == 1.      # (3 + 1) / 4
    assert mm.kcat == 1.
    assert mm.k1_F == 4.
    assert mm.k1_R == 3.
    assert mm.k2_F == 1.

    assert mm.derived_pars == {"kM", "kcat"}



def test_set_parameters_no_partial_update_on_error():
    # Test transactional behavior
    mm = _new_michaelis_menten_model()

    mm.set_parameters({"kM": 2., "kcat": 1.})

    old_parameters = mm.get_parameters().copy()
    old_derived = mm.derived_pars.copy()

    with pytest.raises(ValueError, match="Inconsistent kinetic parameters"):
        mm.set_parameters({"k2_F": 3.})     # Clashes with value of `kcat`

    # No changes in case of failed update
    assert mm.get_parameters() == old_parameters
    assert mm.derived_pars == old_derived


@pytest.mark.parametrize(
    "parameters, exception",
    [
        ({"kM": 0.}, ValueError),
        ({"kM": -1.}, ValueError),
        ({"k1_F": 0.}, ValueError),
        ({"kcat": -1.}, ValueError),
        ({"k1_R": -1.}, ValueError),
        ({"k2_F": -1.}, ValueError),
        ({"kM": math.inf}, ValueError),
        ({"kcat": math.nan}, ValueError),
        ({"use_morrison": 1}, TypeError),
        ({"use_morrison": "True"}, TypeError),
        ({"unknown_parameter": 5.}, TypeError),
    ]
)
def test_set_parameters_validation(parameters, exception):

    mm = _new_michaelis_menten_model()

    with pytest.raises(exception):
        mm.set_parameters(parameters)




#######################################################################################

@pytest.mark.parametrize(
    "parameters, expected, expected_derived",
    [
        # Three mechanistic constants:
        # derive kM and kcat
        (
            {"k1_F": 2., "k1_R": 3., "k2_F": 1.},
            {
                "kM": 2.,       # (3 + 1) / 2
                "kcat": 1.,
                "k1_F": 2.,
                "k1_R": 3.,
                "k2_F": 1.
            },
            {"kM", "kcat"}
        ),

        # Given kM, kcat, k1_F:
        # derive k2_F and k1_R
        (
            {"kM": 2., "kcat": 1., "k1_F": 2.},
            {
                "kM": 2.,
                "kcat": 1.,
                "k1_F": 2.,
                "k1_R": 3.,
                "k2_F": 1.
            },
            {"k1_R", "k2_F"}
        ),

        # Given kM, kcat, k1_R:
        # derive k2_F and k1_F
        (
            {"kM": 2., "kcat": 1., "k1_R": 3.},
            {
                "kM": 2.,
                "kcat": 1.,
                "k1_F": 2.,
                "k1_R": 3.,
                "k2_F": 1.
            },
            {"k1_F", "k2_F"}
        ),

        # Given kM, k1_F, k1_R:
        # derive k2_F and kcat
        (
            {"kM": 2., "k1_F": 2., "k1_R": 3.},
            {
                "kM": 2.,
                "kcat": 1.,
                "k1_F": 2.,
                "k1_R": 3.,
                "k2_F": 1.
            },
            {"kcat", "k2_F"}
        ),

        # All five explicitly supplied
        (
            {"kM": 2., "kcat": 1., "k1_F": 2., "k1_R": 3., "k2_F": 1.},
            {
                "kM": 2.,
                "kcat": 1.,
                "k1_F": 2.,
                "k1_R": 3.,
                "k2_F": 1.
            },
            set()       # Empty set
        ),
    ]
)
def test_harmonize_parameters(parameters, expected, expected_derived):

    mm = _new_michaelis_menten_model()

    arg_dict =  {name: parameters.get(name)
                        for name in ("kM", "kcat", "k1_F", "k1_R", "k2_F")
                }
    resolved, derived = mm._harmonize_parameters(**arg_dict)

    assert resolved == expected
    assert derived == expected_derived

    # The helper must NOT modify the object
    assert mm.derived_pars == set()
    assert mm.kM is None
    assert mm.kcat is None


def test_harmonize_parameters_inconsistent_kcat():

    mm = _new_michaelis_menten_model()

    with pytest.raises(ValueError, match="Inconsistent kinetic parameters"):
        mm._harmonize_parameters(
            kM=2.,
            kcat=3.,
            k1_F=None,
            k1_R=None,
            k2_F=1.
        )


def test_harmonize_parameters_inconsistent_kM():

    mm = _new_michaelis_menten_model()

    with pytest.raises(ValueError, match="Inconsistent kinetic parameters"):
        mm._harmonize_parameters(
            kM=2.,      # Should be: (4+1)/2
            kcat=1.,
            k1_F=2.,
            k1_R=4.,
            k2_F=1.
        )



#######################################################################################

def test_rate_classical_michaelis_menten():

    mm = _new_michaelis_menten_model()

    mm.set_parameters({
        "kM": 2.,
        "kcat": 3.
    })

    assert mm.use_morrison is False

    # Vmax = kcat * E_tot = 3 * 0.5 = 1.5
    # Rate = Vmax * S / (kM + S) = 1.5 * 4 / (2 + 4)
    result = mm.rate(
        conc_dict={"S": 4., "E": 0.5}
    )

    assert np.isclose(result, 1.0)


def test_rate_morrison():
    # Deliberately uses a relatively high enzyme concentration,
    # where the difference between the two formulations becomes noticeable
    mm = _new_michaelis_menten_model()

    mm.set_parameters({
        "kM": 1.,
        "kcat": 2.,
        "use_morrison": True
    })

    assert mm.use_morrison is True

    S_tot = 4.
    E_tot = 5.
    V_max = 2. * 5.   # kcat * E_tot

    result = mm.rate(
        conc_dict={"S": S_tot, "E": E_tot}
    )       # 5.527864045000421


    # Independently evaluate the Morrison expression
    S_over_E = S_tot / E_tot
    kM_over_E = mm.kM / E_tot

    expected = 0.5 * V_max * (
        1 + S_over_E + kM_over_E
        - math.sqrt((1 + S_over_E + kM_over_E)**2 - 4 * S_over_E)
    )

    assert np.isclose(result, expected)

    # Also verify that the two formulations give noticeably
    # different results at this enzyme concentration.
    classical = V_max * S_tot / (mm.kM + S_tot)     # 10 * 4 / (1 + 4) = 8.0

    assert not np.isclose(result, classical)


def test_rate_zero_enzyme():

    mm = _new_michaelis_menten_model()

    mm.set_parameters({
        "kM": 1.,
        "kcat": 2.,
        "use_morrison": True
    })

    result = mm.rate(
        conc_dict={"S": 4., "E": 0.}
    )

    assert result == 0.


def test_rate_incomplete_parameters():

    mm = _new_michaelis_menten_model()

    mm.set_parameters({"kcat": 2.})

    with pytest.raises(ValueError, match="Both kM and kcat"):
        mm.rate(conc_dict={"S": 4., "E": 1.})
