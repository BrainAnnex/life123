import math
import numpy as np
import pytest
from life123.reactions import Stoichiometry
from life123.kinetics import MichaelisMenten_Model


def _new_michaelis_menten_model_minimal():
    # "Factory" helper function
    st = Stoichiometry(
        vector={"S": -1, "P": 1},
        catalysts=["E"]
    )

    return MichaelisMenten_Model(stoichiometry=st)


#######################################################################################


def test_set_parameters():

    mm = _new_michaelis_menten_model_minimal()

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
    mm = _new_michaelis_menten_model_minimal()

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
    mm = _new_michaelis_menten_model_minimal()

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

    mm = _new_michaelis_menten_model_minimal()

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

    mm = _new_michaelis_menten_model_minimal()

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

    mm = _new_michaelis_menten_model_minimal()

    with pytest.raises(ValueError, match="Inconsistent kinetic parameters"):
        mm._harmonize_parameters(
            kM=2.,
            kcat=3.,
            k1_F=None,
            k1_R=None,
            k2_F=1.
        )


def test_harmonize_parameters_inconsistent_kM():

    mm = _new_michaelis_menten_model_minimal()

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

    mm = _new_michaelis_menten_model_minimal()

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
    mm = _new_michaelis_menten_model_minimal()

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

    mm = _new_michaelis_menten_model_minimal()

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

    mm = _new_michaelis_menten_model_minimal()

    mm.set_parameters({"kcat": 2.})

    with pytest.raises(ValueError, match="Both kM and kcat"):
        mm.rate(conc_dict={"S": 4., "E": 1.})





#######################################################################################


# TODO: review all the tests below

def _new_michaelis_menten_model(kM=8.278):
    """
    Factory function for a simple reaction:
        E + S -> E + P
    """
    st = Stoichiometry(
        {"S": -1, "P": 1},
        catalysts=["E"]
    )

    mm = MichaelisMenten_Model(stoichiometry=st)

    if kM is not None:
        mm.set_parameters({"kM": kM, "kcat": 49.})

    return mm



def test_recommend_morrison_low_bound_fraction(capsys):

    mm = _new_michaelis_menten_model()

    result = mm.recommend_morrison(
        conc={"S": 0.2, "E": 0.02}
    )

    assert result is False

    output = capsys.readouterr().out

    assert "MORRISON ADVISORY" in output
    assert "RECOMMENDATION:" in output
    assert "unlikely to make a substantial difference" in output


def test_recommend_morrison_high_bound_fraction(capsys):

    mm = _new_michaelis_menten_model(kM=0.5)

    result = mm.recommend_morrison(
        conc={"S": 0.2, "E": 2.0}
    )

    assert result is True

    output = capsys.readouterr().out

    assert "MORRISON ADVISORY" in output
    assert "RECOMMENDATION:" in output
    assert "use_morrison=True" in output


def test_recommend_morrison_custom_threshold():

    mm = _new_michaelis_menten_model()

    conc = {"S": 0.2, "E": 0.02}

    # Threshold below the estimated fraction: recommend Morrison.
    assert mm.recommend_morrison(
        conc=conc,
        bound_fraction_threshold=0.002
    ) is True

    # Threshold above the estimated fraction: don't recommend Morrison.
    assert mm.recommend_morrison(
        conc=conc,
        bound_fraction_threshold=0.003
    ) is False


@pytest.mark.parametrize(
    "conc",
    [
        {"S": 0.0, "E": 0.02},
        {"S": 0.2, "E": 0.0},
        {"S": 0.0, "E": 0.0}
    ]
)
def test_recommend_morrison_zero_concentrations(conc):

    mm = _new_michaelis_menten_model()

    assert mm.recommend_morrison(conc=conc) is False


@pytest.mark.parametrize(
    "conc, expected_exception",
    [
        (None, TypeError),
        ({"E": 0.02}, KeyError),          # Missing substrate
        ({"S": 0.2, "E": -0.01}, ValueError),
        ({"S": float("nan"), "E": 0.02}, ValueError),
    ]
)
def test_recommend_morrison_invalid_concentrations(
        conc, expected_exception):

    mm = _new_michaelis_menten_model()

    with pytest.raises(expected_exception):
        mm.recommend_morrison(conc=conc)


@pytest.mark.parametrize("threshold", [0.0, 1.0, -0.1, 1.5])
def test_recommend_morrison_invalid_threshold(threshold):

    mm = _new_michaelis_menten_model()

    with pytest.raises(ValueError):
        mm.recommend_morrison(
            conc={"S": 0.2, "E": 0.02},
            bound_fraction_threshold=threshold
        )


def test_recommend_morrison_missing_kM():

    mm = _new_michaelis_menten_model(kM=None)

    with pytest.raises(ValueError, match="Michaelis constant kM"):
        mm.recommend_morrison(
            conc={"S": 0.2, "E": 0.02}
        )


#########################################################################

def test_recommend_michaelis_menten_small_epsilon(capsys):

    mm = _new_michaelis_menten_model()

    result = mm.recommend_michaelis_menten(
        conc={"S": 0.2, "E": 0.02}
    )

    assert result is True

    output = capsys.readouterr().out

    assert "sQSSA ADVISORY" in output
    assert "RECOMMENDATION:" in output
    assert "reasonable choice" in output


def test_recommend_michaelis_menten_large_epsilon(capsys):

    mm = _new_michaelis_menten_model(kM=0.8)

    result = mm.recommend_michaelis_menten(
        conc={"S": 0.2, "E": 0.2}
    )

    assert result is False

    output = capsys.readouterr().out

    assert "sQSSA ADVISORY" in output
    assert "RECOMMENDATION:" in output
    assert "explicitly simulating" in output


def test_recommend_michaelis_menten_custom_threshold():

    mm = _new_michaelis_menten_model(kM=0.8)

    conc = {"S": 0.2, "E": 0.2}

    # epsilon = 0.2; threshold = 0.25
    assert mm.recommend_michaelis_menten(
        conc=conc,
        epsilon_threshold=0.25
    ) is True

    # epsilon = 0.2; threshold = 0.15
    assert mm.recommend_michaelis_menten(
        conc=conc,
        epsilon_threshold=0.15
    ) is False



def test_recommend_michaelis_menten_at_threshold():

    mm = _new_michaelis_menten_model(kM=0.8)

    # epsilon = 0.1 / (0.2 + 0.8) = 0.10 exactly
    result = mm.recommend_michaelis_menten(
        conc={"S": 0.2, "E": 0.1},
        epsilon_threshold=0.10
    )

    assert result is False


def test_recommend_michaelis_menten_zero_enzyme():

    mm = _new_michaelis_menten_model()

    result = mm.recommend_michaelis_menten(
        conc={"S": 0.2, "E": 0.0}
    )

    assert result is True


@pytest.mark.parametrize(
    "conc, expected_exception",
    [
        (None, TypeError),
        ({"S": 0.2}, KeyError),           # Missing enzyme
        ({"S": -0.2, "E": 0.02}, ValueError),
        ({"S": 0.2, "E": float("inf")}, ValueError),
    ]
)
def test_recommend_michaelis_menten_invalid_concentrations(
        conc, expected_exception):

    mm = _new_michaelis_menten_model()

    with pytest.raises(expected_exception):
        mm.recommend_michaelis_menten(conc=conc)


@pytest.mark.parametrize("threshold", [0.0, 1.0, -0.1, 1.5])
def test_recommend_michaelis_menten_invalid_threshold(threshold):

    mm = _new_michaelis_menten_model()

    with pytest.raises(ValueError):
        mm.recommend_michaelis_menten(
            conc={"S": 0.2, "E": 0.02},
            epsilon_threshold=threshold
        )


def test_recommend_michaelis_menten_missing_kM():

    mm = _new_michaelis_menten_model(kM=None)

    with pytest.raises(ValueError, match="Michaelis constant kM"):
        mm.recommend_michaelis_menten(
            conc={"S": 0.2, "E": 0.02}
        )


def test_advisories_do_not_modify_model_parameters():

    mm = _new_michaelis_menten_model()

    mm.set_parameters({"use_morrison": False})

    original_parameters = mm.get_parameters().copy()
    original_derived = mm.derived_pars.copy()

    conc = {"S": 0.2, "E": 0.02}

    mm.recommend_morrison(conc=conc)
    mm.recommend_michaelis_menten(conc=conc)

    assert mm.get_parameters() == original_parameters
    assert mm.derived_pars == original_derived



def test_compute_product_half_time():

    mm = _new_michaelis_menten_model_minimal()

    # Malcata's kinetic parameters (see experiment enzyme_1_a)
    mm.set_parameters({
        "k1_F": 18.,
        "k1_R": 100.,
        "k2_F": 49.
    })

    # Initial concentrations (M)
    result = mm.compute_product_half_time(
        conc={"S": 0.2, "E": 0.01}
    )

    # Independently calculated expected half-time (seconds)
    assert result == pytest.approx(11.9137108734, rel=1e-9)


def test_compute_product_half_time_rejects_morrison():
    # To protect the restriction against using this formula with Morrison
    mm = _new_michaelis_menten_model_minimal()

    mm.set_parameters({
        "kM": 149. / 18.,
        "kcat": 49.,
        "use_morrison": True
    })

    with pytest.raises(NotImplementedError):
        mm.compute_product_half_time(
            conc={"S": 0.2, "E": 0.01}
        )