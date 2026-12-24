import numpy as np
from life123.reactions import Stoichiometry
from life123.kinetics import Custom_Model



def test_kinetic_rate_first_order():
    # All reactions below are hypothetically modeled
    # as having 1st-order kinetics with respect to each of the involved species


    # Reaction A <-> B
    st = Stoichiometry({"A": -1, "B": 1})
    result = Custom_Model.kinetic_rate_first_order(stoichiometry=st,
                                                   kinetic_parameters={"kF": 20., "kR": 2.},
                                                   conc_dict={"A": 5., "B": 8.})
    assert np.allclose(result, 20. * 5. - 2. * 8.)  # 84.0

    result = Custom_Model.kinetic_rate_first_order(stoichiometry=st,
                                                   kinetic_parameters={"kF": 20.},  # Irreversible
                                                   conc_dict={"A": 5., "B": 8.})
    assert np.allclose(result, 20. * 5)             # 100.0


    # Reaction A + B <-> C + D , with 1st-order kinetics for each species
    st = Stoichiometry({"A": -1, "B": -1, "C": 1, "D": 1})

    result = Custom_Model.kinetic_rate_first_order(stoichiometry=st,
                                                   kinetic_parameters={"kF": 10.},  # Irreversible
                                                   conc_dict={"A": 2, "B": 4, "C": 0, "D": 3})
    assert np.allclose(result,  10. * 2 * 4 )  # 80

    result = Custom_Model.kinetic_rate_first_order(stoichiometry=st,
                                                   kinetic_parameters={"kF": 5., "kR": 2.},
                                                   conc_dict={"A": 3.5, "B": 9., "C": 11., "D": 7.})
    assert np.allclose(result,  5. * 3.5 * 9. - 2. * 11. * 7.)  # 3.5

    result = Custom_Model.kinetic_rate_first_order(stoichiometry=st,
                                                   kinetic_parameters={"kF": 5., "kR": 2.},
                                                   conc_dict={"A": 5., "B": 8., "C": 15., "D": 7.})
    assert np.allclose(result,  -10.)
