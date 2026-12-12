import pytest
import math
import numpy as np
from life123.kinetics.mass_action_analysis import MassAction_Analysis
from life123.thermodynamics import ThermoDynamics
from life123.stoichiometry import Stoichiometry
from life123.reaction_simulator import AnalyticReactionSolver
from life123.reaction_registry import ReactionRegistry
from life123.reaction_simulator import ReactionSimulator



def test_half_time_unimolecular():

    # Irreversible reaction A -> P
    kF=5.
    half_time = MassAction_Analysis.half_time_unimolecular(kF=kF, kR=0)
    assert math.isclose(half_time, math.log(2) / kF)

    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=kF, R0=80., t=half_time)
    p_halftime = 10 + delta_p
    a_halftime = 80 - (p_halftime - 10)     # From the stoichiometry
    assert math.isclose(a_halftime, 80./2)   # [A] has indeed dropped in half after half_time has elapsed


    # Reaction A <-> P
    kF=8.
    kR=2.
    half_time_relaxation = MassAction_Analysis.half_time_unimolecular(kF=kF, kR=kR)
    assert math.isclose(half_time_relaxation, math.log(2) / (kF + kR))

    # Simulate the reaction to t = half_time_relaxation
    p_halftime = 10. + AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=kF, kR=kR, A0=80., P0=10., t=half_time_relaxation)
    a_halftime = 80 - (p_halftime - 10)      # From the stoichiometry

    # Determine the equilibrium concentrations (the other reference point for the halfway drop)
    equil_concs = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=kF, kR=kR, a=1, A0=80., p=1, P0=10.)

    delta_a = 80. - equil_concs["A"]    # Change in [A] from initial state to equilibrium
    assert math.isclose(a_halftime, 80. - delta_a/2)    # [A] has indeed dropped by half of the overall delta_a after half_time has elapsed



def test_relaxation_time_unimolecular():
    relaxation_time = MassAction_Analysis.relaxation_time_unimolecular(kF=8., kR=2.)
    assert math.isclose(relaxation_time, 0.1)    # 1 / (8.+2.)



def test_half_time_synthesis_1():
    # Irreversible cases

    # Reaction A + B -> P
    kF=8.

    half_time = MassAction_Analysis.half_time_synthesis(kF=kF, kR=0, A0=15, B0=5, P0=0)
    assert math.isclose(half_time, 0.006385320297074884)

    # Verify that at half time, the concentration of the limiting reagent is indeed 1/2 of initial value (since its final value is 0)
    P_t = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=kF, A0=15., B0=5., P0=0, t=half_time)
    assert math.isclose(P_t, 2.5)    # 2.5 is halfway between P0=0 and the final value of 5,
                                    # when the limiting reagent (B) has been consumed


    # Special case when A0 = B0
    half_time = MassAction_Analysis.half_time_synthesis(kF=kF, kR=0, A0=20, B0=20, P0=0)
    assert math.isclose(half_time, 0.00625)

    # Verify that at half time, the concentration of the limiting reagent is indeed 1/2 of initial value (since its final value is 0)
    P_t = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=kF, A0=20, B0=20, P0=0, t=half_time)
    assert math.isclose(P_t, 10)     # 10 is halfway between P0=0 and the final value of 20,
                                    # when the limiting reagent (B) has been consumed


    # Special case when A0 is very close to B0, but not so close as to trigger the special separate handling
    B0=20.0001
    half_time = MassAction_Analysis.half_time_synthesis(kF=kF, kR=0, A0=20, B0=B0, P0=0)

    # Verify that at half time, the concentration of the limiting reagent is indeed 1/2 of initial value (since its final value is 0)
    P_t = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=kF, A0=20, B0=B0, P0=0, t=half_time)
    assert math.isclose(P_t, 10, rel_tol=1e-05)     # 10 is halfway between P0=0 and the final value of 20,
                                                    # when the limiting reagent (B) has been consumed


def test_half_time_synthesis_2():
    # Reversible cases

    # Reaction A + B <-> P
    kF=8.
    kR=2.
    A0=15
    B0=5
    P0=2

    half_time = MassAction_Analysis.half_time_synthesis(kF=kF, kR=kR, A0=A0, B0=5, P0=2)
    #print(half_time)
    assert math.isclose(half_time, 0.006172252683297086)

    # Verify that at half time, the concentration of any species, for example `P`, is indeed halfway to its final value
    d = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0)
    #print(d)
    P_final = d["P"]
    P_halfway = P0 + (P_final - P0)/2
    #print(P_halfway)
    P_t = P0 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=half_time)
    #print(P_t)
    assert math.isclose(P_t, P_halfway)


    # Special case when A0 = B0
    A0=20
    B0=20
    half_time = MassAction_Analysis.half_time_synthesis(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0)
    #print(half_time)
    assert math.isclose(half_time, 0.005050948495652852)

    # Verify that at half time, the concentration of any species, for example `P`, is indeed halfway to its final value
    d = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0)
    #print(d)
    P_final = d["P"]
    P_halfway = P0 + (P_final - P0)/2
    #print(P_halfway)

    P_t = P0 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=half_time)
    #print(P_t)
    assert math.isclose(P_t, P_halfway)



def test_half_time_homodimerization_1():
    # Irreversible cases

    # Reaction 2 A -> P
    kF=8.

    half_time = MassAction_Analysis.half_time_homodimerization(kF=kF, kR=0, A0=10, P0=0)
    assert math.isclose(half_time, 0.00625)
    assert math.isclose(half_time, 1 / (2 * kF * 10))

    # Verify that at half time, the concentration of the product is indeed 1/2 of its final value of 5
    P_t = AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=kF, A0=10, t=half_time)
    assert math.isclose(P_t, 2.5)


def test_half_time_homodimerization_2():
    # Reversible cases

    # Reaction 2 A <-> P
    kF=8.
    kR=4.
    A0=10
    P0=2

    half_time = MassAction_Analysis.half_time_homodimerization(kF=kF, kR=kR, A0=A0, P0=P0)
    #print(half_time)
    assert math.isclose(half_time, 0.004532228591394029)

    # Verify that, at half time, the concentration of the product `P`, is indeed halfway to its final value
    d = MassAction_Analysis.compute_equilibrium_conc_homodimerization(kF=kF, kR=kR, A0=A0, P0=P0)
    #print(d)
    P_final = d["P"]
    #print(P_final)
    assert math.isclose(P_final, 6.125)
    P_halfway = P0 + (P_final - P0)/2       # Halfway between the initial P0 and the final value of P_final
    #print(P_halfway)
    assert math.isclose(P_halfway, 4.0625)

    delta_P = AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=kF, kR=kR, A0=A0, P0=P0, t=half_time)
    P_t = P0 + delta_P
    #print(P_t)
    assert math.isclose(P_t, P_halfway)



def test_half_time_decomposition_1():
    # Irreversible cases

    # Reaction R -> P + Q
    kF=8.
    R0=10.
    P0=20.

    half_time = MassAction_Analysis.half_time_decomposition_irreversible(kF=kF)
    #print(half_time)
    assert math.isclose(half_time, 0.0866433975699875)

    # Verify that at half time, the concentration of either product is indeed halfway between its initial and final values
    delta_P = AnalyticReactionSolver.exact_advance_decomposition_irreversible(kF=kF, R0=R0, t=half_time)
    P_t = delta_P + P0
    #print(P_t)      # 25
    assert math.isclose(P_t, P0 + 0.5 * R0)    # Halfway between the initial P0 and the final value of P0+R0


def test_half_time_decomposition_2():
    # Reversible cases

    # Reaction R <-> P + Q
    kF=8.
    kR=4.
    R0=10.
    P0=20.
    Q0=15.

    half_time = MassAction_Analysis.half_time_decomposition_reversible(kF=kF, kR=kR,
                                                R0=R0, P0=P0, Q0=Q0)
    #print(half_time)
    assert math.isclose(half_time, 0.007425972728920949)

    # Verify that, at half time, the concentration of either product is indeed halfway between its initial and final values
    d = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=kF, kR=kR, A0=R0, P0=P0, Q0=Q0)
    #print(d)        # {'A': 20.61013308097025, 'P': 9.38986691902975, 'Q': 4.38986691902975}
    P_final = d["P"]
    #print(P_final)
    assert math.isclose(P_final, 9.38986691902975)  # Notice that this reaction proceeded in reverse
    P_halfway = P0 + (P_final - P0)/2       # Halfway between the initial P0 and the final value of P_final
    #print(P_halfway)
    assert math.isclose(P_halfway, 14.694933459514875)

    delta_P = AnalyticReactionSolver.exact_advance_decomposition_reversible(kF=kF, kR=kR, X0=R0, Y0=P0, Z0=Q0, t=half_time)
    P_t = P0 + delta_P
    #print(P_t)
    assert math.isclose(P_t, P_halfway)



def test_half_time_homodimer_dissociation_1():
    # Irreversible cases

    # Reaction R -> 2 P
    kF=8.
    R0=10.
    P0=20.

    half_time = MassAction_Analysis.half_time_homodimer_dissociation_irreversible(kF=kF)
    #print(half_time)
    assert math.isclose(half_time, 0.0866433975699875)

    # Verify that at half time, the concentration of the product is indeed halfway between its initial and final values
    delta_P = AnalyticReactionSolver.exact_advance_homodimer_dissociation_irreversible(kF=kF, X0=R0, t=half_time)
    P_t = P0 + delta_P
    #print(P_t)      # 29.99999999999955
    assert math.isclose(P_t, P0 + R0)    # Halfway between the initial P0 and the final value of P0 + 2*R0


def test_half_time_homodimer_dissociation_2():
    # Reversible cases

    # Reaction R <-> 2 P
    kF=8.
    kR=4.
    R0=10.
    P0=20.

    half_time = MassAction_Analysis.half_time_homodimer_dissociation_reversible(kF=kF, kR=kR,
                                                R0=R0, P0=P0)
    #print(half_time)
    assert math.isclose(half_time, 0.0038132652538988617)

    # Verify that, at half time, the concentration of either product is indeed halfway between its initial and final values
    d = MassAction_Analysis.compute_equilibrium_conc_homodimer_dissociation(kF=kF, kR=kR, A0=R0, P0=P0)
    #print(d)        # {'A': 17.077855614887618, 'P': 5.844288770224761}
    P_final = d["P"]
    #print(P_final)
    assert math.isclose(P_final, 5.844288770224761)  # Notice that this reaction proceeded in reverse
    P_halfway = (P0 + P_final)/2       # Halfway between the initial P0 and the final value of P_final
    #print(P_halfway)
    assert math.isclose(P_halfway, 12.92214438511238)

    delta_P = AnalyticReactionSolver.exact_advance_homodimer_dissociation_reversible(kF=kF, kR=kR, X0=R0, Y0=P0, t=half_time)
    P_t = P0 + delta_P
    #print(P_t)
    assert math.isclose(P_t, P_halfway)





###########################################################################################

def test_compute_equilibrium_conc_elementary_decomposition():
    # A <-> 2 P
    result = MassAction_Analysis.compute_equilibrium_conc_homodimer_dissociation(kF=2, kR=3, A0=200., P0=40.)

    assert math.isclose(result["A"], 214.02745923365862)
    assert math.isclose(result["P"], 11.945081532682774)
    assert "B" not in result
    assert "Q" not in result

    # Verify from direct computation
    assert math.isclose(2 * 214.02745923365862 - 3 * 11.945081532682774 **2, 0, abs_tol=1e-09)   # Net flow is zero at equilibrium
    st = Stoichiometry({"A": -1, "P": 2})
    st.consistency_checker(conc_before={"A": 200, "P": 40}, conc_after={'A': 214.02745923365862, 'P': 11.945081532682774})   # Stoichiometry check


    # A <-> 2 P
    result = MassAction_Analysis.compute_equilibrium_conc_homodimer_dissociation(kF=2, kR=3, A0=40., P0=200.)

    assert math.isclose(result["A"], 135.2521556531214)
    assert math.isclose(result["P"], 9.49568869375716)
    assert "B" not in result
    assert "Q" not in result

    # Verify from direct computation
    assert math.isclose(2 * 135.2521556531214 - 3 * 9.49568869375716 **2, 0, abs_tol=1e-09)   # Net flow is zero at equilibrium
    st = Stoichiometry({"A": -1, "P": 2})
    st.consistency_checker(conc_before={"A": 40, "P": 200}, conc_after={'A': 135.2521556531214, 'P': 9.49568869375716})   # Stoichiometry check



def test_compute_equilibrium_conc_elementary_synthesis():

    # 2 A <-> P
    result = MassAction_Analysis.compute_equilibrium_conc_homodimerization(kF=3., kR=2., A0=200., P0=40.)
    assert math.isclose(result["A"], 9.49568869375716)
    assert math.isclose(result["P"], 135.2521556531214)
    assert "B" not in result
    assert "Q" not in result

    # Further verify.  Compute the reaction quotient with the equilibrium concentrations, i.e. the thermodynamic equilibrium constant
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(2,"A")], product_data=[(1,"P")],
                                                 conc={"A": 9.49568869375716, "P": 135.2521556531214})
    assert math.isclose(K, 3./2.)    # At the equilibrium concentrations, the reaction quotient of elementary equations equals kF/kR

    # Verify from direct computation
    assert math.isclose(3 * 9.49568869375716**2 - 2 * 135.2521556531214, 0, abs_tol=1e-09)              # Net flow is zero at equilibrium
    st = Stoichiometry({"A": -2, "P": 1})
    st.consistency_checker(conc_before={"A": 200, "P": 40}, conc_after={"A": 9.49568869375716, "P": 135.2521556531214})   # Stoichiometry check



    # X <-> 2 Y  , with kF = 2, kR = 3, and X0 = 200, Y0 = 40
    # Reverse, to obtain 2 Y <-> X, with kF = 3, kR = 2 (reversed rates), and X0 = 200, Y0 = 40
    result = MassAction_Analysis.compute_equilibrium_conc_homodimerization(kF=3, kR=2, A0=200., P0=40.)    # TODO: ditch
    assert math.isclose(result["A"], 9.49568869375716)
    assert math.isclose(result["P"], 135.2521556531214)
    assert "B" not in result
    assert "Q" not in result

    # i.e. [X]eq = 135.2521556531214 , and [Y]eq = 9.49568869375716
    # Verify from direct computation
    assert math.isclose(2 * 135.2521556531214 - 3 * 9.49568869375716**2, 0, abs_tol=1e-09)   # Net flow is zero at equilibrium



def test_compute_equilibrium_conc_mass_action():

    # Unimolecular reaction A <-> P
    result = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=3., kR=2., A0=80., P0=10.)
    assert math.isclose(result["A"], 36)
    assert math.isclose(result["P"], 54)
    assert "B" not in result
    assert "Q" not in result

    # Further verify
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(1,"A")], product_data=[(1,"P")],
                                                   conc={"A": 36, "P": 54})
    assert math.isclose(K, 3./2.)    # At the equilibrium concentrations, the reaction quotient of elementary equations equals kF/kR

    # Only the forward reaction
    result = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=3., kR=0, A0=80., P0=10.)
    assert math.isclose(result["A"], 0)
    assert math.isclose(result["P"], 90)
    assert "B" not in result
    assert "Q" not in result

    # Only the reverse reaction
    result = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=0, kR=2., A0=80., P0=10.)
    assert math.isclose(result["A"], 90)
    assert math.isclose(result["P"], 0)
    assert "B" not in result
    assert "Q" not in result

    # A + B <-> P
    result = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=5., kR=2., A0=10., B0=50., P0=20.)
    assert math.isclose(result["A"], 0.2948774087575341)
    assert math.isclose(result["B"], 40.294877408757536)
    assert math.isclose(result["P"], 29.705122591242464)
    assert "Q" not in result
    # Further verify
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(1,"A"), (1,"B")], product_data=[(1,"P")],
                                                   conc={"A": 0.2948774087575341, "B": 40.294877408757536, "P": 29.705122591242464})
    assert math.isclose(K, 5./2.)    # At the equilibrium concentrations, the reaction quotient of elementary equations equals kF/kR



def test__compute_equilibrium_conc_first_order():
    # Unimolecular reaction A <-> P
    with pytest.raises(Exception):
        MassAction_Analysis._compute_equilibrium_conc_first_order(kF=3., kR=2., a=1, p=1, A0=80., P0=10.,
                                                               b=0, B0=123., q=0, Q0=999.)      # Unexpected values for B0 and Q0

    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=3., kR=2., a=1, p=1, A0=80., P0=10.)
    assert math.isclose(result["A"], 36)
    assert math.isclose(result["P"], 54)
    assert "B" not in result
    assert "Q" not in result

    # Further verify
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(1,"A")], product_data=[(1,"P")],
                                                   conc={"A": 36, "P": 54})
    assert math.isclose(K, 3./2.)    # At the equilibrium concentrations, the reaction quotient of elementary equations equals kF/kR

    # Only the forward reaction
    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=3., kR=0, a=1, p=1, A0=80., P0=10.)
    assert math.isclose(result["A"], 0)
    assert math.isclose(result["P"], 90)
    assert "B" not in result
    assert "Q" not in result

    # Only the reverse reaction
    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=0, kR=2., a=1, p=1, A0=80., P0=10.)
    assert math.isclose(result["A"], 90)
    assert math.isclose(result["P"], 0)
    assert "B" not in result
    assert "Q" not in result

    # A + B <-> P
    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=5., kR=2., a=1, b=1, p=1, A0=10., B0=50., P0=20.)
    assert math.isclose(result["A"], 0.2948774087575341)
    assert math.isclose(result["B"], 40.294877408757536)
    assert math.isclose(result["P"], 29.705122591242464)
    assert "Q" not in result
    # Further verify
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(1,"A"), (1,"B")], product_data=[(1,"P")],
                                                   conc={"A": 0.2948774087575341, "B": 40.294877408757536, "P": 29.705122591242464})
    assert math.isclose(K, 5./2.)    # At the equilibrium concentrations, the reaction quotient of elementary equations equals kF/kR

    # 2 A <-> P  (expressed as A + A <-> P)
    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=3., kR=2., a=2, b=2, p=1, A0=200., B0=200., P0=40.)
    assert math.isclose(result["A"], 9.49568869375716)
    assert math.isclose(result["P"], 135.2521556531214)
    assert "Q" not in result

    # Further verify.  Compute the reaction quotient with the equilibrium concentrations, i.e. the thermodynamic equilibrium constant
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(2,"A")], product_data=[(1,"P")],
                                                 conc={"A": 9.49568869375716, "P": 135.2521556531214})
    assert math.isclose(K, 3./2.)    # At the equilibrium concentrations, the reaction quotient of elementary equations equals kF/kR

    # HYPOTHETICAL 1st order reaction A + B <-> P + Q
    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=10., kR=2., a=1, b=1, p=1, q=1, A0=1., B0=2., P0=3., Q0=4.)
    expected = {'A': 1.0894541729001368, 'B': 2.089454172900137, 'P': 2.910545827099863, 'Q': 3.910545827099863}
    for key in result.keys():
        assert math.isclose(result[key], expected[key])

    # Further verify.  Compute the reaction quotient with the equilibrium concentrations, i.e. the thermodynamic equilibrium constant
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(1,"A"), (1,"B")], product_data=[(1,"P"), (1,"Q")],
                                                   conc=expected)
    assert math.isclose(K, 10./2.)    # Non-elementary reaction, but still with kinetics following mass-action: the equilibrium constant equals to kF/kR


    # HYPOTHETICAL reaction A + 2 B <-> P + 3 Q, 1st order in all chemicals
    # This is a scenario of generalized kinetics (non-mass-action with respect to the stoichiometry),
    result = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=10., kR=2., a=1, b=2, p=1, q=3, A0=1., B0=2., P0=3., Q0=4.)
    expected = {'A': 1.0598463308126616, 'B': 2.119692661625323, 'P': 2.9401536691873384, 'Q': 3.8204610075620153}
    for key in result.keys():
        assert math.isclose(result[key], expected[key])

    # Further verify.  Compute the reaction quotient with the equilibrium concentrations, i.e. the thermodynamic equilibrium constant
    K = ThermoDynamics.compute_reaction_quotient(reactant_data=[(1,"A"), (2,"B")], product_data=[(1,"P"), (3,"Q")],
                                                 conc=expected)
    corrective_factor = (result["B"] / result["Q"]**2)      # Needed because we're dealing with generalized kinetics
                                                            # (non-mass-action with respect to the stoichiometry)
    assert math.isclose(K * corrective_factor, 10./2.)    # The "corrected" equilibrium constant equals to kF/kR
