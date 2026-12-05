import math

import pytest
import numpy as np
from life123.analytic_reaction_solver import AnalyticReactionSolver
from life123.species_registry import SpeciesRegistry
from life123.reactions import ReactionDefinition
from life123.kinetics.mass_action_analysis import MassAction_Analysis
from life123.reaction_simulator import ReactionSimulator



def test_exact_advance_unimolecular_reversible():
    # Reaction A <-> P

    incr = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=0)
    assert np.allclose(incr, 0)     # No change


    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=0.005)
    assert np.allclose(delta_p, 1.08636387)

    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=0.2)
    assert np.allclose(delta_p, 27.81330458845654)

    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=0.31739)
    assert np.allclose(delta_p, 35.)

    incr = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=1.12)
    assert np.allclose(incr, 53.837294-10)      # P(t) - P0


    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=100.)
    assert np.allclose(delta_p, 44.)

    equil = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=3., kR=2., a=1, A0=80., p=1, P0=10.)
    assert np.allclose(10.+delta_p, equil["P"])


def test_exact_advance_unimolecular_reversible_2():
    # Verify that the actual (numerically computed) reaction rate matches what's expected from the rate law,
    # at the middle point of 3 sampled points
    h = 0.0005
    t_start = 0.2
    p1 = 10. + AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=t_start)
    p2 = 10. + AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=t_start + h)
    a2 = 90 - p2    # From mass conservation
    p3 = 10. + AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=t_start + 2 * h)
    #print(p2)
    gradient = np.gradient([p1, p2, p3], h)
    derivative_p2 = gradient[1]
    rate_at_mid_point = 3 * a2 - 2 * p2     # kF * a2 - kR * p2
    assert np.allclose(derivative_p2, rate_at_mid_point)


def test_exact_advance_unimolecular_reversible_3():
    # Compare the exact solution against a fine-grained forward-Euler approximation

    exact_p = 10. + AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=3., kR=2., A0=80., P0=10., t=0.2)
    assert math.isclose(exact_p, 37.81330458845654)


    sim = ReactionSimulator(method="forward_euler", initial_conc={"A": 80., "P": 10.})
    sim.add_reaction( reactants="A", products="P",
                      kinetic_parameters={"kF": 3., "kR": 2.})
    sim.single_compartment_react(duration=0.2, n_steps = 200, variable_steps=False, silent=True)
    assert math.isclose(exact_p, sim.get_single_conc("P"), rel_tol=1e-02)



def test_exact_advance_unimolecular_irreversible():
    # Reaction A -> P
    # Compare against the REVERSIBLE reaction solver with zero reverse rate constant
    incr = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=0)
    assert np.allclose(incr, 0)     # No change

    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=0.005)
    assert np.allclose(delta_p, 1.191044831754994)

    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=0.31739)
    assert np.allclose(delta_p, 49.127783572982025)

    p = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=1.12)
    assert np.allclose(p, 77.22117928442091)

    incr = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=100.)
    assert np.allclose(incr, 80)


def test_exact_advance_unimolecular_irreversible_2():
    # Verify that the actual (numerically computed) reaction rate matches what's expected from the rate law, at the middle point
    h = 0.0005
    t_start = 0.3
    p1 = 10. + AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=t_start)
    p2 = 10. + AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=t_start + h)
    a2 = 90 - p2    # From mass conservation
    p3 = 10. + AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=3., R0=80., t=t_start + 2 * h)

    gradient = np.gradient([p1, p2, p3], h)
    derivative_p2 = gradient[1]
    rate_at_mid_point = 3 * a2   # kF * a2
    assert np.allclose(derivative_p2, rate_at_mid_point)



def assert_numerically_close(actual, expected):
    assert math.isclose(actual, expected,
                        rel_tol=1e-8,
                        abs_tol=1e-11)


def test_exact_advance_synthesis_reversible_1():
    # Reaction A + B <-> P

    # General case A0 != B0

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0)
    assert Delta_P == 0.     # No change

    # The comparison values below are from Octave, v. 10.3.0  ;  for example:
    '''
    lsode_options("absolute tolerance", 1e-12);
    lsode_options("relative tolerance", 1e-10);
    
    kf = 5.0;
    kr = 2.0;
    a0 = 10.0;
    b0 = 50.0;
    p0 = 20.0;
    
    p_init = p0;
    
    t = [0, 0.0001, 0.0003, 0.0004, 0.0005, 0.0007, 0.001, 0.0015, 0.002, 0.003, 0.005, 0.008, 0.01, 1.];
    
    function dpdt = bimol_ode(p, t, kf, kr, a0, b0, p0)
      dpdt = kf * (a0 - p + p0) .* (b0 - p + p0) - kr * p;
    end
    
    p = lsode(@(p,t) bimol_ode(p,t,kf,kr,a0,b0,p0), p_init, t);
    
    format long
    p
    '''
    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.0001)
    assert_numerically_close(Delta_P, 0.24233229989273042)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.0003)
    assert np.allclose(Delta_P, 0.70580470925962)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.0004)
    assert_numerically_close(Delta_P, 0.92746192779109)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.0005)
    assert_numerically_close(Delta_P, 1.14272449451510)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.0007)
    assert_numerically_close(Delta_P, 1.55497320836003)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.001)
    assert_numerically_close(Delta_P, 2.13079644707523)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.0015)
    assert_numerically_close(Delta_P, 2.98939523899655)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.002)
    assert_numerically_close(Delta_P, 3.73870896747882)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.003)
    assert_numerically_close(Delta_P, 4.97201963453988)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.005)
    assert_numerically_close(Delta_P, 6.68110034281166)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.008)
    assert_numerically_close(Delta_P, 8.12354983857080)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=0.01)
    assert_numerically_close(Delta_P, 8.66884983321557)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=1.)
    assert_numerically_close(Delta_P, 9.70512259124693)


    # Verify reaching equilibrium at a large t
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=10.)
    eq = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=5., kR=2., a=1, A0=10., b=1, B0=50., p=1, P0=20.)
    assert_numerically_close(P_t, eq["P"])    # 29.705122591242464


    # Special case A0 = B0
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=35, B0=35, P0=20., t=0.002)
    assert_numerically_close(P_t, 28.99659131142920)


    # More equilibria tests, at a large t, for different parameter and initial concentrations
    P_t = 1.1 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=4., kR=22., A0=1.5, B0=0.08, P0=1.1, t=5.)
    eq = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=4., kR=22., a=1, A0=1.5, b=1, B0=0.08, p=1, P0=1.1)
    assert_numerically_close(P_t, eq["P"])    # 0.34330359462063



def test_exact_advance_synthesis_reversible_2():
    # Verify that the actual (numerically computed) reaction rate matches what's expected from the rate law,
    # at the middle point of 3

    # Case where `A` is the limiting reagent
    A0=10
    B0=50
    P0=20
    kF=5
    kR=2

    #print(ReactionKinetics._compute_equilibrium_conc_first_order(kF=kF, kR=kR, a=1, A0=A0, p=1, P0=P0, b=1, B0=B0))
    #Equilibrium at {'A': 0.2948774087575341, 'B': 40.294877408757536, 'P': 29.705122591242464}

    h = 0.00001
    t_start = 0.002
    times = t_start + h * np.arange(3)

    # Sample at 3 closely-spaced points
    p = [P0 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=t)
         for t in times
         ]
    #print(p)    # [23.738708979042038, 23.752698461282, 23.766650993990154]

    p_middle = p[1]
    a_middle = A0 - (p_middle - P0)    # From mass conservation
    b_middle = B0 - (p_middle - P0)    # From mass conservation

    #print(a_middle, b_middle)        # 6.247301538717998 46.247301538718
    gradient = np.gradient(p, h)
    derivative_middle = gradient[1]
    rate_at_mid_point = kF * a_middle * b_middle - kR * p_middle    # kF [A] [B] - kR [P]
    assert np.allclose(derivative_middle, rate_at_mid_point)


    # Case where `B` is the limiting reagent
    A0=60
    B0=30
    P0=10
    kF=7
    kR=3

    #print(ReactionKinetics._compute_equilibrium_conc_first_order(kF=kF, kR=kR, a=1, A0=A0, p=1, P0=P0, b=1, B0=B0))
    #Equilibrium at {'A': 30.553318635734474, 'B': 0.5533186357344739, 'P': 39.44668136426553}

    h = 0.00001
    t_start = 0.002
    times = t_start + h * np.arange(3)

    # Sample at 3 closely-spaced points
    p = [P0 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=t)
         for t in times
         ]
    #print(p)    # [25.243842573299553, 25.289220064086344, 25.334407842935416]
    p_middle = p[1]
    a_middle = A0 - (p_middle - P0)    # From mass conservation
    b_middle = B0 - (p_middle - P0)    # From mass conservation

    #print(a_middle, b_middle)   44.710779935913656 14.710779935913656
    gradient = np.gradient(p, h)
    derivative_middle = gradient[1]
    rate_at_mid_point = kF * a_middle * b_middle - kR * p_middle  # kF [A] [B] - kR [P]
    assert np.allclose(derivative_middle, rate_at_mid_point)


    # Case where A0 = B0 (symmetric reactants)
    A0=8
    B0=8
    P0=30
    kF=5
    kR=8

    #print(ReactionKinetics._compute_equilibrium_conc_first_order(kF=kF, kR=kR, a=1, A0=A0, p=1, P0=P0, b=1, B0=B0))
    #Equilibrium at {'A': 7.038367176906169, 'B': 7.038367176906169, 'P': 30.96163282309383}

    h = 0.00005
    t_start = 0.01
    times = t_start + h * np.arange(3)

    # Sample at 3 closely-spaced points
    p = [P0 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=t)
         for t in times
         ]
    #print(p)    # [30.536666653790505, 30.538373794434957, 30.54007389774443]
    p_middle = p[1]
    a_middle = A0 - (p_middle - P0)    # From mass conservation
    b_middle = B0 - (p_middle - P0)    # From mass conservation

    #print(a_middle, b_middle, p)    # 7.461626205565043 7.461626205565043
    gradient = np.gradient(p, h)
    derivative_middle = gradient[1]
    rate_at_mid_point = kF * a_middle * b_middle - kR * p_middle  # kF [A] [B] - kR [P]
    assert np.allclose(derivative_middle, rate_at_mid_point)      # 34.072337802395566



def test_exact_advance_synthesis_reversible_3():
    # Compare the exact solution against a fine-grained forward Euler approximation

    # Reaction A + B <-> P

    time_interval = 0.001

    exact_p = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=time_interval)
    assert math.isclose(exact_p, 22.130796453845)

    sim = ReactionSimulator(method="forward_euler", initial_conc={"A": 10., "B": 50., "P": 20.})
    sim.add_reaction( reactants=["A", "B"], products="P",
                      kinetic_parameters={"kF": 5., "kR": 2.})
    sim.single_compartment_react(duration=time_interval, n_steps=200, variable_steps=False, silent=True)
    assert math.isclose(exact_p, sim.get_single_conc("P"), rel_tol=1e-04)


    # Let's do a second identical round, to double the time advance

    exact_p = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=time_interval * 2)
    assert math.isclose(exact_p, 23.738708979042038)

    sim.single_compartment_react(duration=time_interval, n_steps=200, variable_steps=False, silent=True)  # A second identical duration
    assert math.isclose(sim.system_time, time_interval * 2)
    assert math.isclose(exact_p, sim.get_single_conc("P"), rel_tol=1e-04)



def test_exact_advance_synthesis_reversible_4():
    # Explore a scenario with extreme values

    # Reaction F + A <-> B
    F0 = 0.018
    A0 = 0.031
    B0 = 0.004
    delta_t = 1e-16
    kF = 7.607e-27
    kR = 1.9472e+09

    # Exact solution
    # Note: The solver's generic A, B, P correspond to network species F, A, B
    delta_b = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=F0, B0=A0, P0=B0, t=delta_t)
    assert math.isclose(delta_b, -7.788799241682481e-10)

    # Numeric solution: the time increment is so small that a single forward-Euler step gives an excellent approximation
    sim = ReactionSimulator(method="forward_euler", initial_conc={"A": A0, "B": B0, "F": F0})
    sim.add_reaction( reactants=["F", "A"], products="B",
                      kinetic_parameters={"kF": kF, "kR": kR})
    rxn = sim.get_single_reaction(0)
    euler_deltas, _ = sim.forward_euler_single_rxn(rxn=rxn, conc_init={"A": A0, "B": B0, "F": F0}, delta_time=delta_t)
    #print(euler_deltas["B"])    # -7.7888e-10
    assert math.isclose(delta_b, euler_deltas["B"], rel_tol=0, abs_tol=1e-16)



def test_exact_advance_synthesis_irreversible():
    # Reaction A + B -> P
    # We'll start with `A` as the limiting reagent
    # No change at time 0
    Delta_t = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=0)
    assert np.allclose(Delta_t, 0)

    # Compare against the REVERSIBLE reaction solver with a near-zero reverse rate constant : not exactly zero, because its
    # implementation reverts to the irreversible solver when the reverse rate constant is very close to zero
    eps = 0.00001
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=0.01)
    c = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=eps, A0=10., B0=50., P0=20., t=0.01)
    assert np.allclose(P_t, c)  # 28.8871974442945

    Delta_t = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=0.01)
    D_c = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=eps, A0=10., B0=50., P0=20., t=0.01)
    assert np.allclose(Delta_t, D_c)

    for t  in [0.0003, 0.0004, 0.5, 0.0007, 0.001, 0.0015, 0.002, 0.003, 0.005, 0.008, 0.01, 1.]:
        P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=t)
        c = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=eps, A0=10., B0=50., P0=20., t=t)
        assert np.allclose(P_t, c)


    # A time so large that the reaction has gone to completion (`A` being the limiting reagent)
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=3.)
    assert np.allclose(P_t, 30.)    # All `A`(the limiting reagent) converted to `P`

    # A value of t so ridiculously large that an OverflowError is caused (but caught) in the internal math.exp usage
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=200.)
    assert np.allclose(P_t, 30.)    # All `A`(the limiting reagent) converted to `P`


    # Now, let `B` be the limiting reagent at large times
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=5., P0=20., t=3.)
    assert np.allclose(P_t, 25.)    # All `B`(the limiting reagent) converted to `P`

    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=5., P0=20., t=200.)
    assert np.allclose(P_t, 25.)    # All `B`(the limiting reagent) converted to `P`


    # If either A0 or B0 is zero, the reaction doesn't proceed
    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=0, B0=50., P0=20., t=1.)
    assert np.allclose(Delta_P, 0)

    Delta_P = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=0, P0=20., t=1.)
    assert np.allclose(Delta_P, 0)


    # Case A0 = B0

    # No change at time 0
    delta_P = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=30, B0=30, P0=20, t=0)
    assert np.allclose(delta_P, 0)     # No change


    for t  in [0.0003, 0.0004, 0.0007, 0.001, 0.0015, 0.002, 0.003, 0.005, 0.008, 0.01, 0.5, 1.]:
        P_t =        20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=30, B0=30, P0=20, t=t)
        # Compare with the non-special case where A0 != B0 (use values that are close, but not so close that they
        # will trigger the np.allclose(A0, B0) inside the function - and hence a special handling)
        P_t_approx = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=30, B0=30.001, P0=20, t=t)
        assert np.allclose(P_t, P_t_approx, rtol=1e-04, atol=1e-08)     # Be relatively lenient, because B0 could not be made too close to A0

        # Compare with the reversible solver, in a scenario with a tiny reverse rate constant (but not so small as to trigger a switch
        # to the irreversible solver)
        c = 20. + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=5., kR=eps, A0=30, B0=30, P0=20, t=t)
        assert np.allclose(P_t, c)


    # A time so large that the reaction has gone to completion
    P_t = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=30, B0=30, P0=20, t=1000.)
    assert np.allclose(P_t, 50.)    # The reagents fully converted to `P`


def test_exact_advance_synthesis_irreversible_2():
    # Verify that the actual (numerically computed) reaction rate matches what's expected from the rate law,
    # at the middle one of 3 points
    h = 0.00001
    t_start = 0.003
    p1 = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50, P0=20., t=t_start)
    p2 = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50, P0=20., t=t_start + h)
    a2 = 10 - (p2 - 20)    # From mass conservation
    b2 = 50 - (p2 - 20)    # From mass conservation
    p3 = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50, P0=20., t=t_start + 2 * h)
    #print(a2, b2, p2)
    gradient = np.gradient([p1, p2, p3], h)
    derivative_p2 = gradient[1]
    rate_at_mid_point = 5 * a2 * b2   # kF * a2 * b2
    assert np.allclose(derivative_p2, rate_at_mid_point)


def test_exact_advance_synthesis_irreversible_3():
    # Compare the exact solution against a fine-grained forward Euler approximation

    # Reaction A + B -> P

    t_final = 0.01

    exact_p = 20. + AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=5., A0=10., B0=50., P0=20., t=t_final)
    assert math.isclose(exact_p, 28.8871974442945)

    sim = ReactionSimulator(method="forward_euler", initial_conc={"A": 10., "B": 50., "P": 20.})
    sim.add_reaction( reactants=["A", "B"], products="P",
                      kinetic_parameters={"kF": 5., "kR": 0})
    sim.single_compartment_react(duration=t_final, n_steps=200, variable_steps=False, silent=True)
    assert math.isclose(exact_p, sim.get_single_conc("P"), rel_tol=1e-03)



def test_exact_advance_homodimerization_irreversible():
    # Reaction 2 A -> P
    kF=15.

    # t = 0
    delta_P = AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=kF, A0=12,  t=0)
    assert np.allclose(delta_P, 0)          # Nothing changed at t=0

    # Very large t
    delta_P = AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=kF, A0=12,  t=200)
    assert np.allclose(4.+delta_P, 10)         # 12/2 + 4.  All reactant converted to product at sufficiently large time

    # Verify that at t = half time, the concentration of the product is indeed halfway from initial value of 4 to final value of 10
    half_time = MassAction_Analysis.half_time_homodimerization(kF=kF, kR=0, A0=12, P0=4)
    delta_P = AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=kF, A0=12,  t=half_time)
    assert np.allclose(4.+delta_P, 7)



    # Verify that the reaction rate computed from the concentration trajectories matches what's expected from the rate law,
    # at the middle one of 3 points
    h = 0.0001
    t_start = 0.05
    P0 = 20.
    p1 = 20. + AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=5., A0=10., t=t_start)
    p2 = 20. + AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=5., A0=10., t=t_start + h)
    a2 = 10 - 2*(p2 - 20)    # From mass conservation   2 A -> P
    p3 = 20. + AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=5., A0=10., t=t_start + 2 * h)
    #print([p1, p2, p3])
    #print(a2, p2)
    gradient = np.gradient([p1, p2, p3], h)
    derivative_p2 = gradient[1]
    rate_at_mid_point = 5 * a2 * a2   # kF * a2 * a2
    assert np.allclose(derivative_p2, rate_at_mid_point)



def test_exact_advance_homodimerization_reversible():
    # Reaction 2 A <-> P
    kF=15.
    kR=10.

    # t = 0
    P_t = 4 + AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=kF, kR=kR, A0=12, P0=4, t=0)
    assert np.allclose(P_t, 4)          # Nothing changed at t=0

    # Very large t
    eq = MassAction_Analysis.compute_equilibrium_conc_homodimerization(kF=kF, kR=kR, A0=12, P0=4)
    #print(eq)       # {'A': 2.4206957827100037, 'P': 8.789652108644997}
    P_t_final = 4 + AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=kF, kR=kR, A0=12, P0=4, t=100)
    assert np.allclose(P_t_final, eq["P"])

    # Verify that at t = half time, the concentration of the product is indeed halfway from initial value of 4 to final value of P_t_final (8.78965)
    half_time = MassAction_Analysis.half_time_homodimerization(kF=kF, kR=kR, A0=12, P0=4)
    #print(f"half_time: , {half_time}")      # 0.0019366402
    P_t = 4 + AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=kF, kR=kR, A0=12, P0=4, t=half_time)
    #print(P_t)                              # 6.394826054322497
    expected_P = (4 + P_t_final) / 2
    assert np.allclose(P_t, expected_P)

    delta_P = AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=kF, kR=kR, A0=12, P0=4, t=half_time)
    assert np.allclose(delta_P, expected_P -4)      # Incremental



    # Verify that the reaction rate computed from the concentration trajectories matches what's expected from the rate law,
    # at the middle one of 3 points
    h = 0.0001
    t_start = 0.05
    p1 = 20. + AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=5., kR=2, A0=10., P0=20., t=t_start)
    p2 = 20. + AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=5., kR=2, A0=10., P0=20., t=t_start + h)
    a2 = 10 - 2*(p2 - 20)    # From mass conservation   2 A <-> P
    p3 = 20. + AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=5., kR=2, A0=10., P0=20., t=t_start + 2 * h)
    #print([p1, p2, p3])
    #print(a2, p2)
    gradient = np.gradient([p1, p2, p3], h)
    derivative_p2 = gradient[1]
    rate_at_mid_point = 5 * a2 * a2 - 2 * p2    # kF * a2 * a2 - kR * p2
    assert np.allclose(derivative_p2, rate_at_mid_point)

    with pytest.raises(Exception):      # kR = 0 isn't handled by this function
        AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=5., kR=0, A0=10., P0=20., t=0.05)



def test_approx_solution_synthesis_rxn():
    # Reaction A + B <-> P
    kF=5.
    kR=2.
    A0=10.
    B0=50.
    P0=20.

    with pytest.raises(Exception):
        AnalyticReactionSolver.approx_solution_synthesis_reversible(kF=0, kR=kR, A0=A0, B0=B0, P0=P0, t=0)   # kF cannot be zero

    delta_p = AnalyticReactionSolver.approx_solution_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=0)
    assert np.allclose(delta_p, 0)      # No change

    #equil = ReactionKinetics._compute_equilibrium_conc_first_order(kF=kF, kR=kR, a=1, A0=A0, p=1, P0=P0, b=1, B0=B0)
    #print(equil)       # {'A': 0.2948774087575341, 'B': 40.294877408757536, 'P': 29.705122591242464}

    p = P0 + AnalyticReactionSolver.approx_solution_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=0.1)
    assert np.allclose(p, 29.705122591242464)       # Reaching the equilibrium value after a sufficiently long time


    # Process a whole array of times in one call
    t = np.array([0, 0.000864, 0.001555, 0.009850, 0.067400])
    result =  P0 + AnalyticReactionSolver.approx_solution_synthesis_reversible(kF=5., kR=2., A0=10., B0=50., P0=20., t=t)
    assert np.allclose(result, [20., 22.11257633, 23.46603241, 29.11416425, 29.70512254])

    # Compare against exact solution
    for t in [0, 0.000864, 0.001555, 0.009850, 0.067400]:
        p_approx =  P0 + AnalyticReactionSolver.approx_solution_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=t)
        p_exact =  P0 + AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0, t=t)
        assert abs(p_approx - p_exact) / p_exact < 0.02     # Less than 2% discrepancy



def test_approx_solution_synthesis_rxn_ALT():
    pass    # TODO
