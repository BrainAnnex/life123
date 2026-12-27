import pytest
import numpy as np

from life123.life123_ode_solver import Life123_ODE_Solver
from life123.reaction_simulator import ReactionSimulator
from life123.species_registry import SpeciesRegistry
from life123.reactions import ReactionDefinition
from life123.life123_ode_solver import ExcessiveTimeStepHard
from life123.kinetics import Custom_Model
from tests.utilities.comparisons import *




def update_concentrations(conc, delta_conc) -> None:
    """
    UTILITY HELPER FUNCTION.  TODO: eventually move to one of the libraries

    Update the values of the dict `conc` based on the increments in `delta_conc` for the corresponding keys

    :param conc:
    :param delta_conc:
    :return:            None
    """
    for k in conc:
        conc[k] += delta_conc.get(k, 0)     # Missing values default to zero



################################################################################

def test_dispatcher_single_rxn_1_a():
    # Reaction: A <-> B   (comparison of "forward_euler", "heun" and "analytic")

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants="A", products="B",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3., "kR": 2.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "ONE_TO_ONE"
    assert rxn_sim.model.reversible

    conc_init={"A": 10, "B": 50}

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=0.1)
    assert compare_dicts(delta_conc, {'A': 7, 'B': -7})
    assert math.isclose(rate, -70)
    assert math.isclose(rate, 3. * 10 - 2. * 50)

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=0.1)
    assert compare_dicts(delta_conc, {'A': 5.25, 'B': -5.25})
    assert math.isclose(rate, -70)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=0.1)
    assert compare_dicts(delta_conc, {'A': 5.508570764023133, 'B': -5.508570764023133}) # A lot closer to Heun than to forward Euler!
    assert math.isclose(rate, -70)


    # A large time step

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=0.8)
    assert compare_dicts(delta_conc, {'A': 56, 'B': -56})   # Note: these increments would make [B] negative!
    assert math.isclose(rate, -70)

    sim = ReactionSimulator(method="heun")
    with pytest.raises(ExcessiveTimeStepHard):
        # Heun detects that this step is excessively large
        Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=0.8)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=0.8)
    assert compare_dicts(delta_conc, {'A': 13.74358105555772, 'B': -13.74358105555772})
    assert math.isclose(rate, -70)



def test_dispatcher_single_rxn_1_b():
    # Reaction: A -> B   (Irreversible)

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants="A", products="B",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "ONE_TO_ONE"
    assert not rxn_sim.model.reversible

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -3.0, 'B': 3.0})
    assert math.isclose(rate, 30)
    assert math.isclose(rate, 3. * 10)

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -2.55, 'B': 2.55})
    assert math.isclose(rate, 30)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -2.591817793182822, 'B': 2.591817793182822}) # Decisively closer to Heun than to forward Euler!
    assert math.isclose(rate, 30)


    # A large time step

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.4)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -12, 'B': 12})         # Note: these increments would make [A] negative!
    assert math.isclose(rate, 30)

    sim = ReactionSimulator(method="heun")
    with pytest.raises(ExcessiveTimeStepHard):
        # Heun detects that this step is excessively large
        Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.4)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.4)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -6.98805788087798, 'B': 6.98805788087798})
    assert math.isclose(rate, 30)



def test_dispatcher_single_rxn_2_a():
    # Reaction: A + B <-> P

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants=["A", "B"], products="P",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 5., "kR": 2.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "TWO_DISTINCT_TO_ONE"
    assert rxn_sim.model.reversible

    conc_init = {"A": 10, "B": 50, "P":20}
    delta_time = 0.0001

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.246, 'B': -0.246, 'P': 0.246})
    assert math.isclose(rate, 2460)
    assert math.isclose(rate, 5. * 10 * 50 - 2. * 20)


    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.242300529, 'B': -0.242300529, 'P': 0.242300529})
    assert math.isclose(rate, 2460)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.24233229989273042, 'B': -0.24233229989273042, 'P': 0.24233229989273042})
                                     # A lot closer to Heun than to forward Euler!
    assert math.isclose(rate, 2460)


def test_dispatcher_single_rxn_2_b():
    # Reaction: A + B -> P

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants=["A", "B"], products="P",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 4.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "TWO_DISTINCT_TO_ONE"
    assert not rxn_sim.model.reversible

    conc_init = {"A": 10, "B": 30, "P":20}
    delta_time = 0.005

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -6.0, 'B': -6.0, 'P': 6.0})
    assert math.isclose(rate, 1200)
    assert math.isclose(rate, 4. * 10 * 30 )

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -3.96, 'B': -3.96, 'P': 3.96})
    assert math.isclose(rate, 1200)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -4.245389415872584, 'B': -4.245389415872584, 'P': 4.245389415872584})
                                     # A lot closer to Heun than to forward Euler!
    assert math.isclose(rate, 1200)



    # The case A0 = B0 is treated separately by the analytic solver
    conc_init = {"A": 8, "B": 8, "P":30}
    delta_time = 0.005

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.28, 'B': -1.28, 'P': 1.28})
    assert math.isclose(rate, 256)
    assert math.isclose(rate, 4. * 8 * 8 )

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.091584, 'B': -1.091584, 'P': 1.091584})
    assert math.isclose(rate, 256)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.1034482758620712, 'B': -1.1034482758620712, 'P': 1.1034482758620712})
                                     # Definitely closer to Heun than to forward Euler!
    assert math.isclose(rate, 256)



def test_dispatcher_single_rxn_3_a():
    # Reaction: 2 A <-> P

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants=[(2, "A")], products="P",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3., "kR": 80.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "TWO_IDENTICAL_TO_ONE"
    assert rxn_sim.model.reversible

    conc_init = {"A": 30, "P":25}
    delta_time = 0.002

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -2.8, 'P': 1.4})
    assert math.isclose(rate, 700)
    assert math.isclose(rate, 3. * 30**2 - 80. * 25)

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.61504, 'P': 0.80752})
    assert math.isclose(rate, 700)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.8757038368474142, 'P': 0.9378519184237071})
                                     # Much closer to Heun than to forward Euler!
    assert math.isclose(rate, 700)


def test_dispatcher_single_rxn_3_b():
    # Reaction: 2 A -> P

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants=[(2, "A")], products="P",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 5.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "TWO_IDENTICAL_TO_ONE"
    assert not rxn_sim.model.reversible

    conc_init = {"A": 30, "P":20}
    delta_time = 0.002

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -18.0, 'P': 9.0})
    assert math.isclose(rate, 4500)
    assert math.isclose(rate, 5. * 30**2)

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -10.44, 'P': 5.22})
    assert math.isclose(rate, 4500)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -11.25, 'P': 5.625})
                                     # Much closer to Heun than to forward Euler!
    assert math.isclose(rate, 4500)



def test_dispatcher_single_rxn_4_a():
    # Reaction: P <-> A + B   [Note: same as reaction previously looked at, A + B <-> P, with kF and kR reversed]

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants="P", products=["A", "B"],
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 2., "kR": 5.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_DISTINCT"
    assert rxn_sim.model.reversible

    conc_init = {"A": 10, "B": 50, "P":20}
    delta_time = 0.0001

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.246, 'B': -0.246, 'P': 0.246})
    assert math.isclose(rate, -2460)
    assert math.isclose(rate, 2. * 20 - 5. * 10 * 50)   # Flipped sign (relative to reaction written as A + B <-> P)


    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.242300529, 'B': -0.242300529, 'P': 0.242300529})
    assert math.isclose(rate, -2460)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.24233229989273042, 'B': -0.24233229989273042, 'P': 0.24233229989273042})
                                     # A lot closer to Heun than to forward Euler!
    assert math.isclose(rate, -2460)


def test_dispatcher_single_rxn_4_b():
    # Reaction: R -> P + Q

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants="R", products=["P", "Q"],
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 7.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_DISTINCT"
    assert not rxn_sim.model.reversible

    conc_init = {"R": 8, "P": 30, "Q": 15}
    delta_time = 0.05

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'R': -2.8, 'P': 2.8, 'Q': 2.8, })
    assert math.isclose(rate, 56)
    assert math.isclose(rate, 7. * 8 )

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'R': -2.31, 'P': 2.31, 'Q': 2.31})
    assert math.isclose(rate, 56)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'R': -2.362495282250293, 'P': 2.362495282250293, 'Q': 2.362495282250293})
                                     # Much closer to Heun than to forward Euler!
    assert math.isclose(rate, 56)



def test_dispatcher_single_rxn_5_a():
    # Reaction: P <-> 2 A         [Note: same as reaction previously looked at, 2 A <-> P, with kF and kR reversed]

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants="P", products=[(2, "A")],
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 80., "kR": 3.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_IDENTICAL"
    assert rxn_sim.model.reversible

    conc_init = {"A": 30, "P":25}
    delta_time = 0.002

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -2.8, 'P': 1.4})
    assert math.isclose(rate, -700)
    assert math.isclose(rate, 80. * 25 - 3. * 30**2)    # Flipped sign from before

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.61504, 'P': 0.80752})
    assert math.isclose(rate, -700)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'A': -1.8757038368474142, 'P': 0.9378519184237071})
                                     # Much closer to Heun than to forward Euler!
    assert math.isclose(rate, -700)


def test_dispatcher_single_rxn_5_b():
    # Reaction: R -> 2 P

    species_registry = SpeciesRegistry()

    rxn_defn = ReactionDefinition(reactants="R", products=[(2, "P")],
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 7.})
    rxn_sim = rxn_defn.sim_reactions[0]
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_IDENTICAL"
    assert not rxn_sim.model.reversible

    conc_init = {"R": 20, "P": 120}
    delta_time = 0.05

    sim = ReactionSimulator(method="forward_euler")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc,{'R': -7.0, 'P': 14.0})
    assert math.isclose(rate, 140)
    assert math.isclose(rate, 7. * 20)

    sim = ReactionSimulator(method="heun")
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'R': -5.775, 'P': 11.55})
    assert math.isclose(rate, 140)

    sim = ReactionSimulator(method="analytic")  # EXACT solution
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)
    assert compare_dicts(delta_conc, {'R': -5.9062382056257325, 'P': 11.812476411251465})
                                     # Much closer to Heun than to forward Euler!
    assert math.isclose(rate, 140)



def test_analytic_solver_single_rxn_1():
    # "ONE_TO_ONE"

    sim = ReactionSimulator(method="analytic")

    # Reaction : A <-> B
    sim.add_reaction(reactants="A", products="B",
                     reaction_model="mass action", kinetic_parameters={"kF": 3., "kR": 2.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "ONE_TO_ONE"

    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    assert compare_dicts(delta_conc, {'A': 5.508570764023133, 'B': -5.508570764023133})
    assert math.isclose(rate, -70)      # 3. * 10 - 2. * 50.


    # Fresh start with a new reaction A -> B (irreversible)
    sim.reaction_registry.clear_reactions_data()
    sim.add_reaction(reactants="A", products="B",
                     reaction_model="mass action", kinetic_parameters={"kF": 3.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert not rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "ONE_TO_ONE"

    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 80, "B": 20}, delta_time=0.31739)
    assert compare_dicts(delta_conc, {'A': -49.127783572982025, 'B': 49.127783572982025})
    assert math.isclose(rate, 240)     # 3. * 80



def test_analytic_solver_single_rxn_2():

    sim = ReactionSimulator(method="analytic")

    conc_init = {"A": 10, "B": 50, "P":20}
    delta_time = 0.0001

    # Reaction A + B <-> P

    sim.add_reaction(reactants=["A", "B"], products="P",
                     reaction_model="mass action", kinetic_parameters={"kF": 5., "kR": 2.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "TWO_DISTINCT_TO_ONE"

    delta_conc = Life123_ODE_Solver.analytic_solver_single_rxn(rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.24233229989273042, 'B': -0.24233229989273042, 'P': 0.24233229989273042})
    # Note: the above values were validated against numerical approximations in one of the test_dispatcher_single_rxn's


    # Fresh start with a new reaction P <-> A + B
    # (simply the same as the previous reversible reaction A + B <-> P , as long as kF and kR are reversed)
    sim.reaction_registry.clear_reactions_data()
    sim.add_reaction(reactants="P", products=["A", "B"],
                     reaction_model="mass action", kinetic_parameters={"kF": 2., "kR": 5.}) # Notice the REVERSAL of kF and kR
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_DISTINCT"

    delta_conc = Life123_ODE_Solver.analytic_solver_single_rxn(rxn=rxn_sim, conc_init=conc_init, delta_time=delta_time)
    assert compare_dicts(delta_conc, {'A': -0.24233229989273042, 'B': -0.24233229989273042, 'P': 0.24233229989273042})
    # Same as before



def test_analytic_solver_single_rxn_2_b():
    # Irreversible reactions

    sim = ReactionSimulator(method="analytic")

    # Reaction A + B -> P  (irreversible)
    sim.add_reaction(reactants=["A", "B"], products="P",
                     reaction_model="mass action", kinetic_parameters={"kF": 5.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert not rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "TWO_DISTINCT_TO_ONE"

    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"A": 10, "B": 50, "P":20}, delta_time=0.01)
    assert compare_dicts(delta_conc, {'A': -8.8871974442945, 'B': -8.8871974442945, 'P': 8.8871974442945})
    assert math.isclose(rate, 2500)     # 5. * 10 * 50 - 2. * 20


    # Fresh start with a new reaction R -> P + Q  (irreversible)
    sim.reaction_registry.clear_reactions_data()
    sim.add_reaction(reactants="R", products=["P", "Q"],
                     reaction_model="mass action", kinetic_parameters={"kF": 3.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert not rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_DISTINCT"

    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"R": 80, "P": 20, "Q":100}, delta_time=0.31739)
    assert compare_dicts(delta_conc, {'R': -49.127783572982025, 'P': 49.127783572982025, 'Q': 49.127783572982025})
    assert math.isclose(rate, 240)        # 3. * 80



def test_analytic_solver_single_rxn_3():
    # "TWO_IDENTICAL_TO_ONE" (special cases  2 A -> P  and  2 A <-> P)

    conc_init = {"A": 30, "P":20}
    delta_time = 0.005

    sim = ReactionSimulator(method="forward_euler")

    # Reaction 2 A -> P  (irreversible)
    sim.add_reaction(reactants=["A", "A"], products="P",
                     reaction_model="mass action", kinetic_parameters={"kF": 5.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert not rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "TWO_IDENTICAL_TO_ONE"

    # First, simulate the time advance numerically...
    sim.set_conc(conc=conc_init)
    sim.single_compartment_react(first_step=0.00001, target_end_time=delta_time,
                                 variable_steps=False, silent=True)
    final_state = sim.system.get_conc_as_dict()
    #print(final_state)      # {'A': 11.986791103710114, 'P': 29.00660444814495}

    # ... then compare it to the analytic value
    delta_conc = Life123_ODE_Solver.analytic_solver_single_rxn(rxn=rxn_sim,
                                                               conc_init=conc_init, delta_time=delta_time)
    #print(deltas)   # {'A': -18.0, 'P': 9.0}
    assert math.isclose(delta_conc["A"], final_state["A"]-conc_init["A"], rel_tol=1e-03)
    assert math.isclose(delta_conc["P"], final_state["P"]-conc_init["P"], rel_tol=1e-03)



    # Fresh start with reaction 2 A <-> P  (reversible)
    sim = ReactionSimulator(method="forward_euler")
    sim.add_reaction(reactants=[(2, "A")], products="P",
                     reaction_model="mass action", kinetic_parameters={"kF": 5., "kR": 2.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "TWO_IDENTICAL_TO_ONE"

    # First, simulate the time advance numerically...
    sim.set_conc(conc=conc_init)
    sim.single_compartment_react(first_step=0.00001, target_end_time=delta_time,
                                 variable_steps=False, silent=True)
    final_state = sim.system.get_conc_as_dict()
    #print(final_state)      # {'A': 12.265070421957171, 'P': 28.8674647890214}
    assert compare_dicts(final_state, {'A': 12.265070421957171, 'P': 28.8674647890214})


    # ... then compare it to the analytic value
    delta_conc = Life123_ODE_Solver.analytic_solver_single_rxn(rxn=rxn_sim,
                                                               conc_init=conc_init, delta_time=delta_time)
    #print(delta_conc)   # {'A': -17.72198695317097, 'P': 8.860993476585485}
    assert compare_dicts(delta_conc, {'A': -17.72198695317097, 'P': 8.860993476585485})

    assert math.isclose(delta_conc["A"], final_state["A"]-conc_init["A"], rel_tol=1e-03)
    assert math.isclose(delta_conc["P"], final_state["P"]-conc_init["P"], rel_tol=1e-03)



def test_analytic_solver_single_rxn_4():
    # "ONE_TO_TWO_IDENTICAL" (special case R -> 2 P)
    sim = ReactionSimulator(method="analytic")

    # Start with a *side tour* to the "ONE_TO_ONE" reaction R -> P (to provide a comparison value)
    sim.add_reaction(reactants="R", products="P",
                     reaction_model="mass action", kinetic_parameters={"kF": 5.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert rxn_sim.analytic_solution_family == "ONE_TO_ONE"     # This is a side tour
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"R": 30, "P":20}, delta_time=0.04)
    delta_reactant = delta_conc["R"]    # -5.438077407660543
    assert math.isclose(rate, 150)      # 5. * 30


    # Fresh start with reaction R -> 2 P  (irreversible)
    sim.reaction_registry.clear_reactions_data()
    sim.add_reaction(reactants="R", products=[(2, "P")],
                     reaction_model="mass action", kinetic_parameters={"kF": 5.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert not rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_IDENTICAL"
    delta_conc, rate = Life123_ODE_Solver.dispatcher_single_rxn(method=sim.method, rxn=rxn_sim, conc_init={"R": 30, "P":20}, delta_time=0.04)
    assert math.isclose(delta_conc["R"], delta_reactant)    # Same as before
    assert math.isclose(delta_conc["P"], -2 * delta_reactant)   # 10.876154815321087, from the stoichiometry
    assert math.isclose(rate, 150)     # Same as before



def test_analytic_solver_single_rxn_5():
    # "ONE_TO_TWO_IDENTICAL" (special case P <-> 2 A)

    sim = ReactionSimulator(method="analytic")
    # Reaction P <-> 2 A (reversible)  : same reaction as the 2 A <-> P we saw before, with kF and kR reversed
    sim.add_reaction(reactants="P", products=[(2, "A")],
                     reaction_model="mass action", kinetic_parameters={"kF": 2., "kR": 5.})
    rxn_sim = sim.reaction_registry.get_reaction(0)
    assert rxn_sim.model.reversible
    assert rxn_sim.analytic_solution_family == "ONE_TO_TWO_IDENTICAL"

    deltas = Life123_ODE_Solver.analytic_solver_single_rxn(rxn=rxn_sim, conc_init={"A": 30, "P":20}, delta_time=0.005)
    assert math.isclose(deltas["A"], -17.72198695317097)    # Same as before!
    assert math.isclose(deltas["P"], 8.860993476585485)     # Same as before!



def test_forward_euler_single_rxn_1():
    sr = SpeciesRegistry(ids=["A", "B"])

    # Reaction : A <-> B
    rxn_defn = ReactionDefinition(reactants="A", products="B", species_registry=sr,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3., "kR": 2.})
    assert len(rxn_defn.sim_reactions) == 1
    sim_rxn = rxn_defn.sim_reactions[0]

    result = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    assert result[0] == {'A': 7, 'B': -7}       # Reactant [A] is increasing, and product [B] is decreasing
    assert result[1] == -70     # Rate = 3. * 10. - 2. * 50 .  Reaction is progressing in the reverse direction

    result = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.8)
    assert result[0] == {'A': 56, 'B': -56}              # Note: these increments would make [B] negative!
    assert result[1] == -70


    # Reaction : A -> B  (no reverse reaction)
    rxn_defn = ReactionDefinition(reactants="A", products="B", species_registry=sr,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3.})
    sim_rxn = rxn_defn.sim_reactions[0]

    result = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    assert result[0] == {'A': -3, 'B': 3}
    assert result[1] == 30    # Rate = 3. * 10.     Reaction is now forward

    result = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.4)
    assert result[0] == {'A': -12, 'B': 12}         # Note: these increments would make [A] negative!
    assert result[1] == 30


    # Reaction : A + B <-> C
    rxn_defn = ReactionDefinition(reactants=["A" , "B"], products="C", species_registry=sr, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 5., "kR": 2})
    sim_rxn = rxn_defn.sim_reactions[0]

    C_0 = {"A": 10, "B": 50, "C": 20}
    delta_time = 0.002
    delta, rate = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init=C_0, delta_time=delta_time)
    assert delta == {'A': -4.92, 'B': -4.92, 'C': 4.92}
    assert rate == 5 * 10 * 50 - 2 * 20        # 2460 , i.e.  kF [A] [B] - kR [C]
    for k in delta:     # Loop over the keys
        assert delta[k] == rate * 0.002 * np.sign(sim_rxn.stoichiometry.vector[k])


    # Reaction : C <-> A + B
    rxn_defn = ReactionDefinition(reactants="C", products=["A" , "B"], species_registry=sr,
                                  reaction_model="mass action", kinetic_parameters={"kF": 2., "kR": 5.})
    sim_rxn = rxn_defn.sim_reactions[0]

    result = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50, "C": 20}, delta_time=0.002)
    assert result[0] == {'A': -4.92, 'B': -4.92, 'C': 4.92}
    assert result[1] == -2460


def test_forward_euler_single_rxn_2():

    # Reaction: # E + S <-> ES* -> E + P, with SingleSubstrateMechanism model
    sr = SpeciesRegistry(ids=["S", "P", "E"])
    rxn_defn = ReactionDefinition(id=85, reactants=["S", "E"], products=["P", "E"], species_registry=sr,
                             reaction_model="single substrate mechanism",
                             kinetic_parameters={"k1_F": 18, "k1_R": 100, "k2_F": 49})

    initial_conc = {"E": 1, "S": 20, "P": 0, "ES*": 0}
    dt = 0.002

    # Look at each derived reaction individually
    rxn_sim_tuple = rxn_defn.sim_reactions
    assert len(rxn_sim_tuple) == 2
    rxn_sim_1, rxn_sim_2 = rxn_sim_tuple

    incr_dict_1, rate_1 = Life123_ODE_Solver.forward_euler_single_rxn(rxn=rxn_sim_1, conc_init=initial_conc, delta_time=dt)
    assert rate_1 == 360       # 18 * 1 * 20 - 100 * 0
    assert incr_dict_1 == {'E': -0.72, 'S': -0.72, 'ES*': 0.72}


    incr_dict_2, rate_2 = Life123_ODE_Solver.forward_euler_single_rxn(rxn=rxn_sim_2, conc_init=initial_conc, delta_time=dt)
    assert rate_2 == 0          # 49 * 0
    assert incr_dict_2 == {'E': 0, 'ES*': 0, 'P': 0}


    # Simulating individually each of the 2 sub-reactions (i.e. manually expanding the original enzymatic reaction) will give the same results
    upstream_rxn_defn = ReactionDefinition(reactants=["E", "S"], products="ES*", species_registry=sr,
                             reaction_model="mass action",
                             kinetic_parameters={"kF": 18, "kR": 100})
    upstream_rxn_sim = upstream_rxn_defn.sim_reactions[0]
    assert Life123_ODE_Solver.forward_euler_single_rxn(rxn=upstream_rxn_sim, conc_init=initial_conc, delta_time=dt) \
           == ( {'E': -0.72, 'S': -0.72, 'ES*': 0.72} , 360 )

    downstream_rxn_defn = ReactionDefinition(reactants="ES*", products=["E", "P"], species_registry=sr,
                             reaction_model="mass action",
                             kinetic_parameters={"kF": 49})
    downstream_rxn_sim = downstream_rxn_defn.sim_reactions[0]
    assert Life123_ODE_Solver.forward_euler_single_rxn(rxn=downstream_rxn_sim, conc_init=initial_conc, delta_time=dt) \
           == ( {'E': 0, 'ES*': 0, 'P': 0} , 0 )



    # Manually advance the system state by the previous time step, plus one more
    conc = initial_conc

    # Update the system concentrations (thus advancing the simulation)
    update_concentrations(conc, incr_dict_1)
    update_concentrations(conc, incr_dict_2)

    assert conc == {'E': 0.28, 'S': 19.28, 'P': 0.0, 'ES*': 0.72}

    incr_dict_1, rate_1 = Life123_ODE_Solver.forward_euler_single_rxn(rxn=upstream_rxn_sim, conc_init=conc, delta_time=dt)
    assert math.isclose(rate_1, 25.1712)    # 18 * 0.28 * 19.28 - 100 * 0.72
    expected_incr = {'E': -0.0503424, 'S': -0.0503424, 'ES*': 0.0503424}    # Delta_conc = 25.1712 * 0.002 = 0.0503424
    compare_dicts(incr_dict_1, expected_incr)

    incr_dict_2, rate_2 = Life123_ODE_Solver.forward_euler_single_rxn(rxn=downstream_rxn_sim, conc_init=initial_conc, delta_time=dt)
    assert math.isclose(rate_2, 35.28)      # 49 * 0.72
    expected_incr = {'ES*': -0.07056, 'E': 0.07056, 'P': 0.07056}           # Delta_conc = 35.28 * 0.002 = 0.07056
    compare_dicts(incr_dict_2, expected_incr)

    # Update the system concentrations (thus advancing the simulation)
    update_concentrations(conc, incr_dict_1)
    update_concentrations(conc, incr_dict_2)

    expected = {'E': 0.3002176, 'S': 19.2296576, 'P': 0.07056, 'ES*': 0.6997824}
    compare_dicts(conc, expected)


def test_forward_euler_single_rxn_3():
    # Reaction: # A + B -> C + D , with custom reaction model
    sr = SpeciesRegistry(ids=["A", "B", "C", "D"])
    rxn_defn = ReactionDefinition(id=49, reactants=["A", "B"], products=["C", "D"], species_registry=sr,
                             reaction_model="custom",
                             kinetic_parameters={"kF": 10, "rate_function": Custom_Model.kinetic_rate_first_order})
    #print(rxn_defn.describe(concise=False))

    sim_rxn = rxn_defn.sim_reactions[0]

    initial_conc = {"A": 2, "B": 4, "C": 5, "D": 3}
    dt = 0.1

    incr_dict, rate = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init=initial_conc, delta_time=dt)
    assert rate == 80       #  10. * 2 * 4   (no reverse reaction)
    assert incr_dict == {'A': -8, 'B': -8, 'C': 8, 'D': 8}      # 80 * 0.1 = 8

    # Make reversible
    sim_rxn.set_parameters({"kR": 2})
    incr_dict, rate = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init=initial_conc, delta_time=dt)
    assert rate == 50      # 80 - 2. * 5 * 3
    assert incr_dict == {'A': -5, 'B': -5, 'C': 5, 'D': 5}      # 50 * 0.1 = 5


def test_forward_euler_single_rxn_4():
    rxn_defn = ReactionDefinition(id=50, reactants=["R1", "R2", "Enz"], products=["P1", "P2", "Enz"],
                                  species_registry=SpeciesRegistry(), autoregister_species=True,
                                  reaction_model="ordered bi-bi",
                                  kinetic_parameters={"kcat": 4, "K_A": 2, "K_B": 3})

    sim_rxn = rxn_defn.sim_reactions[0]

    initial_conc = {"R1": 6.0, "R2": 5.0, "Enz": 0.5}
    dt = 0.01

    incr_dict, rate = Life123_ODE_Solver.forward_euler_single_rxn(rxn=sim_rxn, conc_init=initial_conc, delta_time=dt)
    #print(incr_dict)
    assert math.isclose(rate, 60.0 / 54.0)      # 1.11111111111111
    expected_dict = {'R1': -0.01111111111111111, 'R2': -0.01111111111111111,
                     'P1': 0.01111111111111111, 'P2': 0.01111111111111111}
    assert compare_dicts(d1=incr_dict, d2=expected_dict)



def test_heun_single_rxn_1():
    sr = SpeciesRegistry(ids=["A", "B"])

    # Reaction : A <-> B
    rxn_defn = ReactionDefinition(reactants="A", products="B", species_registry=sr,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3., "kR": 2.})
    assert len(rxn_defn.sim_reactions) == 1
    sim_rxn = rxn_defn.sim_reactions[0]

    result = Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    """
    As seen in test_forward_euler_single_rxn_1():
        Start rate = -70
        Delta conc = {'A': 7, 'B': -7}
        So, Euler-based final conc:  {'A': 17, 'B': 43}
        Then: final rate = 3. * 17. - 2. * 43 = -35
        and: average rate = (-70 - 35)/2 = -52.5
    """
    assert result[0] == {'A': 52.5*0.1, 'B': -52.5*0.1}
    assert result[1] == -70     # Start Rate


    with pytest.raises(ExcessiveTimeStepHard) as ex:      # Excessive time step that would make [B], as computed by forward Euler, negative
        Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.8)

    details = ex.value.details
    assert details.get("function") == "heun_single_rxn"
    assert details.get("delta_time") == 0.8
    assert details.get("rate") == -70
    assert details.get("message") == "heun_single_rxn(): excessive time step (0.8), " \
                                     "leading to negative concentrations, for example in species `B`"

    with pytest.raises(ExcessiveTimeStepHard) as ex:
        # Excessive time step (0.7), leading to final rate of 175 which, when averaged with the initial rate of -70 would flip the reaction's direction
        # Euler final_conc:  {'A': 59, 'B': 1}   [A] = 10 + (-1) * -70 * 0.7   ;  [A] = 50 + 1 * -70 * 0.7
        # Final rate =  3. * 59 - 2. * 1 = 175
        Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.7)

    details = ex.value.details
    assert details.get("function") == "heun_single_rxn"
    assert details.get("delta_time") == 0.7
    assert details.get("rate") == -70
    assert math.isclose(details.get("rate_final"), 175)
    assert details.get("message") == "heun_single_rxn(): excessive time step (0.7), " \
                                     "leading to final rate of 175 which, when averaged with the " \
                                     "initial rate of -70.0 would flip the reaction's direction"

    with pytest.raises(ExcessiveTimeStepHard) as ex:
        # excessive time step (0.4001), leading to final rate of 70.0353 which, when averaged with the initial rate of -70 would flip the reaction's direction
        Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.4001)

    details = ex.value.details
    assert details.get("function") == "heun_single_rxn"
    assert details.get("delta_time") == 0.4001
    assert details.get("rate") == -70
    assert math.isclose(details.get("rate_final"), 70.035)
    assert details.get("message") == "heun_single_rxn(): excessive time step (0.4001), " \
                                     "leading to final rate of 70.035 which, when averaged with the " \
                                     "initial rate of -70.0 would flip the reaction's direction"


    result = Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.39)
    # Euler final_conc:  {'A': 37.3, 'B': 22.7}   [A] = 10 + (-1) * (-70) * 0.39   ;  [A] = 50 + 1 * -70 * 0.39
    # Final rate =  3. * 37.3 - 2. * 22.7 = 66.5
    # Heun's rate = (-70 + 66.5)/2 = -1.75
    assert result[0] == {'A': 0.6825, 'B': -0.6825}     #  delta [A] = (-1) * (-1.75) * 0.39
    assert result[1] == -70


    return       # TODO: continue
    # Reaction : A -> B  (no reverse reaction)
    rxn_defn = ReactionDefinition(reactants="A", products="B", species_registry=sr,
                                  reaction_model="mass action", kinetic_parameters={"kF": 3.})
    sim_rxn = rxn_defn.sim_reactions[0]

    result = Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.1)
    assert result[0] == {'A': -3, 'B': 3}
    assert result[1] == 30    # Rate = 3. * 10.     Reaction is now forward

    result = Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50}, delta_time=0.4)
    assert result[0] == {'A': -12, 'B': 12}         # Note: these increments would make [A] negative!
    assert result[1] == 30


    # Reaction : A + B <-> C
    rxn_defn = ReactionDefinition(reactants=["A" , "B"], products="C", species_registry=sr, autoregister_species=True,
                                  reaction_model="mass action", kinetic_parameters={"kF": 5., "kR": 2})
    sim_rxn = rxn_defn.sim_reactions[0]

    C_0 = {"A": 10, "B": 50, "C": 20}
    delta_time = 0.002
    delta, rate = Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init=C_0, delta_time=delta_time)
    assert delta == {'A': -4.92, 'B': -4.92, 'C': 4.92}
    assert rate == 5 * 10 * 50 - 2 * 20        # 2460 , i.e.  kF [A] [B] - kR [C]
    for k in delta:     # Loop over the keys
        assert delta[k] == rate * 0.002 * np.sign(sim_rxn.stoichiometry.vector[k])


    # Reaction : C <-> A + B
    rxn_defn = ReactionDefinition(reactants="C", products=["A" , "B"], species_registry=sr,
                                  reaction_model="mass action", kinetic_parameters={"kF": 2., "kR": 5.})
    sim_rxn = rxn_defn.sim_reactions[0]

    result = Life123_ODE_Solver.heun_single_rxn(rxn=sim_rxn, conc_init={"A": 10, "B": 50, "C": 20}, delta_time=0.002)
    assert result[0] == {'A': -4.92, 'B': -4.92, 'C': 4.92}
    assert result[1] == -2460
