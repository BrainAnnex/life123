import pytest
import numpy as np
from life123.scipy_ode_solver import Scipy_ODE_Solver
from life123.species_index_map import SpeciesIndexMap
from life123.reaction_registry import ReactionRegistry
from life123.reaction_simulator import ReactionSimulator
from life123.species_registry import SpeciesRegistry



# HELPER FUNCTION
def _compare_scipy_against_heun(
        rxn_reg,
        initial_conc :dict,
        target_end_time :float,
        method :str,
        heun_step :float,
        rtol=1e-5, atol=1e-3):
    """

    :param rxn_reg:
    :param initial_conc:
    :param target_end_time:
    :param heun_step:
    :param rtol:
    :param atol:
    :return:
    """
    REFERENCE_METHOD = "heun"   # Or "forward_euler" or "analytic"

    # Set up the reference simulation
    heun_sim = ReactionSimulator(
        reaction_registry=rxn_reg,
        method=REFERENCE_METHOD,
        history_frequency=None
    )

    heun_sim.set_conc(conc=initial_conc)

    species_map = heun_sim.species_index_map
    species_ids = tuple(species_map.index_to_species)

    # Convert the initial concentrations into the required vector ordering
    y0 = np.array(
        [initial_conc[s] for s in species_ids],
        dtype=float
    )

    # Set up and run SciPy
    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    result = solver.solve(
        initial_concentrations=y0,
        t_span=(0.0, target_end_time),
        method=method,
        t_eval=np.array([0.0, target_end_time]),
        rtol=1e-10,
        atol=1e-12
    )

    assert result.success, result.message

    # Run the independent Life123 Heun simulation
    heun_sim.single_compartment_react(
        first_step=heun_step,
        target_end_time=target_end_time,
        variable_steps=False,
        silent=True
    )

    # Retrieve the final Heun state as a dictionary
    heun_final_dict = heun_sim.get_all_conc()

    # Convert it to the same ordering as SciPy
    heun_final = np.array(
        [heun_final_dict[s] for s in species_ids]
    )

    # Compare the final states.
    np.testing.assert_allclose(
        result.y[:, -1],
        heun_final,
        rtol=rtol,
        atol=atol
    )

    return result, species_ids


########################################################################



def test_CONSTRUCTOR_1():
    rxn_reg = ReactionRegistry()
    species_map = SpeciesIndexMap()

    solver = Scipy_ODE_Solver(reaction_registry=rxn_reg, species_index_map=species_map)

    assert solver.reaction_registry is rxn_reg
    assert solver._registry_version == 0
    assert solver.species_ids == ()
    assert solver.species_to_index == {}
    assert solver.reactions == ()
    assert solver.stoichiometric_matrix.shape == (0, 0)


    # Add a single species; still no reactions
    species_map.add_single_species("X")
    solver = Scipy_ODE_Solver(reaction_registry=rxn_reg, species_index_map=species_map)

    assert solver.reaction_registry is rxn_reg
    assert solver._registry_version == 0
    assert solver.species_ids == ("X", )
    assert solver.species_to_index == {"X": 0}
    assert solver.reactions == ()
    assert solver.stoichiometric_matrix.shape == (1, 0)


    # Add a reaction, not involving the previously-added species
    # Reaction 0: A -> B
    rxn_reg.add_reaction(reactants=["A"], products=["B"], reaction_model="mass action")
    assert rxn_reg.version == 1     # Adding a reaction causes a "mutation counter update" in the Reaction Registry,
                                    # BUT does noe by itself change the SpeciesIndexMap
    with pytest.raises(ValueError, match="absent from the SpeciesIndexMap"):
        Scipy_ODE_Solver(reaction_registry=rxn_reg, species_index_map=species_map)

    species_map.add_species(species_ids=["A", "B"])     # Manually update the SpeciesIndexMap
    solver = Scipy_ODE_Solver(reaction_registry=rxn_reg, species_index_map=species_map)
    assert solver.reaction_registry is rxn_reg
    assert solver._registry_version == 1
    assert solver.species_ids == ("X", "A", "B")
    assert solver.species_to_index == {"X": 0, "A": 1, "B": 2}
    r = rxn_reg.get_reaction(0)
    assert solver.reactions == (r,)
    assert solver.stoichiometric_matrix.shape == (3, 1)     # 3 species, 1 reaction
    expected_mat = [ [ 0],  # X
                     [-1],  # A
                     [ 1]   # B
                   ]
    assert np.array_equal(solver.stoichiometric_matrix, expected_mat)



def test_CONSTRUCTOR_multiple_reactions():
    # Test whether the columns of the stoichiometric matrix, and the reactions tuple,
    # all remain properly aligned

    rxn_reg = ReactionRegistry()

    # Reaction 0:  2 A + B -> C
    rxn_reg.add_reaction(
        reactants=[(2, "A"), "B"],
        products="C",
        reaction_model="mass action"
    )

    # Reaction 1:  C -> D
    rxn_reg.add_reaction(
        reactants="C",
        products="D",
        reaction_model="mass action"
    )

    assert len(rxn_reg.get_all_reactions()) == 2

    # Deliberately use a non-alphabetical species ordering.
    # `X` is not involved in either reaction.
    species_map = SpeciesIndexMap(
        species_ids=["D", "B", "X", "A", "C"]
    )

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    assert solver._registry_version == rxn_reg.version

    assert solver.species_ids == ("D", "B", "X", "A", "C")

    assert solver.species_to_index == {
        "D": 0,
        "B": 1,
        "X": 2,
        "A": 3,
        "C": 4
    }

    # The solver should retain the SimulationReaction objects
    # in the same order as the registry.
    rxns = rxn_reg.get_all_reactions()

    assert len(solver.reactions) == 2
    assert solver.reactions[0] is rxns[0]
    assert solver.reactions[1] is rxns[1]

    # Stoichiometric matrix:
    #
    # Rows:    D, B, X, A, C
    # Columns: reaction 0, reaction 1
    #
    # R0: 2 A + B -> C
    # R1: C -> D

    expected_mat = np.array([
        [ 0,  1],      # D
        [-1,  0],      # B
        [ 0,  0],      # X
        [-2,  0],      # A
        [ 1, -1]       # C
    ])

    assert solver.stoichiometric_matrix.shape == (5, 2)
    assert np.array_equal(solver.stoichiometric_matrix, expected_mat)



def test_CONSTRUCTOR_catalysts():
    #   For a catalyzed reaction such as A + E -> B + E
    #   E is catalyst.  Consequently:
    #       * E does not appear in the stoichiometric matrix

    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants=["A", "E"],
        products=["B", "E"],
        reaction_model="mass action"
    )

    # Include all three species, deliberately in a non-alphabetical order
    species_map = SpeciesIndexMap(species_ids=["E", "B", "A"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # The catalyst must have zero net stoichiometric coefficient.
    expected_mat = np.array([
        [ 0],       # E
        [ 1],       # B
        [-1]        # A
    ])

    assert np.array_equal(solver.stoichiometric_matrix, expected_mat)

    # Omitting E from the map should cause constructor failure,
    # because the kinetic model might need its concentration.
    incomplete_map = SpeciesIndexMap(species_ids=["A", "B"])

    with pytest.raises(ValueError, match="absent from the SpeciesIndexMap"):
        Scipy_ODE_Solver(
            reaction_registry=rxn_reg,
            species_index_map=incomplete_map
        )


def test_CONSTRUCTOR_expanded_reaction():
    # One user-defined reaction expanding into multiple simulation reactions
    # EXAMPLE:  S + E <-> ES* -> P + E
    # Using the explicit single-substrate mechanism,
    # Life123 generates the intermediate species ES* and two simulation reactions.


    rxn_reg = ReactionRegistry()

    # One user-level reaction definition, which compiles into
    # two simulation-level reactions.
    rxn_reg.add_reaction(
        reactants=["S", "E"],
        products=["P", "E"],
        reaction_model="single substrate mechanism",
        kinetic_parameters={
            "k1_F": 1.0,
            "k1_R": 1.0,
            "k2_F": 1.0
        }
    )

    # The compiler creates the intermediate species "ES*".
    # It is now part of the SpeciesRegistry.
    assert rxn_reg.number_of_reactions() == 2

    # Deliberately specify the ordering ourselves.
    species_map = SpeciesIndexMap(
        species_ids=["P", "S", "ES*", "E"],
        species_registry=rxn_reg.species_registry
    )

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    assert solver._registry_version == rxn_reg.version

    assert solver.species_ids == ("P", "S", "ES*", "E")

    assert len(solver.reactions) == 2

    rxns = rxn_reg.get_all_reactions()

    assert solver.reactions[0] is rxns[0]
    assert solver.reactions[1] is rxns[1]

    # Reaction 0: S + E -> ES*
    # Reaction 1: ES* -> P + E
    #
    # Rows: P, S, ES*, E
    # Columns: reaction 0, reaction 1

    expected_mat = np.array([
        [ 0,  1],       # P
        [-1,  0],       # S
        [ 1, -1],       # ES*
        [-1,  1]        # E
    ])

    assert solver.stoichiometric_matrix.shape == (4, 2)
    assert np.array_equal(solver.stoichiometric_matrix, expected_mat)



def test_compute_derivatives_no_reactions():
    # Empty reaction registry.
    # This verifies both the empty-reaction case,
    # and the slightly more interesting case of an entirely empty system

    rxn_reg = ReactionRegistry()
    species_map = SpeciesIndexMap(species_ids=["A", "B"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    y = np.array([3.5, 2.0])

    dydt = solver.compute_derivatives(t=0.0, concentrations=y)

    assert np.array_equal(dydt, [0.0, 0.0])


    # Completely empty system
    empty_solver = Scipy_ODE_Solver(
        reaction_registry=ReactionRegistry(),
        species_index_map=SpeciesIndexMap()
    )

    dydt = empty_solver.compute_derivatives(
        t=0.0, concentrations=np.array([])
    )

    assert dydt.shape == (0,)


def test_compute_derivatives_single_irreversible_reaction():
    # One irreversible mass-action reaction A -> B:
    #   k_F=2.5 and A0=2
    #   Therefore: v = 5,  dA/dt = -5 , dB/dt = 5

    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants="A",
        products="B",
        reaction_model="mass action",
        kinetic_parameters={"kF": 2.5}
    )

    # B, X, A -- deliberately non-alphabetical
    species_map = SpeciesIndexMap(species_ids=["B", "X", "A"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # [B] = 0.3,  [X] = 9.0,  [A] = 2.0
    y = np.array([0.3, 9.0, 2.0])

    dydt = solver.compute_derivatives(t=0.0, concentrations=y)

    expected = np.array([
        +5.0,      # B
         0.0,      # X (uninvolved)
        -5.0       # A
    ])

    np.testing.assert_allclose(dydt, expected)


def test_compute_derivatives_single_reversible_reaction():
    # A <-> B
    # kF = 3, kR = 2
    # A0 = 2, B0 = 4
    # Therefore:   v = 3 * 2 - 2 * 4 = -2
    # The reaction proceeds in the reverse direction.  So, dA/dt = 2 , dB/dt = -2

    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants="A",
        products="B",
        reaction_model="mass action",
        kinetic_parameters={"kF": 3.0, "kR": 2.0}
    )

    species_map = SpeciesIndexMap(species_ids=["B", "A"])   # Funky order on purpose

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # [B] = 4, [A] = 2
    y = np.array([4.0, 2.0])

    dydt = solver.compute_derivatives(t=0.0, concentrations=y)

    expected = np.array([
        -2.0,      # B
        +2.0       # A
    ])

    np.testing.assert_allclose(dydt, expected)


def test_compute_derivatives_multiple_reactions():
    # 2 A + B -> C  and   C -> D
    # Initial concentrations:    [A]=3, [B]=4, [C]=10, [D]=1

    rxn_reg = ReactionRegistry()

    # Reaction 0:  2 A + B -> C
    rxn_reg.add_reaction(
        reactants=[(2, "A"), "B"],
        products="C",
        reaction_model="mass action",
        kinetic_parameters={"kF": 2.0}
    )       # dC/dt = 2.0 * 3**2 * 4 = 72.  ; dB/dt = -72.  ; dA/dt = -144.

    # Reaction 1:  C -> D
    rxn_reg.add_reaction(
        reactants="C",
        products="D",
        reaction_model="mass action",
        kinetic_parameters={"kF": 0.5}
    )       # dD/dt = 0.5 * 10 = 5.  ; dC/dt = -5.

    assert rxn_reg.number_of_reactions() == 2

    # Row ordering: D, B, X, A, C
    species_map = SpeciesIndexMap(
        species_ids=["D", "B", "X", "A", "C"]
    )

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # [D]=1, [B]=4, [X]=99, [A]=3, [C]=10
    y = np.array([1.0, 4.0, 99.0, 3.0, 10.0])

    dydt = solver.compute_derivatives(t=0.0, concentrations=y)

    expected = np.array([
        +5.0,       # D
        -72.0,      # B
         0.0,       # X (uninvolved)
       -144.0,      # A
        +67.0       # C
    ])      # Note: the value for dC/dt is 72. - 5.

    np.testing.assert_allclose(dydt, expected)


def test_compute_derivatives_michaelis_menten():
    # Michaelis-Menten kinetics and catalyst concentrations
    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants=["S", "E"],
        products=["P", "E"],
        reaction_model="michaelis menten",
        kinetic_parameters={
            "kM": 2.0,
            "kcat": 3.0
        }
    )

    # Deliberately include the enzyme in the state vector.
    # Ordering: P, E, S
    species_map = SpeciesIndexMap(species_ids=["P", "E", "S"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # [P] = 0, [E] = 0.5, [S] = 4
    y = np.array([0.0, 0.5, 4.0])

    dydt = solver.compute_derivatives(t=0.0, concentrations=y)

    expected = np.array([
        +1.0,       # P
         0.0,       # E (catalyst)
        -1.0        # S
    ])
    # Note: V_max = 3. * 0.5 = 1.5
    #       dP/dt = (V_max * S_conc) / (kM + S_conc) = (1.5 * 4) / (2. + 4.) = 1.0

    np.testing.assert_allclose(dydt, expected)



def test_solve_unimolecular_reversible():
    # Single reaction A <-> P,
    #     # compared against the exact analytic solution obtained in test_analytic_solver.py

    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants="A",
        products="P",
        reaction_model="mass action",
        kinetic_parameters={"kF": 3.0, "kR": 2.0}
    )

    # Deliberately reverse the alphabetical ordering
    species_map = SpeciesIndexMap(species_ids=["P", "A"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # Initial concentrations follow SpeciesIndexMap ordering: P, A
    y0 = np.array([10.0, 80.0])

    t_eval = np.array([0.0, 0.2])

    result = solver.solve(
        initial_concentrations=y0,
        t_span=(0.0, 0.2),
        method="RK45",
        t_eval=t_eval,
        rtol=1e-10,
        atol=1e-12
    )

    assert result.success, result.message
    # If result.success is False,
    # Python raises an AssertionError, displaying result.message as the error explanation

    assert np.array_equal(result.t, t_eval)

    assert result.y.shape == (2, 2)

    expected = np.array([
        [10.0, 37.81330458845654],        # P
        [80.0, 52.18669541154346]         # A
    ])
    # Numeric values originate from test_exact_advance_unimolecular_reversible()

    np.testing.assert_allclose(
        result.y, expected,
        rtol=1e-8, atol=1e-11
    )

    # Verify conservation of total material
    np.testing.assert_allclose(
        result.y[0] + result.y[1],
        90.0,
        rtol=1e-10
    )


def test_solve_unimolecular_irreversible():
    # Single reaction A -> P,
    # compared against the exact analytic solution obtained in test_analytic_solver.py

    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants="A",
        products="P",
        reaction_model="mass action",
        kinetic_parameters={"kF": 3.0}
    )

    species_map = SpeciesIndexMap(species_ids=["A", "P"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # Ordering: A, P
    y0 = np.array([80.0, 10.0])

    t_eval = np.array([0.0, 0.005, 0.31739])

    result = solver.solve(
        initial_concentrations=y0,
        t_span=(0.0, 0.31739),
        method="RK45",
        t_eval=t_eval,
        rtol=1e-10,
        atol=1e-12
    )

    assert result.success, result.message
    assert np.array_equal(result.t, t_eval)

    expected = np.array([
        [80.0, 78.808955168245006, 30.872216427017975],     # A
        [10.0, 11.191044831754994, 59.127783572982025]      # P
    ])
    # Numeric values originate from test_exact_advance_unimolecular_irreversible()

    np.testing.assert_allclose(
        result.y, expected,
        rtol=1e-8, atol=1e-11
    )

    # Verify conservation.
    np.testing.assert_allclose(
        result.y[0] + result.y[1],
        90.0,
        rtol=1e-10
    )


def test_solve_synthesis_reversible():
    # Single reaction A + B -> P,
    # compared against the exact analytic solution obtained in test_analytic_solver.py

    rxn_reg = ReactionRegistry()

    rxn_reg.add_reaction(
        reactants=["A", "B"],
        products="P",
        reaction_model="mass action",
        kinetic_parameters={"kF": 5.0, "kR": 2.0}
    )

    # Deliberately use an unusual ordering
    species_map = SpeciesIndexMap(species_ids=["P", "B", "A"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # Ordering: P, B, A
    y0 = np.array([20.0, 50.0, 10.0])

    t_eval = np.array([0.0, 0.0001, 0.0003, 1.0])

    result = solver.solve(
        initial_concentrations=y0,
        t_span=(0.0, 1.0),
        method="RK45",
        t_eval=t_eval,
        rtol=1e-10,
        atol=1e-12
    )

    assert result.success, result.message
    assert np.array_equal(result.t, t_eval)

    expected = np.array([
        # P
        [20.0,
         20.24233229989273042,
         20.70580470925962,
         29.70512259124693],

        # B
        [50.0,
         49.75766770010727,
         49.29419529074038,
         40.29487740875307],

        # A
        [10.0,
         9.75766770010727,
         9.29419529074038,
         0.29487740875307]
    ])
    # Numeric values originate from test_exact_advance_synthesis_reversible_1()


    np.testing.assert_allclose(
        result.y, expected,
        rtol=1e-8, atol=1e-11
    )

    # Verify the two independent conservation relationships:
    #
    # A + P = constant (30)
    # B + P = constant (70)

    np.testing.assert_allclose(
        result.y[0] + result.y[2],
        30.0,
        rtol=1e-10
    )

    np.testing.assert_allclose(
        result.y[1] + result.y[0],
        70.0,
        rtol=1e-10
    )



def test_solve_homodimerization_irreversible():
    # Single reaction 2 A -> P,
    # compared against the exact analytic solution obtained in test_reaction_simulator.py

    rxn_reg = ReactionRegistry()

    kF = 8.0

    rxn_reg.add_reaction(
        reactants=[(2, "A")],
        products="P",
        reaction_model="mass action",
        kinetic_parameters={"kF": kF}
    )

    # Deliberately reverse the usual species ordering.
    species_map = SpeciesIndexMap(species_ids=["P", "A"])

    solver = Scipy_ODE_Solver(
        reaction_registry=rxn_reg,
        species_index_map=species_map
    )

    # Ordering: P, A
    y0 = np.array([0.0, 10.0])

    # Previously validated half-time from Life123's
    # MassAction_Analysis.half_time_homodimerization()
    half_time = 0.00625

    result = solver.solve(
        initial_concentrations=y0,
        t_span=(0.0, half_time),
        method="RK45",
        t_eval=np.array([0.0, half_time]),
        rtol=1e-10,
        atol=1e-12
    )

    assert result.success, result.message

    expected = np.array([
        [0.0, 2.5],       # P
        [10.0, 5.0]       # A
    ])
    # Numeric values are the exact analytic values
    # that originate from test_single_compartment_react_2()

    np.testing.assert_allclose(
        result.y, expected,
        rtol=1e-8, atol=1e-11
    )

    # Check the conserved quantity: A + 2 P
    np.testing.assert_allclose(
        result.y[1, :] + 2 * result.y[0, :],
        10.0,
        rtol=1e-10
    )



########################################################################


def test_solve_reaction_pair_unimolecular_RK45():

    rxn_reg = ReactionRegistry(species_registry=SpeciesRegistry())

    # Reaction 0: A <-> B
    rxn_reg.add_reaction(
        reactants="A",
        products="B",
        reaction_model="mass action",
        kinetic_parameters={"kF": 9.0, "kR": 3.0}
    )

    # Reaction 1: B <-> C
    rxn_reg.add_reaction(
        reactants="B",
        products="C",
        reaction_model="mass action",
        kinetic_parameters={"kF": 8.0, "kR": 4.0}
    )

    initial_conc = {
        "A": 100.0,
        "B": 0.0,
        "C": 0.0
    }

    result, species_ids = _compare_scipy_against_heun(
        rxn_reg=rxn_reg,
        initial_conc=initial_conc,
        target_end_time=0.01,
        method="RK45",
        heun_step=0.0001,
        rtol=1e-2, atol=1e-3
    )
    # Also worked in manual test:
    #           target_end_time=0.0035,
    #           heun_step=0.00000001,
    #           rtol=1e-6, atol=1e-6

    assert result.y.shape == (3, 2)

    # Verify conservation of total material
    np.testing.assert_allclose(
        result.y.sum(axis=0),
        100.0,
        rtol=1e-10,
        atol=1e-10
    )


def test_solve_reaction_pair_bimolecular_RK45():

    rxn_reg = ReactionRegistry(species_registry=SpeciesRegistry())

    # Reaction 0: A + B <-> C
    rxn_reg.add_reaction(
        reactants=["A", "B"],
        products="C",
        reaction_model="mass action",
        kinetic_parameters={"kF": 0.02, "kR": 0.1}
    )

    # Reaction 1: C <-> D
    rxn_reg.add_reaction(
        reactants="C",
        products="D",
        reaction_model="mass action",
        kinetic_parameters={"kF": 4.0, "kR": 0.5}
    )

    initial_conc = {
        "A": 10.0,
        "B": 8.0,
        "C": 2.0,
        "D": 1.0
    }

    result, species_ids = _compare_scipy_against_heun(
        rxn_reg=rxn_reg,
        initial_conc=initial_conc,
        target_end_time=0.05,
        method="RK45",
        heun_step=0.0005,
        rtol=1e-4, atol=1e-5
    )
    # Also worked in manual test:
    #         target_end_time=0.05,
    #         heun_step=0.0000001,
    #         rtol=1e-7, atol=1e-7

    assert result.y.shape == (4, 2)

    # Verify two independent conservation relationships:
    #
    # A + C + D = constant
    # B + C + D = constant

    species_idx = {s: i for i, s in enumerate(species_ids)}

    A = result.y[species_idx["A"], :]
    B = result.y[species_idx["B"], :]
    C = result.y[species_idx["C"], :]
    D = result.y[species_idx["D"], :]

    np.testing.assert_allclose(
        A + C + D,
        13.0,
        rtol=1e-10,
        atol=1e-10
    )

    np.testing.assert_allclose(
        B + C + D,
        11.0,
        rtol=1e-10,
        atol=1e-10
    )



########################################################################


# Repeat the "RK45" tests against all other SciPy solvers

@pytest.mark.parametrize(
    "method",
    ["RK23", "DOP853", "Radau", "BDF", "LSODA"]
)
def test_solve_reaction_pair_unimolecular_OTHER_SOLVERS(method :str):

    rxn_reg = ReactionRegistry(species_registry=SpeciesRegistry())

    # Reaction 0: A <-> B
    rxn_reg.add_reaction(
        reactants="A",
        products="B",
        reaction_model="mass action",
        kinetic_parameters={"kF": 9.0, "kR": 3.0}
    )

    # Reaction 1: B <-> C
    rxn_reg.add_reaction(
        reactants="B",
        products="C",
        reaction_model="mass action",
        kinetic_parameters={"kF": 8.0, "kR": 4.0}
    )

    initial_conc = {
        "A": 100.0,
        "B": 0.0,
        "C": 0.0
    }

    result, species_ids = _compare_scipy_against_heun(
        rxn_reg=rxn_reg,
        initial_conc=initial_conc,
        target_end_time=0.01,
        method=method,
        heun_step=0.0001,
        rtol=1e-2, atol=1e-3
    )

    assert result.y.shape == (3, 2)

    # Verify conservation of total material
    np.testing.assert_allclose(
        result.y.sum(axis=0),
        100.0,
        rtol=1e-10,
        atol=1e-10
    )



@pytest.mark.parametrize(
    "method",
    ["RK23", "DOP853", "Radau", "BDF", "LSODA"]
)
def test_solve_reaction_pair_bimolecular_OTHER_SOLVERS(method :str):

    rxn_reg = ReactionRegistry(species_registry=SpeciesRegistry())

    # Reaction 0: A + B <-> C
    rxn_reg.add_reaction(
        reactants=["A", "B"],
        products="C",
        reaction_model="mass action",
        kinetic_parameters={"kF": 0.02, "kR": 0.1}
    )

    # Reaction 1: C <-> D
    rxn_reg.add_reaction(
        reactants="C",
        products="D",
        reaction_model="mass action",
        kinetic_parameters={"kF": 4.0, "kR": 0.5}
    )

    initial_conc = {
        "A": 10.0,
        "B": 8.0,
        "C": 2.0,
        "D": 1.0
    }

    result, species_ids = _compare_scipy_against_heun(
        rxn_reg=rxn_reg,
        initial_conc=initial_conc,
        target_end_time=0.05,
        method=method,
        heun_step=0.0005,
        rtol=1e-4, atol=1e-5
    )
    # Also worked in manual test:
    #         target_end_time=0.05,
    #         heun_step=0.0000001,
    #         rtol=1e-7, atol=1e-7

    assert result.y.shape == (4, 2)

    # Verify two independent conservation relationships:
    #
    # A + C + D = constant
    # B + C + D = constant

    species_idx = {s: i for i, s in enumerate(species_ids)}

    A = result.y[species_idx["A"], :]
    B = result.y[species_idx["B"], :]
    C = result.y[species_idx["C"], :]
    D = result.y[species_idx["D"], :]

    np.testing.assert_allclose(
        A + C + D,
        13.0,
        rtol=1e-10,
        atol=1e-10
    )

    np.testing.assert_allclose(
        B + C + D,
        11.0,
        rtol=1e-10,
        atol=1e-10
    )

