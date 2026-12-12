import numpy as np
import pytest
from life123.species_registry import SpeciesRegistry
from life123.reaction_registry import ReactionRegistry
from life123.reactions import Stoichiometry, ReactionDefinition, SimulationReaction
from life123.species_index_map import SpeciesIndexMap
from tests.utilities.comparisons import *



def test_constructor_ReactionRegistry():
    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry=species_registry)

    assert rxns.reaction_list == []

    assert rxns.active_chemicals == set()       # Empty set



def test_number_of_reactions():
    species_registry = SpeciesRegistry(ids=["A", "B", "C"])
    rxns = ReactionRegistry(species_registry=species_registry)

    assert rxns.number_of_reactions() == 0

    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action")
    assert rxns.number_of_reactions() == 1

    rxns.add_reaction(reactants=["A", (2, "B")], products="C", reaction_model="mass action")
    assert rxns.number_of_reactions() == 2



def test_active_reaction_indices():
    chem_data = SpeciesRegistry(ids=["A", "B", "C"])
    rxns = ReactionRegistry(chem_data)

    assert rxns.get_all_reaction_indexes() == []

    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action")
    assert rxns.get_all_reaction_indexes() == [0]

    rxns.add_reaction(reactants=["A", (2, "B")], products="C", reaction_model="mass action")
    assert rxns.get_all_reaction_indexes() == [0, 1]



def test_assert_valid_rxn_index():
    pass   # TODO

def test_get_reaction():
    pass   # TODO

def test_get_reactants():
    pass   # TODO

def test_get_reactants_formula():
    pass   # TODO

def test_get_products():
    pass   # TODO

def test_get_products_formula():
    pass   # TODO

def test_get_forward_rate():
    pass   # TODO

def test_get_reverse_rate():
    pass   # TODO



def test_get_species_in_single_reaction():
    species_registry = SpeciesRegistry(ids=["A", "B"])
    rxns = ReactionRegistry(species_registry)

    with pytest.raises(Exception):
        rxns.get_species_in_single_reaction(0)   # There are no reactions defined yet

    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action")  # Reaction 0 : A <-> B
    assert rxns.get_species_in_single_reaction(0) == {"A", "B"}

    with pytest.raises(Exception):
        rxns.get_species_in_single_reaction(1)   # There is no reaction 1

    species_registry.add_single_species("C")

    rxns.add_reaction(reactants=["B"], products=[(2, "C")], reaction_model="mass action")  # Reaction 1 : B <-> 2C
    assert rxns.get_species_in_single_reaction(0) == {"A", "B"}
    assert rxns.get_species_in_single_reaction(1) == {"B", "C"}

    rxns.add_reaction(reactants=["A"], products=["C"], reaction_model="mass action")      # Reaction 2 : A <-> C
    assert rxns.get_species_in_single_reaction(0) == {"A", "B"}
    assert rxns.get_species_in_single_reaction(1) == {"B", "C"}
    assert rxns.get_species_in_single_reaction(2) == {"A", "C"}

    species_registry.add_single_species("D")
    rxns.add_reaction(reactants=["A", "B"], products="D", reaction_model="mass action")    # Reaction 3 : A + B <-> D
    assert rxns.get_species_in_single_reaction(0) == {"A", "B"}
    assert rxns.get_species_in_single_reaction(1) == {"B", "C"}
    assert rxns.get_species_in_single_reaction(2) == {"A", "C"}
    assert rxns.get_species_in_single_reaction(3) == {"A", "B", "D"}



def test_get_reactions_participating_in():
    rxns = ReactionRegistry()

    result = rxns.get_reactions_participating_in(species_id="A", side="reagent")
    assert result == []

    # A -> B  (reaction 0)
    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action")

    result = rxns.get_reactions_participating_in(species_id="A", side="reagent")
    assert len(result) == 1
    rnx_defn = result[0]
    assert type(rnx_defn) == ReactionDefinition
    assert (rnx_defn.id) == 0

    result = rxns.get_reactions_participating_in(species_id="A", side="product")
    assert result == []

    result = rxns.get_reactions_participating_in(species_id="B", side="product")
    rnx_defn = result[0]
    assert type(rnx_defn) == ReactionDefinition
    assert (rnx_defn.id) == 0


    # A + C -> P  (reaction 1)
    rxns.add_reaction(reactants=["A", "C"], products="P", reaction_model="mass action")

    result = rxns.get_reactions_participating_in(species_id="A", side="reagent")
    assert len(result) == 2
    assert type(result[0]) == ReactionDefinition
    assert result[0].id == 0
    assert type(result[1]) == ReactionDefinition
    assert result[1].id == 1

    result = rxns.get_reactions_participating_in(species_id="C", side="reagent")
    assert len(result) == 1
    assert type(result[0]) == ReactionDefinition
    assert result[0].id == 1

    result = rxns.get_reactions_participating_in(species_id="C", side="product")
    assert result == []

    result = rxns.get_reactions_participating_in(species_id="P", side="product")
    assert len(result) == 1
    assert type(result[0]) == ReactionDefinition
    assert result[0].id == 1



def test_add_reaction():
    species_registry = SpeciesRegistry(ids=["A", "B", "C", "D", "E", "F"])
    rxns = ReactionRegistry(species_registry)

    assert rxns.number_of_reactions() == 0
    assert len(rxns.reaction_defn_list) == 0

    # Reactants and the products can't be the same
    with pytest.raises(Exception):
        rxns.add_reaction(reactants=["A"], products=["A"], reaction_model="mass action")
    with pytest.raises(Exception):
        rxns.add_reaction(reactants=[1, "A"], products=[("A")], reaction_model="mass action")
    with pytest.raises(Exception):
        rxns.add_reaction(reactants=["A"], products=[(1, "A")], reaction_model="mass action")
    with pytest.raises(Exception):
        rxns.add_reaction(reactants=["A", "B"], products=["A", "B"], reaction_model="mass action")
    with pytest.raises(Exception):
        rxns.add_reaction(reactants=["A", "B"], products=["B", "A"], reaction_model="mass action")


    assert rxns.number_of_reactions() == 0
    assert len(rxns.reaction_defn_list) == 0

    # Add the first (0-th) reaction : A <-> B
    result = rxns.add_reaction(reactants="A", products="B",
                              reaction_model="mass action",
                              kinetic_parameters={"kF": 3., "kR": 2.})
    assert result == 0
    assert rxns.number_of_reactions() == 1
    assert len(rxns.reaction_defn_list) == 1

    r = rxns.get_reaction(0)        # Get the 0-th (and only so far) reaction
    assert type(r) == SimulationReaction
    assert r.stoichiometry == Stoichiometry({"A": -1, "B": 1}, species_registry=species_registry)

    r_defn = rxns.reaction_defn_list[0]
    assert type(r_defn) == ReactionDefinition
    assert r_defn.id == 0
    assert r_defn.stoichiometry == Stoichiometry({"A": -1, "B": 1}, species_registry=species_registry)

    assert rxns.active_chemicals == {"A", "B"}

    expected_kinetics = {'kF': 3, 'kR': 2, 'K_c': 1.5, 'reversible': True}
    # Note:  K derived as:  3/2
    assert compare_dicts(r.get_kinetic_parameters(), expected_kinetics)
    assert r.model.derived_pars == {'K_c', 'reversible'}

    expected_thermo = {'K_standard':  1.5}
    # Note:  K_standard derived from kinetics data
    assert compare_dicts(r_defn.thermodynamics.to_dict(), expected_thermo)
    assert r_defn.thermodynamics.derived_pars == {"K_standard"}


    # Another reaction (reaction 1):  2 B <-> 5 C
    result = rxns.add_reaction(reactants=[(2, "B")], products=[(5, "C")],
                              reaction_model="custom",
                              kinetic_parameters={"kF": 9., "kR": 7.})
    assert result == 1
    assert rxns.number_of_reactions() == 2
    assert len(rxns.reaction_defn_list) == 2

    assert rxns.active_chemicals == {"A", "B", "C"}

    assert rxns.get_reaction(0) == r
    assert rxns.reaction_defn_list[0] == r_defn

    r_1 = rxns.get_reaction(1)
    r_defn_1 = rxns.reaction_defn_list[1]

    assert r_1.stoichiometry == Stoichiometry({"B": -2, "C": 5}, species_registry=species_registry)
    assert r_defn_1.stoichiometry == Stoichiometry({"B": -2, "C": 5}, species_registry=species_registry)

    expected_kinetics = {'kF': 9, 'kR': 7, 'K_c': 1.285714285714, 'reversible': True, 'rate_function': None}
    # Note:  K derived as:  9/7
    assert compare_dicts(r_1.get_kinetic_parameters(), expected_kinetics)
    assert r.model.derived_pars == {'K_c', 'reversible'}

    expected_thermo = {'K_standard':  1.285714285714}
    # Note:  K_standard derived from kinetics data
    assert compare_dicts(r_defn_1.thermodynamics.to_dict(), expected_thermo)
    assert r_defn_1.thermodynamics.derived_pars == {"K_standard"}


    # Add another reaction (reaction index 2) : 2 D <-> C  ('ReactionSynthesis')
    # This time, specify the temperature
    result = rxns.add_reaction(reactants=[(2, "D")], products=[(1, "C")],
                               reaction_model="mass action",
                               kinetic_parameters={"kF": 11., "kR": 13.},
                               thermodynamic_parameters={"temp": 200})
    assert result == 2
    assert rxns.number_of_reactions() == 3

    assert rxns.active_chemicals == {"A", "B", "C", "D"}

    r_2 = rxns.get_reaction(2)
    r_defn_2 = rxns.reaction_defn_list[2]

    assert r_2.stoichiometry == Stoichiometry({"D": -2, "C": 1}, species_registry=species_registry)
    assert r_defn_2.stoichiometry == Stoichiometry({"D": -2, "C": 1}, species_registry=species_registry)

    expected_kinetics = {'kF': 11, 'kR': 13, 'K_c': 0.84615384615, 'reversible': True}
    # Note:  K derived as:  11/13
    assert compare_dicts(r_2.get_kinetic_parameters(), expected_kinetics)
    assert r_2.model.derived_pars == {'K_c', 'reversible'}

    expected_thermo = {'K_standard':  0.84615384615, 'delta_G': 0.2777929884283404, 'temp': 200}
    # Note:  K_standard derived from kinetics data ;  delta_G derived from K_standard and temp : - RT log(K)
    assert compare_dicts(r_defn_2.thermodynamics.to_dict(), expected_thermo)
    assert r_defn_2.thermodynamics.derived_pars == {"K_standard", "delta_G"}


    # Add a multi-term reaction (reaction index 3):  A + 2B <-> 3C + D
    result = rxns.add_reaction(reactants=["A", (2, "B")], products=[(3, "C"), "D"],
                               reaction_model="custom",
                               kinetic_parameters={"kF": 5., "kR": 1.},
                               thermodynamic_parameters={"temp": 200})

    assert result == 3
    assert rxns.number_of_reactions() == 4

    assert rxns.active_chemicals == {"A", "B", "C", "D"}

    r_3 = rxns.get_reaction(3)
    assert r_3.stoichiometry == Stoichiometry({"A": -1, "B": -2, "C": 3, "D": 1}, species_registry=species_registry)


    # Check the reactions we have added
    assert rxns.single_reaction_describe(0, detail="minimal") == 'A <-> B'
    assert rxns.single_reaction_describe(1, detail="minimal") == '2 B <-> 5 C'
    assert rxns.single_reaction_describe(2, detail="minimal") == '2 D <-> C'
    assert rxns.single_reaction_describe(3, detail="minimal") == 'A + 2 B <-> 3 C + D'



def test_add_elementary_reaction():
    chem_data = SpeciesRegistry(ids=["A", "B", "C"])
    rxns = ReactionRegistry(chem_data)

    assert rxns.number_of_reactions() == 0

    i = rxns.add_elementary_reaction(reactants="A", products="B")
    assert i == 0
    assert rxns.number_of_reactions() == 1
    assert type(rxns.reaction_defn_list[i] is ReactionDefinition)
    assert rxns.reaction_defn_list[i].id == 0
    assert rxns.reaction_defn_list[i].reaction_category == "Unimolecular rearrangement/isomerization"
    assert type(rxns.reaction_list[i] is SimulationReaction)

    i = rxns.add_elementary_reaction(reactants=["A", "B"], products="C")
    assert i == 1
    assert rxns.number_of_reactions() == 2
    assert type(rxns.reaction_defn_list[i] is ReactionDefinition)
    assert rxns.reaction_defn_list[i].id == 1
    assert rxns.reaction_defn_list[i].reaction_category == "Bimolecular synthesis"
    assert type(rxns.reaction_list[i] is SimulationReaction)

    i = rxns.add_elementary_reaction(reactants=["A", "A"], products=["B"])
    assert i == 2
    assert rxns.reaction_defn_list[i].id == 2
    assert rxns.reaction_defn_list[i].reaction_category == "Bimolecular synthesis"

    i = rxns.add_elementary_reaction(reactants="A", products=["B", "C"])
    assert i == 3
    assert rxns.reaction_defn_list[i].id == 3
    assert rxns.reaction_defn_list[i].reaction_category == "Unimolecular decomposition"

    with pytest.raises(Exception):
        rxns.add_elementary_reaction(reactants=["A", "A"], products=["B", "C"])



def test_register_reaction():
    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    # A -> B
    r_uni_AB = ReactionDefinition(reactants="A", products="B",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action",
                                  kinetic_parameters={"kF": 11., "kR":13.},
                                  thermodynamic_parameters={"temp": 200})
    rxns.register_reaction(r_uni_AB)

    assert rxns.number_of_reactions() == 1

    r = rxns.get_reaction(0)        # Get the 0-th (and only so far) reaction
    assert type(r) == SimulationReaction
    assert r.stoichiometry == Stoichiometry({"A": -1, "B": 1}, species_registry=species_registry)

    r_defn = rxns.reaction_defn_list[0]
    assert type(r_defn) == ReactionDefinition
    assert r_defn == r_uni_AB
    assert r_defn.id == 0

    assert rxns.active_chemicals == {"A", "B"}

    expected_thermo = {'K_standard': 0.8461538461538461, 'delta_G': 0.2777929884283404, 'temp': 200}
    # Note:  K_standard derived from kinetics data  ;  delta_G derived as:  - RT log(K)   , in kJ/mol
    assert compare_dicts(r_defn.thermodynamics.to_dict(), expected_thermo)
    assert r_defn.thermodynamics.derived_pars == {"K_standard", "delta_G"}

    expected_kinetics = {'kF': 11.0, 'kR': 13.0, 'K_c': 0.8461538461538461, 'reversible': True}
    # Note:  K_c derived as:  11. / 13.
    assert compare_dicts(r.get_kinetic_parameters(), expected_kinetics)
    assert r.model.derived_pars == {'K_c', 'reversible'}


    # C -> D
    r_uni_CD = ReactionDefinition(reactants="C", products="D",
                                  species_registry=species_registry, autoregister_species=True,
                                  reaction_model="mass action",
                                  kinetic_parameters={"kF": 10.},
                                  thermodynamic_parameters={"delta_H": 0.005, "delta_S": 0.4, "temp": 200})
    rxns.register_reaction(r_uni_CD)

    assert rxns.number_of_reactions() == 2

    r = rxns.get_reaction(1)        # Get the 0-th (and only so far) reaction
    assert type(r) == SimulationReaction
    assert r.stoichiometry == Stoichiometry({"C": -1, "D": 1}, species_registry=species_registry)

    r_defn = rxns.reaction_defn_list[1]
    assert type(r_defn) == ReactionDefinition
    assert r_defn == r_uni_CD
    assert r_defn.id == 1

    assert rxns.active_chemicals == {"A", "B", "C", "D"}

    expected_thermo = {"K_standard": 1.0461346994754837, "delta_G": -0.075, "temp": 200, "delta_H": 0.005, "delta_S": 0.4}
    # Note -  K_standard derived as: exp(75/(8.3144598 * 200))  ;  delta_G derived as: 0.005 - 200 * 0.4/1000 , in kJ/mol
    assert compare_dicts(r_defn.thermodynamics.to_dict(), expected_thermo)
    assert r_defn.thermodynamics.derived_pars == {"K_standard", "delta_G"}

    expected_kinetics = {'kF': 10, 'kR': 9.558998477933914, 'K_c': 1.0461346994754837, 'reversible': True}
    # Note -  K_c derived from thermodynamics;   kR derived from: 10. / 1.0461347154679432
    assert compare_dicts(r.get_kinetic_parameters(), expected_kinetics)
    assert r.model.derived_pars == {'K_c', 'kR', 'reversible'}



def test_clear_reactions_data():
    pass   # TODO



def test_get_stoichiometric_matrix_single_reaction_1():
    index_map = SpeciesIndexMap(species_ids=["A", "B"])

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action")
    assert rxns.number_of_reactions() == 1

    mat = rxns.get_stoichiometric_matrix(index_map)
    assert mat.shape == (2, 1)
    expected = [ [-1], [1] ]
    assert np.array_equal(mat, expected)


def test_get_stoichiometric_matrix_single_reaction_2():

    # Deliberately reverse the alphabetical ordering
    # This verifies that the matrix respects the index map rather than imposing its own ordering
    index_map = SpeciesIndexMap(species_ids=["B", "A"])

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    rxns.add_reaction(
        reactants="A",
        products="B",
        reaction_model="mass action"
    )

    assert rxns.number_of_reactions() == 1

    mat = rxns.get_stoichiometric_matrix(index_map)

    assert mat.shape == (2, 1)
    assert mat.dtype == int

    # Row order: B, A
    expected = np.array([
        [ 1],
        [-1]
    ])

    assert np.array_equal(mat, expected)


def test_get_stoichiometric_matrix_multiple_reactions():
    # Multiple reactions, coefficients, and uninvolved species
    # This tests all three dimensions of the matrix construction:
    #           - Correct signed coefficients.
    #           - Correct reaction-column ordering.
    #           - Zero rows for species that aren't involved.
    index_map = SpeciesIndexMap(
        species_ids=["C", "A", "D", "B"]
    )

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    # Reaction 0: 2 A + B -> 3 C
    rxns.add_reaction(
        reactants=[(2, "A"), "B"],
        products=[(3, "C")],
        reaction_model="mass action"
    )

    # Reaction 1: C -> A + B
    rxns.add_reaction(
        reactants="C",
        products=["A", "B"],
        reaction_model="mass action"
    )

    assert rxns.number_of_reactions() == 2

    mat = rxns.get_stoichiometric_matrix(index_map)

    assert mat.shape == (4, 2)

    # Row order: C, A, D, B
    # Column order: reaction 0, reaction 1
    expected = np.array([
        [ 3, -1],       # C
        [-2,  1],       # A
        [ 0,  0],       # D (uninvolved)
        [-1,  1]        # B
    ])

    assert np.array_equal(mat, expected)


def test_get_stoichiometric_matrix_no_reactions_with_species():
    # Empty registry, with existing mapped species
    index_map = SpeciesIndexMap(species_ids=["A", "B", "C"])

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    mat = rxns.get_stoichiometric_matrix(index_map)

    assert mat.shape == (3, 0)
    assert mat.dtype == int


def test_get_stoichiometric_matrix_completely_empty():
    # Empty registry and empty SpeciesIndexMap
    index_map = SpeciesIndexMap()

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    mat = rxns.get_stoichiometric_matrix(index_map)

    assert mat.shape == (0, 0)
    assert mat.dtype == int


def test_get_stoichiometric_matrix_missing_species():
    # Reaction references a species absent from the map

    # B is deliberately omitted
    index_map = SpeciesIndexMap(species_ids=["A"])

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    rxns.add_reaction(
        reactants="A",
        products="B",
        reaction_model="mass action"
    )

    with pytest.raises(ValueError, match="absent from the SpeciesIndexMap"):
        rxns.get_stoichiometric_matrix(index_map)


def test_get_stoichiometric_matrix_excludes_catalysts():
    # A + E -> B + E
    # Michaelis-Menten kinetics, with enzyme E acting as a catalyst

    # NOTE: the stoichiometric matrix describes net concentration changes,
    # not every species participating in the kinetic law.

    species_registry = SpeciesRegistry()
    rxns = ReactionRegistry(species_registry)

    rxns.add_reaction(
        reactants=["A", "E"],
        products=["B", "E"],
        reaction_model="michaelis menten",
        kinetic_parameters={"kM": 2.0, "kcat": 3.0}
    )

    # First, omit E from the SpeciesIndexMap.
    # It isn't needed to construct the net stoichiometric matrix.
    index_map = SpeciesIndexMap(species_ids=["A", "B"])

    mat = rxns.get_stoichiometric_matrix(index_map)

    expected = np.array([
        [-1],
        [ 1]
    ])

    assert np.array_equal(mat, expected)


    # Now include E in the map.
    # Its corresponding row should contain only zeros.
    index_map_with_E = SpeciesIndexMap(species_ids=["A", "E", "B"])

    mat_with_E = rxns.get_stoichiometric_matrix(index_map_with_E)

    expected_with_E = np.array([
        [-1],
        [ 0],
        [ 1]
    ])

    assert np.array_equal(mat_with_E, expected_with_E)





#######################  TO DESCRIBE THE DATA  #######################

def test_multiple_reactions_describe():
    pass   # TODO

def test_single_reaction_describe():
    pass   # TODO



def test_labels_of_active_chemicals():
    chem_data = SpeciesRegistry(ids=['A', 'B', 'C', 'X', 'Y'])
    rxns = ReactionRegistry(chem_data)

    assert rxns.get_species_in_any_reaction() == []   # No reactions yet

    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action")
    assert set(rxns.get_species_in_any_reaction()) == {"A", "B"}
    assert rxns.get_species_in_any_reaction(sort=True) == ["A", "B"]

    rxns.add_reaction(reactants=["B", "X"], products=["C", "X"], reaction_model="mass action")
    assert set(rxns.get_species_in_any_reaction()) == {"A", "B", "C", "X"}
    assert rxns.get_species_in_any_reaction(sort=True) == ["A", "B", "C", "X"]

    rxns.add_reaction(reactants="X", products="Y", reaction_model="mass action")
    assert set(rxns.get_species_in_any_reaction()) == {"A", "B", "C", "X", "Y"}
    assert rxns.get_species_in_any_reaction(sort=True) == ["A", "B", "C", "X", "Y"]

    rxns.add_reaction(reactants=["A", "B", "Z"], products=["C", "Z"], reaction_model="mass action")
    assert set(rxns.get_species_in_any_reaction()) == {"A", "B", "C", "X", "Y", "Z"}
    assert rxns.get_species_in_any_reaction(sort=True) == ["A", "B", "C", "X", "Y", "Z"]






#############  FOR CREATION OF NETWORK DIAGRAMS  #############


def test_prepare_graph_network():
    # Set up an A <-> B reaction
    chem_data = SpeciesRegistry(ids=["A", "B"])
    rxns = ReactionRegistry(chem_data)

    rxns.add_reaction(reactants="A", products="B", reaction_model="mass action",
                      kinetic_parameters={"kF": 3., "kR": 2.},
                      thermodynamic_parameters={"temp": 298.15})

    graph_data = rxns.prepare_graph_network()

    expected_nodes = [{'name': 'A', 'id': 'C-0', '_node_labels': ['Chemical']},
                      {'name': 'B', 'id': 'C-1', '_node_labels': ['Chemical']},
                      {'name': 'RXN', 'kF': '3', 'kR': '2', 'K_c': '1.5', 'delta_G': '-1.00513', 'K_standard': '1.5', 'temp': '298.15', 'id': 'RXN-0',
                       'reversible': 'True', 'reaction_model': 'mass action', '_node_labels': ['Reaction'], 'formula': 'A <-> B'}
                      ]     # Note: 'diff_rate': None   is NOT included

    expected_edges = [
                        {'name': 'produces', 'source': 'RXN-0', 'target': 'C-1', 'id': 'edge-1', 'stoich': 1},
                        {'name': 'reacts', 'source': 'C-0', 'target': 'RXN-0', 'id': 'edge-2', 'stoich': 1}
                      ]

    assert compare_recordsets(graph_data["nodes"], expected_nodes)
    assert compare_recordsets(graph_data["edges"], expected_edges)
    assert graph_data["color_mapping"] == {'Chemical': '#8DCC92', 'Reaction': '#D9C8AD'}
    assert graph_data["caption_mapping"] == {'Chemical': 'name', 'Reaction': 'id'}
