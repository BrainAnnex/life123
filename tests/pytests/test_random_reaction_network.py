import math

import pytest
import numpy as np
from life123.random_reactions import RandomReactionNetwork, ReactionTerm
from life123.reactions import ReactionDefinition, SimulationReaction
from life123.stoichiometry import Stoichiometry
from life123.thermodynamics import ThermoDynamics


def test_ReactionTerm():
    t = ReactionTerm(2, "R", 20)

    assert t[0] == 2
    assert t.coeff == 2

    assert t[1] == "R"
    assert t.species_id == "R"

    assert t[2] == 20
    assert t.atom_count == 20


##################################################################################

def test_RandomReactionNetwork_CONSTRUCTOR_1():
    with pytest.raises(Exception):
        RandomReactionNetwork()     # Missing args

    with pytest.raises(Exception):
        RandomReactionNetwork(n_species="not_an_int!", n_rxns=3)  # Bad arg

    with pytest.raises(Exception):
        RandomReactionNetwork(n_species=2, n_rxns=3)        # Too few species

    with pytest.raises(Exception):
        RandomReactionNetwork(n_species=3, n_rxns=[1, 3])   # Bad arg


    net = RandomReactionNetwork(n_species=4, n_rxns=0)

    assert net.species_enthalpy_mean == 0
    assert math.isclose(net.species_enthalpy_sd, 40.4145188)
    assert net.species_entropy_mean == 40
    assert math.isclose(net.species_entropy_sd, 11.547)
    assert math.isclose(net.temp, 298.15)

    assert net.n_species == 4
    assert net.n_rxns == 0
    assert net.species_registry.get_all_species_ids(sort=True) == ["A", "B", "C", "D"]
    assert net.reaction_registry.number_of_reactions() == 0
    assert net.standard_species_enthalpy == {}
    assert net.standard_species_entropy == {}


def test_RandomReactionNetwork_CONSTRUCTOR_2():

    """
    for _ in range(145):
        # In some cases, the instantiation of RandomReactionNetwork will give up, because of
        # the difficulty of creating so many unique reactions from so few chemicals
        try:
            net = RandomReactionNetwork(n_species=3, n_rxns=5)
            break
        except Exception:
            pass

    assert net.species_registry.number_of_species() == 3
    assert net.species_registry.get_all_species_ids() == ['A', 'B', 'C']
    """



def test_generate_random_reaction_network():
    net = RandomReactionNetwork(n_species=4, n_rxns=0, temp=300, seed=1885)

    net.generate_random_reaction_network(n_rxns=1)

    assert net.reaction_registry.number_of_reactions() == 1
    rxns = net.reaction_registry.get_all_reactions()
    assert len(rxns) == 1
    r = rxns[0]
    #print(r.source_object.describe(detail="summary"))

    thermo = r.get_thermodynamics()
    #print(thermo)
    assert math.isclose(thermo.delta_G, -40.71017768072146)
    assert math.isclose(thermo.delta_H, -58.58420393765226)
    assert math.isclose(thermo.delta_S, -59.58008752310267)
    assert math.isclose(thermo.K_standard, 12249918.145025807)
    assert math.isclose(thermo.temp, 300)
    assert thermo.derived_pars=={'K_standard', 'delta_G'}

    assert r.stoichiometry.vector == {'D': -1, 'A': -1, 'C': 1}     # D + A <-> C
    assert r.stoichiometry.catalysts == []

    kinetic = r.get_kinetic_parameters()
    #print(kinetic)  # {'kF': 11006.600415591303, 'kR': 0.0008985039969479825, 'K': 12249918.145025807, 'reversible': True}
    assert math.isclose(kinetic['kF'], 11006.600415591303)
    assert math.isclose(kinetic['kR'], 0.0008985039969479825)
    assert math.isclose(kinetic['K_c'], 12249918.145025807)
    assert kinetic['reversible']


    # The following is used to find a seed that leads close to a desired value of delta_G
    """
    for seed in range(2000):
        net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=seed)

        net.generate_random_reaction_network(n_rxns=1)

        assert net.reaction_registry.number_of_reactions() == 1
        rxns = net.reaction_registry.get_all_reactions()
        assert len(rxns) == 1
        r = rxns[0]

        #print("seed: ", seed)
        #print(r.get_thermodynamics().delta_G)
        if abs(r.get_thermodynamics().delta_G + 40) < 1:
            print("FOUND:")
            print("   value: ", r.get_thermodynamics().delta_G)
            print("   using seed: ", seed)
        """



def test_generate_multiple_random_reactions():
    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=1234)
    net.generate_multiple_random_reactions(0)
    assert net.reaction_registry.number_of_reactions() == 0


    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=1234)
    net.generate_multiple_random_reactions(1)
    assert net.reaction_registry.number_of_reactions() == 1
    rxns = net.reaction_registry.get_all_reactions()
    r = rxns[0]
    assert r.stoichiometry == Stoichiometry(vector={'D': -2, 'C': 1}, species_registry=net.species_registry)   # 2 D -> C
    assert net.species_registry.get_species('C').annotation == "32"
    assert net.species_registry.get_species('D').annotation == "16"


    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=1234)
    net.generate_multiple_random_reactions(2)
    assert net.reaction_registry.number_of_reactions() == 2
    rxns = net.reaction_registry.get_all_reactions()
    r = rxns[0]
    assert r.stoichiometry == Stoichiometry(vector={'D': -2, 'C': 1}, species_registry=net.species_registry)           # 2 D -> C
    r = rxns[1]
    assert r.stoichiometry == Stoichiometry(vector={'B': -1, 'A': -1, 'D': 1}, species_registry=net.species_registry)  # B + A -> D
    assert net.species_registry.get_species('A').annotation == "8"
    assert net.species_registry.get_species('B').annotation == "8"
    assert net.species_registry.get_species('C').annotation == "32"
    assert net.species_registry.get_species('D').annotation == "16"


    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=1234)
    net.generate_multiple_random_reactions(3)
    assert net.reaction_registry.number_of_reactions() == 3
    rxns = net.reaction_registry.get_all_reactions()
    r = rxns[0]
    assert r.stoichiometry == Stoichiometry(vector={'D': -2, 'C': 1}, species_registry=net.species_registry)           # 2 D -> C
    r = rxns[1]
    assert r.stoichiometry == Stoichiometry(vector={'B': -1, 'A': -1, 'D': 1}, species_registry=net.species_registry)  # B + A -> D
    r = rxns[2]
    assert r.stoichiometry == Stoichiometry(vector={'B': -2, 'D': 1}, species_registry=net.species_registry)           # 2 B -> D
    # All atom counts same as before
    assert net.species_registry.get_species('A').annotation == "8"
    assert net.species_registry.get_species('B').annotation == "8"
    assert net.species_registry.get_species('C').annotation == "32"
    assert net.species_registry.get_species('D').annotation == "16"


    net = RandomReactionNetwork(n_species=6, n_rxns=0, seed=987654321)
    net.generate_multiple_random_reactions(4)
    assert net.reaction_registry.number_of_reactions() == 4
    rxns = net.reaction_registry.get_all_reactions()
    assert rxns[0].stoichiometry.vector == {'E': -1, 'B': -1, 'F': 1}  # E + B -> F
    assert rxns[1].stoichiometry.vector == {'B': -1, 'F': -1, 'A': 1}  # B + F -> A
    assert rxns[2].stoichiometry.vector == {'B': -1, 'C': -1, 'F': 1}  # B + C -> F
    assert rxns[3].stoichiometry.vector == {'F': -1, 'C': -1, 'A': 1}  # F + C -> A

    assert net.species_registry.get_species('A').annotation == "48"
    assert net.species_registry.get_species('B').annotation == "16"
    assert net.species_registry.get_species('C').annotation == "16"
    assert net.species_registry.get_species('D').annotation == ""   # Not participating in any reaction
    assert net.species_registry.get_species('E').annotation == "16"
    assert net.species_registry.get_species('F').annotation == "32"

    assert net.species_registry.get_species('A').label == "A(48)"
    assert net.species_registry.get_species('D').label == "D"
    assert net.species_registry.get_species('F').label == "F(32)"

    """
    net = RandomReactionNetwork(n_species=16, n_rxns=40, seed=987654321)
    net.generate_multiple_random_reactions()
    #print(net.species_registry.as_recordset())
    net.reaction_registry.describe_reactions(detail="minimal", use_labels=True)
    #net.reaction_registry.describe_reactions(detail="summary", use_labels=True)
    """



def test_generate_new_consistent_unique_reaction():
    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=1234)

    st = net.generate_new_consistent_unique_reaction()
    assert st == Stoichiometry(vector={'D': -2, 'C': 1}, species_registry=net.species_registry) # 2 D -> C
    assert net.check_atom_count_consistency(st)
    # Add the newly-generated reaction to the registry
    net.reaction_registry.add_elementary_reaction(reactants=[(2, "D")], products="C")

    st = net.generate_new_consistent_unique_reaction()
    assert st.vector == {'B': -1, 'A': -1, 'D': 1}      # B + A -> D
    assert net.check_atom_count_consistency(st)
    net.reaction_registry.add_elementary_reaction(reactants=["B", "A"], products="D")

    st = net.generate_new_consistent_unique_reaction()
    assert st.vector == {'B': -2, 'D': 1}               # 2 B -> D
    assert net.check_atom_count_consistency(st)
    net.reaction_registry.add_elementary_reaction(reactants=[(2, "B")], products="D")

    st = net.generate_new_consistent_unique_reaction()
    assert st.vector == {'A': -2, 'D': 1}           # 2 A <-> D
    assert net.check_atom_count_consistency(st)
    net.reaction_registry.add_elementary_reaction(reactants=[(2, "A")], products="D")


    with pytest.raises(Exception):
        # Repeated failures to find a new reaction consistent with atom-count assignments so far
        net.generate_new_consistent_unique_reaction()



def test__generate_new_unique_reaction():
    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=1234)

    st = net._generate_new_unique_reaction()
    assert st == Stoichiometry(vector={'D': -2, 'C': 1}, catalysts=[], species_registry=net.species_registry)  # 2 D -> C

    st = net._generate_new_unique_reaction()
    assert st.vector == {'B': -1, 'A': -1, 'D': 1}      # B + A -> D

    st = net._generate_new_unique_reaction()
    assert st.vector == {'A': -1, 'B': -1, 'C': 1}      # A + B -> C
    # This reaction, unlike the previous ones, we'll add to the registry
    net.reaction_registry.add_elementary_reaction(reactants=["A","B"], products="C")

    # The last reaction got added to the registry; so, it won't repeat
    # Other reaction will eventually repeat
    repeated = False
    for _ in range(100):
        st = net._generate_new_unique_reaction()
        #print(st.vector)
        assert st.vector != {'A': -1, 'B': -1, 'C': 1}  # Never repeated
        if st.vector == {'D': -2, 'C': 1} or st.vector == {'B': -1, 'A': -1, 'D': 1}:
            # One of the previously-generated (but not saved) reactions will, sooner or later,
            # get re-generated
            repeated = True

    assert repeated



def test_check_atom_count_consistency():

    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1234)

    assert net.species_registry.get_all_species_ids(sort=True) == ["A", "B", "C"]

    net.species_registry.update(species_id="A", annotation=10)
    net.species_registry.update(species_id="B", annotation=5)
    net.species_registry.update(species_id="C", annotation=15)

    stoic = Stoichiometry({"A": -1, "B": -1, "C": 1})       # A + B <-> C
    assert net.check_atom_count_consistency(stoic=stoic)    # 10 + 5 = 15

    net.species_registry.update(species_id="C", annotation=20)
    assert not net.check_atom_count_consistency(stoic=stoic)

    stoic = Stoichiometry({"A": -2, "C": 1})                # 2A <-> C
    assert net.check_atom_count_consistency(stoic=stoic)    # 2 * 10 = 20



def test_get_number_atoms():
    net = RandomReactionNetwork(n_species=4, n_rxns=0)

    net.set_number_atoms(species_id="A", atom_count=15)
    assert net.get_number_atoms("A") == 15

    net.set_number_atoms(species_id="C", atom_count=7)
    assert net.get_number_atoms("C") == 7

    net.set_number_atoms(species_id="A", atom_count=3)
    assert net.get_number_atoms("A") == 3

    assert net.get_number_atoms("B") == 0



def test_set_number_atoms():
    net = RandomReactionNetwork(n_species=3, n_rxns=0)
    assert net.species_registry.get_all_species_ids(sort=True) == ["A", "B", "C"]

    assert net.set_number_atoms(species_id="A", atom_count=15) == 15
    sp = net.species_registry.get_species("A")
    assert sp.annotation == "15"

    assert net.set_number_atoms(species_id="C", atom_count=7) == 7
    sp = net.species_registry.get_species("C")
    assert sp.annotation == "7"

    assert net.set_number_atoms(species_id="A", atom_count=3) == 3
    sp = net.species_registry.get_species("A")
    assert sp.annotation == "3"



def test__fulfill_reaction():
    net = RandomReactionNetwork(n_species=3, n_rxns=0)
    # Will initialize 3 species: A, B, C

    stoic = Stoichiometry(vector={"A": -1, "B": -1, "C": 1})    # A + B -> C , all values unset
    result = net._fulfill_reaction(stoic)
    assert result
    check = sum(coeff * int(net.species_registry.get_species(sp).annotation)
                    for sp, coeff in stoic.vector.items())
    assert check == 0   # Atom accounting is balanced

    result = net._fulfill_reaction(stoic)       # Same reaction, but with the previously set atom counts
    assert result
    assert net.check_atom_count_consistency(stoic)  # Atom accounting is balanced
    """
    check = sum(coeff * int(net.species_registry.get_species(sp).annotation)
                    for sp, coeff in stoic.vector.items())
    assert check == 0   # Atom accounting is balanced
    """

    stoic = Stoichiometry(vector={"A": 1, "B": -1, "C": -1})    # B + C -> A, with the previously set atom counts
    result = net._fulfill_reaction(stoic)
    assert not result   # Incompatible counts



def test_solve_lhs():
    net = RandomReactionNetwork(n_species=3, n_rxns=0)

    with pytest.raises(Exception):
        net.solve_lhs(a_list=[], alpha=10, beta=20)


    # Length 1
    result = net.solve_lhs(a_list=[1], alpha=10, beta=10)
    assert result is None

    result = net.solve_lhs(a_list=[1], alpha=10, beta=11)
    assert result == (1,)

    result = net.solve_lhs(a_list=[2], alpha=10, beta=11)
    assert result is None

    result = net.solve_lhs(a_list=[2], alpha=10, beta=12)
    assert result == (1,)

    result = net.solve_lhs(a_list=[2], alpha=10, beta=13)
    assert result is None

    result = net.solve_lhs(a_list=[2], alpha=10, beta=20)
    assert result == (5,)

    result = net.solve_lhs(a_list=[3], alpha=10, beta=22)
    assert result == (4,)

    result = net.solve_lhs(a_list=[3], alpha=10, beta=23)
    assert result is None


    # Length 2
    result = net.solve_lhs(a_list=[1,1], alpha=10, beta=10)
    assert result is None

    with pytest.raises(Exception):
        net.solve_lhs(a_list=[3,1], alpha=10, beta=20)

    with pytest.raises(Exception):
        net.solve_lhs(a_list=[1,2], alpha=10, beta=20)

    result = net.solve_lhs(a_list=[1,1], alpha=10, beta=11)
    assert result is None

    result = net.solve_lhs(a_list=[1,1], alpha=10, beta=12)
    assert result == (1,1)

    result = net.solve_lhs(a_list=[1,1], alpha=10, beta=20)
    assert result == (5,5)

    result = net.solve_lhs(a_list=[1,1], alpha=10, beta=25)
    assert result == (7,8)



def test_solve_both_sides():
    net = RandomReactionNetwork(n_species=3, n_rxns=0)

    with pytest.raises(Exception):
        net.solve_both_sides(a_list=[], alpha=10, b_list=[1], beta=20)

    with pytest.raises(Exception):
        net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[], beta=20)

    with pytest.raises(Exception):
        net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[2], beta=20)


    # `a_list` of size 1
    # Solving a0 * x0 + alpha = b0 * y0 + beta
    result = net.solve_both_sides(a_list=[2], alpha=10, b_list=[1], beta=20)
    assert result == ((26,), (42,))     # Both sides add up to 62
    assert 2 * 26 + 10 == 1 * 42 + 20

    result = net.solve_both_sides(a_list=[2], alpha=10, b_list=[1], beta=11)
    assert result == ((17,), (33,))       # Both sides add up to 44

    result = net.solve_both_sides(a_list=[2], alpha=10, b_list=[1], beta=10)
    assert result == ((16,), (32,))

    result = net.solve_both_sides(a_list=[2], alpha=0, b_list=[1], beta=0)
    assert result == ((16,), (32,))

    result = net.solve_both_sides(a_list=[2], alpha=10, b_list=[1], beta=9)
    assert result == ((17,), (35,))

    result = net.solve_both_sides(a_list=[2], alpha=10, b_list=[1], beta=8)
    assert result == ((18,), (38,))

    result = net.solve_both_sides(a_list=[2], alpha=10, b_list=[1], beta=0)
    assert result == ((26,), (62,))


    result = net.solve_both_sides(a_list=[1], alpha=10, b_list=[1], beta=20)
    assert result == ((26,), (16,))     # Both sides add up to 36

    result = net.solve_both_sides(a_list=[1], alpha=16, b_list=[1], beta=0)
    assert result == ((32,), (48,))     # Both sides add up to 48


    # `a_list` of size 2 : only allowed value is [1,1]
    result = net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[1], beta=20)
    assert result == ((10, 10), (10,))       # Both sides add up to 30

    result = net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[1], beta=11)
    assert result == ((1, 1), (1,))       # Both sides add up to 12

    result = net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[1], beta=10)
    assert result == ((16, 16), (32,))       # Both sides add up to 42

    result = net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[1], beta=9)
    assert result == ((1, 1), (3,))       # Both sides add up to 12

    result = net.solve_both_sides(a_list=[1,1], alpha=10, b_list=[1], beta=0)
    assert result == ((10, 10), (30,))       # Both sides add up to 30

    result = net.solve_both_sides(a_list=[1,1], alpha=0, b_list=[1], beta=0)
    assert result == ((16, 16), (32,))       # Both sides add up to 32



def test__assign_species_to_rxn():
    net = RandomReactionNetwork(n_species=4, n_rxns=0, seed=123456)

    reactants, products = net._assign_species_to_rxn()
    # Generates A + C -> D
    assert reactants == ['A', 'C']
    assert products == ['D']


    reactants, products = net._assign_species_to_rxn()
    # Generates 2 B -> A
    assert reactants == ['B', 'B']
    assert products == ['A']

    reactants, products = net._assign_species_to_rxn()
    # Generates  A + D -> B
    assert reactants == ['A', 'D']
    assert products == ['B']


    for i in range(20):
        reactants, products = net._assign_species_to_rxn()

        # 2 reactants (same or different species), 1 product
        assert len(reactants) == 2
        assert len(products) == 1



def test__already_used():
    net = RandomReactionNetwork(n_species=3, n_rxns=1, seed=1)
    all_chem_labels = net.species_registry.get_all_species_ids()
    assert all_chem_labels == ["A", "B", "C"]

    assert not net._already_used(reactants="A", products="B")
    assert not net._already_used(reactants="X", products="Y")

    net.reaction_registry.add_elementary_reaction(reactants="A", products="B")  # Reaction 0 : A <-> B
    assert net._already_used(reactants="A", products="B")
    assert net._already_used(reactants="B", products="A")

    assert net._already_used(reactants="A", products="B")
    assert net._already_used(reactants="B", products="A")
    assert not net._already_used(reactants=["A", "B"], products="C")

    net.reaction_registry.add_elementary_reaction(reactants=["A", "B"], products="C")  # Reaction 1 : A + B <-> C
    assert net._already_used(reactants=["A", "B"], products="C")
    assert net._already_used(reactants=["B", "A"], products="C")
    assert net._already_used(reactants="C", products=["A", "B"])

    assert not net._already_used(reactants=["A", "C"], products="B")

    net.reaction_registry.species_registry.add_single_species(species_id="D")
    assert not net._already_used(reactants=["C", "D"], products="B")

    net.reaction_registry.add_elementary_reaction(reactants=["D", "C"], products="B")  # Reaction 2 : D + C <-> B
    assert net._already_used(reactants=["D", "C"], products="B")
    assert net._already_used(reactants=["C", "D"], products="B")
    assert net._already_used(reactants="B", products=["C", "D"])

    assert not net._already_used(reactants="C", products=["D", "A"])
    net.reaction_registry.add_elementary_reaction(reactants="C", products=["D", "A"])  # Reaction 3 : C <-> D + A
    assert net._already_used(reactants="C", products=["D", "A"])
    assert net._already_used(reactants=["A", "D"], products="C")

    net.reaction_registry.add_elementary_reaction(reactants="D", products=["B", "B"])  # Reaction 3 : D <-> 2 B
    assert net._already_used(reactants="D", products=["B"])
    assert net._already_used(reactants="D", products=["B", "B"])
    assert net._already_used(reactants="B", products=["D", "D"])





###################   THERMODYNAMICS   ############################################################



def test_assign_thermodynamics_1():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1892842)

    rxn_def = ReactionDefinition(reactants=["A", "B"], products=["C"], reaction_model="mass action",
                                 species_registry=net.species_registry)
    rxn = rxn_def.get_simulation_reactions(0)
    assert type(rxn) is SimulationReaction

    net.assign_thermodynamics(rxn=rxn)

    thermo = rxn.get_thermodynamics()

    assert math.isclose(thermo.delta_H, -47.88727263020628)     # kJ/mol
    assert math.isclose(thermo.delta_S, -25.775930312009663)    # J/(mol·K)
    assert math.isclose(thermo.temp, 298.15)                    # K
    assert math.isclose(thermo.delta_G,
                        thermo.delta_H - thermo.temp * thermo.delta_S/1000)
                        # Divide by 100 because delta_S is J/(mol·K) , while delta_H ana delta_G are kJ/mol
    assert math.isclose(thermo.delta_G, -40.2021790076806)

    R = 0.00831446261815324         #  Ideal gas constant, in units of kJ mol−1 K−1
    assert math.isclose(thermo.K_standard, math.exp(-thermo.delta_G/(R * thermo.temp)))
    assert math.isclose(thermo.K_standard, 11043762.102600524)

    assert thermo.derived_pars == {'delta_G', 'K_standard'}

    #print(rxn_def.get_thermodynamics())
    #print(rxn_def.describe(detail="summary"))


def test_assign_thermodynamics_2():
    n_rxns = 200

    net = RandomReactionNetwork(n_species=3*n_rxns, n_rxns=0, seed=992842)
    all_species_id = net.species_registry.get_all_species_ids(sort=True)

    H_list = []
    S_list = []
    for cycle in range(n_rxns):
        a, b, c = all_species_id[3*cycle : 3*(cycle+1)]     # EXAMPLES: [0:3] , [3:6], etc
        #print(a, b, c, end="\n")
        rxn_def = ReactionDefinition(reactants=[a, b], products=[c], reaction_model="mass action",
                                     species_registry=net.species_registry)
        rxn = rxn_def.get_simulation_reactions(0)
        net.assign_thermodynamics(rxn=rxn)
        thermo = rxn.get_thermodynamics()
        H_list.append(thermo.delta_H)
        S_list.append(thermo.delta_S)


    #print(np.mean(H_list))
    assert math.isclose(np.mean(H_list), 0.24042843738514022)   # Approaches 0
    #print(np.std(H_list))
    assert math.isclose(np.std(H_list), 68.16724993565813)      # Approaches 70

    #print(np.mean(S_list))
    assert math.isclose(np.mean(S_list), -40.607863669418535)   # Approaches -40
    #print(np.std(S_list))
    assert math.isclose(np.std(S_list), 19.159843568900428)     # Approaches 20


def test_assign_thermodynamics_3():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1892842)

    reaction_registry = net.reaction_registry

    # Create a reaction cycle
    reaction_registry.add_elementary_reaction(reactants=["A", "B"], products="C")   # A + B <-> C
    reaction_registry.add_elementary_reaction(reactants=[(2, "D")], products="C")   # C <-> 2 D , written in reverse
    reaction_registry.add_elementary_reaction(reactants=[(2, "D")], products="E")   # 2 D <-> E
    reaction_registry.add_elementary_reaction(reactants="E", products=["A", "B"])   # E <-> A + B , closing the loop

    for rxn in reaction_registry.get_all_reactions():
        assert net._fulfill_reaction(rxn.stoichiometry)   # For atom-count consistency

    #net.reaction_registry.describe_reactions(detail="summary")
    assert net.species_registry.get_all_species_ids(sort=True) == ["A", "B", "C", "D", "E"]

    atom_assignment = {}
    for sp in net.species_registry.as_recordset():
        #print(f"Species {sp['id']} -> atom count {sp['annotation']}")
        atom_assignment[sp['id']] = sp['annotation']

    assert atom_assignment == {'A': '16', 'B': '16', 'C': '32', 'D': '16', 'E': '32'}

    # Now assign thermodynamics values

    for rxn in reaction_registry.get_all_reactions():
        net.assign_thermodynamics(rxn)

    #reaction_registry.describe_reactions(detail="summary")

    thermo_data = reaction_registry.extract_thermodynamics_data()
    #print(thermo_data)
    (H, S, G, K_standard) = [thermo_data.get(key) for key in ("H", "S", "G", "K_standard")]

    # Flip the 2nd reaction, which had been expressed in the reverse direction
    H[1] = - H[1]
    S[1] = - S[1]
    G[1] = - G[1]
    K_standard[1] = 1 / K_standard[1]

    assert math.isclose(np.sum(H), 0, abs_tol=1e-12)    # -7.105427357601002e-15
    assert math.isclose(np.sum(S), 0, abs_tol=1e-12)
    assert math.isclose(np.sum(G), 0, abs_tol=1e-12)
    assert math.isclose(np.product(K_standard), 1)  # "Wegscheider cycle condition"



def test_assign_kinetics():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, temp=300, seed=1892842)

    rxn_def = ReactionDefinition(reactants=["A", "B"], products=["C"], reaction_model="mass action",
                                 species_registry=net.species_registry)
    rxn = rxn_def.get_simulation_reactions(0)   # Object of type "SimulationReaction"

    # Instead of generate a random assignment of thermodynamic data, here we insert test values of our picking
    thermo_data = {"delta_G": -40, "delta_S": -100}

    # This will also derive and set `delta_H`
    rxn.get_thermodynamics().set_thermodynamics_data(parameters=thermo_data, temp=net.temp)
    thermo = rxn.get_thermodynamics()
    print("thermo: ", thermo)
    # ReactionThermodynamics(delta_H=-70.0, delta_S=-100, delta_G=-40, K_standard=9214731.447581297, temp=300, derived_pars={'K_standard', 'delta_H'})
    assert math.isclose(thermo.delta_H, -40 + net.temp * (-100)/1000)   # The 1/1000 is because delta_S in J/mol while delta_H in kJ/mol
    assert math.isclose(thermo.K_standard, math.exp(- (-40) / (ThermoDynamics.R * net.temp)))

    #print("kinetic_parameters:", rxn.get_kinetic_parameters())
    # {'kF': None, 'kR': None, 'K': None, 'reversible': False}

    net.assign_kinetics(rxn=rxn)
    kin_pars = rxn.get_kinetic_parameters()
    #print("kinetic_parameters:", kin_pars)
    # {'kF': 10379.920849763035, 'kR': 0.0011264485469609188, 'K': 9214731.447581297, 'reversible': True}
    assert math.isclose(kin_pars["K_c"], thermo.K_standard)             # Propagated from thermodynamics data
    assert math.isclose(kin_pars["kF"], 10379.920849763035)     # Plausible, given a sample median of 12124
                                                                # as shown in test_sample_forward_rate_constant_from_delta_gibbs()
    assert math.isclose(kin_pars["kR"], kin_pars["kF"] / kin_pars["K_c"])     # Consistency


    # Another round
    rxn_def = ReactionDefinition(reactants=["A", "B"], products=["C"], reaction_model="mass action",
                                 species_registry=net.species_registry)
    rxn = rxn_def.get_simulation_reactions(0)   # Object of type "SimulationReaction"

    # Instead of generate a random assignment of thermodynamic data, here we insert test values of our picking
    thermo_data = {"delta_G": 10, "delta_S": 500}

    # This will also derive and set `delta_H`
    rxn.get_thermodynamics().set_thermodynamics_data(parameters=thermo_data, temp=net.temp)
    thermo = rxn.get_thermodynamics()
    print("thermo: ", thermo)
    #ReactionThermodynamics(delta_H=160.0, delta_S=500, delta_G=10, K_standard=0.01815011283612517, temp=300, derived_pars={'delta_H', 'K_standard'})
    assert math.isclose(thermo.delta_H, 10 + net.temp * (500)/1000)   # The 1/1000 is because delta_S in J/mol while delta_H in kJ/mol
    assert math.isclose(thermo.K_standard, math.exp(- (10) / (ThermoDynamics.R * net.temp)))

    net.assign_kinetics(rxn=rxn)
    kin_pars = rxn.get_kinetic_parameters()
    print("kinetic_parameters:", kin_pars)
    # {'kF': 0.3768282915740335, 'kR': 20.76176026983212, 'K': 0.01815011283612517, 'reversible': True}
    assert math.isclose(kin_pars["K_c"], thermo.K_standard)             # Propagated from thermodynamics data
    assert math.isclose(kin_pars["kF"], 0.3768282915740335)     # Plausible, given a sample median of 0.6605902686082537
                                                                # as shown in test_sample_forward_rate_constant_from_delta_gibbs()
    assert math.isclose(kin_pars["kR"], kin_pars["kF"] / kin_pars["K_c"])     # Consistency



def test_generate_random_species_enthalpy():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1492042)

    H = net.generate_random_species_enthalpy(n=3)
    assert np.allclose(H, [-12.67475766, 6.06243963, -6.70292682])

    # Produce a linear combination of the form X1 + X2 - X3 from 3 of our normal distributions
    linear_combo = [-np.sum(net.generate_random_species_enthalpy(n=2)) +
                    net.generate_random_species_enthalpy(n=1)
                    for _ in range(100)]
    #print(np.mean(linear_combo))
    #print(np.std(linear_combo))

    np.allclose(np.mean(linear_combo), -0.8995432)   # This will approach 0
    np.allclose(np.std(linear_combo),  69.654486)    # This will approach 70

    H = net.generate_random_species_enthalpy(n=1)
    assert type(H) == np.ndarray
    assert np.allclose(H, [48.04539297])

    H = net.generate_random_species_enthalpy(n=None)
    assert type(H) == float
    assert np.allclose(H, -60.789242822870854)



def test_generate_random_species_entropy():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1492042)

    S = net.generate_random_species_entropy(n=3)


    assert np.allclose(S, [36.37864067, 41.73212561, 38.08487805])

    # Produce a linear combination of the form -X1 - X2 + X3 from 3 of our normal distributions
    # (as used for the reaction pattern A + B <-> P)
    linear_combo = [-np.sum(net.generate_random_species_entropy(n=2)) +
                    net.generate_random_species_entropy(n=1)
                    for _ in range(100)]
    #print(np.mean(linear_combo))
    #print(np.std(linear_combo))
    np.allclose(np.mean(linear_combo), -40.257012350018464)     # This will approach -40
    np.allclose(np.std(linear_combo), 19.90128174726231)        # This will approach 20

    S = net.generate_random_species_entropy(n=1)
    assert type(S) == np.ndarray
    assert np.allclose(S, [53.72724875])

    S = net.generate_random_species_entropy(n=None)
    assert type(S) == float
    assert np.allclose(S, 22.631652987151497)



def test_test_get_species_enthalpy():
    pass        # TODO


def test_get_species_entropy():
   pass        # TODO



def test_random_reaction_enthalpy():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1492042)

    result_1 = net.random_reaction_enthalpy(reaction_vector={"A": -1, "B": -1, "C": 1})
    #print(net.standard_species_enthalpy)

    assert np.allclose(net.standard_species_enthalpy["A"], -12.674757661590291)
    assert np.allclose(net.standard_species_enthalpy["B"], 6.06243962532564)
    assert np.allclose(net.standard_species_enthalpy["C"], -6.702926824946904)

    assert np.allclose(result_1, -0.09060878868225242)
    assert np.allclose(result_1,
                       net.get_species_enthalpy("C")
                       - net.get_species_enthalpy("A") - net.get_species_enthalpy("B"))
    # ΔH = HC − HA − HB


    result_2 = net.random_reaction_enthalpy(reaction_vector={"C": -1, "A": 1, "B": 1})
    assert np.allclose(result_2, -result_1)     # The reverse reaction has opposite delta_H


    result_1 = net.random_reaction_enthalpy(reaction_vector={"A": -2, "C": 1})
    assert np.allclose(result_1, 18.64658849823368)
    assert np.allclose(result_1,
                       net.get_species_enthalpy("C")
                       - 2 * net.get_species_enthalpy("A"))
    # ΔH = HC - 2 HA

    result_2 = net.random_reaction_enthalpy(reaction_vector={"C": -1, "A": 2})
    assert np.allclose(result_2, -result_1)     # The reverse reaction has opposite delta_H



def test_random_reaction_entropy():
    pass        #TODO



def test_random_reaction_entropy_single_reaction():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=1492042)

    with pytest.raises(Exception):
        net.random_reaction_entropy_single_reaction("Unknown_rxn_type")

    assert np.allclose(net.random_reaction_entropy_single_reaction("ReactionDecomposition"), 33.72761872021661)
    assert np.allclose(net.random_reaction_entropy_single_reaction("ReactionSynthesis"), -36.99986904436495)

    entropy_list = [net.random_reaction_entropy_single_reaction("ReactionDecomposition") for i in range(100)]
    assert np.allclose(np.mean(entropy_list), 38.876713159925636)       # This will approach 40
    assert np.allclose(np.std(entropy_list), 19.606579641379344)        # This will approach 20
    assert min(entropy_list) >= 0
    assert max(entropy_list) <= 100

    entropy_list = [net.random_reaction_entropy_single_reaction("ReactionSynthesis") for i in range(100)]
    assert np.allclose(np.mean(entropy_list), -39.72751726151384)       # This will approach -40
    assert np.allclose(np.std(entropy_list), 18.754802472647917)        # This will approach 20
    assert min(entropy_list) >= -100
    assert max(entropy_list) <= 0



def test_sample_forward_rate_constant_from_delta_gibbs():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, temp=300, seed=1892842)

    # The following variables are used to predict the results of the statistical sampling
    assert net.temp == 300
    F = net.kB_over_h * net.temp * 1
    C = math.log(F)
    assert math.isclose(C, 29.463760285159093)
    alpha=0.5   # Value used for sample_forward_activation_gibbs_energy_BEP()
    beta=70.    # Value used for sample_forward_activation_gibbs_energy_BEP()
    RT = ThermoDynamics.R * net.temp
    assert math.isclose(RT, 2.494338785445972)
    expected_SD_of_logs = net.sigma_BEP / RT
    #print("expected_SD_of_logs: ", expected_SD_of_logs)

    # In the following scenario, the forward activation energy ~ N(50, 5^2)
    #   as shown in test_sample_forward_activation_gibbs_energy_BEP()
    #   Also, the k_diffusion_limit isn't applicable
    delta_G = -40   # kJ/mol
    samples = []
    log_samples = []
    for _ in range(200):
        kF = net.sample_forward_rate_constant_from_delta_gibbs(delta_G)
        samples.append(kF)
        log_samples.append(math.log(kF))

    #print("delta_G: ", delta_G)

    expected_mean_of_logs = C - (alpha * delta_G + beta) / RT
    expected_median_of_samples = F * math.exp(-(alpha * delta_G + beta) / RT)
    #print("expected_mean_of_logs: ", expected_mean_of_logs)
    #print("expected median of samples: ", expected_median_of_samples)

    #print("MEAN of rate-constant samples: ", np.mean(samples))
    assert math.isclose(np.mean(samples), 61202.31395971857)

    #print("MEDIAN of rate-constant samples: ", np.median(samples))
    assert math.isclose(np.median(samples), 12124.209523114856)
    assert math.isclose(expected_median_of_samples, 12312.469127155957)

    #print("STD DEV of rate-constant samples: ", np.std(samples))
    assert math.isclose(np.std(samples), 163647.55713183244)

    #print("MEAN of NATURAL LOG samples: ", np.mean(log_samples))
    assert math.isclose(np.mean(log_samples), 9.40148571925807)
    assert math.isclose(expected_mean_of_logs, 9.418367778038089)

    #print("STD DEV of NATURAL LOG samples: ", np.std(log_samples))
    assert math.isclose(np.std(log_samples), 1.9490556161092185)
    assert math.isclose(expected_SD_of_logs, 2.0045392507121007)


    # In the following scenario, the forward activation energy ~ N(70, 5^2)
    delta_G = 10   # kJ/mol
    samples = []
    log_samples = []
    for i in range(200):
        kF = net.sample_forward_rate_constant_from_delta_gibbs(delta_G)
        samples.append(kF)
        log_samples.append(math.log(kF))

    expected_mean_of_logs = C - (alpha * delta_G + beta) / RT
    expected_median_of_samples = F * math.exp(-(alpha * delta_G + beta) / RT)
    #print("expected_mean_of_logs: ", expected_mean_of_logs)
    #print("expected median of samples: ", expected_median_of_samples)

    #print("MEAN of rate-constant samples: ", np.mean(samples))
    assert math.isclose(np.mean(samples), 2.781075328962337)

    #print("MEDIAN of rate-constant samples: ", np.median(samples))
    assert math.isclose(np.median(samples), 0.6605902686082537)
    assert math.isclose(expected_median_of_samples, 0.5464412521361471)

    #print("STD DEV of rate-constant samples: ", np.std(samples))
    assert math.isclose(np.std(samples), 6.453436015796135)

    #print("MEAN of NATURAL LOG samples: ", np.mean(log_samples))
    assert math.isclose(np.mean(log_samples), -0.5303373792011049)
    assert math.isclose(expected_mean_of_logs, -0.604328475522415)

    #print("STD DEV of NATURAL LOG samples: ", np.std(log_samples))
    assert math.isclose(np.std(log_samples), 1.9180559948866813)
    assert math.isclose(expected_SD_of_logs, 2.0045392507121007)



def test_rate_constant_from_activation_gibbs_energyy():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=123)

    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=50, temp=300), 12312.469127155957)
    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=60, temp=300), 223.472703949188)

    # At T=300 K, every additional 5.7434 kJ/mol of activation free energy leads to a x10 decrease in the rate constant
    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=65.743427304, temp=300), 22.3472703949188)

    result = net.rate_constant_from_activation_gibbs_energy(activation_delta_G=70, temp=300)
    assert math.isclose(result, 4.056054792471754)
    # Let's increase the above ΔG‡ by some δ = 3.
    # We expect the ratio = k(ΔG‡ + δ) / k(ΔG‡) to decrease by a factor = exp(δ / R T)
    result_2 = net.rate_constant_from_activation_gibbs_energy(activation_delta_G=70+3, temp=300)
    ratio = result_2 / result       # 0.30037501036241077
    decrease_factor =  math.exp(3 / 2.494338785445972)   # at 300 K,  R T = 2.494 kJ mol−1
    assert math.isclose(ratio, 1./decrease_factor)

    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=75, temp=300), 0.5464412521361471)
    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=80, temp=300), 0.07361785215286852)
    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=90, temp=300), 0.0013361723233277472)
    assert np.allclose(net.rate_constant_from_activation_gibbs_energy(activation_delta_G=100, temp=300), 2.4251678436906198e-05)



def clipped_normal_moments(mu: float, sigma: float, lower_bound: float) -> tuple:
    """
    HELPER FUNCTION.

    Calculate the theoretical mean and standard deviation of
    a clipped (or censored) normal distribution
    Y = max(X, lower_bound),
    where X ~ Normal(mu, sigma^2).

    Note: values below the lower bound are all replaced by the bound itself.

    :return:    The pair (mean, standard deviation)
    """
    a = (lower_bound - mu) / sigma

    # Standard normal PDF and upper-tail probability
    phi = math.exp(-0.5 * a**2) / math.sqrt(2 * math.pi)
    Q = 0.5 * math.erfc(a / math.sqrt(2))

    # Moments of the excess above the lower bound
    mean_excess = sigma * (phi - a * Q)
    second_moment_excess = sigma**2 * ((1 + a**2) * Q - a * phi)

    mean = lower_bound + mean_excess
    variance = second_moment_excess - mean_excess**2

    return mean, math.sqrt(max(variance, 0.0))


def test_sample_forward_activation_gibbs_energy_BEP():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=5447061)

    # NON-STOCHASTIC SCENARIOS:  sigma_BEP = 0
    # As delta_G decreases, so does the resulting forward activation Gibbs energy
    result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=40, alpha=0.5, beta=70., sigma_BEP=0)
    assert math.isclose(result, 90)

    result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=20, alpha=0.5, beta=70., sigma_BEP=0)
    assert math.isclose(result, 80)

    result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=0, alpha=0.5, beta=70., sigma_BEP=0)
    assert math.isclose(result, 70)

    result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=-60, alpha=0.5, beta=70., sigma_BEP=0)
    assert math.isclose(result, 40)

    result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=-140, alpha=0.5, beta=70., sigma_BEP=0)
    assert math.isclose(result, 20)    # Never goes below δF

    result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=-200, alpha=0.5, beta=70., sigma_BEP=0)
    assert math.isclose(result, 20)     # Never goes below δF


    # STOCHASTIC SCENARIOS:  sigma_BEP > 0
    result =net.sample_forward_activation_gibbs_energy_BEP(delta_G=40, alpha=0.5, beta=70., sigma_BEP=12)
    assert math.isclose(result, 106.95363768564654)

    for _ in range(20):
        # The generated values, no matter what delta_G is, are always >= 0 and >= delta_G
        # even for large deviations in the stochastic component
        delta_G = net.rng.normal(loc=0, scale=120)
        result = net.sample_forward_activation_gibbs_energy_BEP(delta_G=delta_G, alpha=0.5, beta=70., sigma_BEP=20)
        assert result >= 0
        assert result >= delta_G


    # In this scenario, clipping of the normal distribution is virtually nonexistent
    delta_G = -40   # kJ/mol
    samples = []
    for _ in range(200):
        forward_activation_gibbs_energy \
            = net.sample_forward_activation_gibbs_energy_BEP(delta_G=delta_G, alpha=0.5, beta=70.,
                                                             sigma_BEP=5)
        samples.append(forward_activation_gibbs_energy)

    #print("MEAN of samples: ", np.mean(samples))    # approaches: 0.5 * (-40) + 70 = 50
    #print("STD DEV of samples: ", np.std(samples))  # approaches: 5
    assert math.isclose(np.mean(samples), 49.61507214604135)
    assert math.isclose(np.std(samples), 5.0522742961708)


    # In this scenario, clipping of the normal distribution is virtually nonexistent
    delta_G = 10   # kJ/mol
    samples = []
    for _ in range(200):
        forward_activation_gibbs_energy \
            = net.sample_forward_activation_gibbs_energy_BEP(delta_G=delta_G, alpha=0.5, beta=70.,
                                                             sigma_BEP=5)
        samples.append(forward_activation_gibbs_energy)

    #print("MEAN of samples: ", np.mean(samples))        # approaches: 0.5 * (10) + 70 = 75
    #print("STD DEV of samples: ", np.std(samples))      # approaches: 5
    assert math.isclose(np.mean(samples), 74.66395543434598)
    assert math.isclose(np.std(samples), 5.104981509763143)


    # This scenario will trigger a lot of negative values clipped to δF (20 by default)
    delta_G = -100   # kJ/mol
    samples = []
    for _ in range(150):
        forward_activation_gibbs_energy \
            = net.sample_forward_activation_gibbs_energy_BEP(delta_G=delta_G, alpha=0.5, beta=70.,
                                                             sigma_BEP=5, min_activation_gibbs_energy=20)
        samples.append(forward_activation_gibbs_energy)

    #print(samples)

    #print("MEAN of samples: ", np.mean(samples))   # In the absence of clipping, it'd approach
                                                    # 0.5*(-100) + 70 = 20  -> Exactly half of the raw normal distribution is clipped!
    #print("STD DEV of samples: ", np.std(samples))  # In the absence of clipping, it'd approach 5

    # The following values are based on a clipped (or censored) normal distribution
    expected_mean, expected_sd = clipped_normal_moments(mu=20, sigma=5, lower_bound=20)
    #print(expected_mean, expected_sd)   # (21.994711402007162 2.919096850517745)
    assert math.isclose(np.mean(samples),  21.992739507480863)
    assert math.isclose(np.std(samples),    3.0896021870802852)



def test_forward_activation_gibbs_energy_normal():
    net = RandomReactionNetwork(n_species=3, n_rxns=0, seed=9538625)

    assert np.allclose(net.sample_forward_activation_gibbs_energy_normal(delta_G=40), 69.40655722019214)

    assert np.allclose(net.sample_forward_activation_gibbs_energy_normal(delta_G=20), 71.37605795182265)

    assert np.allclose(net.sample_forward_activation_gibbs_energy_normal(delta_G=0), 77.09026832411178)

    assert np.allclose(net.sample_forward_activation_gibbs_energy_normal(delta_G=-20), 71.46432473759808)

    assert np.allclose(net.sample_forward_activation_gibbs_energy_normal(delta_G=-40), 74.86038387981017)

    for _ in range(20):
         delta_G = net.rng.normal(loc=0, scale=100)
         result = net.sample_forward_activation_gibbs_energy_normal(delta_G=delta_G)
         assert result >= 0
         assert result >= delta_G
