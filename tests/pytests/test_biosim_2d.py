import pytest
import numpy as np
from life123.bio_sim_2d import BioSim2D
from life123.reaction_registry import ReactionRegistry
from life123.reaction_simulator import ReactionSimulator
from life123.species_registry import SpeciesRegistry



#########   TESTS OF INITIALIZATION, SETTING AND VIEWING    #########

def test_constructor():
    with pytest.raises(Exception):
        BioSim2D()                  # Missing required arguments

    with pytest.raises(Exception):
        BioSim2D(x_bins=666, y_bins=3.14)        # Wrong data type

    with pytest.raises(Exception):
        BioSim2D(x_bins=0, y_bins=4)      # Must be at least 1 in each dimension

    with pytest.raises(Exception):
        BioSim2D(x_bins=4, y_bins=0)      # Must be at least 1 in each dimension

    with pytest.raises(Exception):
        BioSim2D(x_bins=3, y_bins=5)      # At least one more arg is needed


    chem_data = SpeciesRegistry(ids="A")
    bio = BioSim2D(x_bins=3, y_bins=5, species_registry=chem_data)
    #bio.describe_state()
    assert bio.n_bins_x == 3
    assert bio.n_bins_y == 5
    assert bio.n_species == 1
    assert bio.species_data == chem_data
    assert bio.index_species.index_to_species == ['A']
    assert bio.index_species.species_to_index == {'A': 0}
    expected = np.zeros((1, 3, 5), dtype=float)
    assert np.allclose(bio.system_state, expected)


    # New test
    chem_data = SpeciesRegistry(ids=["A", "B", "C", "D"])
    bio = BioSim2D(x_bins=3, y_bins=5, species_registry=chem_data)
    #bio.describe_state()
    assert bio.n_bins_x == 3
    assert bio.n_bins_y == 5
    assert bio.n_species == 4
    assert bio.species_data == chem_data
    assert bio.index_species.index_to_species == ['A', 'B', 'C', 'D']
    assert bio.index_species.species_to_index == {'A': 0, 'B': 1, 'C': 2, 'D': 3}
    expected = np.zeros((4, 3, 5), dtype=float)
    assert np.allclose(bio.system_state, expected)
    assert type(bio.reaction_registry) == ReactionRegistry
    assert type(bio.reaction_simulator) == ReactionSimulator


    # New test
    rxn = ReactionSimulator()
    with pytest.raises(Exception):
        BioSim2D(x_bins=4, y_bins=2, reaction_registry=rxn)    # No chemicals yet registered


    # New test
    rxn = ReactionSimulator(species_ids=["A", "B", "C"])
    bio = BioSim2D(x_bins=4, y_bins=2, reaction_registry=rxn)
    #bio.describe_state()
    assert bio.n_bins_x == 4
    assert bio.n_bins_y == 2
    assert bio.n_species == 3
    assert bio.index_species.index_to_species == ['A', 'B', 'C']
    assert bio.index_species.species_to_index == {'A': 0, 'B': 1, 'C': 2}
    expected = np.zeros((3, 4, 2), dtype=float)
    assert np.allclose(bio.system_state, expected)
    assert type(bio.reaction_registry) == ReactionRegistry
    assert type(bio.reaction_simulator) == ReactionSimulator
    assert type(bio.species_data) == SpeciesRegistry



def test_system_size():
    bio = BioSim2D(x_bins=3, y_bins=5, species_registry=SpeciesRegistry(ids="A"))
    assert bio.system_size() == (3,5)

    bio = BioSim2D(x_bins=9, y_bins=9, species_registry=SpeciesRegistry(ids=["A", "B"]))
    assert bio.system_size() == (9,9)



def test_set_bin_conc():
    chem_data = SpeciesRegistry(ids=["A", "B"])
    bio = BioSim2D(x_bins=3, y_bins=4, species_registry=chem_data)

    bio.set_bin_conc(bin_address=(0,2), chem_label="A", conc=0.2)
    #bio.describe_state()

    expected_0 = np.array([
                            [0.,  0.,  0.2, 0.],
                            [0. , 0.,  0. , 0.],
                            [0. , 0.,  0. , 0.]
                           ])

    expected_1 = np.zeros((3, 4), dtype=float)

    assert np.allclose(bio.system_state[0], expected_0)
    assert np.allclose(bio.system_state[1], expected_1)


    bio.set_bin_conc(bin_address=(2,3), chem_label="B", conc=1.23)
    #bio.describe_state()

    expected_1 = np.array([
        [0.,  0.,  0. , 0.],
        [0. , 0.,  0. , 0.],
        [0. , 0.,  0. , 1.23]
    ])
    assert np.allclose(bio.system_state[0], expected_0)
    assert np.allclose(bio.system_state[1], expected_1)



def test_set_bin_conc_all_species():
    chem_data = SpeciesRegistry(ids=["A", "B"])
    bio = BioSim2D(x_bins=3, y_bins=4, species_registry=chem_data)

    bio.set_bin_conc_all_species(bin_address=(0,2), conc_list=[0.02, 1.02])
    #bio.describe_state()

    expected_0 = np.array([
        [0.,  0.,  0.02, 0.],
        [0. , 0.,  0.  , 0.],
        [0. , 0.,  0.  , 0.]
    ])

    expected_1 = np.array([
        [0.,  0.,  1.02, 0.],
        [0. , 0.,  0.  , 0.],
        [0. , 0.,  0.  , 0.]
    ])

    assert np.allclose(bio.system_state[0], expected_0)
    assert np.allclose(bio.system_state[1], expected_1)



def test_set_species_conc():
    chem_data = SpeciesRegistry(ids=["A"])
    bio = BioSim2D(x_bins=2, y_bins=3, species_registry=chem_data)   # 2 rows and 3 columns
    conc_matrix = [[50, 80, 20], [10, 60, 0]]

    bio.set_species_conc(conc_data=conc_matrix, species_index=0)
    #bio.describe_state()
    assert np.allclose(bio.lookup_species(species_name="A") , conc_matrix)

    bio.set_species_conc(conc_data=conc_matrix, species_name="A")
    assert np.allclose(bio.lookup_species(species_index=0) , conc_matrix)

    bio.set_species_conc(conc_data=((50, 80, 20), (10, 60, 0)), species_name="A")      # Tuple instead of list
    assert np.allclose(bio.lookup_species(species_index=0) , conc_matrix)

    bio.set_species_conc(conc_data=np.array(conc_matrix), species_name="A")
    assert np.allclose(bio.lookup_species(species_index=0) , conc_matrix)

    with pytest.raises(Exception):
        bio.set_species_conc(conc_data=conc_matrix)    # Missing chemical species
        bio.set_species_conc(conc_data="Do I look like a list??", species_name="A")
        bio.set_species_conc(conc_data=[1., 2., 3.], species_name="A")                  # Not a matrix
        bio.set_species_conc(conc_data=[[1., 2., 3.]], species_name="A")                # Wrong number of rows
        bio.set_species_conc(conc_data=[[1., 2.], [3., 4.]], species_name="A")          # Wrong number of columns
        bio.set_species_conc(conc_data=[[50, -80, 20], [10, 60, 0]], species_name="A")  # Negative concentrations
        bio.set_species_conc(conc_data=np.array([[50, 80, 20], [10, 60, -0.01]]), species_name="A")  # Negative concentrations




#########################################################################
#                                                                       #
#                               DIFFUSION                               #
#                                                                       #
#########################################################################

# Done in separate file "test_biosim_2d_diffusion.py"




#########################################################################
#                                                                       #
#                               REACTIONS                               #
#                                                                       #
#########################################################################

def test_react():
    chem_data = SpeciesRegistry(ids=["A", "B"])

    bio = BioSim2D(x_bins=3, y_bins=4, species_registry=chem_data)

    # Reaction A <-> B , with mass-action kinetics
    bio.reaction_registry.add_reaction(reactants=["A"], products=["B"],
                                       reaction_model="mass action", kinetic_parameters={"kF": 3., "kR": 2.})

    bio.set_bin_conc_all_species(bin_address=(0,0), conc_list=[10.,50.])
    bio.set_bin_conc_all_species(bin_address=(0,1), conc_list=[20.,35.])
    bio.set_bin_conc_all_species(bin_address=(2,3), conc_list=[5.,100.])
    #bio.describe_state()

    bio.react(time_step=0.1, n_steps=1)
    #bio.describe_state()

    assert np.allclose(bio.system_state[0], [[17., 21., 0., 0.] , [0., 0., 0., 0.] , [0., 0., 0., 23.5]])
    assert np.allclose(bio.system_state[1], [[43., 34., 0., 0.] , [0., 0., 0., 0.] , [0., 0., 0., 81.5]])

    # Continue to equilibrium
    bio.react(time_step=0.1, n_steps=20)
    #bio.describe_state()

    assert np.allclose(bio.system_state[1, 0, 0] / bio.system_state[0, 0, 0], 1.5)  # From the ration forward/back reaction rates
    assert np.allclose(bio.system_state[1, 0, 1] / bio.system_state[0, 0, 1], 1.5)
    assert np.allclose(bio.system_state[1, 2, 3] / bio.system_state[0, 2, 3], 1.5)



def test_reaction_step():
    species_registry = SpeciesRegistry(ids=["A", "B"])

    bio = BioSim2D(x_bins=3, y_bins=4, species_registry=species_registry)

    assert type(bio.get_reactions()) is ReactionRegistry
    assert bio.get_reactions().number_of_reactions() == 0

    # Reaction A <-> B , with mass-action kinetics
    bio.reaction_registry.add_reaction(reactants="A", products="B",
                                       reaction_model="mass action",
                                       kinetic_parameters={"kF": 3., "kR": 2.})
    assert bio.get_reactions().number_of_reactions() == 1
    #print("ReactionRegistry version: ", bio.reactions.version)
    #print(bio.reaction_dynamics.reaction_simulator.reaction_registry)
    print(bio.reaction_simulator.species_index_map)

    bio.set_bin_conc_all_species(bin_address=(0,0), conc_list=[10.,50.])
    bio.set_bin_conc_all_species(bin_address=(0,1), conc_list=[20.,35.])
    bio.set_bin_conc_all_species(bin_address=(2,3), conc_list=[5.,100.])


    bio.reaction_step(delta_time=0.1)
    #print("bio.delta_reactions:\n", bio.delta_reactions)

    assert np.allclose(bio.delta_reactions[0], [[ 7., 1., 0., 0.] , [ 0., 0., 0., 0.] , [ 0., 0., 0., 18.5]])
    assert np.allclose(bio.delta_reactions[1], [[-7., -1., 0., 0.] , [ 0., 0., 0., 0.] , [ 0., 0., 0., -18.5]])

    #bio.system += bio.delta_reactions       # Matrix operation to update all the concentrations
    #bio.system_time += 0.1

    #bio.describe_state()

    #conc_dict = {0: 5., 1: 100.}
    #result = chem_data.compute_all_rate_deltas(conc_dict=conc_dict, delta_time=0.1)
    #print(result)
