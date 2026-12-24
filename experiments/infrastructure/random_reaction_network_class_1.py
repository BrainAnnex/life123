# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.15.2
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
# ## Class `RandomReactionNetwork` :
#   
# #### 1) **thermodynamically possible**   
# #### 2) **consistent atom accounting**  
# #### 3) **biologically plausible**
#
# #### Exploration of the data structure, and under-the-hood operations.  
#
# Note: to see this module in action in simulations, go to experiments such as  `reactions_uniform_compartment/random_netoworks_1`

# %% [markdown]
# ### TAGS :   "random networks", "infrastructure", "under-the-hood"

# %%
LAST_REVISED = "Dec. 13, 2026"
LIFE123_VERSION = "1.0.0rc9"         # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path

import ipynbname
import math
import numpy as np
from IPython.display import IFrame

from life123 import check_version, RandomReactionNetwork, SpeciesIndexMap

# %%
check_version(LIFE123_VERSION)    # To check compatibility

# %%
# Initialize the HTML logging (for the graphics)
log_file = ipynbname.name() + ".log.htm"    # Use the notebook base filename for the log file
                                            # IN CASE OF PROBLEMS, set manually to any desired name
log_file

# %%

# %%

# %% [markdown]
# ## Set up Random Network

# %%
net = RandomReactionNetwork(n_species=6, n_rxns=5, seed=47242315)

# %%
net.species_registry.get_all_species_ids()

# %% [markdown]
# #### The above species id's were auto-generated

# %%

# %%
rxns = net.get_reaction_data()          # Object of type "ReactionRegistry"

# %%
rxns.number_of_reactions()

# %%
rxns.describe_reactions(detail="minimal")

# %%
rxns.describe_reactions(detail="summary", use_labels=True)

# %% [markdown]
# ## NOTE ON UNITS: _delta_H_ and _delta_G_ are in **kJ/mol**  ;  _delta_S_ are in **J/(mol·K)**

# %%

# %%

# %% [markdown]
# ## Thermodynamic Consistency

# %% [markdown]
# #### Investigate the random values that were assigned to the reactions (in a manner to be consistent with thermodynamics, for example across groups of reactions):

# %%
H_list = [rxn.get_thermodynamics().delta_H
          for rxn in net.get_all_random_reactions()]    # rxn is an object of type "SimulationReaction"
H_list   # kJ/mol

# %%
S_list = [rxn.get_thermodynamics().delta_S
          for rxn in net.get_all_random_reactions()]    # rxn is an object of type "SimulationReaction"
S_list   # J/(mol·K)

# %%
G_list = [rxn.get_thermodynamics().delta_G
          for rxn in net.get_all_random_reactions()]    # rxn is an object of type "SimulationReaction"
G_list   # kJ/mol

# %%
# Verify that G_list can be derived as expected from H_list and S_list, at the given temp of 25 C
[H_list[i] - (25+273.15) * S_list[i] / 1000 for i in range(len(H_list))]

# %%

# %%
ents = net.standard_species_enthalpy
ents

# %%
# C <-> A + D
ents["A"] + ents["D"] - ents["C"]

# %%
# 2 C <-> D 
ents["D"] - 2 * ents["C"]

# %%
print(net.reaction_registry)

# %%

# %%
# Re-derive delta_H values, and compared them with the stored ones (from when the random network was created)
for rxn in net.reaction_registry.get_all_reactions():
    stoic = rxn.get_stoichiometry()
    print(stoic)
    print(rxn.get_thermodynamics())
    
    derived_delta_H = 0
    for sp, coeff in stoic.vector.items():
        print(f"{coeff} {sp}")
        delta_H_contribution = coeff * net.standard_species_enthalpy[sp]
        derived_delta_H += delta_H_contribution
        
    print("derived_delta_H: ", derived_delta_H)
    print("stored delta_H: ", rxn.get_thermodynamics().delta_H)
    discrepancy = derived_delta_H -  rxn.get_thermodynamics().delta_H
    print("*** -> DISCREPANCY: ", discrepancy)
    assert math.isclose(discrepancy, 0)
        
    print("---------------------------------------\n")

# %%

# %%

# %% [markdown]
# ### Let's repeat the above consistency check utilizing the **Stoichiometric Matrix**

# %%
rxns

# %%
rxns.describe_reactions(detail="minimal")

# %%
species_registry = rxns.get_species_registry()     # rxns is an object of type "ReactionRegistry"
species_registry

# %%
species_registry.as_dataframe()

# %%
ind_map = SpeciesIndexMap(species_registry=species_registry)  # This will assign a stable index to each species
ind_map

# %%
st_mat = rxns.get_stoichiometric_matrix(species_index_map=ind_map)
st_mat

# %% [markdown]
# #### The 6 rows correspond to, respectively, the species 'A', 'B', 'C', 'D', 'E', 'F' (in the order assigned by SpeciesIndexMap)  
# #### The 5 columns correspond to, respectively, the reaction in the order they were registered
# For example, the leftmost column represents the reaction `F + A <-> B`  (reactant coefficients are negative)

# %%
# The enthalpies that were randomly assigned to each species when the random nework was created
net.standard_species_enthalpy       

# %%
# Arrange the above values in the assigned species indexes
species_enthalpy_vector = ind_map.concentrations_to_array(conc=net.standard_species_enthalpy)
species_enthalpy_vector   # In the precise order 'A', 'B', 'C', 'D', 'E', 'F'

# %%
np.matmul(species_enthalpy_vector.T, st_mat)

# %%
H_list   # Delta_H array for each of the reactions, in their assigned order

# %%
np.matmul(species_enthalpy_vector.T, st_mat) - H_list

# %% [markdown]
# The all zeros indicate consisteny

# %%

# %%

# %% [markdown]
# ### Plot

# %%
# Send a plot of the network of reactions to the HTML log file
rxns.plot_reaction_network(log_file=log_file)

# %%
IFrame(log_file, width=1200, height=700)         # You may also open the above log file in a browser

# %%

# %% [markdown]
# ## => For a deeper under-the-hood view, see the unit tests in the repo:  `tests/pytests/test_random_reaction_network.py`

# %%
