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
# ## Random Reaction Networks
#   
# #### 1) **thermodynamically possible**   
# #### 2) **atom-accounting consistent**  
# #### 3) **biologically plausible**

# %% [markdown]
# ### TAGS :   "uniform compartment"

# %%
LAST_REVISED = "Dec. 4, 2026"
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
import numpy as np
from IPython.display import IFrame

from life123 import check_version, RandomReactionNetwork, ReactionSimulator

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

# %%
# Send a plot of the network of reactions to the HTML log file
rxns.plot_reaction_network(log_file=log_file)

# %%
IFrame(log_file, width=1200, height=700)         # You may also open the above log file in a browser

# %%

# %%

# %% [markdown]
# # Run a simulation with various method/approaches
# #### Always with same initial condition:

# %%
init_conc = [.031, 0.004, 0.018, 0.082, 0.008, 0.018]

# %%

# %%

# %% [markdown]
# # Reaction-wise analytic solution, with variable steps

# %%

# %% [markdown]
# # Forward Euler

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="forward_euler", history_frequency=100, preset="mid")   # `preset` is to guide the adaptive variable steps   analytic
sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.describe_state()

# %%
sim.system.get_conc_as_dict()

# %%
sim.system.get_system_conc()

# %%

# %%
sim.describe_reactions()

# %%

# %%
sim.single_compartment_react(target_end_time=1.5e-6, variable_steps=True, initial_step=1e-10)

# %%
sim.conc_history.capture_frequency

# %%
#sim.single_compartment_react(target_end_time=0.04, variable_steps=True)
# Using defaults for all other parameters, including in particular the initial step

# %%
sim.plot_history(show_intervals=True)

# %% [markdown]
# # Heun

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="heun", history_frequency=100, preset="mid")   # `preset` is to guide the adaptive variable steps   analytic
sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1.5e-6, variable_steps=True, initial_step=1e-10)

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %%

# %% [markdown]
# # Heun - DETAIL

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="heun", history_frequency=1, preset="slow")   # `preset` is to guide the adaptive variable steps   analytic
sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1e-8, variable_steps=True, initial_step=1e-10)

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %%

# %% [markdown]
# # Analytic

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="analytic", history_frequency=2, preset="mid") 

sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1.5e-6, variable_steps=True, initial_step=1e-10)

# %% [markdown]
# ## Note: only about 1/35 of the steps taken with Forward Euler or Heun !

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %%
0/0

# %%
sim.species_index_map.index_to_species

# %%
st_mat = sim.get_stoichiometric_matrix()
st_mat

# %% [markdown]
# #### The 4 rows correspond, respectively, to the species 'A', 'B', 'C', 'D'  
# For example, the leftmost column represents the reaction `C -> A + D`  (reactant coefficients are negative)

# %%
net.standard_species_enthalpy

# %%
species_enthalpy_vector = sim.species_index_map.concentrations_to_array(conc=net.standard_species_enthalpy)
species_enthalpy_vector

# %%
np.matmul(species_enthalpy_vector.T, st_mat)

# %%
np.matmul(species_enthalpy_vector.T, st_mat) - H_list

# %%

# %%

# %% [markdown]
# # From now on, only use FIXED steps : repeat the previous computation with various approaches/methods

# %%

# %% [markdown]
# ## Reaction-wise analytic solution, with fixed steps

# %%
sim_analytic = ReactionSimulator(reaction_registry=rxns, method="analytic", initial_state=init_conc)

# %%
sim_analytic.single_compartment_react(initial_step=0.00002, target_end_time=0.04, variable_steps=False)

# %%
sim_analytic.plot_history(show_intervals=True)

# %%

# %%

# %% [markdown]
# ## "Forward Euler" method, with fixed steps

# %%
sim_euler = ReactionSimulator(reaction_registry=rxns, method="forward_euler", initial_state=init_conc)

# %%
sim_euler.single_compartment_react(initial_step=0.00002, target_end_time=0.04, variable_steps=False)

# %%
sim_euler.plot_history(show_intervals=True)

# %%

# %%

# %% [markdown]
# ## "Heun" method, with fixed steps

# %%
sim_heun = ReactionSimulator(reaction_registry=rxns, method="heun", initial_state=init_conc)

# %%
sim_heun.single_compartment_react(initial_step=0.00002, target_end_time=0.04, variable_steps=False)

# %%
sim_heun.plot_history(show_intervals=True)

# %%
