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
# ## Dynamic Simulations of Random Reaction Networks:
#   
# #### 1) **thermodynamically possible**   
# #### 2) **consistent atom accounting**  
# #### 3) **biologically plausible**
#
# ### Different ODE solvers are employed - and qualitatively compared - in repeated runs.
#
# Note: for more information on the data structure and inner workings of random networks, see the experiment `infrastructure/random_reaction_network_class_1`

# %% [markdown]
# ### TAGS :  "random networks", "uniform compartment", "quick-start"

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
# # METHOD 1 : Forward Euler

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="forward_euler", 
                        history_frequency=100, preset="mid")   # `preset` is to guide the adaptive variable steps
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
sim.species_index_map.index_to_species   # This is the species ordering that is used to represent the system state

# %%
sim.get_stoichiometric_matrix()

# %% [markdown]
# #### The 6 rows correspond to, respectively, the species 'A', 'B', 'C', 'D', 'E', 'F' (in the order assigned by SpeciesIndexMap)  
# #### The 5 columns correspond to, respectively, the reaction in the order they were registered
# For example, the leftmost column represents the reaction `F + A <-> B`  (reactant coefficients are negative)

# %%

# %%
sim.describe_reactions()

# %%

# %%
sim.single_compartment_react(target_end_time=1.5e-6, variable_steps=True, first_step=1e-10)

# %%
sim.conc_history.capture_frequency      # Only 1 simulation data point out of every 100 was saved in the history

# %%
sim.plot_history(show_intervals=True)

# %%

# %%

# %% [markdown]
# # METHOD 2 : Heun

# %% [markdown]
# *for more details about the data structure, see the earlier section about "Forward Euler"*

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="heun", 
                        history_frequency=100, preset="mid")   # `preset` is to guide the adaptive variable steps
sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1.5e-6, variable_steps=True, first_step=1e-10)

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %%

# %% [markdown]
# ## Heun - DETAIL (early times)
# We'll look more closely at the first 10 nanoseconds, a time frame roughly comparable to the half times of reactions 2, 3, and 4

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="heun", 
                        history_frequency=1, preset="slow")   # `preset` is to guide the adaptive variable steps
sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1e-8, variable_steps=True, first_step=1e-10)

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %%

# %%

# %% [markdown]
# # METHOD 3 : Analytic

# %% [markdown]
# Each reaction provides an exact solution during each time step;  
# the increments for all the reactions are then combined.  
#
# *For more details about the data structure, see the earlier section about "Forward Euler"*

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="analytic", 
                        history_frequency=1, preset="slow")  # `preset` is to guide the adaptive variable steps

sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1.5e-6, variable_steps=True, first_step=1e-10)

# %% [markdown]
# ## Note: considerable fewer steps than taken with `Forward Euler` or `Heun`, in spite of a more conservative preset for the variable steps !

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %% [markdown]
# ### Let's extend the reactions a little longer...

# %%
sim.single_compartment_react(target_end_time=8e-6, variable_steps=True)

# %%
sim.plot_history(show_intervals=True)

# %%

# %% [markdown]
# ## Longer Time Scales

# %% [markdown]
# From the last plot, it might look like all the concentrations are nicely equilibrated...  
# BUT let's look at the half-times of the reactions at the current concentrations (i.e. at the time we stopped the last simulation.)  
# Notice some much-larger **half-times** : a sign of a "stiff" system of ordinary differential equations.   
# In particular, let's visually investigate the the next time scale, namely the **1.184e-03 sec half-time** of reaction 1 : `2 F <-> C`  We'll advance our simulation until a bit past that time...

# %%
sim.describe_reactions()

# %%

# %%
sim.single_compartment_react(target_end_time=2e-4, variable_steps=False, n_steps=10)

# %%
sim.plot_history(show_intervals=True)

# %% [markdown]
# ### Notice how the reaction `2 F <-> C` (gray and green concentration trajectories) is manifesting itself at this time scale.  
# Let's advance even more...

# %%
sim.single_compartment_react(target_end_time=5e-3, variable_steps=False, n_steps=20)

# %%
sim.plot_history(show_intervals=True)

# %% [markdown]
# ### At this latest time scale, the reaction `2 F <-> C` appears to be equilibrating

# %%

# %%

# %% [markdown]
# # METHOD 4 : "DBF" (Stiff ODE solver)

# %% [markdown]
# Let's bring in a reaction solver that specializes in "stiff" systems of ordinary differential equations, well-suited for highly-variable time scales

# %%
sim = ReactionSimulator(reaction_registry=rxns, method="BDF", 
                        history_frequency=2) 
sim.set_system_state(init_conc)

# %%
sim.get_history()

# %%
sim.single_compartment_react(target_end_time=1e-8,
                             rtol=1e-5, atol=1e-7)

# %%
sim.conc_history.capture_frequency

# %%
sim.plot_history(show_intervals=True)

# %%
sim.single_compartment_react(target_end_time=1.5e-6,
                             rtol=1e-4)

# %%
sim.plot_history(show_intervals=True)

# %%
sim.single_compartment_react(target_end_time=2e-4, rtol=1e-4)

# %%
sim.plot_history(show_intervals=True)

# %%
sim.single_compartment_react(target_end_time=5e-3, rtol=1e-4)

# %%
sim.plot_history(show_intervals=True)

# %%
