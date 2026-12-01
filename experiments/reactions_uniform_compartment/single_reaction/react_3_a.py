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
# ## Reversible Synthesis elementary reaction `A + B <-> C`
# #### taken to equilibrium.
# #### Exploration of debugging and diagnostics options

# %% [markdown]
# ### TAGS :  "uniform compartment", "under-the-hood"

# %%
LAST_REVISED = "Nov. 30, 2026"
LIFE123_VERSION = "1.0.0rc9"     # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path

import ipynbname
from IPython.display import IFrame

from life123 import check_version, ReactionSimulator

# %%
check_version(LIFE123_VERSION)

# %%
# Initialize the HTML logging (for the graphics)
log_file = ipynbname.name() + ".log.htm"    # Use the notebook base filename for the log file
                                            # IN CASE OF PROBLEMS, set manually to any desired name
log_file

# %%

# %%

# %% [markdown]
# # Initialize the System
# Specify the chemicals, the reactions, and the initial concentrations

# %%
# Instantiate the simulator
rs = ReactionSimulator(preset="fast", enable_diagnostics=True)

# %%
# Elementary reaction A + B <-> C
rs.add_reaction(reactants=["A" , "B"], products="C", kinetic_parameters={"kF": 5., "kR": 2.})

# Set the initial concentrations of all the species
rs.set_conc({"A": 10., "B": 50., "C": 20.})

rs.describe_state()

# %%
rs.get_history()

# %%
rs.describe_reactions()

# %%
# Send a plot of the network of reactions to the HTML log file
rs.plot_reaction_network(log_file=log_file)

# %%
IFrame(log_file, width=900, height=650)         # You may also open the above log file in a browser

# %%

# %%

# %% [markdown]
# ### Sneak preview of eventual equilibrum:
# we can preview the final equilibrium concentrations without actually running the simulation

# %%
rs.find_equilibrium_conc(rxn_index=0)    # This is an EXACT solution

# %% [markdown]
# The reaction will proceed forward, with `A` and `B` being consumed, and `C` being produced

# %%

# %%

# %% [markdown]
# # Run the reaction

# %%
rs.single_compartment_react(initial_step=0.004, duration=0.06,
                            variable_steps=True)

# %%
rs.get_history()

# %% [markdown]
# ## Note: `A` (now largely depleted) is the limiting reagent

# %%
rs.get_diagnostics().conc_data.explain_time_advance()

# %% [markdown]
# ### Notice how the reaction proceeds in smaller steps in the early times, when the concentrations are changing much more rapidly.
# #### The argument argument _variable_steps=True_ (which is the default) dynamically adjusts the initial_step (which is initially found to be too large, leading to some backtracking)

# %%
rs.plot_step_sizes(show_intervals=True)

# %% [markdown]
# ## Plots changes of concentration with time

# %%
rs.plot_history(show_intervals=True)

# %% [markdown]
# ### Check the final equilibrium

# %%
# Verify that the reaction has reached equilibrium
rs.is_in_equilibrium()

# %% [markdown]
# Compare with the values we saw earlier for the exact solution of the equilibrium values:   
# {'A': 0.2948774087575341, 'B': 40.294877408757536, 'C': 29.705122591242464}  
#
# It's instructive to compare the exact values with the last few points from the simulation:  

# %%
rs.get_history(tail=3)

# %% [markdown]
# The 2nd-to-last simulation point, rather than the last one, is actually closer to the exact equilibrium values.  
# That's because by that time the variable steps are getting so large that they introduce some error.  
# If we were to run the simulation longer (not shown), we'd see the variable steps continuing to grow, and then suddenly being reduced;  
# then continued cycles of growth and reduction ("hitting the brakes whenever getting too fast")

# %%

# %%

# %% [markdown]
# # _Everthing below is just for diagnostic insight_ 
# ## _into the adaptive variable time steps_   
# This information is available because we used the `enable_diagnostics=True` flag when instantiating the simulation

# %%
rs.get_diagnostics().step_decision_data.get_decisions_data()   # diagnostic data about concentration changes at every step - EVEN aborted ones

# %%
rs.get_diagnostics().rxn_data.get_rxn_data(rxn_index=0)   # diagnostic run data of the requested SINGLE reaction

# %%
rs.get_diagnostics().conc_data.get_diagnostic_conc_data()   
# Diagnostic concentration data saved during the run, regardless of how much history we requested to save

# %%
