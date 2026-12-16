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
# ### A MINIMALIST, "getting-started", demonstration of the unimolecular elementary reaction `A <-> B`,
# with 1st-order kinetics in both directions, taken to equilibrium.
#
# **"No frills!"**  Please see other experiments for advanced graphics, analysis, diagnostics, fine-tuning, etc.

# %% [markdown]
# ### TAGS :   "quick-start", "uniform compartment"

# %%
LAST_REVISED = "Dec. 13, 2026"
LIFE123_VERSION = "1.0.0rc9"     # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path

import life123

# %%
life123.check_version(LIFE123_VERSION)    # To check compatibility

# %%

# %% [markdown]
# ## Initialize the System

# %%
# Instantiate the simulator and specify the reaction and the chemicals
# Accepting the default:  method="forward_euler" [note: this default is likely to change in later versions.  
#                                 Many other options exist, such as "heun", "analytic", "RK45", "BDF", etc]
rs = life123.ReactionSimulator() 

# Elementary Reaction A <-> B
rs.add_reaction(reactants="A", products="B", kinetic_parameters={"kF": 3., "kR": 2.})

# Set the initial concentrations of all the species
rs.set_conc({"A": 80., "B": 10.})

rs.describe_reactions()

# %%
rs.get_species_registry().as_dataframe()   # Show all the species and their data

# %%

# %%

# %% [markdown]
# ## Run the reaction

# %%
rs.single_compartment_react(target_end_time=1.)   # Using defaults for all other parameters

# %%
rs.get_history()   # The system's history, saved during the run of single_compartment_react()

# %%

# %% [markdown]
# ## Plots changes of concentration with time  
# Notice that **adaptive variable time steps** were automatically taken

# %%
rs.plot_history(show_intervals=True)

# %%
# Verify that the reaction has reached equilibrium
rs.is_in_equilibrium()

# %%
