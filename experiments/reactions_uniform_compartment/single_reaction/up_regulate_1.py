# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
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
# ## `A` up-regulates `B` , 
# ### by being *the limiting reagent* in the HYPOTHETICAL reaction `A + X <-> 2B`  with first-order kinetic in all species, where `X` is plentiful
#    
# If [A] is low, [B] remains low, too.  Then, if [A] goes high, then so does [B].  However, at that point, A can no longer bring B down to any substantial extent.
#
# This experiment also highlights how to use **custom** kinetic reaction models, since our hypothetical reaction doesn't follow mass-action kinetics.

# %%
LAST_REVISED = "Dec. 1, 2026"
LIFE123_VERSION = "1.0.0rc9"        # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path

from life123 import check_version, SpeciesRegistry, ReactionSimulator
from life123.kinetics.kinetic_models import Custom_Model

#from life123 import GraphicLog

# %%
check_version(LIFE123_VERSION)

# %%

# %% [markdown]
# ### Initialize the system

# %%
# Initialize the system
chem_data = SpeciesRegistry(ids=["A", "X", "B"], plot_color=['red', 'darkorange', 'green'])

# %%
rs = ReactionSimulator(species_registry=chem_data, preset="fast", 
                       enable_diagnostics=True)
# We'll use diagnostics to explain the adaptive steps taken during the simulation

# %%
# (HYPOTHETICAL!) Reaction A + X <-> 2B , with custom kinetics: 1st-order for all species
rs.add_reaction(reactants=["A" , "X"], products=[(2, "B")],
                reaction_model="custom",
                kinetic_parameters={"kF": 8., "kR": 2.,
                                    "rate_function": Custom_Model.kinetic_rate_first_order})

rs.describe_reactions()

# %% [markdown]
# ### Set the initial concentrations of all the chemicals

# %%
rs.set_conc(conc={"A": 5., "X": 100.})      # A is scarce, X is plentiful, B is absent
rs.describe_state()

# %% [markdown]
# ### Take the initial system to equilibrium

# %%
rs.single_compartment_react(initial_step=0.0005, duration=0.015)

# %%
rs.plot_history(show_intervals=True)

# %% [markdown]
# **A, as the scarse limiting reagent, stops the reaction.  
# As long as A is low, B also remains low.**

# %%
rs.get_history()

# %%
rs.get_diagnostics().conc_data.explain_time_advance()

# %%

# %%

# %% [markdown]
# # STEP 2. Now, let's suddenly increase [A]

# %%
rs.set_single_conc(species_id="A", conc=50.)
rs.describe_state()

# %%
rs.get_history(tail=5)

# %% [markdown]
# Notice the discontinuity in [A] in the last 2 rows

# %% [markdown]
# ### Again, take the system to equilibrium

# %%
rs.single_compartment_react(initial_step=0.0005, target_end_time=0.035)

# %%
rs.plot_history(show_intervals=True)

# %% [markdown]
# `A`, still the **limiting reagent**, is again eventually stopping the reaction...    
# The (transiently) high value of [A] led to a high value of [B]  
# Notice how the variable time steps automatically adapt.

# %%
#uc.get_history()

#uc.get_diagnostics().explain_time_advance()

# %%

# %%

# %% [markdown]
# # STEP 3.  Let's again suddenly increase [A]

# %%
rs.set_single_conc(species_id="A", conc=30.)
rs.describe_state()

# %%
rs.get_history(tail=5)

# %% [markdown]
# ### Yet again, take the system to equilibrium

# %%
rs.single_compartment_react(initial_step=0.0005, target_end_time=0.070)

# %%
rs.plot_history(show_intervals=True)

# %% [markdown]
# `A`, again the scarce limiting reagent, stops the reaction yet again.  
# And, again, the (transiently) high value of [A] up-regulated [B]
#
# Notes:   
# `A` can up-regulate `B`, but it cannot bring it down.  
# `X` will soon need to be replenished, if `A` is to continue being the limiting reagent.**

# %%
# Zoom in on the early part of the last plot
rs.plot_history(range_x=[0, 0.02])

# %%
# Look up the first intersection of the [A] and [B] curves
rs.curve_intersect("A", "B", t_start=0, t_end=0.01)

# %%
# The next intersection isn't particulary meaning; just an artifact of the sudden jump in [A]
rs.curve_intersect("A", "B", t_start=0.01, t_end=0.02)

# %%
# The final intersection
rs.curve_intersect("A", "B", t_start=0.016, t_end=0.02)

# %%
