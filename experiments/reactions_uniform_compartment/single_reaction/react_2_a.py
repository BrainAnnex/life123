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
# ## `A <-> B` elementary unimolecular reaction  
# with 1st-order kinetics in both directions, taken to equilibrium,
# using a simple, **coarse fixed-timestep simulation.**  
#
# In Part 2, below, we perform some analysis of the results: in particular, we examine the **reaction rates**. 
#
# (See also the experiment _"1D/reactions/reaction_1"_ for a multi-compartment version)  
#
# #### This experiment will get repeated in _"react_2_b"_ , with a more sophisticated approach, 
# #### involving adaptive variable time steps

# %% [markdown]
# ### TAGS :  "basic", "uniform compartment"

# %%
LAST_REVISED = "Dec. 21, 2026"
LIFE123_VERSION = "1.0.0rc9"        # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path   

import ipynbname
from IPython.display import IFrame

from life123 import check_version, ReactionSimulator, ThermoDynamics, PlotlyHelper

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
# # PART 1 - simulation of the reaction

# %%
# Instantiate the simulator and specify the reaction and initial concentrations
uc = ReactionSimulator()     # We call this "uc" because it's a "uniform compartment"

# Reaction A <-> B , with 1st-order kinetics in both directions
uc.add_reaction(reactants="A", products="B", kinetic_parameters={"kF": 3., "kR": 2.})

# Set initial concentrations of all the species
uc.set_conc({"A": 10., "B": 50.})

# %%
uc.describe_reactions()

# %%
# Send a plot of the network of reactions to the HTML log file
uc.plot_reaction_network(log_file=log_file)


# %%
IFrame(log_file, width=800, height=600)         # You may also open the above log file in a browser

# %%

# %%

# %%
uc.describe_state()

# %%
uc.get_history()

# %% [markdown]
# ### Test your intuition: 
# #### given that this reaction operates mostly in the forward direction (kF = 3 , kR = 2 , K_c = 1.5),
# #### do you think that A will be consumed and B will be produced??
# We can take a sneak preview at the final equilibrium concentrations without actually running the simulation:

# %%
uc.find_equilibrium_conc(rxn_index=0)    # This is an EXACT equilibrium solution, 
                                         # for 1 reaction (the only reaction)

# %% [markdown]
# That's consistent with the 3/2 ratio of forward/reverse rate constants (and the 1st order of the reaction)

# %% [markdown]
# #### Considering that our initial state is {"A": 10., "B": 50.}, the reaction will actually proceed IN REVERSE (decreasing product), because of the large initial concentration of `B`, relative to the small initial concentration of `A`
# More precisely, it's because the **reaction quotient Q**, at the current initial concentrations, is larger than our **equilibrium constant K_standard**, which is 1.5 :

# %%
ThermoDynamics.compute_reaction_quotient(reactant_data=["A"], product_data=["B"],
                                         conc={"A": 10., "B": 50.})

# %% [markdown]
# Now, let's see the reaction in action!

# %%

# %%

# %% [markdown]
# ### Run the reaction

# %%
# First step of reaction
uc.single_compartment_react(first_step=0.1, n_steps=1, variable_steps=False) # NOT using variable steps!

# %%
uc.get_history()

# %% [markdown]
# We can already see the reaction proceeding in reverse...

# %%
# Numerous more fixed steps
uc.single_compartment_react(first_step=0.1, n_steps=10, variable_steps=False)  # Again, FIXED steps used

# %%
uc.get_history()

# %% [markdown]
# ## NOTE: for demonstration purposes, we're using FIXED time steps...  
# ## Typically, one would use the option for adaptive variable time steps (see experiment `react_2_b`)

# %% [markdown]
# ### Check the final equilibrium

# %%
uc.system.get_conc_as_dict()   # The current concentrations, in the order the chemicals were added 

# %% [markdown]
# That's very close to the values we previewed earlier:  {'A': 24.0, 'B': 36.0}
#

# %%
# Verify that the reaction has reached equilibrium
uc.is_in_equilibrium()

# %% [markdown]
# ### As noted earlier, because of the high initial concentration of `B` relative to `A`, the overall reaction has proceeded IN REVERSE

# %% [markdown]
# ## Plots of changes of concentration with time

# %%
uc.plot_history(colors=['darkturquoise', 'green'], show_intervals=True)

# %% [markdown]
# ### Note the raggedness of the left-side (early times) of the curves.  
# ### In experiment `react_2_b` this simulation gets repeated with an _adaptive variable time resolution_ that takes smaller steps at the beginning, when the reaction is proceeding faster   
# #### By contrast, here we used _FIXED_ time steps (shown in dashed lines), which generally gives poor results, unless taking a very large number of very small steps!  In particular, the early steps we took were too large, and the later steps were unnecessarily small

# %%

# %%

# %% [markdown]
# # PART 2 - Now investigate A_dot, i.e. d[A]/dt

# %% [markdown]
# There's no need to compute this; it is automatically saved during the reaction simulations

# %%
rates_df = uc.get_rate_history()
rates_df

# %% [markdown]
# Note that **reaction rates** are defined for the reaction _products_; since `A` is a reactant (in reaction 0, our only reaction), we must flip its sign; since the stoichiometric coefficient of `A` is simply 1, no further adjustment needed.

# %%
rates_df['A_dot'] = - rates_df['rxn0_rate']    # Add a column to the Pandas dataframe
rates_df

# %%
uc.get_history()         # Revisited from earlier

# %% [markdown]
# Notice that we lack a rate for the last time value, in the above table, because no reaction simulation starting at that time has been performed

# %%
p1 = uc.plot_history(species="A", colors="darkturquoise")   # The plot of [A] from the system history

# %%
p2 = PlotlyHelper.plot_pandas(df=rates_df, x_var="SYSTEM TIME", fields="A_dot", colors="brown")   # The plot of A_dot, from rates_df

# %%
PlotlyHelper.combine_plots([p1, p2],
                           title="Concentration of A with time, and its rate of change (A_dot)",
                           y_label="[A] (turquoise) /<br> A_dot (brown)",
                           legend_title="Plot",
                           line_labels=["A", "A_dot"])

# %%

# %% [markdown]
# ### At t=0 :  
# [A]=10 and [A] has a high rate of change (70)
# ### As the system approaches equilibrium :  
# [A] approaches a value of 24, and its rate of change decays to zero.

# %% [markdown]
# #### **NOTE:** The above curves are jagged because of _the large time steps taken_ (especially in the early times, when there's a lot of change.)  
# ## In experiment `react_2_b`, we revisit the same reaction using a better approach that employs **_adaptive variable time steps_**.

# %%
