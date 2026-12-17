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
# # **Enzyme Kinetics**
# ### An _accurate numerical solution_ of an enzymatic reaction `E + S <-> ES* -> E + P` is computed - and then it gets compared to the **Michaelis-Menten model** approximation, with or without the **Morrison** correction.
#
# #### Real-life kinetic parameters are being used.  
# #### Scenario with **_small amount of Enzyme_**, relative to the initial Substrate concentration.
#
# * In the follow-up experiments `enzyme_1_b` and `enzyme_1_c`, the enzyme concentration gets progressively increased.   
# * A side-tour in experiment `enzyme_1_a_technical` takes an under-the-hood look at how the enzymatic reaction is internally modeled with 2 coupled elementary reactions

# %% [markdown]
# ### THE REACTION:  
# the enzyme `Adenosine deaminase` with the substrate `2,6-Diamino-9-β-D-deoxyribofuranosyl-9-H-purine`,  
# and the initial concentration values chosen below, all satisfy the customary Michaelis-Menten assumptions that  `[E] << [S]` and that the reaction rate constants satisfy `k1_reverse >> k2_forward`  
#
# For this reaction, at room temperature and in the vicinity of neutral pH: 
# * k1_forward = 18 M−1∙s−1
# * k1_reverse = 100 s−1
# * k2_forward = 49  s−1
#
# Source of kinetic parameters:  *page 16 of "Analysis of Enzyme Reaction Kinetics, Vol. 1", by F. Xavier Malcata, Wiley, 2023*

# %% [markdown]
# ### TAGS :  "uniform compartment", "numerical", "enzymes"

# %%
LAST_REVISED = "Dec. 17, 2026"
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

import numpy as np
from life123 import check_version, SpeciesRegistry, ReactionSimulator, PlotlyHelper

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
# # PART 1. Accurate numerical (2-reaction) solution
# modeled with two mass-action reactions, and explicit accounting of the reaction intermediate

# %%

# %%
# Specify, and assign colors to, the reaction Product and Intermediary
chem_data = SpeciesRegistry(ids=["P", "ES*"], plot_color=["green", "red"])

# Enzyme (here we also specify a name)
chem_data.add_single_species(name="Adenosine deaminase", species_id="E", plot_color="violet")

# Substrate (here we also specify a name)
chem_data.add_single_species(name="2,6-Diamino-9-β-D-deoxyribofuranosyl-9-H-purine", species_id="S", plot_color="darkturquoise")

chem_data.as_dataframe()

# %%

# %% [markdown]
# ### Specify the Kinetic Parameters

# %% [markdown]
# Source: *page 16 of "Analysis of Enzyme Reaction Kinetics, Vol. 1", by F. Xavier Malcata, Wiley, 2023*

# %%
# We use the "slower" preset for the variable steps, 
# a conservative option prioritizing accuracy over speed
sim_1 = ReactionSimulator(species_registry=chem_data, method="forward_euler", preset="slower")

# %%
# Here we model the enzymatic reaction with a "single substrate mechanism", i.e.  S + E <-> SE* -> P + E  , modeled as 2 mass-action reactions, with 3 parameters
sim_1.add_reaction(reactants=["S", "E"], products=["P", "E"],
                reaction_model="single substrate mechanism",
                kinetic_parameters = {"k1_F": 18., "k1_R": 100., "k2_F": 49.})

sim_1.describe_reactions()

# %%
# Send a plot of the network of reactions to the HTML log file
sim_1.plot_reaction_network(log_file=log_file)

# %%
IFrame(log_file, width=1200, height=800)         # You may also open the above log file in a browser

# %%

# %% [markdown]
# ### Set the initial concentrations of all the chemicals;  
# ### in the scenario we're exploring, there's LITTLE ENZYME relative to initial substrate concentration  
# In the follow-up experiments `enzyme_1_b` and `enzyme_1_c`, the enzyme concentration gets progressively increased.

# %%
S0 = 20.
E0 = 1.

# %%
sim_1.set_conc(conc={"S": S0, "E": E0})      # SMALL amount of enzyme `E`, relative to substrate `S`
sim_1.describe_state()

# %%
sim_1.describe_reactions()   # Now that we have set concentrations, we can view the half-times of each reaction

# %% [markdown]
# ### Notice how the equilibrium with the reaction intermediary (derived reaction 1) is about an order of magnitude faster than the generation of the product from the intermediary

# %%

# %% [markdown]
# ### Advance the reactions to near-equilibrium

# %%
# Perform the reactions
sim_1.single_compartment_react(duration=1.5, first_step=0.05)

# %%
sim_1.get_history()

# %%
sim_1.plot_history(show_intervals=True,
                   title_prefix="Small amount of E relative to S(0)")

# %%
# Highlight a detail about the initial buildup of ES
sim_1.plot_history(title_prefix="DETAIL at early times",
                range_x=[0, 0.5], range_y=[0, 2.])

# %% [markdown]
# #### Notice how the bound enzyme `ES*` (red) quickly builds up at the very beginning, from time 0 to roughly 0.01 ... and that, in the longer term, the enzyme returns to its unbound state `E`

# %%
# Save up the plot of [P], for later comparisons
P_conc_run_1 = sim_1.plot_history(species="P")
P_conc_run_1

# %%

# %% [markdown]
# ### What is the rate of production of the final reaction product `P`?   
# One could take the numerical derivative (gradient) of the time values of [P] - but no need to!  **Reaction rates are computed in the course of the simulation, and stored in a rate-history dataframe**.  
# #### Note that this enzymatic reaction - modeled as 2 mass-action reactions - has 2 rates

# %%
sim_1_rates = sim_1.get_rate_history()   # We'll be interested in rxn1_rate (the reaction that leads to `P`)
sim_1_rates

# %%
# Let's take a look at how the reaction rate varies with time
P_rate_run_1 = PlotlyHelper.plot_pandas(df=sim_1_rates, 
                                        title="Reaction rate, dP/dt, over time",
                                        x_var="SYSTEM TIME", fields="rxn1_rate", 
                                        x_label="time", y_label="dP/dt")
P_rate_run_1

# %%
# A closer peek at its maximum value
PlotlyHelper.plot_pandas(df=sim_1_rates, 
                         title="Reaction rate, dP/dt, over time (DETAIL at early times)",
                         x_var="SYSTEM TIME", fields="rxn1_rate", 
                         range_x=[0,0.05], range_y=[33., 34.5])

# %% [markdown]
# As we saw earlier, the time it took for `ES` to build up was about 0.01  
# **Ignoring the brief initial transient phase, the reaction rate starts at about 34.1**

# %%

# %%

# %% [markdown]
# ### Side note: alternatively, the time derivatives of the concentration of `P` could be computed numerically from the concentration trajectory of `P`

# %%
t = sim_1.get_history(columns="SYSTEM TIME")   # Get all the time values, as a Pandas series
t

# %%
P_history = sim_1.get_history(columns="P")   # Get the corresponding [P] values
P_history 

# %%
P_rates = np.gradient(P_history, t)   # A numpy array of dP/dt at the corresponding times in the Pandas series `t`

# %%
PlotlyHelper.plot_curves(x=t, y=P_rates, colors="brown")

# %%

# %% [markdown]
# ### Finally, let's look at the production rate of `P` as a function of [S]
# First, we'll merge the concentration history and the rate history into a single dataframe

# %%
sim1_combined_history = sim_1.add_rate_to_conc_history(rate_name="rxn1_rate", new_rate_name="P_rate")
sim1_combined_history

# %%
P_rate_vs_S_run_1 = PlotlyHelper.plot_pandas(df=sim1_combined_history, x_var="S", fields="P_rate",
                                             title="Reaction rate, dP/dt, as a function of Substrate concentration",
                                             y_label="dP/dt", legend_header="Rates",
                                             colors="orange")
P_rate_vs_S_run_1

# %%

# %%

# %% [markdown]
# # PART 2. Michaelis-Menten model approximation

# %% [markdown]
# for background reference, see:  https://vallance.chem.ox.ac.uk/pdfs/KineticsLectureNotes.pdf (p. 20)

# %%
# We use the "slower" preset for the variable steps, 
# a conservative option prioritizing accuracy over speed
sim_2 = ReactionSimulator(species_registry=chem_data, method="forward_euler", preset="slower")

# Note: we're making reference to the previously-defined set of species stored in `chem_data`, 
#       but in this kinetic model, the intermediate ES* is not represented as a separate state variable

# %%
# Here we use the "michaelis menten" kinetic model
sim_2.add_reaction(reactants=["S", "E"], products=["P", "E"],
                   reaction_model="michaelis menten",
                   kinetic_parameters = {"k1_F": 18., "k1_R": 100., "k2_F": 49.})

sim_2.describe_reactions()

# %%

# %%
# Note that kcat = k2_F
# Let's manually verify the value of kM
(49. + 100.) / 18.

# %%
rxn = sim_2.get_single_reaction(0)

# %%
# Let's manually verify the value of vmax
vmax = rxn.model.compute_vmax(E_tot=E0)          # kcat * E0
vmax

# %%
initial_rxn_rate = rxn.rate(conc_dict={"S": S0, "E": E0})    #  (vmax * S0) / (kM + S0)
initial_rxn_rate

# %% [markdown]
# Not too far from the value of about 34.1 we saw earlier...   
# To keep in mind that the initial part of the reaction is affected by transients

# %%

# %% [markdown]
# ### Initialize concentrations, and advance the reactions to near-equilibrium

# %%
sim_2.set_conc(conc={"S": S0, "E": E0})
sim_2.single_compartment_react(duration=1.5, first_step=0.05)

# %%
sim_2.get_history()    # Notice that this simulation mode doesn't touch the concentrations of `ES*`

# %%
sim_2.plot_history(show_intervals=True,
                title_prefix="Small amount of E relative to S(0)")

# %%
# Save up the plot of [P], for comparisons
P_conc_run_2 = sim_2.plot_history(species="P", colors="greenyellow")
P_conc_run_2

# %%

# %% [markdown]
# ## Again, we investigate the rate history of the product

# %%
sim2_rates = sim_2.get_rate_history()  # This time, the simulator operated on just 1 reactions
sim2_rates

# %%
P_rate_run_2 = PlotlyHelper.plot_pandas(df=sim2_rates, 
                                        title="Reaction rate, dP/dt, over time",
                                        x_var="SYSTEM TIME", fields="rxn0_rate", 
                                        x_label="time", y_label="dP/dt",
                                        colors="navy")
P_rate_run_2

# %%

# %% [markdown]
# ### Again, let's look at the production rate of `P` as a function of [S]
# Like before, we'll merge the concentration history and the rate history into a single dataframe

# %%
sim2_combined_history = sim_2.add_rate_to_conc_history(rate_name="rxn0_rate", new_rate_name="P_rate")
sim2_combined_history

# %%
P_rate_vs_S_run_2 = PlotlyHelper.plot_pandas(df=sim2_combined_history, x_var="S", fields="P_rate",
                                             title="Reaction rate, dP/dt, as a function of Substrate concentration",
                                             y_label="dP/dt", legend_header="Rates",
                                             colors="greenyellow")
P_rate_vs_S_run_2

# %%

# %%

# %% [markdown]
# # Comparisons

# %%
PlotlyHelper.combine_plots(fig_list=[P_conc_run_1, P_conc_run_2], 
                           line_labels=["Accurate 2-reaction", "Michaelis-Menten"],
                           title="Product concentration as a function of time", legend_title="Model")

# %% [markdown]
# ## The match is quite good

# %%

# %%
PlotlyHelper.combine_plots(fig_list=[P_rate_run_1, P_rate_run_2], 
                           line_labels=["Accurate 2-reaction", "Michaelis-Menten"],
                           title="Rate of product production, dP/dt, as a function of time", legend_title="Model")

# %% [markdown]
# ## In our scenario, the Michaelis-Menten model is remarkably accurate EXCEPT at the very early times of the reaction, which is the brief initial transient phase when `ES` builds up from zero

# %%

# %%
PlotlyHelper.combine_plots(fig_list=[P_rate_vs_S_run_1, P_rate_vs_S_run_2], 
                           line_labels=["Accurate 2-reaction", "Michaelis-Menten"],
                           title="Rate of product production, dP/dt, as a function of Substrate concentration", legend_title="Model")

# %% [markdown]
# ## The Michaelis-Menten model is remarkably accurate EXCEPT at the very early times of the reaction (the large values of `S`), which is the brief initial transient phase when `ES` builds up from zero

# %% [markdown]
# Let's recall that our reactions started with [S]=20  
# Virtually overlapped plots, except at the very right! (very early times, when [S] is greater than about 19)

# %%

# %% [markdown]
# ## SUMMARY : The good accuracy is as expected, because the kinetic parameters of this reaction satisfy all the Michaelis-Menten assumptions:
# 1. `[E] << [S]` 
# 2. `k1_reverse >> k2_forward`

# %%

# %%

# %%

# %% [markdown]
# # PART 3. Comparing the results to the Morrison model

# %% [markdown]
# #### Following section 7.1 of _"Analysis of Enzyme Reaction Kinetics, Vol. 1", by F. Xavier Malcata, Wiley, 2023_, we'll test out an alternative **Morrison** approach, which is expected to perform better than the **Michaelis-Menten** model when the Enzyme concentration isn't so small.  
# But, in this scenario, we only have small amounts of enzyme - and we'll see below that no significant improvement is gained by switching model.

# %%
# We use the "slower" preset for the variable steps, 
# a conservative option prioritizing accuracy over speed
sim_3 = ReactionSimulator(species_registry=chem_data, method="forward_euler", preset="slower")

# Note: we're making reference to the previously-defined set of species stored in `chem_data`, 
#       but in this kinetic model, the intermediate ES* is not represented as a separate state variable

# %%
# Here we again use the "michaelis menten" kinetic model, but this time with the `use_morrison` flag set
sim_3.add_reaction(reactants=["S", "E"], products=["P", "E"],
                reaction_model="michaelis menten",
                kinetic_parameters = {"k1_F": 18., "k1_R": 100., "k2_F": 49., "use_morrison": True})

sim_3.describe_reactions()

# %% [markdown]
# Note the `use_morrison = True` among the kinetic parameters

# %%

# %% [markdown]
# ### Initialize concentrations, and advance the reactions to near-equilibrium

# %%
sim_3.set_conc(conc={"S": S0, "E": E0})
sim_3.single_compartment_react(duration=1.5, first_step=0.05)

# %%
sim_3.plot_history(show_intervals=True,
                title_prefix="Small amount of E relative to S(0)")

# %%
# Save up the plot of [P], for comparisons
P_conc_run_3 = sim_3.plot_history(species="P", colors="crimson")
P_conc_run_3

# %% [markdown]
# #### Again, we're putting together a set of 3 plots, like before..

# %%
sim3_rates = sim_3.get_rate_history()  # This time, the simulator operated on just 1 reactions
#sim3_rates

# %%
P_rate_run_3 = PlotlyHelper.plot_pandas(df=sim3_rates, 
                                        title="Reaction rate, dP/dt, over time",
                                        x_var="SYSTEM TIME", fields="rxn0_rate", 
                                        x_label="time", y_label="dP/dt",
                                        colors="violet")
P_rate_run_3

# %%
sim3_combined_history = sim_3.add_rate_to_conc_history(rate_name="rxn0_rate", new_rate_name="P_rate")
#sim3_combined_history

# %%
P_rate_vs_S_run_3 = PlotlyHelper.plot_pandas(df=sim3_combined_history, x_var="S", fields="P_rate",
                                             title="Reaction rate, dP/dt, as a function of Substrate concentration",
                                             y_label="dP/dt", legend_header="Rates",
                                             colors="gray")
P_rate_vs_S_run_3

# %%

# %%

# %% [markdown]
# # 3-way Comparisons

# %%
PlotlyHelper.combine_plots(fig_list=[P_conc_run_1, P_conc_run_2, P_conc_run_3], 
                           line_labels=["Accurate 2-reaction", "Michaelis-Menten", "Michaelis-Menten (Morrison)"],
                           title="Product concentration as a function of time", legend_title="Model")

# %% [markdown]
# ## The match is quite good
# ### In particular, it's often hard to separate "Michaelis-Menten (Morrison)" from "Accurate 2-reaction"

# %%

# %%
PlotlyHelper.combine_plots(fig_list=[P_rate_run_1, P_rate_run_2, P_rate_run_3], 
                           line_labels=["Accurate 2-reaction", "Michaelis-Menten", "Michaelis-Menten (Morrison)"],
                           title="Rate of product production, dP/dt, as a function of time", legend_title="Model")

# %% [markdown]
# ### The Morrison model appears to be mildly better than the Michaelis-Menten one, but only at the early reaction times (you'll need to zoom in!) 

# %%

# %%
PlotlyHelper.combine_plots(fig_list=[P_rate_vs_S_run_1, P_rate_vs_S_run_2, P_rate_vs_S_run_3], 
                           line_labels=["Accurate 2-reaction", "Michaelis-Menten", "Michaelis-Menten (Morrison)"],
                           title="Rate of product production, dP/dt, as a function of Substrate concentration", legend_title="Model")

# %% [markdown]
# ### In this plot, Morrison is actually a little less good than the original Michaelis-Menten

# %%

# %% [markdown]
#
# #### Given the minimal enhancements from the Morrison method, why even bother with it?  
# In the two experiments, `enzyme_2` and `enzyme_3`, we'll see how the Morrison model becomes progressively better than Michaelis-Menten at increasingly higher amounts of enzyme.

# %%
