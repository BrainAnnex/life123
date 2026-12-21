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
#
# We numerically simulate the explicit two-step enzymatic mechanism `E + S <-> ES* -> E + P`  
# using two mass-action reactions, with explicit accounting for the reaction intermediate.
#
# We then compare the results with the standard **Michaelis–Menten** model, which eliminates the intermediate through a quasi-steady-state approximation.
#
# Finally, we examine whether the alternative **Morrison** formulation, which accounts for enzyme-bound substrate, is likely to offer a meaningful improvement under the chosen conditions.
#
# Literature-reported kinetic parameters are used.
#
# #### Scenario with a **_small amount of Enzyme_**, relative to the initial Substrate concentration.

# %% [markdown]
# ### THE REACTION:  
# the enzyme `Adenosine deaminase` with the substrate `2,6-Diamino-9-β-D-deoxyribofuranosyl-9-H-purine`
#
# For this reaction, at room temperature and in the vicinity of neutral pH: 
# * k1_forward = 18 M−1∙s−1
# * k1_reverse = 100 s−1
# * k2_forward = 49  s−1
#
# Source of kinetic parameters:  *page 16 of "Analysis of Enzyme Reaction Kinetics, Vol. 1", by F. Xavier Malcata, Wiley, 2023*

# %% [markdown]
# Note: The substrate used here is a modified purine nucleoside, serving as an alternative substrate for adenosine deaminase.  
# The canonical substrates of `adenosine deaminase` (ADA) are adenosine and 2'-deoxyadenosine. However, 2,6-diaminopurine nucleosides are also documented alternative substrates of this enzyme.  
# Here we focuses on substrate turnover rather than complete chemical stoichiometry; other reaction by-products are omitted.  
# References:
# * https://www.researchgate.net/publication/14770234_Alternative_substrates_for_calf_intestinal_adenosine_deaminase_A_pre-steady-state_kinetic_analysis
# * https://www.mathnet.ru/rus/mendc2866

# %% [markdown]
# ### TAGS :  "uniform compartment", "numerical", "enzymes"

# %%
LAST_REVISED = "Dec. 20, 2026"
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
# # PART 1. Explicit two-reaction numerical simulation  
# #### modeled with two mass-action reactions, and explicit accounting of the reaction intermediate.  
# We are given all 3 parameters `k1F`, `k1R` and `k2F` - so we have the option to pursue this finer model.

# %%

# %%
# Specify, and assign colors to, the reaction Product and Intermediate
species_data_1 = SpeciesRegistry(ids=["P", "ES*"], plot_color=["green", "red"])

# Enzyme
species_data_1.add_single_species(name="Adenosine deaminase", species_id="E", plot_color="violet", annotation="FREE (unbound) enzyme")

# Substrate
species_data_1.add_single_species(name="2,6-Diamino-9-β-D-deoxyribofuranosyl-9-H-purine", species_id="S", plot_color="darkturquoise", annotation="FREE (unbound) substrate")

species_data_1.as_dataframe()

# %%

# %% [markdown]
# ## Set Up the Reaction

# %% [markdown]
# Source of the Kinetic Parameters: *page 16 of "Analysis of Enzyme Reaction Kinetics, Vol. 1", by F. Xavier Malcata, Wiley, 2023*

# %%
sim_1 = ReactionSimulator(species_registry=species_data_1, 
                          method="RK45",
                          history_frequency=1)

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

# %%
S0 = 0.2    # Units are M
E0 = 0.01

# %% [markdown]
# Note: our initial values of 0.2 M substrate and 0.01 M enzyme are very concentrated. In particular, 10 mM enzyme is a very high protein concentration.  
# These are arbitrary values chosen for this test simulation, and not meant to represent a typical physiological or experimental mixture.

# %%
sim_1.set_conc(conc={"S": S0, "E": E0})      # SMALL amount of enzyme `E`, relative to substrate `S`
sim_1.describe_state()

# %%
sim_1.describe_reactions()   # Now that we have set concentrations, we can view the half-times of each reaction

# %% [markdown]
# #### The calculated half-times of the two individual reaction steps suggest that the reversible binding reaction proceeds about *twice* as rapidly as the catalytic conversion of the intermediate into product.
#
# These are REACTION-SPECIFIC half-time estimates; the actual transient dynamics of `ES*` in the complete mechanism depend on both reactions operating simultaneously. We'll see below that the half-time of the product production is *orders of magnitude slower* , at 11.9 sec.  The final section, Part 5, discusses why...

# %%

# %%

# %% [markdown]
# ### Advance the reactions a tiny initial step, at high precision

# %%
# Perform the reactions
sim_1.single_compartment_react(duration=0.05, rtol=1e-7, atol=1e-10)

# %%
sim_1.get_history()

# %%
sim_1.plot_history(show_intervals=True,
                   title_prefix="EARLY reaction times")

# %% [markdown]
# #### In the combined plots, it looks like nothing is happening during this small reaction duration... but zooming in on the reaction intermediate `ES*` shows it stabilizing after a very-fast small buildup, and the enzyme `E` also stabilizing after a small dip

# %%
sim_1.plot_history(species="ES*",
                   title_prefix="EARLY reaction times")

# %%
sim_1.plot_history(species="E",
                   title_prefix="EARLY reaction times")

# %%

# %% [markdown]
# ### Let's now advance the reaction to near-completion
# We'll use less stringent precision, and fewer saved history points

# %%
sim_1.enable_history(frequency=20)

# %%
sim_1.single_compartment_react(duration=89.95, rtol=1e-4, atol=1e-7)    # We're advancing to final time = 90 sec

# %%
sim_1.plot_history(show_intervals=True,
                   title_prefix="Explicit 2-reaction simulation (RK45)")

# %% [markdown]
# ### Let's again take a much closer look at `[ES*]` and `[E]` over their very narrow value ranges - but this time across the entire long simulation

# %%
sim_1.plot_history(species="ES*")

# %% [markdown]
# ### Notice that the max concentration of the enzyme-substrate complex is about 235 microMolar; we'll come back to this number at the very end.  
# The fast buildup in `[ES*]` we saw in the early part of the run, can now be seen decaying back to 0 over the much-longer time span

# %%
sim_1.plot_history(species="E")

# %% [markdown]
# The tiny initial dip in `[E]` very slowly reverts to the initial concentration of the enzyme

# %% [markdown]
# #### Save up the plot of the Product trajectory, for later comparisons

# %%
P_conc_run_1 = sim_1.plot_history(species="P", colors="green")
P_conc_run_1

# %% [markdown]
# ### TIME-SCALE : the Product concentration varies from 0 to about 0.2 ; therefore, the half-time is when [P] = 0.1   
# Zooming in on the plot, one can see that it happens when t is approx. **11.9 sec** .  Why such a *very long time scale* , compared to the millisecond half-times of the individual reactions?  Part 5, at the end, discusses why... 

# %%
sim_1.get_history(t_start=0.04, t_end=2)    
# Here we can see the handover between the two runs at time = 0.05 sec (far less history kept in the 2nd one)

# %%
sim_1.get_history()

# %%

# %%

# %% [markdown]
# ### What is the **rate of production** of the final reaction product `P`?   
# One could take the numerical derivative (gradient) of the time values of [P] - but no need to!  **Reaction rates are computed in the course of the simulation, and stored in a rate-history dataframe**.  
# #### Note that this enzymatic reaction - modeled as 2 mass-action reactions - has 2 rates.

# %%
sim_1_rates = sim_1.get_rate_history()   # We'll be interested in rxn1_rate (the reaction that leads to `P`)
sim_1_rates

# %%
# Let's take a look at how the reaction rate leading to the product varies with time
P_rate_run_1 = PlotlyHelper.plot_pandas(df=sim_1_rates, 
                                        title="Reaction rate, dP/dt, over time",
                                        x_var="SYSTEM TIME", fields="rxn1_rate", 
                                        x_label="time", y_label="dP/dt (M/s)")
P_rate_run_1

# %%
# A closer peek at its maximum value
PlotlyHelper.plot_pandas(df=sim_1_rates, 
                         title="Reaction rate, dP/dt, over time (DETAIL at early times)",
                         x_var="SYSTEM TIME", fields="rxn1_rate", 
                         x_label="time", y_label="dP/dt (M/s)",
                         range_x=[0, 0.5], range_y=[0.01, 0.012])

# %% [markdown]
# As we saw earlier, the time it took for `ES*` to build up was about 0.04   
# **Ignoring the brief initial transient phase, the reaction rate starts at about 0.0115**

# %%

# %%

# %% [markdown]
# ---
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
P_rate_run_1_alt = PlotlyHelper.plot_curves(x=t, y=P_rates, colors="blueviolet", x_label="time", y_label="dP/dt (M/s)", title="Alternate computation of time derivatives")
P_rate_run_1_alt

# %%
PlotlyHelper.combine_plots(fig_list=[P_rate_run_1, P_rate_run_1_alt])   # The 2 plots are essentially indistinguishable

# %% [markdown]
# ### END of Side note
# ---

# %%

# %%

# %% [markdown]
# # PART 2. Michaelis-Menten model approximation

# %% [markdown]
# for background reference, see:  https://vallance.chem.ox.ac.uk/pdfs/KineticsLectureNotes.pdf (p. 20)

# %% [markdown]
# ### We could simple re-use the species data from earlier; but we re-define it, to emphasize that:  
# 1. The reaction intermediate ES* is no longer modeled
# 2. The state variable for the enzyme `E` now represents the TOTAL concentration (free + bound)

# %%
# Specify, and assign colors to, the reaction Product and Intermediate
species_data_2 = SpeciesRegistry(ids=["P"], plot_color=["green"])

# Enzyme
species_data_2.add_single_species(name="Adenosine deaminase", species_id="E", plot_color="violet", 
                             annotation="TOTAL enzyme (free + bound)")

# Substrate
species_data_2.add_single_species(name="2,6-Diamino-9-β-D-deoxyribofuranosyl-9-H-purine", species_id="S", plot_color="darkturquoise", 
                             annotation="FREE (unbound) substrate")

species_data_2.as_dataframe()

# %%
sim_2 = ReactionSimulator(species_registry=species_data_2, method="RK45",
                          history_frequency=1)

# %%
# Here we use the "michaelis menten" kinetic model
sim_2.add_reaction(reactants=["S", "E"], products=["P", "E"],
                   reaction_model="michaelis menten",
                   kinetic_parameters = {"k1_F": 18., "k1_R": 100., "k2_F": 49.})   
                   # kM and kcat, the parameters for this models, can be derived from our given parameters, and  will get automatically computed

sim_2.describe_reactions()

# %%

# %%
# Note that kcat = k2_F
# Let's manually verify the value of kM from the above printout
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
# Not too far from the value of about 0.0115 we saw earlier in the plots...   

# %%

# %% [markdown]
# ### Initialize concentrations

# %%
sim_2.set_conc(conc={"S": S0, "E": E0})

# %% [markdown]
# ### Advance the reaction to near-completion

# %%
sim_2.single_compartment_react(duration=90, rtol=1e-6, atol=1e-9)

# %%
sim_2.get_history()    # Notice that this simulation mode doesn't touch the concentrations of `E`

# %%
sim_2.plot_history(show_intervals=True,
                  title_prefix="Michaelis-Menten model")

# %%
# Save up the plot of the product [P], for comparisons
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
                                        x_label="time", y_label="dP/dt (M/s)",
                                        colors="navy")
P_rate_run_2

# %%

# %%

# %%

# %% [markdown]
# # PART 3. Comparisons

# %%
PlotlyHelper.combine_plots(fig_list=[P_conc_run_1, P_conc_run_2], 
                           line_labels=["Explicit 2-reaction", "Michaelis-Menten"],
                           title="Product concentration as a function of time", legend_title="Model")

# %% [markdown]
# ## The match is quite good : the two curves are practically indistinguishable

# %%

# %%
PlotlyHelper.combine_plots(fig_list=[P_rate_run_1, P_rate_run_2], 
                           line_labels=["Explicit 2-reaction", "Michaelis-Menten"],
                           title="Rate of product production, dP/dt, as a function of time", legend_title="Model")

# %% [markdown]
# ## In our scenario, the Michaelis-Menten model is remarkably accurate EXCEPT at the very early times of the reaction, which is the brief initial transient phase when `ES` builds up from zero

# %%
# Let's magnify the early portion
PlotlyHelper.combine_plots(fig_list=[P_rate_run_1, P_rate_run_2], 
                           line_labels=["Explicit 2-reaction", "Michaelis-Menten"],
                           title="Rate of product production, dP/dt, as a function of time: EARLY TRANSIENT PHASE", 
                           legend_title="Model", 
                           xrange=[0, 0.05])

# %% [markdown]
# The above magnification of the EARLY TRANSIENT phase highlights the **salient difference between the two models** :  
# - Explicit mechanism: product formation initially starts at zero because `ES*` is initially zero.
# - Standard Michaelis-Menten: product formation starts immediately at approximately 0.01156 M/s.
# - After the rapid transient, around 0.04 sec, the two rates become very similar.

# %%

# %%

# %% [markdown]
# ## SUMMARY : Excellent accuracy, as expected. 
# As we saw in the earlier plots, quasi-steady-state concentration establishes itself very early on, relative to the timescale of the overall reaction...  
# and only a puny fraction of the initial substrate is sequestered during the initial transient.  
# #### The following advisory function spells it out in more detail:

# %%
rxn.model.recommend_michaelis_menten(conc={"S": S0, "E": E0})

# %%

# %%

# %% [markdown]
# # PART 4. Apply a Morrison correction?

# %% [markdown]
# #### Following section 7.1 of _"Analysis of Enzyme Reaction Kinetics, Vol. 1", by F. Xavier Malcata, Wiley, 2023_, Life123 also implements the **Morrison** (total-QSSA) formulation.  
#
# Unlike standard Michaelis–Menten kinetics, this formulation accounts algebraically for substrate sequestered in the enzyme-substrate complex `ES*`. It can provide a better approximation when the enzyme-bound fraction represents a significant portion of the total substrate pool.  
#
# This situation can arise at relatively high enzyme concentrations, although the Michaelis constant also plays an important role.  
#
# The Morrison formulation still uses a quasi-steady-state treatment of the intermediate; it does not explicitly simulate the initial transient of ES* formation.

# %% [markdown]
# In our scenario, we only have small amounts of enzyme - and, furthermore, we've seen how extremely accurate the Michaelis-Menten model has turned out to be in this case.
# #### The following advisory explains why switching to the Morrison formulation is unlikely to provide a significant improvement in this particular scenario.

# %%
rxn.model.recommend_morrison(conc={"S": S0, "E": E0})

# %% [markdown]
# ### Indeed, we saw in one of the earlier plots that the max concentration of the enzyme-substrate complex was about 235 microMolar.

# %% [markdown]
# ## In future experiments, we'll explore scenarios (such as with very high enzyme concentrations relative to substrate) where the Morrison model out-performs the uncorrected Michaelis-Menten.  
# Under those circumstances, one may set the `use_morrison` flag, as follows:  
#
# ```python
# add_reaction(reactants=["S", "E"], products=["P", "E"],  
#              reaction_model="michaelis menten",  
#              kinetic_parameters = { HERE_YOUR_OTHER_PARAMETERS , "use_morrison": True}  
# )
# ```

# %% [markdown]
# Note the `use_morrison = True` among the kinetic parameters

# %% [markdown]
# If you use the Morrison option, please keep in mind an important distinction: in the standard Michaelis–Menten formulation, `S` represents **free** substrate. By contrast, in the Morrison formulation, `S` represents **total** unconverted substrate, including the fraction bound to enzyme.
#
# In our present scenario, these initial concentrations coincide because the enzyme-substrate complex is initially zero.

# %%

# %%

# %% [markdown]
# # PART 5. Time Scales

# %% [markdown]
# #### We saw earlier that the half-time of product formation is about 11.9 sec ; it can be computed as follows:

# %%
rxn.model.compute_product_half_time(conc={"S": S0, "E": E0})

# %% [markdown]
# ### A surprising difference in timescales
#
# Although the individual reaction steps have half-times measured in milliseconds, the overall conversion of substrate into product takes roughly 12 seconds. Why?
#
# The key is that enzyme-substrate binding is reversible: **many binding events end with dissociation rather than product formation.**  
#
# Furthermore, our substrate concentration (0.2 M) is much smaller than the Michaelis constant (8.278 M). **The enzyme is therefore mostly unoccupied** : only about 2.4% (0.2/8.278) of the total enzyme is substrate-bound at the initial quasi-steady-state occupancy.
#
# Consequently, the overall reaction operates in the low-substrate regime, where its rate is approximately proportional to substrate concentration. The effective rate of substrate depletion is much slower than the individual reaction rates might suggest.
#
# We can predict the overall product-formation half-time analytically, using the `compute_product_half_time()` function, as done above.  
#
# TAKE-HOME POINT: Individual reaction half-times characterize the individual reaction steps; they should not be confused with the timescale of the complete, coupled reaction system.

# %% [markdown]
# For more information:  
# * Wharton, C.W. & Szawelski, R.J. (1982). Half-time analysis of the integrated Michaelis equation. Biochemical Journal, 203, 351–360 
#

# %%
