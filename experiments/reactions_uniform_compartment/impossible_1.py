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
# # Violating the Laws of Physics for Fun and Insight!
# ####  A cascade of reactions `A <-> B <-> C`
# ### [PART 1](#impossible_1_part1) : the above, together with a PHYSICALLY-IMPOSSIBLE "closing" of the cycle with :
# #### `C <-> A`,  utilizing kinetic parameters ARBITRARILY set by us _(never mind the laws of thermodynamics)!_
# ### [PART 2](#impossible_1_part2) : restoring the law of physics (by letting `C <-> A` adjust its kinetics based on the energy difference.)
#
# All mass-action kinetics

# %% [markdown]
# ![Temporarily suspending the Laws of Physics](../../docs/impossible_1.png)

# %% [markdown]
# ### TAGS :  "uniform compartment", "chemistry"

# %%
LAST_REVISED = "Dec. 21, 2026"
LIFE123_VERSION = "1.0.0rc9"      # Library version this experiment is based on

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
# ### Initialize the system

# %%
# Instantiate the simulator and specify the reactions
sim = ReactionSimulator(method="forward_euler", preset="slow", enable_diagnostics=True) 

# Reaction A <-> B , with mass-action kinetics
sim.add_reaction(reactants="A", products="B", kinetic_parameters={"kF": 9., "kR": 3.})

# Reaction B <-> C , with mass-action kinetics
sim.add_reaction(reactants="B", products="C", kinetic_parameters={"kF": 8., "kR": 4.})

# %%

# %% [markdown]
# # <a name="impossible_1_part1"></a> Part 1 - "Turning off the Laws of Physics"!

# %%
# LET'S VIOLATE THE LAWS OF PHYSICS!
# Reaction C <-> A, with ad-hoc kinetic parameters picked by us, flaunting (as we'll see soon) thermodynamics
sim.add_reaction(reactants="C", products="A", kinetic_parameters={"kF": 3., "kR": 2.})
# *** PHYSICALLY IMPOSSIBLE! *** Future versions of Life123 may flag this!

# %%
sim.describe_reactions()

# %% [markdown]
# ### Add up the `delta_G`'s going around the cycle A <-> B <-> C : NOT ZERO! :o 
# The various delta_G's (Gibbs Free Energy) were automatically computed from the kinetic parameters and the default temperature of 15 C  
# Their sum is negative : we have created **a perpetual forward cycle!  Eat Dirty, Thermodynamics!** 

# %% [markdown]
# # Notice the absurdity of the energy levels always going down, throughout the cycle (like in an Escher painting!)

# %% [markdown]
# ![Energy levels always going down](../../docs/impossible_1b.jpg)

# %%
# Send a plot of the network of reactions to the HTML log file
sim.plot_reaction_network(log_file=log_file)


# %%
IFrame(log_file, width=1000, height=600)         # You may also open the above log file in a browser

# %%

# %%

# %% [markdown]
# ### Set the initial concentrations

# %%
initial_conc = {"A": 100.} 
initial_conc

# %%
sim.set_conc(initial_conc)
    
sim.describe_state()

# %%
#sim.enable_diagnostics()       # To save diagnostic information about the call to single_compartment_react()


# %%
sim.single_compartment_react(first_step=0.01, target_end_time=2.0)


# %%
sim.plot_history(show_intervals=True)

# %%
#sim.get_history()

# %% [markdown]
# ### It might look like an equilibrium has been reached.  But NOT!  Verify the LACK of final equilibrium state:

# %%
sim.is_in_equilibrium()

# %% [markdown]
# ## Not surprisingly, _none_ of the reactions of this PHYSICALLY-IMPOSSIBLE hypothetical system are in equilibrium
# ### Even though the concentrations don't change, it's NOT from equilibrium in the reactions - but rather from a balancing out of consuming and replenishing across reactions. 
# #### Consider, for example, the concentrations of the chemical `A` at the end time, and contributions to its change ("Delta A") from the _individual_ reactions affecting `A`, as available from the diagnostic data:

# %%
sim.get_diagnostics().rxn_data.get_rxn_data(rxn_index=0, tail=3)

# %%
sim.get_diagnostics().rxn_data.get_rxn_data(rxn_index=2, tail=3)

# %% [markdown]
# #### Looking at the last row from each of the 2 dataframes above, one case see that, at every reaction cycle:  
# * [A] gets reduced by some quantity (16.884956) by the reaction `A <-> B`
# * while simultaneously getting increased by the SAME amount by the (fictional) reaction `C <-> A`.   
# ### Hence, the concentration of A remains constant - but none of the reactions is in equilibrium!  
# We can see the high reaction rates below : A CONSTANT "CHURNING" THAT DOESN'T CHANGE ANY CONCENTRATION

# %%
sim.get_rate_history().tail(3) 

# %%

# %%

# %% [markdown]
# # <a name="impossible_1_part2"></a> PART 2 - Let's restore the Laws of Physics!

# %%
sim.clear_reactions()       # Let's start over with the reactions

# %%
# The first 2 reactions are identical to before

# Reaction A <-> B , with mass-action kinetics
sim.add_reaction(reactants="A", products="B", kinetic_parameters={"kF": 9., "kR": 3.})

# Reaction B <-> C , with mass-action kinetics
sim.add_reaction(reactants="B", products="C", kinetic_parameters={"kF": 8., "kR": 4.})

# %% [markdown]
# ## But for the reaction C <-> A, this time we'll RESPECT THERMODYNAMICS!

# %%
sim.describe_reactions()

# %%
# Let's look at the delta_G's of the (two) reactions added so far
for i in range(2):
    print(sim.get_reactions().reaction_defn_list[i].get_thermodynamics().delta_G)

# %% [markdown]
# Those are the values shown by describe_reactions(), above.   
#
# To respect thermodynamics, the `C <-> A` reaction, which closes the cycle, must have:

# %%
delta_G_last_rxn = - (-2.723412655801379 -1.7182820757981523)
delta_G_last_rxn     # kJ/mol

# %%
# For the reaction C <-> A, this time we'll use the same forward rate as before,  
# but we'll let the reverse rate be picked by the system, 
# based of thermodynamic data consistent with the previous 2 reactions : 
# i.e. an energy difference of 4.441694731599531 (reflecting the  "going uphill energetically" from C to A)
sim.add_reaction(reactants="C", products="A",
                 kinetic_parameters={"kF": 3.},
                 thermodynamic_parameters={"delta_G": 4.441694731599531})
                  # Notice the positive Delta G: we're going from "C", to the higher-energy level of "A"

# %%
sim.describe_reactions()

# %% [markdown]
# ## Notice how, now that we're again *following* the laws of thermodynamics, the last reaction has a very different `K_c` from before
# It now has a low value < 1, as it ought to be, considering how energetically unfavorable that reaction is!

# %%

# %% [markdown]
# ### Now, let's continue with this "legit" set of reactions, from where we left off in our fantasy world at time where we stopped the first round of simulation:

# %%
sim.describe_state()   # Clearing the reactions did NOT alter the system state

# %%
switchover_system_time = sim.get_system_time()

# %%
sim.single_compartment_react(first_step=0.005, target_end_time=4)

#sim.explain_time_advance()

#sim.get_history()

# %%
sim.plot_history(vertical_lines_to_add=switchover_system_time,
                 title="On the left of vertical gray dotted line: FICTIONAL world; on the right: REAL world!")

# %% [markdown]
# #### Notice how [A] drops  when we re-enact the Laws of Physics, because` A` no longer receives the extra boost from the previous mostly-forward (and thus physically-impossible given the unfavorable energy levels!) reaction `C <-> A`.   
# Back to the real world, that reaction now mostly goes IN REVERSE; hence, the boost in [C] as well

# %% [markdown]
# ### Now, we have a REAL equilibrium!

# %%
sim.is_in_equilibrium()

# %% [markdown]
# ### The fact that individual reactions are now in actual, real equilibrium, can be easily seen from the last rows in the diagnostic data.  Notice all the delta-concentration values at the final times are virtually zero:

# %%
sim.get_diagnostics().rxn_data.get_rxn_data(rxn_index=0, tail=1)

# %%
sim.get_diagnostics().rxn_data.get_rxn_data(rxn_index=1, tail=1)

# %%
sim.get_diagnostics().rxn_data.get_rxn_data(rxn_index=2, tail=1)

# %%
