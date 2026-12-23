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
# ## `A <-> B` reaction between 2 species with initial uniform concentrations across all bins,
# ### taken to equilibrium
#
# Diffusion NOT taken into account
# %% [markdown]
# ### TAGS :  "reactions 2D", "quick-start"

# %%
LAST_REVISED = "Dec. 22, 2026"
LIFE123_VERSION = "1.0.0rc9"      # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path

from life123 import check_version, ReactionSimulator, BioSim2D, GraphicLog

# %%
check_version(LIFE123_VERSION)

# %%

# %%
# Initialize the system.  NOTE: Diffusion not done
sim = ReactionSimulator(species_ids=["A", "B"])

# Reaction A <-> B , with mass-action kinetics
sim.add_reaction(reactants="A", products="B", 
                 kinetic_parameters={"kF": 3., "kR": 2.})

sim.describe_reactions()

# %%

# %%
bio = BioSim2D(x_bins=3, y_bins=4, reaction_simulator=sim)

bio.set_bin_conc_all_species(bin_address=(0, 0), conc_list=[10.,50.])
bio.set_bin_conc_all_species(bin_address=(0, 1), conc_list=[20.,35.])
bio.set_bin_conc_all_species(bin_address=(2, 3), conc_list=[5.,100.])

bio.describe_state()

# %%

# %% [markdown]
# ## First step

# %%
# First step (NOTE: here we're using a lower-level function that doesn't update the system state;
#                   it only computes the delta_reactions array)
bio.reaction_step(delta_time=0.1)
print("bio.delta_reactions:\n", bio.delta_reactions)

# %%
bio.system_state += bio.delta_reactions       # Matrix operation to update all the concentrations
bio.system_time += 0.1

bio.describe_state()

# %% [markdown]
# ## Second step

# %%
# NOTE: now, we're using a highel-level function that also updates the system state
bio.react(time_step=0.1, n_steps=1)
bio.describe_state()

# %% [markdown]
# ## Many more steps, to equilibrium

# %%
bio.react(time_step=0.1, n_steps=8)
bio.describe_state()

# %%
bio.react(time_step=0.1, n_steps=10)
bio.describe_state()

# %% [markdown]
# ### The system has now reached equilibrium
# ### in individual bins, which remain separate because we're NOT doing diffusion in this experiment

# %% [markdown]
# Verify the equilibrium in each of the active bins

# %%
bio.reaction_simulator.is_in_equilibrium(rxn_index=0, conc={"A": 23.99998665, "B": 36.00001335})

# %%
bio.reaction_simulator.is_in_equilibrium(rxn_index=0, conc={"A": 21.99999809, "B": 33.00000191})

# %%
bio.reaction_simulator.is_in_equilibrium(rxn_index=0, conc={"A": 41.99996471, "B": 63.00003529}, explain=False)

# %%
