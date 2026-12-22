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
# ## 2 COUPLED reactions:  `A + B <-> C`  and  `C + D <-> E` , 
# ### with mass-action kinetics, taken to equilibrium
#
# For the most part, `C` is produced by the 1st reaction, and consumed by the 2nd one.
#
# Diffusion not applicable (just 1 bin)

# %% [markdown]
# ### TAGS :  "reactions 1D"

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

from life123 import SpeciesRegistry, BioSim1D

# %%

# %% [markdown]
# # Initialize the System

# %%
# Initialize the system
chem_data = SpeciesRegistry(ids=["A", "B", "C", "D", "E"])     # NOTE: Diffusion not applicable (just 1 bin)
bio = BioSim1D(n_bins=1, species_registry=chem_data)

# %%
# Specify the reactions
reactions = bio.get_reactions()

# Reactions A + B <-> C  and  C + D <-> E , with 1st-order kinetics for each species
reactions.add_reaction(reactants=["A", "B"], products="C", kinetic_parameters={"kF": 5., "kR": 2.})
reactions.add_reaction(reactants=["C", "D"], products="E", kinetic_parameters={"kF": 8., "kR": 4.})
reactions.describe_reactions(detail="summary")

# %%

# %%

# %% [markdown]
# ## Enable History

# %%
# Let's enable history - by default for all chemicals and all bins (we just have 1 bin)
bio.enable_history()

# %%

# %% [markdown]
# ### Set the initial state

# %%
bio.set_all_uniform_concentrations( [3., 5., 1., 0.4, 0.1] )  # In the order the species were added to their registry

bio.describe_state()

# %%
bio.get_bin_history(bin_address=0)

# %%

# %%

# %% [markdown]
# ### Start the reaction

# %%
# First step
bio.react(time_step=0.01, n_steps=1)

# %%
bio.describe_state()

# %%
bio.get_bin_history(bin_address=0)

# %%

# %%
# Identical 2nd step
bio.react(time_step=0.01, n_steps=1)

# %%
bio.describe_state()

# %%
bio.get_bin_history(bin_address=0)

# %%

# %%

# %% [markdown]
# ### <a name="sec_2"></a>Numerous more steps

# %%
# Numerous more identical steps, to equilibrium
bio.react(time_step=0.01, n_steps=200)

# %%
bio.describe_state()

# %%

# %% [markdown]
# ### <a name="sec_2_equilibrium"></a>Equilibrium

# %%
# Verify that each reaction has reached equilibrium
bio.reaction_simulator.is_in_equilibrium(rxn_index=0, conc=bio.bin_snapshot(bin_address = 0))

# %%
bio.reaction_simulator.is_in_equilibrium(rxn_index=1, conc=bio.bin_snapshot(bin_address = 0))

# %%
# Do a consistent check with the equilibrium concentrations:

A_eq = bio.bin_concentration(0, 0)
B_eq = bio.bin_concentration(0, 1)
C_eq = bio.bin_concentration(0, 2)
D_eq = bio.bin_concentration(0, 3)
E_eq = bio.bin_concentration(0, 4)

Rf0 = reactions.get_forward_rate(0)
Rb0 = reactions.get_reverse_rate(0)

Rf1 = reactions.get_forward_rate(1)
Rb1 = reactions.get_reverse_rate(1)

equil = -(Rf0 * A_eq * B_eq - Rf1 * C_eq * D_eq) + (Rb0 * C_eq - Rb1 * E_eq)

print("\nAt equilibrium: ", equil, " (this should be close to 0 at equilibrium)")

# %%

# %%
bio.get_bin_history(bin_address=0)

# %%

# %% [markdown]
# # Plots of changes of concentration with time

# %%
bio.plot_history_single_bin(bin_address=0, 
                            title="2 COUPLED reactions:  A + B <-> C  and  C + D <-> E . Concentrations at bin 0")

# %% [markdown]
# `A` and `B` get consumed.  
# `C` gets produced by the 1st reaction more quickly than consumed by the 2nd one.
# `D` gets consumed, while `E` gets produced.

# %%
