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
# ## A strong, localized transient concentration becomes irrelevant with distance
#
# Diffusion of a narrow, bell-shaped, initial concentration of a single chemical.   
# With increasing distance from the initial location of the transient signal, hardly any change with time is detected as the system goes to equilibrium

# %% [markdown]
# ### TAGS :  "diffusion 1D"

# %%
LAST_REVISED = "Mar. 17, 2026"
LIFE123_VERSION = "1.0.0rc7"       # Library version this experiment is based on

# %%
#import set_path              # Using MyBinder?  Uncomment this before running the next cell!

# %%
#import sys
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path   

from life123 import BioSim1D, SpeciesRegistry, check_version

# %%
check_version(LIFE123_VERSION)

# %%

# %%
# Initialize the system
chem_data = SpeciesRegistry(n_species=1, diffusion_rate=10.)    # Name and label "A" automatically assigned to the only chemical
chem_data.all_chemicals()

# %%
bio = BioSim1D(n_bins=500, species_registry=chem_data)

# %%
# Set up the initial bell-shape concentration, with the very narrow peak close to the left end of the system,
# at bin 50
bio.inject_bell_curve(chem_label="A", center_bin=50, sd=0.005, amplitude=0.1, bias=10.)

# %%

# %%
df = bio.describe_state()
df

# %%
df[df.columns[38:62:2]]  # Zoom in where the action is

# %%

# %%
# Visualize the system state so far
bio.visualize_system(title_prefix="Initial strong, localized transient")

# %%
# Show as heatmap
bio.system_heatmaps(title_prefix="Initial strong, localized transient")

# %%
# Note: since we didn't specify any color preference, a color got automatically assigned to `A`
chem_data.all_chemicals()

# %%

# %% [markdown]
# ## Request history-keeping for some bins

# %%
# Request to save the concentration history at the bins with the initial concentration injection, 
# and the bins at, or near, both ends of the system
bio.enable_history(bins=[0, 25, 48, 50, 100, 200, 400], frequency=25, take_snapshot=True)    

# %%

# %%

# %% [markdown]
# ## Start the diffusion

# %%
bio.diffuse(total_duration=5, time_step=0.01)

# %%
bio.visualize_system()

# %%
bio.system_heatmaps()

# %%

# %% [markdown]
# ### Scrutinize the changes with time, at bins increasingly further away from the transient peak of bin 50

# %%
bio.plot_history_single_bin(title_prefix="Bin with the concentration injection.", bin_address=50)

# %%
bio.plot_history_single_bin(title_prefix="Bin very close to the location of the concentration injection.", bin_address=48)

# %%
bio.plot_history_single_bin(title_prefix="Bin relatively far from the location of the concentration injection.", bin_address=25)

# %%

# %% [markdown]
# ### Continue the diffusion, to equilibrium

# %%
# Do several rounds of diffusion, over relatively small time steps
for _ in range(5):
    bio.diffuse(total_duration=25, time_step=0.02)
    bio.visualize_system(show=True)

# %% [markdown]
# #### Notice how the wave of diffusion hits the left edge of the system

# %%

# %%
# Do more rounds of diffusion, over larger time steps
for _ in range(5):
    bio.diffuse(total_duration=400, time_step=0.025)
    bio.visualize_system(show=True)

# %%
bio.system_heatmaps()

# %% [markdown]
# #### We're now close to equilibrium

# %%

# %% [markdown]
# ### Scrutinize the changes with time, at bins increasingly further away from the transient peak of bin 50

# %%
bio.plot_history_single_bin(title_prefix="Bin with the concentration injection.", bin_address=50)

# %%
bio.plot_history_single_bin(title_prefix="Bin very close to the location of the concentration injection.", bin_address=48)

# %%
bio.plot_history_single_bin(title_prefix="Bin relatively far from the location of the concentration injection.", bin_address=25)

# %%
bio.plot_history_single_bin(title_prefix="Bin also relatively far from the location of the concentration injection (but on opposite side).", 
                            bin_address=0)

# %%
bio.plot_history_single_bin(title_prefix="Bin quite far from the location of the concentration injection.", bin_address=100)

# %%
bio.plot_history_single_bin(title_prefix="Bin very far from the location of the concentration injection.", bin_address=200)

# %%
bio.plot_history_single_bin(title_prefix="Bin hugely far from the location of the concentration injection.", bin_address=400)

# %% [markdown]
# # Notice how faraway locations (such as bin 400) barely register that the distant transient ever happened!

# %% [markdown]
# #### **VARIATION:**   
# Transients that never make it far from their origin, because of _chemical reactions consuming them_, are explored in the experiment `1D/reaction_diffusion/transient_getting_mopped_up`

# %%
