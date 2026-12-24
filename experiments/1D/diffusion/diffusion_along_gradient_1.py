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
# ## Diffusion of a bell-shaped initial concentration along an initial gradient
# A single chemical, whose initial concentration is a mix of a bell shape and a gradient.   
# Contrary to perhaps an intuition of a "pile sliding down a sand dune as a unit", the concentration peak
# remains in place, and simply spreads out from there: reminiscent of an ice cream dropped on the floor!

# %% [markdown]
# ### TAGS :  "diffusion 1D"

# %%
LAST_REVISED = "May 3, 2025"
LIFE123_VERSION = "1.0.0rc3"       # Library version this experiment is based on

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
chem_data = SpeciesRegistry(ids="A", diffusion_rate=10.)

bio = BioSim1D(n_bins=200, species_registry=chem_data)

# %%
# Set up the initial bell-shape concentration, with the peak close to one end of the system
bio.inject_bell_curve(chem_label="A", center=0.25, sd=0.1, amplitude=20., bias=0)

# %%
# Visualize the system state so far
bio.visualize_system(title_prefix="Preparations in progress")

# %%
# Show as heatmap
bio.system_heatmaps(title_prefix="Preparations in progress")

# %%
# Complete the initial-system preparation by adding a gradient slanting to the right
bio.inject_gradient("A", conc_left = 50., conc_right = 0.)

# %%
# Visualize the complete initial state
bio.visualize_system()

# %%
# Do several round of diffusion, over relatively small times
for _ in range(5):
    bio.diffuse(total_duration=20, n_steps=1000)
    bio.visualize_system(show=True)

# %%
# Do more rounds of diffusion, over large times spans
for _ in range(9):
    bio.diffuse(total_duration=300, n_steps=10000)
    bio.visualize_system(show=True)

# %%
# Show as heatmap
bio.system_heatmaps()

# %% [markdown]
# The system is **approaching equilibrium** at a value a little less than 45.   
#
# That's consisten with the contribution from:  
# 1) a slightly truncated bell curve (whose total un-truncated area underneath is 1, multiplied by the "amplitude" factor of 20)
# 2) the 50-0 gradient (with average value 25)

# %%
