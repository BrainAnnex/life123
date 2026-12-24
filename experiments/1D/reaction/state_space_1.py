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
# ### One-bin A <-> 3B reaction, taken to equilibrium.  
# #### A HYPOTHETICAL scenario with 1st-order kinetics in both directions.  
# ### Examine State Space trajectory, using [A] and [B] as state variables
#
# Based on experiment `1D/reaction/reaction_2`
#
# Diffusion not applicable (just 1 bin).
#
# This is the 1D version of the single-compartment reaction by the same name.

# %% [markdown]
# ### TAGS :  "reactions 1D"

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

from life123 import check_version, ReactionSimulator, BioSim1D, PlotlyHelper, Custom_Model

import plotly.express as px

# %%
check_version(LIFE123_VERSION)

# %%

# %%
# Initialize the system.  NOTE: Diffusion not applicable (just 1 bin)
sim = ReactionSimulator()


# HYPOTHETICAL reaction A <-> 3B , with 1st-order kinetics in both directions
sim.add_reaction(reactants="A", products=[(3,"B")],
                 reaction_model="custom",
                 kinetic_parameters={"kF": 5., "kR": 2., "rate_function": Custom_Model.kinetic_rate_first_order})

sim.describe_reactions()

# %%
bio = BioSim1D(n_bins=1, reaction_simulator=sim)

bio.set_uniform_concentration(chem_label="A", conc=10.)
bio.set_uniform_concentration(chem_label="B", conc=50.)

bio.describe_state()

# %%

# %%
# Let's enable history - by default for all chemicals and all bins (we're only using one)
bio.enable_history(take_snapshot=True, caption="Initial setup")

# %%
bio.get_bin_history(bin_address=0)

# %%

# %%

# %% [markdown]
# ### To equilibrium

# %%
# Using smaller steps that in experiment reaction_2, to avoid the initial overshooting
bio.react(time_step=0.05, n_steps=10)

# %%
bio.describe_state()

# %%
bio.get_bin_history(bin_address=0)

# %% [markdown]
# # Plots of changes of concentration with time

# %%
bio.plot_history_single_bin(bin_address=0, 
                            title_prefix="Reaction A <-> 3B")

# %%

# %% [markdown]
# ## Same data, but shown differently

# %%
df = bio.get_bin_history(bin_address=0)

# %%
fig0 = px.line(data_frame=df, x="A", y="B", 
              title="State space of reaction A <-> 3B : [A] vs. [B]",
              color_discrete_sequence = ['#C83778'],
              labels={"value":"concentration", "variable":"Chemical"})
fig0.show()

# %%
# Now show the individual data points

df['SYSTEM TIME'] = round(df['SYSTEM TIME'], 2)    # To avoid clutter from too many digits, in the column

fig1 = px.scatter(data_frame=df, x="A", y="B",
                  title="Trajectory in State space: [A] vs. [B]",
                  hover_data=['SYSTEM TIME'])

fig1.update_traces(marker={"size": 6, "color": "#2FAC74"})    # Modify the style of the dots

# Add annotations (showing the System Time value) to SOME of the points, to avoid clutter
for ind in df.index:
    label = df["SYSTEM TIME"][ind]
    if ind == 0:
        label = f"t={label}"
        
    label_x = ind*16
    label_y = 20 + ind*8    # A greater y value here means further DOWN!!
        
    if (ind <= 3) or (ind%2 == 0):
        fig1.add_annotation(x=df["A"][ind], y=df["B"][ind],
                            text=label,
                            font=dict(
                                size=10,
                                color="grey"
                            ),
                            showarrow=True, arrowhead=0, ax=label_x, ay=label_y, arrowcolor="#b0b0b0",
                            bordercolor="#c7c7c7")

fig1.show()

# %%

# %%
# Combine the two above plots, 
# while using the layout of fig1 (which includes the title and annotations)

PlotlyHelper.combine_plots(fig_list = [fig0, fig1], layout_index=1, 
                           line_labels=["State space", "Trajectory"])

# %% [markdown]
# ### Note how the trajectory is progressively slowing down towards the dynamical system's "attractor" (equilibrium state of the reaction)

# %%
