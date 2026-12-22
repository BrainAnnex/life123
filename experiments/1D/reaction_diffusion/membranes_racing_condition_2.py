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
# ### A species that can cross membranes, if not diffusing fast enough thru the length of a compartment, will get converted by a compartment enzyme into a form that cannot cross membranes, and thus gets trapped inside.  
#
# As in experiment `membranes_racing_condition_1`, **a racing condition between diffusion and reaction.**   
# Like before, the "window of opportunity to escape" closes fast!  
# This time, however, the initial concentration of `A` is outside the compartment, and the reaction is an enzyme-catalyed `A + E -> B + E` .  The enzyme `E` cannot cross membranes.   
#
# If, metaphorically speaking, we think of `A` as a "traveler", then:
#
# #### SCENARIO 1 (*"The Hotel California"*) - `A` diffuses so **slowly** that, in its journey across the compartment, it "falls under the spell of the enzyme" (gets converted into a form `B` that cannot cross membranes), and thus **"can never leave"**...
#
# #### SCENARIO 2 (*"Ulysses' escape"*) - `A` diffuses so **fast** that it **"stays a step ahead of trouble"**, and is largely out of the compartment  prior to getting entangled into it by the "magic spell" (reaction) that would have "trapped it into the island"
#
# **Recommended background:**  
#
# * experiment `1D/reaction_diffusion/membranes_racing_condition_1`

# %% [markdown]
# ### TAGS : "reactions 1D", "diffusion 1D", "membranes 1D"

# %%
LAST_REVISED = "Dec. 22, 2026"
LIFE123_VERSION = "1.0.0rc9"       # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before running the next cell!
                            # Importing this module will add the project's home directory to sys.path

# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If any of the imports below can't find a module, uncomment the lines above, or try:  import set_path
 
from life123 import check_version, BioSim1D, SpeciesRegistry, ReactionRegistry, ReactionSimulator

# %%
check_version(LIFE123_VERSION)

# %%

# %% [markdown]
# ## Initialize the Species Data and the Reactions.  
# ### They will be RE-USED (except for a change in the diffusion rate of `A`) in both scenarios

# %%
# Initialize the chemical data.  
# The enzyme `E`, typically a large molecule, is given a relatively sall diffusion rate (not too important,
# because of our initial condition later, of `E` already uniformly diffused)
# We'll let the simulator estimate a diffusion rate constant for `EU` (so, passing None for now)
chem_data = SpeciesRegistry(ids=["U", "L", "E", "EU*", "P", "UP"],
                            diffusion_rate=[200., 250., 80.,  0, 120.,   90.],  # The diffusion rate of `U` will later be increased in scenario 2
                            plot_color=["red", "green", "violet", "darkturquoise", "gold", "black"])

# %%
chem_data.as_dataframe()

# %%
rxns = ReactionRegistry(species_registry=chem_data)

# Add enzymatic reaction U + E -> L + E  (to be simulated as 2 mass-action reactions)
rxns.add_reaction(reactants=["U", "E"], products=["L", "E"],
                  reaction_model="single substrate mechanism",
                  kinetic_parameters={"k1_F": 10., "k1_R": 2., "k2_F": 50.})

# Add reaction U + P  <-> UP
rxns.add_reaction(reactants=["U", "P"], products="UP",
                  kinetic_parameters={"kF": 20., "kR": 1.})
    
rxns.describe_reactions()

# %%

# %%

# %% [markdown]
# # SCENARIO 1 - `U` diffuses slowly, relatively to the Enzymatic reaction `U + E -> L + E`

# %% [markdown]
# ### Initialize the 1D System, including Membranes

# %%
sim = ReactionSimulator(reaction_registry=rxns)

# %%
bio = BioSim1D(n_bins=30, reaction_simulator=sim)

# %%
bio.species_index_map

# %%
bio.membranes().set_membranes(membranes=[ (11, 21) ])
bio.membranes().membrane_list

# %%
# We'll use 1/2 of the diffusion rate of `A` as its membrane permeability (by passive transport)
# The conversion product `B` and the enzyne `E`, by constrast, keep their default 0 permeability (i.e., can't cross membranes)
bio.membranes().change_permeability("U", 50.)

# %%
bio.membranes().show_permeability()   # Values not shown mean 0


# %%

# %% [markdown]
# ### Initialize the initial concentrations

# %%
# Turning into into a function, for convenience of later re-using

def initialize_initial_concs():
    # Set up the initial bell-shape concentration of `U` ("Ulysses"), 
    # with a narrow peak close to the left end of the system,
    # centered at bin 5
    bio.inject_bell_curve(chem_label="U", center_bin=5, sd=0.05, max_amplitude=200., bias=0., clip=(0,9))

    # The enzyme `E`, by contrast, is uniformly distributed within the membranes of the 1st (and only) compartment
    bio.set_compartment_uniform_concentration(compartment_id=0, chem_label="E", conc=15.)

    # Set up the initial bell-shape concentration of `P` ("Penelope"), 
    # with a narrow peak close to the right end of the system, at bin 25
    bio.inject_bell_curve(chem_label="P", center_bin=25, sd=0.05, max_amplitude=30., bias=0., clip=(21,29))
    #for bin in range(21, 30):
        #bio.set_bin_conc(bin_address=bin, conc=10, chem_label="P")


# %%
initialize_initial_concs()

# %%

# %%
# Show as heatmap (including the membranes, shown in brown)
bio.system_heatmaps(title_prefix="Initial strong, localized transient of chemical `U` (membranes shown in brown)")

# %%

# %% [markdown]
# ### The initial transient of `U` is localized to the left of the compartment that spans the space between bins 10 and 20  
# The enzyme `E` is uniformly localized in that compartment.  
# `L`, `UP` and the reaction intermerdiate `EU` are not present anywhere.  
# `P` is localized to the right of the compartment (but, unlike `U` can't cross membranes)

# %%
# Visualize the system state so far
bio.visualize_system(title_prefix=["Initial strong, localized transient of chemical `U` (membranes shown in brown).", 
                                   "Notice that the enzyme `E` is found inside the compartment"])

# %%
df = bio.describe_state()
df

# %%
df[df.columns[4:24]]  # Zoom in where the action is

# %%

# %% [markdown]
# ### Request history-keeping for some bins

# %%
# Request to save the concentration history 
# at the bin with the initial concentration injection, on the left of the system, 
# plus 2 bins inside the compartment, and one on the far side on the right
bio.enable_history(bins=[5,11,15,25], frequency=30, take_snapshot=True)     

# %%

# %%

# %% [markdown]
# ## Start the simulation of the reaction-diffusion

# %%
# The first round of reaction-diffusion, over a small time duration
bio.react_diffuse(total_duration=0.05, fraction_max_step=0.5, show_status=True);

# %%
bio.visualize_system(title_prefix=["The transient `U` starts diffusing into the compartment, and turning into `L` by `U + E -> L + E` ",
                                   "Notice the production of `L`, which can't cross the membranes"])

# %% [markdown]
# At this point, some of the enzyme `E` is in the form of the intermediate `EU`, especially in the left of the compartment (near bin 11), where `U` is diffusing in from the left, and initiating the reaction

# %%
# SAME IN HEATMAP VIEW
bio.system_heatmaps(title_prefix=["The transient `U` starts diffusing into the compartment, and turning into `B` by `A + E -> B + E`"])

# %%

# %% [markdown]
# ### Let's continue the reaction-diffusion

# %%
bio.react_diffuse(total_duration=0.05, fraction_max_step=0.5, show_status=True)
bio.visualize_system()

# %%
bio.react_diffuse(total_duration=0.1, fraction_max_step=0.5, show_status=True)
bio.visualize_system(title_prefix="Here we turned off the curve smoothing in the plot!", smoothed=False)

# %%
bio.react_diffuse(total_duration=0.2, fraction_max_step=0.5, show_status=True)
bio.visualize_system(smoothed=False)

# %%
bio.react_diffuse(total_duration=0.2, fraction_max_step=0.5, show_status=True)
bio.visualize_system(smoothed=False)

# %%
bio.react_diffuse(total_duration=1, fraction_max_step=0.5, show_status=True)
bio.visualize_system(smoothed=False)

# %%
bio.react_diffuse(total_duration=0.9, fraction_max_step=0.5, show_status=True)
bio.visualize_system(smoothed=False)

# %% [markdown]
# ### `U` is crossing to some extent the nearby left membrane, but not making it in time to reach the right membrane, before getting consumed   

# %%
bio.system_heatmaps()

# %%

# %% [markdown]
# ### Now, let's look at a few individual bins, and their concentration change with time

# %%
bio.plot_history_single_bin(title_prefix=["Diffusion, membrane passive transport, and reaction `U + E -> L + E`",
                                          "Time evolution at bin where the transient originates."], 
                            bin_address=5)

# %%
bio.plot_history_single_bin(title_prefix=["Time evolution inside the compartment, at the very left of it"], 
                            bin_address=11)

# %% [markdown]
# ### Notice the arrival of `U`, albeit short-lasting.  Also notice the transient buildup of the intermediary `EU` (and its corresponding transient dip in `E`)

# %%
bio.plot_history_single_bin(title_prefix=["Time evolution at a bin in the middle of the compartment"], 
                            bin_address=15)

# %% [markdown]
# ### `U` enters the compartment from the left (bin 11), thru passive transport across the membrane), but barely has a chance to diffuse even to the middle of the compartment (bin 15) because of its quick conversion to `L`

# %%
bio.plot_history_single_bin(title_prefix=["Time evolution several bins to the right of the compartment"], 
                            bin_address=25)

# %% [markdown]
# ## Only PUNY amounts of `U` ever reach the faraway bins to the right of the compartment!

# %%

# %%

# %%

# %% [markdown]
# # SCENARIO 2 - `U` diffuses quickly
# Let's repeat, starting like before, but with a much higher diffusion rate of `U`

# %%
sim_2 = ReactionSimulator(reaction_registry=rxns)

# %%
# Initial conditioned just like before, with same reaction, membrane layout and concentrations

bio = BioSim1D(n_bins=30, reaction_simulator=sim_2)

bio.membranes().set_membranes(membranes=[ (11, 21) ])

# %%
# All same as in scenario 1
initialize_initial_concs()

# %%
# 15 times faster diffusion rate of 'A', and of its membrane permeability, than before

chem_data.set_value(species_id="U", field_name="diffusion_rate", value=3000)

bio.membranes().change_permeability("U", 750.)                 # **** x15 from scenario 1 

# %%
chem_data.as_dataframe()   # Notice that the plot_color for `EA` was automatically-assigned earlier

# %%
bio.membranes().membrane_list

# %%
bio.membranes().show_permeability()   # Values not shown mean 0

# %%

# %%
# Request to save the concentration history 
# at the bin with the initial concentration injection, on the left of the system, 
# plus 2 bins inside the compartment, and one on the far side on the right
bio.enable_history(bins=[5,11,15,25], frequency=30, take_snapshot=True)    

# %%

# %%

# %%
# Visualize the system state so far
bio.visualize_system(title_prefix=["Initial strong, localized transient of chemical `U` (membranes shown in brown).", 
                                   "Notice that the enzyme `E` is found inside the compartment"])

# %%

# %% [markdown]
# ### Repeat the simulation

# %%
# The first round of reaction-diffusion, over a small time duration
bio.react_diffuse(total_duration=0.05, fraction_max_step=0.5, show_status=True)
bio.visualize_system(title_prefix=["The transient `U` starts diffusing into the compartment, and turning into `L` by `U + E -> L + E` ",
                                   "Notice the production of `L`, which can't cross the membranes"])

# %%
# SAME IN HEATMAP VIEW
bio.system_heatmaps(title_prefix=["The transient `A` starts diffusing into the compartment, and turning into `B` by `A + E -> B + E`"])

# %%

# %% [markdown]
# ### Let's continue the reaction-diffusion

# %%
bio.react_diffuse(total_duration=0.05, fraction_max_step=0.5, show_status=True)
bio.visualize_system()

# %%
bio.react_diffuse(total_duration=0.1, fraction_max_step=0.5, show_status=True)
bio.visualize_system(title_prefix="Here we turned off the curve smoothing in the plot!",smoothed=False)

# %%
bio.react_diffuse(total_duration=2.3, fraction_max_step=0.5, show_status=True)
bio.visualize_system(smoothed=False)

# %%
bio.system_heatmaps()

# %%

# %% [markdown]
# ### Now, let's look at a few individual bins, and their concentration change with time

# %%
bio.plot_history_single_bin(title_prefix=["Diffusion, membrane passive transport, and reaction `U + E -> L + E`",
                                          "Time evolution at bin where the transient originates."], 
                             bin_address=5)

# %%
bio.plot_history_single_bin(title_prefix=["Time evolution inside the compartment, at the very left of it"], 
                            bin_address=11)

# %%
bio.plot_history_single_bin(title_prefix=["Time evolution at a bin in the middle of the compartment"], 
                            bin_address=15)

# %%
bio.plot_history_single_bin(title_prefix=["Time evolution several bins to the right of the compartment"], 
                            bin_address=25)

# %%
