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
# # **Ordered Bi-Bi Enzyme Kinetics**
# ### A minimalist demonstration of Life123's experimental, coarse-grained `ordered bi-bi` model.
#
# We simulate the reduction of pyruvate to lactate by **lactate dehydrogenase (LDH)**:
#
# `NADH + Pyruvate -> NAD+ + Lactate`
#
# LDH binds NADH first and pyruvate second.  The proton normally appearing
# in the biochemical equation is omitted here because the reaction is treated
# at buffered, approximately fixed pH.
#
# **No explicit enzyme-bound intermediates are simulated.**  The model uses a
# single coarse-grained rate law and is intentionally irreversible.
#
# This experiment is intended as a quick-start demonstration;
# it is not a quantitative reconstruction of a particular LDH preparation.
# %% [markdown]
# ### TAGS :  "quick-start", "uniform compartment", "enzymes"

# %%
LAST_REVISED = "Dec. 20, 2026"
LIFE123_VERSION = "1.0.0rc9"     # Library version this experiment is based on

# %%
#import set_path            # Using MyBinder?  Uncomment this before the next cell!
                            # Importing this module will add the project's home directory to sys.path
# %%
#import sys, os
#os.getcwd()
#sys.path.append("C:/some_path/my_env_or_install")   # CHANGE to the folder containing your venv or libraries installation!
# NOTE: If the imports below can't find a module, uncomment the lines above, or try:  import set_path

from life123 import check_version, SpeciesRegistry, ReactionSimulator, PlotlyHelper

# %%
check_version(LIFE123_VERSION)    # To check compatibility

# %% [markdown]
# ## Initialize the System

# %%
# Instantiate the simulator and specify the chemical species.
# Concentrations in this experiment are expressed in mM
chem_data = SpeciesRegistry(ids=["NADH", "Pyruvate", "NAD+", "Lactate", "LDH"])

# %%

# %% [markdown]
#

# %% [markdown]
# # Part 1  
# #### Here we're using the Life123 *chemistry-aware* "Heun" (aka "improved Euler") solver. 
# #### In Part 2, we'll repeat the experiment with SciPy's adaptive RK45 integrator

# %%
sim_1 = ReactionSimulator(species_registry=chem_data, method="heun", preset="mid")

# %% [markdown]
# ## Define the ordered Bi-Bi reaction
#
# The experimental model uses the rapid-equilibrium approximation:
#
# `v = kcat * E_total * [A] * [B] / (K_A*K_B + K_B*[A] + [A]*[B])`
#
# Binding order for LDH in the pyruvate-reduction direction:
#
# 1. NADH binds to free enzyme.
# 2. Pyruvate binds to the LDH-NADH complex.
# 3. The ternary complex produces NAD+ and lactate, releasing the enzyme.
#
# The first listed non-catalyst reactant is therefore NADH (substrate A),
# and the second is Pyruvate (substrate B).
#
# %%
# Literature anchor: Plasmodium falciparum LDH has been reported with
# kcat = 96 s^-1, KM(NADH) = 11 +/- 2 uM, and KM(pyruvate) = 55 +/- 7 uM
# at pH 7.5 (see the source note below).
#
# The coarse-grained model instead requires rapid-equilibrium dissociation
# constants K_A and K_B.  KM values are NOT generally equal to dissociation
# constants.  Here, K_A and K_B are illustrative values on the same scale as
# the reported KM values; this is not a fitted or validated PfLDH parameter set.

kinetic_parameters = {
    "kcat": 96.,       # 1/s
    "K_A": 0.011,      # mM; illustrative first-binding dissociation constant
    "K_B": 0.055       # mM; illustrative second-binding dissociation constant
}

# %%
sim_1.add_reaction(reactants=["NADH", "Pyruvate", "LDH"],
                   products=["NAD+", "Lactate", "LDH"],
                   reaction_model="ordered bi-bi",
                   kinetic_parameters=kinetic_parameters)

sim_1.describe_reactions()

# %% [markdown]
# ## Set the initial concentrations
#
# The enzyme is present at a low concentration relative to either substrate.
# The chosen values yield a moderate, readily observable reaction over tens
# of seconds, without requiring extreme concentrations or rate constants.

# %%
initial_concentrations = {
    "NADH": 0.20,       # mM (200 uM)
    "Pyruvate": 0.50,   # mM (500 uM)
    "NAD+": 0.0,        # mM
    "Lactate": 0.0,     # mM
    "LDH": 0.00005      # mM (0.05 uM = 50 nM total active enzyme)
}

# %%
sim_1.set_conc(initial_concentrations)
sim_1.describe_state()

# %%
# Inspect the initial rate predicted by the model's coarse-grained equation.
A0 = initial_concentrations["NADH"]
B0 = initial_concentrations["Pyruvate"]
E_total = initial_concentrations["LDH"]
K_A = kinetic_parameters["K_A"]
K_B = kinetic_parameters["K_B"]
kcat = kinetic_parameters["kcat"]

initial_rate = kcat * E_total * A0 * B0 / (K_A * K_B + K_B * A0 + A0 * B0)
print(f"Initial rate: {initial_rate:.4f} mM/s")

# %% [markdown]
# We'll confirm the above value, further down

# %%

# %% [markdown]
# ## Run the reaction

# %%
sim_1.single_compartment_react(duration=55)

# %%
sim_1.get_history()

# %%

# %% [markdown]
# ## Plot the concentration changes
#
# NADH and pyruvate are consumed in a 1:1 ratio, while NAD+ and lactate are
# produced in a 1:1 ratio.  The catalyst concentration remains unchanged.

# %%
sim_1.plot_history(show_intervals=True,
                  title_prefix="Catalyzed by LDH (lactate dehydrogenase)")

# %%

# %% [markdown]
# ## Plot the rates

# %%
rates_1 = sim_1.get_rate_history()
rates_1

# %% [markdown]
# Notice that the initial rate, **4.300883e-03** mM/s , matches the value we manually computed earlier

# %%
PlotlyHelper.plot_pandas(df=rates_1, 
                         title="Reaction rate over time",
                         x_var="SYSTEM TIME", fields="rxn0_rate", 
                         x_label="time", y_label="Rate (mM/s)")


# %%

# %% [markdown]
# ## Source and interpretation notes
#
# * Binding order: LDH binds NADH before pyruvate. See the review of the LDH
#   mechanism in *Biochemistry: Lactate Dehydrogenase* (NCBI Bookshelf), and
#   the structural/mechanistic discussion in the paper *On the Pathway of
#   Forming Enzymatically Productive Ligand-Protein Complexes in Lactate
#   Dehydrogenase* (PMCID: PMC2440432).
# * Kinetic anchor: the PfLDH study reports kcat = 96 s^-1 and apparent KM
#   values of 11 uM (NADH) and 55 uM (pyruvate):
#   https://doi.org/10.1111/j.1742-4658.2007.05808.x
# * Model limitation: the present `ordered bi-bi` implementation is an
#   irreversible initial-rate approximation. It does not model product
#   inhibition, reverse flux, pH dynamics, or explicit enzyme-bound states.
#   Its K_A and K_B are dissociation-constant parameters, not Michaelis
#   constants; the numerical values above are illustrative rather than a
#   claim of a fitted kinetic model for PfLDH.

# %%

# %%

# %% [markdown]
# # Part 2  
# #### Repeating the same experiment with SciPy's adaptive RK45 integrator.   
# We'll move thru more quickly this time

# %%
sim_2 = ReactionSimulator(species_registry=chem_data, method="RK45")

# %%
sim_2.add_reaction(reactants=["NADH", "Pyruvate", "LDH"],
                   products=["NAD+", "Lactate", "LDH"],
                   reaction_model="ordered bi-bi",
                   kinetic_parameters=kinetic_parameters)

sim_2.describe_reactions()

# %%
sim_2.set_conc(initial_concentrations)
sim_2.describe_state()

# %%

# %% [markdown]
# ## Run the reaction

# %%
sim_2.single_compartment_react(duration=55, rtol=1e-4, atol=1e-7)

# %%
sim_2.get_history()

# %%
sim_2.plot_history(show_intervals=True,
                   title_prefix="Catalyzed by LDH (lactate dehydrogenase)")

# %%

# %% [markdown]
# ## Plot the rates

# %%
rates_2 = sim_1.get_rate_history()
rates_2

# %%
PlotlyHelper.plot_pandas(df=rates_2, 
                         title="Reaction rate over time",
                         x_var="SYSTEM TIME", fields="rxn0_rate", 
                         x_label="time", y_label="Rate (mM/s)")



# %%

# %%

# %% [markdown]
# # Part 3
# ## A cautionary note about generic ODE solvers
#
# Part 1 used Life123's **chemistry-aware Heun solver** ; Part 2 uses SciPy's
# **general-purpose RK45 solver.**  With the same reaction, kinetic parameters,
# and initial concentrations, the two methods now produce very similar,
# physically sensible trajectories.
#
# There is a lesson behind this apparent agreement.  Before we added a small
# *domain guard* to `OrderedBiBi_Model.rate()`, RK45 could take the simulation
# badly off course: NADH's **concentration became negative**, and the computed reaction rate
# continued to drive the reaction forward.  The problem was caused by the behavior of
# the rate equation when RK45 evaluated it at *intermediate trial states*
# outside its physical domain.
#
# The rate law being used here is:
#
# `v = kcat * E_total * A * B / (K_A*K_B + K_B*A + A*B)`
#
# where `A` and `B` are the two substrate concentrations.  For nonnegative
# concentrations, the denominator is positive.  But if a numerical solver
# probes negative trial concentrations, the denominator can approach or cross
# zero.  The formula is then being evaluated outside the domain for which this
# model is intended, and can return misleading values.  In this example, that
# allowed RK45 to cross into an unphysical branch without its usual local-error
# estimate detecting the problem.
#
# We protected the rate calculation with this simple guard:
#
# ```python
# if A_conc <= 0.0 or B_conc <= 0.0 or E_total <= 0.0:
#     return 0.0
# ```
#
# This prevents the rate law from being evaluated in that invalid region.  With
# the guard in place, RK45 follows the expected trajectory and agrees closely
# with the chemistry-aware Heun result.
#
# **The broader lesson:** general-purpose ODE solvers control numerical error;
# they do not automatically enforce chemical admissibility.  A solver can
# satisfy its own error tolerance while visiting an impossible intermediate
# state.  Here, the model-level guard protects this particular rate law; it is
# not a general guarantee that an external solver will preserve nonnegative
# concentrations for every reaction model.  Life123's native Forward Euler
# and Heun solvers provide an additional, solver-level safeguard by rejecting
# inadmissible tentative steps and retrying with a smaller step when operating
# in variable-step mode.


# %%
