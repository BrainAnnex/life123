"""
    life123
    ~~~~~~~

    Dynamical Modeling of Biological Systems

	https://Life123.science

    :copyright:     (c) 2022-2026 by Julian West and the Life123 project.
    :license:       MIT.  See LICENSE file for more details.
"""

__version__ = "1.0.0rc10"       # IN-PROGRESS


from life123.analytic_reaction_solver import AnalyticReactionSolver
from life123.bio_sim_1d import (System1D, Membranes1D, Diffusion1D, BioSim1D)
from life123.bio_sim_2d import (BioSim2D, Membranes2D)
from life123.bio_sim_3d import BioSim3D
from life123.collections import (
    CollectionTabular,
    CollectionArray,
    CollectionGeneric
)
from life123.diagnostics import Diagnostics
from life123.history import (
    HistoryBinConcentration,
    HistoryUniformConcentration,
    HistoryReactionRate
)
from life123.html_log import HtmlLog

from life123.ode_solvers.native_ode_solver import NativeODESolver
from life123.ode_solvers.scipy_ode_solver import ScipyODESolver

from life123.kinetics.mass_action_model import MassAction_Model
from life123.kinetics.mass_action_analysis import MassAction_Analysis
from life123.kinetics.mass_action_parameter_estimator import MassAction_Parameter_Estimator
from life123.kinetics.michaelis_menten_model import MichaelisMenten_Model
from life123.kinetics.ordered_bi_bi_model import OrderedBiBi_Model
from life123.kinetics.custom_model import Custom_Model

from life123.numerical import Numerical
from life123.random_reactions import RandomReactionNetwork
from life123.reaction_registry import ReactionRegistry
from life123.reaction_simulator import ReactionSimulator, ReactionStep, VariableTimeSteps
from life123.reactions import (
    ReactionThermodynamics,
    SimulationReaction,
    ReactionModelRegistry,
    ReactionDefinition
)
from life123.species_index_map import SpeciesIndexMap
from life123.species_registry import (Species, SpeciesRegistry, MacroMolecules)
from life123.stoichiometry import Stoichiometry
from life123.thermodynamics import ThermoDynamics
from life123.uniform_compartment import UniformCompartment
from life123.units import Unit

from life123.visualization.graphic_log import GraphicLog, DisplayNetwork
from life123.visualization.plotly_helper import PlotlyHelper
from life123.visualization.py_graph_visual import PyGraphVisual
from life123.visualization.colors import Colors


__all__ = [
    'GraphicLog',
    'DisplayNetwork',
    'PlotlyHelper',
    'PyGraphVisual',

    'AnalyticReactionSolver',
    'BioSim1D',
    'BioSim2D',
    'BioSim3D',
    'HtmlLog',
    'CollectionTabular',
    'CollectionArray',
    'CollectionGeneric',
    'Colors',
    'Diagnostics',
    'Diffusion1D',
    'HistoryBinConcentration',
    'HistoryUniformConcentration',
    'HistoryReactionRate',
    'MacroMolecules',

    'MassAction_Model', 'MichaelisMenten_Model', 'Custom_Model',
    'MassAction_Analysis', 'MassAction_Parameter_Estimator', 'OrderedBiBi_Model',

    'Membranes1D',
    'Membranes2D',

    'NativeODESolver',
    'ScipyODESolver',

    'Numerical',
    'RandomReactionNetwork',
    'ReactionDefinition',
    'ReactionRegistry',
    'ReactionSimulator',
    'ReactionThermodynamics',
    'SimulationReaction',
    'Species',
    'SpeciesIndexMap',
    'SpeciesRegistry',
    'Stoichiometry',
    'System1D',
    'ThermoDynamics',
    'VariableTimeSteps',
    'UniformCompartment',
    'Unit'
]



def version():
    return __version__


def check_version(expected :str, enforce=False) -> None:
    """
    Check the passed version number against the actual version number of this library

    :param expected:A string with the expected version number
    :param enforce: If True, a mismatch of versions will result in an Exception
    :return:        None
    """
    if __version__ == expected:
        print("OK")
    else:
        print(f"*** CAUTION: the installed version of the life123 library ({__version__}) "
              f"doesn't match the stated expected version ({expected}).\nIn case of errors, "
              f"change the installed library version, or modify your code to conform to the installed library."
              f"\nChangelog: https://life123.science/history\n\n")

        if enforce:
            raise Exception(f"Using version '{__version__}' instead of the expected version '{expected}'")
