import pytest
import numpy as np
from life123.scipy_ode_solver import ScipyODE_Solver
from life123.species_index_map import SpeciesIndexMap
from life123.reaction_registry import ReactionRegistry
from life123.species_registry import SpeciesRegistry


def test_CONSTRUCTOR():
    rxn_reg = ReactionRegistry()
    species_map = SpeciesIndexMap()
    solver = ScipyODE_Solver(reaction_registry=rxn_reg, species_index_map=species_map)

    assert solver.reaction_registry == rxn_reg
    assert solver._registry_version == 0
    assert solver.species_ids == ()
    assert solver.species_to_index == {}
    assert solver.reactions == ()
    assert solver.stoichiometric_matrix.shape == (0, 0)
    assert solver._reaction_species == ()

    # Add a single species; still no reactions
    species_map.add_single_species("X")
    solver = ScipyODE_Solver(reaction_registry=rxn_reg, species_index_map=species_map)

    assert solver.reaction_registry == rxn_reg
    assert solver._registry_version == 0
    assert solver.species_ids == ("X", )
    assert solver.species_to_index == {"X": 0}
    assert solver.reactions == ()
    assert solver.stoichiometric_matrix.shape == (1, 0)
    print(solver.stoichiometric_matrix)
    assert solver._reaction_species == ()
