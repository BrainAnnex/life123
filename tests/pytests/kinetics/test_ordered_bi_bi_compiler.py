import numpy as np

from life123.reactions import ReactionDefinition
from life123.species_registry import SpeciesRegistry


def test_ordered_bi_bi_compiler_integration():
    species = SpeciesRegistry(ids=["A", "B", "P", "Q", "E"])
    definition = ReactionDefinition(
        reactants=["A", "B", "E"],
        products=["P", "Q", "E"],
        species_registry=species,
        reaction_model="ordered bi-bi",
        kinetic_parameters={"kcat": 4.0, "K_A": 2.0, "K_B": 3.0},
    )

    assert len(definition.sim_reactions) == 1
    sim_rxn = definition.sim_reactions[0]
    assert sim_rxn.model.name == "ordered bi-bi"
    assert sim_rxn.model.A == "A"  # First listed substrate binds first
    assert sim_rxn.model.B == "B"

    rate = sim_rxn.determine_reaction_rate(
        conc_dict={"A": 6.0, "B": 5.0, "E": 0.5}
    )
    assert np.isclose(rate, 60.0 / 54.0)
