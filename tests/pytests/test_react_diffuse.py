from life123.species_registry import SpeciesRegistry
from life123.reaction_simulator import ReactionSimulator
from life123.react_diffuse import ReactDiffuse
from life123.species_index_map import SpeciesIndexMap
from life123.bio_sim_1d import BioSim1D
from life123.bio_sim_2d import BioSim2D
from life123.bio_sim_3d import BioSim3D



def test_constructor():
    rd0 = ReactDiffuse(type="uniform")

    assert type(rd0.module) == ReactionSimulator
    assert type(rd0.species_registry) == SpeciesRegistry
    assert type(rd0.index_species) == SpeciesIndexMap

    assert rd0.species_registry.get_all_species_ids() == []
    assert rd0.index_species.number_of_mapped_species() == 0

    """
    sr = SpeciesRegistry(n_species=3)
    rd1 = ReactDiffuse(type="1d", species_registry=sr, n_bins=2)

    assert type(rd1.module) == BioSim1D
    assert type(rd1.species_registry) == SpeciesRegistry
    assert type(rd1.index_species) == SpeciesIndexMap

    assert rd1.species_registry.get_all_species_ids() == ["A", "B", "C"]
    assert rd1.index_species.number_of_mapped_species() == 3
    """
