import numpy as np
from scipy.integrate import solve_ivp

from life123.reaction_registry import ReactionRegistry
from life123.species_index_map import SpeciesIndexMap



class ScipyODE_Solver:
    """
    Use SciPy's general-purpose ODE integrators to simulate
    a reaction network represented by a ReactionRegistry.
    """

    def __init__(self,
                 reaction_registry: ReactionRegistry,
                 species_index_map: SpeciesIndexMap):

        self.reaction_registry = reaction_registry      # Object of type "ReactionRegistry"

        # Keep track of the registry version used to compile this solver
        # An integer that represents a "mutation counter update" in the Reaction Registry
        self._registry_version = reaction_registry.version

        # Snapshot the species ordering used by the concentration vector
        self.species_ids = tuple(species_index_map.index_to_species)    # EXAMPLE: ("X", "A", "B")

        self.species_to_index = {
            species_id: i
            for i, species_id in enumerate(self.species_ids)
        }   # EXAMPLE: {"X": 0, "A": 1, "B": 2}

        # Snapshot the simulation reactions, preserving their original order
        # Tuple of `SimulationReaction` objects
        self.reactions = tuple(reaction_registry.get_all_reactions())

        # Obtain the existing Life123 stoichiometric matrix
        # The matrix has the form (rows: species) x (columns: reactions)
        self.stoichiometric_matrix = reaction_registry.get_stoichiometric_matrix(
            species_index_map=species_index_map
        )

        # Make sure the registry wasn't modified during initialization
        if reaction_registry.version != self._registry_version:
            raise RuntimeError(
                "ScipyODE_Solver instantiation: ReactionRegistry was modified during ScipyODE_Solver initialization"
            )

        expected_shape = (len(self.species_ids), len(self.reactions))

        if self.stoichiometric_matrix.shape != expected_shape:
            raise ValueError(
                f"ScipyODE_Solver instantiation: Unexpected stoichiometric matrix shape "
                f"{self.stoichiometric_matrix.shape}; expected {expected_shape}"
            )

        # Precompile the species/index pairs needed by each reaction's kinetic model.
        # This includes catalysts, which are needed for rate calculations even though
        # they do not appear in the stoichiometric matrix
        # EXAMPLE:
        #    (
        #        {"A": 1, "B": 12, "C": 4},     # Reaction 0
        #        {"C": 4, "D": 0}               # Reaction 1
        #    )

        # NOTE about catalysts:
        #   For a catalyzed reaction such as A + E -> B + E
        #   E is catalyst.  Consequently:
        #       * E does not appear in the stoichiometric matrix.
        #       * E MUST appear in _reaction_species, because its concentration may be required by the kinetic model.
        self._reaction_species = []

        for rxn_idx, rxn in enumerate(self.reactions):

            involved_species = rxn.stoichiometry.get_all_species_ids()

            missing_species = sorted(
                involved_species.difference(self.species_to_index)
            )

            if missing_species:
                raise ValueError(
                    f"ScipyODE_Solver instantiation: Reaction {rxn_idx} references species {missing_species} "
                    f"that are absent from SpeciesIndexMap"
                )

            species_indices = { species_id : self.species_to_index[species_id]
                                    for species_id in sorted(involved_species)
                              }

            self._reaction_species.append(species_indices)

        self._reaction_species = tuple(self._reaction_species)



    def _check_registry_version(self):
        """
        Ensure that the reaction registry hasn't changed since initialization
        """

        if self.reaction_registry.version != self._registry_version:
            raise RuntimeError(
                "ReactionRegistry has been modified since ScipyODE_Solver "
                "was initialized. Re-create the solver to synchronize it."
            )



    def compute_derivatives(self, t, concentrations) -> np.ndarray:
        """
        Compute the instantaneous derivatives of all species concentrations.

        This is the function supplied to SciPy's solve_ivp().

        :param t:                 Current simulation time (required by SciPy).
                                  Currently unused: the Life123 kinetic models
                                  are autonomous (no explicit time dependence).

        :param concentrations:    1-D array of current species concentrations,
                                  in SpeciesIndexMap ordering.

        :return:                  1-D NumPy array of concentration derivatives,
                                  in the same species ordering.
        """

        self._check_registry_version()

        y = np.asarray(concentrations, dtype=float)

        if y.ndim != 1 or len(y) != len(self.species_ids):
            raise ValueError(
                f"Expected a 1-D concentration vector containing "
                f"{len(self.species_ids)} species; received shape {y.shape}"
            )

        # Calculate the instantaneous velocity of every reaction.
        reaction_rates = np.empty(len(self.reactions), dtype=float)

        for j, (rxn, species_indices) in enumerate(
                zip(self.reactions, self._reaction_species)):

            # Construct the concentration dictionary for this reaction.
            # species_indices is a dictionary: species ID -> vector index.
            conc_dict = {
                species_id: y[index]
                for species_id, index in species_indices.items()
            }

            # Determine this reaction's instantaneous net velocity.
            reaction_rates[j] = rxn.determine_reaction_rate(
                conc_dict=conc_dict
            )

        # Combine the reaction velocities into the system-wide
        # concentration derivatives
        return self.stoichiometric_matrix @ reaction_rates   #  Matrix multiplication



    def solve(self,
              initial_concentrations,
              t_span,
              method="RK45",
              t_eval=None,
              **solver_options):
        """
        Integrate the reaction network using scipy.integrate.solve_ivp().

        :param initial_concentrations: Initial concentration vector,
                                       in SpeciesIndexMap ordering.

        :param t_span:                Pair (t_start, t_end).

        :param method:                SciPy integration method.
                                      Default: "RK45".

        :param t_eval:                Optional array of requested output times.

        :param solver_options:        Additional solve_ivp() arguments,
                                      e.g. rtol, atol, max_step.

        :return:                      SciPy OdeResult object.
        """

        self._check_registry_version()

        y0 = np.asarray(initial_concentrations, dtype=float)

        if y0.ndim != 1 or len(y0) != len(self.species_ids):
            raise ValueError(
                f"Expected a 1-D initial concentration vector containing "
                f"{len(self.species_ids)} species; received shape {y0.shape}"
            )

        return solve_ivp(
            fun=self.compute_derivatives,
            t_span=t_span,
            y0=y0,
            method=method,
            t_eval=t_eval,
            **solver_options
        )
