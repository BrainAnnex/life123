import numpy as np
from scipy.integrate import solve_ivp

from life123.reaction_registry import ReactionRegistry
from life123.species_index_map import SpeciesIndexMap



class Scipy_ODE_Solver:
    """
    Use SciPy's general-purpose ODE integrators to simulate
    a reaction network represented by a ReactionRegistry.

    For more information:
        https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.integrate.solve_ivp.html
    """

    def __init__(self,
                 reaction_registry: ReactionRegistry,
                 species_index_map: SpeciesIndexMap):
        """

        :param reaction_registry:
        :param species_index_map:
        """
        # TODO: maybe, alternatively, accept a "ReactionSimulator" object as argument

        self.reaction_registry = reaction_registry      # Object of type "ReactionRegistry"

        # Keep track of the registry version used to compile this solver
        # An integer that represents a "mutation counter update" in the Reaction Registry
        self._registry_version = reaction_registry.version

        # Snapshot the species ORDERING used by the concentration vector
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


        # Ensure that every species involved in each reaction,
        # including catalysts, is represented in SpeciesIndexMap.
        for reaction_idx, rxn in enumerate(self.reactions):

            involved_species = rxn.stoichiometry.get_all_species_ids()  # A set

            missing_species = involved_species.difference(self.species_to_index.keys())

            if missing_species:
                raise ValueError(
                    f"ScipyODE_Solver instantiation: Reaction {reaction_idx} references species {sorted(missing_species)}, "
                    f"which are absent from the SpeciesIndexMap"
                )



    def _check_registry_version(self):
        """
        Ensure that the reaction registry hasn't changed since initialization
        """

        if self.reaction_registry.version != self._registry_version:
            raise RuntimeError(
                "ReactionRegistry has been modified since ScipyODE_Solver "
                "was initialized. Re-create the solver to synchronize it."
            )



    def compute_reaction_rates(self, concentrations: np.ndarray) -> np.ndarray:
        """
        Compute the instantaneous rates of all the registered simulation reactions.

        :param concentrations:    1-D array of current species concentrations,
                                  in SpeciesIndexMap ordering.
                                  (as stored in self.species_ids)

        :return:    1-D array of reaction rates, in ReactionRegistry ordering
        """

        self._check_registry_version()

        y = np.asarray(concentrations, dtype=float)
        # Converts an array-like input (such as a list, tuple, or existing array) into a NumPy ndarray
        # without making a copy in memory if the input is already a compatible ndarray.
        # Used to guarantee that a variable is a NumPy array,
        # while avoiding the performance and memory overhead of duplicating existing arrays

        if y.ndim != 1 or len(y) != len(self.species_ids):
            raise ValueError(
                f"compute_derivatives(): Expected a 1-D concentration vector containing "
                f"{len(self.species_ids)} species; received shape {y.shape}"
            )

        # Convert the entire system state into a dictionary:
        # species ID -> current concentration
        conc_dict = {
            species_id: y[index]
            for index, species_id in enumerate(self.species_ids)
        }

        # Calculate the instantaneous velocity of every reaction
        return np.array([
            rxn.determine_reaction_rate(conc_dict=conc_dict)
            for rxn in self.reactions
        ], dtype=float)



    def compute_derivatives(self, t, concentrations: np.ndarray) -> np.ndarray:
        """
        Compute the instantaneous derivatives of all species concentrations.

        This is the function supplied to SciPy's solve_ivp().

        :param t:                 Current simulation time (required by SciPy).
                                  Currently UNUSED: the Life123 kinetic models
                                  are autonomous (no explicit time dependence).

        :param concentrations:    1-D array of current species concentrations,
                                  in SpeciesIndexMap ordering.
                                  (as stored in self.species_ids)

        :return:                  1-D NumPy array of concentration time derivatives,
                                  in the same species ordering.
        """
        reaction_rates = self.compute_reaction_rates(concentrations)

        # Combine the reaction velocities into the system-wide
        # concentration derivatives
        return self.stoichiometric_matrix @ reaction_rates  #  Matrix multiplication



    def solve(self,
              initial_concentrations,
              t_span,
              method="RK45",
              t_eval=None,
              **solver_options):
        """
        Integrate the reaction network using scipy.integrate.solve_ivp().

        :param initial_concentrations:
            Initial concentration vector, in SpeciesIndexMap ordering

        :param t_span:
            Pair (t_start, t_end)

        :param method:
            SciPy integration method.
            One of:  "RK45", "RK23", "DOP853", "Radau", "BDF", "LSODA"
            Default: "RK45"
            Note: for the time being, we let SciPy manage its own computation of Jacobians,
                  for methods that need them,
            For details: https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.integrate.solve_ivp.html

        :param t_eval:
            [OPTIONAL] Array of requested output times.
            When `t_eval` is not supplied, SciPy returns values at its internally selected time points.
            When `t_eval` is supplied, `t` and `y` correspond to the requested output times -
            not necessarily the integrator's internal steps.


        :param solver_options:
            Additional solve_ivp() arguments,
            e.g. `rtol`, `atol`, `max_step`

        :return:
            SciPy OdeResult object, containing the numerical solution and integration diagnostics.
                Attribute	Contents
                t	        1-D array of time points at which the solution is reported [not necessarily points internally used]
                y	        2-D array of species concentrations at those time points : (n_species x n_time_points)
                                Each row of y corresponds to one species, following the ordering in our SpeciesIndexMap.
                                Columns correspond to entries in t

                status	    Integer describing why integration terminated:
                                -1	Integration step failed
                                0	Successfully reached the end of t_span
                                1	A terminal integration event occurred
                success	    Boolean indicating whether integration completed successfully:
                                True for status 0 or 1, and False for status -1
                                Note: SciPy can return an OdeResult even when integration fails;
                                      the user should always check result.success

                message	    Human-readable explanation of the termination
                sol	        Continuous solution function, if dense_output=True; otherwise, None
                nfev	    Number of evaluations of our compute_derivatives() function
                njev	    Number of Jacobian evaluations
                nlu	        Number of LU decompositions
                t_events	Times at which specified integration events occurred
                y_events	System states at those event times

            EXAMPLE:
                success: True
                status: 0
                t: [ 0.000e+00  4.180e-02  2.000e-01]
                y: [[ 8.000e+01  7.170e+01  5.219e+01]
                    [ 1.000e+01  1.830e+01  3.781e+01]]
                sol: None
                t_events: None
                y_events: None
                nfev: 14
                njev: 0
                nlu: 0

            For more details, see: https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.integrate.solve_ivp.html
        """

        self._check_registry_version()

        y0 = np.asarray(initial_concentrations, dtype=float)

        if y0.ndim != 1 or len(y0) != len(self.species_ids):
            raise ValueError(
                f"Expected a 1-D initial concentration vector containing "
                f"{len(self.species_ids)} species; received shape {y0.shape}"
            )

        result = solve_ivp(
            fun=self.compute_derivatives,
            t_span=t_span,
            y0=y0,
            method=method,
            t_eval=t_eval,
            **solver_options
        )
        # EXAMPLE:
        """
            result.t = [0.0, 0.001, 0.0025, 0.004, 0.01]
            
            result.y = [
                # concentrations of species A
                [10.0, 9.99, 9.97, 9.95, 9.8],
            
                # concentrations of species B
                [0.0, 0.01, 0.03, 0.05, 0.2]
            ]
        """
        return result
