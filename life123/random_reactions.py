from life123.species_registry import SpeciesRegistry
from life123.reaction_registry import ReactionRegistry
from life123.stoichiometry import Stoichiometry
from life123.reactions import SimulationReaction
from life123.thermodynamics import ThermoDynamics
from life123.numerical import Numerical
from typing import NamedTuple, Mapping
import math
import numpy as np



class ReactionTerm(NamedTuple):
    # This represents a Stoichiometric Term that also stores the total atom count
    # EXAMPLE: (2, "R", 20)     used to indicate a reaction term 2R , with a total atom count of 20 (each species R contains 10 atoms)
    coeff: int
    species_id: str
    atom_count: int



class RandomReactionNetwork:
    """
    Generate and manage random networks of reactions that:
        1) are thermodynamically possible
        2) possess atom-count satisfiability
        3) are biologically plausible

    Thermodynamic considerations:

        Let h and s be vectors of standard species enthalpies and entropies.
        Then, for the entire network,
            Delta h = Transpose(N) h
            Delta s = Transpose(N) s
            Delta g = Transpose(N) (h - T s)

        where N is the stoichiometric matrix ((Rows: species) x (Columns: reactions))
        and T is the temperature.

        This has an important consequence: if a combination of reaction vectors sums to zero,
        the corresponding combination of reaction enthalpy, entropy, and Gibbs-energy changes must also sum to zero.
    """

    def __init__(self, n_species :int, n_rxns :int, seed=None,
                 temp=298.15):
        """
        :param n_species:           Integer >=3, with the desired number of chemicals species
        :param n_rxns:              Number of desired reactions.
                                        Use 0 to initialize this object without actually generating any random reaction
        :param seed:                [OPTIONAL] A (large) integer, to guarantee consistent random runs
        :param temp:                [OPTIONAL] Temperature in Kelvins.  By default, 298.15 K
        """
        # The following 4 parameters are calibrated to our dominant reaction pattern, A + B <-> P
        # (only sporadically it is in the form 2 A <-> P)
        self.species_enthalpy_mean = 0         # kJ/mol	        Reaction Target: mean(Delta H^0) = 0
        self.species_enthalpy_sd = 40.4145188  # kJ/mo          Reaction Target: Std Dev(Delta H^0) = 70

        # Verify consistency for reactions with stoichiometry [-1, -1, 1]
        common_mean, common_sigma = Numerical.linear_combination_normals(coeff=[-1, -1, 1], target_mean=0, target_sigma=70)
        np.allclose((common_mean, common_sigma), (0, 40.4145188))

        self.species_entropy_mean = 40          # J/(mol·K)     Reaction Target: mean(Delta S^0) = -40  [notice the sign inversion]
        self.species_entropy_sd = 11.547        # J/(mol·K)     Reaction Target: Std Dev(Delta S^0) = 20

        # Verify consistency for reactions with stoichiometry [-1, -1, 1]
        common_mean, common_sigma = Numerical.linear_combination_normals(coeff=[-1, -1, 1], target_mean=-40, target_sigma=20)
        np.allclose((common_mean, common_sigma), (40, 11.547))

        self.sigma_BEP = 5.                 # kJ/mol  Explained in sample_forward_activation_gibbs_energy_BEP()

        self.kB_over_h = 2.08366191233e10   # K-1 s-1
                                # Boltzmann constant / Plank constant
                                #       Boltzmann constant = 1.380649 × 10-23 J K-1
                                #       Boltzmann constant = 1.380649 × 10-23 J K-1
                                #       Plank constant = 6.62607015 × 10-34 J s

        #self.RXN_CHOICES = ["ReactionSynthesis"]  # NOT IN CURRENT USE
        # Available reaction classes


        assert type(n_species) == int, \
            f"RandomReactionNetwork Instantiation: the argument `n_species` must be an integer, not {type(n_species)}"

        assert n_species >= 3, \
            f"RandomReactionNetwork Instantiation: the number of species must be at least 3 (value passed was {n_species})"

        assert type(n_rxns) == int, \
            f"RandomReactionNetwork Instantiation: the number of reactions specified in `n_rxns` must be an integer, not {type(n_rxns)}"


        self.n_species = n_species
        self.n_rxns = n_rxns
        self.species_registry = SpeciesRegistry(n_species=n_species)    # Object of type "SpeciesRegistry", with info on the individual species
                                                                        # They will get named "A", "B", "C", ...


        self.reaction_registry = ReactionRegistry(species_registry=self.species_registry)   # Object of type ReactionRegistry,
                                                                                            # to manage the randomly-generated reactions


        self.rng = np.random.default_rng(seed=seed)      # A Generator object with Numpy’s default BitGenerator

        # Select each of the reactions types for the reactions (using the relative probabilities, if available)
        #rxn_types = self.rng.choice(a=self.RXN_CHOICES, size=n_rxns, replace=True, p=relative_rxn_prob)  # List of class names
        # EXAMPLE: [ReactionSynthesis, ReactionDecomposition, ReactionDecomposition, ReactionSynthesis]


        self.temp = temp                                # System temperature in Kelvins


        # The following "standard" species values are for accounting purpose,
        # to ensure thermodynamic consistency across reaction cycles
        self.standard_species_enthalpy = {}             # A dictionary of random species enthalpies assigned to each species.
                                                        # EXAMPLE: { 'A': -10.474684757627816, 'B': 3.4399997584256923}

        self.standard_species_entropy = {}             # A dictionary of random species enthalpies assigned to each species.


        if n_rxns > 0:
            self.generate_random_reaction_network(n_rxns)




    def generate_random_reaction_network(self, n_rxns :int) -> None:
        """
        Generate the given number of random reactions,
        all different from one another.

        In the process, assign arbitrary but consistent numbers of atams
        to each involved species.
        Then assign consistent thermodynamic parameters,
        as well as kinetic parameters that are plausible - and consistent - in the context
        of the existing thermodynamic parameters.

        Populate `self.reaction_registry` with the newly-generated reactions.

        :return:    None
        """
        self.generate_multiple_random_reactions(n_rxns)

        for rxn in self.get_all_random_reactions():
            self.assign_thermodynamics(rxn)
            self.assign_kinetics(rxn)



    def generate_multiple_random_reactions(self, n_rxns :int) -> None:
        """
        Generate the given number of random reactions:
        they are all different from one another,
        and in the process assign arbitrary but consistent numbers of atams to each involved species.
        NO thermodynamic or kinetic parameters yet set.

        Populate `self.reaction_registry` with the newly-generated reactions

        :return:    None
        """
        self.n_rxns = n_rxns

        for _ in range(n_rxns):
            stoic = self.generate_new_consistent_unique_reaction()

            self.reaction_registry.add_elementary_reaction(reactants=stoic.get_reactant_list(),
                                                           products=stoic.get_product_list())



    def generate_new_consistent_unique_reaction(self) -> Stoichiometry:
        """
        Generate the stoichiometry of a random reaction
        of the type R1 + R2 <-> P, or 2 R <-> P, with the properties:
            1)  different from all previously-generated reactions
                that were added to the reaction registry (i.e., don't re-use reactions)
            2)  a consistent atom-count can be assigned to all the species of this reaction,
                alongside previously-assigned counts

        It modifies the `annotation` property of the affected Species objects,
        setting it the number of atoms (as a string),
        and if modify the species "label" property to be of the form 'X (n)' ,
        where n is its total number of atoms.

        However, it does NOT add the reaction to the reaction registry.

        :return:    An object of type "Stoichiometry" for the proposed new reaction
        """
        MAX_TRIES = 30        # To avoid infinite loops

        #print(f"\ngenerate_new_consistent_unique_reaction(): generating a new unique reaction...")
        stoic = self._generate_new_unique_reaction()
        #print(f"generate_new_consistent_unique_reaction(): now attempting to assign/verify assignment of atom counts to tentative new reaction with vector {stoic.vector}")


        n_attempts = 1
        # Prevent adding reactions that can't be fit into a balanced atomic-count accounting
        while (n_attempts <= MAX_TRIES) and (not self._fulfill_reaction(stoic=stoic)):
            #print(f"generate_new_consistent_unique_reaction(): the previous tentative reaction CANNOT be fit into a balanced atomic-count accounting. Generating new one...")
            stoic = self._generate_new_unique_reaction()
            #print(f"    Attempting to validate atom count in new reaction with vector {stoic.vector}")
            n_attempts += 1
        assert n_attempts <= MAX_TRIES, \
            f"Giving up after {n_attempts} attempts.  It's proving very hard to generate new random reactions fit into a balanced atomic-count accounting.  " \
            f"It probably means your are requesting a large number of reactions ({self.n_rxns}), " \
            f"relative to the {self.n_species} available species"


        # Modify the labels of all species that have an atom count
        # to have the suffix (n) added, where n is its atom count
        #debug_info = ""
        for sp_id in stoic.get_all_species_ids():
            species_object = self.species_registry.get_species(sp_id)   # Object of type "Species"
            atom_count = species_object.annotation      # A string
            #debug_info += f"| {sp_id} : {atom_count} "
            if species_object.label == sp_id:
                # If label is unchanged from its original value
                species_object.label += f"({atom_count})"


        #print(f"    validated atom count: {stoic.standard_chemical_formula(reversible=True)}  {debug_info}")

        return stoic



    def _generate_new_unique_reaction(self) -> Stoichiometry:
        """
        Generate the stoichiometry of a random reaction
        of the type R1 + R2 <-> P, or 2 R <-> P,
        sufficiently different from all previously generated reactions
        (i.e., don't re-use reactions.)

        This is only a tentatively PROPOSED reaction;
        nothing is actually added to the reaction registry.

        NOTE: There's NO guarantee that an atom-count can be assigned to all the
        species of this reaction, alongside previously-assigned counts;
        the invoking function will need to verify that this reaction is
        indeed realizable, and add it to the reaction registry if it is.

        :return:    An object of type "Stoichiometry" for the proposed new reaction
        """
        MAX_ATTEMPTS = 6        # To avoid infinite loops

        # Reaction R1 + R2 <-> P
        reactants, products = self._assign_species_to_rxn()
        #print(f"generate_new_unique_reaction(): Tentatively considering reactants: {reactants} | products: {products}")

        n_attempts = 1
        # Prevent re-adding reactions that identically occurred before
        while (n_attempts <= MAX_ATTEMPTS) and (self._already_used(reactants, products)):
            reactants, products = self._assign_species_to_rxn()
            #print(f"    [!] the previous combination had already been used.  Tentatively considering new "
            #      f"reactants: {reactants} | products: {products}")
            n_attempts += 1
        assert n_attempts <= MAX_ATTEMPTS, \
            f"Giving up after {n_attempts} attempts.  It's proving very hard to generate random reactions that don't repeat," \
            f" because you are requesting a large number of reactions ({self.n_rxns}), " \
            f"relative to the {self.n_species} available species"

        return Stoichiometry.from_reactants_products(reactants=reactants, products=products,
                                                     species_registry=self.species_registry)



    def check_atom_count_consistency(self, stoic :Stoichiometry) -> bool:
        """
        Check whether atom accounting is balanced
        across a reaction with the given stoichiometry

        :param stoic:
        :return:
        """
        check = sum(coeff * int(self.species_registry.get_species(sp).annotation)
                    for sp, coeff in stoic.vector.items())
        return check == 0   # Atom accounting is balanced



    def get_number_atoms(self, species_id: str) -> int:
        """
        Look up the number of atoms set for the given species id.
        If not set, return zero

        :param species_id:
        :return:
        """
        field_value = self.species_registry.get_species(species_id).annotation
        if field_value == "":   # Not set
            return 0

        return int(field_value)


    def set_number_atoms(self, species_id: str, atom_count :int) -> int:
        """
        Annotate the Species dataclass associated to the given species id
        (in the context of the species registry stored in `self.species_registry`)
        to record its specified atom count.

        The value is turned into a string, and stored as the "annotation" property.

        :param species_id:
        :param atom_count:
        :return:            The atom count passed to it
        """
        species = self.species_registry.get_species(species_id)
        species.annotation = str(atom_count)
        return atom_count



    def _fulfill_reaction(self, stoic :Stoichiometry) -> bool:
        """
        Only supports reactions of type  R1 + R2 <-> P  or  2 R <-> P

        Assign compatible number of atoms, if possible, to each species in the reaction.

        The assigned atom counts get stored, as strings, in the "annotations" fields
        of the applicable Species data classes.  (I.e., they will get remembered.)

        :param stoic:   Object of type "Stoichiometry"
        :return:        True if possible, or False otherwise
        """
        reactants = stoic.get_reactant_list(exclude_catalysts=True) # EXAMPLE: [(1, "R1"), (1, "R2")]
                                                                    # EXAMPLE: [(2, "R")]

        products = stoic.get_product_list(exclude_catalysts=True)   # EXAMPLE: [(1, "P")]


        reactants_with_counts = [ReactionTerm( coeff=r[0], species_id=r[1], atom_count=r[0] * self.get_number_atoms(r[1]) )
                                    for r in reactants]

        products_with_counts = [ReactionTerm( coeff=p[0], species_id=p[1], atom_count=p[0] * self.get_number_atoms(p[1]) )
                                    for p in products]
        #print(f"   reactants_with_counts: {reactants_with_counts} \n   products_with_counts: {products_with_counts}")

        total_reactant_atoms = sum(r.atom_count for r in reactants_with_counts)
        total_product_atoms  = sum(p.atom_count for p in products_with_counts)
        #print(f"   total_reactant_atoms: {total_reactant_atoms} | total_product_atoms: {total_product_atoms}")

        unset_reactants = [ r  for r in reactants_with_counts if r.atom_count == 0]     # EXAMPLE: [(2, "R", 0)]
        unset_products =  [ p  for p in products_with_counts if p.atom_count == 0]     # EXAMPLE: [(1, "P", 0)]
        #print(f"   unset_reactants: {unset_reactants} \n   unset_products: {unset_products}")

        unset_reactant_coefficients = [ r.coeff  for r in reactants_with_counts if r.atom_count == 0]       # EXAMPLE: [1, 1]
        unset_product_coefficients =  [ p.coeff  for p in products_with_counts if p.atom_count == 0]        # EXAMPLE: [2, 1]
        #print(f"   unset_reactant_coefficients: {unset_reactant_coefficients} \n   unset_product_coefficients: {unset_product_coefficients}")

        number_unset_reactants = len(unset_reactants)
        number_unset_products =  len(unset_products)



        if number_unset_reactants == 0 and number_unset_products == 0:
            # No variables to adjust; the only thing we can do is to verify a match
            return total_reactant_atoms == total_product_atoms


        if number_unset_reactants > 0 and number_unset_products == 0:
            # In general, this would be an equation of the form SUM[a_i * x_i] + total_reactant_atoms = total_product_atoms
            #   i.e.   SUM[a_i * x_i]  = (total_product_atoms - total_reactant_atoms)
            #   but the only scenarios we're covering for the lhs are :  x0 + x1  or  2 x0
            result = self.solve_lhs(a_list=unset_reactant_coefficients, alpha=total_reactant_atoms, beta=total_product_atoms)
            if result is None:
                return False
            for i, x in enumerate(result):
                self.set_number_atoms(unset_reactants[i].species_id, x)
            return True


        if number_unset_reactants == 0 and number_unset_products > 0:
            # In general, this would be an equation of the form total_reactant_atoms = SUM[b_i * y_i] + total_product_atoms
            #   i.e.   SUM[b_i * y_i]  = (total_reactant_atoms - total_product_atoms)
            #   but the only scenario we're covering for the rhs are :  y0
            result = self.solve_lhs(a_list=unset_product_coefficients, alpha=total_product_atoms, beta=total_reactant_atoms)
            if result is None:
                return False
            for i, x in enumerate(result):
                self.set_number_atoms(unset_products[i].species_id, x)
            return True


        if number_unset_reactants > 0 and number_unset_products > 0:
            # In general, this would be an equation of the form:
            #           SUM[a_i * x_i] + total_reactant_atoms = SUM[b_i * y_i] + total_product_atoms
            result = self.solve_both_sides(a_list=unset_reactant_coefficients, alpha=total_reactant_atoms,
                                           b_list=unset_product_coefficients, beta=total_product_atoms)
            if result is None:
                return False

            r, p = result
            for i, x in enumerate(r):
                self.set_number_atoms(unset_reactants[i].species_id, x)
            for i, x in enumerate(p):
                self.set_number_atoms(unset_products[i].species_id, x)
            return True


        raise Exception("Uncaught scenario")    # TODO: delete




    def solve_lhs(self, a_list, alpha :int, beta :int) -> None|tuple:
        """
        In general, this would be an equation of the form ∑[a_i * x_i] + alpha = beta

        but the only scenarios we're covering for the summation are :  x0 + x1  or  a0*x0

        :param a_list:  Only acceptable values are [1, 1] and [2]
        :param alpha:
        :param beta:
        :return:        If no solution exists, return None; otherwise, return a solution as a tuple
                            (x0,x1,...)
        """
        # Equation can be re-stated as:
        #   SUM[a_i * x_i]  = diff, where diff = (beta - alpha)

        a_length = len(a_list)

        assert a_length > 0, "this scenario (empty `a_list`) should be handled by the calling function"

        diff = beta - alpha
        if diff <= 0:
            return None        # No solution exists

        if a_length == 1:
            # Scenario:  a0 * x0 = diff
            a0 = a_list[0]
            if diff % a0 != 0:
                return None     # No integer solution exists
            x0 = diff // a0
            assert a0*x0 + alpha == beta
            return (x0, )

        elif a_length == 2:
            # Scenario:  a0 * x0 + a1 * x1 = diff, but we only support x0 + x1 = diff
            assert a_list == [1, 1], f"Unsupported reactant stoichiometry: {a_list}"
            # a0 = 1, a1 = 1
            # We have x0 + x1 = diff
            if diff < 2:
                return None     # No solution exists
            x0 = diff // 2      # Floor division (discard the decimal and rounds down)
            x1 = diff - x0
            assert x0 + x1 + alpha == beta
            return (x0, x1)
        else:
            raise Exception(f"Unsupported reactant stoichiometry: {a_list}")



    def solve_both_sides(self, a_list, alpha :int, b_list, beta :int) -> None|tuple:
        """
        Find an integer solution (NOT generally unique) to an equation of the form:
                    ∑[a_i * x_i] + alpha = ∑[b_i * y_i] + beta
        where the x_i's and the y_i's are the unknowns.  All ather values are given integers.

        We currently only support:
            x0 + x1 + alpha = y0 + beta
            2 x0    + alpha = y0 + beta

        :param a_list:  List representing vector [a0, a1, a2, ...]
                            Only acceptable values are 1-element lists, and [1, 1]
        :param alpha:
        :param b_list:  Only acceptable value is [1]
        :param beta:
        :return:        If no solution exists, return None; otherwise, return a solution in the form
                            ( (x0,x1,...) , (y0,y1,... ) )
        """
        assert len(a_list) > 0, "this scenario (empty `a_list`) should be handled by the calling function"
        assert len(b_list) > 0, "this scenario (empty `b_list`) should be handled by the calling function"

        # Equation can be re-stated as:
        #       SUM[a_i * x_i] - SUM[b_i * y_i] = diff  , where diff = (beta - alpha)
        diff = beta - alpha

        # We only support:
        #             x0 + x1 + alpha = y0 + beta
        #             2 x0    + alpha = y0 + beta
        assert len(a_list) == 1 or a_list == [1,1], f"Unsupported reactant stoichiometry: {a_list}"
        assert b_list == [1], f"Unsupported product stoichiometry: {b_list}"


        if len(a_list) == 1:    # Currently, only supporting [2]
            # Scenario: a0 * x0  + alpha = y0 + beta
            # ie.:      y0 = a0 * x0 - diff
            # if we set x0 = |diff| + C , with C > 0, it will be positive and > 0;
            # then: y0 = a0 * x0 - diff = a0 (|diff| + C) - diff = (a0 |diff| - diff) + a0*C will be positive and > 0
            # For the arbitrary constant C we'll use 16: bigger numbers make downstream accounting easier

            a0 = a_list[0]

            # Scenario: 2 x0  + alpha = y0 + beta
            # ie.:      y0 = 2 x0 - diff
            # if we set x0 = |diff| + 1 , it will be positive and > 0;
            # then: y0 = 2 x0 - diff = 2 (|diff| + 1) - diff = (2 |diff| - diff) + 2 will be positive and > 0
            # Instead of adding 1, we'll add 16, to get bigger numbers, which make downstream accounting easier
            x0 = abs(diff) + 16
            y0 = a0 * x0 - diff
            assert a0 * x0 + alpha == 1 * y0 + beta
            return  ( (x0, ), (y0, ) )

        else:   # If we get here, `a_list` is of size 2, and specifically is [1,1]
            # Scenario: x0 + x1 + alpha = y0 + beta
            # i.e.:     x0 + x1 - y0 = diff
            if diff == 0:
                # Equation becomes  x0 + x1 - y0 = 0 ; one solution is x0=16, x1=16, y0=32
                x0 = 16
                x1 = 16
                y0 = 32
            elif diff > 0:
                # Equation is x0 + x1 - y0 = diff, where diff > 0 ; can simply set all vars to diff
                x0 = diff
                x1 = diff
                y0 = diff
            else:   # Case diff < 0
                # Equation is x0 + x1 - y0 = -eps, with eps = -diff
                # Can be re-written as:  y0 = (x0 + x1) + eps
                # Since eps > 0, can set x0=eps, x1=eps, y0=3 eps
                eps = -diff
                x0 = eps
                x1 = eps
                y0 = 3*eps

            assert x0 + x1 + alpha == y0 + beta
            return ( (x0,x1), (y0, ) )



    def _assign_species_to_rxn(self) -> tuple:
        """
        From the pool of available species, randomly assign reactants and products to
        the standard reaction  R + S <-> P  (note that R and S at times get assigned to the same species,
        and so the reaction form becomes 2 R <-> P)

        Note: validation checks are assumed to be done in the calling function

        :return:    The corresponding "SimulationReaction" object
                       The pair (reactants, products),
                                    where each element is a list of species id's
                                    EXAMPLE (for a synthesis reaction):    (['C', 'C'], ['A'])
        """
        n_reactants = 2     # Note: they might end up being the same species
        n_products = 1

        # All the species id's available for the random network we're building
        all_species_ids = self.species_registry.get_all_species_ids()

        # Random selection of reactants are WITH replacement, to allow reactions such as 2 A -> B
        reactants = self.rng.choice(a=all_species_ids, size=n_reactants, replace=True)

        # Likewise, random selection of products are with replacement, to allow reactions such as A -> 2 B
        # However, do NOT pick the products from the pool of reactants that were used in this reaction!
        available_pool = [c for c in all_species_ids
                          if c not in reactants]         # EXAMPLE: ['X', 'Y']
        #print(available_pool)

        products = self.rng.choice(a=available_pool, size=n_products, replace=True)

        reactants = reactants.tolist()  # Converts both the container (numpy.ndarray) and the element types (numpy.str_),
                                        # so as to get a python list of strings
        products = products.tolist()

        return reactants, products



    def get_reaction_data(self) -> ReactionRegistry:
        """
        Extract and return an object containing all the reactions

        :return:    Object of type "ReactionRegistry"
        """
        return self.reaction_registry



    def get_all_random_reactions(self) -> list:
        """

        :return:     List of objects of type "SimulationReaction"
        """
        return self.reaction_registry.get_all_reactions()



    def _already_used(self, reactants :[str], products :[str]) -> bool:
        """
        Check whether the given set of reactants, and the given set of products,
        have already been used in a previously-generated random reaction,
        or in its reverse reaction.

        The stoichiometry is NOT taken into account because, for example, if we already
        utilized D -> C , we do not want to generate D -> 2 C ,
        and thus regard it as "already used".

        ~~~ EXAMPLES ~~~
        If we previous generated  A -> B  then:
            already_used(self, reactants="A", products="B") will be True
            already_used(self, reactants="B", products="A") will be True
            already_used(self, reactants=["A", "A'], products="B") will be True
            already_used(self, reactants=["B", "B'], products="A") will be True

        :param reactants:   A list of the reactant species id's in the reaction to look up
        :param products:    A list of the products species id's in the reaction to look up
        :return:            True if found, or False if not
        """
        reactant_set = set(reactants)
        product_set = set(products)

        for rxn in self.reaction_registry.reaction_list:
            if rxn.stoichiometry.get_reactant_ids() == reactant_set \
                    and set(rxn.stoichiometry.get_product_ids()) == product_set:
                return True

            # Check the reverse reaction as well
            if rxn.stoichiometry.get_reactant_ids() == product_set \
                    and set(rxn.stoichiometry.get_product_ids()) == reactant_set:
                return True

        return False




    #####################################################################################################

    '''                                    ~   THERMODYNAMICS  ~                                      '''

    def ________THERMODYNAMICS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def assign_thermodynamics(self, rxn :SimulationReaction) -> None:
        """
        Assign to the given reaction
        random thermodynamic parameters that remain globally consistent
        across all the added reactions

        :return:    None
        """
        #print("Assigning thermodynamic data to reaction ", rxn.describe("minimal"))
        reaction_vector=rxn.get_stoichiometry().get_reaction_vector()

        delta_enthalpy = self.random_reaction_enthalpy(reaction_vector=reaction_vector)
        delta_entropy = self.random_reaction_entropy(reaction_vector=reaction_vector)

        thermo_data = {"delta_H": delta_enthalpy, "delta_S": delta_entropy}

        # This will also derive and set `delta_G`
        rxn.get_thermodynamics().set_thermodynamics_data(parameters=thermo_data, temp=self.temp)



    def generate_random_species_enthalpy(self, n=None) -> np.ndarray | float:
        """
        Generate a random "standard enthalpy" value to assign to each of our chemical species.
        Essentially, a species standard enthalpy is a generalized, randomized version
        of enthalpy of formation, for the n chemical species.

        The values are generated from a normal distribution centered at self.species_enthalpy_mean,
        and with a standard deviation of self.species_enthalpy_sd

        EXAMPLE:    in the context of the reaction pattern, A + B <-> P ,
                    the values self.species_enthalpy_mean = 0 and self.species_enthalpy_sd = 40.4145188,
                    when assigned to independent normal distributions for standard enthalpy of A, B, and P,
                    have the effect on the derived random variable (P - A - B)
                    of resulting in a mean of (0 - 0 - 0) = 0
                    and a std dev of sqrt(3) * 40.4145188 = 70 kJ/mo
                    For more info, see the function Numerical.linear_combination_normals()

        :param n:       [OPTIONAL] The number of desired values.
                            If None (default) a single value is generated
        :return:        If n isn't None, return a Numpy Array with n numbers;
                            otherwise, return a single float.
                            All values are kJ/mol
        """
        return self.rng.normal(loc=self.species_enthalpy_mean, scale=self.species_enthalpy_sd, size=n)



    def generate_random_species_entropy(self, n=None) -> np.ndarray | float:
        """
        Generate a random "standard entropy" value to assign to each of our chemical species.

        The values are generated from a normal distribution centered at self.species_entropy_mean,
        and with a standard deviation of self.species_entropy_sd

        EXAMPLE:    in the context of the reaction pattern, A + B <-> P ,
                    the values self.species_entropy_mean = 40 and self.species_entropy_sd = 11.547,
                    when assigned to independent normal distributions for standard entropy of A, B, and P,
                    have the effect on the derived random variable (P - A - B)
                    of resulting in a mean of (40 - 40 - 40) = -40 J/(mol·K)
                    and a std dev of sqrt(3) * 11.547 = 20 J/(mol·K)
                    For more info, see the function Numerical.linear_combination_normals()

        :param n:       [OPTIONAL] The number of desired values.
                            If None (default) a single value is generated
        :return:        If n isn't None, return a Numpy Array with n numbers;
                            otherwise, return a single float.
                            All values are J/(mol·K)
        """
        return self.rng.normal(loc=self.species_entropy_mean, scale=self.species_entropy_sd, size=n)



    def get_species_enthalpy(self, species_id :str):
        """
        Look up the standard enthalpy value to assign to the given chemical;
        if not found, assign and store a new random one

        :param species_id:  To identify a chemical species
        :return:            A standard enthalpy value already assigned, or just assigned,
                                to the given chemical
        """
        if value := self.standard_species_enthalpy.get(species_id):
            return value    # Was already assigned

        value = self.generate_random_species_enthalpy()   # Assign a new value
        self.standard_species_enthalpy[species_id] = value
        #print(f"Standard species enthalpy of {value} assigned to `{label}`")
        return value



    def get_species_entropy(self, species_id :str):
        """
        Look up the standard entropy value to assign to the given chemical;
        if not found, assign and store a new random one

        :param species_id:  To identify a chemical species
        :return:            A standard entropy value already assigned, or just assigned,
                                to the given chemical
        """
        if value := self.standard_species_entropy.get(species_id):
            return value    # Was already assigned

        value = self.generate_random_species_entropy()   # Assign a new value
        self.standard_species_entropy[species_id] = value
        #print(f"Standard species entropy of {value} assigned to `{label}`")
        return value



    def random_reaction_enthalpy(self, reaction_vector :Mapping[str, int]):
        """
        Attempt to provide a plausible regime for non-enzymatic small-molecule aqueous reactions,
        and thermodynamically consistent with all the previous random reactions added so far.

        To guarantee thermodynamic consistency, enthalpy changes are derived from species-level quantities.

        It aims to randomly generate reaction ΔH values that are normally-distributed, with a mean of zero,
        and a standard deviation of roughly 70-90 kJ/mol

        With σ ≈ 70 kJ/mol for ΔH:
            ~68% of reactions fall within ±70 kJ/mol    (one standard deviation from the mean)
            ~95% within ±140 kJ/mol                     (2 standard deviations from the mean)

        That is the plausible range for non-enzymatic small-molecule chemistry.  [TODO: FURTHER VERIFY]

        So, statistically:
            - You'll get many moderate reactions
            - Some strongly exothermic/endothermic ones

        For a given elementary reaction, specified by its reactants and products,
        compute the Sum_i[v_i * H0_i] ,
        where i ranges over all the species in the reaction,
        H0_i is the standard enthalpy of that species,
        and v_i is the stoichiometric coefficient (negative for reactants,
        and positive for products)

        :param reaction_vector: The non-zero components of the reaction vector,
                                    written as a dict mapping from species id to its component value.
                                    EXAMPLE: {"A": -1, "P": 2, "Q": 1}

        :return:            A random value for the change in enthalpy of the given reaction, in kJ/mol,
                                normally-distributed with mean 0 and σ ≈ 70 kJ/mol,
                                thermodynamically consistent with all the previous random reactions added so far
        """
        return sum([coeff * self.get_species_enthalpy(sp)
                                    for sp, coeff in reaction_vector.items()]
                  )



    def random_reaction_entropy(self, reaction_vector :Mapping[str, int]):
        """
        Attempt to provide a plausible regime for non-enzymatic small-molecule aqueous reactions,
        and thermodynamically consistent with all the previous random reactions added so far.

        To guarantee thermodynamic consistency, entropy changes are derived from species-level quantities.

        :param reaction_vector: The non-zero components of the reaction vector,
                                    written as a dict mapping from species id to its component value.
                                    EXAMPLE: {"A": -1, "P": 2, "Q": 1}

        :return:            A random value for the change in enthalpy of the given reaction, in kJ/mol,
                                normally-distributed with mean 0 and σ ≈ 70 kJ/mol,
                                thermodynamically consistent with all the previous random reactions added so far
        """
        return sum([coeff * self.get_species_entropy(sp)
                                    for sp, coeff in reaction_vector.items()]
                  )



    def random_reaction_entropy_single_reaction(self, reaction_type :str) -> float:
        """
        CAUTION: this is applicable only to single reactions,
                 not to networks of reactions!

        Attempt to provide plausible random entropy values
        for non-enzymatic small-molecule aqueous reactions.

        Current starting point (to further verify):

        For decomposition reactions:
            ΔS ~ Normal with mean=40 and σ=20 ,  J/(mol·K)
            Note that 95% of the values will fall between 0 and 80 (i.e within 2σ of the mean)
            Further clipped to within the range [0, 100]

        For synthesis reactions:
            ΔS ~ Normal with mean=-40 and σ=20 ,  J/(mol·K)
            Note that 95% of the values will fall between -80 and 0 (i.e within 2σ of the mean)
            Further clipped to within the range [-100, 0]

        At biological temperature T ≈ 300K, our distribution centers of 40 J/mol·K will correspond to entropy values of:
            300 * 40 J/mol = 12 kJ/mol

        :param reaction_type:One of the following reaction types:
                                "ReactionSynthesis", "ReactionDecomposition"
        :return:            A random value for the change in entropy of the given reaction,
                                in J/(mol·K)
        """
        if reaction_type == "ReactionDecomposition":
            entropy = self.rng.normal(loc=40, scale=20)    # Mean and SD
            if entropy < 0:
                return 0.
            if entropy > 100:
                return 100.
        elif reaction_type == "ReactionSynthesis":
            entropy = self.rng.normal(loc=-40, scale=20)    # Mean and SD
            if entropy < -100:
                return -100.
            if entropy > 0:
                return 0.
        else:
            raise Exception("random_reaction_entropy(): only `ReactionDecomposition` and `ReactionSynthesis` are currently allowed")

        return entropy



    def sample_forward_activation_gibbs_energy_BEP(self, delta_G :float, alpha=0.5, beta=70.,
                                                   sigma_BEP=5., min_activation_gibbs_energy=20.) -> float:
        """
        Stochastically estimate the forward activation Gibbs energy ΔGf‡

        NOTES:
            1) This is a STOCHASTIC value; different calls with the same arguments will give different results,
               depending on the state of the random number generator

            2) The forward and reverse activation Gibbs energies are related by:
                            ΔGf‡ - ΔGr‡ = ΔG° , where ΔG° is standard reaction Gibbs energy

        MODEL:
            Using the Brønsted-Evans-Polanyi relationship (BEP),
            the forward activation Gibbs energy ΔGf‡ is modeled by
            the linear empirical approximation:
                ΔGf‡ = α ΔG° + β + ϵ
            where
                ΔG°    Standard reaction Gibbs energy
                α      Dimensionless slope parameter
                β      Energy-valued intercept parameter
                ε      Noise - stochastic residual (unexplained reaction-to-reaction scatter)
                        modeled with a Normal distribution N(0, σ_BEP^2)


        CONSTRAINTS:

            - The activation Gibbs energies must be nonnegative: ΔGf‡ >= 0   and  ΔGr‡ >= 0

              That's equivalent to requiring:   ΔGf‡ >= max(0, ΔG°)

            - However, we currently opt not to consider "barrierless chemistry" scenarios,
               i.e. situations where where either activation Gibbs energy is zero.

               Instead, we impose positive minimum values for both directions, i.e. tighter constraints:
                                    ΔGf‡ >= δF  ,  and  ΔGr‡ >= δR

            Using the relationship between the forward and reverse activation
            Gibbs energies, these constraints translate into the following
            lower bound on the forward activation Gibbs energy:
                                    ΔGf‡ >= max(δF , ΔG° + δR)

            At present, we use the value passed by the argument `min_activation_gibbs_energy` for both δF and δR

            Note that the lower-bound enforcement modifies the distribution
            of the raw BEP estimate. Before applying the constraints, the
            estimate follows a Normal distribution
            with mean α ΔG° + β and standard deviation σ_BEP.
            The returned value follows a clipped Normal distribution, with a probability mass at the
            imposed lower bound.

        DEFAULT PARAMETERS:
            Tentatively (to be further verified and validated),
            we use the following default parameter values:

                α=0.5
                β=70 kJ/mol
                σ_BEP = 5 kJ/mol
                δF = δR = 20 kJ/mol

            Varying σ_BEP provides a way to control the degree of
            kinetic ruggedness in the generated reaction network.


        SCOPE AND LIMITATIONS:

            The Brønsted–Evans–Polanyi relationship is an empirical relationship,
            not a universal law applying identically to all chemical reactions.
            Its coefficients are generally fitted
            for particular reaction families or related reaction mechanisms.
            Extrapolating them to chemically unrelated reactions can be problematic.

            Here we are using it as a phenomenological statistical model
            for our hypothetical chemistry of random reaction networks.

        REFERENCES:
            - "Molecular Driving Forces - Statistical Thermodynamics", by Dill & Bromberg (2nd edn, 2011)
            - https://pmc.ncbi.nlm.nih.gov/articles/PMC6465329
            - https://cefrc.princeton.edu/sites/g/files/toruqf1071/files/day4_curran.pdf
            - https://pubs.rsc.org/p2/article-abstract/23/10/2155/12360/An-extended-form-of-the-Evans-Polanyi-equation-a

        :param delta_G:     The standard reaction Gibbs energy ΔG, in kJ/mol, at the reaction temperature
        :param alpha:       The dimensionless slope parameter
                                of the Brønsted-Evans-Polanyi relation (BEP) model
        :param beta:        The energy-valued intercept parameter of the BEP model, in kJ/mol
        :param sigma_BEP:   The standard deviation, in kJ/mol, of the Gaussian residual to add to the estimates.
                                Varying sigma_BEP controls the degree of "kinetic ruggedness".
                                Note that the clipping (see "CONSTRAINTS") can lead to a
                                reduced standard deviation in the results.
        :param min_activation_gibbs_energy: Minimum activation Gibbs energy
                                imposed on BOTH the forward and reverse directions,
                                in kJ/mol
                                See the note about "CONSTRAINTS"

        :return:            A stochastic estimate, based on the Brønsted-Evans-Polanyi relation (BEP),
                                of a plausible forward activation free energy ΔGf‡, in kJ/mol,
                                for the given reaction free energy ΔG,
                                and satisfying the imposed forward and reverse lower-bound constraints.
        """
        eps = self.rng.normal(loc=0, scale=sigma_BEP)    # Mean and SD
        forward_activation_delta_G = alpha*delta_G + beta + eps     # We'll refer to this as the "raw value"

        # STATISTICAL NOTE: forward_activation_delta_G, as computed so far,
        #                   has a Normal distribution with MEAN = alpha*delta_G + beta, and STD_DEV = sigma_BEP

        # We enforce the following constraints:  ΔGf‡ >= δF   and  ΔGf‡ >= ΔG° + δR,
        # where δF and δR are for now both set to `min_activation_gibbs_energy`

        # Provided that the reverse barrier is subsequently calculated as ΔGr‡ = ΔGf‡ - ΔG°,
        # those constrains guarantee that both forward and reverse
        # activation barriers are non-negative,
        # and furthermore that  ΔGf‡ >= δF  ,  and  ΔGr‡ >= δR
        lower_bound = max(
                            min_activation_gibbs_energy,
                            delta_G + min_activation_gibbs_energy
                        )
        adjusted_value = max(   forward_activation_delta_G,
                                lower_bound
                             )
        # Note: clipping a Gaussian draw creates a probability concentration
        # exactly at the boundary.  TODO: consider using a truncated normal to avoid that artificial pile-up
        # TODO: maybe record the number of instances of clippings, for diagnostic value that
        #      perhaps the linear BEP approximation is being extrapolated beyond the range where it's a good model

        #print("original value for forward_activation_delta_G: ", forward_activation_delta_G)
        #print("adjusted value for forward_activation_delta_G: ", adjusted_value)

        return adjusted_value



    def sample_forward_activation_gibbs_energy_normal(self, delta_G :float, mean=70., sigma=15.) -> float:
        """
        Note: not in current use;
              for a more sophisticated approach, see sample_forward_activation_free_energy_BEP()

        Draw random values for the forward activation free energy ΔGf‡ from a normal distribution.

        We also enforce :  ΔGf‡ >= 0   and  ΔGf‡ >= ΔG

        Tentatively (to be further verified and validated),
        we use the following default parameter values:

            mean=70. kJ/mol
            sigma=15. kJ/mol

        This is a coarse way to generate random forward activation free energies,
        because no consideration is given to the reaction free energy ΔG, other than
        enforcing ΔGf‡ >= ΔG.

        :param delta_G: The reaction free energy ΔG, in kJ/mol
        :param mean:    The mean, in kJ/mol, of the Gaussian values
        :param sigma:   The standard deviation, in kJ/mol, of the Gaussian values

        :return:        An estimate, based on a Normal distribution,
                            of a presumably plausible forward activation free energy,
                            in kJ/mol, for a random reaction
        """
        forward_activation_delta_G = self.rng.normal(loc=mean, scale=sigma)    # Mean and SD

        return max(forward_activation_delta_G, max(0., delta_G))





    #####################################################################################################

    '''                                    ~   KINETICS  ~                                            '''

    def ________KINETICS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def assign_kinetics(self, rxn :SimulationReaction) -> None:
        """
        Assign to the given reaction
        random kinetic parameters that are consistent with its (previous assigned)
        thermodynamic parameters

        :return:    None
        """
        delta_gibbs_energy = rxn.get_thermodynamics().delta_G

        kF = self.sample_forward_rate_constant_from_delta_gibbs(delta_gibbs_energy)

        rxn.set_parameters(parameters={"kF": kF})

        # This will also set kR, to be consistent with kF and the thermodynamic data
        rxn.source_definition_object.set_thermodynamics_and_update_kinetics()  # rxn.source_object is of type "ReactionDefinition"



    def sample_forward_rate_constant_from_delta_gibbs(self, delta_G :float) -> float:
        """
        Stochastically generate a plausible effective forward rate constant
        for a bimolecular reaction of the form A + B <-> C.

        The intrinsic chemical rate is estimated using the BEP model
        and Transition State Theory (Eyring equation).

        A diffusion limitation is subsequently applied using a
        resistance-in-series approximation:  1/k_eff = 1/k_diff + 1/k_chem
        ("the Collins–Kimball formulation" for combining diffusion and chemical reaction limitations);
        see https://www.mdpi.com/1420-3049/24/19/3478 and
        https://pubs.aip.org/aip/jcp/article/157/19/194110/2842047/A-Gaussian-jump-process-formulation-of-the

        The supplied delta_G is the STANDARD reaction Gibbs energy,
        in kJ/mol.

        :param delta_G: Standard reaction Gibbs energy, in kJ/mol.
        :return:        Effective forward rate constant, in mol^-1 s^-1.
        """
        k_diffusion_limit = 1e9     # Smoluchowski diffusion limit for bimolecular reactions
                                    # To verify: this value is an approximate upper limit for small molecules in aqueous solution

        forward_activation_gibbs_energy = self.sample_forward_activation_gibbs_energy_BEP(delta_G=delta_G,
                                                                                          sigma_BEP=self.sigma_BEP)


        # Calculate intrinsic rate constants (in forward reaction)
        kF = self.rate_constant_from_activation_gibbs_energy(activation_delta_G=forward_activation_gibbs_energy,
                                                             molecularity=2,
                                                             temp=self.temp)    # Forward reaction A + B -> P


        # This is just for verification (uncomment for testing)
        """
        reverse_activation_gibbs_energy = forward_activation_gibbs_energy - delta_G
        kR_uncorrected = self.rate_constant_from_activation_gibbs_energy(activation_delta_G=reverse_activation_gibbs_energy,
                                                             molecularity=1,
                                                             temp=self.temp)    # Reverse reaction P -> A + B
        print("reverse_activation_gibbs_energy: ", reverse_activation_gibbs_energy)
        print("kR_uncorrected: ", kR_uncorrected)
        
        """

        # Rein in any unrealistic value for kF, for reaction of type A + B -> C
        # Use a resistance-in-series approximation:  1/k_eff = 1/k_diff + 1/k_chem
        kF_effective = (kF * k_diffusion_limit) / (kF + k_diffusion_limit)
        # Note:
        #   1. When chemistry is slow, the effective rate is approximately the chemical rate
        #   2. When chemistry is very fast, the effective rate approaches the diffusion limit
        #   3. There's no abrupt discontinuity when the chemical rate crosses the diffusion limit

        # TODO: consider also returning the `forward_activation_gibbs_energy`,
        #       and storing it in the data structure
        return kF_effective



    def rate_constant_from_activation_gibbs_energy(self, activation_delta_G :float, temp :float,
                                                   molecularity: int=1,
                                                   standard_concentration: float = 1.0) -> float:
        """
        Estimate a rate constant using Transition State Theory (Eyring).

        Using the Eyring equation from transition state theory,
        estimate the kinetic rate constant from the activation free energy.

        We are working under the assumption that the transmission coefficient κ = 1
        (the fraction of the flux through the transition state that proceeds to the product
        without recrossing the transition state)

        For more info:  https://en.wikipedia.org/wiki/Eyring_equation
                        https://rosenreview.cbe.princeton.edu/sites/g/files/toruqf6461/files/documents/qm_thermo_kinetics.pdf

        Every additional δ > 0 in the activation free energy,
        leads to a DECREASE in the rate constant by a factor exp(δ /R T) :
        k(ΔG‡ + δ) / k(ΔG‡) = 1 / exp(δ / R T)
        i.e.   k(ΔG‡ + δ) = k(ΔG‡) / exp(δ / R T)

        So, for example, at T=300 K, every additional 5.7434 kJ/mol (i.e. R T ln 10) of activation free energy
        leads to a x10 DECREASE in the rate constant :  exp(5.7434 / 2.494) = 10

        :param activation_delta_G:  Activation free energy (forward or reverse), in kJ/mol
        :param temp:                Temperature, in degree Kelvins
        :param molecularity:        Number of reactant molecules in the elementary step.
                                        For example, for the reaction A + B -> P, use molecularity=2;
                                        for the reverse reaction, use molecularity=1
        :param standard_concentration: Standard concentration, mol/L

        :return:                    The kinetic rate constant for either the forward or reverse reaction,
                                        depending on the type of activation_delta_G
                                        Units: (mol/L)^(1-molecularity) / sec
        """
        exponential = math.exp(- activation_delta_G / (ThermoDynamics.R * temp))
        # Note: at 300 K,  R T = 2.494 kJ mol−1

        concentration_factor = standard_concentration ** (1 - molecularity)     # This is generally 1

        # Note: self.kB_over_h * temp is about 6.25e12 s-1 at 300 K,
        #       and is called "attempt frequency"
        rate_constant = self.kB_over_h * temp * concentration_factor * exponential

        # STATISTICAL ANALYSIS -
        # At a given temp:
        #       rate_constant = (self.kB_over_h * temp * concentration_factor) * math.exp(- activation_delta_G / (R T))
        #
        # Taking the natural logs:
        #       ln(rate_constant) = ln(self.kB_over_h * temp * concentration_factor) + [- activation_delta_G / (R T)]
        # i.e.  ln(rate_constant) = C - (1/(R T)) * activation_delta_G  ,
        #       where C is a constant:  C = ln(self.kB_over_h * temp * concentration_factor)
        #
        # We noted that activation_delta_G ~ N(α ΔG° + β , sigma_BEP^2) whenever there's no clipping
        # (see the comments inside sample_forward_activation_gibbs_energy_BEP())
        # Therefore, under those circumstances,  ln(rate_constant) will also have a normal distribution
        #   with mean = ln(C) - (1/(R T)) * E[activation_delta_G] = C - [α ΔG° + β]/(R T)
        #   and SD = (1/(R T)) * SD[activation_delta_G] = sigma_BEP / (R T)
        #
        # Finally, the median(rate_constant) = median(F * math.exp(- activation_delta_G / (R T)) =
        #                                    = F * math.exp(- median(activation_delta_G) / (R T))
        #                                    = F * math.exp(- (α ΔG° + β) / (R T))
        #       where F = self.kB_over_h * temp * concentration_factor
        return rate_constant
