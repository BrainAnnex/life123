from __future__ import annotations      # To facilitate type annotations
import numpy as np
from typing import Set, Mapping
from dataclasses import dataclass, field
from life123.species_registry import SpeciesRegistry



@dataclass(frozen=True)
class Stoichiometry:

    """
    This is a frozen dataclass that stores a chemical reaction's
    SIGNED stoichiometric coefficients (the reaction vector),
    mapping species IDs to their respective coefficients:
    negative for reactants (consumed species),
    and positive for products (produced species).

    CATALYSTS, which have zero net stoichiometric coefficient, are stored
    separately.

    An optional association to the `SpeciesRegistry` class allows
    species id's in the stoichiometry to be linked to records of species data,
    in `Species` data classes.  That link enables, for example,
    to use custom labels in lieu of species id's
    in human-readable reaction representations.

    Note: this class describes the quantitative relationships between species
    participating in a reaction; it does NOT specify the reaction's
    kinetics (i.e., how quickly the reaction proceeds).

    Beyond storing the reaction's stoichiometric information, this class
    provides utilities to:

        - Construct a stoichiometry from reactant and product specifications.

        - Retrieve reactants, products, and the corresponding reaction
          complexes.

        - Generate a human-readable chemical equation.

        - Inspect reaction patterns, including a coarse assessment of
          whether a reaction is consistent with common elementary-reaction
          stoichiometries.

        - Check the consistency of observed concentration changes with the
          reaction's stoichiometry,
          and calculate concentration increments
          based on reaction progress or the increment of a selected species.
    """

    # EXAMPLES below are for the reaction A + E -> B + E

    vector: Mapping[str, int]
        # Signed stoichiometric reaction vector.
        # Maps species id -> signed stoichiometric coefficient (aka stoichiometric number)
        # Reactants are negative; products are positive.
        # Catalysts are not represented here, since their net coefficient is zero.
        # The signed coefficients ν_i, given a set of species X_i,
        #       allow the reaction to be expressed as : ∑i ν_i X_i = 0
        # Note: the ORDER matters in some kinetic models; python dictionaries preserve the order

        # EXAMPLE: {"A": -1, "B": 1}

    catalysts: list[str] = field(default_factory=list)
        # EXAMPLE: ["E"]    (list of species that have a net coefficient of zero in the reaction vector)

    species_registry: SpeciesRegistry = None    # OPTIONAL.  If present, the various species id's will refer
                                                # to objects in this registry.  However, their existence is NOT enforced



    def __post_init__(self) -> None:
        """
        Automatically invoked by the constructor, just before it terminates.

        Enforce non zero values in the signed stoichiometric coefficients;
        also enforce the presence of at least 1 reactant and 1 product

        :return: None
        """
        for sp, coeff in self.vector.items():
            assert coeff != 0, f"Stoichiometry instantiation: coefficients cannot be zero (species \"{sp}\") - " \
            f"if you want to specify an enzyme/catalyst, pass it as a list to the argument `catalysts`"

        assert self.get_reactant_list(exclude_catalysts=True) != [], \
            f"Stoichiometry instantiation: no reactants are present in this stoichiometry ({self.vector})"

        assert self.get_product_list(exclude_catalysts=True) != [], \
            f"Stoichiometry instantiation: no products are present in this stoichiometry ({self.vector})"

        # TODO: consider auto-registration of species in the species registry,
        #       or alternatively rejecting non-existing species,
        #       if `species_registry` is set



    def __str__(self) -> str:
        str = f"`Stoichiometry` data class object representing the reaction:  {self.standard_chemical_formula()}\n" \
              f"    vector : {self.vector}\n    catalysts : {self.catalysts}\n"
        if self.species_registry is None:
            str += "    species_registry : NOT associated to any registry"
        else:
            str += f"    species_registry : Associated to a registry containing {self.species_registry.number_of_species()} species"

        return str



    def to_dict(self) -> dict:
        """
        Return a dictionary form of the stoichiometry,
        mapping all species id's to their SIGNED stoichiometric coefficients.
        IMPORTANT: catalysts, if any, carry a net signed stoichiometric coefficient of zero.

        :return:    A dictionary with the mapping of the species id's
                    to their signed stoichiometric coefficients
        """
        d = dict(self.vector).copy()  # Clone the dictionary
        for cat in self.catalysts:
            d[cat] = 0

        return d



    def get_reaction_vector(self) -> Mapping[str, int]:
        """
        Following Martin Feinberg's "Foundations of Chemical Reaction Network Theory",
        we define the "reaction vector" of a reaction y -> y' (where y any y' are vectors)
        as:  y' - y

        IMPORTANT: Note that CATALYSTS, if any, are NOT included.

        The component of (y′ − y) corresponding to species s is  y′_s − y_s,
        i.e the difference between the stoichiometric coefficient of s in the product complex y′ (the right-hand side of the reaction)
        and its stoichiometric coefficient in the reactant complex y (the left-hand side of the equation).
        This difference is the net number of molecules of s
        produced with each occurrence of the reaction y → y′.

        Other terms for reaction vectors: "reaction difference vector", or "reaction increment"
        ~~~
        EXAMPLE: for reaction  A + E -> 2P + Q + E
                 the reactant complex y is:     A + E
                 while product complex y′ is:   2P + Q + E
                 and the corresponding reaction vector y′ - y is:  2P + Q - A
                 The non-zero components of the reaction vector,
                 written as a mapping, are: {"A": -1, "P": 2, "Q": 1}
        ~~~

        :return:    The non-zero components of the reaction vector,
                        written as a dict mapping from species id to its component value.
                        EXAMPLE: {"A": -1, "P": 2, "Q": 1}
        """
        # Note that catalysts, if any, are NOT included
        return self.vector




    def get_reactant_ids(self, exclude_catalysts=False) -> set[str]:
        """
        Return the set of all reactant species id's

        :param exclude_catalysts:   [OPTIONAL] If True, any involved catalysts will be excluded;
                                        by default, False
        :return:                    The set of all reactant species id's
        """
        # TODO: always exclude catalysts
        s = { k for k,v in self.vector.items()  if v < 0 }    #  Set construction

        if not exclude_catalysts:
            s |= { c for c in self.catalysts}   # Set union

        return s



    def get_reactant_list(self, exclude_catalysts=False) -> list[tuple[int, str]]:
        """
        Return all reactants as a LIST of stoichiometric terms,
        i.e. a list of pairs of the form (stoichiometry coefficient, species id)

        Catalysts are OPTIONALLY excluded.
        ~~~
        EXAMPLE: if self.vector is {"A": -2, "B":- 2, "P": 3}
                 and self.catalysts is ["E"]
                 then return [(2, "A"), (2, "B"), (1, "E")]     (with the default exclude_catalysts=False)

        :param exclude_catalysts:   [OPTIONAL] If True, any applicable catalysts are excluded;
                                        by default, False
        :return:                    A list of pairs.   EXAMPLE: [(2, "A"), (2, "B"), (1, "E")]
        """
        r_l = [ (-v, k)
                    for k,v in self.vector.items() if v < 0]

        if exclude_catalysts:
            return r_l

        return  r_l + [(1, c) for c in self.catalysts]



    def get_product_ids(self, exclude_catalysts=False) -> set[str]:
        """
        Return the set of all product species id's

        :param exclude_catalysts:   [OPTIONAL] If True, any applicable catalysts are excluded;
                                        by default, False
        :return:
        """
        s = { k for k,v in self.vector.items()  if v > 0 }    #  Set construction

        if not exclude_catalysts:
            s |= { c for c in self.catalysts}   # Set union

        return s



    def get_product_list(self, exclude_catalysts=False) -> list[tuple[int, str]]:
        """
        Return all products as a LIST of stoichiometric terms,
        i.e. a list of pairs of the form (stoichiometry coefficient, species id)

        Catalysts are OPTIONALLY excluded.
        ~~~
        EXAMPLE: if self.vector is {"A": -2, "B":- 2, "P": 3}
                 and self.catalysts is ["E"]
                 then return [(3, "P"), (1, "E")]       (with the default exclude_catalysts=False)

        :param exclude_catalysts:   [OPTIONAL] If True, any applicable catalysts are excluded;
                                        by default, False
        :return:                    A list of pairs.  EXAMPLE: [(3, "P"), (1, "E")]
        """
        p_l = [  (v, k)
                    for k,v in self.vector.items() if v > 0]

        if exclude_catalysts:
            return p_l

        return  p_l +  [(1, c) for c in self.catalysts]



    def get_products_as_dict(self) -> dict:
        # TODO: test
        d = {k: v for k,v in self.vector.items() if v > 0}
        for cat in self.catalysts:
            d[cat] = 1

        return d



    def get_all_species_ids(self, exclude_catalysts=False) -> Set[str]:
        """
        Return the SET of the id's of ALL the species appearing in this reaction

        :param exclude_catalysts:
                [OPTIONAL] If True, any applicable catalysts are excluded;
                by default, False
        :return:
                A SET of the id's of the species involved in this reaction
                Note: being a set, it's NOT in any particular order
        """
        s = { k for k,_ in self.vector.items() }    #  Set construction

        if not exclude_catalysts:
            s |= { c for c in self.catalysts}   # Set union

        return s



    def get_reaction_complexes(self, use_labels=False) -> tuple:
        """
        It separates the reactants and products in a pair;
        basically (the left-hand side, the right-hand side).
        Following Martin Feinberg's "Foundations of Chemical Reaction Network Theory",
        a reaction is:  reactant complex -> product complex
        ~~~
        EXAMPLE: for reaction  A + E -> 2P + Q + E
                 the reactant complex is:     A + E
                 while product complex is:   2P + Q + E
                 So, this function will return  ( {"A": 1, "E": 1} ,  {"P": 2, "Q": 1, "E": 1} )
        ~~
        :param use_labels:  [OPTIONAL] If True, the Species "label" attribute is used instead of its species id;
                                in order to use this option, a SpeciesRegistry must have been declared.
                                Default is False
        :return:            The pair (reactants complex , products complex).
                            Each term is a dictionary, indexed by the species id, or optionally by its "label" instead
        """
        if use_labels:
            assert self.species_registry is not None, \
                "get_reaction_complexes(): in order to use labels instead of species id, \n" \
                "you must first set the `species_registry` attribute of the Stoichiometry data class"

        d = self.vector     # EXAMPLE: EXAMPLE: {"A": -1, "B": 1}
        reactants = {k:-v  for k,v in d.items() if v < 0}
        for cat in self.catalysts:
            reactants[cat] = 1

        products = {k:v    for k,v in d.items() if v > 0}
        for cat in self.catalysts:
            products[cat] = 1

        if not use_labels:
            return (reactants, products)

        reactants_by_label = {self.species_registry.get_value(species_id=k, field="label", default=k): v
                                    for k,v in reactants.items()}
        products_by_label = {self.species_registry.get_value(species_id=k, field="label", default=k): v
                                    for k,v in products.items()}

        return (reactants_by_label, products_by_label)



    def _standard_form_complex(self, complex :dict[str]) -> str:
        """
        Return a user-friendly form of a "complex" (a side of a chemical equation)

        EXAMPLE:  turn {"Fe": 1, "Cl": 2}  into  "Fe + 2 Cl"

        :param complex:     A dictionary encoding either side of a chemical equation
        :return:            A string with a user-friendly form of a side of a chemical equation
        """
        formula_list = []
        for species_name, stoichiometry in complex.items():

            if stoichiometry == 1:
                term = species_name
            else:
                term = f"{stoichiometry} {species_name}"

            formula_list.append(term)

        return " + ".join(formula_list)



    def standard_chemical_formula(self, reversible=False, use_labels=False) -> str:
        """
        Return,  as a string, a user-friendly plain-text form of the reaction

        :param reversible:  [OPTIONAL] If True, a double arrow (<->) is used instead of a single one; default is False
        :param use_labels:  [OPTIONAL] If True, the Species "label" attribute is used instead of its species id;
                                in order to use this option, a SpeciesRegistry must have been declared.
                                Default is False
        :return:
        """
        reactants, products = self.get_reaction_complexes(use_labels=use_labels)

        arrow = " <-> " if reversible else " -> "

        return self._standard_form_complex(reactants) + arrow + self._standard_form_complex(products)



    def reaction_pattern(self) -> tuple[int, int, int]:
        """
        Return the triplet (n_reactant_species, n_product_species, n_catalyst_species)
        The stoichiometry coefficients are NOT considered.
        Catalysts, if present, are counted separated, and NOT included under either "reactants" or "products"
        ~~~
        EXAMPLES:
            The reaction A + B -> C      gives (2, 1, 0)
            The reaction 2A -> P         gives (1, 1, 0)
            The reaction A + E -> B + E  gives (1, 1, 1)
        ~~~

        :return:    A triplet of integers (n_reactants, n_products, n_catalysts)
        """
        values = self.vector.values()     # EXAMPLE: dict_values([-1, 1])

        negative_count = sum(v < 0 for v in values)
        positive_count = sum(v > 0 for v in values)
        zero_count     = len(self.catalysts)

        return (negative_count, positive_count, zero_count)



    def is_elementary_like(self) -> bool:
        """
        Return True if the reaction is of the form A->B, A->B+C, A->2B, A+B->C, or 2A->B
        IMPORTANT:  this stoichiometry check is neither sufficient nor strictly necessary for
                    a reaction to be elementary.
                    This function is meant as a coarse check - for example, for the purpose of
                    providing plausible defaults for common reaction types

        :return:    True if the stoichiometry is consistent with typical elementary reactions,
                        or False otherwise
        """
        if len(self.vector) > 3 or self.catalysts != []:
            return False

        # If we get thus far, we have at most 3 terms in the overall reaction - and no catalysts

        coeffs = sorted(self.vector.values())

        patterns = [
                        [-1, 1],        # unimolecular rearrangement/isomerization
                        [-1, 1, 1],     # decomposition
                        [-1, 2],        # decomposition
                        [-1, -1, 1],    # synthesis
                        [-2, 1]         # synthesis
                ]

        return coeffs in patterns



    def rename_species(self, mapping :dict, species_registry=None) -> Stoichiometry:
        """
        Return a new "Stoichiometry" object with the species id's (reactants, products or catalysts)
        renamed based on the given mapping

        :param mapping:
                EXAMPLE:  {"P": "Product", "E": "Enzyme"}
        :param species_registry:
                [OPTIONAL] Object of type "SpeciesRegistry"
        :return:
                A new "Stoichiometry" object derived from the current one
        """
        renamed_vector = { mapping.get(key, key): value
                                for key, value in self.vector.items()
                         }
        renamed_catalysts = [
                                mapping.get(item, item)
                                    for item in self.catalysts
                            ]
        return  Stoichiometry(vector=renamed_vector,
                             catalysts=renamed_catalysts,
                             species_registry=species_registry)



    #####################################################################################################

    '''                              ~   CONCENTRATIONS-RELATED  ~                                    '''

    def ________CONCENTRATIONS_RELATED________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    def consistency_checker(self, conc_before :dict, conc_after :dict) -> None:
        """
        Investigate the change in the concentration of the species involved in the reaction,
        to ascertain whether the change is consistent with the reaction's stoichiometry.

        In other words, a "stoichiometric-ratio consistency check"

        More formally stated, for a single reaction,
        with a reaction vector ν = (ν_A, ν_B, ...)  , where the coefficients are signed numbers,
        and the observed concentration change Delta c = conc_after - conc_before ,
        the question is whether there exists a single scalar "reaction extent" ξ such that
        Δc = ξ ν

        :param conc_before: A dict that maps species `id` to its initial concentration
        :param conc_after:  A dict that maps species `id` to its final concentration
        :return:            None.  Raise an Exception if the change in reactant/product concentrations
                                is not consistent with the reaction's stoichiometry
        """
        assert len(conc_before) == len(self.vector), \
            f"consistency_checker(): the argument `conc_before` must contain exactly the same keys " \
            f"as the species in this reaction: {list(self.vector.keys())}"

        assert len(conc_after) == len(self.vector), \
            f"consistency_checker(): the argument `conc_after` must contain exactly the same keys " \
            f"as the species in this reaction: {list(self.vector.keys())}"

        delta_conc = {}
        for sp,conc in conc_before.items():
            assert sp in self.vector, \
                f"consistency_checker(): the species \"{sp}\" appearing in the argument `conc_before` " \
                f"is not part of the reaction: {self.vector}"

            assert sp in conc_after, \
                f"consistency_checker(): the species \"{sp}\" appearing in the argument `conc_before` " \
                f"is not found among the species provided to the argument `conc_after`: {conc_after}"

            delta_conc[sp] = conc_after[sp] - conc_before[sp]

        #print("delta_conc: ", delta_conc)

        # Example: if the reaction's signed stoichiometric coefficient are
        #          {"A": -1, "B": 1, "E": 0}
        #          then a delta_conc of {"A": -10, "B": 10, "E": 0}
        #          is consistent because of multiple of the reaction vector
        ratio = None
        # Loop over all the values of delta_conc,
        # and make sure they are all the same multiple of the corresponding reaction coefficients
        for sp,conc in delta_conc.items():
            if self.vector[sp] == 0:
                continue
            if ratio is None:
                ratio = delta_conc[sp] / self.vector[sp]
                #print("ratio: ", ratio)
            else:
                assert np.allclose(delta_conc[sp], ratio * self.vector[sp]), \
                    f"consistency_checker(): the delta concentration {delta_conc} " \
                    f"is incompatible with the reaction's stoichiometry of {self.vector}"



    def concentration_increments_from_velocity(self, rate :float, delta_time :float) -> dict:
        """
        Compute the signed concentration changes of all species over a time interval,
        given the reaction velocity (based on the reaction's stoichiometric coefficients.)

        The method multiplies the reaction velocity by the time interval to obtain
        the reaction progress, then scales each stoichiometric coefficient by that
        amount.  Negative increments indicate consumption; positive increments
        indicate production.

        Catalysts are not included in the result, since they do not participate
        in the net stoichiometric change.

        :param rate:        Reaction velocity (in units of concentration per unit time).
                                A positive value corresponds to the forward direction defined by the
                                stoichiometric vector
        :param delta_time:  Time interval over which to calculate the concentration changes

        :return:            A dictionary mapping each species ID to its concentration
                                increment over the specified time interval.
                                EXAMPLE (for a reaction A->B) : {"A": -10., "B": 10.}
        """
        reaction_progress = rate * delta_time

        delta_conc = {k: v * reaction_progress
                         for k, v in self.vector.items()}
        return delta_conc


    def compute_concentration_increments(self, species_id: str, delta_conc: float) -> dict[str, float]:
        """
        Compute the concentration increments of ALL species participating
        in the reaction, given the increment of one selected species.

        The increments are derived from the reaction's stoichiometric vector.

        EXAMPLE:
            For reaction  2 A + B -> 2 P

            If delta_conc = 16 for species P, the returned dictionary is:
                {"A": -16, "B": -8, "P": 16}

        Catalysts, if any, are included with an increment of zero.

        :param species_id:      Species whose concentration increment is supplied.
                                Must have a non-zero stoichiometric coefficient.
        :param delta_conc:      Signed concentration increment of the selected species.
        :return:                Dictionary mapping all reaction species id's to their
                                respective signed concentration increments.

        Raises:
            ValueError: If the reference species is not suitable, the increment
                        is non-finite, or the proposed update would result in
                        a negative concentration beyond floating-point tolerance.
        """

        # Make sure the reference species has a non-zero stoichiometric coefficient
        if species_id not in self.vector:
            if species_id in self.catalysts:
                raise ValueError(
                    f'compute_concentration_increments(): species "{species_id}" '
                    f'is a catalyst and has no net stoichiometric coefficient'
                )

            raise ValueError(
                f'compute_concentration_increments(): species "{species_id}" '
                f'is not part of this reaction'
            )


        if not np.isfinite(delta_conc):
            raise ValueError(
                "compute_concentration_increments(): delta_conc must be finite"
            )

        # Calculate the increment in REACTION EXTENT
        extent_increment = delta_conc / self.vector[species_id]

        # Derive the concentration increment of every species
        increments = {
            sp: extent_increment * coeff
            for sp, coeff in self.vector.items()
        }

        # Catalysts have no net concentration change
        for catalyst in self.catalysts:
            increments[catalyst] = 0.0

        return increments





    #####################################################################################################

    '''                              ~   ALTERNATE CONSTRUCTOR  ~                                     '''

    def ________ALTERNATE_CONSTRUCTOR________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    @classmethod
    def from_reactants_products(cls, reactants :list|str, products :list|str, species_registry=None) -> Stoichiometry:
        """
        This serves as an "alternate constructor / factory" for the Stoichiometry dataclass.
        Notice that this is a CLASS method (not a method of an instantiated Stoichiometry object).
        ~~~
        EXAMPLE:
            stoich_obj = Stoichiometry.from_reactants_products(reactants="A", products=["B", (2,"C")])

        :param reactants:
                A string,
                or a list whose elements are either strings or pairs of the form (stoichiometry, species id);
                whenever strings are used, the stoichiometry coefficient is taken to be 1
        :param products:
                A string,
                or a list whose elements are either strings or pairs of the form (stoichiometry, species id);
                whenever strings are used, the stoichiometry coefficient is taken to be 1
        :param species_registry:
                [OPTIONAL] Object of class "SpeciesRegistry"

        :return:
                A dataclass object of type "Stoichiometry"
        """
        # TODO: also accept sets in lieu of lists

        assert reactants is not None, \
            "from_reactants_products(): the argument `reactants` is a required one"
        if type(reactants) == str:
            reactants = [reactants]
        else:
            assert type(reactants) is list, \
                "from_reactants_products(): the argument `reactants` must be a list or a string"

        assert products is not None, \
            "from_reactants_products(): the argument `products` is a required one"
        if type(products) == str:
            products = [products]
        else:
            assert type(products) is list, \
                "from_reactants_products(): the argument `products` must be a list or a string"


        coeffs = {}     # Signed stoichiometric coefficients
        r = {}          # Standardized reactants: used for error checking
        p = {}          # Standardized products:  used for error checking

        for term in reactants:
            if type(term) is str:       # EXAMPLE : "R"
                c, species = 1, term
            else:                       # EXAMPLE : (2, "R")
                assert (type(term) is tuple) and (len(term) == 2), \
                    "from_reactants_products(): List elements in argument `reactants` must be strings or pairs of the form (int, string)"
                c, species = term

            assert type(c) is int, \
                "from_reactants_products(): List elements in argument `reactants` must be strings or pairs of the form (int, string)"
            assert type(species) is str, \
                "from_reactants_products(): List elements in argument `reactants` must be strings or pairs of the form (int, string)"

            coeffs[species] = coeffs.get(species, 0) - c    # Accumulate the sum of the SIGNED stoichiometric coefficients for this species
            r[species] = r.get(species, 0) + c              # Accumulate the UN-signed coefficients for the reactants


        for term in products:
            if type(term) is str:       # EXAMPLE : "P"
                c, species = 1, term
            else:                       # EXAMPLE : (2, "P")
                assert (type(term) is tuple) and (len(term) == 2), \
                    "List elements in argument `products` must be strings or pairs of the form (int, string)"
                c, species = term

            assert type(c) is int, \
                "from_reactants_products(): List elements in argument `reactants` must be strings or pairs of the form (int, string)"
            assert type(species) is str, \
                "from_reactants_products(): List elements in argument `reactants` must be strings or pairs of the form (int, string)"

            coeffs[species] = coeffs.get(species, 0) + c    # Accumulate the sum of the SIGNED stoichiometric coefficients for this species
            p[species] = p.get(species, 0) + c              # Accumulate the UN-signed coefficients for the products


        vector = {k: v for k,v in coeffs.items() if v != 0}
        catalysts = [k for k,v in coeffs.items() if v == 0]


        # Catch identical reaction sides, even if terms are reshuffled
        if r == p:      # Alternatively:    if vector == {} and catalysts != []
            lhs = [f"{v} {k}" for k,v in r.items()]             # EXAMPLE : ["2 A" , "3 B"]
            rhs = [f"{v} {k}" for k,v in p.items()]             # EXAMPLE : ["2 A" , "3 B"]
            msg = f"{' + '.join(lhs)} -> {' + '.join(rhs)}"     # EXAMPLE: "2 A + 3 B  -> 2 A + 3 B"
            raise Exception(f"from_reactants_products(): the two sides of the reaction can't be identical! \"{msg}\"")


        # Instantiate and return a Stoichiometry dataclass
        return cls(
            vector=vector,
            catalysts=catalysts,
            species_registry=species_registry
        )
