import math
import numpy as np

from typing import Literal
from life123.visualization.py_graph_visual import PyGraphVisual
from life123.visualization.graphic_log import DisplayNetwork
from life123.reactions import ReactionDefinition, SimulationReaction
from life123.species_index_map import SpeciesIndexMap
from life123.species_registry import SpeciesRegistry



class ReactionRegistry:
    """
    Manage a list of reactions, and the reaction-specific objects (defined in reactions.py file),
    such as ReactionUnimolecular, ReactionSynthesis, ReactionDecomposition, ReactionGeneric, ReactionEnzyme, etc.

    Instances of this class are typically used by UniformCompartment objects,
    or any other high-level module that needs access to the reactions.

    A ReactionRegistry object may be shared by multiple UniformCompartment objects IF the latter
    all make use of ALL the registered reactions  (i.e. no "pick and choose" some of the reactions.)
    """

    def __init__(self, species_registry=None):

        """
        :param species_registry:    [OPTIONAL] Object of type "SpeciesRegistry";
                                        if not passed, it will get instantiated automatically -
                                        and then it can be obtained by means of the method get_species_data()
        """

        self.version = 0        # A mutation counter used for "lazy synchronization" with higher-level modules using this class.
                                #   Whenever this registry is modified
                                #   (for example, a high-level module may call it when adding a reaction),
                                #   its `version` number gets increased;
                                #   clients of this module can inspect changes when they need to interact with this registry

        if species_registry is None:
            self.species_registry = SpeciesRegistry()
        else:
            self.species_registry = species_registry


        self.reaction_defn_list = []    # List of "ReactionDefinition" objects
        self.reaction_list = []         # List of "SimulationReaction" objects


        self.active_chemicals = set()   # Set of the id's of species - NOT counting pure catalysts - involved
                                        # in any of the registered reactions.
                                        # CAUTION: the concept of "active chemical" might change in future versions, where only SOME of
                                        #          the reactions are simulated.  TODO: it might better belong to UniformCompartment





    #####################################################################################################

    '''                                          ~   TO VIEW  ~                                       '''

    def ________VIEW________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def __repr__(self) -> str:
        """
        Provide a string description about this object;
        automatically invoked when printing it.

        :return:    An informative string
        """
        return f'Object "ReactionRegistry", with {self.number_of_reactions()} reactions.\n' \
               f'A list of them can be accessed with get_all_reactions(), or summarized with describe_reactions()'



    def number_of_reactions(self) -> int:
        """
        Return the number of chemical reactions, as provided to the simulator
        (the number of DERIVED "SimulationReaction" objects)

        :return:    The number of reactions seen by the simulator
        """
        return len(self.reaction_list)


    def number_of_reaction_definitions(self) -> int:
        """
        Return the number of registered chemical reactions, as originally defined by the user
        (the number of "ReactionDefinition" objects)

        :return:    The number of reactions defined by the user
        """
        return len(self.reaction_defn_list)


    def get_all_reactions(self) -> list:
        """
        Return the list of all the "simulation reactions" that have been created.
        Note: this number might be higher than the number of reactions specified by the user,
              because some overall reactions are modeled by means of multiple "simulation reactions"

        :return:    A list of "SimulationReaction" objects,
                        in the order in which the reactions were registered
        """
        return self.reaction_list



    def get_all_reaction_indexes(self) -> [int]:
        """
        Return a list of the reaction index numbers of all the reactions

        :return:    A list of integers, to identify all the reactions by their indexes
        """
        return list(range(0, self.number_of_reactions()))



    def assert_valid_rxn_index(self, index :int) -> None:
        """
        Raise an Exception if the specified reaction index isn't valid

        :param index:   An integer that indexes the reaction of interest (numbering starts at 0)
        :return:        None
        """
        assert self.number_of_reactions() > 0, \
            f"assert_valid_rxn_index(): there are no reactions defined yet.  Use add_reaction() to add them first"

        assert (type(index) == int), \
            f"assert_valid_rxn_index(): the requested reaction index must be an integer; " \
            f"the provided value ({index}) is of type {type(index)}"

        assert 0 <= index < self.number_of_reactions(), \
            f"assert_valid_rxn_index(): the requested reaction index is not the expected range [0 to {self.number_of_reactions() - 1}], inclusive; " \
            f"the value passed was: {index} (there is no reaction whose index is {index})"



    def get_species_registry(self) -> SpeciesRegistry:
        """
        Return the "SpeciesRegistry" object being used

        :return:    Object of type "SpeciesRegistry"
        """
        return self.species_registry



    def get_reaction(self, i :int) -> SimulationReaction:
        """
        Return the data structure of the i-th reaction,
        in the order in which reactions were added (numbering starts at 0)

        :param i:   An integer that indexes the reaction of interest (numbering starts at 0)
        :return:    A "SimulationReaction object
        """
        self.assert_valid_rxn_index(i)

        return self.reaction_list[i]



    def get_reactants(self, i :int) -> [(int, str)]:
        """
        Return a list of pairs with details of the reactants of the i-th reaction.
        Each pair represents a "complex" of the reaction reactants

        :param i:   The index (0-based) to identify the reaction of interest
        :return:    A list of pairs of the form (stoichiometry, chem labels)
        """
        rxn = self.get_reaction(i)
        return rxn.stoichiometry.get_reactant_list()


    def get_reactants_formula(self, i :int) -> str:
        """
        Return a string with a user-friendly form of the left (reactants) side of the reaction formula

        :param i:   The index (0-based) to identify the reaction of interest
        :return:    A string with a user-friendly form of the left (reactants) side of the chemical reaction
        """
        rxn = self.get_reaction(i)
        return rxn.extract_reactants_formula()



    def get_products(self, i :int) -> [(int, str)]:
        """
        Return a list of pairs with details of the products of the i-th reaction.
        Each pair represents a "complex" of the reaction products

        :param i:   The index (0-based) to identify the reaction of interest
        :return:    A list of pairs of the form (stoichiometry, species id)
        """
        rxn = self.get_reaction(i)
        return rxn.stoichiometry.get_product_list()


    def get_products_formula(self, i :int) -> str:
        """
        Return a string with a user-friendly form of the right (products) side of the reaction formula

        :param i:   The index (0-based) to identify the reaction of interest
        :return:    A string with a user-friendly form of the right (products) side of the chemical reaction
        """
        rxn = self.get_reaction(i)
        return rxn.extract_products_formula()       # TODO: fix



    def get_forward_rate(self, i :int) -> float:
        """
        Return the value of the forward rate constant of the i-th reaction

        :param i:   The integer index (0-based) to identify the reaction of interest
        :return:    The value of the forward rate constant for the above reaction
        """
        # TODO: OBSOLETE
        rxn = self.get_reaction(i)
        return rxn.extract_forward_rate_constant()


    def get_reverse_rate(self, i :int) -> float:
        """
        Return the value of the reverse (back) rate constant of the i-th reaction

        :param i:   The integer index (0-based) to identify the reaction of interest
        :return:    The value of the reverse (back) rate constant for the above reaction
        """
        # TODO: OBSOLETE
        rxn = self.get_reaction(i)
        return rxn.extract_reverse_rate_constant()



    def get_species_in_single_reaction(self, rxn_index :int) -> set[str]:
        """
        Return the SET of the id's
        of all the species participating in the reaction with the specified index

        :param rxn_index:   An integer with the (zero-based) index to identify the reaction of interest
        :return:            A SET of indices of the id's of the species involved in the above reaction
                                Note: being a set, it's NOT in any particular order
        """
        return self.get_reaction(rxn_index).stoichiometry.get_all_species_ids()


    def get_species_in_any_reaction(self, sort=False) -> list[str]:
        """
        Return a list of the id's of all the species
        involved in ANY of the registered reactions,
        but NOT counting species that always appear
        in a catalytic role in all the reactions they participate in
        (if a species participates in a non-catalytic role in ANY reaction, it'll appear here)

        The list is not in any particular order, unless `sort` is True.

        :param sort:    If True, the list is sorted by species id
        :return:        A list of species id's
        """
        if not sort:
            return list(self.active_chemicals)

        return sorted(self.active_chemicals)



    def get_reactions_participating_in(self, species_id :str, side :str) -> list[ReactionDefinition]:
        """
        Return a list of all the reactions that the given species
        is involved in

        :param species_id:  To identify a particular species
        :param side:        Either "reagent" or "product"
        :return:            List of "ReactionDefinition" objects
        """
        assert side == "reagent" or side == "product", \
            "get_reactions_participating_in(): argument `side` must be either 'reagent' or 'product'"

        rxns_found_in = []
        for rxn_defn in self.reaction_defn_list:
            if side == "reagent":
                if species_id in rxn_defn.extract_reactant_ids():
                    rxns_found_in.append(rxn_defn)
            else:
                 if species_id in rxn_defn.extract_product_ids():
                    rxns_found_in.append(rxn_defn)


        return rxns_found_in



    def number_of_active_chemicals(self) -> int:
        """
        Return the number of all the species
        involved in ANY of the registered reactions,
        but NOT counting chemicals that always appear
        in a catalytic role in all the reactions they participate in
        (if a chemical participates in a non-catalytic role in ANY reaction, it'll appear here)
        """
        return len(self.active_chemicals)





    #####################################################################################################

    '''                             ~   TO MODIFY THE REACTIONS  ~                                    '''

    def ________MODIFY_REACTIONS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def add_elementary_reaction(self, reactants :str|list, products :str|list,
                                thermodynamic_parameters=None, temp=None,
                                kinetic_parameters=None) -> int:
        """
        Create and register a new SINGLE elementary chemical reaction,
        optionally including its kinetic and/or thermodynamic data.
        All the involved chemicals can be either previously registered, or not.

        :param reactants:           A string or pair of strings; for reactions such as 2 A -> P, pass ["A", "A"]
        :param products:            A string or pair of strings; for reactions such as A -> 2 P, pass ["P", "P"]

        :param thermodynamic_parameters:    [OPTIONAL]
        :param temp:                [OPTIONAL] Temperature in Kelvins
        :param kinetic_parameters:  [OPTIONAL]

        :return:                    Integer index of the newly-added reaction
                                        (in the list self.reaction_list, stored as object variable)
        """
        # Turn `reactants` and `products` into lists, if not already lists
        if type(reactants) == str:
            reactants = [reactants]
            n_reactants = 1
        else:
            n_reactants = len(reactants)
            assert n_reactants <= 2

        if type(products) == str:
            products = [products]
            n_products = 1
        else:
            n_products = len(products)
            assert n_products <= 2

        # Check the plausibility of this really being an elementary reaction
        if (n_reactants, n_products) not in [(1,1), (2,1), (1,2)]:
            raise Exception(f"add_elementary_reaction(): {n_reactants} reactants and {n_products} products don't generally correspond to an elementary reaction")

        return self.add_reaction(reactants=reactants, products=products,
                                 reaction_model="mass action",
                                 thermodynamic_parameters=thermodynamic_parameters,
                                 kinetic_parameters=kinetic_parameters,
                                 temp=temp)



    def add_reaction(self, reactants :str|list, products :str|list,
                     reaction_model=None,
                     autoregister_species=True,
                     thermodynamic_parameters=None,
                     kinetic_parameters=None,
                     temp=None) -> int:
        """
        Create and register a new SINGLE chemical reaction,
        optionally including its kinetic and/or thermodynamic data.
        All the involved chemicals can be either previously registered, or not.

        NOTE: in the reactants and products, if the stoichiometry coefficients aren't specified,
              they're assumed to be 1.

              The full structure of each term in the list of reactants and of products
              is the pair:  (stoichiometry coefficient, species id)

              EXAMPLES of formats to use for each term in the lists of the reactants and of the products:
                "F"         is taken to mean (1, "F") - default stoichiometry
                (2, "F")    is taken to mean (2, "F") - stoichiometry coefficient specified

        :param reactants:
                A string or list of pairs (stoichiometry, species id),
                or simplified terms in various formats; for details, see above
        :param products:
                A string or list of pairs (stoichiometry, species id),
                or simplified terms in various formats; for details, see above

        :param reaction_model:
                [OPTIONAL] Primarily meant for the kinetics.
                Allowed values are:
                    - "mass action"
                    - "michaelis menten"
                    - "single substrate mechanism"
                    - "ordered bi-bi" (EXPERIMENTAL): a coarse-grained, irreversible initial-rate
                            model for two substrates and two products, with one enzyme catalyst; the
                            first listed reactant is the first substrate to bind
                    - "custom"
                For more details, see the class `ReactionModelRegistry`.
                If not provided, it defaults to "mass action" *if* the reaction
                    seems to be elementary from its stoichiometry AND kinetic_parameters.
                If the value "custom" is passed, the dict argument `kinetic_parameters`
                    MUST include the key "rate_function", with a value that is a function that handles the custom kinetics;
                    EXAMPLE:  {"rate_function": Custom_Model.kinetic_rate_first_order}
        :param autoregister_species:
                [OPTIONAL] If True, any species id encountered in the reaction parsing
                will automatically get added to the `species_registry` object, if not already present;
                if False, an Exception is raised if encountering un-registered species.
                Default is True
        :param thermodynamic_parameters:
                [OPTIONAL]
        :param kinetic_parameters:
                [OPTIONAL]
        :param temp:
                [OPTIONAL] Temperature in Kelvins

        :return:
                Integer index of the newly-added reaction
                (in the list self.reaction_list, stored as object variable)
        """
        # TODO: also allow a single term as a tuple.  EXAMPLE:  products=(2, "P")

        # Merge the temp value into the rest of the thermodynamics parameters
        if temp is not None:
            if thermodynamic_parameters is None:
                thermodynamic_parameters = {"temp": temp}
            else:
                if not "temp" in thermodynamic_parameters:
                    thermodynamic_parameters["temp"] = temp
                else:
                    assert math.isclose(temp, thermodynamic_parameters["temp"]), \
                        "add_reaction(): inconsistent `temp` and `thermodynamic_parameters` arguments"

        rxn = ReactionDefinition(reactants=reactants, products=products,
                                 species_registry=self.species_registry,
                                 autoregister_species=autoregister_species,
                                 reaction_model=reaction_model,
                                 thermodynamic_parameters=thermodynamic_parameters,
                                 kinetic_parameters=kinetic_parameters)

        #print(f"add_reaction(): detected reaction type `{reaction_type}`")

        return self.register_reaction(rxn_defn=rxn)



    def register_reaction(self, rxn_defn :ReactionDefinition) -> int:
        """
        Register one or more chemical reactions
        that derive from the given "ReactionDefinition" object.

        Update the following object variables:
            - self.reaction_defn_list   (the "ReactionDefinition" objects)
            - self.reaction_list        (the "SimulationReaction" objects)
            - self.active_chemicals

        :param rxn_defn:    Object of type "ReactionDefinition"

        :return:            Integer index of the newly-added reaction
                                (in the list self.reaction_list, stored as object variable)
        """
        reaction_id = len(self.reaction_list)

        rxn_defn.id = reaction_id

        self.reaction_defn_list.append(rxn_defn)

        sim_rxn_tuple = rxn_defn.sim_reactions
        assert len(sim_rxn_tuple) > 0, \
            f"register_reaction(): no reaction was added " \
            f"(typically caused by not passing a `reaction_model` argument " \
            f"when you added the reaction {rxn_defn.describe(detail='minimal')})"

        for sim_rxn in sim_rxn_tuple:
            self.reaction_list.append(sim_rxn)
            involved_chemicals = sim_rxn.stoichiometry.get_all_species_ids()    # Set of species ID's
            # Update the set of "active chemicals"
            self.active_chemicals |= involved_chemicals     # Union of sets
            #print("~~~~~~ self.active_chemicals UPDATED TO: ", self.active_chemicals)

        self.version += 1       # Update the "mutation counter" of this ReactionRegistry object,
                                # to indicate to client modules that this object has been modified

        return reaction_id



    def clear_reactions_data(self) -> None:
        """
        Get rid of all the reactions; start again with "an empty slate" (but still with reference
        to the same data object about the species and their properties)

        :return:    None
        """
        # TODO: also implement delete_reaction()
        self.reaction_list = []
        self.reaction_defn_list = []
        self.active_chemicals = set()
        self.version += 1       # Update the "mutation counter" of this ReactionRegistry object



    def get_stoichiometric_matrix(self, species_index_map: SpeciesIndexMap) -> np.ndarray:
        """
        Build the stoichiometric matrix for all simulation reactions in this registry.

        The matrix has the form (rows: species) x (columns: reactions).

        Each entry is the net stoichiometric coefficient of a species in a
        reaction, i.e. the reactants have negative coefficients and products have positive ones.

        Row ordering follows the species ordering in `species_index_map`.
        Column ordering follows the list returned by `get_all_reactions()`,
        which contains the compiled SimulationReaction objects.

        Species present in the SpeciesIndexMap but not involved in any reaction
        are represented by rows of zeros.

        NOTE: the stoichiometric matrix describes net concentration changes,
            not every species participating in the kinetic law.
            Therefore, catalysts are not included in the matrix, since they have no net
            stoichiometric change. Consequently, they need not be present in
            `species_index_map` for the purpose of constructing this matrix.

        Edge cases:
            - If there are no reactions, an empty matrix with shape
              (n_species, 0) is returned.
            - If there are no reactions and no mapped species, the shape is (0, 0).
            - Any reactant or product species referenced by a reaction but
              absent from `species_index_map` causes a ValueError.

        :param species_index_map:   A `SpeciesIndexMap` object specifying the
                                        species to include and their row ordering.

        :return:                    Integer NumPy array of shape
                                        (n_species, n_reactions).
                                        Each column contains the signed
                                        stoichiometric change vector of one
                                        reaction in its defined forward direction.

        :raises ValueError:         If a species with a non-zero stoichiometric
                                        coefficient in any reaction is absent
                                        from `species_index_map`.
        """

        # Get all compiled simulation-level reactions, in their registered order.
        # Note: this number may exceed the number of user-defined reactions,
        # because some reaction definitions expand into multiple simulation reactions.
        all_rxns = self.get_all_reactions()       # A list of "SimulationReaction" objects

        # Allocate the matrix using the number of mapped species as the number of rows,
        # and the number of simulation reactions as the number of columns.
        #
        # Starting with zeros also naturally handles species that don't participate
        # in any reaction, as well as registries containing no reactions.
        n_species = species_index_map.number_of_mapped_species()
        n_reactions = len(all_rxns)

        matrix = np.zeros((n_species, n_reactions), dtype=int)

        # Populate one column at a time, using the corresponding reaction's
        # signed stoichiometric coefficients.
        for reaction_idx, rxn in enumerate(all_rxns):

            # Get the net stoichiometric coefficients for this reaction.
            # Example: {"A": -1, "P": 2, "Q": 1}
            #
            # Catalysts are excluded because they have a net coefficient of zero.
            reaction_vector = rxn.stoichiometry.get_reaction_vector()   # EXAMPLE: {"A": -1, "P": 2, "Q": 1}

            for species_id, coefficient in reaction_vector.items():

                # Translate the species ID into its row index
                species_idx = species_index_map.index_of(species_id, enforce=False)

                # Every species with a non-zero stoichiometric coefficient
                # must have a corresponding row in the matrix
                if species_idx is None:
                    raise ValueError(
                        f"get_stoichiometric_matrix(): Reaction index {reaction_idx} "
                        f"references species {species_id!r}, which is absent from the SpeciesIndexMap"
                    )

                # Store this species' net stoichiometric coefficient
                # in the column corresponding to the current reaction.
                matrix[species_idx, reaction_idx] = coefficient

        return matrix





    #####################################################################################################

    '''                             ~   TO DESCRIBE THE REACTIONS  ~                                  '''

    def ________DESCRIBE_REACTIONS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def describe_reactions(self, detail: Literal["minimal", "summary", "full"] = "summary",
                           use_labels=False, conc_dict=None) -> None:
        """
        Print out a user-friendly plain-text form of ALL the reactions.
        If wanting to describe just 1 reaction, use single_reaction_describe()

        :param detail:
                [OPTIONAL] A string that is either "minimal", "summary", "full".
                Default: "summary"
        :param use_labels:
                [OPTIONAL] If True, the Species "label" attribute is used instead of its species id;
                in order to use this option, a SpeciesRegistry must have been declared.
                Default is False
        :param conc_dict:
                [OPTIONAL] If not None, then the half-times are reported, provided that:
                            1) a formula is available to compute it
                            2) all the relevant species concentrations are passed
                            3) the `detail` argument isn't "minimal"

        :return:
                None
        """
        #TODO: maybe implement a Pandas version
        number_rxns = self.number_of_reaction_definitions()  # Note: counting "ReactionDefinition" objects, NOT "SimulationReaction" ones
        if number_rxns == 0:
            print("No reactions were registered.  Use add_reaction()")
            return

        print(f"Number of reactions: {number_rxns} , involving the following species: ", end=' ')

        species_ids = self.get_species_in_any_reaction(sort=True)   # Sorted list of species id

        #print("******** self.active_chemicals : ", self.active_chemicals)
        # If plot colors were registered, show them alongside the species id's
        species_ids_with_colors = []    # EXAMPLE:  ["R" (red), "P" (green)]
        for sp_id in species_ids:
            color = self.species_registry.get_value(species_id=sp_id, field="plot_color")
            if color:
                species_ids_with_colors.append(f'"{sp_id}" ({color})')
            else:
                species_ids_with_colors.append(f'"{sp_id}"')

        species_info = "{" + ", ".join(species_ids_with_colors) + "}"
        print(species_info)

        #print(f"------>  Species involved in the above reactions: {species_ids}")


        # Print a description of EACH REACTION IN TURN
        for i in range(number_rxns):
            #  Loop over each "ReactionDefinition" object
            description = self.single_reaction_describe(rxn_index=i, detail=detail,
                                                        use_labels=use_labels, conc_dict=conc_dict)
            print(f"{i}: {description}")



    def single_reaction_describe(self, rxn_index: int, detail: Literal["minimal", "summary", "full"] = "summary",
                                 use_labels=False, conc_dict=None) -> str:
        """
        Return, as a string, a user-friendly plain-text form of the given reaction

        EXAMPLE ("minimal"):      "CH4 + 2 O2 <-> CO2 + 2 H2O"

        :param rxn_index:
                Integer to identify the reaction ("ReactionDefinition" object) of interest
        :param detail:
                [OPTIONAL] A string that is either "minimal", "summary", "full"
        :param use_labels:
                [OPTIONAL] If True, the Species "label" attribute is used instead of its species id;
                in order to use this option, a SpeciesRegistry must have been declared.
                Default is False
        :param conc_dict:
                [OPTIONAL] If not None, then the half-time is reported, provided that:
                            1) a formula is available to compute it
                            2) all the relevant species concentrations are passed
                            3) the `detail` argument isn't "minimal"

        :return:
                A string with a description of the specified reaction
        """
        rxn_defn = self.reaction_defn_list[rxn_index]   # Object of type "ReactionDefinition"

        return rxn_defn.describe(detail, use_labels=use_labels, conc_dict=conc_dict)
                # Invoke a method of the individual "ReactionDefinition" object



    def extract_thermodynamics_data(self) -> dict:
        """
        Extract the thermodynamics data for all the reactions,
        and assemble together all the values for delta_H, delta_S, delta_G, K_standard
        as Numpy array, in the order in which the reactions were registered.

        :return:    A dictionary with 3 keys ("H", "S", "G", and "K_standard")
        """
        H_list = []
        S_list = []
        G_list = []
        K_list = []
        for rxn in self.get_all_reactions():
            thermo = rxn.get_thermodynamics()
            H_list.append(thermo.delta_H)
            S_list.append(thermo.delta_S)
            G_list.append(thermo.delta_G)
            K_list.append(thermo.K_standard)

        return {"H": np.array(H_list), "S": np.array(H_list), "G": np.array(G_list),
                "K_standard": np.array(K_list)}






    #####################################################################################################

    '''                          ~   FOR CREATION OF NETWORK DIAGRAMS  ~                              '''

    def ________NETWORK_DIAGRAMS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def prepare_graph_network(self) -> dict:
        """
        Prepare and return a data structure with chemical-reaction data in a network format,
        ready to be passed to the front end, for network-diagram visualization with the Cytoscape.js library
        (in the graph module "vue_cytoscape")

        A "bipartite" graph ("Petri net") representation is used for reaction, where the reaction itself - as well as the reactants
        and products - are all turned into graph vertices.

        4 parts are generated, and assembled together as a dictionary with 4 keys: 'nodes', 'edges', 'color_mapping', 'caption_mapping'

        EXAMPLE of the 'nodes' structure part of the returned object for an  A <-> B reaction:
           [{'id': 'C-0', 'labels': ['Chemical'], 'name': 'A', 'diff_rate': None},
            {'id': 'C-1', 'labels': ['Chemical'], 'name': 'B', 'diff_rate': None},

            {'id': 'R-0', 'labels': ['Reaction'], 'name': 'RXN', 'kF': 3.0, 'kR': 2.0, 'K': 1.5, 'Delta_G': -1005.13}
           ]

        EXAMPLE of the 'edges' structure part of the returned object for that same  A <-> B reaction:
           [
            {'id': 'edge-1', 'name': 'produces', 'source': 'R-0', 'target': 'C-1', 'stoich': 1, 'rxn_order': 1},
            {'id': 'edge-2', 'name': 'reacts',   'source': 'C-0', 'target': 'R-0', 'stoich': 1, 'rxn_order': 1}
           ]

        EXAMPLE of `color_mapping`:     {'Chemical': '#8DCC92', 'Reaction': '#D9C8AD'},
        EXAMPLE of `caption_mapping`:   {'Chemical': 'name', 'Reaction': 'name'}}

        :return:    A dictionary with 4 keys: 'nodes', 'edges', 'color_mapping', 'caption_mapping'
        """
        # TODO: manage shapes; e.g., use rectangles for reactions

        graph = PyGraphVisual()     # Object to facilitate data preparation for graph visualization

        # Note: the graph nodes representing Chemicals will be given an id such as "C-123" and a label "Chemical";
        #       the graph nodes representing Reactions will be given an id such as "R-456" and a label "Reaction"

        for i, rxn in enumerate(self.reaction_list):    # Consider each "SimulationReaction" object in turn
            # Add a node representing the reaction
            rxn_id = f"RXN-{i}"               # Example: "RXN-456"
            node_data = {'name': 'RXN', 'formula': rxn.standard_chemical_formula()}

            # Show the parameter of the reaction
            rxn_properties = rxn.source_definition_object.extract_rxn_properties()
            #print(rxn_properties)

            for k,v in rxn_properties.items():
                if type(v) is float:
                    node_data[k] = f"{v:,.6g}"
                else:
                     node_data[k] = f"{v}"

            graph.add_node(node_id=rxn_id, labels='Reaction', properties=node_data)


            # Process all the PRODUCTS of this reaction
            products = rxn.stoichiometry.get_product_list()
            for stoich, species_id in products:
                #chemical_id = f"C-{self.species_data.get_species_index(species_name)}"      # Example: "C-12"
                # Use the species' "sort_order" attribute as a short unique ID
                chemical_id = f"C-{self.species_registry.get_species(species_id).sort_order}"      # Example: "C-12"

                # Add each product to the graph as a node (if not already present)
                properties={'name': species_id}
                if diff := self.species_registry.get_value(species_id=species_id, field="diffusion_rate"):
                    properties['diff_rate'] = diff
                graph.add_node( node_id=chemical_id, labels="Chemical",
                                properties=properties)

                # Append edge from "reaction node" to "product node"
                graph.add_edge(from_node=rxn_id, to_node=chemical_id, name="produces",
                               properties={'stoich': stoich})


            # Process all the REACTANTS of this reaction
            reactants = rxn.stoichiometry.get_reactant_list()
            for stoich, species_id in reactants:
                #chemical_id = f"C-{self.species_data.get_species_index(species_id)}"      # Example: "C-34"
                # Use the species' "sort_order" attribute as a short unique ID
                chemical_id = f"C-{self.species_registry.get_species(species_id).sort_order}"   # Example: "C-34"

                # Add each reactant to the graph as a node (if not already present)
                properties={'name': species_id}
                if diff := self.species_registry.get_value(species_id=species_id, field="diffusion_rate"):
                    properties['diff_rate'] = diff
                graph.add_node(node_id=chemical_id, labels="Chemical",
                               properties=properties)

                # Append edge from "reactant node" to "reaction node"
                graph.add_edge(from_node=chemical_id, to_node=rxn_id, name="reacts",
                               properties={'stoich': stoich})


        graph.assign_color_mapping(label='Chemical', color='graph_green')
        graph.assign_color_mapping(label='Reaction', color='graph_lightbrown')

        graph.assign_caption(label='Chemical', caption='name')
        graph.assign_caption(label='Reaction', caption='id')

        #print(graph)

        return graph.get_graph_data()



    def plot_reaction_network(self, log_file :str, graphic_component="vue_cytoscape_5") -> None:
        """
        Append an interactive plot of the network of reactions to the HTML log file,
        also including a brief summary of all the reactions.

        :param log_file:            The name of the file into which to place the HTML code
                                        to create the interactive network plot.
                                        The suffix ".htm" will be added if it doesn't end with ".htm" or ".html"
                                        If the file already exists, it will get overwritten.
                                        (Note: this file will automatically include an internal reference to the JavaScript
                                        file specified in `graphic_component`)
        :param graphic_component:   The name of a Vue component that accepts a "graph_data" argument,
                                        an object with the following keys
                                        'nodes', 'edges', 'color_mapping' and 'caption_mapping
                                        For more details, see prepare_graph_network()

        :return:                    None
        """
        assert graphic_component == "vue_cytoscape_5", \
            "plot_reaction_network(): the only value supported for argument `graphic_component` is 'vue_cytoscape_5'"

        # Send a brief summary of all the reactions to the HTML log file
        header = "<h3>List of reactions:</h3>\n"

        header += "<pre>"
        number_rxn_defn = self.number_of_reaction_definitions()
        for i in range(number_rxn_defn):    #  ALL reactions
            desc = self.single_reaction_describe(rxn_index=i, detail="minimal")
            header += f"{i}:     {desc}\n"
        header += "</pre>\n"

        graph_data = self.prepare_graph_network()
        # A dictionary with 4 keys: ''nodes', 'edges', 'color_mapping' and 'caption_mapping'

        # Send a plot of the network of reactions to the HTML log file
        #GraphicLog.export_plot(graph_data, graphic_component, unpack=unpack)
        DisplayNetwork.export_plot(graph_data = graph_data,
                                   graphic_component = graphic_component,
                                   filename = log_file, caption=header)
