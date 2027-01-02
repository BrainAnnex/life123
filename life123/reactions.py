from __future__ import annotations      # To facilitate type annotations
import numpy as np
import math
from typing import Set
from typing import Literal
from dataclasses import dataclass, field, asdict
from life123.stoichiometry import Stoichiometry
from life123.thermodynamics import ThermoDynamics
from life123.species_registry import SpeciesRegistry
from life123.kinetics import MassAction_Model, MichaelisMenten_Model, OrderedBiBi_Model, Custom_Model
from life123.kinetics.mass_action_analysis import MassAction_Analysis
from life123.units import show_standard_units, convert, K, C




class ReactionDefinition:
    """
    Represents a chemical reaction as specified by the user, independently
    of its simulation-level implementation.

    `ReactionDefinition` is the user-facing object:
    the authoritative source-level description
    of the original reaction, retaining its identity
    independently of how it is represented internally by the simulator.

    The simulation engine never sees it directly.

    `ReactionDefinition` captures the overall reaction,
    including its reactants and products,
    stoichiometry, selected reaction model, kinetic parameters,
    and thermodynamic properties.

    It associates the reaction with objects including:
        - `SpeciesRegistry`, validating the species involved and optionally
           registering any that are missing.
        - `ReactionThermodynamics`, a dataclass storing the thermodynamic parameters


    FROM "DEFINITION" TO SIMULATION:

        user-level reaction model --->  simulation-level reaction model

        A reaction DEFINITION is what the modeler specifies;
        a SIMULATION reaction is what the numerical engine executes.

        When a reaction model is specified, `ReactionDefinition` delegates its
        translation into a simulator-ready form, to the appropriate "reaction compiler" object.

        Depending on the model, a single definition may  lead to ONE OR MORE `SimulationReaction` objects.
        For example, an explicit multi-step biochemical mechanism can be represented by one
        ReactionDefinition but expanded into several simulation reactions,
        potentially introducing intermediate species.

        In other words, some reaction definitions are compound models and expand into multiple simulation reactions.


    EXAMPLES - specific:
        1) An ordinary mass-action reaction:

            ReactionDefinition
                    ↓
                generates
                    ↓
            SimulationReaction

        2) A mechanistic enzyme reaction (such as S + E <-> SE* -> P + E , when we are given kF_1, kR_1 and kF_2):

            ReactionDefinition
                    ↓
                generates
                    ↓
            SimulationReaction A
            SimulationReaction B


    EXAMPLES - tabulation:

        | User enters                                 | ReactionDefinition | SimulationReaction |
        | --------------------------------------------| ------------------ | ------------------ |
        | A + B -> C,   mass action                   | one                | one                |
        | S -> P, MM mechanism, with kcat, kM         | one                | one                |
        | E+S ⇌ ES* -> E+P , with kF_1, kR_1 and kF_2 | one                | two                |
        | ordered Bi-Bi (coarse-grained)              | one                | one                |
        |*ping-pong Bi-Bi (2 substrates, 2 products)  | one                | several            |

    (*) Not yet implemented
    """

    def __init__(self, reactants :str|list, products :str|list,
                 species_registry :SpeciesRegistry,
                 reaction_model=None,
                 autoregister_species=False,
                 name=None, id=0,
                 thermodynamic_parameters=None,
                 kinetic_parameters=None):
        """

        NOTE: in the reactants and products, if the stoichiometry coefficients aren't specified,
              they're assumed to be 1.

              The full structure of each term in the list of reactants and of products
              is the pair:  (stoichiometry coefficient, species id)

              EXAMPLES of formats to use for each term in the lists of the reactants and of the products:
                "F"         is taken to mean (1, "F") - default stoichiometry
                (2, "F")    is taken to mean (2, "F") - stoichiometry coefficient specified

        :param reactants:
                A string or list of pairs (stoichiometry, species id),
                including enzyme if applicable,
                or simplified terms in various formats; for details, see above
        :param products:
                A string or list of pairs (stoichiometry, species id),
                including enzyme if applicable,
                or simplified terms in various formats; for details, see above

        :param species_registry:
                Object of type "SpeciesRegistry", with info about all the registered species
        :param autoregister_species:
                [OPTIONAL] If True, any species id encountered in the reaction parsing
                will automatically get added to the `species_registry` object, if not already present;
                if False, an Exception is raised if encountering un-registered species.
                Default is False
        :param reaction_model:
                [OPTIONAL] To handle the reaction the kinetics.
                Allowed values are:
                    - "mass action"
                    - "michaelis menten"
                    - "single substrate mechanism"
                    - "ordered bi-bi" (EXPERIMENTAL): a coarse-grained, irreversible initial-rate
                            model for two substrates and two products, with one enzyme catalyst; the
                            first listed reactant is the first substrate to bind
                    - "custom"
                For more details, see the class `ReactionModelRegistry`.
                If not provided, it defaults to "mass action" if the reaction
                seems to be an elementary one, from its stoichiometry and kinetic_parameters.

        :param name:
                [OPTIONAL] An arbitrary string to attach to this reaction
        :param id:
                [OPTIONAL] An ID value for this reaction.
                Typically, an autoincrement managed by the "SpeciesRegistry" object

        :param thermodynamic_parameters:
                [OPTIONAL] A dictionary to contain some of:
                    delta_H: Change in Enthalpy (from reactants to products), in kJ/mol
                    delta_S: Change in Entropy (from reactants to products), in Joules/(mol·K)
                    delta_G:
                    K_standard:
                    temp:    In degrees K

        :param kinetic_parameters:
                [OPTIONAL] A dictionary with entries based on `reaction_model`

        """
        # TODO: also accept sets in lieu of lists for `reactants`/`products`
        # TODO: also accept a single `stoichiometry` argument, in lieu of `reactants`/`products`
        #      (and use it in random_reactions.py)

        self.name = name    # An arbitrary string attached to this reaction
                            #       (for example, a name or annotations)
        self.id = id        # Typically, an autoincrement managed by the "SpeciesRegistry" object
                            #       containing this reaction


        if thermodynamic_parameters is None:
            thermodynamic_parameters = {"delta_H": None, "delta_S": None, "delta_G": None, "K_standard": None, "temp": None}

        delta_H=thermodynamic_parameters.get("delta_H")
        delta_S=thermodynamic_parameters.get("delta_S")
        delta_G=thermodynamic_parameters.get("delta_G")
        K_standard=thermodynamic_parameters.get("K_standard")
        temp=thermodynamic_parameters.get("temp")

        self.thermodynamics: ReactionThermodynamics | None = None

        self.source_kinetic_parameters : dict|None = kinetic_parameters if kinetic_parameters is not None else {}
        self.source_thermodynamic_parameters = thermodynamic_parameters

        self.stoichiometry = None   # A "Stoichiometry" object
                                    #   managing all the stoichiometric coefficients
                                    #   (incl. for catalysts, if applicable)
                                    #   for all species in the reaction

        self.species_registry = species_registry    # Object of type "SpeciesRegistry",
                                                    # meant as the container for this reaction

        self.analytic_solution_family = None    # Available values: "ONE_TO_ONE", "TWO_DISTINCT_TO_ONE", "TWO_IDENTICAL_TO_ONE",
                                                #                   "ONE_TO_TWO_DISTINCT", "ONE_TO_TWO_IDENTICAL"
                                                # TODO: this property belongs to SimulationReaction, not ReactionDefinition
        self.reaction_category = None

        self.reaction_model = reaction_model
        self.sim_reactions :tuple|None = ()     # Tuple of "ReactionSimulation" objects

        self.stoichiometry = self._parse(reactants=reactants, products=products,
                                         autoregister_species=autoregister_species)

        # Process the given thermodynamic data
        self.thermodynamics = ReactionThermodynamics(delta_H=delta_H, delta_S=delta_S, delta_G=delta_G,
                                                     K_standard=K_standard, temp=temp)


        self.reaction_category = self._determine_reaction_category()
        #print(f"detected reaction category `{self.reaction_category}`")

        self.analytic_solution_family = self._determine_analytic_solution_family()
        # TODO: this ought to be done inside ReactionDefinition (NOT SimulationReaction, and then passed along)

        if self.reaction_model is None:
            # Provide a plausible default when the stoichiometry is consistent with typical elementary reactions,
            # and at least of of the 'kF' and 'kR' values are listed as kinetic parameters
            if self.stoichiometry.is_elementary_like():
                if ("kF" in self.source_kinetic_parameters) or ("kR" in self.source_kinetic_parameters):
                    self.reaction_model = "mass action"

        if self.reaction_model is not None:
            self._build_model()



    def __repr__(self) -> str:
        """
        Provide a string description about this object;
        automatically invoked when printing it.

        :return:    An informative string
        """
        return f'Object "ReactionDefinition"\n' \
               f'    To see its thermodynamic parameters, use: get_thermodynamics()\n' \
               f'    To summarize it, use: describe()'



    def _parse(self, reactants :list, products :list, autoregister_species :bool) -> Stoichiometry:
        """
        Parse the reactants and products,
        and set the object variable self.stoichiometry accordingly.

        :param reactants:
                A string or list of pairs (stoichiometry, species id);
                the pairs may be replaced by a string if the stoichiometric coefficient is 1
        :param products:
                A string or list of pairs (stoichiometry, species id);
                the pairs may be replaced by a string if the stoichiometric coefficient is 1
        :param autoregister_species:
                [OPTIONAL] If True, any species id encountered in the reaction parsing
                will automatically get added to the species_registry object, if not already present;
                if False, an Exception is raised if encountering un-registered species
        :return:
                A "Stoichiometry" object
        """
        # TODO: also accept sets in lieu of lists
        # Parse the reactants and products into a "Stoichiometry" object
        stoich_obj = Stoichiometry.from_reactants_products(reactants=reactants, products=products,
                                                           species_registry=self.species_registry)

        # Check whether all the species in the reaction are registered ones (appearing as species_id
        # in `self.species_registry`)
        #mapped_species_id = {}
        for species_id in stoich_obj.get_all_species_ids():
            if not self.species_registry.species_exists(species_id):
                # This value of species_id wasn't found in the Species Registry...
                # ... first, check whether a Label by that name exist
                #located_species_id = self.species_registry.search_species_by_label(label=species_id)
                #if located_species_id is not None:
                    # Found a species whose label value matches
                    #mapped_species_id[species_id] = located_species_id
                #else:
                # No species with the given value as the species_id
                if autoregister_species:
                    self.species_registry.add_single_species(species_id=species_id)
                else:
                    raise Exception(f'ReactionDefinition instantiation: No species with id "{species_id}" exists in the given species registry.  '
                                    f'To automatically add new species to the registry, use the argument:  autoregister_species=True')

        """
        if mapped_species_id:
            # If any re-mapping was carried out
            print("****** REMAPPING OF SPECIES ID's: ", mapped_species_id)
            return stoich_obj.rename_species(mapping=mapped_species_id,
                                             species_registry=self.species_registry
                                            )
        """
        return stoich_obj



    def _build_model(self) -> None:
        """
        Compile this user-level reaction (which we refer to as a "reaction definition")
        into simulation-level reactions.

        Look up the compiler class registered for `self.reaction_model`, then invoke its
        `compile()` method with this reaction definition's stoichiometry, kinetic and
        thermodynamic parameters, species registry, and provenance object.

        The compiler contract is shared by all reaction models:
        return a tuple of `SimulationReaction` objects.
        A simple or coarse-grained model will commonly return a one-element tuple;
        a compiler for an explicit multi-step mechanism
        may return several simulation reactions, potentially after registering
        intermediate species.

        The returned tuple is stored in `self.sim_reactions`. No model-specific
        kinetic calculations belong in this method.

        :return:    None
        """
        # Look up the appropriate "reaction compiler"
        #print(f"reaction_model: {self.reaction_model!r}")    # EXAMPLE: 'mass action'
        reaction_compiler = ReactionModelRegistry.get_compiler_class(model_name=self.reaction_model)
        # EXAMPLE: the `ReactionCompiler_MassAction` class
        #print("reaction_compiler: ", reaction_compiler.__name__)    # EXAMPLE: ReactionCompiler_MassAction

        # Invoke the appropriate member of the "reaction compiler" family of classes;
        # a tuple of "SimulationReaction" objects is returned
        #print("self.analytic_solution_family: ", self.analytic_solution_family)
        sr_tuple = reaction_compiler.compile(stoichiometry=self.stoichiometry,
                                             kinetic_parameters=self.source_kinetic_parameters,
                                             thermodynamics_data=self.thermodynamics,
                                             source_object=self,
                                             species_registry=self.species_registry,
                                             analytic_solution_family=self.analytic_solution_family)

        self.sim_reactions = sr_tuple
        #print("self.sim_reactions: ", self.sim_reactions)



    def _determine_reaction_category(self) -> str:
        """

        :return:
        """
        r, p, c = self.stoichiometry.reaction_pattern()     # number of reactants, products, catalysts

        if c > 0:
            return "Enzymatic"

        # TODO: switch to using signed terms
        reactants = self.stoichiometry.get_reactant_list()
        products = self.stoichiometry.get_product_list()

        if (r == 1 and reactants[0][0] == 1) and (p == 1 and products[0][0] == 1):
            # Reaction is of the type A <-> B               {"A": -1, "B": 1}
            return "Unimolecular rearrangement/isomerization"

        if (r == 1 and reactants[0][0] == 1) \
                and (p == 2 and products[0][0] == 1  and products[1][0] == 1):
            # Reaction is of the type A <-> B + C           {"A": -1, "B": 1, "C": 1}
            return "Unimolecular decomposition"

        if (r == 1 and reactants[0][0] == 1) and (p == 1 and products[0][0] == 2):
            # Reaction is of the type A <-> 2 B             {"A": -1, "B": 2}
            return "Unimolecular decomposition"

        if (r == 2 and reactants[0][0] == 1 and reactants[1][0] == 1) \
            and (p == 1 and products[0][0] == 1):
            # Reaction is of the type A + B <-> C           {"A": -1, "B": -1, "C": 1}
            return "Bimolecular synthesis"

        if (r == 1 and reactants[0][0] == 2) and (p == 1 and products[0][0] == 1):
            # Reaction is of the type 2 A <-> C             {"A": -2, "C": 1}
            return "Bimolecular synthesis"

        return "General one-step"



    def extract_rxn_properties(self) -> dict:
        """
        Create a dictionary with the numerical properties of the given reaction
        (skipping any None values)
        Possible values include:
            - forward and reverse reaction rates (kR and kR, respectively)
            - delta_H, delta_S, delta_G,
            - K_standard (equilibrium constant)

        :return:    EXAMPLE: {'reaction_model': 'mass action', 'delta_H': -30, 'K_standard': 5.0, 'K_c': 5, 'kF': 10, 'kR': 2, 'reversible': True}
        """
        thermo_properties = self.thermodynamics.to_dict()
        sim_rxn_tuple = self.sim_reactions
        if len(sim_rxn_tuple) == 1:
            sim_rxn = sim_rxn_tuple[0]
            kinetic_properties = sim_rxn.model.get_parameters()
            kinetic_properties["reaction_model"] = sim_rxn.model.name
        else:
            kinetic_properties = {}
            for i, sim_rxn in enumerate(sim_rxn_tuple):
                kinetic_properties[f"Rxn{i}: reaction_model"] = sim_rxn.model.name
                for k, v in sim_rxn.model.get_parameters().items():
                    kinetic_properties[f"Rxn{i}: {k}"] = v


        return thermo_properties | kinetic_properties   # Combine the two dictionaries



    def get_thermodynamics(self) -> ReactionThermodynamics:
        """
        Get the "ReactionThermodynamics" object
        associated to the source reaction

        :return:    Object of type "ReactionThermodynamics"
        """
        return self.thermodynamics



    def set_thermodynamics_and_update_kinetics(self, temp=None) -> None:
        """
        Set all the thermodynamic data derivable from the given temperature,
        and all stored kinetic and thermodynamic data.
        Raise an Exception if any inconsistency is detected.

        :param temp:    [OPTIONAL] System temperature in Kelvins.  For now, assumed constant everywhere,
                            and unvarying (or very slowly varying).
                            If the temp gradually changes, periodically call this method.
        :return:        None
        """
        # Process the thermodynamic data, and update various object attributes accordingly
        if temp is not None:
            self.thermodynamics.set_temperature(temp)

        if self.thermodynamics.K_standard is not None:
            for sim_rxn in self.sim_reactions:
                self.reconcile_thermodynamics_kinetics(K_standard=self.thermodynamics.K_standard, model=sim_rxn.model)
                #Reconciler.reconcile(thermodynamics_data=self.thermodynamics, model=sim_rxn.model)
            #self.kinetics.set_rate_constants_from_equilibrium_constant(K=self.thermodynamics.K_standard)


    def reconcile_thermodynamics_kinetics(self, K_standard :float, model):
        """
        If available and feasible, propagate the thermodynamic value K_standard to the given kinetic model

        :param K_standard:
        :param model:
        :return:            None
        """
        if K_standard is None:
            return      # Nothing to do

        if model.supports_equilibrium_constant:
            if model.K_c is not None:
                # Check for inconsistency
                assert math.isclose(model.K_c, K_standard), \
                       "reconcile_thermodynamics_kinetics(): conflict between thermodynamic value `K_standard` and kinetic value `K_c`"
            else:
                # Enrich the kinetic data, from thermodynamic values
                # This will also update other values derivable from it
                model.set_parameters(parameters={"K_c":K_standard}, derived_pars={"K_c"})



    def extract_intermediate(self) -> str|None:
        """
        Return the name of the reaction intermediate species,
        or None if there's no intermediate.

        If more than 1 intermediate is present, raise an Exception

        :return:    The species ID of the reaction intermediate, if present;
                        or None if not present
        """
        sim_rxn_tuple = self.sim_reactions
        #print(len(sim_rxn_tuple))
        if len(sim_rxn_tuple) < 2:
            # If at most one SimulationReaction
            return None

        assert len(sim_rxn_tuple) < 3, \
            "extract_intermediate(): currently not implemented for cases when the reaction definition " \
            "compiles into more than 2 simulation reactions"

        # If we get thus far, we have exactly 2 elements in the tuple
        st_0 = sim_rxn_tuple[0].stoichiometry.to_dict()
        st_1 = sim_rxn_tuple[1].stoichiometry.to_dict()
        overlap = set(st_0) & set(st_1)     # Set intersection
        #print("overlap: ", overlap)        # EXAMPLE: {'ES*', 'E'}

        overlap -= sim_rxn_tuple[0].stoichiometry.get_reactant_ids()     # Set difference
        overlap -= sim_rxn_tuple[1].stoichiometry.get_product_ids()      # Set difference

        assert len(overlap) < 2, \
            "extract_intermediate(): currently not implemented for cases when " \
            "there is more than 1 intermediary"

        if overlap == set():
            return None     # No overlap

        return overlap.pop()    # Extract one element from the set

        #TODO: generalize



    def describe(self, detail: Literal["minimal", "summary", "full"] = "summary",
                 use_labels = False, conc_dict :dict = None) -> str:
        """
        Return, as a string, a user-friendly plain-text form of the reaction,
        optionally plus additional information.

        Note: there is also a version of this function for the "SimulationReaction" class

        :param detail:
                [OPTIONAL] Either of "minimal", "summary" or "full"
        :param use_labels:
                [OPTIONAL] If True, the Species "label" attribute is used instead of its species id;
                in order to use this option, a SpeciesRegistry must have been declared.
                Default is False
        :param conc_dict:
                [OPTIONAL] If not None, then the half-time is reported, provided that:
                            1) a formula is available to compute it
                            2) all the relevant species concentrations are passed
                            3) the `detail` argument isn't "minimal"

        :return:        A string with a description of this "ReactionDefinition" object
        """
        # Validate arguments
        if detail not in {"minimal", "summary", "full"}:
            raise ValueError(
                f"Unknown detail level: {detail!r}. "
                "Expected 'minimal', 'summary', or 'full'."
            )

        sim_rxn_tuple = self.sim_reactions  # A tuple of "SimulationReaction" objects

        # Determine whether the limited circumstances apply to sensible denote this "ReactionDefinition" object as "reversible"
        reversible = False
        if len(sim_rxn_tuple) == 1:
            # If there's exactly 1 derived reaction, extract the "reversible" attribute from it, if possible
            sim_rxn = sim_rxn_tuple[0]
            reversible = getattr(sim_rxn.model, 'reversible', False)    # Note: the "reversible" attribute may or may not be present

        rxn_description = self.stoichiometry.standard_chemical_formula(reversible=reversible, use_labels=use_labels)

        if detail == "minimal":
            return rxn_description      # Minimalist description


        # If we get this far, we're looking for a more detailed description ("summary" or "full")

        INDENT = "        "

        rxn_description += "\n" + INDENT + self.reaction_category + " reaction"
        if self.reaction_model:
            rxn_description += f', with Reaction Model: "{self.reaction_model}"'
        else:
            rxn_description += ', with no Reaction Model specified'

        if self.id is not None:
             rxn_description += f"   (Reaction ID {self.id})"

        derived_str = " - derived" if detail == "full" else ""

        if detail == "full":
            rxn_description += f"\n{INDENT}Thermodynamics - passed:"
            s = self.format_reaction_details(self.source_thermodynamic_parameters)
            rxn_description += s if s else " None"

        rxn_description += f"\n{INDENT}Thermodynamics{derived_str}:"
        s = self.format_reaction_details(self.thermodynamics.to_dict())
        rxn_description += s if s else " None"

        if detail == "full":
            rxn_description += f"\n{INDENT}Kinetics - passed:"
            s = self.format_reaction_details(self.source_kinetic_parameters)
            rxn_description += s if s else " None"

        reaction_str = "reactions" if len(sim_rxn_tuple) > 1 else "reaction"    # Get the singular/plural form

        rxn_description += f"\n{INDENT}Kinetics{derived_str}: "
        s = f"{len(sim_rxn_tuple)} DERIVED {reaction_str} (as used by simulator)"
        rxn_description += s if len(sim_rxn_tuple) > 0 else "None"

        # Detail each derived reaction
        EXTRA_INDENT = " " * 10
        for i, sim_rxn in enumerate(sim_rxn_tuple):
            rxn_description += f"\n{INDENT}{EXTRA_INDENT}"
            rxn_description += f"[{i+1}]   "     # Show the numbering

            sim_rxn_details = sim_rxn.describe(detail="full", conc_dict=conc_dict)
            rxn_description += sim_rxn_details[0]
            rxn_description += f"\n{INDENT}{EXTRA_INDENT}      " + sim_rxn_details[1]

        return rxn_description



    def get_simulation_reactions(self, index :int|None=None):
        """
        Get a tuple of all the derived "ReactionSimulation" objects,
        or just a single one

        :param index:   [OPTIONAL] Specify we only want 1 specific "ReactionSimulation" object
        :return:        Tuple of "ReactionSimulation" objects,
                         or a single "ReactionSimulation" object
        """
        if index is None:
            return self.sim_reactions

        assert 0 <= index < len(self.sim_reactions), \
            f"get_simulation_reactions(): no {index}-th simulation reaction exists"

        return self.sim_reactions[index]



    def extract_reactant_ids(self) -> set[str]:
        """
        Return the set of ALL the reactant species id's in this reaction
        (including any catalysts, if applicable)

        :return:    A set of species id's
        """
        return self.stoichiometry.get_reactant_ids()



    def extract_reactants_formula(self) -> str:
        """
        Return a string with a user-friendly form of the left (reactants) side of the reaction formula
        (aka the reactant "complex")

        :return:    A string with the left (reactant) side of the reaction formula
        """
        return self._standard_form_chem_eqn(self.stoichiometry.get_reactant_list())



    def extract_product_ids(self) -> set[str]:
        """
        Return the set of ALL the product id's in this reaction
        (including any catalysts, if applicable)

        :return:    A set of species id's
        """
        return self.stoichiometry.get_product_ids()



    def extract_products_formula(self) -> str:
        """
        Return a string with a user-friendly form of the right (products) side of the reaction formula
        (aka the product "complex")

        :return:    A string with the right (product) side of the reaction formula
        """
        return self._standard_form_chem_eqn(self.stoichiometry.get_product_list())



    def extract_species_in_reaction(self, include_intermediaries=True) -> Set[str]:
        """
        Return a SET of the id's of ALL the species appearing in this reaction

        :return:    A SET of the id's of the species involved in this reaction.
                        Note: being a set, it's NOT in any particular order
        """
        species = self.stoichiometry.get_all_species_ids()

        if not include_intermediaries:
            return species

        sim_rxn_list = self.sim_reactions
        for sim_rxn in sim_rxn_list:
            species |= sim_rxn.stoichiometry.get_all_species_ids()         # set union

        return species



    def reaction_quotient(self, conc, explain=False) -> np.double | tuple[np.double, str]:
        """
        Compute the "Reaction Quotient" (aka "Mass–action Ratio"),
        given the concentrations of chemicals involved in this reaction.

        Note: this implementation only covers reactions that have "mass action" kinetics

        :param conc:        Dictionary with the concentrations of the species involved in the reaction.
                            The keys are the chemical labels
                                EXAMPLE: {'A': 23.9, 'B': 36.1}
        :param explain:     If True, it also returns the math formula being used for the computation
                                EXAMPLES:   "([C][D]) / ([A][B])"
                                            "[B] / [A]^2"

        :return:            If explain is False, return value for the "Reaction Quotient" (aka "Mass–action Ratio");
                                if True, return a pair with that quotient and a string with the math formula that was used.
                                Note that the reaction quotient is a Numpy scalar that might be np.inf or np.nan
        """
        assert self.reaction_model == "mass action", \
            "reaction_quotient(): only 'mass action' reaction models are currently supported"

        sim_rxn = self.sim_reactions[0]
        return sim_rxn.reaction_quotient(conc=conc, explain=explain)



    def find_equilibrium_conc(self, conc_dict :dict) -> dict:
        """
        Determine the equilibrium concentrations that would be eventually reached
        by the species in this reaction,
        given their initial concentrations,
        IN THE ABSENCE of any other reaction.

        :param conc_dict:   A dict mapping species id's to their initial concentrations,
                                for all the species involved in this reaction
                                EXAMPLE:  {"X": 4.3, "Y": 1.5, "F": 31.6, "G": 3.6}

        :return:            A dict mapping the above chemical id's to their equilibrium concentrations
        """
        # TODO: move to "SimulationReaction" object
        reactants = self.stoichiometry.get_reactant_list()
        products = self.stoichiometry.get_product_list()

        if self.reaction_model != "mass action":
            raise Exception("find_equilibrium_conc(): only 'mass action' reaction models are currently supported")


        """
        # If we get thus far, we have MASS-ACTION kinetics
        """
        assert len(reactants) <= 2, \
                f"find_equilibrium_conc(): for reactions that exhibit mass-action kinetics, " \
                f"it's only implemented when there are no more than 2 reactants (number of reactants is {len(reactants)})"
        assert len(products) <= 2, \
                f"find_equilibrium_conc(): for reactions that exhibit mass-action kinetics, " \
                f"it's only implemented when there are no more than 2 products (number of products is {len(products)})"


        # To conform with functions available in MassAction_Analysis,
        # we'll express the reaction in the form   A + B <-> P + Q   or  2 A <-> P  or  A <-> 2 P   (no other solver is available)

        standard_names = ["A", "B", "P", "Q"]
        coeffs = [0, 0, 0, 0]       # For general reaction A + B <-> P + Q
        concs  = [0., 0., 0., 0.]   # For A0, B0, P0, Q0

        reaction_vector = self.stoichiometry.get_reaction_vector()  # Note: catalysts will NOT appear
        #print("reaction vectors (reactants) (products): ", vec_r, vec_p)

        name_map = {}   # To map standard names into actual species names


        # Process reactants (which will set the first element or first two, in coeffs and concs)
        index = 0
        for sp, c in reaction_vector.items():
            if c > 0:
                continue    # Skip the products

            coeffs[index] = -c      # Negative of stoichiometric coefficient because it's a reactant
            conc = conc_dict.get(sp)
            assert conc is not None, f"find_equilibrium_conc(): unable to proceed because the " \
                                       f"concentration of the reactant `{sp}` was not provided"
            concs[index] = conc
            std_name = standard_names[index]
            name_map[std_name] = sp
            index += 1

        # Process products (which will set the next element or two, in coeffs and concs)
        index = 2
        for sp, c in reaction_vector.items():
            if c < 0:
                continue    # Skip the reactants

            coeffs[index] = c
            conc = conc_dict.get(sp)
            assert conc is not None, f"find_equilibrium_conc(): unable to proceed because the " \
                                       f"concentration of the product `{sp}` was not provided"
            concs[index] = conc
            std_name = standard_names[index]
            name_map[std_name] = sp
            index += 1


        # Unpack
        #a, b, p, q = coeffs
        A0, B0, P0, Q0 = concs

        sim_rxm = self.sim_reactions[0]

        """
        print(f"coeffs: {coeffs} | concs: {concs} | name_map: {name_map}")
        print(f"a: {a} | b: {b} | p: {p} | q: {q}")
        print(f"A0: {A0} | B0: {B0} | P0: {P0} | Q0: {Q0}")
        print(f"kF: {sim_rxm.model.kF} | kR: {sim_rxm.model.kR}")
        print(self.analytic_solution_family)
        """

        if self.analytic_solution_family == "ONE_TO_ONE":
            # Reaction is of the form A <-> P
            eq_dict = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=sim_rxm.model.kF,
                                                                            kR=sim_rxm.model.kR,
                                                                            A0=A0, P0=P0)

        elif self.analytic_solution_family == "TWO_DISTINCT_TO_ONE":
            # Reaction is of the form A + B <-> P
            eq_dict = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=sim_rxm.model.kF,
                                                                            kR=sim_rxm.model.kR,
                                                                            A0=A0, B0=B0, P0=P0)

        elif self.analytic_solution_family == "TWO_IDENTICAL_TO_ONE":
            # Reaction is of the form 2 A <-> P
            eq_dict = MassAction_Analysis.compute_equilibrium_conc_homodimerization(kF=sim_rxm.model.kF,
                                                                                    kR=sim_rxm.model.kR,
                                                                                    A0=A0, P0=P0)

        elif self.analytic_solution_family == "ONE_TO_TWO_DISTINCT":
            # Reaction is of the form A <-> P + Q
            eq_dict = MassAction_Analysis.compute_equilibrium_conc_mass_action(kF=sim_rxm.model.kF,
                                                                            kR=sim_rxm.model.kR,
                                                                            A0=A0, P0=P0, Q0=Q0)

        elif self.analytic_solution_family == "ONE_TO_TWO_IDENTICAL":
            # Reaction is of the form A <-> 2 P
            eq_dict = MassAction_Analysis.compute_equilibrium_conc_homodimer_dissociation(kF=sim_rxm.model.kF,
                                                                                          kR=sim_rxm.model.kR,
                                                                                          A0=A0, P0=P0)

        else:
            raise Exception(f"find_equilibrium_conc(): Not implemented for this reaction type ({self.analytic_solution_family})")

        """                                                                      
        eq_dict = MassAction_Analysis._compute_equilibrium_conc_first_order(kF=sim_rxm.model.kF, kR=sim_rxm.model.kR,
                                                                         a=a, b=b, p=c, q=d,
                                                                         A0=A0, B0=B0, P0=C0, Q0=D0)
        """
        #print("eq_dict", eq_dict)

        # eq_dict contains the keys "A", "B", "P", "Q";
        # Translate the standard names A, B, P, Q into the actual species names, and also drop any missing term
        converted_dict = {}
        for k, v in eq_dict.items():
            converted_name = name_map[k]
            converted_dict[converted_name] = v

        return converted_dict



    def format_reaction_details(self, rxn_properties :dict) -> str:
        """
        Format and return a string with some details about the parameters of this reaction,
        contained in the passed dictionary.
        Also:
            - add units of measurements
            - any property named "temp" gets converted from degree K to C

        :param rxn_properties:  A dictionary with numerical properties of interest for the reaction.
                                    Any None value will be dropped.
                                    EXAMPLE: {'kF': 3.0, 'kR': None, 'delta_G': 1.2345, 'K_c': 1.5}

        :return:                A string with some details about the parameters of this reaction
                                    EXAMPLE: "  (kF = 3 | delta_G = 1.2345 kJ/mol | Temp = 25 C)"
        """
        #print("rxn_properties: ", rxn_properties)
        details = []    # Running list of strings with each of the individual details

        for k,v in rxn_properties.items():
            if v is None:
                continue

            if k == "temp":
                single_detail = f"Temp = {convert(v, from_unit=K, to_unit=C):,.4g} C"
                # EXAMPLE: "Temp = 25 C"
                details.append(single_detail)
                continue

            if type(v) is str:
                single_detail = f"{k} = '{v}'"
            elif type(v) is bool:
                single_detail = f"{k} = {v}"
            elif callable(v):
                #single_detail = f'{k} = function "{v.__name__}"'
                single_detail = f'{k} = {v.__name__}()'
            else:   # Numeric
                single_detail = f"{k} = {v:,.5g}"   # EXAMPLES: "kF = 3"
                                                    #           "delta_G = 1.2345"
            units = show_standard_units(k)
            if units is not None:
                single_detail += " " + units        # EXAMPLE: "delta_G = 1.2345 kJ/mol"

            details.append(single_detail)


        description = ""

        if len(details) > 0:     # If any data is present
            description = "  (" + ' | '.join(details) + ")"   # EXAMPLE: "  (kF = 3 | kR = 2 | delta_G = 1.2345 kJ/mol)"

        return description





    #####################################################################################################

    '''                                    ~   PRIVATE  ~                                             '''

    def ________PRIVATE________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def _standard_form_chem_eqn(self, eqn_side :list[tuple]) -> str:
        """
        Return a user-friendly form of a "complex" (a side of a chemical equation)

        EXAMPLE:  turn [(1, "Fe"), (2, "Cl")]  into  "Fe + 2 Cl"

        :param eqn_side:    A list encoding either side of a chemical equation
        :return:            A string with a user-friendly form of a side of a chemical equation
        """
        # TODO: probably switch to using the new Stoichiometry dataclass
        #       -> See the new Stoichiometry._standard_form_complex()

        assert type(eqn_side) == list, \
            f"Reaction._standard_form_chem_eqn(): the argument must be a list (it was of type {type(eqn_side)})"

        formula_list = []
        for t in eqn_side:
            stoichiometry, species_name = t

            if stoichiometry == 1:
                term = species_name
            else:
                term = f"{stoichiometry} {species_name}"

            formula_list.append(term)

        return " + ".join(formula_list)



    def _determine_analytic_solution_family(self) -> str | None:
        """
        Determine the family of specialized analytical solutions applicable
        to this reaction, based on its stoichiometric pattern.

        Only mass-action reactions without catalysts are considered.

        The following five patterns are currently supported:

            A <-> B      ONE_TO_ONE
            A + B <-> P  TWO_DISTINCT_TO_ONE
            2 A <-> P    TWO_IDENTICAL_TO_ONE
            A <-> P + Q  ONE_TO_TWO_DISTINCT
            A <-> 2 P    ONE_TO_TWO_IDENTICAL

        Reversibility is deliberately not considered here; it is handled
        separately when dispatching to the appropriate analytical solver.

        :return: The name of the applicable solution family; or None
                 if no specialized analytical solution is available.
        """
        if (self.reaction_model is not None) and (self.reaction_model != "mass action"):
            return None     # Not applicable

        stoic = self.stoichiometry

        # Analytical solutions currently don't cover reactions involving catalysts.
        if stoic.catalysts:
            return None

        # Get a list of the stoichiometric terms, excluding catalysts.
        # Each term is a pair of the form:  (positive coefficient, species_id)
        reactants = stoic.get_reactant_list(exclude_catalysts=True)
        products = stoic.get_product_list(exclude_catalysts=True)

        n_reactants = len(reactants)
        n_products = len(products)

        # ------------------------------------------------------------
        # One reactant species and one product species:
        # A <-> B, 2 A <-> P, or A <-> 2 P
        # ------------------------------------------------------------
        if n_reactants == 1 and n_products == 1:

            reactant_coeff = reactants[0][0]
            product_coeff = products[0][0]

            if reactant_coeff == 1 and product_coeff == 1:
                # A <-> B
                return "ONE_TO_ONE"

            if reactant_coeff == 2 and product_coeff == 1:
                # 2 A <-> P
                return "TWO_IDENTICAL_TO_ONE"

            if reactant_coeff == 1 and product_coeff == 2:
                # A <-> 2 P
                return "ONE_TO_TWO_IDENTICAL"

        # ------------------------------------------------------------
        # Two distinct reactant species and one product species:
        # A + B <-> P
        # ------------------------------------------------------------
        elif n_reactants == 2 and n_products == 1:

            # Two terms necessarily represent two distinct species:
            # each species ID occurs only once in the stoichiometry vector.
            if all(coeff == 1 for coeff, _ in reactants) \
                    and products[0][0] == 1:

                return "TWO_DISTINCT_TO_ONE"

        # ------------------------------------------------------------
        # One reactant species and two distinct product species:
        # A <-> P + Q
        # ------------------------------------------------------------
        elif n_reactants == 1 and n_products == 2:

            if reactants[0][0] == 1 \
                    and all(coeff == 1 for coeff, _ in products):

                return "ONE_TO_TWO_DISTINCT"

        # No matching analytical solution family
        return None





#############################################################################################

class SimulationReaction:
    """
    The reaction object actually handed to the simulation engine.

    It represents an individual reaction in the simulation-level reaction network.

    `SimulationReaction` combines a Stoichiometry object with a kinetic-model instance
    (such as "MassAction_Model" or "MichaelisMenten_Model")
    that provides the machinery for evaluating the reaction's
    rate and managing its kinetic parameters.

    A variety of kinetic laws are currently supported,
    as python modules with names ending in "_model", in the "kinetics" subfolder.

    Each instance retains a reference to its originating `ReactionDefinition`,
    providing provenance back to the original user-level reaction.

    Optional derivation information distinguishes reactions modeled directly from
    the original definition from generated sub-reactions produced when a
    more complex reaction mechanism is expanded during compilation.

    This class provides a common interface for accessing kinetic parameters,
    evaluating reaction rates, retrieving associated thermodynamic data,
    and generating human-readable reaction descriptions.

    A single `ReactionDefinition` may give rise to one or multiple
    `SimulationReaction` objects, each representing one executable step
    in the resulting simulation model.
    """
    def __init__(self, model, stoichiometry, source_object :ReactionDefinition, derivation=None,
                 analytic_solution_family=None):
        """

        :param model:
                Object of type such as `MassAction_Model` or `MichaelisMenten_Model`
        :param stoichiometry:
                Object of type `Stoichiometry`
        :param source_object:
                Provenance info: the `ReactionDefinition` source object
        :param derivation:
                [OPTIONAL] To explain how this object came about:
                either "direct" (essentially just an expansion of the original reaction definition)
                or "generated" (one of multiple sub-reactions used to model the original reaction)
        :param analytic_solution_family:
                [OPTIONAL] If provided, must be one of the following strings:
                    - "ONE_TO_ONE"
                    - "TWO_DISTINCT_TO_ONE"
                    - "TWO_IDENTICAL_TO_ONE"
                    - "ONE_TO_TWO_DISTINCT"
                    - "ONE_TO_TWO_IDENTICAL"
        """
        # TODO: maybe rename arg `source_object` to `source_defn_object`

        # TODO:     at a future date, the simulation engine support things
        #           that aren't strictly "kinetic reactions";
        #           for example, transport events, membrane events, diffusion operators, binding events, etc.
        self.model = model      # Object of type such as "MassAction_Model" or "MichaelisMenten_Model"
        self.stoichiometry: Stoichiometry|None = stoichiometry

        self.source_definition_object = source_object    # Provenance object (of type ReactionDefinition)
        self.derivation : str | None = derivation

        self.analytic_solution_family : str|None = analytic_solution_family

        # TODO: maybe add another variable "role", such as "binding", "catalysis", "ES formation"
        #       "ES breakdown" ("what role this particular generated reaction plays")




    def __repr__(self) -> str:
        """
        Provide a string description about this object;
        automatically invoked when printing it.

        :return:    An informative string
        """
        return f'Object "SimulationReaction"\n' \
               f'    To see its stoichiometry, use: get_stoichiometry()\n' \
               f'    To see its kinetic parameters, use: get_kinetic_parameters()\n' \
               f'    To see its thermodynamic parameters, use: get_thermodynamics()\n' \
               f'    To summarize it, use: describe()'



    def get_kinetic_parameters(self) -> dict:
        """
        Get the reaction's kinetic parameters

        :return:    EXAMPLE: {'kF': 10., 'kR': 2., 'K_c': 5., 'reversible': True}
        """
        return self.model.get_parameters()


    def get_single_kinetic_parameter(self, name :str):
        """
        Get the value of the specified kinetic parameter of the reaction.

        :param name:    The name of the kinetic parameter of interest
        :return:        The value of the above parameter, if present;
                        or None if absent
        """
        return getattr(self.model, name, None)  # The None default is returned if parameter is missing



    def get_thermodynamics(self) -> ReactionThermodynamics:
        """
        Get the "ReactionThermodynamics" object
        associated to the source reaction

        :return:    Object of type "ReactionThermodynamics"
        """
        return self.source_definition_object.thermodynamics



    def get_stoichiometry(self) -> Stoichiometry:
        """
        Get the reaction's stoichiometry data

        :return:    Object of type "Stoichiometry"
        """
        return self.stoichiometry



    def set_parameters(self, parameters :dict, derived_pars=None) -> None:
        """
        Validate and set the passed kinetic parameters,
        as well as any others derivable from them.

        Any existing values will be updated as applicable.
        Unaffected values will be left unchanged.

        :param parameters:      # EXAMPLE: {"kF": 1.234}
        :param derived_pars:
        :return:                None
        """
        # TODO: maybe rename set_kinetic_parameters()
        self.model.set_parameters(parameters=parameters, derived_pars=derived_pars)



    def describe(self, detail: Literal["minimal", "summary", "full"] = "summary",
                 conc_dict :dict = None) -> str | list[str]:
        """
        Return, as a string, a user-friendly plain-text form of the reaction,
        optionally plus additional information.

        NOTE: This is the "SimulationReaction" version of ReactionDefinition.describe()

        ~~~
        EXAMPLES:
            "minimal"
                'R <-> P'

            "summary" or "full" (when conc_dict=None)
                [   'R <-> P',
                    'Type: "mass action"   (kF = 10 | kR = 26.174 | K = 0.38206 | reversible = True)'
                ]

            "summary" or "full" (when conc_dict is not none)
                [   'R <-> P',
                    'Type: "mass action"   (kF = 10 | kR = 26.174 | K = 0.38206 | reversible = True)  Half-time: 1.916e-02 sec'
                ]

        :param detail:  [OPTIONAL] Either of "minimal", "summary" or "full".
                            Default is "summary"
        :param conc_dict: [OPTIONAL] If not None, then the half-time is reported, provided that:
                            1) a formula for it is available
                            2) all the relevant species concentrations are passed
                            3) the `detail` argument isn't "minimal"

        :return:        A string or list of strings with a description of this "SimulationReaction" object
        """
        reversible = getattr(self.model, 'reversible', False)    # Note: the "reversible" attribute may or may not be present

        rxn_description = self.stoichiometry.standard_chemical_formula(reversible=reversible)

        if detail == "minimal":
            return rxn_description


        # If "summary" or "full"

        explanation = f'Type: "{self.model.name}" {self.source_definition_object.format_reaction_details(self.model.get_parameters())}'
        # EXAMPLE: 'Type: "mass action"   (kF = 10 | kR = 26.174 | K = 0.38206 | reversible = True)'

        if conc_dict is not None:
            half_time = self.determine_half_time(conc_dict)
            if half_time is not None:   # If might be None, if no formula is available to compute it
                explanation += f"  Half-time: {half_time:.3e} sec"

        rxn_description = [rxn_description, explanation]

        return rxn_description



    def standard_chemical_formula(self) -> str:
        """
        EXAMPLE: "R + S -> P"

        :return:
        """
        reversible = getattr(self.model, 'reversible', False)    # Note: the "reversible" attribute may or may not be present
        return self.stoichiometry.standard_chemical_formula(reversible=reversible)



    def extract_forward_rate_constant(self) -> float | None:
        """

        :return:    The value of the forward rate constant for this reaction,
                        IF it exists for this reaction type, and if it is set
        """
        # TODO: see also self.get_single_kinetic_parameter()
        return getattr(self.model, "kF", None)  # Note: the "kF" attribute may or may not be present,
                                                #       depending on the reaction type


    def extract_reverse_rate_constant(self) -> float | None:
        """

        :return:    The value of the reverse (back) rate constant for this reaction,
                        IF it exists for this reaction type, and if it is set
        """
        # TODO: see also self.get_single_kinetic_parameter()
        return getattr(self.model, "kR", None)  # Note: the "kR" attribute may or may not be present,
                                                #       depending on the reaction type



    def reaction_quotient(self, conc :dict, explain=False) -> np.double | tuple[np.double, str]:
        """
        Compute the "Reaction Quotient" (aka "Mass–action Ratio"),
        given the concentrations of the species involved in this reaction.

        :param conc:        Dictionary with the concentrations of the species involved in the reaction.
                            The keys are the species id's
                                EXAMPLE: {'A': 23.9, 'B': 36.1}
        :param explain:     If True, it also returns the math formula being used for the computation
                                EXAMPLES:   "([C][D]) / ([A][B])"
                                            "[B] / [A]^2"

        :return:            If explain is False, return value for the "Reaction Quotient" (aka "Mass–action Ratio");
                                if True, return a pair with that quotient and a string with the math formula that was used.
                                Note that the reaction quotient is a Numpy scalar that might be np.inf or np.nan
        """
        return ThermoDynamics.compute_reaction_quotient(reactant_data=self.stoichiometry.get_reactant_list(),
                                                        product_data=self.stoichiometry.get_product_list(),
                                                        conc=conc, explain=explain)



    def determine_reaction_rate(self, conc_dict :dict) -> float:
        """
        For the specified concentrations of the species in the reaction,
        determine its initial reaction's "rate" (aka "velocity"),
        i.e. its "forward rate" minus its "reverse rate",
        at the current system state.

        :param conc_dict:   A dict mapping species id's to their concentrations,
                                for all the chemicals involved in this reaction
                                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}
        :return:            The instantaneous reaction's "rate" (aka "velocity"),
                                at the above concentration
        """
        return self.model.rate(conc_dict=conc_dict)



    def determine_half_time(self, conc_dict :dict) -> float|None:
        """
        Return the time taken for each of the species concentrations to reach halfway to its final value,
        PROVIDED that an analytic expression is available to compute it.

        :param conc_dict:
                A dictionary of concentrations for all the species involved
                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}

        :return:
                The time taken for each of the species concentrations to
                reach halfway to its final value.
                If no analytic expression is available, return None
        """
        if self.model.name != "mass action":
            return None         # Not currently supported

        stoic = self.stoichiometry
        reactants = list(stoic.get_reactant_ids(exclude_catalysts=True))
        products = list(stoic.get_product_ids(exclude_catalysts=True))

        kF = self.model.kF
        kR = self.model.kR

        match self.analytic_solution_family:
            case "ONE_TO_ONE":
                # EXAMPLE:  R <-> P
                return MassAction_Analysis.half_time_unimolecular(kF=kF, kR=kR)

            case "TWO_DISTINCT_TO_ONE":
                # EXAMPLE: A + B <-> P (synthesis)
                A, B = reactants
                P = products[0]
                A0 = conc_dict[A]
                B0 = conc_dict[B]
                P0 = conc_dict[P]
                return MassAction_Analysis.half_time_synthesis(kF=kF, kR=kR, A0=A0, B0=B0, P0=P0)

            case "TWO_IDENTICAL_TO_ONE":
                # EXAMPLE: 2 A <-> P  (homodimerization)
                A = reactants[0]
                P = products[0]
                A0 = conc_dict[A]
                P0 = conc_dict[P]
                return MassAction_Analysis.half_time_homodimerization(kF=kF, kR=kR, A0=A0, P0=P0)

            case "ONE_TO_TWO_DISTINCT":
                # EXAMPLES: R <-> P + Q  or  R -> P + Q   (decomposition)
                if self.model.reversible:
                    R = reactants[0]
                    P = products[0]
                    R0 = conc_dict[R]
                    P0 = conc_dict[P]
                    Q = products[1]
                    Q0 = conc_dict[Q]
                    return MassAction_Analysis.half_time_decomposition_reversible(kF=kF, kR=kR, R0=R0, P0=P0, Q0=Q0)
                else:
                    return MassAction_Analysis.half_time_decomposition_irreversible(kF=kF)

            case "ONE_TO_TWO_IDENTICAL":
                # EXAMPLES:  R <-> 2 P  or  R -> 2 P    (homodimer_dissociation)
                if self.model.reversible:
                    R = reactants[0]
                    P = products[0]
                    R0 = conc_dict[R]
                    P0 = conc_dict[P]
                    return MassAction_Analysis.half_time_homodimer_dissociation_reversible(kF=kF, kR=kR, R0=R0, P0=P0)
                else:
                    return MassAction_Analysis.half_time_homodimer_dissociation_irreversible(kF=kF)

            case _:
                return None



    def rate(self, conc_dict :dict) -> float:
        """
        For this reaction and the species concentrations,
        determine the instantaneous reaction's "rate" (aka "velocity"),
        i.e. its "forward rate" minus its "reverse rate",
        at the current system state.

        :param conc_dict:
                A dict mapping species id's to their concentrations,
                for all the chemicals involved in this reaction
                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}
        :return:
                The instantaneous reaction's "rate" (aka "velocity"),
                at the above concentration
        """
        return self.model.rate(conc_dict=conc_dict)





###################################################################################################################


@dataclass(slots=True)      # Note: (slots=True) has the effect of prohibiting non-listed fields,
                            #       and of making the class more efficient
class ReactionThermodynamics:
    """
    Stores the thermodynamic properties associated with an individual
    `ReactionDefinition` objects.

    This dataclass maintains reaction-specific quantities, including
    enthalpy change (delta_H), entropy change (delta_S), Gibbs free-energy
    change (delta_G), standard equilibrium constant (K_standard), and
    temperature (temp).

    IMPORTANT: `ReactionThermodynamics` is a holder and coordinator of reaction-specific
    thermodynamic data, rather than a general-purpose thermodynamics engine.

    It uses the general-purpose `ThermoDynamics` class to derive available
    thermodynamic quantities from the supplied information and temperature,
    while checking for inconsistencies among the stored values.

    The `derived_pars` attribute tracks which quantities were calculated
    rather than explicitly supplied, allowing the original and derived
    information to be distinguished.
    """
    delta_H: float | None = None
    delta_S: float | None = None
    delta_G: float | None = None
    K_standard: float | None = None
    temp: float | None = None

    derived_pars : set = field(default_factory=set) # Set of names of parameters that were DERIVED - i.e.
                                                    # not directly supplied by the user

    def __post_init__(self) -> None:
        """
        Automatically invoked by the constructor, just before it terminates

        :return: None
        """
        self.set_temperature(self.temp) # This will raise an Exception if any inconsistency is detected



    def to_dict(self) -> dict:
        """
        Return a dictionary form of the dataclass.
        Unset (missing) fields are omitted

        :return:    A dictionary populated with the public fields of this data class
        """
        d = asdict(self)
        result = {}
        for k, v in d.items():
            if k == "derived_pars":
                continue
            if v is not None:
                result[k] = v    # Only include the fields that were set

        return result



    def set_thermodynamics_data(self, parameters :dict, temp=None) -> None:
        """
        Set all the thermodynamic data; missing values that are already set aren't changed.
        If the temperature is specified, also set any thermodynamic data derivable from
        the given temperature and all stored thermodynamic data.
        Raise an Exception if any inconsistency is detected.

        :param parameters:
                A dictionary that may contain the keys "delta_H", "delta_S", "delta_G"
        :param temp:
        :return:
                None
        """
        if "delta_H" in parameters:
            self.delta_H = parameters["delta_H"]
        if "delta_S" in parameters:
            self.delta_S = parameters["delta_S"]
        if "delta_G" in parameters:
            self.delta_G = parameters["delta_G"]

        if (temp is None) and (self.temp is not None):
            self.set_temperature(self.temp)     # This also acts as a validation
        elif temp is not None:
            self.set_temperature(temp)          # This also acts as a validation



    def set_temperature(self, temp :float) -> None:
        """
        Set all the thermodynamic data derivable from
        the given temperature and all stored thermodynamic data.
        Raise an Exception if any inconsistency is detected.

        :param temp:    System temperature in Kelvins.  For now, assumed constant everywhere,
                            and unvarying (or very slowly varying).
                            If the temp gradually changes, periodically call this method.
        :return:        None
        """
        # TODO: maybe merge with set_thermodynamics_data()
        #TODO: maybe don't pass `temp` as arg, since available as self.temp
        #TODO: maybe rename to "apply_temperature()" or "derive_parameters()"
        # Process the thermodynamic data, and update various object attributes accordingly

        if temp is None:
            return      # Can't do anything!

        thermo_data = ThermoDynamics.extract_thermodynamic_data(K_standard=self.K_standard,
                                                                delta_H=self.delta_H, delta_S=self.delta_S, delta_G=self.delta_G,
                                                                temp=temp)

        #print(f"thermo_data : {thermo_data}")
        if self.K_standard is None and thermo_data["K_standard"] is not None:
            self.derived_pars.add("K_standard")

        if thermo_data["K_standard"] is not None:
            if self.K_standard is None:
                self.derived_pars.add("K_standard")

            self.K_standard = thermo_data["K_standard"]

        if thermo_data["delta_H"] is not None:
            if self.delta_H is None:
                self.derived_pars.add("delta_H")

            self.delta_H = thermo_data["delta_H"]

        if thermo_data["delta_S"] is not None:
            if self.delta_S is None:
                self.derived_pars.add("delta_S")

        self.delta_S = thermo_data["delta_S"]

        if thermo_data["delta_G"] is not None:
            if self.delta_G is None:
                self.derived_pars.add("delta_G")

        self.delta_G = thermo_data["delta_G"]

        self.temp = temp




#############################################################################################


class ReactionCompiler_MassAction:

    @staticmethod
    def compile(stoichiometry, kinetic_parameters :dict,thermodynamics_data, source_object,
               species_registry=None, analytic_solution_family=None) -> tuple:
        """
        Compile a reaction definition for a mass-action model
        into a `SimulationReaction` object.

        Constructs a `MassAction_Model` object using the supplied stoichiometry and
        kinetic parameters, and packages it into a `SimulationReaction` object
        associated with the original `ReactionDefinition`.

        Where applicable, this compiler also reconciles the equilibrium
        constant derived from kinetic parameters (K_c) with the
        thermodynamic standard equilibrium constant (K_standard),
        deriving missing information when possible, and checking
        for inconsistencies.

        More details under the class `MassAction_Model`

        The resulting representation consists of a single `SimulationReaction`.

        :param stoichiometry:
                Object of type "Stoichiometry"
        :param kinetic_parameters:
        :param thermodynamics_data:
        :param source_object:
                Provenance info: the "ReactionDefinition" source object
        :param species_registry:
                Object of type "SpeciesRegistry", with info about all the registered species
        :return:
                A 1-element tuple of `SimulationReaction` objects
        """
        #print("In compile() method of class 'ReactionCompiler_MassAction'")
        #print("analytic_solution_family: ", analytic_solution_family)

        ALLOWED_KEYS = {"kR", "kF", "K_c"}
        unexpected_keys = set(kinetic_parameters.keys()) - ALLOWED_KEYS

        if unexpected_keys:
            raise TypeError(f"ReactionCompiler_MassAction.compile(): Unexpected parameter keys:  {sorted(unexpected_keys)} ")

        m = MassAction_Model(stoichiometry)

        pars = kinetic_parameters.copy()    # Clone the dictionary
        derived_pars = set()

        # If available and feasible, propagate the thermodynamic value K_standard to the kinetic model
        if (thermodynamics_data.K_standard is not None) and (m.supports_equilibrium_constant):
            if pars.get("K_c") is not None:
                # Check for inconsistency
                assert np.allclose(pars["K_c"], thermodynamics_data.K_standard), \
                       "ReactionCompiler_MassAction(): conflict between thermodynamic value K_standard and kinetic value K_c"
            else:
                # Enrich the kinetic data, from thermodynamic values
                pars["K_c"] =  thermodynamics_data.K_standard
                derived_pars = {"K_c"}


        m.set_parameters(parameters=pars, derived_pars=derived_pars)     # Pass thru the parameters (possibly enhanced by additional parameters derived from the thermodynamics)
        #print(f"    name of model being used: {m.name!r}")

        sim_rxn = SimulationReaction(model=m, stoichiometry=stoichiometry,
                                     source_object=source_object,
                                     derivation="direct",
                                     analytic_solution_family=analytic_solution_family)
                                     # "Directly modeled as specified by the user"
                                     # "this simulation reaction corresponds directly to the reaction defined by the user"

        # TODO: try out:
        #Reconciler.reconcile(thermodynamics_data=thermodynamics_data, model=m)

        # If available and feasible, propagate the kinetic value K to the thermodynamic K_standard
        if m.supports_equilibrium_constant:
            if (m.K_c is not None) and (m.K_c != math.inf):     # If the kinetic value K is available
                #print(m.K)
                if thermodynamics_data.K_standard:
                    assert np.allclose(m.K_c, thermodynamics_data.K_standard), \
                       "ReactionCompiler_MassAction(): conflict between the kinetic value K and the thermodynamic value K_standard"
                else:
                    thermodynamics_data.K_standard = m.K_c      # Thermodynamic K_standard can be set from kinetic K
                    thermodynamics_data.derived_pars.add("K_standard")
                    thermodynamics_data.set_temperature(thermodynamics_data.temp)
        # TODO: END of part to replace

        return (sim_rxn,)



class ReactionCompiler_MichaelisMenten:

    @staticmethod
    def compile(stoichiometry, kinetic_parameters :dict,thermodynamics_data, source_object,
               species_registry=None, analytic_solution_family=None) -> tuple:
        """
        Compile a reaction definition for a coarse-grained Michaelis-Menten reaction model
        into a `SimulationReaction` object.
    
        Constructs a `MichaelisMenten_Model` object representing the overall
        enzyme-catalyzed conversion of substrate into product, using
        Michaelis-Menten kinetic parameters.
    
        The enzyme-substrate complex intermediate is eliminated from
        the simulation representation: the overall reaction is modeled
        without explicitly tracking the intermediate's formation and breakdown.
    
        More details under the class `MichaelisMenten_Model`
    
        The resulting representation consists of a single SimulationReaction.
    
        SEE ALSO:  class `ReactionCompiler_SingleSubstrateMechanism`
    
        :param stoichiometry:
                Object of type "Stoichiometry"
        :param kinetic_parameters:
        :param thermodynamics_data:
        :param source_object:
                Provenance info: the "ReactionDefinition" source object
        :param species_registry:
                Object of type "SpeciesRegistry", with info about all the registered species
        :param analytic_solution_family:
        :return:
                A 1-element tuple of `SimulationReaction` objects
        """
        #print("In compile() method of class 'ReactionCompiler_MichaelisMenten'")

        ALLOWED_KEYS = {"kM", "kcat", "k1_F", "k1_R", "k2_F", "use_morrison"}
        unexpected_keys = set(kinetic_parameters.keys()) - ALLOWED_KEYS
        if unexpected_keys:
            raise TypeError(f"ReactionCompiler_MichaelisMenten.compile(): Unexpected parameter keys:  {sorted(unexpected_keys)} ")

        if (kinetic_parameters.get("k1_F") is not None) \
            and (kinetic_parameters.get("k1_R") is not None) \
            and (kinetic_parameters.get("k2_F") is not None):
            # Issue advisory
            advisory = """
        The supplied parameters (k1_F, k1_R, k2_F) define an explicit single-substrate mechanism. 
        The requested "michaelis menten" model uses only the derived kM and kcat. 
        Consider using the model "single substrate mechanism" if transient ES* dynamics or enzyme sequestration are important.
            """
            print("INFO: ", advisory)

        m = MichaelisMenten_Model(stoichiometry)

        m.set_parameters(parameters=kinetic_parameters)     # Pass thru the parameters
        #print(f"    name of model being used: {m.name!r}")

        r1 = SimulationReaction(model=m, stoichiometry=stoichiometry, source_object=source_object)
        return (r1,)




class ReactionCompiler_SingleSubstrateMechanism:

    @staticmethod
    def compile(stoichiometry, kinetic_parameters :dict,thermodynamics_data,  source_object,
               species_registry, analytic_solution_family=None):
        """
        Compile a reaction definition for an explicit single-substrate enzyme mechanism 
        into two `SimulationReaction` objects.
        
        Represents the mechanism:
        
            E + S <-> ES* -> E + P
        
        Unlike the coarse-grained Michaelis-Menten representation,
        this compiler explicitly introduces the enzyme-substrate
        intermediate (ES*) and represents the mechanism as two
        separate mass-action SimulationReaction objects.
        
        The intermediate species is registered in the SpeciesRegistry
        if it does not already exist. 
        Both generated reactions retain provenance.
         linking them to the original `ReactionDefinition` object.
        
        This representation allows the simulation to track the
        intermediate's dynamics explicitly, including transient
        enzyme sequestration.    
    
        SEE ALSO:  class `ReactionCompiler_MichaelisMenten`
    
        :param stoichiometry:
                Object of type "Stoichiometry"
        :param kinetic_parameters:
        :param thermodynamics_data:
        :param source_object:
                Provenance info: the "ReactionDefinition" source object
        :param species_registry:
                Object of type "SpeciesRegistry", with info about all the registered species
        :param analytic_solution_family:
        :return:
                A pair of "SimulationReaction" objects
        """
        #print("In compile() method of class 'ReactionCompiler_SingleSubstrateMechanism'")

        ALLOWED_KEYS = {"k1_F", "k1_R", "k2_F", "kM", "kcat"}
        unexpected_keys = set(kinetic_parameters.keys()) - ALLOWED_KEYS

        if unexpected_keys:
            raise TypeError(f"ReactionCompiler_SingleSubstrateMechanism.compile(): Unexpected parameter keys:  {sorted(unexpected_keys)} ")

        assert stoichiometry.reaction_pattern() == (1, 1, 1), \
            "ReactionCompiler_SingleSubstrateMechanism.compile(): reaction stoichiometry " \
            "isn't compatible with the requested model"

        reactants, products = stoichiometry.get_reaction_complexes()

        S, coeff = next(iter(reactants.items()))    # Unpack the single-element dictionary
        assert coeff == 1

        P, coeff = next(iter(products.items()))     # Unpack the single-element dictionary
        assert coeff == 1

        E = stoichiometry.catalysts[0]

        intermediate_species_id = E + S + "*"   # Our naming convention
        species_registry.add_single_species(species_id=intermediate_species_id,
                                            annotation="reaction intermediary from single substrate mechanism",
                                            skip_duplicates=True)

        # Reaction 1:  S + E <-> ES*
        st = Stoichiometry(vector={S: -1, E: -1, intermediate_species_id: 1},
                           species_registry=source_object.species_registry)
        m1 = MassAction_Model(stoichiometry=st)
        m1.set_parameters(parameters={"kF": kinetic_parameters.get("k1_F"),
                                      "kR": kinetic_parameters.get("k1_R")})
        r1 = SimulationReaction(model=m1, stoichiometry=st,
                                source_object=source_object,
                                analytic_solution_family="TWO_DISTINCT_TO_ONE")

        # Reaction 2:  ES* -> P + E
        st = Stoichiometry(vector={intermediate_species_id: -1, P: 1, E: 1},
                           species_registry=source_object.species_registry)
        m2 = MassAction_Model(stoichiometry=st)
        m2.set_parameters(parameters={"kF": kinetic_parameters.get("k2_F")})
        r2 = SimulationReaction(model=m2, stoichiometry=st,
                                source_object=source_object,
                                analytic_solution_family="ONE_TO_TWO_DISTINCT")

        return (r1, r2)





class ReactionCompiler_OrderedBiBi:

    @staticmethod
    def compile(stoichiometry, kinetic_parameters :dict,thermodynamics_data, source_object,
               species_registry=None, analytic_solution_family=None)-> tuple:
        """
        Compile a reaction definition for the experimental, coarse-grained ordered Bi-Bi reaction model 
        into a `SimulationReaction` object.
        
        Constructs an `OrderedBiBi_Model` object representing an enzyme-catalyzed
        reaction involving two substrates and two products, with an ordered
        substrate-binding mechanism.
        
        The supported stoichiometry requires two distinct substrates,
        two distinct products (all with stoichiometric coefficients of 1),
        and one enzyme catalyst.  The substrate-binding order follows
        the order of reactants in the original reaction definition.
        
        This is a direct, irreversible simulation representation;
        enzyme-bound intermediates are not explicitly introduced.
        
        The resulting representation consists of a single `SimulationReaction` object.

        :param stoichiometry:
                Object of type "Stoichiometry"
        :param kinetic_parameters:
        :param thermodynamics_data:
        :param source_object:
                Provenance info: the "ReactionDefinition" source object
        :param species_registry:
                Object of type "SpeciesRegistry", with info about all the registered species
        :return:
                A 1-element tuple containing a `SimulationReaction`
        """
        if kinetic_parameters is None:
            kinetic_parameters = {}

        model = OrderedBiBi_Model(stoichiometry=stoichiometry)
        model.set_parameters(parameters=kinetic_parameters)

        sim_rxn = SimulationReaction(
            model=model,
            stoichiometry=stoichiometry,
            source_object=source_object,
            derivation="direct",
            analytic_solution_family=analytic_solution_family,
        )
        return (sim_rxn,)





class ReactionCompiler_Custom:
    @staticmethod
    def compile(stoichiometry, kinetic_parameters :dict,thermodynamics_data, source_object,
               species_registry=None, analytic_solution_family=None) -> tuple:
        """
        Compile a reaction definition for a custom reaction model 
        into a `SimulationReaction` object.
        
        Constructs a `Custom_Model` object using the reaction's stoichiometry
        and supplied kinetic parameters, including a user-provided
        rate function when applicable.
        
        The resulting kinetic model is packaged into a SimulationReaction
        associated with the original ReactionDefinition.
        
        Where supported by the custom kinetic model, the compiler also
        reconciles kinetic and thermodynamic equilibrium-constant information.
        
        The resulting representation consists of a single SimulationReaction.

        :param stoichiometry:
                Object of type "Stoichiometry"
        :param kinetic_parameters:
        :param thermodynamics_data:
        :param source_object:
                Provenance info: the "ReactionDefinition" source object
        :param species_registry:
                Object of type "SpeciesRegistry", with info about all the registered species
        :return:
        """
        #print("In compile() method of class 'ReactionCompiler_Custom'")
        #print("analytic_solution_family: ", analytic_solution_family)

        ALLOWED_KEYS = {"kR", "kF", "K_c", "rate_function"}
        unexpected_keys = set(kinetic_parameters.keys()) - ALLOWED_KEYS

        if unexpected_keys:
            raise TypeError(f"ReactionCompiler_Custom.compile(): Unexpected parameter keys:  {sorted(unexpected_keys)} ")

        m = Custom_Model(stoichiometry)

        pars = kinetic_parameters.copy()    # Clone the dictionary
        derived_pars = set()

        # If available and feasible, propagate the thermodynamic value K_standard to the kinetic model
        if (thermodynamics_data.K_standard is not None) and (m.supports_equilibrium_constant):
            if pars.get("K_c") is not None:
                # Check for inconsistency
                assert np.allclose(pars["K_c"], thermodynamics_data.K_standard), \
                       "ReactionCompiler_MassAction(): conflict between thermodynamic value K_standard and kinetic value K"
            else:
                # Enrich the kinetic data, from thermodynamic values
                pars["K_c"] =  thermodynamics_data.K_standard
                derived_pars = {"K_c"}


        m.set_parameters(parameters=pars, derived_pars=derived_pars)     # Pass thru the parameters (possibly enhanced by additional parameters derived from the thermodynamics)
        #print(f"    name of model being used: {m.name!r}")

        sim_rxn = SimulationReaction(model=m, stoichiometry=stoichiometry,
                                     source_object=source_object,
                                     derivation="direct",
                                     analytic_solution_family=analytic_solution_family)
                                     # "Directly modeled as specified by the user"
                                     # "this simulation reaction corresponds directly to the reaction defined by the user"

        # TODO: try out:
        #Reconciler.reconcile(thermodynamics_data=thermodynamics_data, model=m)

        # If available and feasible, propagate the kinetic value K to the thermodynamic K_standard
        if m.supports_equilibrium_constant:
            if (m.K_c is not None) and (m.K_c != math.inf):     # If the kinetic value K is available
                #print(m.K)
                if thermodynamics_data.K_standard:
                    assert np.allclose(m.K_c, thermodynamics_data.K_standard), \
                       "ReactionCompiler_MassAction(): conflict between the kinetic value K and the thermodynamic value K_standard"
                else:
                    thermodynamics_data.K_standard = m.K_c      # Thermodynamic K_standard can be set from kinetic K
                    thermodynamics_data.derived_pars.add("K_standard")
                    thermodynamics_data.set_temperature(thermodynamics_data.temp)
        # TODO: END of part to replace

        return (sim_rxn,)





###########################################################################

class ReactionModelRegistry:
    """
    Registry for all the Reaction Models.

    It maintains the registry associating reaction-model names with their
    corresponding "reaction compiler" classes.

    Invoked by `ReactionDefinition`,
    to pick and utilize the appropriate reaction "compiler" (model),
    without the need to embed model-specific compilation logic in the
    reaction-definition class itself.

    Each registered model name identifies a reaction-model specification
    and maps to a corresponding ReactionCompiler class. The compiler
    translates the user-level reaction representation into one or more
    SimulationReaction objects.

    This separation provides a modular framework for introducing
    additional reaction models and their associated compilation logic.
    """
    REGISTERED_REACTION_MODELS = \
        {
            "mass action": ReactionCompiler_MassAction,
            "single substrate mechanism": ReactionCompiler_SingleSubstrateMechanism,
            "michaelis menten": ReactionCompiler_MichaelisMenten,
            "ordered bi-bi": ReactionCompiler_OrderedBiBi,
            "custom": ReactionCompiler_Custom
        }

        # EXAMPLE: "single substrate mechanism" means  S + E <-> SE* -> P + E  , modeled as 2 mass-action reactions, with 3 parameters
        # Note: "single substrate mechanism" isn't merely a kinetic law;
        #        it is a model specification that happens to compile into kinetic laws.
        #        That's why we're using the term "reaction_model" rather than "kinetic_law"


    @classmethod
    def get_compiler_class(cls, model_name :str):
        """
        EXAMPLE:  get_compiler_class("mass action")

        :param model_name:
                The name of the desired kinetic model
        :return:
                A python class.
                EXAMPLE: the class `ReactionCompiler_MassAction`
        """
        cl = cls.REGISTERED_REACTION_MODELS.get(model_name)
        assert cl is not None, \
            f"get_compiler_class(): no python handler class register for the model name \"{model_name}\""

        return cl
