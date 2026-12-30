from life123.species_registry import SpeciesRegistry
import numpy as np
import numpy.typing as npt



class SpeciesIndexMap:
    """
    Modules that keep a system state involving an array of information about species
    (such as their concentrations) can use `SpeciesIndexMap` to manage
    the two-way mapping between a species ID and its index in the array.

    EACH client module should instantiate ITS OWN private copy of this class.

    `SpeciesIndexMap` establishes a local species ordering for a particular
    simulation, independently of the broader collection maintained by
    SpeciesRegistry. This allows multiple simulation modules to share
    a common species registry, while each uses only the subset of species
    it actually needs, avoiding unnecessary entries in its system-state
    arrays.

    EXAMPLE:  Two modules that make use of the same species `A` (typically declare in a global SpeciesRegistry)
        Module 1's system state is  [A|P|Q]         In this module, species `A` will have array index 0
        Module 2's system state is  [X|Y|Z|A|H]     In this other module,  A` has index 3

    This class maintains two complementary mappings:
        - `species_to_index`: maps a species ID to its array position.
        - `index_to_species`: maps an array position back to its species ID.

    Species can be added incrementally, with their order of addition
    determining their positions in the state array.
    A list or tuple allows the caller to specify a particular ordering;
    a set is automatically sorted alphabetically.
    If a `SpeciesRegistry` is associated with the
    index map, registered species IDs are checked against it.

    In addition to translating between species IDs and array indices,
    the class provides utilities to order a collection of species IDs
    according to the established indexing, and to convert a dictionary
    of concentrations into a NumPy array in the corresponding order.

    Note that `SpeciesIndexMap` manages the numerical ordering of species within
    a simulation; it does not define the species themselves, nor hold their
    concentrations.
    """


    def __init__(self, species_ids:set|list|tuple =None, species_registry:SpeciesRegistry =None):
        """

        :param species_ids:
                [OPTIONAL] Set, list or tuple of the ID's of species whose indexing needs to be managed;
                more can be added later
        :param species_registry:
                [OPTIONAL] Object of type "SpeciesRegistry";
                if passed, species id's are enforced to exist in it
        """
        # TODO: maybe make `species_registry` required? (or, alternatively, drop it altogether?)

        # Pair of indexes to reconcile the species id's to their index position in the system state array
        self.index_to_species: list[str] = []           # EXAMPLE: ["Species A", "Species X"]
        self.species_to_index: dict[str, int] = {}      # EXAMPLE: {"Species A": 0, "Species X": 1}

        self.species_registry = species_registry

        if (species_ids is None) and (species_registry is not None):
            species_ids = species_registry.get_all_species_ids(sort=True)
            # TODO: if both supplied, verify compatibility

        if species_ids is not None:
            self.add_species(species_ids)



    def __repr__(self):
        return f"""Object with the following 2 mappings:
            species_to_index: {self.species_to_index}
            index_to_species: {self.index_to_species}
            """



    def number_of_mapped_species(self) -> int:
        """
        Number of species being mapped
        (generally matching, or possibly larger, than those kept in the system state)

        :return:
        """
        return len(self.index_to_species)



    def index_of(self, species_id :str, enforce=True) -> int|None:
        """
        Locate and return the array index (meant for system-state arrays)
        associated to the given species ID.

        :param species_id:  A species ID
        :param enforce:     [OPTIONAL] If True (default), an Exception is raised
                                if not found
        :return:            The array index associated to the given species ID
        """
        # TODO: maybe add an option to auto-register if not found
        species_index = self.species_to_index.get(species_id, None)

        if enforce:
            if species_index is None:
                raise IndexError(f'IndexSpecies.index_of(): no species with id "{species_id}" is currently registered '
                                 f'in the system-state array. \nDid you include it?')

        return species_index


    def species_at(self, species_index :int) -> str:
        """
        Locate and return the species ID associated to the given index
        (typically, index used for storage in system-state arrays)

        :param species_index:   The array index of the desired species
        :return:                A species ID
        """
        assert species_index >= 0, \
            f"IndexSpecies.species_at(): the species index must be a non-negative number"

        try:
            species_id = self.index_to_species[species_index]   # Note: negative indices are allowed in python
        except IndexError:
            raise IndexError(f"IndexSpecies.species_at(): there is no species linked "
                            f"to index value {species_index} in the system-state array.  \n"
                            f"Did you add all the species to the index?")

        return species_id



    def get_all_species_ids(self, sort=False) -> list[str]:
        """
        Return a list with the id's of all the species

        :param sort:
                [OPTIONAL] If True, the list is returned in alphabetical order;
                otherwise, returned in index order
                Default is False
        :return:
                A list of strings with the species id's
        """
        if sort:
            return sorted(list(self.index_to_species))

        return self.index_to_species



    def order_by_index(self, species_ids: set[str] | list[str] | tuple[str, ...]) -> list[str]:
        """
        Accept a list/tuple/set of species id's,
        and return a list of those names arranged in canonical order (system-state index order)

        :param species_ids:
                Set, list or tuple of species IDs

        :return: A new list containing the supplied IDs, ordered according
                 to their index in the system-state array.
                If any ID isn't currently indexed, an IndexError is raised.
        """
        return sorted(species_ids, key=self.index_of)



    def add_single_species(self, species_id :str) -> int:
        """
        Add the given species to the index map, assigning it the next available array position.

        Note: the calling module will typically need to set up or expand its system-state array accordingly.

        The order of addition determines the species' position in the simulation's system-state arrays
        and must remain consistent throughout the simulation.

        If the given species already registered, an Exception is raised.

        If `self.species_registry` is set, then the species MUST already be in that registry.

        :param species_id:
                String with the ID of the single species whose indexing needs to be managed
        :return:
                The newly-assigned index number for that species
        """
        # TODO: pytest
        assert self.species_to_index.get(species_id) is None, \
            f"add_single_species(): species with id `{species_id}` is ALREADY registered"

        if self.species_registry:
            # TODO: maybe auto-add instead
            assert self.species_registry.species_exists(species_id), \
                    f"add_species(): attempting to index a species (`{species_id}`) that doesn't exist in the SpeciesRegistry; \n" \
                    f"make sure to first add it there, with add_species()"

        new_index = len(self.index_to_species)
        self.index_to_species.append(species_id)
        self.species_to_index[species_id] = new_index

        return new_index



    def add_species(self, species_ids : str | set[str] | list[str] | tuple[str, ...]) -> int:
        """
        Request that the given species, or group of species, should be included in the index management.
        Note: the calling module will typically need to set up or expand its system-state array accordingly.

        The order of addition determines the species' position in the simulation's system-state arrays
        and must remain consistent throughout the simulation.

        If `self.species_registry` is set, then all the species MUST already be in that registry.

        ~~~
        EXAMPLE:
            Your simulator module uses species `A`, `P` and `Q`, and information about them
            (such as name, diffusion rate constant, etc)
            was previously added to a - typically global - `SpeciesRegistry`;
            if your module wants to track some quantity (such as concentration) about`A`, `P` and `Q`
            in its system-state array, in that order,
            then it should invoke:     add_species(species_ids = (`A`, `P`, `Q`))

        :param species_ids:
                String, set, list or tuple of the ID's of the species whose indexing needs to be managed;
                no harm in also including species that are already managed (they will be ignored).
                If a set is passed, it will first be sorted in alphabetical order;
                if you want a different specific order, pass a list or tuple in the order you want it
                (typically, your preferred order in the client module that uses this instantiation of `SpeciesIndexMap`;
                 for example, the preferred order, if any, in the state array of a simulator module)

        :return:
                The number of newly-managed species
        """
        if type(species_ids) is str:
            species_id_list = [species_ids]
        elif type(species_ids) is set:
            species_id_list = sorted(list(species_ids))     # The sorting is just for UX reasons
        else:
            species_id_list = species_ids

        number_added = 0
        for i, sp_id in enumerate(species_id_list):
            if self.species_to_index.get(sp_id) is not None:
                continue        # Already indexed this species

            if self.species_registry:
                # TODO: maybe auto-add instead
                assert self.species_registry.species_exists(sp_id), \
                        f"add_species(): attempting to index a species (`{sp_id}`) that doesn't exist in the SpeciesRegistry; \n" \
                        f"make sure to first add it there, with add_species()"

            new_index = len(self.index_to_species)
            self.index_to_species.append(sp_id)
            self.species_to_index[sp_id] = new_index

            number_added += 1

        return number_added



    def clear_index(self) -> None:
        """
        A fresh start on all indexes

        :return:    None
        """
        self.index_to_species = []
        self.species_to_index = {}



    def concentrations_to_array(self, conc: dict[str, float], dtype: npt.DTypeLike = float) -> np.ndarray:
        """
        Convert a dictionary of species concentrations into a Numpy array,
        following the species ordering in `self.index_to_species`

        :param conc:    Dictionary mapping species IDs to concentrations
        :param dtype:   [OPTIONAL] Numpy dtype for the resulting array (default: float)
        :return:        Concentration array ordered according to `self.index_to_species`
        """
        # TODO: pytest
        return np.array(
            [conc[species_id] for species_id in self.index_to_species],
            dtype=dtype
        )
