import numpy as np
import pandas as pd
import math
from scipy.fft import rfft, rfftfreq    # Fast Fourier Transforms to extract frequency components
from scipy.stats import norm
from typing import Union, List
from life123.collections import CollectionTabular
from life123.reaction_simulator import ReactionSimulator
from life123.reaction_registry import ReactionRegistry
from life123.species_index_map import SpeciesIndexMap
from life123.species_registry import SpeciesRegistry
from life123.history import HistoryBinConcentration
import plotly.express as px
import plotly.graph_objects as pgo
from life123.html_log import HtmlLog as log
from life123.visualization.graphic_log import GraphicLog
from life123.visualization.plotly_helper import PlotlyHelper



class System1D:
    """
    The foundational structure of 1D systems,
    including bins, system state (concentrations and system time),
    and the underlying "SpeciesRegistry" and "Membranes1D" objects.

    This base class does NOT know about reactions;
    nor does it handle any simulation.
    End users will typically instantiate the derived class BioSim1D

    "bin coordinates": integers from 0 to (n_bins-1)
    "system coordinates": real numbers in the interval [0-1]
    """

    def __init__(self, n_bins :int, species_registry, species_index_map=None):
        """

        :param n_bins:              The number of compartments (bins) to model our 1D system
        :param species_registry:    Object of class "SpeciesRegistry"
        :param species_index_map:   Object of class "SpeciesIndexMap"
        """
        self.n_bins = n_bins        # Number of spatial compartments (bins) used in the simulation

        self.global_Dx = 1          # The width of each bin (relative to the other two dimensions, assumed to be small)

        self.system_length = None   # The linear extension of the system,
                                    # from the middle of the leftmost bin to the middle of the rightmost one.
                                    #  The de-facto default value, though not used, is (n_bins-1)

        self.system_state = None    # Concentration data in the System we're simulating, for all the chemicals:
                                    #   NumPy array of floats, of dimension: (n_species) x (n_bins)
                                    #   Each row represents a species;
                                    #   For example, self.system[0] is the linear sequence of bin concentrations
                                    #   for the 0-th chemical
                                    #   TODO: maybe rename system_conc

        self.system_earlier = None  # NOT IN CURRENT USE.  Envisioned for simulations where the past 2 time states are used
                                    # to compute the state at the next time step


        # Indexes to reconcile the species id's to their position in the system state array
        if species_index_map is not None:
            # If the species index was passed by the calling module
            self.species_index_map = species_index_map
        else:
            # We'll proceed independently, as a top-level module
            self.species_index_map = SpeciesIndexMap()
            all_registry_species = species_registry.get_all_species_ids()
            assert len(all_registry_species) > 0, \
                "System1D constructor: No species were specified, thru argument `species_data`"
            self.species_index_map.add_species(all_registry_species)
            #print("In System1D constructor : self.index_species were set to: ", self.species_index_map.index_to_species)


        self.system_time = 0        # Global time of the system, from initialization on

        assert type(n_bins) == int, "System1D() instantiation: the argument `n_bins` must be an integer"
        assert n_bins >= 1, "System1D() instantiation: the number of bins must be at least 1"

        assert species_registry is not None, \
            "System1D() instantiation: the argument `species_data` (Object of class `SpeciesRegistry`) must be set"
            # TODO: maybe drop this requirement?  And then set it later on?


        self.species_registry = species_registry      # Object of type "SpeciesRegistry", with info on the individual species

        #self.n_species = self.species_registry.number_of_species()   # The number of species   TODO: turn into a method?
        self.n_species = self.species_index_map.number_of_mapped_species()

        assert self.n_species >= 1, \
            "System1D() instantiation: At least 1 species must be declared prior to instantiating class"

        # Initialize all bin concentrations to zero, for all the chemical species
        self.system_state = np.zeros((self.n_species, n_bins), dtype=float)


        self.membranes_obj = Membranes1D(n_bins=n_bins)


        self.saved_values = CollectionTabular() # To store user-selected values,
                                                #   whenever requested by the user, indexed by system time.
                                                #   We're using the "tabular" format - friendly to Pandas

        self.conc_history = HistoryBinConcentration(active=False)   # Object of type "HistoryBinConcentration"
                                                                    # Note: this is the primary way of history-keeping
                                                                    # of concentration values during the simulation





    #####################################################################################################

    '''                                    ~   VIEW/UPDATE SYSTEM   ~                                           '''

    def ________VIEW_UPDATE_SYSTEM________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    def system_size(self) -> int:
        """
        Return the number of bins in the system
        Note: the bin numbers will range between 0 and (system_size - 1)

        :return:    The number of bins in the system
        """
        return self.n_bins



    def get_system_time(self, precision=8) -> float:
        """
        Return the current system time

        :param precision:   Desired number of decimal digits
        :return:            The current system time
        """
        time_as_str = f"{self.system_time:,.{precision}g}"
        return float(time_as_str)



    def describe_state(self, concise=False) -> pd.DataFrame|None:
        """
        Either a simple printout of the state of the system ("concise" option)
        or a more detailed printout with a returned Pandas data frame (not "concise")

        EXAMPLE (concise):
            SYSTEM STATE at Time t = 0:
            [[0. 0. 0. 0.]
             [0. 0. 0. 0.]]
            Membranes: [(1, 2)]

        EXAMPLE (not concise):
            SYSTEM STATE at Time t = 0:
            4 bins and 2 chemical species
            Membranes present:  [(12, 25)]
            <PANDAS data frame returned>

        :param concise: If True, only produce a minimalist printout with just the concentration values
        :return:        None, if detail="minimal";
                            a Pandas dataframe otherwise
        """
        print(f"SYSTEM STATE at Time t = {self.system_time:,.8g}:")

        if concise:             # A minimalist printout...
            print(self.system_state)   # ...only showing the concentration data (a Numpy array)
            if self.membranes_obj.uses_membranes():
                print("Membranes: ", self.membranes_obj.membrane_list)
            return

        # If we get thus far, it's a FULL printout

        print(f"{self.n_bins} bins and {self.n_species} chemical species")

        if self.membranes_obj.uses_membranes():
            print("Membranes present: ", self.membranes_obj.membrane_list)


        df = pd.DataFrame(self.system_state, columns=[f"Bin {i}" for i in range(self.n_bins)])

        #df.insert(0, "Species", self.species_registry.get_all_species_ids())
        species_ids = self.species_index_map.get_all_species_ids(sort=False)    # In same order as system state variables
        df.insert(0, "Species", species_ids)

        diff_list = [self.species_registry.get_value(species_id=sp, field="diffusion_rate")
                        for sp in species_ids]
        df.insert(1, "Diff rate", diff_list) # Missing values will show up as None
        #df.insert(1, "Diff rate", self.species_registry.get_all_values(field="diffusion_rate")) # Missing values will show up as None

        return df



    def get_chem_data(self):
        """
        Return all the associated chemical data,
        incl. diffusion rate constants (but EXCLUSIVE of reactions)

        :return:    An Object of type "SpeciesRegistry"
        """
        return self.species_registry



    def assert_valid_bin(self, bin_address: int) -> None:
        """
        Raise an Exception if the given bin number isn't valid

        :param bin_address: An integer that ought to be between 0 and (self.n_bins-1), inclusive
        :return:            None
        """
        assert type(bin_address) == int, \
            f"System1D: the requested bin address ({bin_address}) is not an integer; its type is {type(bin_address)}"

        if bin_address < 0 or bin_address >= self.n_bins:
            raise Exception(f"System1D: the requested bin address ({bin_address}) is out of bounds for the system size; "
                            f"allowed range is [0-{self.n_bins-1}], inclusive")



    def total_chem_mass(self, chem_label=None, chem_index=None) -> float:
        """
        Return the sum of all the concentrations of the specified chemical,
        across all bins

        :param chem_label:  String with the label to identify the chemical of interest
        :param chem_index:  Integer to identify the chemical of interest.
                                Cannot specify both `chem_label` and `chem_index`

        :return:            True if this validation passes, or False otherwise
        """
        arr = self.system_snapshot_arr(chem_label=chem_label, chem_index=chem_index)
        return np.sum(arr)




    def check_mass_conservation(self, expected :float, chem_label=None, chem_index=None) -> bool:
        """
        Check whether the sum of all the concentrations of the specified chemical,
        across all bins, adds up to the passed value

        :param expected:    Value that the sum of all the bin concentrations of the specified chemical should add up to
        :param chem_label:  String with the label to identify the chemical of interest
        :param chem_index:  Integer to identify the chemical of interest.
                                Cannot specify both `chem_label` and `chem_index`

        :return:            True if this validation passes, or False otherwise
        """
        arr = self.system_snapshot_arr(chem_label=chem_label, chem_index=chem_index)
        total = np.sum(arr)
        return np.allclose(expected, total)



    def save_system(self) -> dict:
        """
        For now, just return a copy of self.system, with a "frozen" snapshot of the current system state

        :return:    A dict of (for now a part of) the elements needed to later restore the complete system state
        """
        # TODO: turn into JSON, and offer option to save to a file

        return self.snapshot_system(copy=True)



    def snapshot_system(self, copy=True) -> dict:
        """
        Return a "frozen" snapshot of the current system state

        :param copy:    If True (default), a copy is made of arrays;
                            otherwise, the "snapshot" is not a fixed entity - and will change if the system is updated!
        :return:        A dict of (for now a part of) the elements needed to later restore the complete system state
        """
        # TODO: deal with membranes, and anything else needed to later restore the complete system state
        if copy:
            conc = self.system_state.copy()
        else:
            conc = self.system_state

        return {"system_time": self.system_time, "concentrations": conc}



    def restore_system(self, new_state: dict) -> None:
        """
        Replace (some, for now, of) the various parts the System's internal state.
        For details of the data structure, see the class variable "system"

        :param new_state:   Numpy array containing the desired new System's internal state
        :return:            None
        """
        #TODO: membranes aren't yet managed. System length and global_Dx are currently not modified.
        #      If membranes will later be included, this functions needs to be taken to a derived class

        self.system_state = new_state["system"]
        self.n_species, self.n_bins = self.system_state.shape     # Extract from the new state
        assert self.n_species == self.species_registry.number_of_species(), \
            f"restore_system(): inconsistency in the number of species in the specified new state ({self.n_species}) " \
            f"vs. what's stored in the `SpeciesRegistry` object ({self.species_registry.number_of_species()})"

        self.system_time = new_state["system_time"]



    def replace_system(self, new_state: np.array) -> None:
        """
        Replace the System's internal state.
        For details of the data structure, see the class variable "system"
        IMPORTANT: membranes aren't handled. System length and global_Dx are currently not modified

        :param new_state:   Numpy array containing the desired new System's internal state
        :return:            None
        """
        self.system_state = new_state
        self.n_species, self.n_bins = new_state.shape     # Extract from the new state
        assert self.n_species == self.species_registry.number_of_species(), \
            "replace_system(): inconsistency in the number of species vs. what's stored in the `SpeciesRegistry` object"





    #####################################################################################################

    '''                                    ~   SPATIAL ELEMENTS (incl. Resolution)  ~                                           '''

    def ________SPATIAL_ELEMENTS_RESOLUTION_______(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    def set_dimensions(self, length) -> None:
        """
        Set the overall length of the system.
        Doing so, will permit to convert bin numbers to positional values

        :param length:  The linear extension of the system,
                            from the middle of the leftmost bin to the middle of the rightmost one.
        :return:        None
        """
        assert (type(length) == float) or (type(length) == int), "set_dimensions(): length must be a number"
        assert length > 0, "set_dimensions(): length must be positive"

        self.system_length = length
        self.global_Dx = length / (self.n_bins-1)



    def x_coord(self, bin_address :int) -> float:
        """
        Return the x coordinate of the middle of the specified bin.
        By convention, for the leftmost bin, it's zero,
        and for the rightmost, it's the overall "length" of the system

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :return:            A value in the interval [0-1]
        """
        assert self.system_length, "x_coord(): must first call set_dimensions()"

        return bin_address * self.global_Dx



    def bin_to_system_coord(self, bin_address :int) -> float:
        """
        Convert from "bin coordinates" to "system coordinates".

        Mapping that sends bin 0 to 0., and the max bin number (n_bins-1) to 1.

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :return:            A value in the interval [0-1]
        """
        return bin_address / (self.n_bins-1)



    def system_to_bin_coord(self, x :float) -> int:
        """
        Convert from "system coordinates" to "bin coordinates".

        Mapping that sends x=0. to bin 0, and x=1. to the max bin number (n_bins-1)

        :param x:   A relative spatial coordinate (where 0. is the leftmost bin, and 1. the rightmost one)
        :return:    A bin address (integer between 0 and (n_bins-1), inclusive
        """
        return int(x * (self.n_bins-1))



    def increase_spatial_resolution(self, factor:int) -> None:
        """
        Increase the spatial resolution of the system by cloning and repeating
        each bin, by the specified number of times.
        Replace the System's internal state
        (note that the number of bins will increase by the requested factor)

        EXAMPLE: if the (2-chemicals) system is
                        [[11. 12. 13.]
                         [ 5. 15. 25.]]
                and factor=2, then the result will be
                        [[11. 11. 12. 12. 13. 13.]
                         [ 5.  5. 15. 15. 25. 25.]]

        :param factor:  Number of bins into which to split each bin (replicating their concentration values)
        :return:        None
        """
        assert type(factor) == int, "The argument `factor` must be an integer"
        new_state = np.repeat(self.system_state, factor, axis=1)
        self.replace_system(new_state)



    def double_spatial_resolution_linear(self) -> None:
        """
        Increase the spatial resolution of the system by inserting between bins
        their average value (of concentrations, for every chemical species.)
        Replace the System's internal state
        (note that if the number of bins is initially N, it'll become 2N-1).
        If the system has fewer than 2 bins, an Exception will be raised.

        EXAMPLE: if the (2-chemicals) system is
                        [[11. 12. 13.]
                         [ 5. 15. 25.]]
                then the result will be
                        [[11.  11.5 12.  12.5 13. ]
                         [ 5.  10.  15.  20.  25. ]]

        :return:    None
        """
        assert self.n_bins >= 2, \
            "double_spatial_resolution_linear(): function can only be used if the system contains at least 2 bins"

        new_state = np.zeros((self.n_species, self.n_bins * 2 - 1), dtype=float)
        #print(new_state)

        for i in range(self.n_bins-1):
            two_col = self.system_state[: , i:i + 2]
            avg_col = two_col.mean(axis=1)

            #print("two_col: ", two_col)
            #print("avg_col: ", avg_col)

            new_state[ : , 2*i] = two_col[ : , 0]
            new_state[ : , 2*i+1] = avg_col

        new_state[ : , -1] = self.system_state[: , -1]

        self.replace_system(new_state)



    def decrease_spatial_resolution(self, factor:int) -> None:
        """

        EXAMPLE: if the system is
                        [[10., 20., 30., 40., 50., 60.]
                         [ 2., 8.,   5., 15., 4.,   2.]]
                and factor=2, then the result will be
                        [[15., 35., 55.]
                         [ 5., 10.,  3.]]

        :param factor:
        :return:
        """
        #TODO: eliminate the restriction that the number of bins must be a multiple of the factor

        assert type(factor) == int, \
            "decrease_spatial_resolution(): The argument `factor` must be an integer"
        assert self.n_bins % factor == 0, \
            f"decrease_spatial_resolution(): The number of bins (currently {self.n_bins}) " \
            f"must be a multiple of the requested scaling factor"

        reduced_n_bins = int(self.n_bins / factor)
        # The result matrix will have the same number of chemical species, but fewer bins
        new_state = np.zeros((self.n_species, reduced_n_bins), dtype=float)

        for i in range(reduced_n_bins):
            start_col = factor * i      # The start column will initially be 0, and will get incremented by factor
            col_group = self.system_state[: , start_col:start_col + factor] # Extract a submatrix containing the number of columns specified by "factor",
                                                                    # starting with the column specified by start_col
            compressed_col_group = np.sum(col_group, axis=1, keepdims=True) / factor    # Create a single column that is the average of the columns in the group
            new_state[:, [i]] = compressed_col_group                                       # Store the newly-computed column of averages in the appropriate place
                                                                                        # in the result matrix
        self.replace_system(new_state)



    def smooth_spatial_resolution(self) -> None:
        """
        EXAMPLE: if the system is
                        [[10., 20., 30.]
                         [ 2., 8.,   4.]]
                then the result will be
                        [[10., 15., 20., 25., 30.]
                         [ 2.,  5.,  8.,  6.,  4.]]

        :return:    None
        """
        n_bins = self.n_bins
        new_n_bins = n_bins * 2 - 1     # The final number of bins
        new_state = np.zeros((self.n_species, new_n_bins), dtype=float)

        for start_col in range(n_bins-1):                           # The start column will be between 0 and (self.n_bins-2), inclusive
            col_group = self.system_state[: , start_col:start_col + 2]     # Extract a submatrix containing 2 columns,
                                                                    # starting with the one in position start_col
            avg_col = np.sum(col_group, axis=1, keepdims=True) / 2. # Create a single column that is the average of the columns in the group

            new_state[:, [2*start_col]] = self.system_state[: , start_col:start_col + 1]   # Set one column, from the first column in the group
            new_state[:, [2*start_col+1]] = avg_col                                # Set the next column with the newly-computed column of averages


        new_state[ : , -1:] = self.system_state[: , -1:]                 # Set the last column of result to the last column of self.system

        self.replace_system(new_state)





    #####################################################################################################

    '''                                    ~   SET/MODIFY CONCENTRATIONS   ~                                           '''

    def ________SET_MODIFY_CONCENTRATIONS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    def set_uniform_concentration(self, conc: float, chem_index=None, chem_label=None) -> None:
        """
        Assign the given concentration of the specified chemical (identified by its index or name)
        to ALL the bins.
        Any previous values get over-written

        :param conc:        The desired value of chemical concentration for the above species
        :param chem_index:  [DEPRECATED] Zero-based index to identify a specific chemical
        :param chem_label:  [OPTIONAL] If provided, it over-rides the value for chem_index
        :return:            None
        """
        if chem_label is not None:
            chem_index = self.species_index_map.index_of(chem_label)
        else:
            self.species_registry.assert_valid_species_index(chem_index)

        assert conc >= 0., \
            f"set_uniform_concentration(): the concentration must be a positive number or zero (the requested value was {conc})"

        self.system_state[chem_index] = np.full(self.n_bins, conc, dtype=float)



    def set_all_uniform_concentrations(self, conc_list: list|tuple) -> None:
        """
        Set the concentrations of all the species at once, uniformly across all bins.
        If history was previously enabled, also take a snapshot of the current concentrations.

        :param conc_list:
                List or tuple of concentration values for each of the species,
                in their index order in the system state
        :return:
                None
        """
        assert len(conc_list) == self.species_registry.number_of_species(), \
            f"set_all_uniform_concentrations(): the argument must be a list or tuple of size {self.species_registry.number_of_species()}"

        for i, conc in enumerate(conc_list):
            self.set_uniform_concentration(chem_index=i, conc=conc)

        self.capture_snapshot()         # Save historical values (if enabled)



    def set_compartment_uniform_concentration(self, compartment_id :int, chem_label :str, conc :float) -> None:
        """
        Set the concentration of all the bins inside the requested compartment to the same given value,
        for the specified chemical.
        Any previous concentration value will be over-ridden.

        :param compartment_id:  An integer >= 0 to identify the desired compartment
        :param chem_label:      A string to identify the chemical of interest
        :param conc:            The desired concentration value to set
        :return:                None
        """
        l, r = self.membranes_obj.get_compartment(compartment_id)

        for addr in range (l, r):
            self.set_bin_conc(bin_address=addr, conc=conc, chem_label=chem_label)


    def set_bin_conc(self, bin_address: int, conc: float, chem_index=None, chem_label=None) -> None:
        """
        Assign the requested concentration value to the given bin, for the specified chemical species.

        :param bin_address:     A zero-based integer identifying the bin of interest in the 1D system
        :param conc:            The desired concentration value to assign to the specified location
        :param chem_index:      DEPRECATED.  Zero-based index to identify a specific chemical species
        :param chem_label:      [OPTIONAL] If provided, it over-rides the value for chem_index
        :return:                None
        """
        # TODO: add option to set concentrations of multiple species at once in this bin
        self.assert_valid_bin(bin_address)

        assert conc >= 0., \
            f"set_bin_conc(): the concentration must be a positive number or zero (the requested value was {conc})"

        if chem_label is not None:
            chem_index = self.species_index_map.index_of(chem_label)
        else:
            self.species_registry.assert_valid_species_index(chem_index)

        self.system_state[chem_index, bin_address] = conc



    def set_species_conc(self, conc_list: Union[list, tuple, np.ndarray], chem_index=None, chem_label=None) -> None:
        """
        Assign the requested list of concentration values to all the bins, in bin order,
        for the specified single chemical species.

        :param conc_list:   A list, tuple or Numpy array with the desired concentration values
                                to assign to all the bins.
                                The dimensions must match the system's dimensions.
        :param chem_index:  DEPRECATED.  Zero-based index to identify a specific chemical species
        :param chem_label:  (OPTIONAL) If provided, it over-rides the value for chem_index
        :return:            None
        """
        if chem_label is not None:
            # If the chemical is being identified by name, look up its index
            chem_index = self.species_index_map.index_of(chem_label)
        elif chem_index is None:
            raise Exception("System1D.set_species_conc(): must provide a `chem_label` or `chem_index`")
        else:
            self.species_registry.assert_valid_species_index(chem_index)

        assert (type(conc_list) == list) or (type(conc_list) == tuple) or (type(conc_list) == np.ndarray), \
            f"System1D.set_species_conc(): the argument `conc_list` must be a list, tuple or Numpy array; " \
            f"the passed value was of type {type(conc_list)})"

        assert len(conc_list) == self.n_bins, \
            f"System1D.set_species_conc(): the argument `conc_list` must be a list of concentration values for ALL the bins " \
            f"(its length should be {self.n_bins}, rather than {len(conc_list)})"

        # Verify that none of the concentrations are negative
        assert min(conc_list) >= 0, \
            f"System1D.set_species_conc(): concentrations cannot be negative (values like {min(conc_list)} aren't permissible)"

        # Update the system state
        self.system_state[chem_index] = conc_list



    def inject_conc_to_bin(self, bin_address: int, delta_conc: float, chem_label=None, chem_index=None, zero_clip = False) -> None:
        """
        Add the requested concentration to the cell with the given address, for the specified chem species

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :param chem_label:  String to identify the chemical of interest
        :param chem_index:  DEPRECATED.  Alternate way to identify the chemical of interest, with a zero-based index
        :param delta_conc:  The concentration to add to the specified location
        :param zero_clip:   If True, any requested increment causing a concentration dip below zero, will make the concentration zero;
                                otherwise, an Exception will be raised
        :return:                None
        """
        self.assert_valid_bin(bin_address)

        # TODO: turn into a utility private method
        assert (chem_label is not None) or (chem_index is not None), \
            "inject_conc_to_bin(): at least one of the args `chem_label` or `chem_index` must be provided"
        if chem_label is not None:
            assert chem_index is None, "inject_conc_to_bin(): cannot pass both arguments `chem_label` and `chem_index`"
            chem_index = self.species_index_map.index_of(chem_label)
        else:
            assert chem_index is not None, "inject_conc_to_bin(): must pass one of the arguments `chem_label` or `chem_index`"
            self.species_registry.assert_valid_species_index(chem_index)


        if (self.system_state[chem_index, bin_address] + delta_conc) < 0. :
            # Take special action if the requested change would make the bin concentration negative
            if zero_clip:
                self.system_state[chem_index, bin_address] = 0
                return
            else:
                raise Exception("inject_conc_to_bin(): The requested concentration change would result in a negative final value")

        # Normal scenario, not leading to negative values for the final concentration
        self.system_state[chem_index, bin_address] += delta_conc



    def inject_gradient(self, chem_label :str, conc_left = 0., conc_right = 0.) -> None:
        """
        Add to the concentrations of the specified chemical species a linear gradient spanning across all bins,
        with the indicated values at the endpoints of the system.

        :param chem_label:  The label of the chemical whose concentration we're modifying
        :param conc_left:   The desired amount of concentration to add to the leftmost bin (the start of the gradient)
        :param conc_right:  The desired amount of concentration to add to the rightmost bin (the end of the gradient)
        :return:            None
        """
        assert conc_left >= 0. and conc_right >= 0., \
                    f"System1D.inject_gradient(): the concentration values cannot be negative"

        assert self.n_bins > 1, \
                    f"System1D.inject_gradient(): minimum system size must be 2 bins"

        species_index = self.species_index_map.index_of(chem_label)

        # Create an array of equally-spaced values from conc_left to conc_right
        # Size of array is same as the number of bins in the system
        increments_arr = np.linspace(conc_left, conc_right, self.n_bins)

        # Update the concentrations across all bins, for the requested chemical species
        # Note: all the values we're adding are non-negative; so, no danger of creating negative concentrations
        self.system_state[species_index] += increments_arr



    def inject_sine_conc(self, chem_label :str, number_cycles, amplitude, bias=0, phase=0, zero_clip = False) -> None:
        """
        Add to the current concentrations of the specified chemical species
        a sinusoidal signal across all bins.

        Note:   A sine wave of the form  f(x) = A sin(B x - C)
                has an amplitude of A, a period of 2Pi/B and a right phase shift of C (in radians)

        In Mathematica:  Plot[Sin[B x - C] /. {B -> 2 Pi, C -> 0} , {x, 0, 1}, GridLines -> Automatic]

        :param chem_label:      The label of the chemical whose concentration we're modifying
        :param number_cycles:   Number of full waves along the length of the system
        :param amplitude:       Amplitude of the Sine wave.  Note that peak-to-peak values are double the amplitude
        :param bias:            Amount to be added to all values (akin to "DC bias" in electrical circuits)
        :param phase:           In degrees: phase shift to the RIGHT.  EXAMPLE: 180 to flip the Sine curve
        :param zero_clip:       If True, any requested change causing a concentration dip below zero,
                                    will make the concentration zero;
                                    otherwise, an Exception will be raised
        :return:                None
        """
        species_index = self.species_index_map.index_of(chem_label)

        period = self.n_bins / number_cycles
        #print("period: ", period)

        phase_radians = phase * math.pi / 180

        B = 2*math.pi / period
        #print("B: ", B)

        for x in range(self.n_bins):
            # Update each bin concentration in turn
            conc = amplitude * math.sin(B*x - phase_radians) + bias
            self.inject_conc_to_bin(bin_address = x, chem_index = species_index,
                                   delta_conc = conc, zero_clip = zero_clip)



    def inject_bell_curve(self, chem_label, center=0.5, center_bin=None, sd=0.15,
                          amplitude=None, max_amplitude=None, bias=0, clip=None) -> None:
        """
        Add to the current concentrations of the specified chemicals
        a signal across bins in the shape of a Bell curve.
        The default values provide a bell shape centered in the middle of the system, and fairly spread out
        (but pretty close to zero at the endpoints)

        :param chem_label:  The name of the chemical species whose concentration we're modifying
        :param center:      A value, generally between 0 and 1, indication the spatial position of the mean
                                relative to the bin system (i.e. in "system coordinates");
                                if less than 0 or greater than 1, only one tail of the curve will be seen
        :param center_bin:  [OPTIONAL] Alternate way to specify the center, in "bin coordinates";
                                it must be an integer in the interval [0 , n_bins-1].
                                If the center of the bell curve needs be outside the system, use `center` instead.
                                Specifying both `center` and `center_bin`, the latter will take priority
        :param sd:          Standard deviation, in units of the system length
        :param amplitude:   Amount by which to multiply the standard normal curve signal,
                                before adding it to current concentrations
                                Note: NOT the same as the max_amplitude of the bell curve; see next argument.
        :param max_amplitude:Largest value (EXCLUSIVE of bias) that the (smoothed version of the) bell curve reaches.
                                Only one of the 2 arguments `amplitude` and `max_amplitude` may be provided;
                                if neither is specified, `amplitude` is set to 1
        :param bias:        Positive amount to be added to all values (akin to "DC bias" in electrical circuits)
        :param clip:        [OPTIONAL] Pair of integers; any bin to the left of the 1st value,
                                or to the right of the 2nd value, will be left unmodified (i.e. no signal added)
        :return:            None
        """
        if center is not None:
            assert 0 <= center <= 1, \
                    "inject_bell_curve(): the `center` value must be a number between 0. and 1."
            mean = center

        if center_bin is not None:
            mean = self.bin_to_system_coord(bin_address=center_bin)

        assert bias >= 0, \
            f"System1D.inject_bell_curve(): the value for the `bias` ({bias}) cannot be negative"


        if amplitude is None:
            if max_amplitude is None:
                amplitude = 1.
            else:
                # Tha analytica max of a bell curve is:  MAX_AMPLITUDE = A /(σ sqrt(2π)) ;
                # solve for A
                amplitude = max_amplitude * sd * math.sqrt(2*math.pi)
                #print("inject_bell_curve(): DERIVED AMPLITUDE = ", amplitude)

        else:       # if a value for `amplitude` was provided
            assert max_amplitude is None, \
                f"System1D.inject_bell_curve(): cannot provide values for both `amplitude` and `max_amplitude`"
            assert amplitude >= 0, \
                f"System1D.inject_bell_curve(): the value for the `amplitude` ({amplitude}) cannot be negative"

        species_index = self.species_index_map.index_of(chem_label)

        # Create an array of equally-spaced values from 0. to 1.
        # Size of array is same as the number of bins in the system
        x = np.linspace(0, 1, self.n_bins)

        # Create a range of y-values that correspond to normal pdf with the given mean and SD
        increments_arr = norm.pdf(x, mean, sd)

        # Stretch and shift the normal pdf, as requested;
        # use those values to update the concentrations across all bins,
        # for the requested chemical species
        # Note: all the values we're adding are non-negative; so, no danger of creating negative concentrations
        #self.system[species_index] += amplitude * increments_arr + bias

        increments_arr = amplitude * increments_arr + bias

        if clip is not None:
            left, right = clip
            # Zero out before left
            increments_arr[:left] = 0

            # Zero out after right
            increments_arr[right+1:] = 0

        self.system_state[species_index] += increments_arr





    #####################################################################################################

    '''                                    ~   LOOK UP CONCENTRATIONS   ~                                           '''

    def ________LOOKUP_CONCENTRATIONS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def chem_quantity(self, chem_label=None, chem_index=None) -> float:
        """
        Return the total quantity, across all bins, of the given chemical

        :param chem_label:
        :param chem_index:  DEPRECATED.
        :return:
        """
        return np.sum(self.lookup_species(chem_label=chem_label, chem_index=chem_index)) * self.global_Dx



    def lookup_species(self, chem_index=None, chem_label=None, copy=False) -> np.array:
        """
        Return the NumPy array of concentration values across the all bins (from left to right)
        for the single specified chemical species.
        NOTE: what is being returned NOT a copy, unless specifically requested

        :param chem_index:   DEPRECATED.  The index order of the chemical species of interest
        :param chem_label:   If provided, it over-rides the value for chem_index
        :param copy:         If True, an independent numpy array will be returned: a *copy* rather than a view
        :return:             A NumPy 1-D array of concentration values across the bins (from left to right);
                                the size of the array is the number of bins
        """
        #TODO: merge this function and system_snapshot_arr(), maybe under the name chem_snapshot_arr()

        if chem_label is not None:
            chem_index = self.species_index_map.index_of(chem_label)
        else:
            self.species_registry.assert_valid_species_index(chem_index)

        species_conc = self.system_state[chem_index]

        if copy:
            return species_conc.copy()
        else:
            return species_conc



    def system_snapshot_arr(self, chem_label=None, chem_index=None) -> np.ndarray:
        """
        Return a snapshot (at the current system time) of all the concentrations
        of the given chemical species,
        across ALL BINS, as a 1D Numpy array.
        If a Pandas dataframe is desired, use system_snapshot()

        :param chem_label:  String with the label to identify the chemical of interest
        :param chem_index:  Integer to identify the chemical of interest.  Cannot specify both chem_label and chem_index
        :return:            A 1-D Numpy array of concentration values along bin coordinates
        """
        #TODO: merge this function and lookup_species(), maybe under the name chem_snapshot_arr()

        assert (chem_label is not None) or (chem_index is not None), \
            "system_snapshot_arr(): at least one of the args `chem_label` or `chem_index` must be provided"

        if chem_label is not None:
            assert chem_index is None, "system_snapshot_arr(): cannot pass both arguments `chem_label` and `chem_index`"
            chem_index = self.species_index_map.index_of(chem_label)
        else:
            assert chem_index is not None, "system_snapshot_arr(): must pass one of the arguments `chem_label` or `chem_index`"
            self.species_registry.assert_valid_species_index(chem_index)

        arr = self.system_state[chem_index]    # A 1-D Numpy array with the chemical data along bin coordinates

        return arr



    def system_snapshot(self) -> pd.DataFrame:
        """
        Return a snapshot  (at the current system time) of all the concentrations
        of ALL the chemical species, across all bins
        as a Pandas dataframe

        :return:    A Pandas dataframe: each row is a bin,
                        and each column a chemical species
        """
        #TODO: rename snapshot_concentrations()
        #all_chem_names = self.species_registry.get_all_species_ids()
        all_chem_names = self.species_index_map.get_all_species_ids(sort=False)
        if self.system_state is None:
            return pd.DataFrame(columns = all_chem_names)   # Empty dataframe

        matrix = self.system_state.T

        df = pd.DataFrame(matrix, columns = all_chem_names)

        return df



    def bin_concentration(self, bin_address: int, chem_index=None, chem_label=None) -> float:
        """
        Return the concentration at the requested bin of the specified chemical species

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :param chem_index:  DEPRECATED.  The index order of the chemical species of interest
        :param chem_label:  If provided, it over-rides the value for chem_index
        :return:            A concentration value at the indicated bin, for the requested species
        """
        if chem_label is not None:
            chem_index = self.species_index_map.index_of(chem_label)

        self.species_registry.assert_valid_species_index(chem_index)

        return self.system_state[chem_index, bin_address]



    def bin_snapshot(self, bin_address: int) -> dict:
        """
        Extract the concentrations of all the chemical species at the specified bin,
        as a dict whose keys are the names of the species
        EXAMPLE:  {'A': 10.0, 'B': 50.0}

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :return:            A dict of concentration values; the keys are the names of the species
        """
        self.assert_valid_bin(bin_address)

        d = {}
        for species_index in range(self.n_species):
            name = self.species_index_map.species_at(species_index)
            conc = self.bin_concentration(bin_address, species_index)
            d[name] = conc

        return d



    def bin_snapshot_array(self, bin_address: int) -> np.array:
        """
        Extract the concentrations of all the chemical species at the specified bin,
        as a Numpy array in the index order of the species
        EXAMPLE: np.array([10., 50.)]

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :return:            A Numpy array  of concentration values, in the index order of the species
        """
        self.assert_valid_bin(bin_address)

        return self.system_state[: , bin_address]



    def show_system_snapshot(self) -> pd.DataFrame:
        """
        Print a header, and return a dataframe

        :return:    A Pandas dataframe
        """
        print(f"SYSTEM SNAPSHOT at time {self.system_time:,.8g}:")
        return self.system_snapshot()



    def selected_concentrations(self, bins=None, chem_labels=None) -> dict:
        """
        Extract and return the concentration values of one or more species,
        in one or more bins.
        The value is returned as a dictionary where the keys are bin addresses, and the values are dicts of
        concentration values for the various chemicals (identified by their labels)
            EXAMPLE:
                    {   5: {"A": 1.3, "B": 3.9},
                        8: {"A": 4.6, "B": 2.7}
                    }

            TODO: alternate returned structure - a Pandas dataframe such as
                    BIN ADDRESS      A       B
                        5           1.3     3.9
                        8           4.6     2.7

        :param bins:        Bin address (integer), or list of bin addresses. Use None to indicate all
        :param chem_labels: Species id, or list of id's. Use None to indicate all
        :return:            A dict indexed by bin address
        """
        if bins is None:
            bins = list(range(self.n_bins))  # All bins
        elif type(bins) != list:
            bins = [bins]

        if chem_labels is None:
            #chem_labels = self.species_registry.get_all_species_ids()
            chem_labels = self.species_index_map.get_all_species_ids(sort=False)
        elif type(chem_labels) != list:
            chem_labels = [chem_labels]

        result = {}
        for bin_address in bins:
            self.assert_valid_bin(bin_address)
            bin_values = {}
            for chem_label in chem_labels:
                conc = self.bin_concentration(bin_address=bin_address, chem_label=chem_label)
                bin_values[chem_label] = conc

            result[bin_address] = bin_values

        return result




    #####################################################################################################

    '''                                      ~   HISTORY   ~                                          '''

    def ________HISTORY________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def enable_history(self, bins=None, frequency=1, chem_labels=None, take_snapshot=False, caption=None) -> None:
        """
        Request history capture, with the specified parameters.
        If history was already enabled, this function can be used to alter its capture parameters.

        :param bins:            Bin address (integer), or list of bin addresses. Use None to indicate all
        :param frequency:       [OPTIONAL] How many simulation cycles to wait until taking another data snapshot
        :param chem_labels:     [OPTIONAL] List of species to include in the history;
                                    if None (default), include them all.
        :param take_snapshot:   If True, a snapshot of the system's current configuration
                                    is immediately added to the history
        :param caption:         [OPTIONAL] String to save alongside this snapshot, if taken (only applicable
                                    if `take_snapshot` is True

        :return:                None
        """
        # TODO: move all history-related methods to a new base class shared by 1D, 2D and 3D (?)

        # Make sure that all bin addresses, if specified, are valid
        if bins:
            for b in bins:
                self.assert_valid_bin(b)

        self.conc_history.enable_history(frequency=frequency, chem_labels=chem_labels, bins=bins)
        if take_snapshot:
            if caption is None:
                self.capture_snapshot()
            else:
                self.capture_snapshot(caption=caption)

        if (bins is None) and (chem_labels is None):
            print(f"History enabled for ALL bins and ALL species")
        elif bins is None:
            print(f"History enabled for ALL bins, for species {chem_labels}")
        elif chem_labels is None:
            print(f"History enabled for bins {bins}, for ALL species")
        else:
            print(f"History enabled for bins {bins} and species {chem_labels}")



    def capture_snapshot(self, step_count=None, caption="") -> None:
        """
        Preserve a pre-defined type of snapshot
        (some concentration values, based on specs specified at the time history was enabled),
        linked to the current System Time.

        :param step_count:  [OPTIONAL] Information about the simulation step, needed if history
                                is to be selectively captured, only every so many steps
        :param caption:     [OPTIONAL] String to save alongside this snapshot
        :return:            None
        """
        if not self.conc_history.to_capture(step_count):
            return      # Based on previous specs, no history needs to be saved at this simulation step

        data_snapshot = self.selected_concentrations(bins=self.conc_history.restrict_bins,
                                                     chem_labels=self.conc_history.restrict_chemicals)
        '''
           EXAMPLE of data_snapshot (5 and 8 are bin addresses):
                { 5: {"A": 1.3, "B": 3.9},
                  8: {"A": 4.6, "B": 2.7}
                }        
        '''
        self.conc_history.save_snapshot(step_count=step_count, system_time=self.system_time,
                                        data_snapshot=data_snapshot,
                                        caption=caption)



    def get_bin_history(self, bin_address :int, include_captions=True) -> pd.DataFrame:
        """
        Get the concentration history at the given bin(s) of all the chemicals
        whose history was requested by a call of enable_history()

        :param bin_address:         A single bin address (an integer)
        :param include_captions:    If True, the captions are returned as an extra "caption" column at the end
        :return:                    A Pandas data frame
        """
        return self.conc_history.bin_history(bin_address = bin_address, include_captions=include_captions)



    def save_value(self, data_snapshot: dict, caption ="") -> None:
        """
        Preserve some data value (passed as dictionary) in the history, linked to the
        current System Time.

        Note: if wanting to routinely save system concentration values, use capture_snapshot() instead

        EXAMPLE:  save_value(data_snapshot = {"my value A": 12.5, "my value B": 3.7},
                              caption="Just prior to infusion")

        :param data_snapshot:   A dictionary of data to preserve for later use
        :param caption:         Optional caption to attach to this preserved data
        :return:                None
        """
        self.saved_values.store(par=self.system_time,
                                data_snapshot = data_snapshot, caption=caption) # obj of type "CollectionTabular"



    def get_saved_values(self) -> pd.DataFrame:
        """
        Retrieve and return a Pandas dataframe with the system history that had been saved
        using save_value()

        IMPORTANT: not to be confused with the standard concentration history, obtained by a call to get_bin_history()

        :return:    A Pandas dataframe
        """
        return self.saved_values.get_dataframe()





    #####################################################################################################

    '''                                    ~   VISUALIZATION   ~                                           '''

    def ________VISUALIZATION________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def visualize_system(self, title_prefix=None, colors=None, plot_bg_color="oldlace",
                         smoothed=True, show=False) -> pgo.Figure:
        """
        Visualize the current state of the system of all the chemicals as a combined line plot,
        using plotly.
        The x-axis is the bin coordinate, and the y-axis are the concentrations of each of the chemicals.
        An auto-generated title is included.
        If membranes are present, they will appear as brown vertical lines.

        :param title_prefix:[OPTIONAL] Prefix to the auto-generated title;
                                either a string,
                                or a list/tuple (2 entries) max to insert on separate lines
        :param colors:      [OPTIONAL] List of standardized color names to use for each of the chemicals.
                                If None, then use the registered colors (if present),
                                or the hardwired defaults as a last resort
        :param plot_bg_color:[OPTIONAL] The color inside the axes.  The default color used here is different from
                                Plotly standard color, to visually differentiate this kind of plots from other type
        :param smoothed:    [OPTIONAL] If True (default), a spline is used to smooth the lines;
                                otherwise, line segments are used
        :param show:        [OPTIONAL] If True, the plot will be shown.
                                Note: on JupyterLab, simply returning a plot object (without assigning it to a variable)
                                      leads to it being automatically shown

        :return:            A Plotly "Figure" object
        """
        title = f"System snapshot at time t={self.system_time:.6g}"

        title = PlotlyHelper.assemble_title(title, title_prefix)

        # Note: MUST BE in the same order as the data index in the system
        #chem_labels = self.species_registry.get_all_species_ids()
        chem_labels = self.species_index_map.get_all_species_ids(sort=False)
        n_chem = len(chem_labels)


        if colors is None:
            # Attempt to make use of previously-registered colors, if available;
            # or assign new default colors as needed
            colors = self.species_registry.assign_colors(chem_labels)


        line_shape = "spline" if smoothed else "linear"


        # Handle differently the scenarios with just 1 chemical in the system, vs. multiple ones
        if n_chem == 1:
            chem_name = chem_labels[0]      # The only chemical

            fig = px.line(y=self.lookup_species(chem_label=chem_name),
                          title= title,
                          color_discrete_sequence = colors,
                          labels={"x":"Bin number", "y": f"[{chem_name}]"},
                          line_shape=line_shape
                          )
        else:
            fig = px.line(data_frame=self.system_snapshot(), y=chem_labels,
                          title= title,
                          color_discrete_sequence = colors,
                          labels={"value":"concentration", "variable":"Species", "index":"Bin number"},
                          line_shape=line_shape
                          )


        if plot_bg_color is not None:
            # Change background color (the color inside the axes)
            fig.update_layout(
                plot_bgcolor = plot_bg_color      # inside the plot area
            )

        if self.membranes_obj.membrane_list != []:
            # Add vertical lines to indicate the position of the membranes
            for (left, right) in self.membranes_obj.membrane_list:
                fig.add_vline(x=left-0.5, line_width=2, line_dash="solid", line_color="brown")
                fig.add_vline(x=right-0.5, line_width=2, line_dash="solid", line_color="brown")

        if show:
            fig.show()

        return fig



    def system_heatmaps(self, chem_labels=None, colors=None,
                        title_prefix ="", **kwargs) -> pgo.Figure:
        """

        :param chem_labels: [OPTIONAL] NOT YET USED.  For now, ALL species get shown
        :param colors:      [OPTIONAL] If None, then use the registered colors (if specified),
                                or the hardwired defaults as a last resort
                                (but only if more than 1 chemical; if only 1, go monochromatic)
        :param title_prefix:[OPTIONAL] A string to prefix to the auto-generated title
        :param kwargs:      [OPTIONAL] Other named arguments to pass to PlotlyHelper.heatmap_stack_1D()
                                For list, see documentation of method PlotlyHelper.heatmap_stack_1D

        :return:            A Plotly "Figure" object containing a stack of Heatmaps
        """
        title = f"System snapshot at time t={self.system_time:.6g}"

        title = PlotlyHelper.assemble_title(title, title_prefix)


        #if chem_labels is None:
        # TODO: for now, it's always ALL chemicals that get shown
        # Note: MUST BE in the same order as the data in conc_matrix
        #chem_labels = self.species_registry.get_all_species_ids()
        chem_labels = self.species_index_map.get_all_species_ids(sort=False)

        if colors is None:
            # Attempt to make use of previously-registered colors, if available;
            # or assign new default colors as needed
            colors = self.species_registry.assign_colors(chem_labels)


        conc_matrix = self.system_state

        if self.membranes_obj.membrane_list == []:
            flattened_list = None
        else:
            flattened_list = [item for pair in self.membranes_obj.membrane_list
                              for item in pair]

        return PlotlyHelper.heatmap_stack_1D(data_matrix=conc_matrix, labels=chem_labels,
                                             title=title, data_name="Conc.", entity_name="CHEM",
                                             colors=colors,
                                             barriers=flattened_list, **kwargs)



    def line_plot(self, plot_pars: dict, graphic_component, header=None, color_mapping=None) -> None:
        """
        Send to the HTML log, a line plot representation of the concentrations of
        all the chemical species species.

        IMPORTANT: must first call GraphicLog.config(), or an Exception will be raised

        :param plot_pars:           A dictionary of parameters (such as "outer_width") for the plot
        :param graphic_component:   A string with the name of the graphic module to use.  EXAMPLE: "vue_cytoscape_5"
        :param header:              [OPTIONAL] String to display just above the plot
        :param color_mapping:       [OPTIONAL] Dict mapping index numbers to color names or RBG hex values.
                                        If not provided, the colors associated to the chemicals are used, if any
        :return:                    None
        """
        #TODO: offer an option to limit which chemical species to display

        if not GraphicLog.is_initialized():
            raise Exception("Prior to calling line_plot(), "
                            "need to initialize the graphics module with a call to GraphicLog.config()")

        if header:
            # Display the requested header just above the plot, in the log file
            log.write(f"{header}", style=log.h1, newline=False)


        #
        # Prepare the data for the plot
        #

        # Concentration data for the plots
        #       outer level : order of chemical-species index,
        #       inner level : in bin index order from left to right
        species_concentrations = [list(self.lookup_species(i)) for i in range(self.n_species)]
        #print(species_concentrations)

        all_data = {
            "curve_labels": self.species_index_map.get_all_species_ids(sort=False),

            # Concentration data for the plots
            "plot_data": species_concentrations,

            # Set the range of values for the y-scale of the plot
            "range_min": plot_pars["range"][0],
            "range_max": plot_pars["range"][1],

            # Set the dimensions and margins of the plot
            "outer_width": plot_pars["outer_width"],
            "outer_height": plot_pars["outer_height"],
            "margins": plot_pars["margins"]
        }

        # If a color mapping was provided, add it to the data
        if color_mapping:
            all_data["color_mapping"] = color_mapping
        elif col_map := self.species_registry.get_color_mapping_by_index():
            all_data["color_mapping"] = col_map


        # Send the plot to the HTML log file.
        # The version of the heatmap Vue component specified
        # in the call to GraphicLog.config() will be used
        GraphicLog.export_plot(all_data, graphic_component, unpack=True)



    def plot_history_single_bin(self, bin_address :int, colors=None,
                                title_prefix=None, title=None, smoothed=False,
                                vertical_lines_to_add=None, max_points=None) -> pgo.Figure:
        """
        Using plotly, draw the plots of chemical concentration values over time at the specified bin,
        based on the historical data that was saved when running simulations.

        Note: if this plot is to be later combined with others, use PlotlyHelper.combine_plots()

        :param bin_address:
                A single bin address (an integer)
        :param colors:
                [OPTIONAL] List of CSS color names for each of the heatmaps.
                If provided, its length must match that of the data;
                if None, then use the registered colors (if specified),
                or the hardwired defaults as a last resort
        :param title_prefix:
                [OPTIONAL] Prefix to the auto-generated title;
                either a string,
                or a list/tuple (2 entries) max to insert on separate lines
        :param title:
                [OPTIONAL] If set, it over-rides `title_prefix.  If not passed, a default one is used
        :param smoothed:
                [OPTIONAL] If True, a spline is used to smooth the lines;
                otherwise (default), line segments are used
        :param vertical_lines_to_add:
                [OPTIONAL] List or tuple or Numpy array or Pandas series
                of x-coordinates at which to draw thin vertical dotted gray lines.
                If the number of vertical lines is so large as to overwhelm the plot,
                only a sample of them is shown.
                Note that vertical lines, if requested, go into the plot's "layout";
                as a result they might not appear if this plot is later combined with another one.
        :param max_points:
                [OPTIONAL] Maximum number of points to include in the plot; if exceeded,
                only an appropriate sampling of historical data is used,
                and an informational message is printed out

        :return:
                A plotly "Figure" object; an Exception is raised if no historical data is found
        """
        # TODO: add more options, such as "show"

        MAX_NUMBER_POINTS = 2000    # Used to avoid slow plotting and large image storage sizes, in case
                                    # a very massive history was saved

        if max_points:
            assert max_points > 10, "plot_history_single_bin(): argument `max_points` must be greater than 10"
        else:
            max_points = MAX_NUMBER_POINTS


        self.assert_valid_bin(bin_address)

        if title is None:
            if self.species_registry.number_of_species() == 1:
                chem_title = f"species `{self.species_index_map.species_at(0)}`"    # The label of the only chemical in the system
            else:
                chem_title = "all species"

            title = f"Concentration as a function of time of {chem_title} at bin {bin_address}"

            title = PlotlyHelper.assemble_title(title, title_prefix)


        # Retrieve the historical data
        n_points = self.conc_history.bin_history_size()

        if n_points > max_points:
            downsize = math.ceil(n_points/max_points)
            print(f"NOTICE: Excessive number of data points ({n_points}) - only showing 1 out of every {downsize}")
        else:
            downsize = 1

        df = self.conc_history.bin_history(bin_address = bin_address, downsize=downsize)
        if type(df) == str:         # No data was found
            raise Exception(df)     # df contains an error message rather than a dataframe

        species_to_include = self.conc_history.restrict_chemicals
                            # List (in arbitrary order) of species id's for which history was kept,
                            # or None for all species

        all_ordered_species_ids = self.species_index_map.get_all_species_ids(sort=False)    # In same order as system state variables
        if species_to_include is None:
            species_ids = all_ordered_species_ids    # In same order as system state variables
        else:
            species_ids = self.species_index_map.order_by_index(species_to_include)

        # Note `species_ids` is now in correct system-state index order

        if colors is None:  # Attempt to make use of the previously-registered colors, if available
            colors = self.species_registry.assign_colors(species_ids)

        return PlotlyHelper.plot_pandas(df, x_var="SYSTEM TIME", y_label="Concentration",
                                        colors=colors, legend_header="Species", title=title,
                                        smoothed=smoothed, vertical_lines_to_add=vertical_lines_to_add)








################################################################################################################
################################################################################################################

class BioSim1D(System1D):
    """
    1D simulations of diffusion and reactions,
    with optional membranes
    """

    def __init__(self, n_bins :int, species_registry=None, reaction_registry=None, reaction_simulator=None):
        """
        Initialize all concentrations to zero.
        Membranes, if present, need to be set later.

        :param n_bins:          The number of compartments (bins) to use in the simulation

        [AT LEAST 1 of the following 3 arguments MUST BE PASSED]
        :param species_registry:
                [OPTIONAL] Object of class "SpeciesRegistry";
                if not specified, it will get extracted
                from the value of the argument `reaction_simulator` or `reaction_registry`
        :param reaction_registry:
                [OPTIONAL] Object of class "ReactionRegistry";
                if not specified, it'll get instantiated here,
                or extracted from the value of the argument`reaction_simulator`.
                If passed, cannot also supply argument `species_registry`
        :param reaction_simulator:
                [OPTIONAL] Object of class "ReactionSimulator";
                if not specified, it'll get instantiated here.
                If passed, cannot also supply argument `species_registry` nor `reaction_registry
        """

        assert (species_registry is not None) or (reaction_registry is not None) or (reaction_simulator is not None) , \
            "BioSim1D() constructor: at least one of the arguments " \
            "`species_data`, `reaction_registry` or `reaction_simulator` must be passed"

        self.reaction_registry = None       # Object of class "ReactionRegistry", with info on all the reactions
        self.reaction_simulator = None      # Object of class "ReactionSimulator"
        self.species_index_map = None       # Object of class "SpeciesIndexMap"


        if reaction_simulator is not None:
            assert type(reaction_simulator) is ReactionSimulator, \
                "BioSim1D() constructor: the argument `reaction_simulator`, if passed, " \
                "must be an object of type 'ReactionSimulator'"
            assert reaction_registry is None, \
                "BioSim1D() constructor: if the argument `reaction_simulator` is passed, then `reaction_registry` cannot be included"
            assert species_registry is None, \
                "BioSim1D() constructor: if the argument `reaction_simulator` is passed, then `species_registry` cannot be included"

            self.reaction_simulator = reaction_simulator
            self.reaction_registry = reaction_simulator.get_reactions()
            species_registry = reaction_simulator.get_species_registry()
            self.species_index_map = reaction_simulator.species_index_map


        if reaction_registry is not None:
            assert type(reaction_registry) is ReactionRegistry, \
                "BioSim1D() constructor: the argument `reaction_registry`, if passed, " \
                "must be an object of type 'ReactionRegistry'"
            assert species_registry is None, \
                "BioSim1D() constructor: if the argument `reaction_registry` is passed, then `species_registry` cannot be included"

            self.reaction_registry = reaction_registry
            species_registry = reaction_registry.get_species_registry()


        if species_registry is not None:
            assert type(species_registry) is SpeciesRegistry, \
                "BioSim1D() constructor: the argument `species_registry`, if passed, " \
                "must be an object of type 'SpeciesRegistry'"


        super().__init__(n_bins,
                         species_registry=species_registry,
                         species_index_map=self.species_index_map)     # Invoke the constructor of its parent class


        if self.reaction_simulator is None:
            # TODO: for now just 1 object is instantiated;
            #       in the future, it might be 1 per bin cluster
            self.reaction_simulator = ReactionSimulator(species_registry=species_registry,
                                                        reaction_registry=self.reaction_registry,
                                                        species_index_map=self.species_index_map)   # Some of the args might be None
            self.reaction_registry = self.reaction_simulator.reaction_registry


        self.diff_obj = Diffusion1D(n_bins=self.n_bins, membranes=self.membranes_obj)

        self.delta_diffusion = None # Buffer for the concentration changes from diffusion step (n_species x n_bins)
        self.delta_reactions = None # Buffer for the concentration changes from reactions step (n_species x n_bins)

        self.sealed = True                  # If True, no exchange with the outside;
                                            #   if False (NOT currently supported), immersed in a "bath"

        # Only applicable if "sealed" is False:
        self.bath_concentrations = None      # A NumPy array for each species
        self.container_diffusion = None      # A NumPy array for each species: diffusion rate in/out of the container

        self.time_step_threshold = 0.33333  # This is used to set an Upper Bound on the single time steps
                                            #   in the diffusion process.
                                            #   See explanation in file overly_large_single_timesteps.py

        self.debug = False






    #####################################################################################################

    '''                                    ~   ________REACTIONS________   ~                                           '''

    def ________REACTIONS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def get_reactions(self):
        """
        Return all the associated reactions

        :return:    Object ot type "Reactions" (with data about all the reactions)
        """
        return self.reaction_registry



    def get_reaction_simulator(self, bin_address=0):
        """
        Return the object that manages the reactions.
        Note that for now just 1 object is present;
        in the future, it might be 1 per bin (or per bin cluster)

        :param bin_address: CURRENTLY NOT USED
        :return:            Object ot type "ReactionSimulator"
        """
        return self.reaction_simulator



    def reaction_in_equilibrium(self, bin_address: int, rxn_index :int, tolerance=1, explain=True) -> bool:
        """
        Ascertain whether the given system concentrations are in equilibrium at the given bin,
        for the specified reactions (by default, check all reactions)

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :param rxn_index:   The integer index (0-based) to identify the reaction of interest;
                                if None, then check all the reactions
        :param tolerance:   Allowable relative tolerance, as a PERCENTAGE,
                                to establish satisfactory match with expected values
        :param explain:     If True, print out details about the analysis,
                                incl. the formula(s) being used to check the equilibrium
                                EXAMPLES:   "([C][D]) / ([A][B])"
                                            "[B] / [A]^2"

        :return:            Return True if ALL the reactions are close enough to an equilibrium,
                                as allowed by the requested tolerance;
                                otherwise, return a dict of the form {False: [list of reaction indexes]}
                                for all the reactions that failed the criterion
                                EXAMPLE:  {False: [3, 6]}
        """
        #TODO: put together a version for 2D
        return self.get_reaction_simulator().is_in_equilibrium(conc=self.bin_snapshot(bin_address),
                                                               rxn_index=rxn_index, tolerance=tolerance, explain=explain)





    #####################################################################################################

    '''                                    ~   UTILITIES   ~                                          '''

    def ________UTILITIES________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    def _reset_system(self) -> None:
        """
        WARNING - THIS IS VERY PARTIAL.  EXPERIMENTAL, under development!

        :return:    None
        """
        # TODO: expand, or drop (not sure if really needed anymore)
        self.system_state= None
        self.system_earlier = None
        self.species_registry = None
        self.reaction_simulator = None
        self.saved_values = None
        self.conc_history = None

        self.n_bins = 0
        self.system_length = None
        self.global_Dx = 1
        self.system_time = 0

        self.delta_reactions = None






    #####################################################################################################

    '''                                    ~   MEMBRANES   ~                                           '''

    def ________MEMBRANES________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################

    def membranes(self):
        return self.membranes_obj


    def uses_membranes(self) -> bool:
        raise Exception("***** OBSOLETED function: use  .membranes().uses_membranes() instead")
        #return self.membranes.uses_membranes()


    def set_membranes(self, membranes: List) -> None:
        raise Exception("***** OBSOLETED function: use  .membranes().set_membranes() instead")
        #return self.membranes.set_membranes(membranes)


    def change_permeability(self, chem_label :str, permeability :float) -> None:
        raise Exception("***** OBSOLETED function: use  .membranes().change_permeability() instead")
        #return self.membranes.change_permeability(chem_label=chem_label, permeability=permeability)


    def set_permeability(self, permeability :dict) -> None:
        raise Exception("***** OBSOLETED function: use  .membranes().set_permeability() instead")
        #return self.membranes.set_permeability(permeability)





    #####################################################################################################

    '''                                    ~   SIMULATIONS   ~                                           '''

    def ________SIMULATIONS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def diffuse(self, total_duration=None, time_step=None, n_steps=None, fraction_max_step=None, delta_x=1,
                algorithm=None, show_status=False) -> dict:
        """
        Uniform-step diffusion, with up to 2 out of 3 criteria specified:

            1) until reaching, or just exceeding, the desired time duration
            2) using the given time step OR fraction_max_step
            3) making use of the specified number of steps

        If only the `total_duration` is specified, then a default is used for the step sizes

        :param total_duration:  [OPTIONAL] The overall time advance (i.e. time_step * n_steps)
        :param time_step:       [OPTIONAL] The size of each constant time step
        :param fraction_max_step: [OPTIONAL] The fraction (> 0 and <= 1) of what is regarded as the max allowed step,
                                    based on stability considerations for the diffusion of the chemical with the
                                    largest diffusion rate
        :param n_steps:         [OPTIONAL] The desired number of constant steps
        :param delta_x:         [OPTIONAL] Distance between consecutive bins (the spatial dimension of each bin)
        :param algorithm:       [OPTIONAL] String indicating the desired method to use to solve the diffusion equation.
                                    Currently available options: "5_1_explicit";
                                    if not specified, the default method diffuse_step_single_species() is used
        :param show_status:     If True, the return value gets printed
                                    (note: in Jupyterlab, it gets automatically shown, if run as the last statement)

        :return:                A dictionary with data about the status of the operation
                                    "steps":        the number of steps that were run
                                    "system time":  the system time at the end of the operation
                                    "time_step":    the size of each time step
        """
        # TODO: maybe add an option `to_equilibrium` that continues execution until equilibrium (or a max # of steps)
        #       for each section between membranes

        # Assign a default for fraction_max_step
        # in cases when no other step information was provided
        if n_steps is None and time_step is None and fraction_max_step is None:
            fraction_max_step = 0.5    # THE DEFAULT being used in case of minimal guidelines from the user


        if fraction_max_step is not None:
            # First validate, and then determine the corresponding time step
            assert time_step is None, \
                "diffuse(): cannot specify both arguments `time_step` and `fraction_max_step`"
            assert 0 < fraction_max_step <= 1, \
                 "diffuse(): arguments `fraction_max_step` must be > 0 and <= 1"
            max_diff_rate = self.species_registry.max_value(field="diffusion_rate")     # The largest diffusion rate is the one
                                                                        # setting the upper bound on max time steps

            time_step = fraction_max_step * self.diff_obj.max_time_step(diff_rate=max_diff_rate, delta_x=delta_x)


        time_step, n_steps = self.reaction_simulator.specify_steps(duration=total_duration,
                                                                   initial_step=time_step,
                                                                   n_steps=n_steps)
        for i in range(n_steps):
            if self.debug:
                if (i < 2) or (i >= n_steps-2):
                    print(f"    Performing diffusion step {i} ...")
                elif i == 2:
                    print("    ...")

            self.diffuse_step(time_step, delta_x=delta_x, algorithm=algorithm)
            self.system_state+= self.delta_diffusion     # Matrix operation to update all the concentrations
            self.system_time += time_step
            self.capture_snapshot(step_count=i)     # Save historical values (if enabled)

        if self.debug:
            print(f"\nSystem after Delta time {total_duration}, at end of {n_steps} steps of size {time_step:.5g}:")
            self.describe_state(concise=True)
            print()

        status = {"steps": n_steps, "system time": f"{self.system_time:,.5g}", "time_step": time_step}

        if show_status:
            print(status)

        return status



    def diffuse_step(self, time_step :float, delta_x=1, algorithm=None) -> None:
        """
        Diffuse all the chemical species for the given time step, across all bins;
        clear the self.delta_diffusion array, and then re-compute it from all the species.

        IMPORTANT: the actual system concentrations are NOT changed.

        :param time_step:   Time step over which to carry out the diffusion
                            If too large - as determined by the method is_excessive() - an Exception will be raised
        :param delta_x:     Spatial distance between consecutive bins
        :param algorithm:   [OPTIONAL] String indicating the desired method to use to solve the diffusion equation.
                                Currently available option: "5_1_explicit";
                                if not specified, the default method diffuse_step_single_species() is used
        :return:            None (the array in the class variable "delta_diffusion" gets set)
        """
        # TODO: parallelize the independent computations for each chemical

        assert self.system_state is not None, \
            "diffuse_step(): Must first initialize the system"

        assert not self.species_registry.has_missing_values(field="diffusion_rate"), \
            "diffuse_step(): Must first set the diffusion rates"

        assert self.sealed == True, \
            "BioSim1D.diffuse_step_single_species(): For now, there's no provision for exchange with the outside.  " \
            "Only sealed systems are supported"


        # 2-D array of incremental concentration changes at every bin, for each chemical species
        self.delta_diffusion = np.zeros((self.n_species, self.n_bins), dtype=float)

        if self.n_bins == 1:
            return                  # There's nothing to do in the case of just 1 bin!
                                    # We'll use the all zeros in the just-initialized  self.delta_diffusion


        #diff_obj = Diffusion1D(n_bins=self.n_bins, membranes=self.membranes_obj)    # maybe move to the invoking function;
                                                                                     #       maybe turn into object variable
        diff_obj = self.diff_obj


        # Loop over all the chemical species in the system
        for chem_index in range(self.n_species):
            species_id = self.species_index_map.species_at(chem_index)
            diff = self.species_registry.get_value(species_id=species_id, field="diffusion_rate")     # The diffusion rate of this chemical
            chem_label = self.species_index_map.species_at(chem_index)
            permeability = self.membranes_obj.permeability.get(chem_label)
            # TODO: maybe skip any species that have exactly zero as diffusion/permeability (species that
            #       in a simplified model we don't want to bother with)

            # Compute the "increment vector", a 1-D Numpy array with the CHANGE in concentrations for the given chemical species across all bins
            if algorithm is None:
                increment_vector = diff_obj.diffuse_step_3_1_stencil(time_step=time_step, diff=diff,
                                                                     permeability=permeability, delta_x=delta_x,
                                                                     conc_array=self.system_snapshot_arr(chem_index=chem_index))
            elif algorithm == "5_1_explicit":
                increment_vector = diff_obj.diffuse_step_5_1_stencil(time_step=time_step, diff=diff,
                                                                     delta_x=delta_x,
                                                                     conc_array=self.system_snapshot_arr(chem_index=chem_index))
            else:
                raise Exception(f"diffuse_step(): unknown method: `{algorithm}`")

            #print("Increment vector is: ", increment_vector)

            # For each bin, update the concentrations from the buffered increments
            self.delta_diffusion[chem_index] = increment_vector      # Vector operation to a row of the matrix delta_diffusion



    def react(self, total_duration=None, time_step=None, n_steps=None, silent=False) -> None:
        """
        Update the system concentrations as a result of all the reactions in all bins - taking
        the presence of membranes into account, if applicable.

        CAUTION : NO diffusion is performed. Use this function
                  only if you intend to do reactions without diffusion!

        The duration and granularity of the reactions is specified with 2 out of the 3 parameters:
            total_duration, time_step, n_steps

        For each bin, or each membrane-separated side of bin, (or combined group of bins - not currently implemented),
        process all the reactions in it - based on
        the INITIAL concentrations (prior to this reaction step),
        which are used as the basis for all the reactions.

        Optionally, save some data from the individual reaction steps

        :param total_duration:  The overall time advance (i.e. time_step * n_steps)
        :param time_step:       The size of each time step
        :param n_steps:         The desired number of steps
        :param silent:
        :return:                None
        """
        #TODO: TODO: in case of any Exception, the state of the system is still valid, as of the time before this call

        time_step, n_steps = self.reaction_simulator.specify_steps(duration=total_duration,
                                                                   initial_step=time_step,
                                                                   n_steps=n_steps)


        for i in range(n_steps):
            self.reaction_step(time_step)        # TODO: catch Exceptions in this step; in case of failure, repeat with a smaller time_step
            # Update the state of the system
            self.system_state+= self.delta_reactions           # Matrix operation to update all the concentrations

            self.system_time += time_step

            self.capture_snapshot(step_count=i+1)       # Save historical values (if enabled)
                                                        # It's i+1 because we save the conc. values at the END of the step

        if not silent:
            # Print out a summary, at the termination of the run
            print(f"System Time is now: {self.system_time:,.5g}")



    def reaction_step(self, delta_time :float) -> None:
        """
        Compute and store the incremental concentration changes in all bins,
        from all reactions,
        for a single time step of duration `delta_time`.

        The incremental concentration changes are stored in the class variable
        "delta_reactions", which contains a Numpy array that gets cleared and set.

        IMPORTANT: the actual system concentrations are NOT changed.

        For each bin, process all the reactions in it - based on
        the INITIAL concentrations (prior to this reaction step),
        which are used as the basis for all the reactions.

        TODO: parallelize the computation over the separate bins
        TODO: explore looping over reactions first, and then over bins

        :param delta_time:  The time duration of the reaction step - assumed to be small enough that the
                            concentration won't vary significantly during this span
        :return:            None (note: the class variable "delta_reactions" gets updated)
        """
        assert self.reaction_simulator is not None, \
            "reaction_step(): must first set the 'ReactionSimulator' object"

        self.delta_reactions = np.zeros((self.n_species, self.n_bins), dtype=float)

        # For each bin
        for bin_n in range(self.n_bins):     # Bin number, ranging from 0 to max_bin_number, inclusive
            if self.debug:
                print(f"BioSim1D.reaction_step(): processing the all the reactions in bin number {bin_n}")

            # Obtain the Delta-concentration for each species, for this bin
            conc_array = self.bin_snapshot_array(bin_address=bin_n)
            if self.debug:
                print(f"  * conc_array in bin {bin_n}: ", conc_array)
                #print("MAPPING 2: ", self.reaction_simulator.species_index_map.index_to_species)

            # Obtain the Delta-conc for each species, for the reactions in bin number bin_n (a NumPy array)
            # A fixed time step is being used for now
            increment_vector = \
                self.reaction_simulator.reaction_step_common_fixed_step(delta_time=delta_time,
                                                                        conc_array=conc_array)

            # Replace the "bin_n"-th column of the self.delta_reactions matrix with the contents of the vector increment_vector
            self.delta_reactions[:, bin_n] = np.array([increment_vector])
            #print(self.delta_reactions)



    def react_diffuse(self, total_duration=None, time_step=None, n_steps=None, fraction_max_step=None, delta_x = 1,
                      show_status=False) -> dict:
        """
         Uniform-step reaction-diffusion, with up to 2 out of 3 criteria specified:

            1) until reaching, or just exceeding, the desired time duration
            2) using the given time step OR fraction_max_step
            3) making use of the specified number of steps

        If only the `total_duration` is specified, then a default is used for the step sizes

        :param total_duration:
                The overall time advance (i.e. time_step * n_steps)
        :param time_step:
                The size of each fixed time step
        :param fraction_max_step:
                Alternate way to specify the `time_step`, by means of a fraction (> 0 and <= 1)
                of what is determined as the max allowed step,
                based on stability considerations for the diffusion of the species with the
                largest diffusion rate
        :param n_steps:
                The desired number of constant steps
        :param delta_x:
                Distance between consecutive bins  (the spatial dimension of each bin)
        :param show_status:
                If True, the return value gets printed
                (note: in Jupyterlab, it gets automatically shown, if run as the last statement)

        :return:                A dictionary with data about the status of the operation
        """
        # Assign a default for fraction_max_step (based on diffusion considerations)
        # in cases when no other step information was provided
        if (n_steps is None) and (time_step is None) and (fraction_max_step is None):
            fraction_max_step = 0.5    # THE DEFAULT being used in case of minimal guidelines from the user


        if fraction_max_step is not None:
            # First validate, and then determine the corresponding time step
            assert time_step is None, \
                "react_diffuse(): cannot specify both arguments `time_step` and `fraction_max_step`"
            assert 0 < fraction_max_step <= 1, \
                 "react_diffuse(): arguments `fraction_max_step` must be > 0 and <= 1"
            max_diff_rate = self.species_registry.max_value(field="diffusion_rate")     # The largest diffusion rate is the one
                                                                                    # setting the upper bound on max time steps

            time_step = fraction_max_step * self.diff_obj.max_time_step(diff_rate=max_diff_rate, delta_x=delta_x)


        time_step, n_steps = self.reaction_simulator.specify_steps(duration=total_duration,
                                                                   initial_step=time_step,
                                                                   n_steps=n_steps)

        for i in range(n_steps):
            # TODO: split off the diffusion step and the reaction steps to different computing cores
            #print("--- Starting react/diffuse step ", i, " with time_step: ", time_step)
            #print("MAPPING 1: ", self.reaction_simulator.species_index_map.index_to_species)
            self.reaction_step(time_step)        # TODO: catch Exceptions in this step; in case of failure, repeat with a smaller `time_step`
            self.diffuse_step(time_step, delta_x=delta_x)
            # Merge into the concentrations of the various bins/chemical species pairs,
            # the increments concentrations computed separately by the reaction and the diffusion steps
            self.system_state+= self.delta_reactions    # Matrix operation to update all the concentrations
                                                        #   from the reactions
            self.system_state+= self.delta_diffusion    # Matrix operation to update all the concentrations
                                                        #   from the diffusion
            self.system_time += time_step

            self.capture_snapshot(step_count=i)         # Save historical values (if enabled)

        status = {"steps": n_steps, "system time": f"{self.system_time:,.5g}", "time_step": time_step}

        if show_status:
            print(status)

        return status




    #####################################################################################################

    '''                                    ~   FOURIER ANALYSIS    ~                                           '''

    def ________FOURIER_ANALYSIS________(DIVIDER):
        pass        # Used to get a better structure view in IDEs
    #####################################################################################################


    def frequency_analysis(self, chem_label: str, threshold = 0.001, n_largest = None) -> pd.DataFrame:
        """
        Return the individual frequencies, and their relative amplitudes,
        in the concentration values of the specified chemical species.
        A Discrete Fourier Transform is used for the computation.

        :param chem_label:  The label of the chemical whose concentration we want to analyze
        :param threshold:   Minimum amplitudes of the frequency components to be considered non-zero
                                (NOTE: these are the raw values returned by the DFT - not the normalized ones.)
        :param n_largest:   If specified, only the rows with the given number of largest amplitudes gets returned
                                (if there are fewer rows to start with, they all get returned)

        :return:            A Pandas dataframe with 2 columns, "Frequency" and "Relative Amplitude";
                                amplitudes are relative the the smallest nonzero frequency (which is taken to be 1.0)
                                EXAMPLE:
                                               Frequency  Relative Amplitude
                                            0        0.0                 3.0
                                            1        2.0                 1.0
                                            2        4.0                 0.5
                                            3        8.0                 0.2
        """

        conc_samples = self.lookup_species(chem_label=chem_label)

        #import plotly.express as px
        #fig = px.line(y=conc_samples)
        #fig.show()

        # Perform a DFT, to extract the frequency components
        # The size of the computed arrays xf and yf is  (self.n_bins/2 + 1) if self.n_bins is even
        # or (self.n_bins + 1) /2 if self.n_bins is odd
        xf = rfftfreq(self.n_bins, 1 / self.n_bins)
        yf = rfft(conc_samples)
        magnitude_yf = np.abs(yf)   # The magnitudes of the complex numbers in yf

        #print(xf)
        #print(magnitude_yf)

        #print("Size of returned array: ", len(xf))

        #fig = px.line(x=xf, y=magnitude_yf)
        #fig.show()

        above_threshold = magnitude_yf > threshold  # Numpy array of booleans,
        # indicating the positions in magnitude_yf array
        # where the value exceeds the given threshold
        #print(above_threshold)

        amps = magnitude_yf[above_threshold]        # Above-threshold amplitudes
        freqs = xf[above_threshold]                 # Frequencies corresponding to above-threshold amplitudes

        #print(freqs)
        #print(amps)

        if np.allclose(freqs[0], 0.):
            # If there's a "DC bias" (zero-frequency component)
            amps[0] /= 2.   # Amplitudes of the DC components show up differently;
            # see https://www.sjsu.edu/people/burford.furman/docs/me120/FFT_tutorial_NI.pdf
            baseline_amp = amps[1]  # Use the first non-zero frequency as the baseline value
        else:
            baseline_amp = amps[0]  # Use the first non-zero frequency as the baseline value

        scaled_amps = amps / baseline_amp   # Amplitudes scaled by the amplitude
        #   of the first non-zero frequency

        # Assemble and return as a Pandas dataframe the frequencies with amplitudes above the threshold,
        #   together with their relative amplitudes
        df = pd.DataFrame()
        df['Frequency'] = freqs
        df['Relative Amplitude'] = scaled_amps

        if (n_largest is not None) and (n_largest < len(df)):
            return df.nlargest(n=n_largest, columns="Relative Amplitude")

        return df






##########################################################################################
##########################################################################################

class Membranes1D():
    """
    This class supports the foundational class System1D, to provide modeling of membranes (barriers)

    * Membranes exist at the boundary between System bins

    * Only CLOSED membranes are modeled.
        In 1D, that's not particularly well-defined,
        but we'll consider a PAIR of membranes (with no other membrane between them)
        to constitute a "closed membrane" for our purposes.

    * Conceptually, a close membrane ("compartment") is a list of "sides".
        Those "sides" collectively encompass a portion of the System space,
        and trace the boundary of the closed membrane ("compartment")

    * "Sides":
        In 1D, the "sides" are points; in 2D, they are adjacent segments, and in 3D, rectangles.

        In 2D and 3D, the "sides" cannot lie diagonally (slanted) across the System space; they all must follow
        the directions of the axes (grid) of the System.

        The "sides" cannot intersect, or even touch, with any other "side"
        of the same membrane or of any other membrane.

    * Implementation:
        In 1D, a membrane "side" is a list of exactly 2 points.
        Each point is identified by the coordinate of bin immediately to the RIGHT of it
        (or, if at the rightmost edge of the System, by the next integer of the coordinate of the bin to its left.)
        So, the "side" of a membrane at the leftmost position in the system will have the value 0.
        All integers must be between 0 and the total number of bins, both inclusive.

        In 2D, a membrane "side" is a segment, and a membrane is a closed polygon.
        Each point of the polygon is identified by the coordinates
        of the bin immediately to its RIGHT and ABOVE (in xy-coordinates).
        So, a point at the leftmost/bottom position in the system will have the value (0,0)

        In 3D, a membrane "side" is a rectangle, defined by 4 consecutive points.
        Each point is identified by the coordinates of bin immediately past it (in xyz-coordinates)
    """


    def __init__(self, n_bins :int):
        """

        :param n_bins:  The number of compartments (bins) used to model our 1D system
        """
        assert type(n_bins) == int, \
            "Membranes1D instantiation: argument `n_bins` must be an integer"

        assert n_bins >= 1, \
            "Membranes1D instantiation: argument `n_bins` must be equal to, or larger than, 1"

        self.membrane_list = [] # List of (closed) membranes in the system.
                                # A closed membrane in 1D consists of exactly 2 "sides"
                                # In 1D, a membrane "side" is a point,
                                #   identified by the index of the bin to their RIGHT side ("index after").
                                # EXAMPLE:  [
                                #               [0, 8] ,    # <-- Closed Membrane ("compartment") 0
                                #               [17, 31]    # <-- Closed Membrane ("compartment") 1
                                #           ]
                                # The position of the elements in the outer list is their "membrane ID"
                                # Note: in 1D, all integers in the flattened array are required
                                #       to be in sorted increasing order, with no repeats nor overlaps!
                                # OLD format, being phased out:  [ (0, 8) , (17, 31) ]   TODO: old format, to update
                                # All integers must be between 0 and self.n_bins, both inclusive

        self.permeability = {}  # Dict mapping chemical labels to permeability.
                                # If not listed, taken to be zero (unable to diffuse across membranes)
                                # For now, permeability is the same for all membranes
                                #   (i.e. a function of only the chemicals)

        self.n_bins = n_bins




    def uses_membranes(self) -> bool:
        """
        Return True if membranes are part of the system

        :return:    True if any membrane was created in the system; False otherwise
        """
        return self.membrane_list != []



    def set_membranes(self, membranes: List) -> None:
        """
        Define the position of all membranes in the system.

        IMPORTANT: any previously-set membrane information is lost.

        :param membranes:       List of pairs of bin coordinates.  Use an empty list to clear all membranes.
                                    All integer values must be between 0 and self.n_bins, both inclusive,
                                    and be sorted in increasing order order.
                                    Membrane positions are identified by the index of the bin to their RIGHT side.
                                    Membranes cannot intersect, nor touch!
                                    EXAMPLE: if the system contains bins 0 thru 30 (i.e 31 bins),
                                             then a possible list of membranes is  [ (0, 8) , (17, 31) ]
        :return:                None
        """
        assert type(membranes) == list, "set_membranes(): argument `membranes` must be a list"

        if len(membranes) == 0:
            self.membrane_list = []
            return

        # Validate the user data for each membrane pair
        prev_right = -1
        for i, m in enumerate(membranes):
            # Verify that each element in the list is a pair of values
            assert type(m) == tuple, \
                f"set_membranes(): argument `membranes` must be a list of PAIRS of values. `{m}` is not a pair"
            assert len(m) == 2, \
                f"set_membranes(): argument `membranes` must be a list of PAIRS of values. `{m}` contains {len(m)} values"

            # The following part is specific to 1D
            left, right = m
            assert type(left) == int, \
                f"set_membranes(): argument `membranes` must be a list of pairs of integers.  `{left}` is of type {type(left)}"
            assert type(right) == int, \
                f"set_membranes(): argument `membranes` must be a list of pairs of integers.  `{right}` is of type {type(right)}"
            assert left != right, \
                f"set_membranes(): the integers in each pair in the argument `membranes` cannot have the same value ({left})"
            assert left < right, \
                f"set_membranes(): the integers in each pair in the argument `membranes` must be in sorted order. `{m}` is not in sorted order"
            assert (left >= 0) and (left < self.n_bins), \
                f"set_membranes(): the left side of the membrane must be an integer between 0 and {self.n_bins - 1}, inclusive. The given value was {left}"
            assert (right <= self.n_bins), \
                f"set_membranes(): the right side of the membrane must be an integer between 1 and {self.n_bins}, inclusive. The given value was {right}"

            if i > 0:
                assert left > prev_right, \
                    f"set_membranes(): membrane endpoint coordinates must be in sorted order, and membranes cannot overlap nor touch. " \
                    f"The left endpoint in {m} should be > {prev_right}"

            prev_right = right
        # END for

        self.membrane_list = membranes



    def show_permeability(self) -> dict:
        """

        :return:    Dict mapping chemical labels to permeability
                    If not listed, taken to be zero (unable to diffuse across membranes)
        """
        return self.permeability



    def set_permeability(self, permeability :dict) -> None:
        """
        Set the permeability of all membranes for various chemicals.
        For now, permeability is the same for all membranes,
        i.e. a function of only the chemicals.

        :param permeability:    Dictionary mapping chemical labels
                                    to the membranes' permeability to them (in passive transport)
        :return:                None
        """
        assert type(permeability) == dict, \
            "set_permeability(): argument `permeability` must be a dictionary"
        self.permeability = permeability



    def change_permeability(self, chem_label :str, permeability :float) -> None:
        """
        Use the specified value to set the permeability of all the membranes
        to given chemical

        :param chem_label:  A string to identify the chemical of interest
        :param permeability:The permeability of all membranes to that chemical
        :return:            None
        """
        assert permeability >= 0, \
            "change_permeability(): argument `permeability` must be a non-negative value"
        self.permeability[chem_label] = permeability



    def _flattened_membranes_list(self) -> [int]:
        """
        Return a flattened version of the membrane data structure

        :return: A (possibly empty) sorted list of integers
        """
        if self.membrane_list == []:
            return []

        flattened_list = [item for pair in self.membrane_list
                          for item in pair]
        return flattened_list



    def membrane_on_left(self, bin_address :int) -> bool:
        """
        Return True if there's a membrane to the immediate left of the given bin (specified by its index)

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :return:
        """
        if self.membrane_list == []:
            return False

        for (left, right) in self.membrane_list:
            if (left == bin_address) or (right == bin_address):
                return True

        return False


    def membrane_on_right(self, bin_address :int) -> bool:
        """
        Return True if there's a membrane to the immediate right of the given bin (specified by its index)

        :param bin_address: A zero-based integer identifying the bin of interest in the 1D system
        :return:
        """
        if self.membrane_list == []:
            return False

        for (left, right) in self.membrane_list:
            if (left == bin_address + 1) or (right == bin_address + 1):
                return True

        return False



    def get_compartment(self, compartment_id :int) -> [int, int]:
        """
        Note that compartment numbering starts at zero

        :param compartment_id:  An integer >= 0
        :return:                A list with 2 bin addresses: the left and right sides of the requested compartment
        """
        # TODO: add validation and pytest
        return self.membrane_list[compartment_id]






############################################################################################
############################################################################################

class Diffusion1D:
    """
    Module to model diffusion in 1D systems, with or without membranes.

    NOT meant for the end user!
    """

    def __init__(self, n_bins :int, membranes=None):
        """

        :param n_bins:      Total number of bins in the system
        :param membranes:   [OPTIONAL] Object of class "Membranes1D"
        """

        self.n_bins = n_bins

        self.time_step_threshold = 0.33333  # This is used to set an Upper Bound on the single time steps
                                            #   in the diffusion process.
                                            #   See explanation in file overly_large_single_timesteps.py
                                            #   This value is a bit stricter than what's given
                                            #   by the "Von Neumann stability analysis"
                                            #   https://www.youtube.com/watch?v=QUiUGNwNNmo)

        self.membranes = membranes      # Object of class "Membranes1D"




    def is_excessive(self, time_step :float, diff_rate :float, delta_x :float) -> bool:
        """
        Use a loose heuristic to determine if the requested time step is too long,
        given the diffusion rate and delta_x.
        This is also based on the "Von Neumann stability analysis"
        (an explanation can be found at: https://www.youtube.com/watch?v=QUiUGNwNNmo)

        :param time_step:   Duration of the time interval being TENTATIVELY used in the simulation step
        :param diff_rate:   The diffusion rate of the chemical under consideration
        :param delta_x:     The spatial dimension of the bin
        :return:            True if the time step is deemed excessive
                                based the heuristic implemented by the function max_time_step();
                                False otherwise
        """
        if time_step > self.max_time_step(diff_rate, delta_x):
            return True
        else:
            return False



    def max_time_step(self, diff_rate, delta_x) -> float:
        """
        Determine a reasonable upper bound on the time step, for the given diffusion rate and delta_x
        This is also based on the "Von Neumann stability analysis"
        (an explanation can be found at: https://www.youtube.com/watch?v=QUiUGNwNNmo)

        This heuristic does NOT take into account the variability of the concentrations across bins
        (such as the magnitude of the 2nd spatial derivative of the concentrations)

        Note: different chemicals with varied diffusion rates will have different max time steps;
              larger diffusion rates call for smaller max steps

        :param diff_rate:   The diffusion rate of the chemical under consideration
        :param delta_x:     The spatial dimension of the bin
        :return:            A relatively safe max length for a single time step of the simulation,
                                to try to steer clear of instabilities
        """
        if np.allclose(diff_rate, 0):
            return 1000000000       # A very large value representing no maximum

        return delta_x**2 * self.time_step_threshold/diff_rate



    def diffuse_step_3_1_stencil(self, time_step :float, diff :float, conc_array :np.ndarray,
                                 permeability=None, delta_x=1) -> np.ndarray:
        """
        Note: this is one of alternative methods to do this computation.

        Diffuse the specified chemical species, for the given small time step, across all bins,
        and set the argument `increment_vector`, containing 1-D array of the changes in concentration ("Delta concentration")
        for the given species across all bins.

        IMPORTANT: the actual system concentrations are NOT changed.

        We're assuming an isolated environment, with nothing diffusing thru the outer "system walls"

        This approach is based on a "3+1 stencil", aka "Explicit Forward-Time Centered Space".
        EXPLANATION:  https://life123.science/diffusion

        Note: the system must contain at least 2 bins, or an error will result.

        :param time_step:   Delta time over which to carry out this single diffusion step;
                                if too large, an Exception will be raised.
        :param diff:        Diffusion rate of the chemical of interest
        :param permeability:Permeability of the chemical of interest
        :param conc_array:  1D Numpy array of concentrations in the bins, for the species of interest
        :param delta_x:     Spatial distance between consecutive bins

        :return:            The "increment vector", a 1-D Numpy array with the CHANGE in concentrations
                            across all bins, caused by the diffusion step
        """
        #print(f"Diffusing species # {species_index}")

        assert not self.is_excessive(time_step, diff, delta_x), \
            f"diffuse_step_single_species(): Excessive large time_step ({time_step}). " \
            f"Should be < {self.max_time_step(diff, delta_x)}"

        # A 1-D Numpy array with the CHANGE in concentrations for the given species across all bins
        increment_vector = np.zeros(self.n_bins, dtype=float)   # One element per bin;
                                                                # all the various delta concentrations will go here

        max_bin_number = self.n_bins - 1    # Bin numbers range from 0 to max_bin_number, inclusive


        # We're using the term "Corrected Diffusion" (NOT a standard term) for the quantity:
        #   diffusion * time_step / (delta_x**2)
        corrected_diff = diff * time_step
        if delta_x != 1:
            corrected_diff /= (delta_x**2)


        # We're using the term "Corrected Permeability" (NOT a standard term) for the quantity:
        #   permeability * time_step / delta_x       [note there's no squaring in the delta_x for permeability]
        if permeability is None:
            corrected_perm = 0                  # Impermeable membrane
        else:
            corrected_perm = permeability * time_step
            if delta_x != 1:
                corrected_perm /= delta_x       # TODO: to further scrutinize



        # LOOP OVER ALL THE BINS IN THE SYSTEM
        # Carry out a 1-D convolution operation, with a tile of size 3 (or 2 if only 2 bins)

        # For starters, process the LEFTMOST bin
        current_conc = conc_array[0]
        C_right = conc_array[1]       # There's no C_left

        if self.membranes and self.membranes.membrane_on_right(0):
            delta_conc = corrected_perm * (C_right - current_conc)
        else:
            delta_conc = corrected_diff * (C_right - current_conc)

        increment_vector[0] = delta_conc


        # Now process all the non-edge bins
        for i in range(1, max_bin_number):    # Bin number, ranging from 0 to max_bin_number, inclusive
            #print(f"Processing bin number {i}")
            current_conc = conc_array[i]   # Concentration in the center of the convolution tile
            C_left = conc_array[i - 1]
            C_right = conc_array[i + 1]

            # Contribution (possibly negative) coming in from the bin to its left
            if self.membranes and self.membranes.membrane_on_left(i):
                delta_conc = corrected_perm * (C_left  - current_conc)
            else:
                delta_conc = corrected_diff * (C_left  - current_conc)

            # Contribution (possibly negative) coming in from the bin to its right
            if self.membranes and self.membranes.membrane_on_right(i):
                delta_conc += corrected_perm * (C_right - current_conc)
            else:
                delta_conc += corrected_diff * (C_right - current_conc)

            '''
            # TODO: if no membrane on either side (typical scenario), just do 1 multiplication:
                delta_conc = corrected_diff * \
                                (C_left  - current_conc
                               + C_right - current_conc)
            '''
            #print(f"i: {i}, delta_conc: {delta_conc}")
            increment_vector[i] = delta_conc


        # Finally, process the RIGHTMOST bin
        current_conc = conc_array[max_bin_number]
        C_left = conc_array[max_bin_number-1]           # There's no C_right

        if self.membranes and self.membranes.membrane_on_left(max_bin_number):
            delta_conc = corrected_perm * (C_left - current_conc)
        else:
            delta_conc = corrected_diff * (C_left - current_conc)


        increment_vector[max_bin_number] = delta_conc

        return  increment_vector



    def diffuse_step_5_1_stencil(self, time_step: float, diff :float,
                                conc_array, delta_x=1) -> np.ndarray:
        """
        Note: this is one of alternative methods to do this computation.

        Similar to diffuse_step_single_species(), but using a "5+1 stencil";
        i.e. spatial derivatives are turned into finite elements using 5 adjacent bins instead of 3.

        For more info, see diffuse_step_single_species()

        IMPORTANT: the actual system concentrations are NOT changed.

        :param time_step:   Delta time over which to carry out this single diffusion step;
                                if too large, an Exception will be raised.
        :param diff:        Diffusion rate of the chemical of interest
        :param conc_array:  1D Numpy array of concentrations in the bins, for the species of interest
        :param delta_x:     Spatial distance between consecutive bins

        :return:            The "increment vector", a 1-D Numpy array with the CHANGE in concentrations
                            across all bins, caused by the diffusion step
        """

        assert self.n_bins >= 5, \
            f"For very small number of bins ({self.n_bins}), use a method other than '5_1_explicit'"

        if self.membranes:
            assert not self.membranes.uses_membranes(), \
                "When membranes are present, use a method other than '5_1_explicit'"


        # TODO: this Upper Bound is based on a *different* method, and should be made specific to this method;
        #       maybe fall back to the Von Neumann criterion
        #assert not self.is_excessive(time_step, diff, delta_x), \
            #f"Excessive large time_fraction. Should be < {self.max_time_step(diff, delta_x)}"


        # A 1-D Numpy array with the CHANGE in concentrations for the given chemical species across all bins
        increment_vector = np.zeros(self.n_bins, dtype=float)   # One element per bin;
                                                                # all the various delta concentrations will go here

        # Carry out a 1-D convolution operation, with a tile of size 5

        max_bin_number = self.n_bins - 1     # Bin numbers range from 0 to max_bin_number, inclusive


        # We're using the term "Corrected Diffusion" (NOT a standard term) for the quantity:
        #   diffusion * time_step / (delta_x**2)
        corrected_diff = diff * time_step
        if delta_x != 1:
            corrected_diff /= (delta_x**2)

        #print("corrected_diff: ", corrected_diff)

        # The coefficients for the "Central Differences" for the spatial 2nd partial derivative,
        #   to "accuracy 4" (using 5 term: 2 left neighbors and 2 right neighbors)
        C2 = -1/12
        C1 = 4/3
        C0 = - 2.5

        leftmost = conc_array[0]
        rightmost = conc_array[max_bin_number]

        for i in range(self.n_bins):    # Bin number, ranging from 0 to max_bin_number, inclusive
            #print(f"Processing bin number {i}")
            C_i = conc_array[i]

            # The boundary conditions, at left and right edges of the system,
            # state that the flux is zero across the boundaries
            # "zero-flux (Neumann) boundary condition"
            if i == 0:                     # Special cases for the first 2 bins
                C_i_minus_2 = leftmost
                C_i_minus_1 = leftmost
            elif i == 1:
                C_i_minus_2 = leftmost
                C_i_minus_1 = conc_array[i - 1]
            else:
                C_i_minus_2 = conc_array[i - 2]
                C_i_minus_1 = conc_array[i - 1]

            if i == max_bin_number:      # Special cases for the last 2 bins
                C_i_plus_1 = rightmost
                C_i_plus_2 = rightmost
            elif i == max_bin_number - 1:
                C_i_plus_1 = conc_array[i + 1]
                C_i_plus_2 = rightmost
            else:
                C_i_plus_1 = conc_array[i + 1]
                C_i_plus_2 = conc_array[i + 2]

            #print("The 5 bins under consideration: ", C_i_minus_2, C_i_minus_1, C_i, C_i_plus_1, C_i_plus_2)
            # Compute the "Central Differences" for the 2nd partial derivative, to "accuracy 4"
            increment_vector[i] = corrected_diff * \
                                      (  C2 * C_i_minus_2
                                       + C1 * C_i_minus_1
                                       + C0 * C_i
                                       + C1 * C_i_plus_1
                                       + C2 * C_i_plus_2)


        return increment_vector
