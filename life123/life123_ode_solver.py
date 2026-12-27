import numpy as np
from typing import Any, Tuple
from dataclasses import dataclass, field
from life123.analytic_reaction_solver import AnalyticReactionSolver
from life123.reaction_registry import ReactionRegistry
from life123.species_index_map import SpeciesIndexMap



class ExcessiveTimeStepHard(Exception):
    """
    Used to raise Exceptions arising from excessively large time steps
    (that lead to negative concentration values, i.e. "HARD" errors)

    The single argument passed in the call to:
        raise ExcessiveTimeStepHard(my_exception_details)

    is made conveniently available as a `details` attribute in the caught Exception:
        except ExcessiveTimeStepHard as ex:
            ex.details      # Contains exactly what you passed in my_exception_details
    """
    def __init__(self, details):
        super().__init__(details)
        self.details = details


class ExcessiveTimeStepSoft(Exception):
    """
    Used to raise Exceptions arising from excessively large time steps
    (that lead to norms regarded as excessive because of user-specified values,
     or to other signs of overshoots, i.e. "SOFT" errors)
    """
    def __init__(self, details):
        super().__init__(details)
        self.details = details


#############################################################################################


@dataclass(slots=True)      # Note: (slots=True) has the effect of prohibiting non-listed fields,
                            #       and of making the class more efficient
class ReactionStep:
    """
    Diagnostic data for the last reaction step.
    Note that if an intended step, in variable-step mode, lead to multiple steps,
    this data gets overwritten at each step
    """
    delta_time : float                          # REQUIRED
                                                # Note: this is the size of the step eventually ACTUALLY taken,
                                                #       not necessarily what first attempted (in the case of variable steps)

    system_rxn_rates: dict[int, float] | None = field(default_factory=dict)
                                        # Reaction rates at the start of the last (current) step, for each of the involved reactions
                                        # Keys are the reaction indexes
                                        # EXAMPLE: {0: 0.42, 1: 6.2, 2: -3.7}


    # All the attributes below are only applicable to variable steps

    norms: dict[str, Any] | None = None         #
                                                # EXAMPLE: {'norm_A': 0.98, 'norm_B': 0.14}
    decision_data: dict[str, Any] | None = None #
                                                # EXAMPLE: {'action': 'stay', 'operation': 'stay',
                                                #           'step_factor': 1,
                                                #           'applicable_norms': 'ALL'}






#############################################################################################


class Life123_ODE_Solver:
    """
    Native Life123 solvers:
        Forward Euler, Heun, and Analytic,
    with chemistry-aware time-step handling, including step rejection
    and automatic retry when variable-step operation is enabled.
    """

    def __init__(self,
                 reaction_registry: ReactionRegistry,
                 species_index_map: SpeciesIndexMap,
                 system, method, diagnostics, reaction_step_diagnostics, system_time, diagnostics_enabled,
                 adaptive_steps, previous_system, conc_history,
                 number_neg_concs, number_soft_aborts):
        """

        :param reaction_registry:
        :param species_index_map:
        """
        self.reaction_registry = reaction_registry
        self.species_index_map = species_index_map
        self.system = system
        self.method = method
        self.reaction_step_diagnostics = reaction_step_diagnostics
        self.system_time = system_time
        self.diagnostics = diagnostics
        self.diagnostics_enabled = diagnostics_enabled
        self.adaptive_steps = adaptive_steps
        self.previous_system = previous_system
        self.conc_history = conc_history
        self.number_neg_concs = number_neg_concs
        self.number_soft_aborts = number_soft_aborts


    def _single_compartment_react_main_loop(self, time_step :float, variable_steps :bool,
                                            step_count :int, n_steps :int,
                                            explain_variable_steps=None) -> (int, float):
        """
        Helper function to single_compartment_react(), for its main loop.
        Perform the reaction step (either fixed or variable step, as appropriate),
        then UPDATE THE SYSTEM STATE, and preserve the RATES data.
        If the number of steps taken so far is getting excessive, raise an Exception

        :param time_step:               The requested time duration of the reaction step;
                                            in case of adaptive variable steps, a smaller step might actually get taken
        :param variable_steps:          If True, the steps sizes will get automatically adjusted, based on thresholds
        :param step_count:              Step count in the simulation (the initial value at start of simulation should be zero)
        :param n_steps:                 The desired number of steps;
                                            the actual number might be considerably higher in case of adaptive variable steps.
                                            Here it's used purely as a safeguard against infinite loops
        :param explain_variable_steps:  [OPTIONAL] If provided, it must be a pair of numbers of the form [t_start, t_end];
                                            a brief explanation will be printed about how the variable step sizes were chosen,
                                            when the System time inside that range.
                                            Only applicable if variable_steps is True
        :return:                        The pair (new step count, recommended next step);
                                            the latter is only meaningful in case of adaptive variable steps
        """
        # ----------  CORE OPERATION OF MAIN LOOP  ----------
        if variable_steps:
            delta_concentrations, step_actually_taken, recommended_next_step = \
                self.reaction_step_common_variable_step(delta_time=time_step,
                                                        explain_variable_steps=explain_variable_steps,
                                                        step_counter=step_count)
        else:
            # Fixed steps
            delta_concentrations = \
                self.reaction_step_common_fixed_step(delta_time=time_step, step_counter=step_count)
            step_actually_taken = time_step
            recommended_next_step = time_step


        # Update the System State
        self.previous_system = self.system.get_system_conc(clone=True)    # An independent copy of a 1-D Numpy array   # Clone the earlier state (note: this is used for adaptive time steps. TODO: maybe jettison for fixed steps)
        self.system.system_state += delta_concentrations
        if min(self.system.system_state) < 0:    # Check for negative concentrations. TODO: redundant, since reaction_step_common() now does that
            print(f"***********  SYSTEM STATE ERROR: FAILED TO CATCH negative concentration "
                  f"upon advancing reactions from system time t={self.system_time:,.5g}")


        # Preserve the RATES data, as requested ("part1", BEFORE updating the System Time, because reaction rates are
        # based on the *start* time of the simulation step)
        if step_count == 0:
            self.capture_rate_snapshot(force=True, step_count=0)    # Always save the initial rate
        else:
            self.capture_rate_snapshot(step_count=step_count)       # Save historical rate values (if enabled)


        # UPDATE THE SYSTEM TIME and step count (now we're at the END of the current time step)
        # Note: we've taken exactly 1 more step - though not necessarily of the requested size, in case of adaptive variable steps
        self.system_time += step_actually_taken
        step_count += 1


        # Preserve the CONCENTRATION data, as requested ("part2", AFTER updating the System Time, because current concentrations
        # refer to the System Time at the end of the simulation step)
        self.capture_conc_snapshot(step_count=step_count) # Save historical concentration values (if enabled)
                                                          # We use the updated step count because we save the conc. values at the END of the step


        # The following is only applicable to variable steps (TODO: maybe move to calling module)
        if variable_steps:
            if (n_steps is not None) and (step_count > 1000 * n_steps):  # Another approach to catch infinite loops
                raise Exception(f"_single_compartment_react_main_loop(): "
                                f"the variable-step computation is taking a very large number of steps (step count {step_count}), "
                                f"relative to its target number of steps ({n_steps}); \n"
                                f"probably from automatically trying to correct instability.  "
                                f"If you passed a value to `first_step`, try reducing it")


        return step_count, recommended_next_step



    def reaction_step_common_variable_step(self, delta_time: float, conc_array=None,
                                           explain_variable_steps=None, step_counter=1) -> (np.array, float, float):
        """
        This is the common entry point for VARIABLE-step simulations,
        both for single-compartment reactions,
        and for the reaction component of reaction-diffusions in 1D, 2D and 3D.

        "Compartments" may or may not correspond to the "bins" of the higher layers;
        the calling code might have opted to merge some bins into a single "compartment".

        Using the given concentration data for all the applicable species in a single compartment,
        do a single reaction time step for ALL the reactions -
        based on the INITIAL concentrations (prior to this reaction step),
        which are used as the basis for all the reactions.

        Return the increment vector for all the chemical species concentrations in the compartment

        NOTES:  * the actual system concentrations are NOT changed
                * this method doesn't decide on step sizes - except in case of ("hard" or "soft") aborts, which are
                    followed by repeats with a smaller step.  Also, it makes suggestions
                    to the calling module about the next step to best take (whether as a result of an abort,
                    or for other considerations)

        :param delta_time:      The requested time duration of the reaction step.
                                    This value is just a suggested starting point - the actual step
                                    typically gets reduced dynamically as needed
        :param conc_array:      [OPTIONAL] All initial concentrations at the start of the reaction step,
                                    as a Numpy array for ALL the species, in their array index order.
                                    If not provided, self.system.system is used instead
        :param explain_variable_steps:  [OPTIONAL] If provided, it must be a pair of numbers of the form (t_start, t_end);
                                            a brief explanation will be printed about how the variable step sizes were chosen,
                                            when the System time inside that range
        :param step_counter:    [OPTIONAL] Integer currently only used for diagnostics

        :return:                The triplet:
                                    1) increment vector for the concentrations of ALL the species,
                                        in their array index order, as a Numpy array
                                        EXAMPLE (for a single-reaction reactant and product with a 1:3 stoichiometry):
                                            array([7. , -21.])
                                    2) time step size actually taken - which might be smaller than the requested one
                                        because of reducing the step to avoid negative-concentration errors
                                    3) recommended_next_step : a suggestions to the calling module
                                       about the next step to best take
        """
        # TODO: no longer pass conc_array .  Use the object variable self.system.system instead
        #       Determine whether 1 or multiple "ReactionSimulator" objects are to be used by Bio1D, etc.

        SMALLEST_VALUE_TO_TRY = delta_time / 10000.       # Used to prevent infinite loops   TODO: maybe allow user to specify the factor


        if conc_array is not None:
            self.system.set_system_state(conc_array)    # For historical reasons, as a convenience to Bio1D, etc.


        if explain_variable_steps:
            assert isinstance(explain_variable_steps, (list, tuple))  and  (len(explain_variable_steps) == 2), \
                "reaction_step_common_variable_step(): the argument `explain_variable_steps`, " \
                "if provided, must be a pair of numbers [t_start, t_end]"


        #print(f"************ At SYSTEM TIME: {self.system_time:,.4g}, calling reaction_step_common() with:")
        #print(f"             delta_time={delta_time}, system={self.system}, ")

        original_delta_time = delta_time        # Save up the original requested value, for error reporting
        recommended_next_step = delta_time      # Baseline value; no reason yet to suggest a change in step size


        delta_concentrations = None

        normal_exit = False

        while delta_time > SMALLEST_VALUE_TO_TRY:
            try:    # We want to catch Exceptions that can arise from excessively large time steps
                    #   that lead to negative concentrations or violation of user-set thresholds ("HARD" or "SOFT" aborts)

                (delta_concentrations, recommended_next_step) = \
                        self.attempt_reaction_step(delta_time=delta_time, variable_steps=True,
                                                   explain_variable_steps=explain_variable_steps, step_counter=step_counter)
                normal_exit = True

                break       # IMPORTANT: this is needed because, in the absence of errors, we need to go thru the WHILE loop only once!


            # CATCH any 'ExcessiveTimeStepHard' exception raised in the loop  (i.e. a HARD ABORT)
            except ExcessiveTimeStepHard as ex:
                # Single reactions steps can fail with this error condition if the attempted time step was too large,
                # under the following scenarios:
                #       1. negative concentrations from any one reaction - caught by  validate_increment()
                #       2. negative concentration from the combined effect of multiple reactions - caught in this function
                #print("*** CAUGHT a HARD ABORT")
                self.number_neg_concs += 1
                if explain_variable_steps and (explain_variable_steps[0] <= self.system_time <= explain_variable_steps[1]):
                    explanation = ex.details.get("message")
                    explanation += f"\n      -> will backtrack, and re-do step with a SMALLER delta time, " \
                                    f"multiplied by {self.adaptive_steps.step_factors['error']} " \
                                    f"(set to {delta_time * self.adaptive_steps.step_factors['error']:.5g}) " \
                                    f"\n      [Step started at t={self.system_time:.5g}, and will rewind there]"
                    print(explanation)


                delta_time *= self.adaptive_steps.step_factors["error"]       # Reduce the excessive time step by a pre-set factor
                recommended_next_step = delta_time
                # At this point, the loop will generally try the simulation again, with a smaller step (a revised delta_time)


            # CATCH any 'ExcessiveTimeStepSoft' exception raised in the loop  (i.e. a SOFT ABORT)
            except ExcessiveTimeStepSoft as ex:
                # Single reactions steps, in the variable step scenario,
                # can fail with this error condition if the attempted time step was too large,
                # under the following scenario:
                #       * excessive norm(s) measures in the overall step - caught in this function
                #print("*** CAUGHT a soft ABORT")
                self.number_soft_aborts += 1
                if explain_variable_steps and (explain_variable_steps[0] <= self.system_time <= explain_variable_steps[1]):
                    msg = ex.details.get("message")
                    print(f"       {msg}")
                delta_time *= self.adaptive_steps.step_factors["abort"]       # Reduce the excessive time step by a pre-set factor
                recommended_next_step = delta_time
                # At this point, the loop will generally try the simulation again, with a smaller step (a revised delta_time)

        # END while


        if not normal_exit:         # i.e., if no reaction simulation took place in the WHILE loop, above,
                                    # and we have reached the limit of the loop "while delta_time > SMALLEST_VALUE_TO_TRY"
            raise Exception(f"reaction_step_common_variable_step(): unable to complete the reaction step.  System time is now: {self.system_time:.6g} \n"
                            f"In spite of numerous automated reductions of the time step "
                            f"(reduced down to {delta_time:.5g} from the original {original_delta_time:.5g}), \n"
                            f"it continues to lead to concentration changes that are considered excessive. \n"
                            f"Try reducing the original time step, or specifying one if you have opted for the default one; use the argument `first_step=`")
                            #, and/or increasing the 'abort' thresholds with set_thresholds(). "
                            #f"Current values: {self.adaptive_steps.thresholds}")


        # If we get thus far, it's the normal exit of the reaction step

        return  (delta_concentrations, delta_time, recommended_next_step)     # TODO: consider returning tentative_updated_system , since we already computed it




    def capture_conc_snapshot(self, caption="", step_count=None, extra=False) -> None:
        """
        Make a record of the concentration values of all the species, and save it in the
        system's concentration history.
        Typically invoked at the end of a simulation step (after all concentrations have been updated),
        or after manually setting or adjusting species concentrations.

        Previously-specified criteria (such as frequency of capture) are considered
        as to weather to skip this capture, unless the `extra=True` argument is used to force a capture regardless.

        The captured data is managed by the "HistoryUniformConcentration" object stored in `self.conc_history`

        :param caption:     [OPTIONAL] String to save as a "caption" field,
                                alongside the concentration values in the captured record
        :param step_count:  [OPTIONAL] Step count in the simulation (used as a criterion as to weather
                                to actually perform this capture,
                                i.e. to possibly pare down the frequency of snapshot saving)
        :param extra:       [OPTIONAL] If True, it means that this is a special extra capture;
                                the capture frequency will NOT considered in the
                                decision about saving it, but a check will be performed
                                to make sure it's not a duplicate of the earlier capture

        :return:            None
        """
        # Check whether this snapshot ought to be skipped, based on some criteria
        if not self.conc_history.to_capture(step_count, extra=extra):
            return

        # The "HistoryUniformConcentration" object is consulted about which species we're saving history for
        data_snapshot = self.system.get_conc_as_dict(species_ids=self.conc_history.restrict_chemicals)
        '''
           EXAMPLE of data_snapshot:
                {"A": 1.3, "B": 4.9}        
        '''
        self.conc_history.save_snapshot(step_count=step_count, system_time=self.system_time,
                                        data_snapshot=data_snapshot,
                                        caption=caption)




    def reaction_step_common_fixed_step(self, delta_time: float, conc_array=None,
                                        step_counter=1) -> np.array:
        """
        This is the common entry point for FIXED-step simulations,
        both for single-compartment reactions,
        and for the reaction component of reaction-diffusions in 1D, 2D and 3D.

        "Compartments" may or may not correspond to the "bins" of the higher layers;
        the calling code might have opted to merge some bins into a single "compartment".

        Using the given concentration data for all the applicable species in a single compartment,
        do a single reaction time step for ALL the reactions -
        based on the INITIAL concentrations (prior to this reaction step),
        which are used as the basis for all the reactions.

        Return the increment vector for all the chemical species concentrations in the compartment

        NOTES:  * the actual system concentrations are NOT changed
                * this method doesn't modify the step sizes: in case of any error caused by an excessively-large
                  step size, an Exception is raised.

        :param delta_time:
                The requested time duration of the reaction step
        :param conc_array:
                [OPTIONAL]All initial concentrations at the start of the reaction step,
                as a Numpy array for ALL the chemical species, in their index order.
                If not provided, self.system.system is used instead
        :param step_counter:
                [OPTIONAL] Integer currently only used for diagnostics

        :return:
                The increment vector for the concentrations of ALL the chemical species,
                in their array index order, as a Numpy array
                EXAMPLE (for a single-reaction reactant and product with a 1:3 stoichiometry):
                    array([7. , -21.])
        """
        #print("MAPPING 3: ", self.species_index_map.index_to_species)
        #print("MAPPING 3 in UC: ", self.system.species_index_map.index_to_species)
        # TODO: no longer pass conc_array .  Use the object variable self.system.system instead
        #       Determine whether 1 or multiple UC objects are to be used by Bio1D, etc.

        if conc_array is not None:
            self.system.set_system_state(conc_array)    # For historical reasons, as a convenience to Bio1D, etc.

        #print(f"************ At SYSTEM TIME: {self.system_time:,.4g}, calling reaction_step_common_fixed_step() with:")
        #print(f"             delta_time={delta_time}, system={self.system}, ")

        try:
            delta_concentrations, _  =  \
                self.attempt_reaction_step(delta_time, variable_steps=False,
                                           explain_variable_steps=None, step_counter=step_counter)

        # CATCH any 'ExcessiveTimeStepHard' exception raised in the loop  (i.e. a HARD ABORT),
        #       in order to re-raise an Exception with expanded error message and additional error data
        except ExcessiveTimeStepHard as ex:
            # Single reactions steps can fail with this error condition if the attempted time step was too large,
            # under the following scenarios:
            #       1. negative concentrations from any one reaction
            #       2. negative concentration from the combined effect of multiple reactions
            #print("*** CAUGHT a HARD ABORT in reaction_step_common_fixed_step()")
            exception_data = ex.details     # Start with the details of the caught exception...
            # ... and then build a good message for raising an Exception about the failed fixed-step simulation
            previous_function = exception_data["function"]
            #exception_data["previous_function"] = exception_data["function"]
            #exception_data["function"] = "reaction_step_common_fixed_step"   # Overwrite
            #print(exception_data)
            old_message = exception_data.get("message")
            new_message = f"reaction_step_common_fixed_step(): unable to complete the reaction step.  System time is now: {self.system_time:.6g} \n" \
                          f"Try REDUCING the time step, or switching to variable time steps. \n" \
                          f"DETAILS received from the low-level function `{previous_function}()`: \n{old_message}"
            #exception_data["message"] = new_message

            raise ExcessiveTimeStepHard(new_message)


        return  delta_concentrations    # TODO: consider returning tentative_updated_system , since we already computed it



    def attempt_reaction_step(self, delta_time :float, variable_steps :bool, explain_variable_steps=None, step_counter=None) -> (np.array, float):
        """
        Attempt to perform a single simulation step for ALL reactions - and then raise an Exception if it needs to be aborted,
        based on various criteria.
        If variable_steps is True, determine a new value for the "recommended next step"

        :param delta_time:
                The requested time duration of the reaction step
        :param variable_steps:
                If True, the step sizes will get automatically adjusted with an adaptive algorithm
        :param explain_variable_steps:
                [OPTIONAL] If provided, it must be a pair of numbers of the form [t_start, t_end];
                a brief explanation will be printed about how the variable step sizes were chosen,
                when the System time inside that range.
                Only applicable if variable_steps is True
        :param step_counter:
                A pair with a time range to show in the explanations about the variable step sizes;
                only applicable if explain_variable_steps is True

        :return:
                The pair (delta_concentrations, recommended_next_step)
                If variable_steps is False, recommended_next_step is trivially the same as `delta_time`
        """
        # TODO: explain_variable_steps should be a boolean

        # *****  CORE OPERATION  *****
        delta_concentrations = self.single_step_all_rxns(delta_time=delta_time, rxn_list=None) # ALL reactions


        if self.diagnostics_enabled:
            self.diagnostic_data_snapshot = {}  # Reset


        recommended_next_step = delta_time      # (Only applicable if variable_steps is True)
                                                # Baseline value; no reason yet to suggest a change in step size

        if variable_steps:
            decision_data = self.adaptive_steps.adjust_timestep(n_chems=self.system.number_of_system_species(),
                                                                indexes_of_active_chemicals= self.indexes_of_active_species(),
                                                                delta_conc=delta_concentrations,
                                                                baseline_conc=self.system.system_state, prev_conc=self.previous_system)
            #print("decision_data: ", decision_data)
            # EXAMPLE: {'action': 'stay', 'step_factor': 1, 'norms': {'norm_A': 0.98, 'norm_B': 0.14}, 'applicable_norms': 'ALL'}

            saved_decision_data = {k : v  for k, v in decision_data.items() if k != "norms"}   # Drop the "norms" key
            self.reaction_step_diagnostics.decision_data = saved_decision_data
            self.reaction_step_diagnostics.norms = decision_data["norms"]

            step_factor = decision_data['step_factor']
            action = decision_data['action']
            applicable_norms = decision_data['applicable_norms']

            self._explain_variable_timestep_prelude(explain_variable_steps=explain_variable_steps,
                                                    step_counter=step_counter,
                                                    delta_concentrations=delta_concentrations)


            # Abort the current step if some rate of change is deemed excessive.
            # TODO: maybe ALWAYS check this, regardless of variable-steps option
            if action == "abort":       # NOTE: this is a "strategic" abort, not a hard one from error

                # TODO: maybe this call could wait until the interception of ExcessiveTimeStepSoft?
                self._save_soft_abort_diagnostics(delta_concentrations=delta_concentrations)


                exception_data = {
                    "message": f"* INFO: the tentative time step ({delta_time:.5g}) "
                        f"leads to a value of {applicable_norms} > its ABORT threshold:\n"
                        f"       -> will backtrack, and re-do step with a SMALLER Δt, x{step_factor:.5g} (now set to {delta_time * step_factor:.5g}) "
                        f"[Step started at t={self.system_time:.5g}, and will rewind there]",
                    "delta_time": delta_time
                }
                raise ExcessiveTimeStepSoft(exception_data)    # ABORT THE CURRENT STEP


            # Put together a recommendation to the higher-level functions, about the next best step size
            recommended_next_step = delta_time * step_factor

            # Append data to self.diagnostic_data_snapshot
            self._gather_diagnostics_for_var_step(step_factor=step_factor, delta_time=delta_time, action=action)
            #print(self.diagnostic_data_snapshot)

            self._explain_variable_timestep_upon_success(step_factor=step_factor, delta_time=delta_time,
                                                         explain_variable_steps=explain_variable_steps,
                                                         recommended_next_step=recommended_next_step, applicable_norms=applicable_norms)

        # END if variable_steps


        self._save_diagnostics_end_of_step(delta_concentrations=delta_concentrations)    # "diagnostic_decisions_data"


        # Check whether the COMBINED delta_concentrations will make any conc negative;
        # if so, raise an "ExcessiveTimeStepHard" exception (a custom exception)
        tentative_updated_system = self.system.system_state + delta_concentrations
        if min(tentative_updated_system) < 0:       # TODO: be more lenient if the min ~ 0
            #print(f"**** TENTATIVE ERROR: if this step were to be carried out, the minimum concentration would become: {min(tentative_updated_system)}")
            #if math.isclose(min(tentative_updated_system), 0, abs_tol=1e-10):
            #    print("     ... well, that value is virtually zero: could be fixed!")

            # TODO: maybe this call could wait until the interception of ExcessiveTimeStepHard ?
            self._save_hard_abort_diagnostics_all_rxns(explain_variable_steps=explain_variable_steps, delta_time=delta_time)

            neg_indices = np.where(tentative_updated_system < 0)[0]
            first_neg_index = neg_indices[0]
            chem_name = self.species_index_map.species_at(int(first_neg_index))  # The int() is to convert the NumPy integer type
            exception_data = {
                "message": f"      The attempted time step ({delta_time:.6g}) "
                                        f"would lead to a NEGATIVE concentration "
                                        f"\n      in one or more of the species (for instance `{chem_name}`, of index {first_neg_index}), from the COMBINED reactions."
                                        f"\n      Baseline concentration values: {self.system.system_state} at system time {self.system_time:.5g}; requested changes (NOT carried out): {delta_concentrations}",
                "function": "attempt_reaction_step",
                "delta_time": delta_time
            }
            raise ExcessiveTimeStepHard(exception_data)


        return  (delta_concentrations, recommended_next_step)       # Maybe also return tentative_updated_system



    def _explain_variable_timestep_prelude(self, explain_variable_steps, step_counter,
                                           delta_concentrations) -> None:
        """
        If requested, print out an explanation for the user about the current variable time step,
        and the decision made

        :param explain_variable_steps:  [OPTIONAL] If provided, it must be a pair of numbers of the form [t_start, t_end];
                                            a brief explanation will be printed about how the variable step sizes were chosen,
                                            when the System time inside that range.
        :param step_counter:
        :param delta_concentrations:
        :return:                        None
        """
        if explain_variable_steps \
                and (explain_variable_steps[0] <= self.system_time <= explain_variable_steps[1]):
            step_factor = self.reaction_step_diagnostics.decision_data['step_factor']
            action      = self.reaction_step_diagnostics.decision_data['action']
            operation   = self.reaction_step_diagnostics.decision_data['operation']
            all_norms  = self.reaction_step_diagnostics.norms
            delta_time = self.reaction_step_diagnostics.delta_time

            if action == "abort":
                step_status = "aborted"
            else:
                step_status = "completed"

            print(f"\n(STEP {step_counter} {step_status}) SYSTEM TIME {self.system_time:.5g} : Examining Conc. changes "
                  f"due to tentative Δt={delta_time:.5g} ...")
            print("    Previous: ", self.previous_system)
            print("    Baseline: ", self.system.system_state)
            print("    Deltas:   ", delta_concentrations)

            if len(self.reaction_registry.active_chemicals) < self.system.number_of_system_species():
                print(f"    Restricting adaptive time step analysis to {len(self.reaction_registry.active_chemicals)} "
                f"species only: {self.reaction_registry.get_species_in_any_reaction()} , with indexes: {self.indexes_of_active_species()}")

            self.adaptive_steps.display_overview(action=action, operation=operation, step_factor=step_factor, all_norms=all_norms)

            #print(f"    => Action: '{action.upper()}'  (with step size factor of {step_factor})")



    def _save_soft_abort_diagnostics(self, delta_concentrations):
        # TODO: maybe this call could wait until the interception of ExcessiveTimeStepSoft?

        if self.diagnostics_enabled:
            # Define the dict `self.diagnostic_data_snapshot`
            all_norms = self.reaction_step_diagnostics.norms
            self.diagnostic_data_snapshot['norm_A'] = all_norms.get('norm_A')
            self.diagnostic_data_snapshot['norm_B'] = all_norms.get('norm_B')
            self.diagnostic_data_snapshot['norm_C'] = all_norms.get('norm_C')
            self.diagnostic_data_snapshot['norm_D'] = all_norms.get('norm_D')
            self.diagnostic_data_snapshot['action'] = "ABORT"
            self.diagnostic_data_snapshot['step_factor'] = self.reaction_step_diagnostics.decision_data["step_factor"]
            self.diagnostic_data_snapshot['time_step'] = self.reaction_step_diagnostics.delta_time
            self.diagnostics.step_decision_data.save_diagnostic_decisions_data(system_time=self.system_time,
                                                data=self.diagnostic_data_snapshot, delta_conc_arr=delta_concentrations,
                                                caption="excessive norm value(s)")

            # Make a note of the abort action in all the reaction-specific diagnostics
            self.diagnostics.rxn_data.annotate_abort_rxn_data("aborted: excessive norm value(s)")



    def _gather_diagnostics_for_var_step(self, step_factor, delta_time, action) -> None:
        """
        Gather diagnostic data, if enabled, about the variable step.
        Add this data to the dict self.diagnostic_data_snapshot

        :param step_factor:
        :param delta_time:
        :param action:
        :return:            None
        """
        if self.diagnostics_enabled:
            all_norms = self.reaction_step_diagnostics.norms
            # Populate the dict self.diagnostic_data_snapshot
            self.diagnostic_data_snapshot['norm_A'] = all_norms.get('norm_A')    # TODO: combine all norms in 1 step
            self.diagnostic_data_snapshot['norm_B'] = all_norms.get('norm_B')
            self.diagnostic_data_snapshot['norm_C'] = all_norms.get('norm_C')
            self.diagnostic_data_snapshot['norm_D'] = all_norms.get('norm_D')
            self.diagnostic_data_snapshot['action'] = f"OK ({action})"
            self.diagnostic_data_snapshot['step_factor'] = step_factor
            self.diagnostic_data_snapshot['time_step'] = delta_time



    def _explain_variable_timestep_upon_success(self, step_factor, delta_time,
                                                explain_variable_steps, recommended_next_step, applicable_norms) -> None:
        """
        Print out, if requested, a 2-line wrap-up informational message
        at the end of a successful variable step of simulation

        :param step_factor:
        :param delta_time:              The requested time duration of the reaction step
        :param explain_variable_steps:  [OPTIONAL] If provided, it must be a pair of numbers of the form [t_start, t_end];
                                            a brief explanation will be printed about how the variable step sizes were chosen,
                                            when the System time inside that range.
        :param recommended_next_step:
        :param applicable_norms:
        :return:                        None
        """
        if explain_variable_steps \
                and (explain_variable_steps[0] <= self.system_time <= explain_variable_steps[1]):
            msg = "       "

            if step_factor > 1:         # "INCREASE
                msg +=  f"INFO: COMPLETED STEP NORMALLY and MADE INTERVAL LARGER, " \
                        f"multiplied by {step_factor} (set to {recommended_next_step:.5g}) at the next round, because all norms are low"
            elif step_factor < 1:       # "DECREASE"
                msg +=  f"INFO: COMPLETED STEP NORMALLY and MADE INTERVAL SMALLER, " \
                        f"multiplied by {step_factor} (set to {recommended_next_step:.5g}) at the next round, because {applicable_norms} is high"
            else:                       # "STAY THE COURSE"
                msg +=  f"INFO: COMPLETED STEP NORMALLY - we're inside the target range of all norms.  No change to step size."

            msg += f"\n    [The current step started at System Time: {self.system_time:.5g} , and will continue to {self.system_time + delta_time:.5g}]"
            print(msg)



    def _save_diagnostics_end_of_step(self, delta_concentrations) -> None:
        """
        THIS DATA GETS SAVED INTO  "diagnostic_decisions_data".

        Save diagnostic data, if enabled, at the conclusion of the simulation step
        (which might be variable or fixed).

        Used to save the diagnostic concentration values, and concentration changes,
        indexed by the given System Time.
        Note: if an interval run is aborted, by our convention an entry is STILL created here

        :param delta_concentrations:
        :return:
                None
        """
        # NOTE: self.diagnostic_data_snapshot is only applicable to VARIABLE steps
        if self.diagnostics_enabled:
            self.diagnostics.step_decision_data.save_diagnostic_decisions_data(system_time=self.system_time,
                                                            delta_conc_arr=delta_concentrations,
                                                            data=self.diagnostic_data_snapshot)



    def _save_hard_abort_diagnostics_all_rxns(self, explain_variable_steps, delta_time):
        """

        :param explain_variable_steps:
        :param delta_time:
        :return:
        """
        # TODO: maybe this call could wait until the interception of ExcessiveTimeStepHard ?
        # All this can way until the interception of ExcessiveTimeStepHard
        if explain_variable_steps and (explain_variable_steps[0] <= self.system_time <= explain_variable_steps[1]):
            print(f"*** CAUTION: negative concentration resulting from the combined effect of all reactions, "
                  f"upon advancing reactions from system time t={self.system_time:,.5g}\n"
                  f"         It'll be AUTOMATICALLY CORRECTED with a reduction in time step size")

        # A type of HARD ABORT is detected and raised (a negative concentration resulting from the combined effect of all reactions)
        if self.diagnostics_enabled:
            self.diagnostics.step_decision_data.save_diagnostic_decisions_data(system_time=self.system_time,
                                                            data={"action": "ABORT",
                                                                  "step_factor": self.adaptive_steps.step_factors["error"],
                                                                  "caption": "neg. conc. from combined effect of all rxns",
                                                                  "time_step": delta_time})
            # Save up diagnostic data for ALL reactions
            self.diagnostics.rxn_data.save_diagnostic_aborted_rxns(system_time=self.system_time, time_step=delta_time,
                                                         caption=f"aborted: neg. conc. from combined multiple rxns")




    def indexes_of_active_species(self) -> list[int]:
        """
        Return the ordered list (numerically SORTED) of the INDEX numbers of all the species
        involved in ANY of the registered reactions,
        but NOT counting species that always appear in a catalytic role in all the reactions they
        participate in
        (if a species participates in a non-catalytic role in ANY reaction, it'll appear here.)

        EXAMPLE: [2, 7, 8]  if only those 3 species (with indexes of, respectively, 2, 7 and 8)
                            are actively involved in ANY of the registered reactions

        CAUTION: the concept of "active species" might change in future versions, where only SOME of
                 the reactions are simulated
        """
        set_active_species = self.get_reactions().active_chemicals  # A (possibly empty) set

        index_list = list(
                            map(lambda species_id: self.species_index_map.index_of(species_id), set_active_species)
                         )
        return sorted(index_list)



    def get_reactions(self) -> ReactionRegistry:
        """
        Return all the reactions associated to this Reaction Simulator

        :return:    Object ot type "ReactionRegistry" (with data about all the reactions)
        """
        return self.reaction_registry



    def single_step_all_rxns(self, delta_time: float, rxn_list=None) -> np.array:
        """
        Using the system concentration data,
        do the specified SINGLE TIME STEP
        for ONLY the requested reactions (by default all).

        Return the Numpy increment vector for ALL the species concentrations, in their index order
        (whether involved in these reactions or not)

        The object variable `self.reaction_step_diagnostics.system_rxn_rates` is also set.

        NOTES:  - the actual System Concentrations
                    and the System Time (stored in object variables) are NOT changed
                - if any of the concentrations go negative, an Exception is raised

        :param delta_time:
                The time duration of this individual reaction step - assumed to be small enough that the
                concentration won't vary significantly during this span.
        :param rxn_list:
                [OPTIONAL] List of reactions (specified by their indices) to include in this simulation step ;
                EXAMPLE: [1, 3, 7]
                If None, do all the reactions

        :return:
                The increment vector caused by all the specified reactions
                for the concentrations of ALL the chemical species,
                (whether involved in the reactions or not),
                as a Numpy array for all the chemical species, in their index order
                EXAMPLE (for a single-reaction reactant and product with a 3:1 stoichiometry):
                    array([7. , -21.])
        """
        assert self.reaction_registry is not None, \
            "ReactionSimulator.single_step_all_rxns(): Cannot perform simulations because the 'ReactionRegistry' object isn't available;\n" \
            "    did you pass the argument `reaction_registry` at instantiation time, or set it later?"

        self.reaction_step_diagnostics = ReactionStep(delta_time=delta_time)     # RESET, ahead of this reaction step

        # The increment vector is cumulative for ALL the requested reactions.  Initialize it to all zeros
        number_species = self.species_index_map.number_of_mapped_species()
        increment_vector = np.zeros(number_species, dtype=float)       # One element per species


        if rxn_list is None:    # Meaning ALL reactions
            # A list of the reaction indices of all the active reactions
            rxn_list = self.reaction_registry.get_all_reaction_indexes()


        # For each applicable reaction, find the needed adjustments ("deltas")
        #   to the concentrations of the reactants and products,
        #   based on the forward and reverse rates of the reaction
        for rxn_index in rxn_list:      # Consider each reaction in turn
            rxn = self.reaction_registry.get_reaction(rxn_index)
            rxn_rate = self.single_step_single_rxn(rxn=rxn, rxn_index=rxn_index, delta_time=delta_time,
                                                   increment_vector=increment_vector)
            # Compute and save up the rates ("velocities") of all the reactions we're looking into, as a dict;
            # the keys are the reaction indexes
            self.reaction_step_diagnostics.system_rxn_rates[rxn_index] = rxn_rate       # Save the value

        return increment_vector



    def single_step_single_rxn(self, increment_vector :np.array, delta_time :float,
                                rxn, rxn_index :int) -> float:
        """
        Update the Numpy array passed as the argument `increment_vector`.

        If the object variable `self.diagnostics_enabled` is True,
        then a variety of routine reaction diagnostics are logged;
        and addition diagnostics are logged in case of Exceptions
        resulting from the proposed concentration increments

        :param increment_vector:
                Numpy array that gets updated in place
        :param delta_time:
                The duration of the single time step to take
        :param rxn:
                Object of type "SimulationReaction"

        :param rxn_index:
                The index (0-based) of the above reaction in self.reaction_registry  (ONLY USED for diagnostics and error printing)

        :return:
                The initial rate of the reaction
        """
        conc_init = self._fetch_concs_for_rxn(rxn=rxn)
        # For the species in this rxn only, including enzymes if applicable.  EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}

        increment_dict_single_rxn, rxn_rate = Life123_ODE_Solver.dispatcher_single_rxn(method=self.method,
                                                                                       rxn=rxn, conc_init=conc_init,
                                                                                       delta_time=delta_time)
        #print("    rxn_rate: ", rxn_rate)
        #print("    increment_dict_single_rxn: ", increment_dict_single_rxn)
        # EXAMPLE of increment_dict_single_rxn: {"B": -1.3, "F": 2.9, "D": -1.6}

        if self.reaction_step_diagnostics is None:  # Typically the case if this function gets directly invoked
            self.reaction_step_diagnostics = ReactionStep(delta_time=delta_time)
        self.reaction_step_diagnostics.system_rxn_rates[rxn_index] = rxn_rate


        for (species_id, delta_conc) in increment_dict_single_rxn.items():
            species_index = self.species_index_map.index_of(species_id)
            # Do a validation check to avoid negative concentrations; an Exception will get raised if that's the case
            # for any of the proposed concentration changes for this reaction.
            # Note: it's not enough to detect conc going negative from combined changes from multiple reactions!
            #       Further testing done upstream
            self._validate_increment(delta_conc=delta_conc, baseline_conc=self.system.system_state[species_index],
                                     rxn=rxn, rxn_index=rxn_index, species_id=species_id, rxn_rate=rxn_rate)

            # Accumulate the increment vector from the species in this reaction
            increment_vector[species_index] += delta_conc  # Accumulate  all the increments from this reaction


        if self.diagnostics_enabled:
            self.diagnostics.rxn_data.save_rxn_data(rxn_index=rxn_index,
                                           system_time=self.system_time, time_step=delta_time,
                                           increment_dict_single_rxn=increment_dict_single_rxn,
                                           rate=rxn_rate)   # Save to "diagnostic_rxn_data"

        return rxn_rate



    def _fetch_concs_for_rxn(self, rxn) -> dict:
        """
        Extract, out of the Numpy array of the system concentrations,
        just the concentrations of relevance for the specified reaction

        :param rxn:
                An object of type "SimulationReaction"
        :return:
                A dict mapping species id's to their concentrations,
                for ALL the species involved in the given reaction,
                including enzymes if applicable
                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}
        """
        # Get the SET of the id's of ALL the species appearing in this reaction
        species_ids = rxn.stoichiometry.get_all_species_ids()   # EXAMPLE: {"B", "F", "D"}
        return self.system.get_conc_as_dict(species_ids=species_ids)



    def _validate_increment(self, delta_conc :float, baseline_conc :float,
                            rxn, rxn_index :int, rxn_rate, species_id: str) -> None:
        """
        Examine the single requested concentration change `delta_conc`
        (typically, as computed by an ODE solver),
        relative to the baseline (pre-reaction) value `baseline_conc`,
        for the given SINGLE species and SINGLE reaction.

        If the requested concentration change would render the concentration negative,
        save diagnostic data if diagnostics are enabled, and then
        raise an Exception of the custom type "ExcessiveTimeStepHard"

        :param delta_conc:      The change in concentration that we're considering
                                    for the specified species, in the given reaction
        :param baseline_conc:   The initial concentration value for that species

        [The remaining arguments are ONLY USED for diagnostics and error printing]
        :param rxn:
        :param rxn_index:       The index (0-based) to identify the reaction of interest (ONLY USED for diagnostics and error message)
        :param rxn_rate:
        :param species_id:      The id of the species under consideration (ONLY USED for diagnostics and error message)

        :return:                None.  An Exception is raised if a negative new concentration would result
                                    from the requested concentration change
        """
        # TODO: attempt to use more extensively `self.reaction_step_diagnostics`,
        #       instead of passing a lot of args

        if (baseline_conc + delta_conc) < 0:
            # If the requested concentration change would lead to a negative concentration

            # A type of HARD ABORT is detected (a single reaction that, by itself, would lead to a negative concentration;
            #   while it's possible that other coupled reactions might counterbalance this - nonetheless,
            #   it's taken as a sign of excessive step size)

            delta_time = self.reaction_step_diagnostics.delta_time
            # After having saved the appropriate diagnostic data, raise the custom Exception "ExcessiveTimeStepHard"
            exception_data = {
                "message": f"      The attempted time step ({delta_time:.6g}) "
                           f"would lead to a NEGATIVE concentration in the species `{species_id}` "
                           f"from the reaction `{rxn.describe(detail='minimal')}` (rxn # {rxn_index})\n"
                           f"      Baseline concentration value of `{species_id}` : {baseline_conc:.6g} at system time {self.system_time:.5g}; requested change (NOT carried out): {delta_conc:.6g}, due to a reaction rate of {rxn_rate:.4g}",
                "function": "_validate_increment",
                "delta_time": delta_time,
                #"action": "ABORT",
                "caption": f"aborted: neg. conc. in `{species_id}` from rxn # {rxn_index}",
                "system_time":  self.system_time,
                #"increment_dict_single_rxn": None,
                #"aborted": True,
                "rate": rxn_rate,
                "rxn_index": rxn_index,
                "species_id": species_id
            }

            #if self.adaptive_steps:     # Add more diagnostics data if available
            #    exception_data["step_factor"] = self.adaptive_steps.step_factors.get('error')


            if self.diagnostics_enabled:
                self._save_hard_abort_diagnostics_single_rxn(exception_data)

            # This Exception will get caught by either reaction_step_common_variable_step()
            # or by reaction_step_common_fixed_step(), leading to different remediation
            raise ExcessiveTimeStepHard(exception_data)



    def _save_hard_abort_diagnostics_single_rxn(self, exception_data :dict) -> None:
        """
        Save 1 diagnostic entry under "decision data" diagnostics
        and 1 under "rxn_data" diagnostics

        :param exception_data:
        :return:
                None
        """
        # Save under "decision data"
        diagnostics_data = {  "action": "ABORT",
                              "caption": f"neg. conc. in {exception_data['species_id']} from rxn # {exception_data['rxn_index']}",
                              "time_step": exception_data["delta_time"]}
        if self.adaptive_steps:     # Add more diagnostics data if available
            diagnostics_data["step_factor"] = self.adaptive_steps.step_factors.get('error')

        self.diagnostics.step_decision_data.save_diagnostic_decisions_data(system_time=self.system_time,
                                                        data=diagnostics_data,
                                                        delta_conc_arr=None)

        # Save under "rxn_data" diagnostics
        self.diagnostics.rxn_data.save_rxn_data(rxn_index=exception_data["rxn_index"], system_time=self.system_time,
                                       time_step=exception_data["delta_time"],
                                       increment_dict_single_rxn=None,
                                       aborted=True,
                                       rate=exception_data["rate"], caption=f"aborted: neg. conc. in `{exception_data['species_id']}`")




    @staticmethod
    def dispatcher_single_rxn(method :str, rxn, conc_init :dict, delta_time :float) -> Tuple[dict, float]:
        """
        Dispatch to the appropriate Life123 ODE solver for this single reaction,
        based on the object variable `self.method`.

        Only Life123-supplied solvers ("forward_euler", "heun" and "analytic") are covered.

        If the requested method is "analytic", but no analytic solver is available
        for this reaction type, then fall back to "forward_euler" for this reaction

        :param method:
                Either "forward_euler", "heun", or "analytic"
        :param rxn:
                Object of type "SimulationReaction"
        :param conc_init:
                Initial concentrations of all the species involved in the given reaction,
                as a dict mapping species id's to their concentrations
                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}
        :param delta_time:
                The duration of the single time step to take

        :return:
                The pair (increment_dict_single_rxn, rxn_rate)
                    - increment_dict_single_rxn     The mapping of chemical labels
                                                        to their concentration CHANGES
                                                        during this step
                    - rxn_rate                      The reaction rate ("velocity") for this reaction
                EXAMPLE: (
                            {"B": -1.3, "F": 2.9, "D": -1.6} ,
                            35.
                         )
        """
        if method == "analytic" and not rxn.analytic_solution_family:
            method = "forward_euler"    # Default when no analytic solver is available


        if method == "forward_euler":
            increment_dict_single_rxn, rxn_rate = Life123_ODE_Solver.forward_euler_single_rxn(rxn=rxn, conc_init=conc_init, delta_time=delta_time)
        elif method == "heun":
            increment_dict_single_rxn, rxn_rate = Life123_ODE_Solver.heun_single_rxn(rxn=rxn, conc_init=conc_init, delta_time=delta_time)
        elif method == "analytic":
            rxn_rate = rxn.model.rate(conc_dict = conc_init)    # Rate at start of time step
            increment_dict_single_rxn = Life123_ODE_Solver.analytic_solver_single_rxn(rxn=rxn, conc_init=conc_init, delta_time=delta_time)
        else:
            raise Exception(f"dispatcher_single_rxn(): Unknown reaction-solver method: '{method}'")


        return (increment_dict_single_rxn, rxn_rate)



    @staticmethod
    def forward_euler_single_rxn(rxn, conc_init :dict, delta_time :float) -> tuple[dict, float]:
        """
        Simulate the given reaction, over the specified single time step,
        using the "forward Euler" method

        :param rxn:
                The "SimulationReaction" object for this reaction
        :param conc_init:
                A dictionary of initial concentrations for all the species involved,
                including catalysts if applicable (no concentration change is generated for catalysts,
                but some reaction kinetic models need their values)
        :param delta_time:
                The duration of the single time step to take
        :return:
                The pair (increment_dict_single_rxn, rxn_rate)
        """
        # Compute the reaction rate ("velocity"), at the current system concentrations, for this reaction
        #print(f"  ---- In forward_euler_single_rxn(): delta_time = {delta_time} | conc_init = {conc_init}")
        rate_initial = rxn.model.rate(conc_dict = conc_init)    # Rate at start of time step
        #print(f"  ---- rate_initial = {rate_initial}")
        delta_rxn = rate_initial * delta_time      # forward reaction - reverse reaction
        #print(f"  ---- delta_rxn = {delta_rxn}")
        #Note: conc_final = conc_init + v_i * rate_initial * delta_time
        #      We return conc_final - conc_init , which we call delta_conc

        stoich = rxn.stoichiometry
        all_species = stoich.get_all_species_ids(exclude_catalysts=True)
        #print(delta_rxn)
        #print(rate_initial)

        # Determine the concentration adjustments as a result of this reaction step,
        #       for this individual reaction being considered
        # Note: the SIGNED stoichiometry coefficient ensure that,
        #       if delta_rxn is positive,
        #       the reactants decrease in concentration, and the products increase
        delta_conc = {species: (stoich.vector[species] * delta_rxn)
                                    for species in all_species}

        # TODO: maybe raise an "ExcessiveTimeStepHard" Exception, if any of the delta_conc
        #       components would make its final concentration negative.
        #       Review where to best place this responsibility

        return (delta_conc, rate_initial)



    @staticmethod
    def heun_single_rxn(rxn, conc_init :dict, delta_time :float) -> tuple[dict, float]:
        """
        Simulate the given reaction, over the specified single time step,
        using the "Heun" method (aka "explicit trapezoidal rule")

        :param rxn:
                The "SimulationReaction" object for this reaction
        :param conc_init:
                A dictionary of initial concentrations for all the species involved,
                including catalysts if applicable (no concentration change is generated for catalysts,
                but some reaction kinetic models need their value)
        :param delta_time:
                The duration of the single time step to take
        :return:
                The pair (increment_dict_single_rxn, rxn_rate)
        """
        # The first part is just like the forward Euler method: we'll compute the
        # final concentrations after the given single time step
        # Compute the reaction rate ("velocity"), at the current system concentrations, for this reaction
        rate_initial = rxn.model.rate(conc_dict = conc_init)    # Rate at start of time step

        delta_rxn_prelim = rate_initial * delta_time      # forward reaction - reverse reaction (early pass)

        stoich = rxn.stoichiometry
        all_species = stoich.get_all_species_ids(exclude_catalysts=True)

        final_conc = {species: (stoich.vector[species] * delta_rxn_prelim) + conc_init[species]
                                    for species in all_species}
        # So far, same as the "Forward Euler" method
        #print("Heun/Euler final_conc: ", final_conc)

        #min_conc = min(final_conc.values())
        first_negative_species = next((k for k, v in final_conc.items() if v < 0), None)
        # Returns the first key whose value is negative, or None if no negative values are found.
        # Stops searching as soon as it finds one (no need to traverse the entire dictionary).

        #if min_conc < 0:
        if first_negative_species is not None:
            exception_data = {
                "message": f"heun_single_rxn(): excessive time step ({delta_time:.6g}), "
                           f"leading to negative concentrations, for example in species `{first_negative_species}`",
                "function": "heun_single_rxn",
                "delta_time": delta_time,
                "rate": rate_initial
            }
            raise ExcessiveTimeStepHard(exception_data)

        # Now compute the rate at END of time step, UNDER THE ASSUMPTION that the reaction
        # proceeded as predicted by the "Forward Euler" approximation

        if len(stoich.catalysts) > 0:   # If catalyst are present in the reaction
            # Some reaction kinetic models need the concentrations of the catalysts;
            # restore their presence in the concentration dictionary
            for k in stoich.catalysts:
                final_conc[k] = conc_init[k]    # Restore the initial concentration passed to this function
            #print("Heun corrected final_conc: ", final_conc)

        rate_final = rxn.model.rate(conc_dict = final_conc)
        #print(f"final rate: {rate_final}")

        # We want to intercept scenarios where the reaction rate changes sign,
        # and the Heun update would reverse the reaction's direction or result in zero changes
        if (np.sign(rate_final) != np.sign(rate_initial)) \
            and (np.abs(rate_final) >= np.abs(rate_initial)):
                exception_data = {
                    "message":  f"heun_single_rxn(): excessive time step ({delta_time:.6g}), "
                                f"leading to final rate of {rate_final:.5g} which, when averaged with the "
                                f"initial rate of {rate_initial} would flip the reaction's direction",
                    "function": "heun_single_rxn",
                    "delta_time": delta_time,
                    "rate": rate_initial,
                    "rate_final": rate_final
                }
                raise ExcessiveTimeStepHard(exception_data)

        # Finally, average the two rate, and use the average the advance the reaction
        rate_heun = (rate_initial + rate_final) / 2
        #print(f"rate_heun: {rate_heun}")

        delta_rxn = rate_heun * delta_time      # forward reaction - reverse reaction (corrected)

        delta_conc = {species: (stoich.vector[species] * delta_rxn)
                                    for species in all_species}

        return (delta_conc, rate_initial)



    @staticmethod
    def analytic_solver_single_rxn(rxn, conc_init :dict, delta_time :float) -> dict:
        """
        Unpack the given reaction's parameters,
        and dispatch to the appropriate analytic solver for its (previously-determined) type and stoichiometry

        :param rxn:         Object of type "SimulationReaction"
        :param conc_init:   A dictionary of initial concentrations for all the species involved
        :param delta_time:  The duration of the single time step to take
        :return:            A dictionary of concentration increments for all the species involved
        """
        stoic = rxn.stoichiometry
        reactants = list(stoic.get_reactant_ids(exclude_catalysts=True))    # A list of species id's
        products = list(stoic.get_product_ids(exclude_catalysts=True))      # A list of species id's

        # Dispatch
        match rxn.analytic_solution_family:

            case "ONE_TO_ONE":
                # EXAMPLES:  R -> P  or  R <-> P

                r = reactants[0]          # EXAMPLE: "R"
                p = products[0]           # EXAMPLE: "P"

                R0 = conc_init[r]
                P0 = conc_init[p]
                # Compute the increment of P
                if rxn.model.reversible:
                    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_reversible(kF=rxn.model.kF, kR=rxn.model.kR,
                                                                                           A0=R0, P0=P0, t=delta_time)
                else:
                    delta_p = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(kF=rxn.model.kF,
                                                                                             R0=R0, t=delta_time)

                # Work out the stoichiometry for all the species
                return stoic.compute_concentration_increments(species_id=p, delta_conc=delta_p)


            case "TWO_DISTINCT_TO_ONE":
                # Synthesis A + B <-> P or its irreversible counterpart

                a = reactants[0]            # EXAMPLE: "A"
                b = reactants[1]            # EXAMPLE: "B"
                p = products[0]             # EXAMPLE: "P"
                a0 = conc_init[a]
                b0 = conc_init[b]
                p0 = conc_init[p]

                # Compute the increment of P
                if rxn.model.reversible:    # A + B <-> P
                    delta_p = AnalyticReactionSolver.exact_advance_synthesis_reversible(kF=rxn.model.kF, kR=rxn.model.kR,
                                                            A0=a0, B0=b0, P0=p0, t=delta_time)
                else:                       # Irreversible A + B -> P
                    delta_p = AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=rxn.model.kF,
                                                            A0=a0, B0=b0, P0=p0, t=delta_time)

                # Work out the stoichiometry for all the species
                increment_dict_single_rxn = stoic.compute_concentration_increments(species_id=p, delta_conc=delta_p)

                return increment_dict_single_rxn


            case "TWO_IDENTICAL_TO_ONE":
                # 2 A <-> P,  or its irreversible counterpart

                a = reactants[0]             # EXAMPLE: "A"
                p = products[0]              # EXAMPLE: "P"
                a0 = conc_init[a]
                p0 = conc_init[p]

                # Compute the increment of P
                if rxn.model.reversible:    # 2 A <-> P
                    delta_p = AnalyticReactionSolver.exact_advance_homodimerization_reversible(kF=rxn.model.kF, kR=rxn.model.kR,
                                                            A0=a0, P0=p0, t=delta_time)
                else:                       # Irreversible 2 A -> P
                    delta_p = AnalyticReactionSolver.exact_advance_homodimerization_irreversible(kF=rxn.model.kF,
                                                            A0=a0, t=delta_time)

                # Work out the stoichiometry for all the species
                return stoic.compute_concentration_increments(species_id=p, delta_conc=delta_p)


            case "ONE_TO_TWO_DISTINCT" :
                # Decomposition X <-> Y + Z, or its irreversible counterpart

                x = reactants[0]        # EXAMPLE: "X"
                y = products[0]         # EXAMPLE: "Y"
                z = products[1]         # EXAMPLE: "Z"
                x0 = conc_init[x]
                y0 = conc_init[y]
                z0 = conc_init[z]

                # Compute the increment of Y
                if rxn.model.reversible:    # X <-> Y + Z
                    delta_y = AnalyticReactionSolver.exact_advance_decomposition_reversible(
                                                        kF=rxn.model.kF, kR=rxn.model.kR,
                                                        X0=x0, Y0=y0, Z0=z0, t=delta_time)
                    # Work out the stoichiometry for all the species
                    return stoic.compute_concentration_increments(species_id=y, delta_conc=delta_y)

                else:                       # Irreversible X -> Y + Z
                    delta_y = AnalyticReactionSolver.exact_advance_decomposition_irreversible(kF=rxn.model.kF,
                                                                                              R0=x0, t=delta_time)
                    # Work out the stoichiometry for all the species
                    return stoic.compute_concentration_increments(species_id=y, delta_conc=delta_y)


            case "ONE_TO_TWO_IDENTICAL":
                # Decomposition   X <-> 2 Y,  or its irreversible counterpart

                x = reactants[0]         # EXAMPLE: "X"
                y = products[0]          # EXAMPLE: "Y"
                x0 = conc_init[x]
                y0 = conc_init[y]

                # Compute the increment of Y
                if rxn.model.reversible:    # X <-> 2 Y
                    delta_y = AnalyticReactionSolver.exact_advance_homodimer_dissociation_reversible(
                                                        kF=rxn.model.kF, kR=rxn.model.kR,
                                                        X0=x0, Y0=y0, t=delta_time)
                    # Work out the stoichiometry for all the species
                    return stoic.compute_concentration_increments(species_id=y, delta_conc=delta_y)

                else:                       # Irreversible X -> 2 Y
                    delta_y = AnalyticReactionSolver.exact_advance_homodimer_dissociation_irreversible(
                                                        kF=rxn.model.kF, X0=x0, t=delta_time)

                    # Work out the stoichiometry for all the species
                    return stoic.compute_concentration_increments(species_id=y, delta_conc= delta_y)


            case _:
                raise Exception(f"analytic_solver_single_rxn(): no exact analytic solution "
                                f"is currently implemented for reactions of type {rxn.analytic_solution_family}")
