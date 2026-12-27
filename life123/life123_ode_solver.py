import numpy as np
from typing import Tuple
from life123.analytic_reaction_solver import AnalyticReactionSolver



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


class Life123_ODE_Solver:
    """
    Native Life123 solvers:
        Forward Euler, Heun, and Analytic,
    with chemistry-aware time-step handling, including step rejection
    and automatic retry when variable-step operation is enabled.
    """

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


