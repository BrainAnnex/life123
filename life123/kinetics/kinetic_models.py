from __future__ import annotations      # To facilitate type annotations
import math


class OrderedBiBi_Model:
    pass

class PingPongBiBi_Model:
    pass




################################################################################


class Custom_Model:
    name = "custom"
    supports_equilibrium_constant = True


    def __init__(self, stoichiometry):
        self.kF: float | None = None
        self.kR: float | None = None
        self.K: float | None = None
        self.reversible: bool = False   # Model metadata/state
        self.rate_function = None

        self.derived_pars : set[str] = set()    # Set of names of parameters that were DERIVED - i.e.
                                                # not directly supplied by the user
        self.stoichiometry = stoichiometry



    def __str__(self):
        return f"Custom_Model object.  Parameters: {self.get_parameters()}"



    def get_parameters(self) -> dict:
        """
        Return the model's parameters
        :return:
        """
        # TODO: maybe take out "reversible", and implement is_reversible() instead??
        return {"kF": self.kF, "kR": self.kR, "K": self.K, "rate_function": self.rate_function,
                "reversible": self.reversible}



    def set_parameters(self, parameters :dict, derived_pars=None) -> None:
        """
        Validate and set the passed kinetic parameters,
        as well as any others derivable from them.

        Any existing values will be updated as applicable

        :param parameters:
        :param derived_pars:
        :return:                None
        """
        if derived_pars:
            self.derived_pars |= derived_pars   # Set union



        # --------------------------------------------------------------
        # 1. Merge current state with supplied values
        # --------------------------------------------------------------

        values = {
            "kF": self.kF,
            "kR": self.kR,
            "K": self.K,
            "rate_function": self.rate_function
        }

        values.update(parameters)


        # --------------------------------------------------------------
        # 2. Validate values
        # --------------------------------------------------------------

        for name in ("kF", "kR"):
            value = values[name]

            if value is None:
                continue

            if not isinstance(value, (int, float)):
                raise TypeError(f"Custom_Model.set_parameters(): `{name}` must be a number or None; value passed was of type {type(value)}")

            if value < 0:
                raise ValueError(f"Custom_Model.set_parameters(): `{name}` must be non-negative; value passed was {value}")


        K = values["K"]

        if K is not None:
            if not isinstance(K, (int, float)) or math.isnan(K):
                raise TypeError(f"Custom_Model.set_parameters(): `K` must be a number or None or math.inf; value passed was of type {type(K)}")

            if K < 0:
                raise ValueError(f"Custom_Model.set_parameters(): `K` must be non-negative; value passed was {K}")      # # +inf is explicitly allowed


        # --------------------------------------------------------------
        # 3. Resolve what can be resolved
        # --------------------------------------------------------------

        kF = values["kF"]
        kR = values["kR"]


        # ---- kF + kR known: derive K (and check consistency with the given K, if applicable) -------------------

        if (kF is not None) and (kR is not None):

            derived_K = None

            if kF > 0 and kR > 0:
                derived_K = kF / kR

            elif kF > 0 and kR == 0:
                derived_K = math.inf

            if K is None:
                K = derived_K
                self.derived_pars.add("K")  # add an element to a set

            elif not (math.isclose(K, derived_K)
                      or (math.isinf(K) and math.isinf(derived_K))
                     ):
                raise ValueError(
                    f"Custom_Model.set_parameters(): Inconsistent kinetic parameters: "
                    f"kF={kF}, kR={kR}, K={K}, derived_K={derived_K}"
                )


        # ---- kF + K known: derive kR (and check consistency with the given kR, if applicable) -------------------

        elif (kF is not None) and (K is not None):

            if K > 0 and math.isfinite(K):
                kR = kF / K
                self.derived_pars.add("kR")  # add an element to a set

            elif K == 0:
                if kF > 0:
                    raise ValueError(
                        f"Custom_Model.set_parameters(): Inconsistent kinetic parameters: "
                        f"kF={kF} cannot coexist with K=0"
                    )

                # kF == 0, K == 0:
                # kR is not uniquely determined.
                kR = None

            else:
                # K == + infinity
                if kF > 0:
                    kR = 0.0
                else:
                    # kF == 0, K == infinity is impossible:
                    # 0 / 0 is undefined.
                    raise ValueError("Custom_Model.set_parameters(): K=inf is inconsistent with kF=0")



        # ---- kR + K known: derive kF -------------------------------

        elif (kR is not None) and (K is not None):

            if K > 0 and math.isfinite(K):
                kF = kR * K
                self.derived_pars.add("kF")  # add an element to a set

            elif K == 0:
                if kR > 0:
                    kF = 0.0
                else:
                    # kR == 0, K == 0:
                    # 0 / 0 is undefined.
                    raise ValueError("Custom_Model.set_parameters(): K=0 is inconsistent with kR=0")

            else:
                # K == + infinity
                if kR > 0:
                    raise ValueError(f"Custom_Model.set_parameters(): K=inf is inconsistent with kR={kR}")

                # kR == 0, K == +inf:
                # kF can be any positive value, so it cannot
                # be uniquely derived.
                kF = None


        # --------------------------------------------------------------
        # Commit only after everything succeeds
        # --------------------------------------------------------------

        self.kF = kF
        self.kR = kR
        self.K = K
        self.rate_function = values["rate_function"]

        self.reversible = True if (self.kR is not None and self.kR > 0) else False
        self.derived_pars.add("reversible")  # add an element to a set



    def rate(self, conc_dict :dict) -> float:
        """
        For the specified reaction and its species concentrations,
        determine the instantaneous reaction's "rate" (aka "velocity"),
        i.e. its "forward rate" minus its "reverse rate",
        at the current system state.

        :param conc_dict:   A dict mapping species id's to their concentrations,
                                for all the chemicals involved in this reaction
                                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}
        :return:            The instantaneous reaction's "rate" (aka "velocity"),
                                at the above concentration
        """
        function_to_call = self.rate_function
        assert function_to_call is not None, \
            "Custom_Model.rate(): no kinetic rate function was provide for this reaction.  " \
            "Use set_parameters({'rate_function': YOUR_FUNCTION_NAME}) to specify one"

        #print(f"Custom_Model.rate() - function being invoked to determine the reaction's rate: `{function_to_call.__name__}()`")

        return function_to_call(stoichiometry = self.stoichiometry,
                                kinetic_parameters = {"kF": self.kF, "kR": self.kR},
                                conc_dict = conc_dict)             # Carry out the invocation of the custom function call



    @staticmethod
    def kinetic_rate_first_order(stoichiometry,
                                 kinetic_parameters :dict,
                                 conc_dict :dict) -> float:
        """
        Meant as a sample function for the `rate_function` parameter of the "Custom_Model" reaction model.

        If the reactions isn't elementary, this is a HYPOTHETICAL scenario (mostly for testing and analysis)
        where the reaction is first order in EACH of the reactants and EACH of products - REGARDLESS
        of their stoichiometric coefficients
        """
        kF = kinetic_parameters.get("kF")
        kR = kinetic_parameters.get("kR")
        reversible = True if kR else False

        reactants = stoichiometry.get_reactant_ids()
        products  = stoichiometry.get_product_ids()

        forward_rate = kF        # The initial multiplicative factor
        for r in reactants:
            # Process all the reactants; the reaction order is always taken to be 1
            conc = conc_dict[r]
            forward_rate *= conc

        if not reversible:
            return forward_rate

        reverse_rate = kR        # The initial multiplicative factor
        for p in products:
            # Process all the reaction products; the reaction order is always taken to be 1
            conc = conc_dict[p]
            reverse_rate *= conc

        return forward_rate - reverse_rate
