from __future__ import annotations      # To facilitate type annotations
import math



class MassAction_Model:
    """
    Caution: generally speaking, this is NOT a valid kinetic modeling
             for any reaction that isn't elementary
    """

    name = "mass action"
    supports_equilibrium_constant = True


    def __init__(self, stoichiometry):
        """

        :param stoichiometry:   Object of type "Stoichiometry"
        """
        self.kF: float | None = None
        self.kR: float | None = None
        self.K_c: float | None = None   # Note: all references to kinetic "K" were changed to "K_c" (See https://goldbook.iupac.org/terms/view/E02177)

        self.reversible: bool = False   # Model metadata/state

        self.derived_pars : set[str] = set()    # Set of names of parameters that were DERIVED - i.e.
                                                # not directly supplied by the user
        self.stoichiometry = stoichiometry



    def __str__(self):
        return f"MassAction_Model object.  Parameters: {self.get_parameters()}"



    def get_parameters(self) -> dict:
        """
        Return the model's parameters
        :return:    A dictionary with the model's parameters
        """
        # TODO: maybe take out "reversible", and implement is_reversible() instead??
        return {"kF": self.kF, "kR": self.kR, "K_c": self.K_c, "reversible": self.reversible}



    def reset_parameters(self, parameters :dict, derived_pars=None) -> None:
        """
        Clear all parameters, and then set the passed ones

        :param parameters:
        :param derived_pars:
        :return:
        """
        # TODO: test
        self.kF  = None
        self.kR = None
        self.K_c = None
        self.reversible = False
        self.derived_pars = set()

        self.set_parameters(parameters, derived_pars=derived_pars)



    def set_parameters(self, parameters :dict, derived_pars=None) -> None:
        """
        Validate and set the passed kinetic parameters,
        as well as any others derivable from them.

        Also set any other parameter that may be derivable from the existing ones.

        Any existing values will be updated as applicable.
        Unaffected values will be left unchanged.

        :param parameters:      A dictionary with parameters we want to set (over-write, if applicable)
        :param derived_pars:    [OPTIONAL] Set of names of parameters that were derived
                                    (i.e. not passed by the user)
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
            "K_c": self.K_c,
        }

        values.update(parameters)


        # --------------------------------------------------------------
        # 2. Validate the tentatively-updated values
        # --------------------------------------------------------------

        for name in ("kF", "kR"):
            value = values[name]

            if value is None:
                continue

            if not isinstance(value, (int, float)):
                raise TypeError(f"set_parameters(): `{name}` must be a number or None; value passed was of type {type(value)}")

            if value < 0:
                raise ValueError(f"set_parameters(): `{name}` must be non-negative; value passed was {value}")


        K_c = values["K_c"]

        if K_c is not None:
            if not isinstance(K_c, (int, float)) or math.isnan(K_c):
                raise TypeError(f"set_parameters(): `K` must be a number or None or math.inf; value passed was of type {type(K_c)}")

            if K_c < 0:
                raise ValueError(f"set_parameters(): `K` must be non-negative; value passed was {K_c}")      # # +inf is explicitly allowed


        # --------------------------------------------------------------
        # 3. Resolve what can be resolved
        # --------------------------------------------------------------

        kF = values["kF"]
        kR = values["kR"]


        # 1. ---- kF + kR known: derive K_c (and check consistency with the given K_c, if applicable) -------------------

        if (kF is not None) and (kR is not None):

            derived_K = None

            if kF > 0 and kR > 0:
                derived_K = kF / kR

            elif kF > 0 and kR == 0:
                derived_K = math.inf

            if K_c is None:
                K_c = derived_K
                self.derived_pars.add("K_c")  # add an element to a set

            elif not (math.isclose(K_c, derived_K)
                      or (math.isinf(K_c) and math.isinf(derived_K))
                     ):
                raise ValueError(
                    f"MassAction_Model.set_parameters(): Inconsistent kinetic parameters: "
                    f"kF={kF}, kR={kR}, K={K_c}, derived_K={derived_K}"
                )


        # 2. ---- kF + K_c known: derive kR (and check consistency with the given kR, if applicable) -------------------

        elif (kF is not None) and (K_c is not None):

            if K_c > 0 and math.isfinite(K_c):
                kR = kF / K_c
                self.derived_pars.add("kR")  # add an element to a set

            elif K_c == 0:
                if kF > 0:
                    raise ValueError(
                        f"MassAction_Model.set_parameters(): Inconsistent kinetic parameters: "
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
                    raise ValueError("set_parameters(): K=inf is inconsistent with kF=0")


        # 3. ---- kR + K_c known: derive kF -------------------------------

        elif (kR is not None) and (K_c is not None):

            if K_c > 0 and math.isfinite(K_c):
                kF = kR * K_c
                self.derived_pars.add("kF")  # add an element to a set

            elif K_c == 0:
                if kR > 0:
                    kF = 0.0
                else:
                    # kR == 0, K == 0:
                    # 0 / 0 is undefined.
                    raise ValueError("MassAction_Model.set_parameters(): K=0 is inconsistent with kR=0")

            else:
                # K == + infinity
                if kR > 0:
                    raise ValueError(f"MassAction_Model.set_parameters(): K=inf is inconsistent with kR={kR}")

                # kR == 0, K == +inf:
                # kF can be any positive value, so it cannot
                # be uniquely derived.
                kF = None


        # --------------------------------------------------------------
        # Commit only after everything succeeds
        # --------------------------------------------------------------

        self.kF = kF
        self.kR = kR
        self.K_c = K_c

        self.reversible = True if (self.kR is not None and self.kR > 0) else False
        self.derived_pars.add("reversible")  # add an element to a set



    @staticmethod
    def _harmonize_parameters(
            kF: float | None,
            kR: float | None,
            K_c: float | None) -> tuple[dict, str | None]:
        """
        Harmonize the three kinetic parameters.

        If one or none of the arguments are passed, nothing can be derived.
        If two are passed, determine the third one, where possible.
        If all three are passed, check their consistency.

        In all cases, return all their values (passed or derived) in a dictionary.

        If any value is derived (at most one can be derived, also return its name

        :param kF:
        :param kR:
        :param K_c:
        :return:    A pair:
                      1. Dictionary with the resolved "kF", "kR", and "K_c"
                      2. Name of the derived parameter ("kF", "kR", or "K_c"),
                         or None if no parameter was derived
        """

        derived_parameter = None

        # --------------------------------------------------------------
        # SCENARIO 1. ---- kF + kR known: derive K_c
        #                         (and check consistency, if applicable)
        # --------------------------------------------------------------

        if (kF is not None) and (kR is not None):

            if kF == 0 and kR == 0:
                raise ValueError(
                    "MassAction_Model._harmonize_parameters(): "
                    "Both kF and kR cannot be zero. "
                    "At least one rate constant must be positive."
                )

            derived_K_c = kF / kR if kR > 0 else math.inf

            if K_c is None:
                K_c = derived_K_c
                derived_parameter = "K_c"

            elif not (
                math.isclose(K_c, derived_K_c)
                or (math.isinf(K_c) and math.isinf(derived_K_c))
            ):
                raise ValueError(
                    f"MassAction_Model._harmonize_parameters(): "
                    f"Inconsistent kinetic parameters: "
                    f"kF={kF}, kR={kR}, K_c={K_c}, derived_K_c={derived_K_c}"
                )


        # --------------------------------------------------------------
        # SCENARIO 2. ---- kF + K_c known: derive kR
        #                           (and check consistency, if applicable)
        # --------------------------------------------------------------

        elif (kF is not None) and (K_c is not None):

            if K_c > 0 and math.isfinite(K_c):
                kR = kF / K_c       # Note: if kF=0, this will lead to both kF and kR to be zero;
                                    #       this will get flagged as an error below, during the "final check"
                derived_parameter = "kR"

            elif K_c == 0:
                if kF > 0:
                    raise ValueError(
                        f"MassAction_Model._harmonize_parameters(): "
                        f"Inconsistent kinetic parameters: "
                        f"kF={kF} cannot coexist with K_c=0"
                    )

                # kF == 0, K_c == 0:
                # kR cannot be uniquely determined.
                kR = None

            else:
                # K_c == + infinity
                if kF > 0:
                    kR = 0.0
                    derived_parameter = "kR"

                else:
                    # kF == 0, K_c == infinity is impossible.
                    raise ValueError(
                        "MassAction_Model._harmonize_parameters(): "
                        "K_c=inf is inconsistent with kF=0"
                    )


        # --------------------------------------------------------------
        # SCENARIO 3. ---- kR + K_c known: derive kF
        #                           (and check consistency, if applicable)
        # --------------------------------------------------------------

        elif (kR is not None) and (K_c is not None):

            if K_c > 0 and math.isfinite(K_c):
                kF = kR * K_c       # Note: if kR=0, this will lead to both kF and kR to be zero;
                                    #       this will get flagged as an error below, during the "final check"
                derived_parameter = "kF"

            elif K_c == 0:
                if kR > 0:
                    kF = 0.0
                    derived_parameter = "kF"

                else:
                    # kR == 0, K_c == 0:
                    # No valid kF can satisfy this combination.
                    raise ValueError(
                        "MassAction_Model._harmonize_parameters(): "
                        "K_c=0 is inconsistent with kR=0"
                    )

            else:
                # K_c == + infinity
                if kR > 0:
                    raise ValueError(
                        f"MassAction_Model._harmonize_parameters(): "
                        f"K_c=inf is inconsistent with kR={kR}"
                    )

                # kR == 0, K_c == +infinity:
                # kF cannot be uniquely determined.
                kF = None


        # --------------------------------------------------------------
        # Final consistency check
        # --------------------------------------------------------------

        # This also catches cases where deriving the third parameter
        # would result in both rate constants being zero.
        if kF == 0 and kR == 0:
            raise ValueError(
                "MassAction_Model._harmonize_parameters(): "
                "Both kF and kR cannot be zero. "
                "At least one rate constant must be positive."
            )


        return (
            {"kF": kF, "kR": kR, "K_c": K_c},
            derived_parameter
        )



    def rate(self, conc_dict :dict) -> float:
        """
        For this reaction and the species concentrations,
        determine the instantaneous reaction's "rate" (aka "velocity"),
        i.e. its "forward rate" minus its "reverse rate",
        at the current system state.

        For the "mass action" model, the reaction's kinetics
        follow the familiar "Rate Laws",
        with the order of the reaction with respect to its reactant and products
        equals their respective stoichiometric coefficients.

        For example, if the reaction is aA + bB <-> pP + qQ,
        then this function returns:  kF [P]^p [Q]^q - kR [A]^a [B]^b

        :param conc_dict:   A dict mapping species id's to their concentrations,
                                for all the chemicals involved in this reaction
                                EXAMPLE:  {"B": 1.5, "F": 31.6, "D": 19.9}
        :return:            The instantaneous reaction's "rate" (aka "velocity"),
                                at the above concentration
        """
        reactant_terms = self.stoichiometry.get_reactant_list()
        product_terms  = self.stoichiometry.get_product_list()

        kF = 0 if self.kF is None else self.kF
        kR = 0 if self.kR is None else self.kR

        forward_rate = kF        # The initial multiplicative factor
        for order, reactant_id in reactant_terms:     # The stoichiometry coeff. of each reactant is taken to be its reaction order
            conc = conc_dict.get(reactant_id)
            assert conc is not None, \
                f"MassAction_Model.rate(): missing concentration value for reactant species`{reactant_id}`"
            forward_rate *= conc ** order       # Raise to power

        if kR == 0:
            return forward_rate                 # If there's no reverse reaction (i.e., if reaction is irreversible)

        reverse_rate = kR        # The initial multiplicative factor
        for order, product_id in product_terms:      # The stoichiometry coeff. of each product is taken to be its reaction order
            conc = conc_dict.get(product_id)
            assert conc is not None, \
                f"MassAction_Model.rate(): missing concentration value for product species `{product_id}`"
            reverse_rate *= conc ** order       # Raise to power

        return forward_rate - reverse_rate
