from __future__ import annotations      # To facilitate type annotations
import math
import numpy as np



class MichaelisMenten_Model:
    """
    Coarse-grained model based on the Michaelis-Menten mechanism:
        E + S <-> ES* -> E + P

    The intermediate ES* is NOT represented as a separate state variable;
    its concentration is eliminated algebraically through a
    quasi-steady-state approximation.

    This model is primarily intended for situations where the
    available kinetic parameters are kM (Michaelis constant) and
    kcat (catalytic rate constant), while the underlying mechanistic
    rate constants k1_F, k1_R and k2_F are unknown or are deliberately
    not being modeled explicitly.


    ENZYME -
    The enzyme species supplied to this model always represents the
    TOTAL concentration of active enzyme (free + bound):
        E_total = [E_free] + [ES*]
    It therefore does NOT represent the instantaneous concentration
    of free enzyme.

    SUBSTRATE -
    The interpretation of the supplied substrate concentration depends
    on the selected formulation:

    1 - Classical Michaelis-Menten (parameter `use_morrison=False`):
      The substrate concentration represents FREE substrate [S],
      as used in the classical Michaelis-Menten rate equation.

      In this approximation, the enzyme-bound fraction of substrate
      is assumed to be negligible, so free substrate approximates
      the total unconverted substrate concentration.

    2 - Morrison / total-QSSA  (`use_morrison=True`):
      The substrate concentration represents TOTAL unconverted
      substrate:
          S_total = [S_free] + [ES*]

      The enzyme-bound fraction is accounted for algebraically,
      using the total concentrations of substrate and enzyme.


    Both formulations eliminate the explicit dynamics of ES*.
    Neither reproduces the initial transient of intermediate formation.
    For situations where these transient dynamics matter, the
    underlying two-reaction mechanism should be simulated explicitly.


    The CLASSICAL standard quasi-steady-state approximation (sQSSA),
    under which the intermediate ES* rapidly approaches a quasi-steady state
    following an initial transient,
    is generally most appropriate when:
        epsilon = E_total / (S0 + kM)   << 1
    where S0 is the initial substrate concentration, and no
    enzyme-substrate complex is initially present.

    The MORRISON formulation can be useful when enzyme binding
    sequesters a significant fraction of the total substrate pool.
    This model relaxes the free-substrate approximation, but does not
    automatically guarantee the validity of the quasi-steady-state
    treatment.

    Is it worthwhile to use the Morrison formulation?  The advisory function
    recommend_morrison() provides a suggestion, and the reasoning behind.


    See also:
        * Segel (1988), On the Validity of the Steady State Assumption of Enzyme Kinetics
            https://perso.ens-lyon.fr/russell.harmer/AIV/1988_Segel.pd

        * Eilertsen, Schnell & Walcher (2024), The unreasonable effectiveness of the total quasi-steady state approximation, and its limitations.
            https://pubmed.ncbi.nlm.nih.gov/38423205/
    """
    name = "Michaelis-Menten"
    supports_equilibrium_constant = False


    def __init__(self, stoichiometry):

        self.kM: float|None = None      # "Michaelis constant"
        self.kcat: float|None = None    # "Catalytic rate constant"
                                        #  aka "Turnover number"

        # The three mechanistic constants
        self.k1_F: float|None = None
        self.k1_R: float|None = None
        self.k2_F: float|None = None

        self.use_morrison: bool = False         # When True, an alternate method is used to compute the rate;
                                                # meant for situation with a high enzyme concentration

        self.derived_pars : set[str] = set()    # Set of names of parameters that were DERIVED - i.e.
                                                # not directly supplied by the user.
                                                # Note: `derived_pars` describes the currently derived values,
                                                #       rather than merely recording historical events.
                                                #       For instance, if kM was derived originally but the user subsequently supplies kM explicitly,
                                                #       it ceases to be marked as derived.  TODO: verify - and also for "mass action"
        self.stoichiometry = stoichiometry

        if (number_enzymes := len(stoichiometry.catalysts)) != 1:
            if number_enzymes == 0:
                raise Exception(f"MichaelisMenten_Model instantiation: "
                                f"Missing enzyme in reaction {stoichiometry.standard_chemical_formula()}")
            else:
                raise Exception(f"MichaelisMenten_Model instantiation: Too many enzymes ({len(stoichiometry.catalysts)}) "
                                f"in reaction {stoichiometry.standard_chemical_formula()}")

        self.E = stoichiometry.catalysts[0]     # Species ID of the enzyme;
                                                # it represents the total active enzyme for this coarse-grained model,
                                                # not mechanistic free enzyme

        reactants = stoichiometry.get_reactant_ids(exclude_catalysts=True)
        assert len(reactants) == 1, \
            f"MichaelisMenten_Model instantiation: Incorrect number of reactants " \
            f"in reaction {stoichiometry.standard_chemical_formula()}"

        products = stoichiometry.get_product_ids(exclude_catalysts=True)
        assert len(products) == 1, \
            f"MichaelisMenten_Model instantiation: Incorrect number of products " \
            f"in reaction {stoichiometry.standard_chemical_formula()}"

        (self.S, ) = reactants  # Unpack
        (self.P, ) = products   # Unpack



    def __str__(self):
        return f"MichaelisMenten_Model object.  Parameters: {self.get_parameters()}"



    def get_parameters(self) -> dict:
        """
        Return the model's parameters
        :return:    A dictionary with the model's parameters
        """
        return {
            "kM": self.kM,
            "kcat": self.kcat,
            "k1_F": self.k1_F,
            "k1_R": self.k1_R,
            "k2_F": self.k2_F,
            "use_morrison": self.use_morrison,
            "Substrate": self.S,
            "Enzyme": self.E,
            "Product": self.P
        }



    def set_parameters(self, parameters: dict, derived_pars=None) -> None:
        """
        Validate and set the passed kinetic parameters,
        as well as any others derivable from them,
        i.e. merge current state with supplied values.

        Any existing values will be updated as applicable.
        Unaffected values will be left unchanged.

        :param parameters:      A dictionary with parameters we want to set
                                (over-write, if applicable)
        :param derived_pars:    [OPTIONAL] Set of names of parameters that were derived
                                externally (i.e. not directly supplied by the user)
        :return:                None
        """
        # TODO: maybe give an advisory about the presence (NOT necessary!), or otherwise,
        #       of the rapid-equilibrium approximation : `k1_reverse >> k2_forward`

        if parameters is None:
            parameters = {}

        ALLOWED_PARAMETERS = {
            "kM", "kcat", "k1_F", "k1_R", "k2_F", "use_morrison"
        }

        unexpected = set(parameters) - ALLOWED_PARAMETERS
        if unexpected:
            raise TypeError(
                f"MichaelisMenten_Model.set_parameters(): "
                f"Unexpected parameter keys: {sorted(unexpected)}"
            )


        # --------------------------------------------------------------
        # 1. Merge current state with supplied values
        # --------------------------------------------------------------

        NUMERIC_PARAMETERS = {"kM", "kcat", "k1_F", "k1_R", "k2_F"}

        values = {
            "kM": self.kM,
            "kcat": self.kcat,
            "k1_F": self.k1_F,
            "k1_R": self.k1_R,
            "k2_F": self.k2_F,
            "use_morrison": self.use_morrison
        }

        # Invalidate previously-derived numerical parameters whenever
        # any numerical kinetic parameter is being updated.
        #
        # They will be re-derived from the remaining known values,
        # if sufficient information is available.

        invalidated_derived = set()

        if set(parameters) & NUMERIC_PARAMETERS:
            invalidated_derived = self.derived_pars & NUMERIC_PARAMETERS

            for name in invalidated_derived:
                if name not in parameters:
                    values[name] = None

        values.update(parameters)


        # --------------------------------------------------------------
        # 2. Validate the tentative values
        # --------------------------------------------------------------

        for name in NUMERIC_PARAMETERS:
            value = values[name]

            if value is None:
                continue

            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise TypeError(
                    f"MichaelisMenten_Model.set_parameters(): "
                    f"`{name}` must be a number or None; "
                    f"value passed was of type {type(value)}"
                )

            if not math.isfinite(value):
                raise ValueError(
                    f"MichaelisMenten_Model.set_parameters(): "
                    f"`{name}` must be finite; value passed was {value}"
                )

            if name in {"kM", "k1_F"}:
                if value <= 0:
                    raise ValueError(
                        f"MichaelisMenten_Model.set_parameters(): "
                        f"`{name}` must be strictly positive; value passed was {value}"
                    )

            elif value < 0:
                raise ValueError(
                    f"MichaelisMenten_Model.set_parameters(): "
                    f"`{name}` must be non-negative; value passed was {value}"
                )

        use_morrison = values["use_morrison"]

        if not isinstance(use_morrison, bool):
            raise TypeError(
                "MichaelisMenten_Model.set_parameters(): "
                "`use_morrison` must be a Boolean"
            )


        # --------------------------------------------------------------
        # 3. Harmonize the kinetic parameters
        # --------------------------------------------------------------

        resolved, newly_derived = self._harmonize_parameters(
            kM=values["kM"],
            kcat=values["kcat"],
            k1_F=values["k1_F"],
            k1_R=values["k1_R"],
            k2_F=values["k2_F"]
        )


        # --------------------------------------------------------------
        # 4. Prepare updated metadata
        # --------------------------------------------------------------

        new_derived_pars = self.derived_pars.copy()

        new_derived_pars.difference_update(invalidated_derived)
        new_derived_pars.difference_update(parameters.keys())

        if derived_pars is not None:
            new_derived_pars.update(derived_pars)

        new_derived_pars.update(newly_derived)


        # --------------------------------------------------------------
        # 5. Commit only after everything succeeds
        # --------------------------------------------------------------

        self.kM = resolved["kM"]
        self.kcat = resolved["kcat"]
        self.k1_F = resolved["k1_F"]
        self.k1_R = resolved["k1_R"]
        self.k2_F = resolved["k2_F"]

        self.use_morrison = use_morrison
        self.derived_pars = new_derived_pars



    @staticmethod
    def _harmonize_parameters(
            kM: float | None,
            kcat: float | None,
            k1_F: float | None,
            k1_R: float | None,
            k2_F: float | None) -> tuple[dict, set[str]]:
        """
        Harmonize the five kinetic parameters.

        Uses the relationships:

            kcat = k2_F
            kM = (k1_R + k2_F) / k1_F

        Derive whatever parameters can be uniquely determined.
        For example, given the three mechanistic constants (k1_F, k1_R and k2_F), it derives both kM and kcat
        Check consistency whenever redundant information is available.

        The resulting parameter combinations are quite flexible:
            Information supplied	What can be derived
            kM, kcat	            k2_F
            k1_F, k1_R, k2_F	    kM, kcat
            kM, kcat, k1_F	        k1_R, k2_F
            kM, kcat, k1_R	        k1_F, k2_F
            kM, k1_F, k1_R	        k2_F, kcat
            All five	            Check consistency

        :return:    A pair:
                      1. Dictionary with all resolved parameters
                      2. Set (possibly empty) of names of newly derived parameters
        """

        derived_pars = set()


        # --------------------------------------------------------------
        # 1. Harmonize kcat and k2_F   [ Use relationship: kcat = k2_F ]
        # --------------------------------------------------------------

        if kcat is not None and k2_F is not None:

            if not math.isclose(kcat, k2_F):
                raise ValueError(
                    "MichaelisMenten_Model._harmonize_parameters(): "
                    f"Inconsistent kinetic parameters: "
                    f"kcat={kcat}, k2_F={k2_F}"
                )

        elif kcat is not None:

            k2_F = kcat
            derived_pars.add("k2_F")

        elif k2_F is not None:

            kcat = k2_F
            derived_pars.add("kcat")


        # --------------------------------------------------------------
        # 2. Harmonize kM and the mechanistic parameters
        #                     [ Use relationship: kM = (k1_R + k2_F) / k1_F ]
        # --------------------------------------------------------------

        if kM is None:

            # All three mechanistic parameters must be known
            # in order to derive kM.

            if all(x is not None for x in (k1_F, k1_R, k2_F)):

                derived_kM = (k1_R + k2_F) / k1_F

                if derived_kM <= 0:     # TODO: this will never apply if we require k1_R and k2_F to both be positive
                    raise ValueError(
                        "MichaelisMenten_Model._harmonize_parameters(): "
                        "Derived kM must be strictly positive"
                    )

                kM = derived_kM
                derived_pars.add("kM")

        else:   # if kM is given

            # Assemble a list of the missing mechanistic parameter, if any
            missing = [
                name for name, value in (
                    ("k1_F", k1_F),
                    ("k1_R", k1_R),
                    ("k2_F", k2_F)
                )
                if value is None
            ]

            # ----------------------------------------------------------
            # If only 1 mechanistic parameters is missing,
            # derive it, if possible
            # ----------------------------------------------------------

            if len(missing) == 1:

                name = missing[0]

                if name == "k1_R":
                    derived_value = kM * k1_F - k2_F

                    if derived_value < 0:
                        if math.isclose(kM * k1_F, k2_F):
                            derived_value = 0.0     # Turn into a zero a value very close to zero
                        else:
                            raise ValueError(
                                "MichaelisMenten_Model._harmonize_parameters(): "
                                "Inconsistent kinetic parameters: "
                                "derived k1_R would be negative"
                            )

                    k1_R = derived_value

                elif name == "k1_F":
                    derived_value = (k1_R + k2_F) / kM

                    if derived_value <= 0:
                        raise ValueError(
                            "MichaelisMenten_Model._harmonize_parameters(): "
                            "Derived k1_F must be strictly positive"
                        )

                    k1_F = derived_value

                elif name == "k2_F":
                    derived_value = kM * k1_F - k1_R

                    if derived_value < 0:
                        if math.isclose(kM * k1_F, k1_R):
                            derived_value = 0.0     # Turn into a zero a value very close to zero
                        else:
                            raise ValueError(
                                "MichaelisMenten_Model._harmonize_parameters(): "
                                "Inconsistent kinetic parameters: "
                                "derived k2_F would be negative"
                            )

                    k2_F = derived_value

                derived_pars.add(name)

            # ----------------------------------------------------------
            # All three mechanistic parameters known:
            # check consistency with kM
            # ----------------------------------------------------------

            elif len(missing) == 0:

                derived_kM = (k1_R + k2_F) / k1_F

                if not math.isclose(kM, derived_kM):
                    raise ValueError(
                        "MichaelisMenten_Model._harmonize_parameters(): "
                        f"Inconsistent kinetic parameters: "
                        f"passed kM={kM}, derived kM={derived_kM}"
                    )


        # --------------------------------------------------------------
        # 3. Final harmonization of kcat and k2_F
        #
        # This is needed because k2_F may have been derived in step 2.
        # Only needs to be performed if k2_F is present
        # --------------------------------------------------------------

        if k2_F is not None:
            if kcat is None:
                kcat = k2_F
                derived_pars.add("kcat")

            else:
                if not math.isclose(kcat, k2_F):
                    raise ValueError(
                        "MichaelisMenten_Model._harmonize_parameters(): "
                        f"Inconsistent kinetic parameters: "
                        f"kcat={kcat}, k2_F={k2_F}"
                    )


        return (
            {
                "kM": kM,
                "kcat": kcat,
                "k1_F": k1_F,
                "k1_R": k1_R,
                "k2_F": k2_F
            },
            derived_pars
        )




    def recommend_michaelis_menten(
            self,
            conc: dict,
            epsilon_threshold: float = 0.10
    ) -> bool:
        """
        Provide an advisory on whether the standard Michaelis-Menten
        formulation (standard quasi-steady-state approximation, sQSSA)
        is likely to be appropriate.

        The assessment uses the dimensionless indicator:

            epsilon = E_total / (S_total + kM)

        A recommendation to use standard Michaelis-Menten kinetics is
        made when epsilon is below `epsilon_threshold`.

        The commonly suggested criterion is epsilon << 1.
        A threshold of 0.10 is used by default as a practical heuristic.

        This criterion assumes the conventional initial conditions:
        free enzyme and free substrate are initially present, with no
        pre-existing enzyme-substrate complex ES*.

        IMPORTANT: This is a heuristic, not a guarantee of accuracy.
                   Also, this is an experimental advisory function, not fully validated.

        :param conc:
                Dictionary of initial species concentrations.
                The entries for the substrate ("S") and enzyme ("E")
                represent TOTAL concentrations:
                    S_total = [S] + [ES*]
                    E_total = [E] + [ES*]

                With no initially populated ES*, these correspond
                to the initial free substrate and enzyme concentrations.

        :param epsilon_threshold:
                Upper bound for epsilon below which standard
                Michaelis-Menten kinetics is recommended.
                Default: 0.10

        :return:
                True if standard Michaelis-Menten kinetics is recommended;
                False otherwise.
        """
        # TODO: further scrutinize
        print("CAUTION: this is an experimental advisory function, not fully validated")

        # --------------------------------------------------------------
        # 1. Validate the inputs
        # --------------------------------------------------------------

        if self.kM is None:
            raise ValueError(
                "MichaelisMenten_Model.recommend_michaelis_menten(): "
                "The Michaelis constant kM must be specified first."
            )

        if not isinstance(conc, dict):
            raise TypeError(
                "MichaelisMenten_Model.recommend_michaelis_menten(): "
                "`conc` must be a dictionary."
            )

        try:
            S_tot = conc[self.S]
            E_tot = conc[self.E]
        except KeyError as e:
            raise KeyError(
                "MichaelisMenten_Model.recommend_michaelis_menten(): "
                f"Missing concentration for species {e.args[0]!r}."
            ) from e

        for name, value in (
            ("S_total", S_tot),
            ("E_total", E_tot),
            ("epsilon_threshold", epsilon_threshold),
            ("kM", self.kM)
        ):
            if isinstance(value, bool) or not isinstance(
                    value, (int, float, np.integer, np.floating)):
                raise TypeError(
                    f"{name} must be numeric; received {type(value)}."
                )

            if not math.isfinite(value):
                raise ValueError(f"{name} must be finite.")

        S_tot = float(S_tot)
        E_tot = float(E_tot)
        kM = float(self.kM)
        threshold = float(epsilon_threshold)

        if S_tot < 0 or E_tot < 0:
            raise ValueError(
                "Total substrate and enzyme concentrations "
                "must be non-negative."
            )

        if kM <= 0:
            raise ValueError("kM must be strictly positive.")

        if not 0 < threshold < 1:
            raise ValueError(
                "`epsilon_threshold` must be strictly between 0 and 1."
            )

        # --------------------------------------------------------------
        # 2. Compute the dimensionless sQSSA indicator
        # --------------------------------------------------------------

        epsilon = E_tot / (S_tot + kM)

        # --------------------------------------------------------------
        # 3. Make the recommendation
        # --------------------------------------------------------------

        recommend = epsilon < threshold

        # --------------------------------------------------------------
        # 4. Print a friendly explanation
        # --------------------------------------------------------------

        print("\nMICHAELIS-MENTEN MODEL: sQSSA ADVISORY")
        print("=" * 38)

        print("\nSupplied initial concentrations:")
        print(f"  Total substrate (S_total) : {S_tot:.4g} M")
        print(f"  Total enzyme   (E_total) : {E_tot:.4g} M")
        print(f"  Michaelis constant (kM)  : {kM:.4g} M")

        print("\nDimensionless indicator:")
        print("  epsilon = E_total / (S_total + kM)")
        print(f"          = {E_tot:.4g} / ({S_tot:.4g} + {kM:.4g})")
        print(f"          = {epsilon:.4g}")

        print(f"\nDecision threshold         : {threshold:.2f}")

        print("\nInterpretation:")

        if recommend:
            print(
                "  The dimensionless indicator is sufficiently small."
            )
            print(
                "  This suggests that the standard quasi-steady-state approximation is appropriate: \n"
                "  the enzyme-substrate complex can establish its quasi-steady-state concentration "
                "while sequestering only a small fraction of the initial substrate pool."
            )
            print(
                "  The standard Michaelis-Menten approximation is "
                "therefore expected to be a reasonable description "
                "of the reaction."
            )
            print(
                "\n  RECOMMENDATION: Standard Michaelis-Menten "
                "kinetics is a reasonable choice."
            )

        else:
            print(
                "  The dimensionless indicator is not sufficiently small."
            )
            print(
                "  The initial transient associated with ES* formation "
                "may have a significant effect on substrate concentration."
            )
            print(
                "  The standard quasi-steady-state approximation "
                "may therefore be insufficiently accurate."
            )
            print(
                "\n  RECOMMENDATION: Consider explicitly simulating "
                "the enzyme-substrate mechanism. "
                "The total-QSSA (Morrison) formulation may also be worth evaluating, "
                "provided its own applicability is established."
            )

        print(
            "\n  IMPORTANT: This is a heuristic based on initial "
            "concentrations and kM. It is not a universal guarantee "
            "of accuracy, nor does it assess every assumption "
            "underlying the Michaelis-Menten model."
        )

        return recommend



    def compute_vmax(self, E_tot :float) -> float:
        """

        :param E_tot:
                The total concentration of active enzyme available to this reaction
                (corresponding to [E] + [ES*] in the underlying mechanistic model)
        :return:
                Maximum reaction rate (Vmax) for the supplied total
                enzyme concentration, calculated as kcat * E_tot
        """
        return self.kcat * E_tot



    def rate(self, conc_dict: dict) -> float:
        """
        Compute the instantaneous reaction rate,
        for the current species concentrations.

        Uses classical Michaelis-Menten kinetics by default.
        When `use_morrison=True`, uses the Morrison (total-QSSA)
        formulation instead.

        In either model, the enzyme concentration represents TOTAL enzyme:
            E_tot = [E] + [ES*]

        HOWEVER, the substrate concentration supplied
        in `conc_dict` represents different concepts depending on the model formulation:
            - If using Classical Michaelis-Menten kinetics, [S] represents the FREE (unbound) substrate
            - If using the Morrison correction, [S] represents the total substrate:  S_tot = [S] + [ES*]

        :param conc_dict:
                A dict of concentrations,
                for Substrate ("S"), Product ("P"), and TOTAL Enzyme ("E")
                IMPORTANT: [S] has a different interpretation depending on whether the `use_morrison=False`
                           option is employed; see notes above
                EXAMPLE: {"S": 0.8, "E": 0.01, "P": 0.3}
        :return:
                Instantaneous reaction rate, at the above concentrations
        """

        if self.kM is None or self.kcat is None:
            raise ValueError(
                "MichaelisMenten_Model.rate(): "
                "Both kM and kcat must be specified before computing the rate"
            )

        E_tot = conc_dict[self.E]       # Note: self.E represents E_tot in this model
        S_conc = conc_dict[self.S]      # Note: Interpretation depends on the selected formulation

        V_max = self.kcat * E_tot

        # No enzyme means no reaction, regardless of the selected formula.
        if E_tot == 0:
            return 0.0

        if self.use_morrison:
            # Note: `self.S` represents `S_tot` in this model
            return self.rate_morrison(
                S_tot=S_conc,
                E_tot=E_tot,
                V_max=V_max
            )

        # Classical Michaelis-Menten equation
        return (V_max * S_conc) / (self.kM + S_conc)



    def rate_morrison(self, S_tot :float, E_tot :float, V_max :float) -> float:
        """
        Compute the reaction rate using the Morrison (total-QSSA)
        formulation.

        This formulation accounts for substrate bound to enzyme,
        rather than approximating total substrate as free substrate.

        It is particularly useful when the enzyme-bound fraction
        represents a significant portion of the total substrate pool.

        NOTE: when Morrison is selected, the concentration supplied for `self.S`
              must represent TOTAL unconverted substrate,
              including enzyme-bound substrate.
              Since this coarse-grained model does not represent ES* separately,
              the concentration passed to the Morrison calculation must be interpreted accordingly.

        Reference: eqn 7.32 on page 124 of "Analysis of Enzyme Reaction Kinetics, Vol. 1",
                   by F. Xavier Malcata, Wiley, 2023

        :param S_tot:   The total concentration of free Substrate and Substrate bound to Enzyme
                            (i.e. [S] + [ES*])
        :param E_tot:
            Total concentration of active enzyme, both free and
            substrate-bound:
                E_total = [E_free] + [ES*]

            In a closed system with conserved enzyme, this equals
            the initial total enzyme concentration E0.

        :return:        The corresponding reaction rate, in terms of production of the product P
        """

        S_over_E = S_tot / E_tot

        kM_over_E = self.kM / E_tot

        radicand = (1 + S_over_E + kM_over_E)**2 - 4 * S_over_E

        term = 1 + S_over_E + kM_over_E - math.sqrt(radicand)

        return 0.5 * V_max * term



    def recommend_morrison(
            self,
            conc: dict,
            bound_fraction_threshold: float = 0.10
    ) -> bool:
        """
        Provide an advisory on whether to use the Morrison formulation,
        based on the estimated fraction of total substrate bound to enzyme.

        The estimate uses the algebraic enzyme-substrate-complex
        concentration from the total-QSSA (Morrison) formulation.

        It is an equilibrium-like quasi-steady-state estimate,
        not a prediction of the actual transient concentration
        of ES* during initial complex formation.

        A recommendation to use Morrison is made when the estimated
        fraction of substrate bound to enzyme meets or exceeds
        `bound_fraction_threshold`.

        This is a heuristic, not a guarantee of model accuracy.
        Also, this is an experimental advisory function, not fully validated.

        :param conc:
                Dictionary of species concentrations, with entries for
                the substrate (self.S) and enzyme (self.E)
                Both are interpreted as TOTAL concentrations:
                    S_total = [S] + [ES*]
                    E_total = [E] + [ES*]

        :param bound_fraction_threshold:
                Fraction of total substrate bound to enzyme above which
                the Morrison formulation is recommended.
                Default: 0.10 (10%)

        :return:
                True if Morrison is recommended; False otherwise.

        NOTE: This advisory evaluates the supplied concentrations only.
              It is particularly intended for evaluating initial conditions.
        """
        # TODO: further scrutinize
        print("CAUTION: this is an experimental advisory function, not fully validated")

        # --------------------------------------------------------------
        # 1. Validate the inputs
        # --------------------------------------------------------------

        if self.kM is None:
            raise ValueError(
                "MichaelisMenten_Model.recommend_morrison(): "
                "The Michaelis constant kM must be specified first."
            )

        if not isinstance(conc, dict):
            raise TypeError(
                "MichaelisMenten_Model.recommend_morrison(): "
                "`conc` must be a dictionary."
            )

        try:
            S_tot = conc[self.S]
            E_tot = conc[self.E]
        except KeyError as e:
            raise KeyError(
                "MichaelisMenten_Model.recommend_morrison(): "
                f"Missing concentration for species {e.args[0]!r}."
            ) from e

        for name, value in (
            ("S_total", S_tot),
            ("E_total", E_tot),
            ("bound_fraction_threshold", bound_fraction_threshold)
        ):
            if isinstance(value, bool) or not isinstance(
                    value, (int, float, np.integer, np.floating)):
                raise TypeError(
                    f"{name} must be numeric; received {type(value)}."
                )

            if not math.isfinite(value):
                raise ValueError(f"{name} must be finite.")

        S_tot = float(S_tot)
        E_tot = float(E_tot)
        threshold = float(bound_fraction_threshold)

        if S_tot < 0 or E_tot < 0:
            raise ValueError(
                "Total substrate and enzyme concentrations "
                "must be non-negative."
            )

        if not 0 < threshold < 1:
            raise ValueError(
                "`bound_fraction_threshold` must be strictly between 0 and 1."
            )

        # --------------------------------------------------------------
        # 2. Estimate the fraction of substrate bound to enzyme
        # --------------------------------------------------------------

        if S_tot == 0 or E_tot == 0:
            bound_fraction = 0.0
            ES_estimated = 0.0

        else:
            # Quadratic total-substrate formulation:
            #
            #   ES* = 0.5 * (E_tot + S_tot + kM
            #               - sqrt((E_tot + S_tot + kM)**2
            #                      - 4 * E_tot * S_tot))
            #
            # Algebraically rearranged to avoid subtracting
            # two nearly equal numbers.

            A = E_tot + S_tot + self.kM
            discriminant = A**2 - 4 * E_tot * S_tot

            # Protect against tiny negative values due to rounding.
            discriminant = max(0.0, discriminant)

            sqrt_discriminant = math.sqrt(discriminant)

            bound_fraction = (
                2 * E_tot / (A + sqrt_discriminant)
            )

            ES_estimated = bound_fraction * S_tot

        # --------------------------------------------------------------
        # 3. Make the recommendation
        # --------------------------------------------------------------

        recommend = bound_fraction >= threshold

        # --------------------------------------------------------------
        # 4. Print a friendly explanation
        # --------------------------------------------------------------

        print("\nMICHAELIS-MENTEN MODEL: MORRISON ADVISORY")
        print("=" * 41)

        print("\nSupplied concentrations:")
        print(f"  Total substrate (S_total) : {S_tot:.4g} M")
        print(f"  Total enzyme   (E_total)  : {E_tot:.4g} M")
        print(f"  Michaelis constant (kM)   : {self.kM:.4g} M")

        print("\nEstimated enzyme-substrate complex:")
        print(f"  [ES*]                 : {ES_estimated:.4g} M")
        print(f"  Fraction of substrate : {bound_fraction:.4%}")

        print(f"\nDecision threshold       : {threshold:.1%}")

        print("\nInterpretation:")

        if recommend:
            print(
                "  A substantial fraction of the total substrate "
                "is estimated to be bound to enzyme."
            )
            print(
                "  The classical Michaelis-Menten formulation uses "
                "the supplied substrate concentration as an approximation "
                "to free substrate, potentially overlooking this bound "
                "fraction."
            )
            print(
                "  The Morrison formulation explicitly accounts for "
                "the bound fraction through its quadratic expression."
            )
            print(
                "\n  RECOMMENDATION: Consider setting use_morrison=True."
            )

        else:
            print(
                "  Only a relatively small fraction of the total substrate "
                "is estimated to be bound to enzyme."
            )
            print(
                "  The free-substrate approximation is therefore likely "
                "to be adequate for these concentrations."
            )
            print(
                "  The Morrison correction is unlikely to make a "
                "substantial difference."
            )
            print(
                "\n  RECOMMENDATION: The classical Michaelis-Menten "
                "formulation should be adequate."
            )

        print(
            "\n  IMPORTANT: This is a heuristic based on the supplied "
            "concentrations and the quasi-steady-state model. "
            "It does not validate all assumptions of either formulation "
            "or resolve the initial transient of ES* formation."
        )

        return recommend



    def compute_k1_forward(self, kM, kcat, k1_reverse, verbose=False):
        """
        Compute and return the value for k1_forward, given kM, kcat and k1_reverse.
        Note that this is a linear affine transformation : k1_forward = k1_reverse * (1 / kM) + (kcat / kM)

        :param kM:          Michaelis constant
        :param kcat:        Turnover number (or catalytic rate constant)
        :param k1_reverse:
        :param verbose:
        :return:
        """
        #TODO: unclear if actually useful

        k1_forward = (k1_reverse + kcat) / kM
        if verbose:
                K_c = k1_forward / k1_reverse
                print(f"k1_forward: {k1_forward} , K_c (k1_f / k1_r) = {K_c}")

        return k1_forward



    def compute_k1_reverse(self, kM, kcat, k1_forward: float|np.ndarray, verbose=False):
        """
        Compute and return the value for k1_reverse, given kM, kcat and k1_forward
        Note that this is a linear affine transformation : k1_reverse = k1_forward * kM  - kcat

        :param kM:          Michaelis constant
        :param kcat:        Turnover number (or catalytic rate constant)
        :param k1_forward:
        :param verbose:
        :return:
        """
        #TODO: unclear if actually useful

        # Verify that the combination of given parameter is physically possible
        min_value_k1_f = self.min_k1_forward(kM, kcat)
        if type(k1_forward) == np.ndarray:
            assert (k1_forward >= min_value_k1_f).all(), \
                f"compute_k1_reverse(): given the specified kM ({kM}) and kcat ({kcat}), some of the k1_forward values " \
                f"are not physically meaningful, as they would lead to a negative value for k1_reverse!  " \
                f"The minimum valid value for k1_forward is {min_value_k1_f}"
        else:
            assert k1_forward >= min_value_k1_f, \
                f"compute_k1_reverse(): the given values for kM ({kM}), kcat ({kcat}) and k1_forward ({k1_forward}) " \
                f"are not physically meaningful, as they would lead to a negative value for k1_reverse!  " \
                f"The minimum valid value for k1_forward is {min_value_k1_f}"

        k1_reverse = k1_forward * kM - kcat
        if verbose:
            if np.allclose(k1_reverse, 0):
                print (f"k1_reverse: {k1_reverse} , K (k1_f / k1_r) = INFINITE")
            else:
                K_c = k1_forward / k1_reverse
                print(f"k1_reverse: {k1_reverse} , K_c (k1_f / k1_r) = {K_c}")

        return k1_reverse



    def min_k1_forward(self, kM :float, kcat :float) -> float:
        """
        Return the minimum physically-possible value for k1_forward,
        for the given kinetic parameters kM and kcat

        :param kM:      Michaelis constant
        :param kcat:    Turnover number (or catalytic rate constant)
        :return:
        """
        return kcat / kM



    def compute_product_half_time(self, conc: dict) -> float:
        """
        Compute the time required for half of the initial substrate
        to be converted into product, using the integrated classical
        Michaelis-Menten equation.

        The half-time is defined here as the time at which
        half of the initial substrate concentration has been
        converted into product.

        Formula:
            t_half = (S0/2 + kM * ln(2)) / Vmax

        where:
            Vmax = kcat * E_total

        CAUTION: this calculation uses the classical Michaelis-Menten formulation;
                 it is NOT applicable to the Morrison formulation.

        Assumptions:
            - Classical Michaelis-Menten kinetics (NOT Morrison).
            - Constant total active enzyme concentration.
            - Irreversible product formation.
            - Single-substrate, single-product mechanism with 1:1 conversion.
            - No significant initial enzyme-substrate complex.
            - No product inhibition or competing reactions.

        :param conc:
                Dictionary of INITIAL concentrations, containing:
                    self.S : Initial FREE substrate concentration (S0)
                    self.E : Total active enzyme concentration (E_total)

        :return:
                Predicted product-formation half-time.
                The returned time uses the time units implied by kcat.
        """

        if self.use_morrison:
            raise NotImplementedError(
                "MichaelisMenten_Model.compute_product_half_time(): "
                "The integrated formula currently supports only "
                "classical Michaelis-Menten kinetics."
            )

        if self.kM is None or self.kcat is None:
            raise ValueError(
                "MichaelisMenten_Model.compute_product_half_time(): "
                "Both kM and kcat must be specified."
            )

        if not isinstance(conc, dict):
            raise TypeError("`conc` must be a dictionary.")

        try:
            S0 = conc[self.S]
            E_total = conc[self.E]
        except KeyError as e:
            raise KeyError(
                f"Missing initial concentration for species {e.args[0]!r}."
            ) from e


        # Validate numerical inputs
        for name, value in (
            ("S0", S0),
            ("E_total", E_total),
            ("kM", self.kM),
            ("kcat", self.kcat)
        ):
            if isinstance(value, bool) or not isinstance(
                    value, (int, float, np.integer, np.floating)):
                raise TypeError(f"{name} must be numeric.")

            if not math.isfinite(value):
                raise ValueError(f"{name} must be finite.")

        S0 = float(S0)
        E_total = float(E_total)
        kM = float(self.kM)
        kcat = float(self.kcat)

        if S0 <= 0:
            raise ValueError("Initial substrate concentration S0 must be positive.")

        if E_total <= 0:
            raise ValueError("Total enzyme concentration must be positive.")

        if kM <= 0 or kcat <= 0:
            raise ValueError("Both kM and kcat must be positive.")

        """
        Notes about the derivation:
        
        Starting with the classical Michaelis–Menten rate equation:
        
            -d S/d t = V_max S / (k_M + S)
            
        Integration gives:
        
            t = ( S0 - S + k_M ln(S0/S) ) / V_max
            
        For half-conversion, set S = S0/2
        
        This is based on the classical Michaelis–Menten formulation, not the Morrison alternative.
        """

        Vmax = kcat * E_total

        return (S0 / 2 + kM * math.log(2)) / Vmax
