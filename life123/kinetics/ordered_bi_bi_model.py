from __future__ import annotations

import math


class OrderedBiBi_Model:
    """
    EXPERIMENTAL!

    Coarse-grained model for an ordered sequential Bi-Bi reaction.

    The model represents the rapid-equilibrium binding sequence:

        E + A <-> EA
        EA + B <-> EAB
        EAB -> E + P + Q

    without explicitly tracking EA or EAB as simulation species.  The first
    substrate is the first non-catalyst reactant in the reaction's
    stoichiometry; the second substrate is the second one.  The two products
    are retained as reaction metadata, but do not enter this irreversible
    initial-rate expression.

    IMPORTANT: The overall reaction is:  A + B + E -> P + Q + E ;
               to be noted that the relative positioning of `A` and `B` matters in
               this model :  `A` is taken to be the species that binds to the enzyme first.

    The enzyme concentration supplied to `rate()` is the total active
    enzyme concentration, E_total = [E] + [EA] + [EAB].

    Rate law (rapid-equilibrium approximation):

        v = kcat * E_total * [A] * [B]
            / (K_A * K_B + K_B * [A] + [A] * [B])

    K_A is the dissociation constant for A binding to free E;
    K_B is the dissociation constant for B binding to EA.
    Both have concentration units.  kcat has inverse-time units.

    Limitations (intentional for this experimental prototype):
      * only 1:1:1:1 substrate/product stoichiometry is supported
      * exactly one enzyme catalyst is required
      * substrate order is significant and follows the reactant order in the
        supplied stoichiometry
      * reverse kinetics, product inhibition, and detailed thermodynamic
        constraints are not implemented
      * enzyme-bound intermediates are not represented explicitly.

    This is a deliberately minimal rapid-equilibrium model, not a general
    steady-state rate law for every ordered Bi-Bi mechanism.
    """

    name = "ordered bi-bi"
    supports_equilibrium_constant = False
    ALLOWED_PARAMETERS = frozenset({"kcat", "K_A", "K_B"})



    def __init__(self, stoichiometry):
        """Create the model and identify its substrates, products, and enzyme.

        Expected stoichiometry: A + B + E -> P + Q + E, with all
        stoichiometric coefficients equal to one.  E is represented in
        `stoichiometry.catalysts`, not in its signed reaction vector.
        """
        self.kcat: float | None = None      # Catalytic turnover rate
        self.K_A: float | None = None       # Dissociation constant for first substrate binding
        self.K_B: float | None = None       # Dissociation constant for second substrate binding
        self.derived_pars: set[str] = set()
        self.stoichiometry = stoichiometry

        catalysts = list(stoichiometry.catalysts)
        if len(catalysts) != 1:
            raise ValueError(
                "OrderedBiBi_Model: exactly one enzyme catalyst is required; "
                f"found {len(catalysts)} in reaction "
                f"{stoichiometry.standard_chemical_formula()}"
            )

        reactants = stoichiometry.get_reactant_list(exclude_catalysts=True)
        products = stoichiometry.get_product_list(exclude_catalysts=True)

        if len(reactants) != 2 or any(coeff != 1 for coeff, _ in reactants):
            raise ValueError(
                "OrderedBiBi_Model: exactly two distinct substrates, each with "
                "coefficient 1, are required in reaction "
                f"{stoichiometry.standard_chemical_formula()}"
            )

        if len(products) != 2 or any(coeff != 1 for coeff, _ in products):
            raise ValueError(
                "OrderedBiBi_Model: exactly two distinct products, each with "
                "coefficient 1, are required in reaction "
                f"{stoichiometry.standard_chemical_formula()}"
            )

        # get_reactant_list()/get_product_list() preserve the insertion order
        # of the Stoichiometry.vector mapping.  For this ordered mechanism,
        # that order is meaningful.
        self.A, self.B = (species_id for _, species_id in reactants)
        self.P, self.Q = (species_id for _, species_id in products)
        self.E = catalysts[0]




    def __str__(self) -> str:
        return f"OrderedBiBi_Model object. Parameters: {self.get_parameters()}"



    def get_parameters(self) -> dict:
        """Return kinetic parameters and the species roles assigned at setup."""
        return {
            "kcat": self.kcat,
            "K_A": self.K_A,
            "K_B": self.K_B,
            "Substrate A (binds first)": self.A,
            "Substrate B (binds second)": self.B,
            "Enzyme": self.E,
            "Product P": self.P,
            "Product Q": self.Q,
        }



    def set_parameters(self, parameters: dict, derived_pars=None) -> None:
        """Validate and update `kcat`, `K_A` and `K_B`.

        Updates are transactional: a failed validation leaves the model's
        existing parameters and `derived_pars` unchanged.

        `kcat` must be finite and non-negative.  `K_A` and `K_B` must
        be finite and strictly positive.

        Missing parameters may be supplied in a later call,
        but all three are required before `rate()` is used.
        """
        if parameters is None:
            parameters = {}
        if not isinstance(parameters, dict):
            raise TypeError(
                "OrderedBiBi_Model.set_parameters(): parameters must be a dictionary"
            )

        unexpected = set(parameters) - self.ALLOWED_PARAMETERS
        if unexpected:
            raise TypeError(
                "OrderedBiBi_Model.set_parameters(): unexpected parameter keys: "
                f"{sorted(unexpected)}"
            )

        values = {"kcat": self.kcat, "K_A": self.K_A, "K_B": self.K_B}
        values.update(parameters)

        for name, value in values.items():
            if value is None:
                continue
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise TypeError(
                    f"OrderedBiBi_Model.set_parameters(): `{name}` must be a number or None; "
                    f"value passed was of type {type(value)}"
                )
            if not math.isfinite(value):
                raise ValueError(
                    f"OrderedBiBi_Model.set_parameters(): `{name}` must be finite; "
                    f"value passed was {value}"
                )
            if name in {"K_A", "K_B"} and value <= 0:
                raise ValueError(
                    f"OrderedBiBi_Model.set_parameters(): `{name}` must be strictly positive; "
                    f"value passed was {value}"
                )
            if name == "kcat" and value < 0:
                raise ValueError(
                    f"OrderedBiBi_Model.set_parameters(): `kcat` must be non-negative; "
                    f"value passed was {value}"
                )

        # Prepare metadata before committing any changes.
        new_derived_pars = self.derived_pars.copy()
        new_derived_pars.difference_update(parameters.keys())
        if derived_pars is not None:
            new_derived_pars.update(derived_pars)

        self.kcat = values["kcat"]
        self.K_A = values["K_A"]
        self.K_B = values["K_B"]
        self.derived_pars = new_derived_pars



    def rate(self, conc_dict: dict) -> float:
        """
        Compute the forward rate for the current concentrations.

        `conc_dict` must contain the concentrations of A, B, and E.  The
        products are not used because this prototype has no reverse kinetics.
        """
        if self.kcat is None or self.K_A is None or self.K_B is None:
            raise ValueError(
                "OrderedBiBi_Model.rate(): kcat, K_A, and K_B must all be set "
                "before computing the rate"
            )

        A_conc = conc_dict[self.A]
        B_conc = conc_dict[self.B]
        E_total = conc_dict[self.E]


        # Defensive check ("domain guard"): the rate equation is physically meaningful
        # only for non-negative concentrations. Numerical ODE solvers
        # may occasionally probe slightly negative intermediate states.
        # (Scenario actually detected with RK45!)
        if A_conc <= 0.0 or B_conc <= 0.0 or E_total <= 0.0:
            return 0.0


        denominator = self.K_A * self.K_B + self.K_B * A_conc + A_conc * B_conc
        return self.kcat * E_total * A_conc * B_conc / denominator
