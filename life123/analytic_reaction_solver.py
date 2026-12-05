import math
import cmath
import numpy as np



class AnalyticReactionSolver:
    """
    For reactions that have known analytical solutions (exact or approximate)
    """


    @staticmethod
    def exact_advance_unimolecular_irreversible(kF, R0, t :float) -> float:
        """
        Exact solution for the ir-reversible 1st Order Reaction R -> P

        Note: this function can also handle R -> P + Q  (unimolecular decomposition),
              as well as R -> 2 P (homodimer dissociation),
              all equally first-order reactions

        :param kF:  Forward reaction rate constant
        :param R0:  Initial concentration of the reactant R
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        # Formula is:  R(t) = R0 Exp(-kF t)

        R_incr = R0 * math.expm1(-kF * t)           # A more precise form for R0 * (np.exp(-kF * t) - 1)
                                                    # when (-kF * t) is close to zero
        P_incr = - R_incr   # From mass conservation
        return P_incr



    @staticmethod
    def exact_advance_unimolecular_reversible(kF, kR, A0, P0, t :float) -> float:
        """
        Exact solution for the 1st Order Reaction A <-> P

        :param kF:  Forward reaction rate constant
        :param kR:  Reverse reaction rate constant
        :param A0:  Initial concentration of the reactant A
        :param P0:  Initial concentration of the product P
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        TOT = A0 + P0

        # Formula is:  A(t) = (A0 - [(kR TOT) / (kF + kR)]) Exp[-(kF + kR) t] + kR TOT / (kF + kR)
        # In python:          (A0 - (kR * TOT) / (kF + kR)) * math.exp(-(kF + kR) * t) + kR * TOT / (kF + kR)

        sum_rates = kF + kR
        ratio = (kR * TOT) / sum_rates

        A_t = (A0 - ratio) * math.exp(-sum_rates * t) + ratio
        P_t = TOT - A_t     # From mass conservation

        return P_t - P0



    @staticmethod
    def exact_advance_homodimerization_irreversible(kF, A0, t :float) -> float:
        """
        Exactly advance the concentrations
        in the irreversible mass-action reaction 2 A -> P,
        from time 0 to time t,
        with the specified parameters.

        :param kF:  Forward reaction rate constant
        :param A0:  Initial concentration of the reactant A
        :param P0:  Initial concentration of the product P
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        prod = kF * A0 * t
        delta_P = prod * A0 / (1 + 2*prod)      # The reaction extent


        return delta_P



    @staticmethod
    def exact_advance_homodimerization_reversible(kF, kR, A0, P0, t :float) -> float:
        """
        Exactly advance the concentrations
        in the reversible mass-action reaction 2 A <-> P

        Note: if kR = 0, use exact_advance_homodimerization_irreversible() instead

        :param kF:  Forward reaction rate constant
        :param kR:  Reverse reaction rate constant.  Must be > 0, or an Exception is raised.
        :param A0:  Initial concentration of the reactant A
        :param P0:  Initial concentration of the product P
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        assert not math.isclose(kR, 0), \
            "exact_advance_homodimerization_reversible(): cannot be used when kR=0.  " \
            "Use exact_advance_homodimerization_irreversible() instead"

        C = A0 + 2*P0
        prod = 4*kF*C
        delta = math.sqrt(kR**2 + 2*prod*kR)
        #delta = math.sqrt(kR**2 + 8*kF*kR*C)

        P_plus =  (prod + kR + delta) / (8*kF)
        #P_minus = (prod + kR - delta) / (8*kF)
        P_minus = (2*kF *C**2) / (prod + kR + delta) # For numerical robustness, this equivalent
                                                     # avoids subtracting two potentially very similar numbers

        q_t = (P0 - P_minus) / (P0 - P_plus) * math.exp(-delta * t)

        P_t = (P_minus - q_t * P_plus) / (1 - q_t)

        return P_t - P0



    @staticmethod
    def exact_advance_synthesis_irreversible(kF, A0, B0, P0, t :float) -> float:
        """
        Exactly advance the concentrations
        in the irreversible mass-action reaction A + B -> P

        Note: to simulate 2 A -> P, use exact_advance_homodimerization_irreversible() instead

        :param kF:  Forward reaction rate constant
        :param A0:  Initial concentration of the 1st reactant A
        :param B0:  Initial concentration of the 2nd reactant B
        :param P0:  Initial concentration of the product P
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        # Adapted from "Athel Cornish-Bowden, Fundamentals of Enzyme Kinetics, 4th edn", section 1.2.3
        # Note: the above author assumes P0 = 0, and overlooks the case A0 = B0 (which requires special treatment)
        '''
        Start with the general ODE:
            d P(t) / dt = kF * A(t) * B(t) = kF * (A0 - (P(t)-P0)) * (B0 - (P(t)-P0))
                     
        Special case - when A0 = B0, the ODE becomes:
            d P(t) / dt = kF * A(t) * A(t) = kF * ( A0 - (P(t)-P0) )**2
            which can, for example, be plugged into Mathematica as:
            DSolve[{ p'[t] == kF (A0 + P0 - p[t])^2 , p[0] == P0 }, p[t], t]
        '''
        alpha = P0 + A0

        if np.allclose(A0, B0):
            # When A0 = B0, the ODE has a special solution:
            #   P(t) = (P0 + alpha kF A0 t) / (1 + kF A0 t)
            prod = kF * A0 * t
            P_t = (P0 + alpha * prod) / (1 + prod)  # Concentration of `P` at time t

        else:
            # When A0 != B0, the general ODE is:
            # d P(t) / dt = kF * A(t) * B(t) = kF * (A0 - (P(t)-P0)) * (B0 - (P(t)-P0))
            # The solution P(t)  must satisfy:
            #   (A0 * (P0+B0 - P(t))) / (B0 * (P0+A0 - P(t))) = e ^ (B0-A0)*kF*t
            #   [see "Athel Cornish-Bowden, Fundamentals of Enzyme Kinetics, 4th edn", section 1.2.3]
            #   which gets solved for P(t) below
            #   Note: when A0 = B0, the above equation doesn't hold (at, at any rate, turns into a trivial 1 = 1)
            beta = P0 + B0
            try:
                # Evaluate the exponential on the right-hand size
                eps = math.exp((B0-A0)* kF * t)
            except OverflowError:
                # Overflow occurs if B0 > A0 and t is very large;
                # in such a case, `A` is the limiting reagent, and fully converts to `P`
                return A0

            ''' 
            With the above variable assignments, and writing P for P(t), the earlier equation can be re-stated as:
                (A0 * (beta - P)) / (B0 * (alpha - P)) = eps 
                           
            i.e.:
                (A0 * (beta - P)) = eps * (B0 * (alpha - P))
                A0 * beta - A0 * P = eps * (B0 * alpha - B0 * P)
                A0 * beta - A0 * P = B0 * alpha * eps - B0 * P * eps
                B0 * P * eps - A0 * P = B0 * alpha * eps - A0 * beta
                (B0 * eps - A0) * P   = B0 * alpha * eps - A0 * beta
            '''
            #print(f"alpha: {alpha} , beta: {beta} , eps: {eps}")
            P_t = (B0 * alpha * eps - A0 * beta) / (B0 * eps - A0)    # Concentration of `P` at time t


        return P_t-P0



    @staticmethod
    def exact_advance_synthesis_reversible(kF, kR, A0, B0, P0, t :float) -> float:
        """
        Exactly advance the concentrations
        in the reversible elementary Reaction A + B <-> P,
        from time 0 to time t,
        with the specified parameters.

        :param kF:  Forward reaction rate constant
        :param kR:  Reverse reaction rate constant (if close to 0, automatic switch to
                        "irreversible reaction solver")
        :param A0:  Initial concentration of the 1st reactant A
        :param B0:  Initial concentration of the 2nd reactant B
        :param P0:  Initial concentration of the product P
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        if kR == 0.0:
            # With no reverse reaction, this becomes the irreversible synthesis:
            # A + B -> P
            return  AnalyticReactionSolver.exact_advance_synthesis_irreversible(kF=kF, A0=A0, B0=B0, P0=P0, t=t)

        if kF == 0.0:
            # With no forward reaction, the reaction turns into  A + B <- P ,
            # i.e. the irreversible decomposition P -> A + B
            delta_A = AnalyticReactionSolver.exact_advance_decomposition_irreversible(kF=kR, R0=P0, t=t)
            return -delta_A


        # The stoichiometry gives us two conserved concentration sums:
        # A(t) + P(t) = A0 + P0
        # B(t) + P(t) = B0 + P0
        # Consequently, we can express both reactant concentrations
        # in terms of the product concentration P(t)
        AP_tot = A0 + P0
        BP_tot = B0 + P0

        alpha = kF
        beta = kF * (AP_tot + BP_tot) + kR
        gamma = kF * AP_tot * BP_tot
        """
        The ODE to solve for P(t) is:
            P'(t) = kF A(t) B(t) - kR P(t)      # Forward rate minus reverse rate
            
        The stoichiometry dictates that the drop in each reagent equals the increase in the product:
            A(t) = A0 - (P(t) - P0)
            B(t) = B0 - (P(t) - P0)
            
        which can be re-arranged to:
            P'(t) = kF [A0 - P(t) + P0] [B0 - P(t) + P0] - kR P(t)
            P'(t) = kF [AC_tot - P(t)] [BC_tot - P(t)] - kR P(t)
            P'(t) = kF [AC_tot * BC_tot - AC_tot * P(t) - P(t) * BC_tot + P(t)**2] - kR P(t)
            P'(t) = kF * P(t)**2 
                    - kF * AC_tot * P(t) - kF * BC_tot * P(t) - kR P(t) 
                    + kF * AC_tot * BC_tot 
            P'(t) = kF * P(t)**2 
                    - (kF * AC_tot + kF * BC_tot + kR) * P(t) 
                    +  kF * AC_tot * BC_tot 
            P'(t) = alpha [P(t)]**2 - beta P(t) + gamma
            
        This is a Riccati equation: a first-order nonlinear ODE
        whose right-hand side is a quadratic polynomial in the
        dependent variable (here, P).
        
        For this particular Riccati equation, we can find a closed-form
        solution by first identifying its equilibrium (a constant solution)
        and then shifting the dependent variable relative to that equilibrium.
        """

        # Calculate the discriminant of the quadratic:
        #   beta**2 - 4 * alpha * gamma
        #
        # The expression below is algebraically equivalent, but avoids
        # subtracting two potentially enormous, nearly equal quantities.
        #
        # With positive rate constants and nonnegative concentrations,
        # the discriminant is strictly positive
        discr = (kF * (AP_tot - BP_tot))**2 \
               + 2 * kF * kR * (AP_tot + BP_tot) \
               + kR**2

        sqrt_discr = math.sqrt(discr)


        # The equilibrium concentrations are the roots of:
        #
        #   alpha * P**2 - beta * P + gamma = 0
        #
        # The physically accessible equilibrium is the smaller root:
        #
        #   P_eq = (beta - sqrt_discr) / (2 * alpha)
        #
        # However, that expression can suffer from catastrophic cancellation.
        # Rationalizing the numerator gives the numerically more stable:
        P_eq = 2 * gamma / (beta + sqrt_discr)


        # Shift the dependent variable so that its initial value is measured
        # relative to equilibrium:
        #
        #   y(t) = P(t) - P_eq
        #
        # Substitution into the Riccati equation simplifies it to:
        #
        #   y'(t) = -sqrt_discr * y(t) + alpha * y(t)**2
        #
        # This is a separable, logistic-type ODE, which has a convenient
        # closed-form solution.
        #
        # Define the following quantities to express that solution:
        y0 = P0 - P_eq

        # A dimensionless parameter appearing in the closed-form solution
        z0 = alpha * y0 / sqrt_discr

        # Calculate 1 - exp(-sqrt_discr * t).
        # expm1() is used to preserve numerical accuracy when its argument
        # is very close to zero (i.e. when the time interval is very small)
        u = -math.expm1(-sqrt_discr * t)

        # The exact solution, expressed directly as the change in product
        # concentration rather than as P(t) itself, is:
        #
        #   Delta_P = -y0 * u * (1 - z0) / (1 - z0 * u)
        #
        # Computing the increment directly also avoids an unnecessary
        # subtraction of two potentially very similar concentrations
        delta_P = -y0 * u * (1 - z0) / (1 - z0 * u)

        return delta_P



    @staticmethod
    def approx_solution_synthesis_reversible(kF, kR, A0, B0, P0, t : float | np.ndarray) -> float | np.ndarray:
        """
        Return the APPROXIMATE analytical solution, by way of exponentials,
        of the reversible 2nd Order Reaction A + B <-> P,
        with the specified parameters, sampled at the given time(s).

        This approximation is relatively coarse; in the pytests, errors of up to about 2% were seen,
        with the worst errors in the mid-portion between the starting state and the final equilibrium.

        Note: cannot be used if kF is very close to zero

        :param kF:  Forward reaction rate constant (cannot be zero)
        :param kR:  Reverse reaction rate constant
        :param A0:  Initial concentration of the 1st reactant A
        :param B0:  Initial concentration of the 2nd reactant B
        :param P0:  Initial concentration of the product P
        :param t:   The end time of the reaction that started at time zero
                        OR a Numpy array with the desired times at which the solutions are desired

        :return:    Delta concentration value, or Numpy arrays with the concentrations,
                        of P at the time - or times - given by the argument `t`
        """
        assert not np.allclose(kF, 0), \
            "approx_solution_synthesis_rxn(): this approximation cannot be used when kF is very close to zero"

        # Calculate the equilibrium concentrations
        K_inv = kR / kF     # Inverse of the equilibrium constant.  Note that we're assuming kF isn't zero

        # The following derive from solving the quadratic equation  (A0 - m) * (B0 - m) / (C0 + m) == K_inv , for m
        # where m is the Product concentration change ("moles/liter of forward reaction")
        TOT_reactants = A0+B0
        r = (K_inv**2 + TOT_reactants**2) / 4 + (K_inv * TOT_reactants / 2) + P0 * K_inv - A0 * B0
        m = (K_inv + TOT_reactants)/2  - math.sqrt(r)         # Product concentration change

        # The reactants get consumed by m, while the product increases by m
        A_eq = A0 - m
        B_eq = B0 - m

        #print(f"\nProduct concentration change: {m} | A_eq: {A_eq}  |  B_eq: {B_eq}")

        l = (kF + kR) * (A_eq + B_eq)  # Relaxation rate constant λ

        AC_tot = A0 + P0        # Quantity conserved thru the rxn, from the stoichiometry

        A_arr = A_eq + (A0 - A_eq) * np.exp(-l * t)     # Approximate analytical solution
        P_arr = AC_tot - A_arr

        return P_arr - P0



    @staticmethod
    def approx_solution_synthesis_reversible_ALT(kF, kR, A0, B0, P0, t :float) -> float:
        """
        Provided by ChatGPT.  Not fully tested.  In one test, it broke down :(

        Return the APPROXIMATE analytical solution, by way of exponentials,
        of the reversible 2nd Order Reaction A + B <-> P,
        from time 0 to time t,
        with the specified parameters.

        Closed-form solution for:
        dp/dt = kf (a0 - p + p0)(b0 - p + p0) - kr p
        with p(0) = p0

        Parameters
        ----------
        t : float or array_like
            Time(s) at which to evaluate p(t)
        P0, kF, kR, A0, B0 : float
            Reaction parameters

        Returns
        -------
        DELTA_p : float or ndarray
            Value(s) of p(t)
        """

        # Coefficients of Riccati equation
        alpha = kF
        beta  = kF * (A0 + B0 + 2 * P0) + kR
        gamma = kF * (A0 + P0) * (B0 + P0)

        # Discriminant
        discr = beta**2 - 4*alpha*gamma
        if np.any(discr < 0):
            raise ValueError("Negative discriminant: parameters give complex roots.")

        sqrt_disc = np.sqrt(discr)

        # Equilibria
        p_plus  = (beta + sqrt_disc) / (2*alpha)
        p_minus = (beta - sqrt_disc) / (2*alpha)

        # Relaxation rate
        lam = alpha * (p_plus - p_minus)

        #t = np.asarray(t, dtype=float)

        exp_term = np.exp(-lam * t)

        numerator = (
                p_plus * (P0 - p_minus)
                - p_minus * (P0 - p_plus) * exp_term
        )

        denominator = (
                (P0 - p_minus)
                - (P0 - p_plus) * exp_term
        )

        P_t = numerator / denominator

        return P_t - P0



    @staticmethod
    def exact_advance_decomposition_irreversible(kF :float, R0 :float, t :float) -> float:
        """
        Solve the irreversible reaction R -> P + Q

        :param kF:  Forward reaction rate constant
        :param R0:  Initial concentration of the reactant R
        :param t:   The end time of the reaction that started at time zero

        :return:    Delta_P, the change of the product concentration after the time interval t
        """
        # Kinetically treated as the reaction R -> P
        return AnalyticReactionSolver.exact_advance_unimolecular_irreversible(
                                        kF=kF,
                                        R0=R0, t=t)


    @staticmethod
    def exact_advance_decomposition_reversible(kF, kR, X0, Y0, Z0, t :float) -> float:
        """
        Exact solution for reaction X <-> Y + Z

        :param kF:  Forward reaction rate constant
        :param kR:  Reverse reaction rate constant
        :param X0:
        :param Y0:
        :param Z0:
        :param t:   The end time of the reaction that started at time zero
        :return:    delta_Y
        """
        # Solving the derived reaction:                                              Y + Z <-> X , with kF and kR inverted
        # Notation-wise, we use a solver where the reaction is expressed in the form A + B <-> P

        delta_p = AnalyticReactionSolver.exact_advance_synthesis_reversible(
                                                            kF=kR, kR=kF,
                                                            A0=Y0, B0=Z0, P0=X0, t=t)
                                                            # Notice REVERSAL of kF and kR
        return -delta_p



    @staticmethod
    def exact_advance_homodimer_dissociation_irreversible(kF, X0, t :float) -> float:
        """
        Exact solution for irreversible reaction  X -> 2 Y

        Note that this is a first-order reaction; so, not any different kinetically from R -> P

        :param kF:  Forward reaction rate constant
        :param X0:
        :param t:   The end time of the reaction that started at time zero
        :return:    delta_Y
        """
        delta_p = AnalyticReactionSolver.exact_advance_unimolecular_irreversible(
                                                kF=kF, R0=X0, t=t)
        return 2 * delta_p



    @staticmethod
    def exact_advance_homodimer_dissociation_reversible(kF, kR, X0, Y0, t :float) -> float:
        """
        Exact solution for the reaction X <-> 2 Y

        :param kF:  Forward reaction rate constant
        :param kR:  Reverse reaction rate constant
        :param X0:
        :param Y0:
        :param t:   The end time of the reaction that started at time zero
        :return:    delta_Y
        """
        # Notation-wise, we use a solver where the reaction is expressed in the form 2 A <-> P
        delta_p = AnalyticReactionSolver.exact_advance_homodimerization_reversible(
                                            kF=kR, kR=kF,
                                            A0=Y0, P0=X0, t=t)
                                            # Notice REVERSAL of kF and kR
        return -2 * delta_p
