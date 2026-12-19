# Extending Life123 with a custom kinetic model

*Early developer-guide draft — interfaces and examples may evolve.*

Life123 separates the reaction a modeler describes, from the kinetic representation executed by the simulation engine. A user-level `ReactionDefinition` is compiled into one or more `SimulationReaction` objects. The compiler layer is the extension point for adding a new reaction model without changing the reaction-simulation engine.

This guide is for advanced users who want to prototype a model in their own fork, or contributors preparing a pull request.

## 1. Understand the three layers

1. **`ReactionDefinition`** represents the overall biochemical reaction requested by the user. It owns the parsed `Stoichiometry`, the requested `reaction_model` name, and the source kinetic/thermodynamic parameters.
2. **A `ReactionCompiler_*` class** translates that user-level definition into the simulation representation. A compiler may produce one `SimulationReaction` (a direct/coarse-grained model) or several (an explicit multi-step mechanism).
3. **A kinetic model class** calculates the instantaneous rate for the concentrations supplied by the simulation engine. A `SimulationReaction` delegates its rate calculation to this model object.

The key design principle is that the numerical simulation engine should not need to know the details of each user-level kinetic model. It only needs a compatible `SimulationReaction` whose model can provide a rate.

## 2. Implement the kinetic-model interface

A model class typically lives in its own module under `life123/kinetics/`, for example `life123/kinetics/my_model.py`.

The existing models suggest the following informal interface:

- `name`: a concise model name used in descriptions.
- `supports_equilibrium_constant`: `True` only when the model meaningfully supports Life123's equilibrium-constant handling. Do not set it merely because the model is reversible in some broad biochemical sense.
- `__init__(self, stoichiometry)`: validate the reaction shape and identify the species roles needed by the rate law.
- `set_parameters(self, parameters, derived_pars=None)`: validate and store model-specific kinetic parameters. Prefer transactional updates so a failed update does not leave the object partly modified.
- `get_parameters(self)`: return a dictionary suitable for inspection and reporting.
- `rate(self, conc_dict)`: return the instantaneous net reaction rate (or forward rate for an explicitly irreversible model) for the current concentrations.

A minimal skeleton is:

```python
class MyKinetic_Model:
    name = "my model"
    supports_equilibrium_constant = False

    def __init__(self, stoichiometry):
        self.stoichiometry = stoichiometry
        # Validate stoichiometry and cache the species IDs used by rate().

    def set_parameters(self, parameters, derived_pars=None):
        # Validate inputs before committing changes.
        pass

    def get_parameters(self):
        return {"parameter": self.parameter}

    def rate(self, conc_dict):
        # Return a rate in concentration/time units.
        pass
```

### Stoichiometry and species roles

`Stoichiometry.vector` stores signed coefficients: negative for reactants and positive for products. Catalysts are stored separately in `stoichiometry.catalysts`. Useful helpers include:

- `get_reactant_list(exclude_catalysts=True)`
- `get_product_list(exclude_catalysts=True)`
- `get_reaction_complexes()`
- `standard_chemical_formula()`

Validate the reaction pattern your rate law actually supports. Do not silently accept extra substrates, products, catalysts, or non-unit coefficients if the equation assumes a narrower reaction shape. If the model is ordered, explicitly document how the order is determined. The order of terms in the stoichiometry mapping is preserved by the current representation, but relying on this should be an intentional, tested API decision.

For a coarse-grained enzyme model, clarify whether the supplied enzyme concentration means free enzyme or total active enzyme. If enzyme-bound intermediates are eliminated algebraically, the supplied enzyme pool generally represents total enzyme, not an independently tracked free-enzyme pool.

### Parameters and validation

Use clear parameter names and document units. Reject unknown parameter names. Reject booleans when a numeric parameter is expected (`bool` is a subclass of `int` in Python). Check finiteness and physically meaningful ranges. A positive dissociation constant should be strictly positive; a catalytic rate constant may be non-negative if zero is meaningful.

If parameters can be supplied incrementally, define merge/update semantics. Track externally derived values in `derived_pars` consistently with neighboring model classes. Validate all candidate values before mutating the model.

### Rate calculation

The simulation layer calls `rate(conc_dict)` with species IDs as keys. Read the concentrations needed by the model from this dictionary. The returned rate must be consistent with the units expected by the simulation and with the stoichiometric increment convention.

Be explicit about whether the returned rate is reversible/net or forward-only. A one-way rate law should not claim equilibrium-constant support, and should not be presented as thermodynamically reversible merely because thermodynamic metadata exists on the `ReactionDefinition`.

## 3. Implement a compiler

Add a compiler class in `life123/reactions.py`, following the existing `ReactionCompiler_MassAction`, `ReactionCompiler_MichaelisMenten`, `ReactionCompiler_SingleSubstrateMechanism`, and `ReactionCompiler_Custom` examples.

The informal compiler contract is a static method with the following arguments:

```python
@staticmethod
def compile(stoichiometry, kinetic_parameters, thermodynamics_data,
            source_object, species_registry=None,
            analytic_solution_family=None) -> tuple:
    ...
```

The compiler should:

1. Validate the accepted kinetic-parameter keys (or delegate to a model class that does so, while maintaining a clear error message).
2. Instantiate the kinetic model with the supplied `stoichiometry`.
3. Set its kinetic parameters.
4. Construct one or more `SimulationReaction` objects, each retaining `source_object` as provenance.
5. Return a tuple of `SimulationReaction` objects.

For a direct or coarse-grained model, one `SimulationReaction` is normally sufficient. For an explicit mechanism, the compiler can create intermediate species, build one `Stoichiometry` per elementary step, attach a mass-action model to each step, and return the resulting tuple. In that case, register intermediate species through the passed `species_registry`, use collision-resistant IDs, and preserve the original `ReactionDefinition` as the source object for every generated simulation reaction.

Do not duplicate model-specific rate calculations in the compiler. The compiler constructs the model and simulation representation; the kinetic model owns the rate law.

## 4. Register and export the new model

For a model named `"my model"`:

1. Import its class in `life123/kinetics/__init__.py` so it is available from the package-level kinetics namespace.
2. Import it in `life123/reactions.py`.
3. Add a `ReactionCompiler_MyModel` class in `reactions.py`.
4. Add `"my model": ReactionCompiler_MyModel` to `ReactionModelRegistry.REGISTERED_REACTION_MODELS`.
5. Document the accepted `reaction_model` value in `ReactionDefinition`.

Keep the public registry name stable and human-readable. Terms such as `experimental`, `coarse-grained`, or `prototype` normally belong in documentation, not in the model's identifying registry key.

## 5. Test at several levels

At minimum, add tests covering:

- **Stoichiometry validation:** accepted and rejected reaction patterns, including catalyst count and coefficients.
- **Parameter validation:** missing, unknown, invalid, non-finite, and out-of-range values.
- **Parameter updates:** incremental updates and no partial state changes after a failed update.
- **Rate law:** a hand-calculated numerical example, zero-enzyme/zero-substrate limits, and appropriate saturation or limiting behavior.
- **Compiler integration:** registry lookup, construction through `ReactionDefinition`, returned tuple shape, provenance, and rate calculation through `SimulationReaction`.
- **Simulation behavior:** at least one integration test confirming that the reaction changes the expected species in the expected stoichiometric proportions.

Where possible, compare a coarse-grained model with its explicit mechanism in a regime where the assumptions of the coarse-grained approximation should hold. Document differences outside that regime rather than treating them automatically as bugs.

## 6. Contributor pull-request checklist

- [ ] Model equation, assumptions, intended domain, and limitations are documented.
- [ ] Species roles and any ordering convention are explicit.
- [ ] Parameter names, units, validation, and update semantics are documented.
- [ ] `supports_equilibrium_constant` accurately reflects the model's capabilities.
- [ ] Model, compiler, imports, package exports, and registry are updated.
- [ ] Tests cover model behavior, compiler wiring, and at least one simulation-level example.
- [ ] The existing test suite passes, and no unrelated refactoring is bundled with the model addition.
- [ ] Any new intermediate species are registered safely and are traceable to the source reaction.

## 7. Example: the experimental coarse-grained ordered Bi-Bi model

The current prototype accepts a reaction with two unit-stoichiometry substrates, two unit-stoichiometry products, and one catalyst. The first listed substrate binds first. The kinetic parameters are:

- `kcat`: catalytic turnover rate, inverse-time units;
- `K_A`: dissociation constant for the first substrate binding to free enzyme, concentration units;
- `K_B`: dissociation constant for the second substrate binding to the EA complex, concentration units.

It uses a rapid-equilibrium occupancy approximation for the ternary enzyme complex, does not explicitly track enzyme-bound intermediates, and currently has no reverse kinetics or product inhibition. The model therefore advertises `supports_equilibrium_constant = False`.

This prototype illustrates the extension path; it should not be interpreted as a universally applicable rate equation for all ordered Bi-Bi enzymes.
