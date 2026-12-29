# First-in-human dose

Works from animal results to a cautious first human dose, predicted drug levels and dose steps. **For planning and learning only. Never use it to dose a person.**

- **Safety limit:** converts each animal dose without harm to a human equivalent dose and divides by a safety factor, following the FDA's 2005 guidance.
- **Expected effect:** the smallest dose expected to act (MABEL), from potency, unbound share and predicted peak level. The page suggests the lower of the two limits.
- **Animals to people:** predicts human clearance and volume from body weight, with a cross-check and a warning when simple scaling is less reliable.
- **Drug levels and effect:** single or repeated doses by mouth, injection or infusion.
- **Dose steps:** each step's exposure compared with the animal limit.

Everything runs in the browser. There is no server, no key and no network access.

## Checks

The tests compare the conversions with the FDA's table and worked examples, the drug levels with a differential-equation solver, and the scaling with numpy.

## Limits

Proof of concept, not validated. Toxicology, pharmacology and clinical experts must set any real first dose, and regulators must agree it.

- One compartment and constant clearance: no saturation, active metabolites or target-mediated clearance.
- Effect follows the blood level directly, with no delay.
- Exposure limits assume people and animals respond alike at the same total exposure, and ignore differences in protein binding between species.
- Without a measured animal exposure, the limit is estimated from dose and clearance as if all of the dose were absorbed.

## Change it

    python3 build.py                 # joins src/ into index.html
    node --test "tests/*.mjs"        # runs the checks
    python3 tests/make_reference.py  # rebuilds the reference numbers (needs numpy and scipy)

GitHub Pages serves `index.html` from the main branch.
