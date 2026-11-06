---
note_id: "2026-11-06-b4-tricys-1000s-partial"
date: "2026-11-06"
author_agent: "dev-orchestrator"
pr_ref: "9"
change_scope:
  - "docs/notes/2026-11-06-b4-tricys-1000s-partial.md"
---

# B.4 (tricys 1000 s): PARTIALLY MET — the run works, the delivered artifacts do not

Deliverable item **B.4** of the 2026-10-22 hand-over asks that the
initialization artifact be consumed by "at least one ISS L3 model in tricys"
and simulated for 1000 s. This note records a split verdict taken after an
actual run, and is deliberately explicit about which half is which.

**Verdict: PARTIALLY MET.** The tricys side now has a real 1000 s run with the
ISS L3 core in place (section 1). The *delivered* `.mos` and override file
cannot be consumed by any model, for three independent reasons (section 2).
PR #9 stays **Draft** while that defect is open.

## 1. What was actually run

Baseline: `tricys/example/example_data/v2_examples/10_cosim_parameter_injection/`
exists **only on branch `v2.0` (`9e3ebdf`)**; it is absent from
`feature/h2iso-tricys-integration` (`04d75fd`, diverged 19/42) and from
`asipp/main`. The run therefore used `v2.0`.

The example was copied to a scratch directory and re-parameterised for a 1000 s
window (`stopTime` is authored in **hours** in this schema, so `1000 s` is
`0.2777777778`):

```
stopTime : 0.2777777778 h      (= 1000 s)
stepSize : 0.002 h             (= 7.2 s)
injection: file                (override_cycle.txt; the live h2iso handler is
                                not usable here — this venv has no h2iso/casadi)
```

Command: `python -m tricys.main run -c lab_1000s.yaml`, tricys venv, OMC 1.27.0.

Observed:

| Event | Result |
|---|---|
| Submodel substitution | `example_model.I_ISS -> Generic_ISS_Adapters.ISS_I_Adapter`, `O_ISS -> ISS_O_Adapter`; port-compatibility check **PASSED** |
| Library load | `Generic_ISS.mo` / `Generic_ISS_Adapters.mo` loaded `True` |
| Parameter injection | `-overrideFile override_cycle.txt`; **0** "override variable name not found"; resolved onto `i_iss.core.CD1..CD4` / `o_iss.core.CD1..CD3` |
| OMC | `simulate(..., stopTime=1000.0000000800001, numberOfIntervals=138, dassl)` -> "The simulation finished successfully"; process **exit 0** |
| Data | 140 samples, `time` 0 -> **1000.000000 s**, all values finite; `sds.I[1]` 3000 -> 2750.8 (monotone), `blanket.I[1]` 0 -> 2.94 |

Evidence: `analysis/20261106-b4-tricys-1000s/` in the delivery package
(`tricys_1000s_results.h5`, `sha256 f2b0db9e5fdb24cefddacff078795d1013492771e4f49a58f2a1c083c2b8a7c4`).

So the statement "an ISS L3 model in tricys simulates for 1000 s" is
**demonstrated**.

## 2. Why the delivered artifacts are still not usable

The 1000 s run above used tricys's own `override_cycle.txt` (`CD1.T_top` family),
**not** the delivered files. Three independent blockers:

1. **`cd2_init.mos` is not executable.** OMC 1.27.0:
   `Error: Class setInitXml not found in scope <global scope>`. The file holds
   19 `setInitXml(...)` calls and **zero** `loadFile` / `simulate` commands — it
   is a parameter fragment, not a script. (`setInitXmlStartValue` does exist in
   OMC 1.27.0, but h2iso emits the 2-argument `setInitXml`, which does not.)

2. **The target model name does not exist.** The `.mos` targets `Demo.CD2` and
   the override targets prefix `CD2`. `Demo.CD2` appears nowhere: the delivery
   package contains **0** `.mo` files, and neither the h2iso repo nor tricys
   defines it. In the string it is a placeholder in a demo script.

3. **The variable schema does not match any model.** The delivered override
   uses `T_init / x_*_init / y_*_init / L_init / V_init / Q_cond / Q_reb /
   holdup_l_init / holdup_v_init / murphree_eff` at 75-stage resolution.
   `Generic_ISS.Column_0D_6` is a **0-D lumped** unit declaring
   `T_top / T_bottom / tau / N_stages / R / m_top_ref[6] / m_bottom_ref[6]`
   (`annotation(Evaluate=false)`). Applying the delivered override to it
   produces **1277** "override variable name not found" warnings.

Note `CD2` itself *does* exist — as an instance `Column_0D_6 CD1, CD2, CD3, CD4`
inside `Generic_ISS.ISS_I_Core`. The defect is name/schema, not absence of a
column instance. (An earlier draft of this analysis asserted the model was
missing; an independent falsification pass corrected that.)

**Root cause:** the delivery used the wrong h2iso exporter. The repository
already contains the exporter that matches tricys
(`generate_override_from_results` -> `CDn.T_top` / `m_top_ref[i]`, the family
already used by `tests/modelica/*/override_issi.txt` and by tricys's own
`v2_examples/10_cosim_parameter_injection`). The delivery instead used
`generate_init_script` / `generate_override_file`, which emit the `*_init`
family for a stage-resolved model that h2iso does not generate and tricys does
not contain.

## 3. Limits of the observed run

- `i_iss.to_SDS[1]` and `o_iss.to_SDS[1]` are **0 for the whole 1000 s window**.
  The ISS core is instantiated and parameterised, but no throughput is
  observable at this horizon — 1000 s is very short against the 5000 h design
  case.
- The run used `injection_type: "file"`. The `handler` (live h2iso Wegstein)
  path was not exercised: the tricys venv has neither `h2iso` nor `casadi`
  installed.
- The synthetic test fixture `MiniCD`
  (`tests/e2e/test_modelica_init_override.py`) does declare the `*_init` family,
  but it is an interface dummy (no separation physics), is not a committed
  `.mo`, and its test is skipped on this machine (`casadi` unavailable). It is
  not evidence that the delivered schema has a real consumer.

## 4. Status and next step

- Item B.4: **PARTIALLY MET** — tricys-side 1000 s demonstrated; delivered
  artifacts not consumed.
- PR #9 stays **Draft**. No acceptance criterion was changed by this note.
- Minimum fix on the delivery side: emit the `CDn.T_top` / `m_top_ref[i]`
  family (already implemented in this repository), or supply the stage-resolved
  model that the `*_init` family targets — and state how a 75-stage profile is
  projected onto a 0-D lumped unit.
