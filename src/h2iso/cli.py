"""h2iso CLI — command-line interface for hydrogen isotope calculations.

Subcommands:
    h2iso flash     — Isothermal flash calculation
    h2iso column    — Solve a distillation column from JSON config
    h2iso flowsheet — Solve a multi-column flowsheet from JSON config
    h2iso sweep     — Parameter sweep over a flowsheet column
    h2iso export    — Convert column results between formats
    h2iso inventory — Six-zone tritium inventory of a column or flowsheet
    h2iso purify    — Non-condensable (He) purge branch design
    h2iso impurity  — Impurity disposition (top / dissolved / frozen)
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from h2iso.species import SPECIES_ORDER


def _parse_composition(spec: str) -> np.ndarray:
    """Parse composition string like 'D2:0.98,DT:0.02' into 6-element array."""
    z = np.zeros(6)
    for pair in spec.split(","):
        parts = pair.strip().split(":")
        if len(parts) != 2:
            raise ValueError(
                f"Invalid composition pair: '{pair}'. Use 'Species:fraction'."
            )
        name, val = parts[0].strip(), float(parts[1].strip())
        if name not in SPECIES_ORDER:
            raise ValueError(f"Unknown species '{name}'. Valid: {SPECIES_ORDER}")
        idx = SPECIES_ORDER.index(name)
        z[idx] = val
    if abs(z.sum() - 1.0) > 0.01:
        raise ValueError(f"Composition sums to {z.sum():.4f}, expected ~1.0")
    # Normalize
    z /= z.sum()
    return z


# ----------------------------------------------------------------------
# config helpers shared by the result-driven subcommands
# ----------------------------------------------------------------------

#: Fields accepted by :class:`h2iso.inventory.InventoryGeometry`.
INVENTORY_GEOMETRY_FIELDS = (
    "inside_diameter_m",
    "HETP_m",
    "condenser_volume_m3",
    "reboiler_volume_m3",
    "eps_condenser",
    "eps_stage",
    "eps_reboiler",
    "eps_packing",
)


def _die(msg: str) -> None:
    """Report a readable config error on stderr and exit with status 1."""
    print(f"Error: {msg}", file=sys.stderr)
    raise SystemExit(1)


def _read_json_config(path_str: str, what: str = "config") -> tuple[Path, dict]:
    """Load a JSON-object file, failing with a readable ``Error:`` message."""
    path = Path(path_str)
    if not path.exists():
        _die(f"{what} file not found: {path}")
    try:
        with open(path, encoding="utf-8") as f:
            cfg = json.load(f)
    except json.JSONDecodeError as exc:
        _die(f"{what} file is not valid JSON: {path} ({exc})")
    if not isinstance(cfg, dict):
        _die(f"{what} root must be a JSON object: {path} (got {type(cfg).__name__})")
    return path, cfg


def _require_fields(cfg: dict, fields, where: str) -> None:
    """Fail with a readable message when required config fields are missing."""
    missing = [key for key in fields if key not in cfg]
    if missing:
        _die(f"missing required field(s) in '{where}': " + ", ".join(missing))


def _numeric_array(values, where: str, label: str) -> np.ndarray:
    """Convert a config value to a float array, or fail with a readable message."""
    try:
        return np.asarray(values, dtype=float)
    except (TypeError, ValueError):
        _die(f"'{where}' {label} must be numeric; got {values!r}")


def _column_spec_from_config(cfg: dict, where: str):
    """Build a ColumnSpec from a column config, validating the feed first.

    Returns ``(n_stages, spec)``: ``n_stages`` is the requested stage count and
    ``spec`` the continuation start state (capped at 15 stages).
    """
    from h2iso.mesh.column import ColumnSpec

    feed_data = cfg.get("feed", cfg)
    if not isinstance(feed_data, dict):
        _die(f"'{where}.feed' must be a JSON object")
    if "composition_mole_fraction" in feed_data:
        feed_comp = feed_data["composition_mole_fraction"]
    else:
        feed_comp = cfg.get("feed_composition", {})
    if not isinstance(feed_comp, dict) or not feed_comp:
        _die(
            f"missing required field(s) in '{where}': "
            "feed.composition_mole_fraction (or feed_composition)"
        )
    feed = np.zeros(6)
    for sp, val in feed_comp.items():
        if sp in SPECIES_ORDER and val is not None:
            try:
                feed[SPECIES_ORDER.index(sp)] = float(val)
            except (TypeError, ValueError):
                _die(f"feed fraction for '{sp}' must be numeric in '{where}'")
    if feed.sum() == 0:
        _die(f"feed composition is all zeros in '{where}'")
    feed /= feed.sum()

    col_cfg = cfg.get("column", {})
    if not isinstance(col_cfg, dict):
        _die(f"'{where}.column' must be a JSON object")
    n_stages = col_cfg.get("n_stages", col_cfg.get("total_stages", 15))
    feed_stage = col_cfg.get("feed_stage", n_stages // 2)
    pressure = col_cfg.get("pressure_Pa", col_cfg.get("pressure_top_Pa", 101325))
    reflux_ratio = col_cfg.get("reflux_ratio", 10.0)
    df_ratio = col_cfg.get(
        "distillate_to_feed", col_cfg.get("distillate_to_feed_ratio", 0.5)
    )
    feed_flow = feed_data.get("total_flow_mol_h", cfg.get("feed_flow_mol_per_h", 100.0))

    spec = ColumnSpec(
        n_stages=min(n_stages, 15),  # Start small for continuation
        feed_stage=min(feed_stage, 14),
        feed_flow=feed_flow,
        feed_composition=feed,
        pressure=pressure,
        reflux_ratio=reflux_ratio,
        distillate_to_feed=df_ratio,
    )
    return n_stages, spec


def _solve_column(n_stages: int, spec):
    """Solve a column, using continuation above the direct-solve threshold."""
    from h2iso.mesh.column import Column
    from h2iso.mesh.continuation import ContinuationSolver

    if n_stages > 15:
        solver = ContinuationSolver()
        if n_stages > 30:
            solver.add_step("N", target=30, n_substeps=1)
        substeps = max(1, (n_stages - 30) // 15)
        solver.add_step("N", target=n_stages, n_substeps=substeps)
        return solver.solve(spec).final
    return Column(spec).solve()


def _column_result_from_dict(data: dict, where: str):
    """Build a ColumnResult from exported profile JSON (nested or flat format)."""
    from h2iso.mesh.column import ColumnResult

    if "profiles" in data:
        profiles = data["profiles"]
        if not isinstance(profiles, dict):
            _die(f"'{where}.profiles' must be a JSON object")
        _require_fields(profiles, ("T", "x", "y", "L", "V"), f"{where}.profiles")
        raw = (
            profiles["T"],
            profiles["x"],
            profiles["y"],
            profiles["L"],
            profiles["V"],
        )
        duties = data.get("heat_duties")
        if not isinstance(duties, dict):
            _die(f"missing required field(s) in '{where}': heat_duties")
        _require_fields(duties, ("condenser_W", "reboiler_W"), f"{where}.heat_duties")
        duty_pair = (duties["condenser_W"], duties["reboiler_W"])
        convergence = data.get("convergence", {})
    else:
        _require_fields(
            data,
            (
                "T_profile",
                "x_profile",
                "y_profile",
                "L_profile",
                "V_profile",
                "condenser_duty",
                "reboiler_duty",
            ),
            where,
        )
        raw = (
            data["T_profile"],
            data["x_profile"],
            data["y_profile"],
            data["L_profile"],
            data["V_profile"],
        )
        duty_pair = (data["condenser_duty"], data["reboiler_duty"])
        convergence = data.get("convergence_info", {})

    T = _numeric_array(raw[0], where, "T profile").ravel()
    n_stages = T.size
    if n_stages < 2:
        _die(f"'{where}' must hold at least 2 stages; got {n_stages}")

    matrices = []
    for label, values in (("x", raw[1]), ("y", raw[2])):
        mat = _numeric_array(values, where, f"{label} profile")
        if mat.ndim != 2 or mat.shape != (n_stages, len(SPECIES_ORDER)):
            _die(
                f"'{where}' {label} profile must have shape "
                f"({n_stages}, {len(SPECIES_ORDER)}); got {mat.shape}"
            )
        matrices.append(mat)

    vectors = []
    for label, values in (("L", raw[3]), ("V", raw[4])):
        vec = _numeric_array(values, where, f"{label} profile").ravel()
        if vec.size != n_stages:
            _die(f"'{where}' {label} profile must have {n_stages} entries")
        vectors.append(vec)

    try:
        condenser_duty, reboiler_duty = (float(duty_pair[0]), float(duty_pair[1]))
    except (TypeError, ValueError):
        _die(f"'{where}' heat duties must be numeric")

    return ColumnResult(
        T_profile=T,
        x_profile=matrices[0],
        y_profile=matrices[1],
        L_profile=vectors[0],
        V_profile=vectors[1],
        condenser_duty=condenser_duty,
        reboiler_duty=reboiler_duty,
        convergence_info=convergence if isinstance(convergence, dict) else {},
    )


def _column_result_from_config(cfg: dict, where: str):
    """Load a solved column: from ``profiles_path`` if given, else solve one."""
    if "profiles_path" in cfg:
        profiles_path, profiles_data = _read_json_config(str(cfg["profiles_path"]))
        return _column_result_from_dict(
            profiles_data, f"profiles_path ({profiles_path})"
        )
    if "feed" not in cfg and "feed_composition" not in cfg:
        _die(
            f"'{where}' must provide 'profiles_path' (JSON written by "
            "'h2iso export --format json' or 'h2iso column --output') or a "
            "column config with 'feed' + 'column'"
        )
    n_stages, spec = _column_spec_from_config(cfg, where)
    return _solve_column(n_stages, spec)


def _geometry_from_config(section, where: str):
    """Build an InventoryGeometry from a config section (None = defaults)."""
    from h2iso.inventory import InventoryGeometry

    if section is None:
        return InventoryGeometry()
    if not isinstance(section, dict):
        _die(f"'{where}' must be a JSON object")
    unknown = sorted(set(section) - set(INVENTORY_GEOMETRY_FIELDS))
    if unknown:
        _die(
            f"unknown field(s) in '{where}': {', '.join(unknown)} "
            f"(allowed: {', '.join(INVENTORY_GEOMETRY_FIELDS)})"
        )
    try:
        return InventoryGeometry(**section)
    except (TypeError, ValueError) as exc:
        _die(f"invalid '{where}': {exc}")


def _emit_result(
    payload: dict, out_name: str, args: argparse.Namespace, summary
) -> None:
    """Write the result JSON to the --output directory and echo it to stdout."""
    out_dir = Path(args.output) if args.output else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / out_name
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")

    if getattr(args, "json", False):
        print(json.dumps(payload, indent=2))
    else:
        for line in summary:
            print(line)
        print(f"\nResults written to {out_path}")


def cmd_flash(args: argparse.Namespace) -> None:
    """Execute flash subcommand."""
    from h2iso.vle.mixing import bubble_pressure, flash_TP, kvalue

    z = _parse_composition(args.z)
    T = args.T
    P = args.P

    K = kvalue(T, P, z)
    P_bub, _ = bubble_pressure(T, z)

    print(f"Flash at T = {T:.2f} K, P = {P:.0f} Pa")
    print(f"Bubble pressure: {P_bub:.0f} Pa")
    print()

    if P < P_bub:
        # Superheated or two-phase — do flash
        beta, x_liq, y_vap = flash_TP(T, P, z)
        print(f"Vapor fraction: {beta:.4f}")
        print()
        print(f"{'Species':<6} {'z_feed':<10} {'x_liq':<10} {'y_vap':<10} {'K_i':<10}")
        print("-" * 46)
        for i, sp in enumerate(SPECIES_ORDER):
            if z[i] > 1e-12 or x_liq[i] > 1e-12:
                print(
                    f"{sp:<6} {z[i]:<10.6f} {x_liq[i]:<10.6f} {y_vap[i]:<10.6f} {K[i]:<10.4f}"
                )
    else:
        # Subcooled liquid
        print("State: subcooled liquid (P > P_bubble)")
        print()
        print(f"{'Species':<6} {'z_feed':<10} {'K_i':<10}")
        print("-" * 26)
        for i, sp in enumerate(SPECIES_ORDER):
            if z[i] > 1e-12:
                print(f"{sp:<6} {z[i]:<10.6f} {K[i]:<10.4f}")


def cmd_column(args: argparse.Namespace) -> None:
    """Execute column subcommand."""
    from h2iso.mesh.export import export_csv, export_json

    _, cfg = _read_json_config(args.config)
    n_stages, spec = _column_spec_from_config(cfg, "config")

    # Use continuation if target > 15
    if n_stages > 15:
        print(f"Solving {n_stages}-stage column with continuation...")
    else:
        print(f"Solving {n_stages}-stage column...")
    col_result = _solve_column(n_stages, spec)

    # Output
    print(f"\nStatus: {col_result.convergence_info['status']}")
    print(f"Top composition:    {_format_comp(col_result.x_profile[0])}")
    print(f"Bottom composition: {_format_comp(col_result.x_profile[-1])}")
    print(
        f"T_top = {col_result.T_profile[0]:.2f} K, T_bot = {col_result.T_profile[-1]:.2f} K"
    )
    print(
        f"Q_cond = {col_result.condenser_duty:.1f} W, Q_reb = {col_result.reboiler_duty:.1f} W"
    )

    # Export
    out_dir = Path(args.output) if args.output else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)
    export_csv(col_result, out_dir / "profiles.csv")
    export_json(col_result, out_dir / "profiles.json")
    print(f"\nProfiles exported to {out_dir}/")


def cmd_export(args: argparse.Namespace) -> None:
    """Execute export subcommand."""
    from h2iso.mesh.export import export_csv, export_json, export_mat

    input_path = Path(args.input)
    _, data = _read_json_config(args.input, what="input")
    # Supports both the flat and the nested (export_json) profile formats
    result = _column_result_from_dict(data, f"input ({input_path})")

    output = (
        Path(args.output) if args.output else input_path.with_suffix(f".{args.format}")
    )

    fmt = args.format
    if fmt == "csv":
        export_csv(result, output)
    elif fmt == "json":
        export_json(result, output)
    elif fmt == "mat":
        export_mat(result, output)
    else:
        print(f"Error: unknown format '{fmt}'. Use csv, json, or mat.", file=sys.stderr)
        raise SystemExit(1)

    print(f"Exported to {output}")


def cmd_flowsheet(args: argparse.Namespace) -> None:
    """Execute flowsheet subcommand."""
    from h2iso.flowsheet.schema import load_flowsheet
    from h2iso.flowsheet.solver import SequentialModularSolver
    from h2iso.mesh.export import export_csv

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"Error: config file not found: {config_path}", file=sys.stderr)
        raise SystemExit(1)

    config = load_flowsheet(config_path)
    print(
        f"Flowsheet: {len(config.columns)} columns, {len(config.feeds)} feeds, "
        f"{len(config.tear_streams)} tear streams"
    )

    solver = SequentialModularSolver(
        config,
        method=args.method,
        continuation_substeps=3,
    )
    result = solver.solve(max_iter=args.max_iter, tol=args.tol)

    # Summary
    status = "CONVERGED" if result.converged else "NOT CONVERGED"
    print(f"\nStatus: {status}")
    print(f"Iterations: {result.iterations}")
    print(f"Tear residual: {result.tear_residual:.2e}")

    # Product streams
    print("\n--- Product Streams ---")
    for name, stream in sorted(result.streams.items()):
        if name.endswith("_distillate") or name.endswith("_bottoms"):
            comp_str = _format_comp(stream.composition)
            print(
                f"  {name}: flow={stream.flow:.2f} mol/h, T={stream.temperature:.2f} K"
            )
            print(f"    composition: {comp_str}")

    # Export
    out_dir = Path(args.output) if args.output else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)

    # Export column profiles
    for col_name, col_result in result.column_results.items():
        if col_result is not None:
            export_csv(col_result, out_dir / f"{col_name}_profiles.csv")

    # Export summary JSON
    summary = {
        "converged": result.converged,
        "iterations": result.iterations,
        "tear_residual": float(result.tear_residual),
        "method": args.method,
        "streams": {},
    }
    for name, stream in result.streams.items():
        summary["streams"][name] = {
            "flow_mol_h": float(stream.flow),
            "temperature_K": float(stream.temperature),
            "pressure_Pa": float(stream.pressure),
            "composition": {
                sp: float(stream.composition[i])
                for i, sp in enumerate(SPECIES_ORDER)
                if stream.composition[i] > 1e-12
            },
        }

    summary_path = out_dir / "summary.json"
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\nResults exported to {out_dir}/")


def cmd_sweep(args: argparse.Namespace) -> None:
    """Execute sweep subcommand."""
    from h2iso.flowsheet.schema import load_flowsheet
    from h2iso.flowsheet.sweep import ParameterSweep

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"Error: config file not found: {config_path}", file=sys.stderr)
        raise SystemExit(1)

    config = load_flowsheet(config_path)

    # Parse sweep values
    start, stop, step = args.start, args.stop, args.step
    if args.parameter == "n_stages":
        values = list(range(int(start), int(stop) + 1, int(step)))
    else:
        values = list(np.arange(start, stop + step * 0.5, step))

    print(f"Sweeping {args.parameter} on {args.column}: {values}")

    sweep = ParameterSweep(
        config,
        target_column=args.column,
        continuation_substeps=3,
        method="wegstein",
    )

    if args.parameter == "reflux_ratio":
        result = sweep.sweep_reflux_ratio(values, max_iter=args.max_iter, tol=args.tol)
    elif args.parameter == "n_stages":
        result = sweep.sweep_n_stages(values, max_iter=args.max_iter, tol=args.tol)
    elif args.parameter == "distillate_to_feed":
        result = sweep.sweep_distillate_to_feed(
            values, max_iter=args.max_iter, tol=args.tol
        )
    else:
        print(f"Error: unknown parameter '{args.parameter}'", file=sys.stderr)
        raise SystemExit(1)

    print(f"\nCompleted: {len(result.converged_points)}/{len(result.points)} converged")

    # Export
    out_dir = Path(args.output) if args.output else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "sweep_results.json"
    result.to_json(out_path)
    print(f"Results exported to {out_path}")


def cmd_inventory(args: argparse.Namespace) -> None:
    """Execute inventory subcommand (six-zone tritium inventory).

    Zone definitions follow Wang et al. (2022), DOI 10.1016/j.fusengdes.2022.113078:
    VC/VP/VR (gas in condenser / packed section / reboiler) and
    LC/LP/LR (liquid in condenser / packed section / reboiler).
    """
    from h2iso.inventory import (
        TRITIUM_MOLAR_MASS_T2_G_PER_MOL,
        evaluate_column_inventory,
        evaluate_flowsheet_inventory,
    )

    config_path, cfg = _read_json_config(args.config)
    is_flowsheet = "columns" in cfg

    if is_flowsheet:
        from h2iso.flowsheet.schema import load_flowsheet
        from h2iso.flowsheet.solver import SequentialModularSolver

        flowsheet = load_flowsheet(config_path)
        solver = SequentialModularSolver(
            flowsheet, method="wegstein", continuation_substeps=3
        )
        flowsheet_result = solver.solve(max_iter=args.max_iter, tol=args.tol)

        geometries = None
        geometries_cfg = cfg.get("geometries")
        if geometries_cfg is not None:
            if not isinstance(geometries_cfg, dict):
                _die("'geometries' must be a JSON object keyed by column name")
            geometries = {
                name: _geometry_from_config(section, f"geometries.{name}")
                for name, section in geometries_cfg.items()
            }
        inventory = evaluate_flowsheet_inventory(
            flowsheet_result, flowsheet, geometries
        )
        payload = inventory.to_dict()
        payload["mode"] = "flowsheet"
    else:
        column_result = _column_result_from_config(cfg, "config")
        geometry = _geometry_from_config(cfg.get("geometry"), "geometry")
        inventory = evaluate_column_inventory(
            column_result,
            geometry,
            cfg.get("pressure_Pa", 101325.0),
            cfg.get("column_name", "Column"),
        )
        payload = inventory.to_dict()
        payload["mode"] = "column"

    payload["input"] = str(config_path)
    summary = [
        f"Inventory mode: {payload['mode']}",
    ]
    if is_flowsheet:
        summary += [
            f"Total: {inventory.total_mol:.6f} mol T2 ({inventory.total_grams:.4f} g T2)",
            f"  gas: {inventory.total_gas_mol:.6f} mol  liquid: "
            f"{inventory.total_liquid_mol:.6f} mol",
        ]
    else:
        summary += [
            f"Column: {inventory.column_name}",
            f"Total: {inventory.total_mol:.6f} mol T2 "
            f"({inventory.total_mol * TRITIUM_MOLAR_MASS_T2_G_PER_MOL:.4f} g T2)",
            f"  gas: {inventory.total_gas_mol:.6f} mol  liquid: "
            f"{inventory.total_liquid_mol:.6f} mol",
            f"  VC={inventory.gas_condenser_mol:.6f} VP={inventory.gas_packed_mol:.6f} "
            f"VR={inventory.gas_reboiler_mol:.6f} mol",
            f"  LC={inventory.liquid_condenser_mol:.6f} "
            f"LP={inventory.liquid_packed_mol:.6f} "
            f"LR={inventory.liquid_reboiler_mol:.6f} mol",
        ]
    _emit_result(payload, "inventory.json", args, summary)


def cmd_purify(args: argparse.Namespace) -> None:
    """Execute purify subcommand (non-condensable helium purge branch design).

    This is the front-end purification stage: it sizes the bleed/purge stream
    that removes helium from a column top and reports the condensable losses.
    """
    from h2iso.purge import PurgeSpec, design_purge, max_feasible_enrichment

    _, cfg = _read_json_config(args.config)
    _require_fields(cfg, ("purge",), "config")
    purge_cfg = cfg["purge"]
    if not isinstance(purge_cfg, dict):
        _die("'purge' must be a JSON object")
    _require_fields(
        purge_cfg, ("he_flow_mol_h", "he_enrichment", "pressure_Pa"), "purge"
    )

    column_result = _column_result_from_config(cfg, "config")
    column_name = cfg.get("column_name", "Column")
    pressure = purge_cfg["pressure_Pa"]
    product_flow = purge_cfg.get("product_flow_mol_h")

    try:
        spec = PurgeSpec(
            column=column_name,
            he_enrichment=float(purge_cfg["he_enrichment"]),
            pressure_Pa=float(pressure),
            margin_K=float(purge_cfg.get("margin_K", 0.5)),
        )
        design = design_purge(
            column_result,
            float(purge_cfg["he_flow_mol_h"]),
            spec,
            pressure_Pa=float(pressure),
            product_flow_mol_h=None if product_flow is None else float(product_flow),
        )
        max_enrichment = max_feasible_enrichment(
            column_result, spec, pressure_Pa=float(pressure)
        )
    except (TypeError, ValueError) as exc:
        _die(f"purge design failed: {exc}")

    payload = design.to_dict()
    payload["max_feasible_enrichment"] = float(max_enrichment)
    summary = [
        f"Column: {design.column}",
        f"He purge: {design.he_flow_mol_h:.6f} mol/h at y_He={design.he_enrichment:.6f}",
        f"Vent T = {design.T_vent_K:.4f} K "
        f"(condenser {design.T_condenser_K:.4f} K, subcooling "
        f"{design.subcooling_K:.4f} K)",
        f"Condensable loss: {design.loss_total_mol_h:.6e} mol/h "
        f"({design.loss_per_he_mol:.6e} mol per mol He)",
        f"Tritium loss: {design.tritium_loss_mol_h:.6e} mol T/h",
        f"Feasible: {design.feasible} (limiting species: {design.limiting_species})",
        f"Max feasible He enrichment: {max_enrichment:.6f}",
    ]
    _emit_result(payload, "purification.json", args, summary)


def cmd_impurity(args: argparse.Namespace) -> None:
    """Execute impurity subcommand (per-species disposition in a cold column)."""
    from h2iso.impurities import IMPURITY_ORDER, column_impurity_disposition

    _, cfg = _read_json_config(args.config)
    _require_fields(
        cfg, ("feed_composition", "feed_flow_mol_h", "T_min", "T_max"), "config"
    )

    composition = cfg["feed_composition"]
    if not isinstance(composition, dict):
        _die("'feed_composition' must be a JSON object of species -> mole fraction")
    unknown = sorted(set(composition) - set(IMPURITY_ORDER))
    if unknown:
        _die(
            f"unknown species in 'feed_composition': {', '.join(unknown)} "
            f"(supported: {', '.join(IMPURITY_ORDER)})"
        )

    try:
        dispositions = column_impurity_disposition(
            {sp: float(val) for sp, val in composition.items()},
            float(cfg["feed_flow_mol_h"]),
            float(cfg["T_min"]),
            float(cfg["T_max"]),
            liquid_flow_mol_h=cfg.get("liquid_flow_mol_h"),
            solubility_ppm=cfg.get("solubility_ppm"),
        )
    except (TypeError, ValueError, KeyError) as exc:
        _die(f"impurity disposition failed: {exc}")

    payload = {
        "T_min_K": float(cfg["T_min"]),
        "T_max_K": float(cfg["T_max"]),
        "feed_flow_mol_h": float(cfg["feed_flow_mol_h"]),
        "species": [item.to_dict() for item in dispositions],
        "totals_mol_h": {
            "to_top": float(sum(item.to_top_mol_h for item in dispositions)),
            "dissolved": float(sum(item.dissolved_mol_h for item in dispositions)),
            "frozen": float(sum(item.frozen_mol_h for item in dispositions)),
        },
    }
    summary = [
        f"Temperature window: {payload['T_min_K']:.4f} - {payload['T_max_K']:.4f} K",
        f"Feed flow: {payload['feed_flow_mol_h']:.6f} mol/h",
    ]
    for item in dispositions:
        summary.append(
            f"  {item.species:<4s} {item.status:<10s} "
            f"to_top={item.to_top_mol_h:.6e} "
            f"dissolved={item.dissolved_mol_h:.6e} "
            f"frozen={item.frozen_mol_h:.6e} mol/h"
        )
    summary.append(
        "Totals (mol/h): "
        f"to_top={payload['totals_mol_h']['to_top']:.6e} "
        f"dissolved={payload['totals_mol_h']['dissolved']:.6e} "
        f"frozen={payload['totals_mol_h']['frozen']:.6e}"
    )
    _emit_result(payload, "impurity_disposition.json", args, summary)


def _format_comp(x: np.ndarray) -> str:
    """Format composition array as readable string."""
    parts = []
    for i, sp in enumerate(SPECIES_ORDER):
        if x[i] > 1e-6:
            parts.append(f"{sp}={x[i]:.4%}")
    return ", ".join(parts)


def main():
    """CLI entry point."""
    parser = argparse.ArgumentParser(
        prog="h2iso",
        description="Hydrogen isotope cryogenic VLE and distillation solver",
    )
    parser.add_argument("--version", action="version", version="h2iso 0.1.0")
    subparsers = parser.add_subparsers(dest="command")

    # flash subcommand
    flash_p = subparsers.add_parser("flash", help="Isothermal flash calculation")
    flash_p.add_argument("--T", type=float, required=True, help="Temperature (K)")
    flash_p.add_argument("--P", type=float, required=True, help="Pressure (Pa)")
    flash_p.add_argument(
        "--z", type=str, required=True, help="Composition, e.g. 'D2:0.98,DT:0.02'"
    )

    # column subcommand
    col_p = subparsers.add_parser(
        "column", help="Solve distillation column from JSON config"
    )
    col_p.add_argument(
        "--config", type=str, required=True, help="Column config JSON file"
    )
    col_p.add_argument(
        "--output", type=str, default=None, help="Output directory (default: current)"
    )

    # flowsheet subcommand
    fs_p = subparsers.add_parser(
        "flowsheet", help="Solve multi-column flowsheet from JSON config"
    )
    fs_p.add_argument(
        "--config", type=str, required=True, help="Flowsheet config JSON file"
    )
    fs_p.add_argument(
        "--output", type=str, default=None, help="Output directory (default: current)"
    )
    fs_p.add_argument(
        "--max-iter",
        type=int,
        default=50,
        help="Max tear stream iterations (default: 50)",
    )
    fs_p.add_argument(
        "--tol", type=float, default=1e-4, help="Convergence tolerance (default: 1e-4)"
    )
    fs_p.add_argument(
        "--method",
        type=str,
        choices=["wegstein", "direct"],
        default="wegstein",
        help="Convergence method (default: wegstein)",
    )

    # sweep subcommand
    sw_p = subparsers.add_parser(
        "sweep", help="Parameter sweep over a flowsheet column"
    )
    sw_p.add_argument(
        "--config", type=str, required=True, help="Flowsheet config JSON file"
    )
    sw_p.add_argument(
        "--column", type=str, required=True, help="Target column name (e.g., CD2)"
    )
    sw_p.add_argument(
        "--parameter",
        type=str,
        required=True,
        choices=["reflux_ratio", "n_stages", "distillate_to_feed"],
        help="Parameter to sweep",
    )
    sw_p.add_argument("--start", type=float, required=True, help="Start value")
    sw_p.add_argument("--stop", type=float, required=True, help="Stop value")
    sw_p.add_argument("--step", type=float, required=True, help="Step size")
    sw_p.add_argument(
        "--output", type=str, default=None, help="Output directory (default: current)"
    )
    sw_p.add_argument(
        "--max-iter", type=int, default=50, help="Max iterations per solve"
    )
    sw_p.add_argument("--tol", type=float, default=1e-4, help="Convergence tolerance")

    # export subcommand
    exp_p = subparsers.add_parser(
        "export", help="Convert column results between formats"
    )
    exp_p.add_argument(
        "--input", type=str, required=True, help="Input JSON results file"
    )
    exp_p.add_argument(
        "--format",
        type=str,
        choices=["csv", "json", "mat"],
        default="csv",
        help="Output format",
    )
    exp_p.add_argument("--output", type=str, default=None, help="Output file path")

    # inventory subcommand
    inv_p = subparsers.add_parser(
        "inventory", help="Six-zone tritium inventory of a column or flowsheet"
    )
    inv_p.add_argument("--config", type=str, required=True, help="Config JSON file")
    inv_p.add_argument(
        "--output", type=str, default=None, help="Output directory (default: current)"
    )
    inv_p.add_argument(
        "--json", action="store_true", help="Print the result JSON to stdout"
    )
    inv_p.add_argument(
        "--max-iter",
        type=int,
        default=50,
        help="Max flowsheet iterations, flowsheet configs only (default: 50)",
    )
    inv_p.add_argument(
        "--tol", type=float, default=1e-4, help="Flowsheet tolerance (default: 1e-4)"
    )

    # purify subcommand
    pur_p = subparsers.add_parser(
        "purify", help="Non-condensable (He) purge branch design"
    )
    pur_p.add_argument("--config", type=str, required=True, help="Config JSON file")
    pur_p.add_argument(
        "--output", type=str, default=None, help="Output directory (default: current)"
    )
    pur_p.add_argument(
        "--json", action="store_true", help="Print the result JSON to stdout"
    )

    # impurity subcommand
    imp_p = subparsers.add_parser(
        "impurity", help="Impurity disposition (top / dissolved / frozen)"
    )
    imp_p.add_argument("--config", type=str, required=True, help="Config JSON file")
    imp_p.add_argument(
        "--output", type=str, default=None, help="Output directory (default: current)"
    )
    imp_p.add_argument(
        "--json", action="store_true", help="Print the result JSON to stdout"
    )

    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        raise SystemExit(0)

    if args.command == "flash":
        cmd_flash(args)
    elif args.command == "column":
        cmd_column(args)
    elif args.command == "flowsheet":
        cmd_flowsheet(args)
    elif args.command == "sweep":
        cmd_sweep(args)
    elif args.command == "export":
        cmd_export(args)
    elif args.command == "inventory":
        cmd_inventory(args)
    elif args.command == "purify":
        cmd_purify(args)
    elif args.command == "impurity":
        cmd_impurity(args)


if __name__ == "__main__":
    main()
