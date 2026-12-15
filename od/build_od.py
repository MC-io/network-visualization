"""Estimate an origin-destination matrix between the coarse zones (zones_coarse.json).

Doubly constrained gravity model on the coarse graph's bus times, balanced by Furness:
- productions: population (2017 blocks, optionally scaled to district totals of another
  year) x a trip rate, or district totals (e.g. the PMUS trips generated) shared by population;
- attractions: a weighted mix of population and OpenStreetMap POI categories, optionally
  scaled to district totals (e.g. the PMUS trips attracted);
- deterrence exp(-beta x cost), beta given, ln 2 / median cost (the optimizer's placeholder
  rule) or calibrated to a target mean trip time.

Every matrix written is labelled provisional until the calibration targets are checked
(PROVISIONAL=true). Method, sources and open questions: docs/od_matrix_plan.md.

    python od/build_od.py [settings.env]      # default: od/od.env
"""

import csv
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from blocks import load_blocks  # noqa: E402
from coarse import travel_times  # noqa: E402
from env_file import read_env  # noqa: E402
from json_files import load_json, save_json  # noqa: E402

import gravity  # noqa: E402
import pois as poi_module  # noqa: E402

# INEI district codes (UBIGEO) of the province of Arequipa that appear in the coarse layer
DISTRICT_NAMES = {
    "040101": "Arequipa",
    "040102": "Alto Selva Alegre",
    "040103": "Cayma",
    "040104": "Cerro Colorado",
    "040105": "Characato",
    "040106": "Chiguata",
    "040107": "Jacobo Hunter",
    "040109": "Mariano Melgar",
    "040110": "Miraflores",
    "040111": "Mollebaya",
    "040112": "Paucarpata",
    "040116": "Sabandia",
    "040117": "Sachaca",
    "040122": "Socabaya",
    "040123": "Tiabaya",
    "040124": "Uchumayo",
    "040126": "Yanahuara",
    "040128": "Yura",
    "040129": "Jose Luis Bustamante y Rivero",
}

# PMUS (printed p.55): public-transport desire lines with the district of Arequipa above
# 2,500 trips/h per direction, AM peak 2017
PMUS_DESIRE_LINES = ["040104", "040102", "040112", "040129"]
CENTRE = "040101"


# ----------------------------------------------------------------------------- inputs

def zone_district_population(zones, ftc, blocks, district_scale):
    """Population of every (coarse zone, district) pair, from the census blocks.

    district_scale multiplies each district's blocks (1 when no newer totals are given).
    """
    pop = {}
    for row, district, _, _, coarse, _, _ in ftc["blocks"]:
        key = (coarse, district)
        pop[key] = pop.get(key, 0.0) + blocks[row]["population"] * district_scale.get(district, 1.0)
    assert {z for z, _ in pop} <= {z["id"] for z in zones}
    return pop


def district_scale_factors(path, pop_2017_by_district):
    """district -> population in the newer year / 2017 block population (empty path: no scaling)."""
    if not path:
        return {}
    newer = {row["ubigeo"].zfill(6): float(row["population"]) for row in _read_csv(path) if row["population"]}
    missing = sorted(set(pop_2017_by_district) - set(newer))
    if missing:
        raise ValueError(f"{path} has no population for district(s) {', '.join(missing)}")
    return {d: newer[d] / pop_2017_by_district[d] for d in pop_2017_by_district}


def district_targets(spec, label):
    """{district: value} from 'file.csv column', skipping empty cells; None if spec is empty."""
    if not spec:
        return None
    path, column = spec
    values = {}
    for row in _read_csv(path):
        if column not in row:
            raise ValueError(f"{path} has no column {column!r} for {label}")
        if row[column].strip():
            values[row["ubigeo"].zfill(6)] = float(row[column])
    return values


def _read_csv(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def spread(pair_mass, n, targets, label):
    """Zone totals from (zone, district) masses.

    Without targets, the masses summed per zone. With targets, each district's target is
    shared among its zones in proportion to their mass there. A district with mass but no
    target takes the mean target per unit of mass of the districts that have one.
    """
    by_district = {}
    for (_, d), m in pair_mass.items():
        by_district[d] = by_district.get(d, 0.0) + m
    report = {"districts_without_target": []}
    if targets is None:
        rate = {d: 1.0 for d in by_district}
    else:
        covered = [d for d in by_district if d in targets]
        mean_rate = sum(targets[d] for d in covered) / sum(by_district[d] for d in covered)
        rate = {}
        for d in sorted(by_district):
            if d in targets:
                rate[d] = targets[d] / by_district[d] if by_district[d] > 0 else 0.0
            else:
                rate[d] = mean_rate
                report["districts_without_target"].append(d)
        unused = sorted(set(targets) - set(by_district))
        report["targets_outside_layer"] = {d: targets[d] for d in unused}
    totals = np.zeros(n)
    for (z, d), m in sorted(pair_mass.items()):
        totals[z] += m * rate[d]
    if report["districts_without_target"]:
        print(f"  {label}: no target for {', '.join(report['districts_without_target'])}; used the mean rate")
    return totals, report


def attraction_mass(pair_pop, amounts, weights):
    """(zone, district) -> sum over proxies of weight x the pair's share of that proxy."""
    proxies = {"population": pair_pop, **amounts}
    mass = {}
    for name, weight in weights.items():
        values = proxies[name]
        total = sum(values.values())
        if total <= 0:
            raise ValueError(f"attraction proxy {name!r} is zero everywhere")
        for key, v in values.items():
            mass[key] = mass.get(key, 0.0) + weight * v / total
    return mass


def cost_matrix(zones, graph, access):
    """Generalised cost in minutes: shortest bus time between medoids, plus walking access
    at both ends (access = none, flat or tobler). The intrazonal cost is filled in later."""
    n = len(zones)
    ivt = travel_times(n, graph["edges"])
    if not np.isfinite(ivt).all():
        raise ValueError("graph_coarse.json is not connected")
    walk = np.zeros(n)
    if access != "none":
        key = "mean_walk_min" if access == "flat" else "mean_walk_tobler_min"
        walk = np.array([z[key] for z in zones])
    return ivt, walk


# ----------------------------------------------------------------------------- checks

def district_matrix(matrix, zone_district, districts):
    index = {d: k for k, d in enumerate(districts)}
    m = np.zeros((len(districts), len(districts)))
    for i, di in enumerate(zone_district):
        for j, dj in enumerate(zone_district):
            m[index[di], index[dj]] += matrix[i, j]
    return m


def checks(matrix, cost, productions, attractions, zone_district, districts, p_targets, a_targets, inei, iterations, error):
    n = len(productions)
    total = float(matrix.sum())
    off = ~np.eye(n, dtype=bool)
    dm = district_matrix(matrix, zone_district, districts)
    index = {d: k for k, d in enumerate(districts)}
    result = {
        "total_trips": round(total, 1),
        "furness_iterations": iterations,
        "furness_max_relative_error": float(f"{error:.3g}"),
        "row_sums_max_relative_error": float(f"{np.max(np.abs(matrix.sum(1) - productions) / np.maximum(productions, 1e-12)):.3g}"),
        "col_sums_max_relative_error": float(f"{np.max(np.abs(matrix.sum(0) - attractions * productions.sum() / attractions.sum()) / np.maximum(attractions, 1e-12)):.3g}"),
        "mean_cost_min": round(gravity.mean_cost(matrix, cost), 2),
        "mean_cost_interzonal_min": round(float((matrix * cost)[off].sum() / matrix[off].sum()), 2),
        "median_cost_min": round(gravity.weighted_median(cost.ravel(), matrix.ravel()), 2),
        "intrazonal_share": round(float(np.trace(matrix) / total), 4),
        "intra_district_share": round(float(np.trace(dm) / total), 4),
        "share_to_centre_district": round(float(dm[:, index[CENTRE]].sum() / total), 4),
        "cost_histogram": gravity.cost_histogram(matrix, cost, 10),
    }
    if p_targets is not None:
        result["district_productions_vs_target"] = {
            d: [round(float(dm[index[d]].sum()), 1), p_targets.get(d)] for d in districts
        }
    if a_targets is not None:
        scale = productions.sum() / attractions.sum()
        result["district_attractions_vs_target_scaled"] = {
            d: [round(float(dm[:, index[d]].sum()), 1), None if d not in a_targets else round(a_targets[d] * scale, 1)]
            for d in districts
        }
    c = index[CENTRE]
    result["pmus_desire_lines_trips_h"] = {
        d: {"to_centre": round(float(dm[index[d], c]), 1), "from_centre": round(float(dm[c, index[d]]), 1)}
        for d in PMUS_DESIRE_LINES
    }
    if inei:
        result["intra_district_share_vs_inei_retention"] = {
            d: [round(float(dm[index[d], index[d]] / dm[index[d]].sum()), 3), inei[d]] for d in districts if d in inei
        }
    return result


def print_checks(name, beta, beta_rule, placeholder_beta, c, districts):
    print(f"\n{name}: beta {beta:.4f} ({beta_rule}); placeholder ln2/median would be {placeholder_beta:.4f}")
    print(f"  Total {c['total_trips']:,.0f} trips, Furness {c['furness_iterations']} iterations, max error {c['furness_max_relative_error']}")
    print(f"  Mean cost {c['mean_cost_min']} min (interzonal {c['mean_cost_interzonal_min']}), median {c['median_cost_min']} min")
    print(f"  Intrazonal {c['intrazonal_share']:.1%}, within a district {c['intra_district_share']:.1%}, "
          f"to the district of Arequipa {c['share_to_centre_district']:.1%}")
    bands = ", ".join(f"{int(b['from_min'])}-{int(b['to_min'])}: {b['share']:.0%}" for b in c["cost_histogram"] if b["share"] >= 0.005)
    print(f"  Trip cost bands (min): {bands}")
    print("  PMUS desire lines with Arequipa (> 2,500 trips/h per direction in the PMUS):")
    for d, v in c["pmus_desire_lines_trips_h"].items():
        print(f"    {DISTRICT_NAMES[d]:<30} to centre {v['to_centre']:>8,.0f}   from centre {v['from_centre']:>8,.0f}")
    if "intra_district_share_vs_inei_retention" in c:
        print("  Trips staying in their district vs INEI 2017 work retention (different trip definitions):")
        for d, (model, inei) in c["intra_district_share_vs_inei_retention"].items():
            print(f"    {DISTRICT_NAMES[d]:<30} model {model:>6.1%}   INEI work {inei / 100:>6.1%}")


# ----------------------------------------------------------------------------- run

def build(args, beta_value=None, weights=None):
    """One matrix with the settings (beta_value and weights override the settings)."""
    zones = load_json(args.zones_coarse)["zones"]
    graph = load_json(args.graph_coarse)
    ftc = load_json(args.fine_to_coarse)
    blocks = load_blocks(args.blocks)
    n = len(zones)
    if [z["id"] for z in zones] != list(range(n)):
        raise ValueError("zone ids in zones_coarse.json must be 0..n-1 in order")

    pop_2017 = zone_district_population(zones, ftc, blocks, {})
    by_district = {}
    for (_, d), p in pop_2017.items():
        by_district[d] = by_district.get(d, 0.0) + p
    scale = district_scale_factors(args.district_population, by_district)
    pair_pop = zone_district_population(zones, ftc, blocks, scale)
    districts = sorted(by_district)

    p_targets = district_targets(args.production_targets, "productions")
    a_targets = district_targets(args.attraction_targets, "attractions")
    if p_targets is None:
        pair_prod = {k: v * args.trip_rate for k, v in pair_pop.items()}
    else:
        pair_prod = pair_pop
    productions, p_report = spread(pair_prod, n, p_targets, "productions")

    pois = poi_module.load_pois(args.pois, args.metro_box_corners)
    rows = [r for r, *_ in ftc["blocks"]]
    poi_blocks = [blocks[r] for r in rows]
    block_coarse = [c for _, _, _, _, c, _, _ in ftc["blocks"]]
    amounts, poi_report = poi_module.aggregate(pois, poi_blocks, block_coarse, n, args.poi_max_block_m)
    weights = weights or args.attraction_weights
    mass = attraction_mass(pair_pop, amounts, weights)
    attractions, a_report = spread(mass, n, a_targets, "attractions")

    ivt, walk = cost_matrix(zones, graph, args.access_time)
    cost = ivt + walk[:, None] + walk[None, :]
    nearest = np.where(np.eye(n, dtype=bool), np.inf, ivt).min(axis=1)
    np.fill_diagonal(cost, args.intrazonal_factor * nearest + 2 * walk)
    deter_mask = np.ones((n, n))
    if args.intrazonal == "drop":
        np.fill_diagonal(deter_mask, 0.0)

    off = ~np.eye(n, dtype=bool)
    placeholder_beta = math.log(2) / gravity.weighted_median(cost[off], np.outer(productions, attractions)[off])
    if beta_value is not None:
        beta, rule = beta_value, "ensemble member"
    elif args.beta == "calibrate":
        beta = calibrate_masked(productions, attractions, cost, deter_mask, args.target_mean_min)
        rule = f"calibrated to a mean trip cost of {args.target_mean_min:g} min"
    elif args.beta == "median":
        beta, rule = placeholder_beta, "ln 2 / P x A weighted median cost (placeholder rule)"
    else:
        beta, rule = float(args.beta), "given"
    matrix, iterations, error = gravity.furness(productions, attractions, np.exp(-beta * cost) * deter_mask)

    inei = None
    if args.inei_targets:
        inei = {row["ubigeo"]: float(row["work_14plus_retention_pct"]) for row in _read_csv(args.inei_targets)}
    zone_district = [z["district"] for z in zones]
    result_checks = checks(matrix, cost, productions, attractions, zone_district, districts, p_targets, a_targets, inei, iterations, error)
    return SimpleNamespace(
        zones=zones, matrix=matrix, cost=cost, ivt=ivt, productions=productions, attractions=attractions,
        beta=beta, beta_rule=rule, placeholder_beta=placeholder_beta, weights=weights, checks=result_checks,
        districts=districts, scale=scale, p_report=p_report, a_report=a_report, poi_report=poi_report,
        pois_downloaded=pois["downloaded"],
    )


def calibrate_masked(productions, attractions, cost, mask, target):
    if mask.min() == 1:
        return gravity.calibrate_beta(productions, attractions, cost, target)
    # Intrazonal pairs dropped: calibrate with their cost set so high they carry no trips
    blocked = np.where(mask > 0, cost, 1e6)
    return gravity.calibrate_beta(productions, attractions, blocked, target)


def save(args, run, name, extra=None):
    out = Path(args.output_dir).resolve() / f"od_{name}.json"
    status = "PROVISIONAL: not calibrated or checked against the targets; do not draw conclusions from it" if args.provisional else "calibrated"
    data = {
        "status": status,
        "provisional": args.provisional,
        "name": name,
        "units": args.units,
        "zones_file": "zones_coarse.json",
        "zones": [z["id"] for z in run.zones],
        "zone_district": [z["district"] for z in run.zones],
        "method": "doubly constrained gravity, exp(-beta x cost), Furness balancing (docs/od_matrix_plan.md)",
        "settings": {
            "production_targets": " ".join(args.production_targets_text.split()) or None,
            "attraction_targets": " ".join(args.attraction_targets_text.split()) or None,
            "trip_rate": args.trip_rate if not args.production_targets else None,
            "district_population": bool(args.district_population),
            "attraction_weights": run.weights,
            "poi_max_block_m": args.poi_max_block_m,
            "pois_downloaded": run.pois_downloaded,
            "access_time": args.access_time,
            "intrazonal": args.intrazonal,
            "intrazonal_factor": args.intrazonal_factor,
            "beta": round(run.beta, 6),
            "beta_rule": run.beta_rule,
            "placeholder_beta": round(run.placeholder_beta, 6),
            "target_mean_min": args.target_mean_min if args.beta == "calibrate" else None,
        },
        "productions": [round(float(v), 4) for v in run.productions],
        "attractions": [round(float(v), 4) for v in run.attractions * run.productions.sum() / run.attractions.sum()],
        "checks": run.checks,
        "poi_report": run.poi_report,
        "matrix": [[round(float(v), 4) for v in row] for row in run.matrix],
    }
    if extra:
        data["ensemble_member"] = extra
    save_json(data, out)
    if args.demand_txt:
        txt = out.with_name(f"od_{name}_demand.txt")
        tmp = txt.with_name(txt.name + ".tmp")
        tmp.write_text("\n".join(" ".join(f"{v:.4f}" for v in row) for row in run.matrix) + "\n", encoding="utf-8")
        tmp.replace(txt)
    return out


def ensemble(args, base):
    """Members over beta factors x attraction-weight draws (Dirichlet around the weights, seeded)."""
    if not args.ensemble_beta_factors and not args.ensemble_weight_draws:
        return
    rng = np.random.default_rng(args.ensemble_seed)
    names = list(base.weights)
    base_w = np.array([base.weights[k] for k in names])
    weight_sets = [base.weights]
    for _ in range(args.ensemble_weight_draws):
        draw = rng.dirichlet(base_w * args.ensemble_concentration)
        weight_sets.append({k: round(float(w), 4) for k, w in zip(names, draw)})
    factors = args.ensemble_beta_factors or [1.0]
    print(f"\nEnsemble: {len(factors)} beta factor(s) x {len(weight_sets)} attraction weight set(s)")
    print(f"  {'member':<8}{'beta':>8}{'mean min':>10}{'intrazonal':>12}{'to centre':>11}")
    k = 0
    for w_index, weights in enumerate(weight_sets):
        for factor in factors:
            k += 1
            run = build(args, beta_value=base.beta * factor, weights=weights)
            c = run.checks
            print(f"  {k:<8}{run.beta:>8.4f}{c['mean_cost_min']:>10.1f}{c['intrazonal_share']:>12.1%}{c['share_to_centre_district']:>11.1%}")
            save(args, run, f"{args.od_name}_m{k:02d}", {"beta_factor": factor, "weight_set": w_index, "seed": args.ensemble_seed})


# ----------------------------------------------------------------------------- settings

def load_settings(path):
    raw = read_env(path)
    unknown = set(raw) - set(SETTINGS)
    if unknown:
        raise ValueError(f"{path}: unknown setting(s) {', '.join(sorted(unknown))}; expected {', '.join(SETTINGS)}")
    folder = Path(path).parent

    def value(key):
        text = raw.get(key, SETTINGS[key][1])
        try:
            return SETTINGS[key][0](text, folder)
        except (ValueError, KeyError):
            raise ValueError(f"{path}: invalid {key}={text!r}") from None

    args = SimpleNamespace(**{key.lower(): value(key) for key in SETTINGS})
    args.metro_box_corners = (tuple(args.metro_box[:2]), tuple(args.metro_box[2:]))
    args.production_targets_text = raw.get("PRODUCTION_TARGETS", SETTINGS["PRODUCTION_TARGETS"][1])
    args.attraction_targets_text = raw.get("ATTRACTION_TARGETS", SETTINGS["ATTRACTION_TARGETS"][1])
    if args.beta == "calibrate" and args.target_mean_min <= 0:
        raise ValueError(f"{path}: BETA=calibrate needs TARGET_MEAN_MIN")
    return args


def _path(text, folder):
    return str(folder / text) if text else None


def _required_path(text, folder):
    if not text:
        raise ValueError
    return str(folder / text)


def _target(text, folder):
    if not text:
        return None
    path, _, column = text.rpartition(" ")
    if not path or not column:
        raise ValueError
    return str(folder / path.strip()), column


def _number(text, _):
    return float(text)


def _positive_int(text, _):
    value = int(text)
    if value < 0:
        raise ValueError
    return value


def _flag(text, _):
    if text.lower() not in ("true", "false"):
        raise ValueError
    return text.lower() == "true"


def _choice(*options):
    def parse(text, _):
        if text not in options:
            raise ValueError
        return text
    return parse


def _beta(text, _):
    if text in ("calibrate", "median"):
        return text
    if float(text) <= 0:
        raise ValueError
    return text


def _weights(text, _):
    weights = {}
    for item in text.split():
        name, _, w = item.partition(":")
        if name != "population" and name not in poi_module.CATEGORIES:
            raise ValueError
        weights[name] = float(w)
    total = sum(weights.values())
    if not weights or total <= 0 or min(weights.values()) < 0:
        raise ValueError
    return {k: v / total for k, v in weights.items() if v > 0}


def _factors(text, _):
    return [float(x) for x in text.split()]


def _box(text, _):
    corners = [float(c) for c in text.split()]
    if len(corners) != 4:
        raise ValueError
    return corners


def _name(text, _):
    if not text or not all(ch.isalnum() or ch in "_-" for ch in text):
        raise ValueError
    return text


# KEY: (parser, default)
SETTINGS = {
    "ZONES_COARSE": (_required_path, "../zones_coarse.json"),
    "GRAPH_COARSE": (_required_path, "../graph_coarse.json"),
    "FINE_TO_COARSE": (_required_path, "../fine_to_coarse.json"),
    "BLOCKS": (_required_path, "../centorids_blocks.csv"),
    "METRO_BOX": (_box, "-16.281 -71.687 -16.50 -71.45"),
    "POIS": (_required_path, "../data/osm_pois.json"),
    "POI_MAX_BLOCK_M": (_number, "1000"),
    "DISTRICT_POPULATION": (_path, ""),
    "TRIP_RATE": (_number, "1"),
    "PRODUCTION_TARGETS": (_target, ""),
    "ATTRACTION_TARGETS": (_target, ""),
    "ATTRACTION_WEIGHTS": (_weights, "population:1"),
    "INEI_TARGETS": (_path, ""),
    "ACCESS_TIME": (_choice("none", "flat", "tobler"), "none"),
    "INTRAZONAL": (_choice("keep", "drop"), "keep"),
    "INTRAZONAL_FACTOR": (_number, "0.5"),
    "BETA": (_beta, "median"),
    "TARGET_MEAN_MIN": (_number, "0"),
    "ENSEMBLE_BETA_FACTORS": (_factors, ""),
    "ENSEMBLE_WEIGHT_DRAWS": (_positive_int, "0"),
    "ENSEMBLE_CONCENTRATION": (_number, "50"),
    "ENSEMBLE_SEED": (_positive_int, "1"),
    "UNITS": (lambda text, _: text, "trips"),
    "OD_NAME": (_name, "provisional"),
    "OUTPUT_DIR": (_required_path, ".."),
    "DEMAND_TXT": (_flag, "true"),
    "PROVISIONAL": (_flag, "true"),
}


if __name__ == "__main__":
    env_path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("od.env")
    if not Path(env_path).is_file():
        sys.exit(f"Settings file {env_path} not found")
    try:
        args = load_settings(env_path)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Settings from {env_path}")
    if args.provisional:
        print("PROVISIONAL run: the matrices written are labelled provisional (see docs/od_matrix_plan.md)")

    run = build(args)
    print(f"\nZones: {len(run.zones)}, districts: {len(run.districts)}, POIs downloaded {run.pois_downloaded}")
    if run.scale:
        print("  Population scaled by district: " + ", ".join(f"{DISTRICT_NAMES[d]} x{s:.3f}" for d, s in sorted(run.scale.items())))
    print("  POIs per category (features kept / dropped > POI_MAX_BLOCK_M from any block / zones with any):")
    for name, r in run.poi_report["categories"].items():
        print(f"    {name:<18}{r['features']:>7}{r['far_from_blocks']:>7}{r['zones_with_any']:>6}   amount {r['amount']:,}")
    print(f"  Attraction weights: " + ", ".join(f"{k} {v:.3f}" for k, v in run.weights.items()))
    print_checks(f"od_{args.od_name}", run.beta, run.beta_rule, run.placeholder_beta, run.checks, run.districts)
    out = save(args, run, args.od_name)
    print(f"\nSaved {out}" + (" (+ demand .txt for the optimizer)" if args.demand_txt else ""))
    ensemble(args, run)
