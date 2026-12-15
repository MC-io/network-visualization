"""Estimate an origin-destination matrix between the coarse zones (zones_coarse.json).

Doubly constrained gravity model on the coarse graph's bus times, balanced by Furness:
- productions: census 2017 workers and students by district of residence (INEI-CEPAL),
  shared among the district's zones by population;
- attractions: the same people by district of work or study, shared among the district's
  zones by purpose-specific proxies (OSM points of interest, school enrolment);
- both scaled to the PMUS total of public-transport trips in the AM peak;
- deterrence exp(-beta x time), beta calibrated to the PMUS mean trip time or mean trip
  distance, or ln 2 / median time (the optimizer's placeholder rule).

The PMUS district maps are used only to validate. Every matrix written is labelled
provisional until the calibration targets are checked (PROVISIONAL=true). Method,
sources and open questions: docs/od_matrix_plan.md.

    python od/build_od.py [settings.env]      # default: od/od.env
"""

import csv
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from blocks import load_blocks  # noqa: E402
from env_file import read_env  # noqa: E402
from json_files import load_json, save_json  # noqa: E402

import gravity  # noqa: E402
import pois as poi_module  # noqa: E402

# INEI district codes (UBIGEO) of the city of Arequipa (INEI-CEPAL's 21 districts)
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
    "040115": "Quequena",
    "040116": "Sabandia",
    "040117": "Sachaca",
    "040122": "Socabaya",
    "040123": "Tiabaya",
    "040124": "Uchumayo",
    "040126": "Yanahuara",
    "040127": "Yarabamba",
    "040128": "Yura",
    "040129": "Jose Luis Bustamante y Rivero",
}

# Census commuting groups (columns of the INEI-CEPAL annex) and their setting names
PURPOSES = {"work": "work_14plus", "study_3_12": "study_3_12", "study_13_18": "study_13_18", "study_19plus": "study_19plus"}

# PMUS (printed p.55): public-transport desire lines with the district of Arequipa above
# 2,500 trips/h per direction, AM peak 2017
PMUS_DESIRE_LINES = ["040104", "040102", "040112", "040129"]
CENTRE = "040101"


# ----------------------------------------------------------------------------- inputs

def read_csv(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def read_census(path):
    """{district: {purpose: (living, at destination, stayers)}} from the INEI-CEPAL annex columns.

    Per district the annex gives the balance B, the balance per 100 residents r and the %
    retained k; residents = B / (r/100), at destination = residents + B, stayers = k x residents.
    """
    census = {}
    for row in read_csv(path):
        values = {}
        for purpose, column in PURPOSES.items():
            balance = float(row[f"{column}_balance"])
            living = balance / (float(row[f"{column}_balance_per_100_residents"]) / 100)
            values[purpose] = (living, living + balance, living * float(row[f"{column}_retention_pct"]) / 100)
        census[row["ubigeo"].zfill(6)] = values
    return census


def pair_population(ftc, blocks, district_scale):
    """Population of every (coarse zone, district) pair, from the census blocks."""
    pop = {}
    for row, district, _, _, coarse, _, _ in ftc["blocks"]:
        key = (coarse, district)
        pop[key] = pop.get(key, 0.0) + blocks[row]["population"] * district_scale.get(district, 1.0)
    return pop


def district_scale_factors(path, pop_2017):
    """district -> newer population / 2017 block population (empty path: no scaling)."""
    if not path:
        return {}
    newer = {row["ubigeo"].zfill(6): float(row["population"]) for row in read_csv(path) if row["population"]}
    missing = sorted(set(pop_2017) - set(newer))
    if missing:
        raise ValueError(f"{path} has no population for district(s) {', '.join(missing)}")
    return {d: newer[d] / pop_2017[d] for d in pop_2017}


def share_within(district_totals, pair_mass, n, fallback_mass, label, report):
    """Zone totals: each district's total shared among its (zone, district) pairs by mass.

    A district whose mass is zero everywhere is shared by fallback_mass (population) and reported.
    """
    by_district = {}
    for (_, d), m in pair_mass.items():
        by_district[d] = by_district.get(d, 0.0) + m
    totals = np.zeros(n)
    for d, total in sorted(district_totals.items()):
        mass = pair_mass
        if by_district.get(d, 0.0) <= 0:
            mass = fallback_mass
            report.setdefault("population_fallback", []).append(f"{label}:{d}")
        d_mass = sum(m for (_, dd), m in mass.items() if dd == d)
        for (z, dd), m in sorted(mass.items()):
            if dd == d:
                totals[z] += total * m / d_mass
    return totals


def proxy_mass(alternatives, proxies):
    """(zone, district) -> weighted sum of proxy shares, for the first alternative whose
    proxies all have data. Returns (mass, the alternative used)."""
    for weights in alternatives:
        if all(sum(proxies[name].values()) > 0 for name in weights):
            mass = {}
            for name, weight in weights.items():
                total = sum(proxies[name].values())
                for key, v in proxies[name].items():
                    mass[key] = mass.get(key, 0.0) + weight * v / total
            return mass, weights
    raise ValueError(f"no attraction proxy alternative has data: {alternatives}")


def coarse_times_and_distances(zones, graph_coarse, graph_tndp):
    """Shortest bus time (min) between coarse medoids along the coarse graph, and the street
    distance (km) along the same paths. A coarse edge's length is the street length of the
    fastest fine-level path between its two medoids (graph_tndp.json)."""
    n_fine = len(graph_tndp["nodes"])
    fine_edge = {}
    for e in graph_tndp["edges"]:
        key = (min(e["a"], e["b"]), max(e["a"], e["b"]))
        if key not in fine_edge or e["time_min"] < fine_edge[key][0]:
            fine_edge[key] = (e["time_min"], e["street_m"])
    a, b = zip(*fine_edge)
    t = [max(v[0], 1e-9) for v in fine_edge.values()]
    fine = coo_matrix((t + t, (a + b, b + a)), shape=(n_fine, n_fine)).tocsr()
    medoids = [z["medoid"] for z in zones]
    sources = sorted({medoids[e["a"]] for e in graph_coarse["edges"]})
    _, pred = dijkstra(fine, directed=False, indices=sources, return_predecessors=True)
    row_of = {s: k for k, s in enumerate(sources)}

    n = len(zones)
    edge_km = {}
    for e in graph_coarse["edges"]:
        start, node, metres = medoids[e["a"]], medoids[e["b"]], 0.0
        while node != start:
            prev = pred[row_of[start], node]
            metres += fine_edge[(min(prev, node), max(prev, node))][1]
            node = prev
        edge_km[(e["a"], e["b"])] = edge_km[(e["b"], e["a"])] = metres / 1000

    ea = [e["a"] for e in graph_coarse["edges"]]
    eb = [e["b"] for e in graph_coarse["edges"]]
    et = [max(e["time_min"], 1e-9) for e in graph_coarse["edges"]]
    coarse = coo_matrix((et + et, (ea + eb, eb + ea)), shape=(n, n)).tocsr()
    times, cpred = dijkstra(coarse, directed=False, return_predecessors=True)
    if not np.isfinite(times).all():
        raise ValueError("graph_coarse.json is not connected")
    km = np.zeros((n, n))
    for s in range(n):
        for target in np.argsort(times[s], kind="stable"):
            if target != s:
                prev = cpred[s, target]
                km[s, target] = km[s, prev] + edge_km[(prev, target)]
    return times, km


# ----------------------------------------------------------------------------- one matrix

def balance(inputs, beta):
    deterrence = np.exp(-beta * inputs.cost) * inputs.mask
    return gravity.furness(inputs.productions, inputs.attractions, deterrence)


def intra_district_share(matrix, inputs):
    return float((matrix * inputs.same_district).sum() / matrix.sum())


def summary(matrix, inputs, beta, rule):
    return {
        "beta": round(beta, 6),
        "rule": rule,
        "mean_time_min": round(gravity.mean_of(matrix, inputs.cost), 2),
        "mean_distance_km": round(gravity.mean_of(matrix, inputs.km), 3),
        "median_time_min": round(gravity.weighted_median(inputs.cost.ravel(), matrix.ravel()), 2),
        "median_distance_km": round(gravity.weighted_median(inputs.km.ravel(), matrix.ravel()), 3),
        "intrazonal_share": round(float(np.trace(matrix) / matrix.sum()), 4),
        "intra_district_share": round(intra_district_share(matrix, inputs), 4),
        "time_histogram_10min": gravity.histogram(matrix, inputs.cost, 10),
        "distance_histogram_1km": gravity.histogram(matrix, inputs.km, 1),
    }


def betas(inputs, args):
    """beta under each rule that has a target: {rule: (beta, description)}."""
    off = ~np.eye(len(inputs.productions), dtype=bool)
    weights = np.outer(inputs.productions, inputs.attractions)[off]
    result = {"median": (math.log(2) / gravity.weighted_median(inputs.cost[off], weights),
                         "ln 2 / P x A weighted median time (placeholder rule)")}
    if args.target_mean_min > 0:
        result["time"] = (gravity.calibrate(lambda b: gravity.mean_of(balance(inputs, b)[0], inputs.cost), args.target_mean_min),
                          f"mean trip time {args.target_mean_min:g} min")
    if args.target_mean_km > 0:
        result["distance"] = (gravity.calibrate(lambda b: gravity.mean_of(balance(inputs, b)[0], inputs.km), args.target_mean_km),
                              f"mean trip distance {args.target_mean_km:g} km")
    stay = inputs.census_stay_share_city
    result["census_stay"] = (gravity.calibrate(lambda b: intra_district_share(balance(inputs, b)[0], inputs), stay),
                             f"reference only: census share staying in their district, {stay:.1%}")
    return result


# ----------------------------------------------------------------------------- inputs once

def prepare(args, work_weights=None):
    zones = load_json(args.zones_coarse)["zones"]
    n = len(zones)
    if [z["id"] for z in zones] != list(range(n)):
        raise ValueError("zone ids in zones_coarse.json must be 0..n-1 in order")
    ftc = load_json(args.fine_to_coarse)
    blocks = load_blocks(args.blocks)
    report = {}

    pop_2017 = pair_population(ftc, blocks, {})
    by_district = {}
    for (_, d), p in pop_2017.items():
        by_district[d] = by_district.get(d, 0.0) + p
    districts = sorted(by_district)
    scale = district_scale_factors(args.district_population, by_district)
    pair_pop = pair_population(ftc, blocks, scale)

    census = read_census(args.census_commuting)
    missing = [d for d in districts if d not in census]
    if missing:
        raise ValueError(f"{args.census_commuting} has no row for district(s) {', '.join(missing)}")
    report["census_districts_without_blocks"] = sorted(set(census) - set(districts))

    # Proxies: population, OSM POIs, school enrolment
    block_list = [blocks[row] for row, *_ in ftc["blocks"]]
    block_coarse = [c for _, _, _, _, c, _, _ in ftc["blocks"]]
    pois = poi_module.load_pois(args.pois, args.metro_box_corners)
    points, unclassified = poi_module.poi_points(pois)
    proxies, poi_report = poi_module.aggregate(points, block_list, block_coarse, poi_module.CATEGORIES, args.poi_max_block_m)
    report["pois"] = {"downloaded": pois["downloaded"], "unclassified": unclassified, "categories": poi_report}
    school_pts, skipped = poi_module.school_points(args.schools) if args.schools else ([], 0)
    enrolment, school_report = poi_module.aggregate(school_pts, block_list, block_coarse, poi_module.ENROLMENT_CATEGORIES, args.poi_max_block_m)
    proxies |= enrolment
    report["schools"] = {"file": bool(args.schools), "rows_skipped": skipped, "categories": school_report}
    proxies["population"] = pair_pop

    # Productions and attractions by purpose, from the census, weighted and summed
    productions, attractions = np.zeros(n), np.zeros(n)
    used = {}
    for purpose, weight in args.purpose_weights.items():
        if weight <= 0:
            continue
        growth = {d: scale.get(d, 1.0) for d in districts}
        living = {d: census[d][purpose][0] * weight * growth[d] for d in districts}
        at_destination = {d: census[d][purpose][1] * weight for d in districts}
        productions += share_within(living, pair_pop, n, pair_pop, purpose, report)
        alternatives = args.proxies[purpose]
        if purpose == "work" and work_weights is not None:
            alternatives = [work_weights]
        mass, used[purpose] = proxy_mass(alternatives, proxies)
        attractions += share_within(at_destination, mass, n, pair_pop, purpose, report)
    report["proxies_used"] = used
    report["census_totals_before_scaling"] = {"productions": round(float(productions.sum()), 1), "attractions": round(float(attractions.sum()), 1)}
    productions *= args.total_trips / productions.sum()
    attractions *= args.total_trips / attractions.sum()

    # Census share of commuters staying in their own district, purpose-weighted
    stay = {}
    for d in districts:
        num = sum(census[d][p][2] * w for p, w in args.purpose_weights.items())
        den = sum(census[d][p][0] * w for p, w in args.purpose_weights.items())
        stay[d] = num / den
    city_stay = sum(sum(census[d][p][2] * w for p, w in args.purpose_weights.items()) for d in districts) / sum(
        sum(census[d][p][0] * w for p, w in args.purpose_weights.items()) for d in districts)

    times, km = coarse_times_and_distances(zones, load_json(args.graph_coarse), load_json(args.graph_tndp))
    walk = np.zeros(n)
    if args.access_time != "none":
        walk = np.array([z["mean_walk_min" if args.access_time == "flat" else "mean_walk_tobler_min"] for z in zones])
    cost = times + walk[:, None] + walk[None, :]
    nearest = np.where(np.eye(n, dtype=bool), np.inf, times).argmin(axis=1)
    idx = np.arange(n)
    np.fill_diagonal(cost, args.intrazonal_factor * times[idx, nearest] + 2 * walk)
    km = km.copy()
    np.fill_diagonal(km, args.intrazonal_factor * km[idx, nearest])
    mask = np.ones((n, n))
    if args.intrazonal == "drop":
        np.fill_diagonal(mask, 0.0)
    zone_district = [z["district"] for z in zones]
    same = np.array([[di == dj for dj in zone_district] for di in zone_district], dtype=float)

    return SimpleNamespace(
        zones=zones, districts=districts, zone_district=zone_district, productions=productions, attractions=attractions,
        cost=cost, times=times, km=km, mask=mask, same_district=same, census=census, census_stay=stay,
        census_stay_share_city=city_stay, scale=scale, report=report, work_weights=used.get("work"),
    )


# ----------------------------------------------------------------------------- validation

def district_matrix(matrix, inputs):
    index = {d: k for k, d in enumerate(inputs.districts)}
    m = np.zeros((len(inputs.districts),) * 2)
    for i, di in enumerate(inputs.zone_district):
        for j, dj in enumerate(inputs.zone_district):
            m[index[di], index[dj]] += matrix[i, j]
    return m


def validation(matrix, inputs, pmus):
    """Per district: model productions/attractions against the PMUS maps (scaled to the same
    total), and the model's share of trips staying in the district against the census."""
    dm = district_matrix(matrix, inputs)
    total = matrix.sum()
    known = [d for d in inputs.districts if d in pmus]
    pmus_scale = (total / sum(pmus[d][0] for d in known), total / sum(pmus[d][1] for d in known))
    rows = {}
    for k, d in enumerate(inputs.districts):
        work = inputs.census[d]["work"]
        study = [inputs.census[d][p] for p in ("study_3_12", "study_13_18", "study_19plus")]
        rows[d] = {
            "productions": round(float(dm[k].sum()), 1),
            "pmus_generated_scaled": round(pmus[d][0] * pmus_scale[0], 1) if d in pmus else None,
            "attractions": round(float(dm[:, k].sum()), 1),
            "pmus_attracted_scaled": round(pmus[d][1] * pmus_scale[1], 1) if d in pmus else None,
            "model_stay_share": round(float(dm[k, k] / dm[k].sum()), 4),
            "census_stay_share": round(inputs.census_stay[d], 4),
            "census_work_retention": round(work[2] / work[0], 4),
            "census_study_retention": round(sum(s[2] for s in study) / sum(s[0] for s in study), 4),
        }
    model_stay = [rows[d]["model_stay_share"] for d in inputs.districts]
    census_stay = [rows[d]["census_stay_share"] for d in inputs.districts]

    def corr(x, y):
        return {"pearson": round(float(pearsonr(x, y)[0]), 3), "spearman": round(float(spearmanr(x, y)[0]), 3)}

    c = {d: k for k, d in enumerate(inputs.districts)}[CENTRE]
    index = {d: k for k, d in enumerate(inputs.districts)}
    return {
        "districts": rows,
        "stay_share_vs_census": corr(model_stay, census_stay)
        | {"mean_abs_difference": round(float(np.mean(np.abs(np.subtract(model_stay, census_stay)))), 4)},
        "productions_vs_pmus": corr([rows[d]["productions"] for d in known], [rows[d]["pmus_generated_scaled"] for d in known]),
        "attractions_vs_pmus": corr([rows[d]["attractions"] for d in known], [rows[d]["pmus_attracted_scaled"] for d in known]),
        "pmus_desire_lines_trips_h": {
            d: {"to_centre": round(float(dm[index[d], c]), 1), "from_centre": round(float(dm[c, index[d]]), 1)}
            for d in PMUS_DESIRE_LINES
        },
    }


def print_comparison(comparison):
    print("\nbeta by rule (main rule marked *):")
    print(f"  {'rule':<12}{'beta':>8}{'mean min':>10}{'median':>8}{'mean km':>9}{'median':>8}{'intrazonal':>12}{'in district':>13}")
    for rule, s in comparison.items():
        mark = "*" if s.get("main") else " "
        print(f" {mark}{rule:<12}{s['beta']:>8.4f}{s['mean_time_min']:>10.1f}{s['median_time_min']:>8.1f}"
              f"{s['mean_distance_km']:>9.2f}{s['median_distance_km']:>8.2f}{s['intrazonal_share']:>12.1%}{s['intra_district_share']:>13.1%}")
    for rule, s in comparison.items():
        t = ", ".join(f"{int(b['from'])}-{int(b['to'])}: {b['share']:.0%}" for b in s["time_histogram_10min"] if b["share"] >= 0.005)
        k = ", ".join(f"{int(b['from'])}-{int(b['to'])}: {b['share']:.0%}" for b in s["distance_histogram_1km"] if b["share"] >= 0.005)
        print(f"  {rule}: time (min) {t}\n  {' ' * len(rule)}  distance (km) {k}")


def print_validation(v):
    print("\nValidation per district (PMUS scaled to the model total; stay = share of trips that stay in the district):")
    print(f"  {'district':<30}{'P':>8}{'PMUS gen':>10}{'A':>8}{'PMUS att':>10}{'stay':>8}{'census':>8}{'work':>7}{'study':>7}")
    for d, r in v["districts"].items():
        pg = "" if r["pmus_generated_scaled"] is None else f"{r['pmus_generated_scaled']:,.0f}"
        pa = "" if r["pmus_attracted_scaled"] is None else f"{r['pmus_attracted_scaled']:,.0f}"
        print(f"  {DISTRICT_NAMES[d]:<30}{r['productions']:>8,.0f}{pg:>10}{r['attractions']:>8,.0f}{pa:>10}"
              f"{r['model_stay_share']:>8.1%}{r['census_stay_share']:>8.1%}{r['census_work_retention']:>7.1%}{r['census_study_retention']:>7.1%}")
    s = v["stay_share_vs_census"]
    print(f"  Stay share vs census: Pearson {s['pearson']}, Spearman {s['spearman']}, mean |difference| {s['mean_abs_difference']:.1%}")
    print(f"  Productions vs PMUS generated: {v['productions_vs_pmus']}; attractions vs PMUS attracted: {v['attractions_vs_pmus']}")
    print("  PMUS desire lines with Arequipa (> 2,500 trips/h per direction in the PMUS):")
    for d, x in v["pmus_desire_lines_trips_h"].items():
        print(f"    {DISTRICT_NAMES[d]:<30} to centre {x['to_centre']:>8,.0f}   from centre {x['from_centre']:>8,.0f}")


# ----------------------------------------------------------------------------- run

def run(args, beta_factor=1.0, work_weights=None, beta_value=None):
    inputs = prepare(args, work_weights)
    rules = betas(inputs, args)
    if beta_value is not None:
        beta, rule = beta_value, "ensemble member"
    elif args.beta in rules:
        beta, rule = rules[args.beta][0] * beta_factor, rules[args.beta][1]
    else:
        beta, rule = float(args.beta) * beta_factor, "given"
    matrix, iterations, error = balance(inputs, beta)
    comparison = {}
    for name, (b, description) in rules.items():
        comparison[name] = summary(balance(inputs, b)[0], inputs, b, description)
    main = summary(matrix, inputs, beta, rule) | {"furness_iterations": iterations, "furness_max_relative_error": float(f"{error:.3g}")}
    if args.beta in comparison and beta_factor == 1.0 and beta_value is None:
        comparison[args.beta]["main"] = True
    pmus = {}
    for row in read_csv(args.pmus_validation) if args.pmus_validation else []:
        if row["pt_generated_trips_h"].strip():
            pmus[row["ubigeo"].zfill(6)] = (float(row["pt_generated_trips_h"]), float(row["pt_attracted_trips_h"]))
    return SimpleNamespace(inputs=inputs, matrix=matrix, beta=beta, rule=rule, main=main, comparison=comparison,
                           validation=validation(matrix, inputs, pmus))


def save(args, result, name, extra=None):
    out = Path(args.output_dir).resolve() / f"od_{name}.json"
    inputs = result.inputs
    data = {
        "status": "PROVISIONAL: not calibrated or checked against the targets; do not draw conclusions from it"
        if args.provisional else "calibrated",
        "provisional": args.provisional,
        "name": name,
        "units": args.units,
        "zones_file": "zones_coarse.json",
        "zones": [z["id"] for z in inputs.zones],
        "zone_district": inputs.zone_district,
        "method": "doubly constrained gravity, exp(-beta x time), Furness balancing; census 2017 commuters as "
                  "productions and attractions (docs/od_matrix_plan.md)",
        "settings": {
            "total_trips": args.total_trips,
            "purpose_weights": args.purpose_weights,
            "attraction_proxies_used": inputs.report["proxies_used"],
            "district_population": bool(args.district_population),
            "schools": bool(args.schools),
            "poi_max_block_m": args.poi_max_block_m,
            "access_time": args.access_time,
            "intrazonal": args.intrazonal,
            "intrazonal_factor": args.intrazonal_factor,
            "beta": round(result.beta, 6),
            "beta_rule": args.beta,
            "beta_description": result.rule,
        },
        "productions": [round(float(v), 4) for v in inputs.productions],
        "attractions": [round(float(v), 4) for v in inputs.attractions],
        "checks": result.main,
        "beta_comparison": result.comparison,
        "validation": result.validation,
        "inputs_report": inputs.report,
        "matrix": [[round(float(v), 4) for v in row] for row in result.matrix],
    }
    if extra:
        data["ensemble_member"] = extra
    save_json(data, out)
    if args.demand_txt:
        txt = out.with_name(f"od_{name}_demand.txt")
        tmp = txt.with_name(txt.name + ".tmp")
        tmp.write_text("\n".join(" ".join(f"{v:.4f}" for v in row) for row in result.matrix) + "\n", encoding="utf-8")
        tmp.replace(txt)
    return out


def ensemble(args, base):
    """Members over beta factors x work-proxy weight draws (Dirichlet around the weights, seeded)."""
    if not args.ensemble_beta_factors and not args.ensemble_weight_draws:
        return
    rng = np.random.default_rng(args.ensemble_seed)
    names = list(base.inputs.work_weights)
    centre = np.array([base.inputs.work_weights[k] for k in names])
    weight_sets = [dict(base.inputs.work_weights)]
    for _ in range(args.ensemble_weight_draws):
        draw = rng.dirichlet(centre * args.ensemble_concentration)
        weight_sets.append({k: round(float(w), 4) for k, w in zip(names, draw)})
    factors = args.ensemble_beta_factors or [1.0]
    print(f"\nEnsemble: {len(factors)} beta factor(s) x {len(weight_sets)} work-proxy weight set(s)")
    print(f"  {'member':<8}{'beta':>8}{'mean min':>10}{'mean km':>9}{'in district':>13}")
    k = 0
    for w_index, weights in enumerate(weight_sets):
        for factor in factors:
            k += 1
            result = run(args, work_weights=weights, beta_value=base.beta * factor)
            m = result.main
            print(f"  {k:<8}{result.beta:>8.4f}{m['mean_time_min']:>10.1f}{m['mean_distance_km']:>9.2f}{m['intra_district_share']:>13.1%}")
            save(args, result, f"{args.od_name}_m{k:02d}", {"beta_factor": factor, "work_weight_set": w_index,
                                                            "work_weights": weights, "seed": args.ensemble_seed})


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
    args.proxies = {
        "work": args.work_proxies,
        "study_3_12": args.study_3_12_proxies,
        "study_13_18": args.study_13_18_proxies,
        "study_19plus": args.study_19plus_proxies,
    }
    if args.beta == "time" and args.target_mean_min <= 0 or args.beta == "distance" and args.target_mean_km <= 0:
        raise ValueError(f"{path}: BETA={args.beta} needs its target (TARGET_MEAN_MIN or TARGET_MEAN_KM)")
    return args


def _path(text, folder):
    return str(folder / text) if text else None


def _required_path(text, folder):
    if not text:
        raise ValueError
    return str(folder / text)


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
    if text in ("time", "distance", "median"):
        return text
    if float(text) <= 0:
        raise ValueError
    return text


def _weights(text):
    weights = {}
    for item in text.split():
        name, _, w = item.partition(":")
        if name not in ("population", *poi_module.CATEGORIES, *poi_module.ENROLMENT_CATEGORIES):
            raise ValueError
        weights[name] = float(w)
    total = sum(weights.values())
    if not weights or total <= 0 or min(weights.values()) < 0:
        raise ValueError
    return {k: v / total for k, v in weights.items() if v > 0}


def _proxies(text, _):
    """'a:1 b:2 | c:1': weighted mixes, the first one whose proxies all have data is used."""
    return [_weights(part) for part in text.split("|")]


def _purposes(text, _):
    weights = {}
    for item in text.split():
        name, _, w = item.partition(":")
        if name not in PURPOSES or float(w) < 0:
            raise ValueError
        weights[name] = float(w)
    if set(weights) != set(PURPOSES) or sum(weights.values()) <= 0:
        raise ValueError
    return weights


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
    "GRAPH_TNDP": (_required_path, "../graph_tndp.json"),
    "FINE_TO_COARSE": (_required_path, "../fine_to_coarse.json"),
    "BLOCKS": (_required_path, "../centorids_blocks.csv"),
    "METRO_BOX": (_box, "-16.281 -71.687 -16.50 -71.45"),
    "CENSUS_COMMUTING": (_required_path, "targets/inei_2017_commuting_district.csv"),
    "PURPOSE_WEIGHTS": (_purposes, "work:1 study_3_12:1 study_13_18:1 study_19plus:1"),
    "TOTAL_TRIPS": (_number, "98010"),
    "DISTRICT_POPULATION": (_path, ""),
    "POIS": (_required_path, "../data/osm_pois.json"),
    "SCHOOLS": (_path, ""),
    "POI_MAX_BLOCK_M": (_number, "1000"),
    "WORK_PROXIES": (_proxies, "population:1"),
    "STUDY_3_12_PROXIES": (_proxies, "enrol_3_12:1 | education:1"),
    "STUDY_13_18_PROXIES": (_proxies, "enrol_13_18:1 | education:1"),
    "STUDY_19PLUS_PROXIES": (_proxies, "higher_education:1"),
    "PMUS_VALIDATION": (_path, ""),
    "ACCESS_TIME": (_choice("none", "flat", "tobler"), "none"),
    "INTRAZONAL": (_choice("keep", "drop"), "keep"),
    "INTRAZONAL_FACTOR": (_number, "0.5"),
    "BETA": (_beta, "time"),
    "TARGET_MEAN_MIN": (_number, "34"),
    "TARGET_MEAN_KM": (_number, "3.4"),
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

    result = run(args)
    inputs = result.inputs
    rep = inputs.report
    print(f"\nZones: {len(inputs.zones)}, districts: {len(inputs.districts)}; census districts without blocks "
          f"(left out): {', '.join(DISTRICT_NAMES[d] for d in rep['census_districts_without_blocks']) or 'none'}")
    t = rep["census_totals_before_scaling"]
    print(f"  Census commuters (purpose-weighted): {t['productions']:,.0f} by home, {t['attractions']:,.0f} by destination; "
          f"both scaled to {args.total_trips:,.0f} trips")
    if inputs.scale:
        print("  Population scaled by district: " + ", ".join(f"{DISTRICT_NAMES[d]} x{s:.3f}" for d, s in sorted(inputs.scale.items())))
    print(f"  POIs downloaded {rep['pois']['downloaded']}; school file: {'yes' if rep['schools']['file'] else 'none'}")
    for purpose, weights in rep["proxies_used"].items():
        print(f"  Attraction proxies, {purpose}: " + ", ".join(f"{k} {v:.2f}" for k, v in weights.items()))
    if rep.get("population_fallback"):
        print(f"  Shared by population (no proxy in the district): {', '.join(rep['population_fallback'])}")
    print(f"\nod_{args.od_name}: beta {result.beta:.4f} ({result.rule}); Furness {result.main['furness_iterations']} "
          f"iterations, max error {result.main['furness_max_relative_error']}")
    print_comparison(result.comparison)
    print_validation(result.validation)
    out = save(args, result, args.od_name)
    print(f"\nSaved {out}" + (" (+ demand .txt for the optimizer)" if args.demand_txt else ""))
    ensemble(args, result)
