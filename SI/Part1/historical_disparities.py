"""Reproduce the historical risk comparisons in Supplementary Note 1, Section S1.6.

Run from any directory with NumPy and pandas installed. This analysis reuses all
1,000 paired historical refits. It does not estimate new response coefficients.

The unit is an economy. Rates use cumulative gross losses over observed production
and mapped gross risk over covered supply, respectively. Each economy has equal
weight. Spreads are P90 minus P10 in percentage points. The paired difference
is the production spread minus the ENRF spread. All subsets are fixed before
computing refit statistics. Rank 1 denotes the highest rate, using average ranks
for ties. In filenames and columns, pct denotes percent and pp percentage points.
"""
from argparse import ArgumentParser
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo
import io

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "Main" / "Reproduction" / "Inputs" / "Main"
FIG1 = INPUTS / "Figure1" / "Data"
SOURCE = FIG1 / "Reference" / "Figure1" / "data"
REFITS = FIG1 / "Model" / "historical" / "analysis_two_stage"
LINKS = (INPUTS / "Figure4" / "Data" / "Model" / "adaptation" /
         "Part3_Seasonal_El_Nino_Analysis_20261115" / "00_Inputs" / "ARTIS")
ARCHIVE = "Supplementary_Data_1_disparities.zip"


def prepared_sample():
    prod = pd.read_csv(SOURCE / "C_producer_gross_loss.csv").set_index("iso3")
    cons = pd.read_csv(SOURCE / "D_consumer_ENRF.csv").set_index("consumer_iso3")
    with np.load(REFITS / "paired_parameter_risk_draws.npz", allow_pickle=False) as z:
        prod = prod.loc[z["countries"]]
        cons = cons.loc[z["consumers"]]
        loss = np.vstack((prod.loss_t, z["producer_loss_t"]))
        risk = np.vstack((cons.ENRF_pct, z["consumer_ENRF_pct"]))
    assert prod.index.is_unique and cons.index.is_unique
    assert loss.shape == (1001, 100) and risk.shape == (1001, 141)
    assert (prod.production_t > 0).all() and (cons.supply_t > 0).all()

    # Validate ENRF on the full set of retained source economies before matching.
    flow = pd.read_csv(LINKS / "ARTIS_2020_origin_consumer_edges.csv")
    fao = pd.read_csv(LINKS / "FAO_aquatic_animal_production_history.csv")
    baseline = fao.loc[fao.year == 2020].set_index("iso3").quantity_tonnes_live_weight
    den = flow.source_iso3.map(baseline)
    use = ((flow.live_t > 0) & (flow.strict_origin_eligible == 1) & (den > 0)
           & flow.source_iso3.isin(prod.index) & flow.consumer_iso3.isin(cons.index))
    edges = flow[use]
    w = np.zeros((len(cons), len(prod)))
    np.add.at(w, (cons.index.get_indexer(edges.consumer_iso3),
                  prod.index.get_indexer(edges.source_iso3)), edges.live_t / den[use])
    supply = w @ prod.production_t.to_numpy()
    np.testing.assert_allclose(supply, cons.supply_t, rtol=1e-10, atol=1e-9)
    np.testing.assert_allclose(100 * (loss @ w.T) / supply, risk, rtol=1e-10, atol=1e-10)

    keep = cons.index[(cons.coverage >= 0.50) & (cons.index != "NEI")]
    iso = prod.index.intersection(keep).sort_values()
    assert len(iso) == 64
    ip, ic = prod.index.get_indexer(iso), cons.index.get_indexer(iso)
    x = 100 * loss[:, ip] / prod.production_t.to_numpy()[ip]
    y = risk[:, ic]
    assert np.isfinite(x).all() and np.isfinite(y).all()
    check = pd.read_csv(ROOT / "SI/Part1/Fig_S07/Data.csv").set_index("iso3")
    assert set(iso) == set(check.index)
    np.testing.assert_allclose(x[0], check.loc[iso, "producer_loss_pct"], rtol=0, atol=1e-12)
    np.testing.assert_allclose(y[0], check.loc[iso, "consumer_ENRF_pct"], rtol=0, atol=1e-12)
    meta = prod.loc[iso, ["country", "valid_years", "production_t", "loss_t"]].copy()
    meta.index.name = "iso3"
    meta["coverage_fraction"] = cons.loc[iso, "coverage"].to_numpy()
    meta["covered_supply_t"] = supply[ic]
    meta["domestic_supply_t"] = w[ic, ip] * meta.production_t.to_numpy()
    meta["mapped_risk_t"] = cons.loc[iso, "risk_t"].to_numpy()
    meta["foreign_risk_t"] = cons.loc[iso, "foreign_risk_t"].to_numpy()
    np.testing.assert_allclose(meta.mapped_risk_t - meta.foreign_risk_t,
                               w[ic, ip] * loss[0, ip], rtol=1e-9, atol=1e-8)
    return meta, x, y


def rank_limits(rates):
    frame = pd.DataFrame(rates)
    lo, hi = [frame.rank(axis=1, ascending=False, method=k).to_numpy()
              for k in ("min", "max")]
    return lo, hi, (lo + hi) / 2


def metrics(x, y):
    # Rows are the fitted result and paired refits, columns are economies.
    stats = {}
    for label, values in (("production", x), ("enrf", y)):
        q10, q50, q90 = np.quantile(values, [0.1, 0.5, 0.9], axis=1, method="linear")
        stats[label + "_p10_pct"] = q10
        stats[label + "_median_pct"] = q50
        stats[label + "_p90_pct"] = q90
        stats[label + "_spread_pp"] = q90 - q10
    stats["spread_difference_pp"] = stats["production_spread_pp"] - stats["enrf_spread_pp"]
    xl, xh, xr = rank_limits(x)
    yl, yh, yr = rank_limits(y)
    gap = np.abs(xr - yr)
    # Each economy has an inclusive interval of ranks when tied. The minimum
    # possible distance between its two intervals is a conservative lower bound.
    lower = np.maximum(0, np.maximum(xl - yh, yl - xh))
    assert (lower <= gap).all()
    stats["median_absolute_rank_gap"] = np.median(gap, axis=1)
    stats["median_rank_gap_lower_bound"] = np.median(lower, axis=1)
    stats["n_enrf_gt_production_rate"] = (y > x).sum(axis=1)
    stats["n_zero_production_loss"] = (x == 0).sum(axis=1)
    stats["n_zero_loss_positive_enrf"] = ((x == 0) & (y > 0)).sum(axis=1)
    point = pd.DataFrame(dict(production_loss_rate_pct=x[0], enrf_pct=y[0],
                              production_rank=xr[0], enrf_rank=yr[0],
                              absolute_rank_gap=gap[0], rank_gap_lower_bound=lower[0]))
    return pd.DataFrame(stats), point


def analyse():
    meta, x, y = prepared_sample()
    masks = {
        "coverage_50": np.ones(len(meta), dtype=bool),
        "coverage_80": meta.coverage_fraction >= 0.8,
        "coverage_90": meta.coverage_fraction >= 0.9,
        "all_31_years": meta.valid_years == 31,
        "domestic_link": meta.domestic_supply_t > 0,
    }
    summaries, draws = [], []
    for label, mask in masks.items():
        values, point = metrics(x[:, mask], y[:, mask])
        if label == "coverage_50":
            countries = pd.concat([meta.reset_index(), point], axis=1)
        boot = values.iloc[1:].reset_index(drop=True)
        for col in values:
            low, median, high = np.quantile(boot[col], [.025, .5, .975], method="linear")
            summaries.append([label, int(mask.sum()), col, values[col].iat[0], low, median, high,
                              int((boot[col] > 0).sum()) if col == "spread_difference_pp" else None])
        draws.append(boot.assign(sample=label, draw=np.arange(len(boot))))
    summary = pd.DataFrame(summaries, columns=["sample", "n_economies", "measure", "fitted",
                           "refit_p025", "refit_median", "refit_p975", "n_positive_spread_differences"])
    return {"summary.csv": summary, "economies.csv": countries,
            "paired_refits.csv": pd.concat(draws).set_index(["sample", "draw"]).reset_index()}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write a new ZIP with the recomputed tables.")
    args = parser.parse_args()
    results = analyse()
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with ZipFile(args.output, "x") as archive:
            for name, table in results.items():
                body = table.to_csv(index=False, float_format="%.15g", lineterminator="\n")
                archive.writestr(ZipInfo(name), body.encode("utf-8"), compress_type=ZIP_DEFLATED)
        print(f"Wrote {args.output}")
    else:
        with ZipFile(ROOT / "SI" / "Tables" / ARCHIVE) as archive:
            for name, actual in results.items():
                expected = pd.read_csv(io.BytesIO(archive.read(name)))
                pd.testing.assert_frame_equal(actual, expected, check_dtype=False,
                                              check_exact=False, atol=1e-10, rtol=1e-10)
        print("Verified all historical disparity tables against the deposited results.")


if __name__ == "__main__":
    main()
