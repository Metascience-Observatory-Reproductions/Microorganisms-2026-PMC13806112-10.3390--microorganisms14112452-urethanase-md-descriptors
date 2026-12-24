"""Consistency checks on Table S5 that need no generator.

Reads table_s5.csv (Table S5, transcribed), figure_2d_labels.csv (the cell labels of Figure 2D,
transcribed from the article PDF), screen/table_s3_s4_screen.json (the rngdetect screen of
Tables S3 and S4) and figure_comparison.csv (written by make_overlays.py).
Run: python checks.py
"""

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table_s5.csv", encoding="utf-8")))
res = [r["Residue"].replace("Res-", "") for r in rows]
col = {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k != "Residue"}
n_obs = 0


def obs(text):
    global n_obs
    n_obs += 1
    print(f"{n_obs}. {text}")


def lo_hi(x):
    return f"{x.min():.2f} to {x.max():.2f}"


# 1. Numbers quoted in Results 3.2 against Table S5 (2 decimals) --------------------------
quoted = [
    ("BetaT water range 4.53 to 5.84", lo_hi(col["BetaT_Water"]), "4.53 to 5.84"),
    ("BetaT ChCl:EG range 11.51 to 16.83", lo_hi(col["BetaT_DES"]), "11.51 to 16.83"),
    ("position 142 BetaT 4.78 -> 16.83", f"{col['BetaT_Water'][1]:.2f} -> {col['BetaT_DES'][1]:.2f}", "4.78 -> 16.83"),
    ("position 305 BetaT 4.53 -> 16.57", f"{col['BetaT_Water'][6]:.2f} -> {col['BetaT_DES'][6]:.2f}", "4.53 -> 16.57"),
    ("position 415 BetaT 5.84 -> 14.29", f"{col['BetaT_Water'][9]:.2f} -> {col['BetaT_DES'][9]:.2f}", "5.84 -> 14.29"),
    ("position 410 BetaT 11.51 (DES), 5.65 (water)", f"{col['BetaT_DES'][8]:.2f}, {col['BetaT_Water'][8]:.2f}", "11.51, 5.65"),
    ("SASA water range 29.70 to 43.09", lo_hi(col["SASA_Water"]), "29.70 to 43.09"),
    ("SASA ChCl:EG range 73.11 to 96.39", lo_hi(col["SASA_DES"]), "73.11 to 96.39"),
    ("position 141 SASA 32.21 -> 96.39", f"{col['SASA_Water'][0]:.2f} -> {col['SASA_DES'][0]:.2f}", "32.21 -> 96.39"),
    ("position 142 SASA 31.39 -> 77.39", f"{col['SASA_Water'][1]:.2f} -> {col['SASA_DES'][1]:.2f}", "31.39 -> 77.39"),
    ("position 415 SASA 33.58 -> 91.00", f"{col['SASA_Water'][9]:.2f} -> {col['SASA_DES'][9]:.2f}", "33.58 -> 91.00"),
    ("RDF water range 0.95 to 1.13", lo_hi(col["RDF_Peak_Water"]), "0.95 to 1.13"),
    ("RDF ChCl:EG range 2.54 to 3.35", lo_hi(col["RDF_Peak_DES"]), "2.54 to 3.35"),
]
d_rdf = col["RDF_Peak_DES"] - col["RDF_Peak_Water"]
quoted += [
    ("largest dRDF at 221 = 2.31", f"{res[int(d_rdf.argmax())]} = {d_rdf.max():.2f}", "221 = 2.31"),
    ("smallest dRDF at 415 = 1.47", f"{res[int(d_rdf.argmin())]} = {d_rdf.min():.2f}", "415 = 1.47"),
]
d_sasa = col["SASA_DES"] - col["SASA_Water"]
quoted.append(("largest absolute SASA increase at 141", res[int(d_sasa.argmax())], "141"))
agree = sum(a == b for _, a, b in quoted)
obs(f"{len(quoted)} checks of the numbers and rankings Results 3.2 quotes from Table S5; {agree} of {len(quoted)} "
    "equal Table S5 rounded to 2 decimals:")
for what, got, want in quoted:
    print(f"   {'ok ' if got == want else 'DIFF'} {what:<48} Table S5: {got}")

# 2. All ten DES-minus-water changes positive -----------------------------------------------
d_bt = col["BetaT_DES"] - col["BetaT_Water"]
obs(f"DES-minus-water changes are positive at all ten residues for BetaT ({(d_bt > 0).sum()}/10), "
    f"SASA ({(d_sasa > 0).sum()}/10) and RDF peak ({(d_rdf > 0).sum()}/10), as Results 3.2 states. "
    f"The smallest generated gaps are {d_bt.min():.2f} (BetaT), {d_sasa.min():.2f} (SASA) and "
    f"{d_rdf.min():.2f} (RDF): the two columns of each pair are drawn around means "
    "5.4 vs 14.8, 32.4 vs 84.6 and 1.05 vs 2.85.")

# 3. Figure 2D: z scores of the changes ---------------------------------------------------
lab = list(csv.DictReader(open(HERE / "figure_2d_labels.csv", encoding="utf-8")))
assert [r["Residue"] for r in lab] == res
for ddof in (1, 0):
    hits, total, worst = 0, 0, 0.0
    for key, d in (("dBetaT_label", d_bt), ("dSASA_label", d_sasa), ("dRDF_label", d_rdf)):
        z = (d - d.mean()) / d.std(ddof=ddof)
        for zi, r in zip(z, lab):
            printed = float(r[key])
            hits += round(zi, 1) == printed
            total += 1
            worst = max(worst, abs(zi - printed))
    obs(f"Figure 2D (z scores of DES-minus-water changes, SD with ddof={ddof}): {hits} of {total} printed "
        f"cell labels equal the z score recomputed from Table S5, rounded to 1 decimal; largest "
        f"|label - recomputed| = {worst:.3f}.")

z_bt = (d_bt - d_bt.mean()) / d_bt.std(ddof=1)
z_sa = (d_sasa - d_sasa.mean()) / d_sasa.std(ddof=1)
z_rd = (d_rdf - d_rdf.mean()) / d_rdf.std(ddof=1)
order = lambda z: [res[i] for i in np.argsort(-z)]
obs("Rankings stated in Results 3.2 from Figure 2D, recomputed from Table S5: strongest BetaT "
    f"increases {order(z_bt)[:2]} (text: 142 and 305), strongest SASA {order(z_sa)[0]} (text: 141), "
    f"strongest RDF {order(z_rd)[0]} (text: 221); weakest BetaT {order(z_bt)[-1]} (text: 410), "
    f"weakest SASA {order(z_sa)[-1]} (text: 223), weakest RDF {order(z_rd)[-1]} (text: 415).")

# 4. Column summaries against the generating means and SDs --------------------------------
params = {"BetaT_Water": (5.4, 0.4), "BetaT_DES": (14.8, 1.5), "SASA_Water": (32.4, 3.6),
          "SASA_DES": (84.6, 7.2), "RDF_Peak_Water": (1.05, 0.05), "RDF_Peak_DES": (2.85, 0.3)}
obs("Each column's mean and SD (n = 10) next to the round mean and SD of the rnorm() call that "
    "reproduces it:")
for k, (m, s) in params.items():
    print(f"   {k:<15} mean {col[k].mean():8.4f} (rnorm mean {m}), SD {col[k].std(ddof=1):7.4f} (rnorm sd {s}), "
          f"SD / mean {s / m:.3f}")

# 5. Number format: Table S5 against Tables S3 and S4 -------------------------------------
s5_text = [r[k] for r in rows for k in r if k != "Residue"]
s34 = list(csv.DictReader(open(HERE / "screen" / "table_s3_s4.csv", encoding="utf-8")))
s34_text = [r[k] for r in s34 for k in r if k != "Residue"]
short5 = [t for t in s5_text if len(t.lstrip("-").replace(".", "")) < 10]
short34 = [t for t in s34_text if len(t.lstrip("-").replace(".", "")) < 10]
trail34 = [t for t in s34_text if t.endswith("0")]
obs(f"Number format. All {len(s5_text)} Table S5 cells have 10 digits or fewer with trailing zeros dropped "
    f"({len(short5)} cells are shorter: {', '.join(short5)}); in Tables S3 and S4 ({len(s34_text)} cells) "
    f"{len(short34)} are shorter and {len(trail34)} keep a trailing zero ({', '.join(trail34)}).")

# 6. Tables S3 and S4 screened --------------------------------------------------------------
sc = json.load(open(HERE / "screen" / "table_s3_s4_screen.json", encoding="utf-8"))
obs(f"Tables S3 and S4 (interaction energies, hydrogen-bond frequencies; {sc['n_sequences']} columns of 10) "
    f"were screened with rngdetect {sc['provenance']['rngdetect_version']} (deep, "
    f"{sc['provenance']['index']['n_seeds']} seeds, {len(sc['provenance']['index']['stream_specs'])} "
    f"stream types including R's): {len(sc['hits'])} matches.")

# 7. Figure 2A-C against Table S5 -----------------------------------------------------------
fc = HERE / "figure_comparison.csv"
if fc.exists():
    obs("Figure 2A-C (raster): marker centres read off the published image and converted with the "
        "panel's own tick marks, against Table S5 (from figure_comparison.csv):")
    for r in csv.DictReader(open(fc, encoding="utf-8")):
        if not r["max_abs_diff"]:
            print(f"   panel {r['panel']}: {r['within_tolerance']} of {r['table_values']} cell labels equal the "
                  "recomputed z score (observation 4)")
            continue
        print(f"   panel {r['panel']}: {r['markers_found']} markers, {r['within_tolerance']} of "
              f"{r['table_values']} Table S5 values within {r['tolerance']} {r['units']}; largest "
              f"|figure - table| = {r['max_abs_diff']} {r['units']}")
else:
    print("(run make_overlays.py to write figure_comparison.csv)")
