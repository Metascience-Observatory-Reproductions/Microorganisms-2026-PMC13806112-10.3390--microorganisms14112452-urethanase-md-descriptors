"""Regenerate Table S5 of PMC13806112 from R's set.seed(888); rnorm().

Paper: Tan C, Yin Y, Zhang Y, Luo L, Chen Q, Meng X, Long M. "Solvent-Response-Guided Engineering
Improves Urethanase Activity and Thermal Stability for Ethyl Carbamate Degradation",
Microorganisms 14(11):2452, 2026. https://doi.org/10.3390/microorganisms14112452

Table S5 of the Supplementary Materials (microorganisms-4616196-supplementary.pdf, page 7) is
transcribed in table_s5.csv. This script regenerates, with NumPy only, the R program

    set.seed(888)
    BetaT_Water    <- rnorm(10, 5.4,  0.4)    # draws  0-9
    BetaT_DES      <- rnorm(10, 14.8, 1.5)    # draws 10-19
    SASA_Water     <- rnorm(10, 32.4, 3.6)    # draws 20-29
    SASA_DES       <- rnorm(10, 84.6, 7.2)    # draws 30-39
    RDF_Peak_Water <- rnorm(10, 1.05, 0.05)   # draws 40-49
    RDF_Peak_DES   <- rnorm(10, 2.85, 0.3)    # draws 50-59

and compares each value, written as the table prints it (10 digits, e.g. 4.619462664,
15.27610166, 0.98090995), with the
printed cell text.

R's generator is implemented here from its documented algorithm (set.seed scrambling,
Mersenne Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R`
gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "table_s5.csv"


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
SEED = 888
COLUMNS = [                    # (column, mean, sd), in the order the draws are made
    ("BetaT_Water", 5.4, 0.4),
    ("BetaT_DES", 14.8, 1.5),
    ("SASA_Water", 32.4, 3.6),
    ("SASA_DES", 84.6, 7.2),
    ("RDF_Peak_Water", 1.05, 0.05),
    ("RDF_Peak_DES", 2.85, 0.3),
]
N_ROWS = 10

rs = r_set_seed(SEED)
generated, first_draw = {}, {}
pos = 0
for name, mean, sd in COLUMNS:
    generated[name] = mean + sd * rnorm_std(rs, N_ROWS)      # rnorm(10, mean, sd)
    first_draw[name] = pos
    pos += N_ROWS


def printed(x):
    """The table's number format: 10 digits in all, counting the integer part (so 9 decimals
    below 10, 8 decimals from 10 to 99.99), trailing zeros dropped."""
    int_digits = len(str(int(abs(x))))
    return f"{x:.{10 - int_digits}f}".rstrip("0")


# ---------------------------------------------------------------- compare -----------------
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
assert len(rows) == N_ROWS
out = []
ok = n = 0
per_col = {}
for i, r in enumerate(rows):
    rec = {"Residue": r["Residue"]}
    for name, _, _ in COLUMNS:
        pub_text, g = r[name], float(generated[name][i])
        d = float(pub_text) - g
        hit = printed(g) == pub_text
        ok += hit
        n += 1
        per_col.setdefault(name, [0, 0])
        per_col[name][0] += hit
        per_col[name][1] += 1
        rec[f"{name}_published"] = pub_text
        rec[f"{name}_generated"] = repr(g)
        rec[f"{name}_diff"] = "0" if d == 0 else f"{d:.2e}"
    out.append(rec)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

print(f"Table S5, R set.seed({SEED}); rnorm(), one stream, 10 values per column:")
for name, mean, sd in COLUMNS:
    k, m = per_col[name]
    a = first_draw[name]
    print(f"  {name:<15} rnorm(10, {mean}, {sd})  draws {a}-{a + N_ROWS - 1}: {k} of {m} reproduced")
print(f"\n{ok} of {n} Table S5 values reproduced at the printed precision.")
sys.exit(0 if ok == n else 1)
