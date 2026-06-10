#!/usr/bin/env python3
"""
Extract analysis CSVs from the source workbook into ../data/.

Reads:
    @031125_AR_KL_Saliva_Master.xlsx        sheets: Saliva Only Master, Full Work List, Sulfur Normalized
    031125_AR_KL_Saliva_Adjustment Comments.xlsx   sheet: Adj Comments

Writes:
    saliva_metals_per_sample.csv   saliva_id, group, sex, age, 23 element columns (ppb)
    saliva_SNorm_as_analyzed.csv   sulfur-normalised analysis sheet
    blanks.csv                     blank readings
    exclusions.csv                 saliva_id, run, reason
    metal_metadata.csv             element, isotope, name, class, is_normalizer
"""
import os, csv, openpyxl

SRC = os.environ.get(
    "SALIVA_SRC",
    "/Users/ramani/Desktop/Saliva Project",
)
OUT = os.path.join(os.path.dirname(__file__), "..", "data")
os.makedirs(OUT, exist_ok=True)

# raw workbook column header  ->  clean element symbol + isotope mass + metadata
METALS = [
    # header_substring, element, isotope, full_name, class
    ("7Li",   "Li", 7,   "Lithium",    "nonessential"),
    ("23Na",  "Na", 23,  "Sodium",     "macro"),
    ("24Mg",  "Mg", 24,  "Magnesium",  "macro"),
    ("27Al",  "Al", 27,  "Aluminium",  "toxic"),
    ("31P",   "P",  31,  "Phosphorus", "macro"),
    ("32S",   "S",  32,  "Sulfur",     "normalizer"),
    ("39K",   "K",  39,  "Potassium",  "macro"),
    ("44Ca",  "Ca", 44,  "Calcium",    "macro"),
    ("52Cr",  "Cr", 52,  "Chromium",   "essential_trace"),
    ("55Mn",  "Mn", 55,  "Manganese",  "essential_trace"),
    ("56Fe",  "Fe", 56,  "Iron",       "essential_trace"),
    ("59Co",  "Co", 59,  "Cobalt",     "essential_trace"),
    ("60Ni",  "Ni", 60,  "Nickel",     "essential_trace"),
    ("63Cu",  "Cu", 63,  "Copper",     "essential_trace"),  # primary analyte
    ("66Zn",  "Zn", 66,  "Zinc",       "essential_trace"),
    ("75As",  "As", 75,  "Arsenic",    "toxic"),
    ("80Se",  "Se", 80,  "Selenium",   "essential_trace"),
    ("85Rb",  "Rb", 85,  "Rubidium",   "nonessential"),
    ("88Sr",  "Sr", 88,  "Strontium",  "nonessential"),
    ("98Mo",  "Mo", 98,  "Molybdenum", "essential_trace"),
    ("138Ba", "Ba", 138, "Barium",     "nonessential"),
    ("182W",  "W",  182, "Tungsten",   "toxic"),
    ("208Pb", "Pb", 208, "Lead",       "toxic"),
]
ELEMENTS = [m[1] for m in METALS]


def col_index(header, substr):
    for i, h in enumerate(header):
        if h is not None and str(h).startswith(substr + " ") or (h is not None and str(h).startswith(substr + "|")) or (h is not None and str(h).startswith(substr)):
            # match "7Li | ..." style and bare "P", "K"
            hs = str(h)
            if hs.split("|")[0].strip().startswith(substr) or hs.strip() == substr:
                return i
    # exact-ish fallback
    for i, h in enumerate(header):
        if h is not None and str(h).split("|")[0].strip() == substr:
            return i
    raise KeyError(substr)


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print(f"wrote {path}  ({len(rows)} rows)")


def main():
    master_fp = os.path.join(SRC, "@031125_AR_KL_Saliva_Master.xlsx")
    adj_fp = os.path.join(SRC, "031125_AR_KL_Saliva_Adjustment Comments.xlsx")

    wb = openpyxl.load_workbook(master_fp, read_only=True, data_only=True)

    # ---- per-sample metals ----
    ws = wb["Saliva Only Master"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = rows[0]
    ci = {sym: col_index(hdr, sub) for (sub, sym, *_ ) in METALS}
    c_id = col_index(hdr, "Saliva #") if "Saliva #" in [str(x) for x in hdr] else 0
    # robust positional read: id, result, sex, age, run are first 5 cols
    out = []
    for r in rows[1:]:
        if r[0] is None:
            continue
        sid, result, sex, age = r[0], r[1], r[2], r[3]
        grp = "Positive" if str(result).strip().lower().startswith("pos") else (
              "Negative" if str(result).strip().lower().startswith("neg") else None)
        if grp is None:
            continue
        vals = [r[ci[sym]] for sym in ELEMENTS]
        out.append([sid, grp, sex, age] + vals)
    write_csv(os.path.join(OUT, "saliva_metals_per_sample.csv"),
              ["saliva_id", "group", "sex", "age"] + ELEMENTS, out)

    # ---- the lab's "as-analyzed" sulfur-normalized sheet (precomputed X/S ratios) ----
    # This is the set the manuscript statistics were actually run on. We keep it so the
    # pipeline can compare it against the full master and the documented-exclusion set.
    ws = wb["Sulfur Normalized"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = rows[0]
    ci = {sym: col_index(hdr, sub) for (sub, sym, *_ ) in METALS}
    sn = []
    for r in rows[1:]:
        if r[0] is None:
            continue
        grp = "Positive" if str(r[1]).strip().lower().startswith("pos") else (
              "Negative" if str(r[1]).strip().lower().startswith("neg") else None)
        if grp is None:
            continue
        sn.append([r[0], grp, r[2], r[3]] + [r[ci[sym]] for sym in ELEMENTS])
    write_csv(os.path.join(OUT, "saliva_SNorm_as_analyzed.csv"),
              ["saliva_id", "group", "sex", "age"] + ELEMENTS, sn)

    # ---- procedural blanks ----
    ws = wb["Full Work List"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = rows[0]
    name_col = next(i for i, h in enumerate(hdr) if h and "Sample Name" in str(h))
    ci = {sym: col_index(hdr, sub) for (sub, sym, *_ ) in METALS}
    blanks = []
    for r in rows[1:]:
        nm = r[name_col]
        if nm and "blank" in str(nm).lower():
            blanks.append([nm] + [r[ci[sym]] for sym in ELEMENTS])
    write_csv(os.path.join(OUT, "blanks.csv"), ["sample_name"] + ELEMENTS, blanks)

    # ---- exclusions ----
    wb2 = openpyxl.load_workbook(adj_fp, read_only=True, data_only=True)
    ws = wb2["Adj Comments"]
    rows = list(ws.iter_rows(values_only=True))
    excl = []
    for r in rows[1:]:
        if r[1] is None:
            continue
        excl.append([r[1], r[0], (r[2] or "").strip()])
    write_csv(os.path.join(OUT, "exclusions.csv"), ["saliva_id", "run", "reason"], excl)

    # ---- metal metadata ----
    meta = [[sym, iso, name, cls, "yes" if cls == "normalizer" else "no"]
            for (_sub, sym, iso, name, cls) in METALS]
    write_csv(os.path.join(OUT, "metal_metadata.csv"),
              ["element", "isotope", "name", "class", "is_normalizer"], meta)


if __name__ == "__main__":
    main()
