"""Compare two directories of result tables (e.g. a rerun against data/derived): row counts, columns, and the
largest numeric difference per column. Usage: compare_tables.py new_dir reference_dir"""
import sys, os, glob, numpy as np, pandas as pd
new, ref = sys.argv[1:3]
for f in sorted(glob.glob(os.path.join(ref, "*.csv"))):
    b = os.path.basename(f); g = os.path.join(new, b)
    if not os.path.exists(g):
        print(f"{b}: MISSING in {new}"); continue
    A, B = pd.read_csv(g), pd.read_csv(f)
    msg = []
    if len(A) != len(B): msg.append(f"rows {len(A)} vs {len(B)}")
    if list(A.columns) != list(B.columns): msg.append("columns differ")
    if len(A) == len(B):
        for c in B.columns.intersection(A.columns):
            if pd.api.types.is_numeric_dtype(B[c]) and pd.api.types.is_numeric_dtype(A[c]) and not pd.api.types.is_bool_dtype(B[c]):
                d = np.nanmax(np.abs(A[c].values.astype(float) - B[c].values.astype(float))) if len(B) else 0
                both_nan = (A[c].isna() == B[c].isna()).all()
                if d > 1e-6 or not both_nan: msg.append(f"{c}: max |diff| {d:.3g}")
            elif not (A[c].fillna("").astype(str) == B[c].fillna("").astype(str)).all():
                msg.append(f"{c}: {(A[c].fillna('').astype(str) != B[c].fillna('').astype(str)).sum()} values differ")
    print(f"{b}: " + ("identical" if not msg else "; ".join(msg)))
