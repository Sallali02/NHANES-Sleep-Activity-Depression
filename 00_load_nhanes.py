"""
00_load_nhanes.py
-----------------
STEP 0 of the project: read the four raw NHANES 2017-2018 files (SAS transport
format, .xpt) and load them as tables into a local SQLite database.

Everything after this step (cleaning, joining, analysis) happens in
01_build_and_clean.sql and 02_weighted_analysis.py.

Files used (all from https://wwwn.cdc.gov/nchs/nhanes/ , cycle 2017-2018, suffix _J):
  DEMO_J  demographics + survey design variables + sample weights
  DPQ_J   depression screener (PHQ-9, nine questions)
  SLQ_J   sleep habits
  PAQ_J   physical activity questionnaire

Run:  python3 00_load_nhanes.py
"""
import sqlite3
import pandas as pd

DATA_DIR = "data"          # folder holding the four .xpt files
DB_PATH = "nhanes.db"      # database this script creates

FILES = {                  # table name -> file name
    "demo": "DEMO_J.xpt",
    "dpq":  "DPQ_J.xpt",
    "slq":  "SLQ_J.xpt",
    "paq":  "PAQ_J.xpt",
}

con = sqlite3.connect(DB_PATH)

for table, fname in FILES.items():
    # Read the SAS transport file into a pandas DataFrame.
    df = pd.read_sas(f"{DATA_DIR}/{fname}", format="xport", encoding="utf-8")

    # DATA QUALITY FIX #1: zeros are stored as ~5.4e-79 in these files.
    # SAS transport files encode a true zero in a way pandas reads as a tiny
    # non-zero number. If we leave it, a filter like "answer IN (0,1,2,3)"
    # silently drops everyone who answered "0 = Not at all" (the most common
    # answer!). We found this when our first join returned only 36 people
    # instead of ~5,000. Fix: treat any number with |x| < 1e-10 as exactly 0.
    numeric_cols = df.select_dtypes("number").columns
    df[numeric_cols] = df[numeric_cols].mask(df[numeric_cols].abs() < 1e-10, 0)

    # SEQN is the participant ID, the key we join all tables on. Make it an integer.
    df["SEQN"] = df["SEQN"].astype(int)

    # Sanity check: each participant should appear once per file.
    assert not df["SEQN"].duplicated().any(), f"duplicate SEQN in {fname}"

    df.to_sql(table, con, if_exists="replace", index=False)
    print(f"{table:5s} {df.shape[0]:>6,} rows x {df.shape[1]:>2} cols   <- {fname}")

con.close()
print(f"\nSaved to {DB_PATH}")
