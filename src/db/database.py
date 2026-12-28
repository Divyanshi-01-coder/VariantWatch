import sqlite3
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
FULL_DB_FILE = PROJECT_ROOT / "variantwatch_v2.db"
DEMO_DB_FILE = PROJECT_ROOT / "demo_data" / "demo_variantwatch.db"

# Automatically use the full local database if present; otherwise fall back
# to the compact public demo database (great for Streamlit Cloud & GitHub clones!).
if FULL_DB_FILE.exists():
    DB_FILE = FULL_DB_FILE
    IS_DEMO_MODE = False
elif DEMO_DB_FILE.exists():
    DB_FILE = DEMO_DB_FILE
    IS_DEMO_MODE = True
else:
    DB_FILE = FULL_DB_FILE
    IS_DEMO_MODE = False


def get_connection():
    connection = sqlite3.connect(DB_FILE)
    connection.row_factory = sqlite3.Row
    connection.execute("PRAGMA foreign_keys = ON")
    return connection


if __name__ == "__main__":
    conn = get_connection()
    print("Connected database:", DB_FILE)
    print("Demo mode:", IS_DEMO_MODE)
    print("Foreign keys:", conn.execute("PRAGMA foreign_keys").fetchone()[0])
    conn.close()
