"""Create VariantWatch SQLite tables & indexes from schema.sql."""

from pathlib import Path

from src.db.database import DB_FILE, get_connection

SCHEMA_PATH = Path(__file__).resolve().parent / "schema.sql"


def create_tables() -> None:
    """Apply schema.sql idempotently to the configured SQLite database."""
    sql = SCHEMA_PATH.read_text(encoding="utf-8")
    conn = get_connection()
    try:
        conn.executescript(sql)
        conn.commit()
    finally:
        conn.close()
    print(f"VariantWatch database tables ready: {DB_FILE}")


if __name__ == "__main__":
    create_tables()
