import sqlite3

def get_connection():
    connection = sqlite3.connect("variantwatch.db")
    connection.execute("PRAGMA foreign_keys = ON")
    return connection

if __name__ == "__main__":
    conn = get_connection()
    print("VariantWatch database connected successfully!")
    print("Foreign keys:", conn.execute("PRAGMA foreign_keys").fetchone()[0])
    conn.close()