import sqlite3

def get_connection():
    connection = sqlite3.connect("variantwatch.db")
    return connection

if __name__ == "__main__":
    conn = get_connection()
    print("VariantWatch database connected successfully!")
    conn.close()