# createDB class creates and initialises a SQLite database
import sqlite3

# create() function reads an SQL schema file, enables foreign key constraints, and executes the schema to create all required tables
class createDB:
    def __init__(self, schema_filename, database_filename):
        self.schema_filename = schema_filename # schema file name
        self.database_filename = database_filename # database file name

    def create(self):
        try: 
            with open(self.schema_filename, 'r') as sql_file:
                sql_script = sql_file.read()
        # if the SQL schema file is not found, the user will be notified with a FileNotFoundError
        except FileNotFoundError: 
            raise FileNotFoundError(f'SQL schema file {self.schema_filename} not found')
        
        con = sqlite3.connect(self.database_filename)
        con.execute('PRAGMA foreign_keys = ON') # enables FK constraints
        con.executescript(sql_script)
        con.commit()
        con.close()