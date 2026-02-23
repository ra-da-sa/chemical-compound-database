import argparse
import sys
from create_database import createDB # import createDB class from create_database.py
from load_SDF import loadSDF # import loadSDF class from load_SDF.py

# -----------------------------
# set up an ArgumentParser (instantiating the object)
parser = argparse.ArgumentParser(
    description='This program creates and loads chemical compound data into a database for later use in a GUI.' \
    'Database creation and data loading are executed via command-line inputs.',
    formatter_class=argparse.ArgumentDefaultsHelpFormatter
)

# add an argument parser
parser.add_argument('--createdb', action='store_true', help='Create the database') 
parser.add_argument('--loaddb', action='store_true', help='Parse the data files and insert the relevant data into the database')
parser.add_argument('database', help='Specify the SQLite database file')

# call the parse_args() function and assign the output to a variable called args
args = parser.parse_args()

# -----------------------------
# create database
# if --createddb is provided, createDB reads a SQLite schema file and creates a database with the name specified by args.database
if args.createdb:
    try:
        creator = createDB('3174555.sql', args.database)
        creator.create()
    # if the SQL schema file is not found, the user will be notified with an error message
    except FileNotFoundError: 
        print('Error: SQL schema file not found')
        sys.exit(1)
# python CHEM5042_main.py --createdb 3174555.db

# -----------------------------
# load database
# if --loaddb is provided, loadSDF reads the .SDF file and loads relevant data onto the database
if args.loaddb:
    try: 
        loader = loadSDF('3174555.db', 'Molecules19.sdf')
        loader.load()
    except FileNotFoundError:
        print('Error: required input file(s) not found. Please check your working directory.')
        sys.exit(1)
# python CHEM5042_main.py --loaddb 3174555.db
