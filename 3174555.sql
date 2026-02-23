-- SQL script of the database
-- Creates a table that corresponds to the Compound entity
CREATE TABLE Compound (
	CompoundName VARCHAR(50) NOT NULL, 
	MolID  INT NOT NULL, 
	MolStructure TEXT NOT NULL,
	Formula TEXT,
	MolWeight DECIMAL(6,2),
	LogD DECIMAL (6,2),
	LogP DECIMAL (6,2),
	RingCount INT,
	RotatableBond INT,
	TPSA INT,
	HBD INT,
	HBA INT,
	PRIMARY KEY (CompoundName, MolID)
);