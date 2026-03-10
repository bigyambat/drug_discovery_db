#!/bin/bash
#SBATCH --job-name=extract_chembl
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=extract_%j.log

#cd ~/bigdata/drug_discovery_db/downloads
#echo "Extracting at $(date)"
#tar -xzvf /bigdata/girkelab/bamba002/drug_discovery_db/downloads/chembl_36_sqlite.tar.gz
mv /bigdata/girkelab/bamba002/drug_discovery_db/downloads/chembl_36/chembl_36_sqlite/chembl_36.db /rhome/bamba002/bigdata/drug_discovery_db/downloads/chembl_extended.db
echo "Done at $(date)"
ls -lh /rhome/bamba002/bigdata/drug_discovery_db/downloads/chembl_extended.db
