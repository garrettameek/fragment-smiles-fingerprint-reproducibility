# Source of the census

The census is the set of approved small-molecule drugs used throughout the article:
2110 records of ChEMBL 37, one per drug.

## Source

| | |
|---|---|
| Database | ChEMBL web services, release ChEMBL_37 (dated 2026-05-01) |
| Retrieved | 2026-11-23 |
| Query | `https://www.ebi.ac.uk/chembl/api/data/molecule.json?max_phase=4&limit=1000&offset=N` |
| Paging | `N` rises by 1000 until a page returns fewer than 1000 records |
| Records returned | 4225 |

Eight fields of each record are stored: ChEMBL ID, preferred name, canonical SMILES,
molecule type, chirality code, year of first approval, inorganic flag, and the parent ID
of ChEMBL's molecule hierarchy (`molecule_hierarchy.parent_chembl_id`).

## The five criteria

The criteria are applied in this order. A record must pass all five to enter the census.

| | Criterion | Pass | Removed |
|---|---|---|---|
| 1 | `molecule_type == "Small molecule"` | 3475 | 750 |
| 2 | `molecule_structures.canonical_smiles` is not null | 3311 | 164 |
| 3 | `inorganic_flag != 1` | 3253 | 58 |
| 4 | The hierarchy gives the record no other record as its parent | 2158 | 1095 |
| 5 | The SMILES has one component (no `.`) | 2110 | 48 |

Notes on the criteria:

- **After criterion 3.** The 3253 records are the approved small-molecule records
  (`chembl37_approved_records.smi`). A drug and each of its salt forms are separate records
  here, and 1122 of the SMILES have more than one component.

- **Criterion 4.** A record passes when its parent ID is its own ID, or when it has no hierarchy
  entry. Of the 1095 removed, 1074 have more than one component (salt forms). The other 21 are
  19 isotopically labeled forms of a drug, nomegestrol (parent: nomegestrol acetate) and
  bortezomib D-mannitol (parent: bortezomib).

- **Criterion 5.** The 48 removed are parents that are themselves salts or mixtures, for example
  sodium acetate and dimenhydrinate.

## Properties of the census

- **It is a census, not a sample.** Every ChEMBL_37 record with `max_phase=4` that passes the
  criteria is included.

- **No structure is changed.** Every SMILES is the one that ChEMBL gives for the record, and no
  two census records have the same SMILES.

- **No record was added or corrected by hand.** Theophylline (CHEMBL190) has the molecule type
  "Protein" in ChEMBL_37, fails criterion 1 and is not in the census.

- **A census record can be the parent of the approved form.** Cravacitinib (CHEMBL4596392) is
  the unlabeled form of deucravacitinib (CHEMBL4435170). ChEMBL gives it `max_phase=4` and the
  year 2022, and deucravacitinib is its child.

- **Parents.** 974 of the 2110 census records are the parent of at least one of the 1095
  records that criterion 4 removes.

- **Records without a hierarchy entry.** 10 of the 3253 records have none. Five have one
  component and are in the census: isosulfan blue inner salt, menadiol diphosphoric acid,
  rapacuronium, lapyrium and sofpironium. The other five fail criterion 5.

- **Year of first approval.** 303 census records have none in ChEMBL.

- **Chirality codes.** They are stored as ChEMBL gives them. The article does not use them.

## Stereo annotation

892 of the 2110 census SMILES (42.3 percent) contain `@`. The article calls these molecules
stereo-annotated and defines the term on RDKit's canonical SMILES.

The two counts agree. Under RDKit 2025.09.3 and 2025.09.4 the census SMILES equal RDKit's
canonical SMILES for all 2110 records (`results/canonical_input_summary.json`).

The definition is on the string. It does not test whether a tag marks a valid stereocenter.

## Files

| File | Contents |
|---|---|
| `chembl37_approved_raw.json` | Release, release date, query, and the 4225 records as returned, one record per line |
| `chembl37_approved_records.smi` | SMILES and ChEMBL ID (tab-separated) of the 3253 records that pass criteria 1 to 3. Step 18 of `run_all.sh` uses it for one check at the level of records |
| `chembl37_approved_smallmol.smi` | SMILES and ChEMBL ID (tab-separated) of the census. The input of the scripts that `run_all.sh` runs |
| `chembl37_approved_smallmol.csv` | The census with the preferred name, the year of first approval and the chirality code. A comma in a name is written as a space |
| `random_smiles_500x5.tsv` | Five equivalent SMILES for each of 500 census records, written by `../scripts/make_random_smiles.py` with RDKit 2026.09.2 |

## The script

`../scripts/00_fetch_chembl_approved.py` has three calls. Each is run from `data/` and prints
the number of records that pass each criterion.

| Call | Network | What it does |
|---|---|---|
| no argument | yes | Retrieves the records and writes the raw file, the two `.smi` files and the `.csv` file |
| `--from-raw` | no | Writes the two `.smi` files and the `.csv` file from the stored raw file, byte for byte |
| `--check` | no | Writes nothing. Compares those three files with the ones that the stored raw file gives, and exits with status 1 if one differs. Step 0 of `run_all.sh` runs this call |

## History

- **2026-11-19.** First retrieval, without the parent ID. The census was then the 3253 records
  of criterion 3.

- **2026-11-23.** Second retrieval. It returned the same 4225 records in the same order with
  the same seven fields, and added the parent ID. `chembl37_approved_records.smi` is byte for
  byte the census file of 2026-11-19.
