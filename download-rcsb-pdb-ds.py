import os
import requests
from concurrent.futures import ThreadPoolExecutor

# ============================================================
# Downloads experimental PDB structures exactly as stored by RCSB
# ============================================================

OUTPUT_FOLDER = "pdb_dataset"

os.makedirs(OUTPUT_FOLDER, exist_ok=True)

PDB_IDS = [

    # Globular proteins
    "1AKI",   # Lysozyme
    "1MBN",   # Myoglobin
    "4HHB",   # Hemoglobin
    "1UBQ",   # Ubiquitin
    "1CRN",   # Crambin
    "2PTL",   # Phospholipase
    "1BTA",   # Beta Trypsin
    "3CLN",   # Calmodulin
    "1LYZ",   # Lysozyme
    "1STP",   # Streptavidin

    # Small proteins
    "2JOF",   # Trp Cage
    "1L2Y",
    "2F4K",
    "2K39",
    "2KDL",

    # Enzymes
    "2DN2",
    "3GFT",
    "1TIM",
    "2CI2",
    "1PGB",

    # DNA binding
    "1AAY",
    "1CD3",
    "1MJC",
    "1PHT",
    "1A1X",

    # Miscellaneous
    "2YPI",
    "3AIT",
    "1MOT",
    "1R69",
    "1TEN"

]

BASE_URL = "https://files.rcsb.org/download/{}.pdb"


def download_structure(pdb_id):

    url = BASE_URL.format(pdb_id)

    outfile = os.path.join(
        OUTPUT_FOLDER,
        f"{pdb_id}.pdb"
    )

    if os.path.exists(outfile):
        print(f"{pdb_id} already downloaded.")
        return

    try:

        response = requests.get(url, timeout=60)

        if response.status_code == 200:

            with open(outfile, "wb") as f:
                f.write(response.content)

            print(f"Downloaded {pdb_id}")

        else:
            print(f"FAILED {pdb_id} : HTTP {response.status_code}")

    except Exception as e:
        print(f"FAILED {pdb_id} : {e}")


def main():

    print("Downloading dataset from RCSB...")

    with ThreadPoolExecutor(max_workers=8) as pool:
        pool.map(download_structure, PDB_IDS)

    print()
    print("Finished.")
    print(f"Downloaded files are in: {OUTPUT_FOLDER}")


if __name__ == "__main__":
    main()