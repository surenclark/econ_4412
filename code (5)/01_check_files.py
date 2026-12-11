"""
01_check_files.py -- Check that every input file is uploaded and in the right folder.

Run from anywhere (on the login node):
    python code/01_check_files.py

It reads nothing but file names and sizes and writes no files. For each type
of data (E-PRTR, HydroRIVERS, HydroBASINS, population, borders, SDG, GDP) it
reports which files are missing or empty, and in which folder they were
expected. Exit code 0 = everything present, 1 = something missing.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402


def main():
    print(f"Project folder: {C.BASE_DIR}")

    # 1. The three input folders must exist.
    missing_dirs = [d for d in (C.HYDRO_DIR, C.POLLUTANT_DIR, C.MISC_DIR) if not d.is_dir()]
    for d in missing_dirs:
        print(f"  MISSING FOLDER: {d}")

    # 2. Check every expected file, grouped by data type.
    n_missing = 0
    for data_type, entries in C.EXPECTED_FILES.items():
        missing = []
        for folder, patterns in entries:
            if C.find_file(folder, patterns) is None:
                missing.append(f"{folder.name}/{patterns[0]}")
        if missing:
            n_missing += len(missing)
            print(f"\nMISSING -- {data_type}:")
            for m in missing:
                print(f"    {m}")

    # 3. Summary.
    if n_missing == 0 and not missing_dirs:
        print("\nAll expected files are present.")
        return 0
    print(f"\n{n_missing} file(s) missing. Upload them to the folders shown above.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
