# Raw data

The analysis reads 38 public files from the National Center for Health Statistics, stored unmodified in
five folders:

- `c1999/` and `c2001/`: NHANES 1999-2000 and 2001-2002 demographics, examination, laboratory and
  questionnaire files, including the surplus-serum cystatin C files (`SSCYST_A`, `SSCYST_B`)
- `dxa/`: NHANES 1999-2000 and 2001-2002 whole-body DXA multiple-imputation files (`dxx.xpt`, `dxx_b.xpt`)
- `n3/`: NHANES III 1988-1994 adult, examination and laboratory data files with their SAS layout files, and
  the NHANES III surplus-serum cystatin C file (`SSCYSTAT.xpt`)
- `mort/`: the 2019 public-use linked mortality files for NHANES III, 1999-2000 and 2001-2002

`data/reference/raw_file_inventory.csv` lists each file with its source address, size and SHA-256 checksum.
`code/01_download_nhanes.R` downloads any file that is missing and checks every file against its checksum.
The mortality files are saved under short names (`NHANES_III.dat`, `NHANES_1999_2000.dat`,
`NHANES_2001_2002.dat`). The raw files (about 430 MB) are not tracked in Git.
