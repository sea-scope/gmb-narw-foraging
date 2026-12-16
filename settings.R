## settings.R -- where the restricted inputs live (outside the repo)
##
## The repo holds the code, the public inputs (inputs/, see inputs/MANIFEST.md)
## and the documentation. The right whale SPUE files are North Atlantic Right
## Whale Consortium (NARWC) data and are never committed; they live in a data
## folder outside the repo. The scripts that need them source this file.
##
## To point at the data folder, set SEASCOPE_DATA in ~/.Renviron, e.g.
##   SEASCOPE_DATA="/path/to/sea-scope-data"
##
## Data folder layout (the subfolder used by this repo):
##   narw_spue/   the SPUE files and their README (NARWC data, not public)

DATA_DIR <- Sys.getenv("SEASCOPE_DATA")
if (DATA_DIR == "") stop("Set SEASCOPE_DATA in ~/.Renviron to the data folder (see settings.R).")

## Right whale SPUE files (read by R/01_load_spue.R)
SPUE_RAW_DIR <- file.path(DATA_DIR, "narw_spue")
