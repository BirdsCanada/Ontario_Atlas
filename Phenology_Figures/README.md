# Atlas_phenology_figures
Generate Ontario Breeding Bird Atlas-3 phenology figures

R workflow that generates breeding phenology figures for the third Ontario 
Breeding Bird Atlas. The Atlas dataset is not included in the repository, but is 
downloaded in the first script.

---

## Folder layout

```
Atlas_phenology_figures/
├── Atlas_phenology_figures.Rproj             open this; it sets the project root
├── README.md
├── scripts/
│   ├── 01_download_atlas_data.R            downloads Atlas data from NatureCounts
│   └── 02_phenology_figures.R              generates phenology figures
└── output/                                 Atlas data and PNGs (git-ignored)
```

---

## Setup

### 1. R packages

CRAN:

```r
install.packages(c(
  "NoSleepR", "tidyverse", "janitor", "sf", "ggh4x", "cowplot"
))
```

Not on CRAN:

```r
# NatureCounts (Birds Canada)
remotes::install_github("BirdsCanada/naturecounts")
```

### 2. Environment variables (`.Renviron`)

Some settings are specific to each user and are read from environment
variables, so no personal paths or usernames are stored in the code.

| Variable | Used by | Value |
|---|---|---|
| `ONTARIO_ATLAS_DATA` | 01, 02 | Absolute path to your raw-data folder (structure below) |
| `NATURECOUNTS_USER`  | 01 | Your NatureCounts username |
| `NATURECOUNTS_INFO`  | 01 | A short description of your reason for downloading |
| `NATURECOUNTS_request_*`  | 01 | Your six-digit NatureCounts request ID numbers for the respective collections |
| `NC_DATA`  | 01, 02 | Absolute path to the folder where downloaded Atlas dataset is stored |
| `OUTPUT_DIR` | 02 | Absolute path to your output figures folder |

Create a file called `.Renviron` in this folder (next to the `.Rproj`):

```
ONTARIO_ATLAS_DATA=C:/Users/you/project/data/
NATURECOUNTS_USER=your_naturecounts_username
NATURECOUNTS_INFO=Short description of reason for download
NATURECOUNTS_request_3BE=******
NATURECOUNTS_request_3PC=******
NATURECOUNTS_request_3SS=******
OUTPUT_DIR=C:/Users/you/project/output/phenology_figures/
NC_DATA=C:/Users/you/project/output/download/
```

Use forward slashes, no quotes, and end the file with a blank line. Restart R
(Session → Restart R) after editing it. Check with
`Sys.getenv("ONTARIO_ATLAS_DATA")`.

A project `.Renviron` replaces your user-level `~/.Renviron` for this project,
so if you keep other variables there (e.g. API keys), either copy them in or set
these two variables in `~/.Renviron` instead (`usethis::edit_r_environ()`).
`.Renviron` is git-ignored: never commit it.

The NatureCounts account must have been granted access to the atlas
collections listed below; `naturecounts` prompts for the password on the first
download.

---

### Raw inputs (`ONTARIO_ATLAS_DATA`)

Raw inputs are not distributed with this repository; download from:
https://doi.org/10.6084/m9.figshare.35063872. 

Each user keeps raw inputs in a folder of their choice and points 
`ONTARIO_ATLAS_DATA` at it. Inside that folder the files must be arranged 
exactly as follows (shapefiles need at least their `.shp`, `.shx` and `.dbf`; 
keep `.prj` too):

```
<ONTARIO_ATLAS_DATA>/   
├── atlas_squares_complete_with_BCR/  
│   └── atlas_squares_with_bcr.shp                        02
├── atlas3_specieslist.csv                                02
└── species_taxonomy_lookup_table.csv                     01
```

The number on the right is the script that reads each file.

| Input | Description |
|---|---|
| atlas_squares_with_bcr | spatial Atlas squares with their assigned Bird Conservation Regions
| atlas3_specieslist.csv | scientific and common names of all species with accounts in Atlas-3
| species_taxonomy_...| lookup table to update species taxonomy between Atlases

### Data downloaded at run time

Note that phenology figures only require Atlas-3 datasets (the data download script is 
shared between multiple Atlas projects).

- **NatureCounts** (01): `ONATLAS3BE_DO`, `ONATLAS3PC`, `ONATLAS3SS`,
  `OBBA2BE_RAW`, `OBBA2PC`, `OBBA1BE_RAW`.
  Downloads can take hours.
  
### Outputs (`output/`)

Everything the workflow writes goes to `output/` folder, created on first run:

```
output/
├── download/                            contains datasets from Atlas-1 to Atlas-3 (01)
└── phenology_figures/                   PNG figure for each species (02)
```

The number on the right is the script that produces each file.

`output/` is git-ignored and **must never be committed**: it contains precise 
survey locations and NatureCounts data that may be subject to data-access 
agreements. To share results, share specific products (e.g. PNGs or prediction
tables) through other channels.

---

## Workflow

Run the numbered scripts in order, each in a fresh R session (each starts with
`rm(list = ls())`). Step 01 downloads the data and only needs rerunning when
inputs change; 02 generates output figures.

| Script | Does | Main outputs |
|---|---|---|
| `01_download_atlas_data.R` | Downloads and harmonizes OBBA1, OBBA2, and OBBA3 data from NatureCounts | `output/download/` |
| `02_phenology_figures.R` | Generates phenology figures | `output/phenology_figures/` |
