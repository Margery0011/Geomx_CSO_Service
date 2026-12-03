# GeoMx NGS Processing Notes

## Files

### FASTQ files provided by the sequencing core

FASTQ files for each project are copied to the institutional data-distribution share. Access paths follow this pattern:

- Windows: `Z:\ResearchHome\Departments\<CORE>\PI_data_distribution\<LAB>\<CORE_SUBDIR>\<PROJECT_DIR>`
- macOS: `smb://<server>/<core_share>/PI_data_distribution/<LAB>/<CORE_SUBDIR>/<PROJECT_DIR>`
- Cluster: `/research/dept/<core>/PI_data_distribution/<LAB>/<CORE_SUBDIR>/<PROJECT_DIR>`

Working copies of the FASTQ files are kept on the group server under:

`<DATA_ROOT>/<PROJECT_DIR>`

Replace `<DATA_ROOT>` and `<PROJECT_DIR>` with the values for the run being processed.

## Runs

Four sequencing runs were processed. Each is referred to below as Run A–D; substitute the actual project directory when running the commands.

### Run A

- FASTQ file count: 292
- FASTQ filenames look like: `<PREFIX>_DSP-<SLIDE_ID>-A-B07_G_S19_L001_R1_001.fastq.gz`
- Rename to: `DSP-<SLIDE_ID>-A-B07_G_S19_L001_R1_001.fastq.gz`
- Config file: `<RUN_A_CONFIG>.ini`

```ini
[Sequencing]
platform = "NovaSeq 6000"
readPattern = "27x27"
libraryPrep = "Direct_PCR"

[Processing_v2]
dcc-metadata = false
save-interim-files = false
quality-trim-score = 20
2color-trimming = True
adapter1 = AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
adapter2 = AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
adapter-trim-match-length = 10
adapter-trim-max-mismatch = 3
barcode-max-mismatch = 1
stitching-max-mismatch = 2
dedup-hd = 1
threads = 4

[AOI_List]
DSP-<SLIDE_ID>-A-A01 = <SLIDE_ID>,A01,0.00
DSP-<SLIDE_ID>-A-A02 = <SLIDE_ID>,A02,2997.85
DSP-<SLIDE_ID>-A-A03 = <SLIDE_ID>,A03,1350.17
DSP-<SLIDE_ID>-A-A04 = <SLIDE_ID>,A04,2629.27
```

### Run B

- FASTQ file count: 194
- FASTQ filenames look like: `<PREFIX>_DSP-<SLIDE_ID>-B-A04_N_S97_L001_R2_001.fastq.gz`
- Rename to: `DSP-<SLIDE_ID>-B-A04_N_S97_L001_R2_001.fastq.gz`
- Config file: `<RUN_B_CONFIG>.ini`

```ini
[Sequencing]
platform = "NovaSeq 6000"
readPattern = "27x27"
libraryPrep = "Direct_PCR"

[Processing_v2]
dcc-metadata = false
save-interim-files = false
quality-trim-score = 20
2color-trimming = True
adapter1 = AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
adapter2 = AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
adapter-trim-match-length = 10
adapter-trim-max-mismatch = 3
barcode-max-mismatch = 1
stitching-max-mismatch = 2
dedup-hd = 1
threads = 4

[AOI_List]
DSP-<SLIDE_ID>-B-A01 = <SLIDE_ID>,A01,0.00
DSP-<SLIDE_ID>-B-A02 = <SLIDE_ID>,A02,61872.31
DSP-<SLIDE_ID>-B-A03 = <SLIDE_ID>,A03,34293.14
```

### Run C

- FASTQ file count: 276
- FASTQ filenames look like: `<PREFIX>_DSP-<SLIDE_ID>-C-D04_S64_L001_R2_001.fastq.gz`
- Rename to: `DSP-<SLIDE_ID>-C-D04_S64_L001_R2_001.fastq.gz`
- Config file: `<RUN_C_CONFIG>.ini`

```ini
[Sequencing]
platform = "NextSeq 500/550"
readPattern = "27x27"
libraryPrep = "Direct_PCR"

[Processing_v2]
dcc-metadata = false
save-interim-files = false
quality-trim-score = 20
2color-trimming = True
adapter1 = AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
adapter2 = AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
adapter-trim-match-length = 10
adapter-trim-max-mismatch = 3
barcode-max-mismatch = 1
stitching-max-mismatch = 2
dedup-hd = 1
threads = 4

[AOI_List]
DSP-<SLIDE_ID>-C-A01 = <SLIDE_ID>,A01,0.00
DSP-<SLIDE_ID>-C-A02 = <SLIDE_ID>,A02,92792.71
DSP-<SLIDE_ID>-C-A03 = <SLIDE_ID>,A03,103365.88
```

### Run D

- FASTQ file count: 108
- FASTQ filenames look like: `<PREFIX>_<SLIDE_ID>-D-A03_S2_L001_R1_001.fastq.gz`
- Rename to: `DSP-<SLIDE_ID>-D-A03_S2_L001_R1_001.fastq.gz`
- Config file: not available

Note the two differences from the other runs: the `DSP` prefix is missing from the filenames, and there is no lane number.

## Pipelines

### Renaming the FASTQ files

For runs where `DSP-` is already present in the filename, strip everything before it:

```bash
for file in *DSP-*.fastq.gz; do
    new_name="${file#*DSP-}"
    mv "$file" "DSP-$new_name"
done
```

For Run D, where the `DSP` prefix is absent, match on the slide ID and prepend it:

```bash
SLIDE_ID=<SLIDE_ID>

for file in *_"${SLIDE_ID}"*.fastq.gz; do
    # Keep the portion of the filename from the slide ID onward
    name_part="${file#*_${SLIDE_ID}}"
    # Prepend the DSP- prefix
    new_name="DSP-${SLIDE_ID}${name_part}"
    mv "$file" "$new_name"
done
```

### Running the pipeline

```bash
geomxngspipeline \
    --in=<DATA_ROOT>/<PROJECT_DIR> \              # path to FASTQ files
    --out=<RESULTS_ROOT>/<RUN_RESULTS_DIR> \      # output path
    --ini=<CONFIG_ROOT>/<RUN_CONFIG>.ini \        # path to configuration file
    --save-interim-files=true \
    --threads=4
```

Results are written to `<RESULTS_ROOT>/`, one subdirectory per run.

### Run times

| Run | Wall time |
| --- | --- |
| Run C | 1,117,551 ms (~18.6 min) |
| Run B | 216,483 ms (~3.6 min) |

Both were run with `--threads=4` and `--save-interim-files=true`.
