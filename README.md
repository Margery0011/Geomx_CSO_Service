

# GeoMX Pipeline

## Files

### Fastq Files provided by Hartwell

FASTQ files from project **plummgrp_302506_Amplicon_premade** have been copied to 

`Z:\ResearchHome\Departments\HartwellCenter\PI_data_distribution\plummgrp\GSF\plummgrp_302506_Amplicon_premade`

Mac users can access data from: 
`smb://jude.stjude.org/hartwellcenter/PI_data_distribution/plummgrp/GSF/plummgrp_302506_Amplicon_premade`

Cluster users can access data from: 

`/research/dept/hart/PI_data_distribution/plummgrp/GSF/plummgrp_302506_Amplicon_premade`

Fastq files in the server: 

`/mnt/plummergrp/GSF`


## Folder:

### plummgrp_301623_Amplicon_premade-1

- Fastq files number: 292

- Fastq files names are like: `AAW0013-2_DSP-1001660020497-A-B07_G_S19_L001_R1_001.fastq.gz` 

- Name should be changed to `DSP-1001660020497-A-B07_G_S19_L001_R1_001.fastq.gz`

- ini files: `HC 27Jun23 RB-22-017 RB-19-056 plus pos control_20230630T1441_GNP_config`

```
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
```

```
[AOI_List]
DSP-1001660020497-A-A01 = 1001660020497,A01,0.00
DSP-1001660020497-A-A02 = 1001660020497,A02,2997.85
DSP-1001660020497-A-A03 = 1001660020497,A03,1350.17
DSP-1001660020497-A-A04 = 1001660020497,A04,2629.27
```

### plummgrp_301625_Amplicon_premade-1

- Fastq files number: 194

- Fastq files names are like: `AAW0021-3_DSP-1001660014367-B-A04_N_S97_L001_R2_001.fastq.gz` 

- Name should be changed to `DSP-1001660014367-B-A04_N_S97_L001_R2_001.fastq.gz`

- ini files: `Hannah Run 1 005 and 004_20230707T1533_GNP_config`

```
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
DSP-1001660014367-B-A01 = 1001660014367,A01,0.00
DSP-1001660014367-B-A02 = 1001660014367,A02,61872.31
DSP-1001660014367-B-A03 = 1001660014367,A03,34293.14
```

### plummgrp_302506_Amplicon_premade-1

- Fastq files number: 276

- Fastq files names are like: `2621123_TB-20-11133_HC002_DSP-1001660014365-C-D04_S64_L001_R2_001.fastq.gz` 

- Name should be changed to `DSP-1001660014365-C-D04_S64_L001_R2_001.fastq.gz`

- ini files: `17730, 17527, 11133, 16884_20230715T0118_GNP_config`

```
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
DSP-1001660014365-C-A01 = 1001660014365,A01,0.00
DSP-1001660014365-C-A02 = 1001660014365,A02,92792.71
DSP-1001660014365-C-A03 = 1001660014365,A03,103365.88
```

### plummgrp_304532_Amplicon_premade-1

- Fastq files number: 108

- Fastq files names are like: `2633949_TB_23_04981_1001660014078-D-A03_S2_L001_R1_001.fastq.gz` 

Sligntly different, no `DSP` in the names 
Also, there is no Lane numbers

- Name should be changed to `DSP-1001660014078-D-A03_S2_L001_R1_001.fastq.gz`

- ini files: ``
  

# Piplines 

## Change the fastq names

From page 42 of the GeoMx NGS Readout User Manual: The GeoMx NGS Pipeline looks for FASTQ files with  a naming structure such as DSP-1001250001985-A-A02_S2_L001_R1_001.fastq.gz where DSP-1001250001985-A-A02 = Sample ID matching Configuration file, SeqCodeIndices.csv, or Sample ID Translator File. S2 = Sample sheet number. L001 = Lane number (include even if your flow cell had only 1 lane). R1 = Forward or reverse, read 1 or 2. 001 = Should always be 001. The suffix .fastq.gz indicates a compressed file.

```
for file in *DSP-*.fastq.gz; do
    new_name="${file#*DSP-}"
    mv "$file" "DSP-$new_name"
done
```
```
for file in *_1001660014078*.fastq.gz; do
    # Extract the portion of the filename starting with 1001660014078
    name_part="${file#*_1001660014078}"
    # Prepend DSP- and append the extracted portion
    new_name="DSP-1001660014078${name_part}"
    mv "$file" "$new_name"
done

```
## Run pipeline

```
geomxngspipeline --in=/mnt/plummergrp/GSF/plummgrp_302506_Amplicon_premade-1 \ #path to fastqfiles 
    --out=/mnt/plummergrp/Yutian/Geomxworkdir/all_results_new_sep/results_302506 \ #output path
    --ini=/mnt/plummergrp/GSF/'17730, 17527, 11133, 16884_20230715T0118_GNP_config.ini' #path to configuration files
    --save-interim-files=true 
    --threads=4
```

Output results are saved at : `/mnt/plummergrp/Yutian/Geomxworkdir/all_results_new_sep/`

run time: 

2023-09-05 14:46:17.1201 Info All done in 1117551 ms 

```
 geomxngspipeline --in=/mnt/plummergrp/GSF/plummgrp_301625_Amplicon_premade-1 --out=/mnt/plummergrp/Yutian/Geomxworkdir/all_results_new_sep/results_301625 --ini=/mnt/plummergrp/GSF/inifiles/'Hannah Run 1 005 and 004_20230707T1533_GNP_config.ini'  --save-interim-files=true --threads=4
```
- 2023-09-05 15:12:49.8778 Info All done in 216483 ms 

