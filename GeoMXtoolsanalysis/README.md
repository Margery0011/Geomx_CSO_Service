QC_Preprocessing_Differential_Expression
================
2023-10-25

## Get Started

### Load Libraries

``` r
library(NanoStringNCTools)
```

    ## Loading required package: Biobase

    ## Loading required package: BiocGenerics

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, intersect, is.unsorted, lapply, Map, mapply,
    ##     match, mget, order, paste, pmax, pmax.int, pmin, pmin.int,
    ##     Position, rank, rbind, Reduce, rownames, sapply, setdiff, sort,
    ##     table, tapply, union, unique, unsplit, which.max, which.min

    ## Welcome to Bioconductor
    ## 
    ##     Vignettes contain introductory material; view with
    ##     'browseVignettes()'. To cite Bioconductor, see
    ##     'citation("Biobase")', and for packages 'citation("pkgname")'.

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: ggplot2

``` r
library(GeomxTools)
```

    ## Registered S3 method overwritten by 'GGally':
    ##   method from   
    ##   +.gg   ggplot2

    ## The legacy packages maptools, rgdal, and rgeos, underpinning the sp package,
    ## which was just loaded, will retire in October 2023.
    ## Please refer to R-spatial evolution reports for details, especially
    ## https://r-spatial.org/r/2023/05/15/evolution4.html.
    ## It may be desirable to make the sf package available;
    ## package maintainers should consider adding sf to Suggests:.
    ## The sp package is now running under evolution status 2
    ##      (status 2 uses the sf package in place of rgdal)

``` r
library(GeoMxWorkflows)
library(readxl)
library(ggplot2)
library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following object is masked from 'package:NanoStringNCTools':
    ## 
    ##     groups

    ## The following objects are masked from 'package:S4Vectors':
    ## 
    ##     first, intersect, rename, setdiff, setequal, union

    ## The following object is masked from 'package:Biobase':
    ## 
    ##     combine

    ## The following objects are masked from 'package:BiocGenerics':
    ## 
    ##     combine, intersect, setdiff, union

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(ggforce)
library(knitr)
library(standR)
library(ggalluvial)
library(scales) # for percent
library(reshape2)  # for melt
library(cowplot)   # for plot_grid
library(umap)
library(Rtsne)
library(ggrepel) 
library(pheatmap)  # for pheatmap
```

### Load Data

``` r
# Reference the main folder 'file.path' containing the sub-folders with each
# data file type:
datadir <- system.file("extdata", "WTA_NGS_Example",
                       package="GeoMxWorkflows")
# to locate a specific file path replace the above line with
# datadir <- file.path("~/Folder/SubFolder/DataLocation")
# replace the Folder, SubFolder, DataLocation as needed

# the DataLocation folder should contain a dccs, pkcs, and annotation folder
# with each set of files present as needed
```

``` r
# automatically list files in each directory for use
# DCCFiles <- dir(file.path(datadir, "dccs"), pattern = ".dcc$",
#                 full.names = TRUE, recursive = TRUE)
# PKCFiles <- unzip(zipfile = dir(file.path(datadir, "pkcs"), pattern = ".zip$",
#                                 full.names = TRUE, recursive = TRUE))
# SampleAnnotationFile <-
#     dir(file.path(datadir, "annotation"), pattern = ".xlsx$",
#         full.names = TRUE, recursive = TRUE)
```

We then load the data to create a data object using the
`readNanoStringGeoMxSet` function.

``` r
# demoData<-
#   readNanoStringGeoMxSet(dccFiles = DCCFiles,
#                          pkcFiles = PKCFiles,
#                          phenoDataFile = SampleAnnotationFile,
#                          phenoDataSheet = "Template",
#                          phenoDataDccColName = "Sample_ID",
#                          protocolDataColNames = c("Aoi", "Roi"))
# 
# 
# save data for later used
# saveRDS(demoData,"/mnt/plummergrp/Yutian/GeoMx_Dyer/data/demoData.rds")
```

We can load the saved data now.

``` r
# In the server
demoData <- readRDS("~/Desktop/temp/Geomx_Dyer_new_1/data/demoData.rds")
#demoData <- readRDS("/mnt/plummergrp/Yutian/GeoMx_Dyer/data/demoData.rds")
```

## Study Designed

### Module Used

``` r
pkcs <- annotation(demoData)
modules <- gsub(".pkc", "", pkcs)
kable(data.frame(PKCs = pkcs, modules = modules))
```

| PKCs                  | modules           |
|:----------------------|:------------------|
| Hs_R_NGS_WTA_v1.0.pkc | Hs_R_NGS_WTA_v1.0 |

### Sample Overview

### metadata visualization

``` r
target_demoData <- aggregateCounts(demoData)
norm_target_demoData <- normalize(target_demoData, norm_method="quant",
                                  desiredQuantile = .75, toElt = "q_norm")
demoSPE <- as.SpatialExperiment(norm_target_demoData,normData = "q_norm")
plotSampleInfo(demoSPE, column2plot = c("Slide Name","Type"))
```

![](README_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
plotSampleInfo(demoSPE, column2plot = c("Slide Name","Type","Run"))
```

![](README_files/figure-gfm/unnamed-chunk-7-2.png)<!-- -->

## Quality Control

``` r
# shift any expression counts with a value of 0 to 1 to 
# enable in downstream transformations
demoData <- shiftCountsOne(demoData, useDALogic = TRUE)
```

### Segment QC

``` r
QC_params <-
  list(minSegmentReads = 1000, # Minimum number of reads (1000)
       percentTrimmed = 80,    # Minimum % of reads trimmed (80%)
       percentStitched = 80,   # Minimum % of reads stitched (80%)
       percentAligned = 75,    # Minimum % of reads aligned (80%)
       percentSaturation = 50, # Minimum sequencing saturation (50%)
       minNegativeCount = 1,   # Minimum negative control counts (10)
       maxNTCCount = 9000,     # Maximum counts observed in NTC well (1000)
       minNuclei = 20,         # Minimum # of nuclei estimated (100)
       minArea = 1000)         # Minimum segment area (5000)
demoData <-
  setSegmentQCFlags(demoData, 
                    qcCutoffs = QC_params)  
```

### Collate QC Results

``` r
QCResults <- protocolData(demoData)[["QCFlags"]]
flag_columns <- colnames(QCResults)
QC_Summary <- data.frame(Pass = colSums(!QCResults[, flag_columns]),
                         Warning = colSums(QCResults[, flag_columns]))
QCResults$QCStatus <- apply(QCResults, 1L, function(x) {
  ifelse(sum(x) == 0L, "PASS", "WARNING")
})
QC_Summary["TOTAL FLAGS", ] <-
  c(sum(QCResults[, "QCStatus"] == "PASS"),
    sum(QCResults[, "QCStatus"] == "WARNING"))
```

``` r
# calculate the negative geometric means for each module
negativeGeoMeans <- 
  esBy(negativeControlSubset(demoData), 
       GROUP = "Module", 
       FUN = function(x) { 
         assayDataApply(x, MARGIN = 2, FUN = ngeoMean, elt = "exprs") 
       }) 

# explicitly copy the Negative geoMeans from sData to pData
negCols <- paste0("NegGeoMean_", modules)
pData(demoData)[, negCols] <- sData(demoData)[["NegGeoMean"]]

# detatch neg_geomean columns ahead of aggregateCounts call
pData(demoData) <- pData(demoData)[, !colnames(pData(demoData)) %in% negCols]
protocolData(demoData)[["NegGeoMean"]] <- negativeGeoMeans

type_counts <- table(demoData$Type)
print(type_counts)
```

    ## 
    ##           Normal         Rosettes Undifferentiated 
    ##                7               38               24

## After QC

``` r
##Remove flagged segments
demoData_qc <- demoData[, QCResults$QCStatus == "PASS"]
type_counts <- table(demoData_qc$Type)
print(type_counts)
```

    ## 
    ##           Normal         Rosettes Undifferentiated 
    ##                7               33               23

``` r
dim(demoData)
```

    ## Features  Samples 
    ##    18815       69

``` r
dim(demoData_qc)
```

    ## Features  Samples 
    ##    18815       63

``` r
#plot all of the QC Summary information in a table.
kable(QC_Summary, caption = "QC Summary Table for each Segment")
```

|               | Pass | Warning |
|:--------------|-----:|--------:|
| LowReads      |   67 |       2 |
| LowTrimmed    |   69 |       0 |
| LowStitched   |   69 |       0 |
| LowAligned    |   69 |       0 |
| LowSaturation |   63 |       6 |
| LowNegatives  |   69 |       0 |
| TOTAL FLAGS   |   63 |       6 |

QC Summary Table for each Segment

### Probe QC

``` r
# Generally keep the qcCutoffs parameters unchanged. Set removeLocalOutliers to 
# FALSE if you do not want to remove local outliers
demoData <- setBioProbeQCFlags(demoData, 
                               qcCutoffs = list(minProbeRatio = 0.1,
                                                percentFailGrubbs = 20), 
                               removeLocalOutliers = TRUE)

ProbeQCResults <- fData(demoData)[["QCFlags"]]

# Define QC table for Probe QC
qc_df <- data.frame(Passed = sum(rowSums(ProbeQCResults[, -1]) == 0),
                    Global = sum(ProbeQCResults$GlobalGrubbsOutlier),
                    Local = sum(rowSums(ProbeQCResults[, -2:-1]) > 0
                                & !ProbeQCResults$GlobalGrubbsOutlier))
print(qc_df)
```

    ##   Passed Global Local
    ## 1  18805      0    10

``` r
#Subset object to exclude all that did not pass Ratio & Global testing
ProbeQCPassed <- 
  subset(demoData, 
         fData(demoData)[["QCFlags"]][,c("LowProbeRatio")] == FALSE &
           fData(demoData)[["QCFlags"]][,c("GlobalGrubbsOutlier")] == FALSE)
dim(ProbeQCPassed)
```

    ## Features  Samples 
    ##    18815       69

``` r
demoData <- ProbeQCPassed 
```

### Create Gene Level CountData

``` r
# Check how many unique targets the object has
length(unique(featureData(demoData)[["TargetName"]]))
```

    ## [1] 18677

``` r
# collapse to targets
target_demoData <- aggregateCounts(demoData)
dim(target_demoData)
```

    ## Features  Samples 
    ##    18677       69

``` r
exprs(target_demoData)[1:5, 1:2]
```

    ##       DSP-1001660014365-C-A09.dcc DSP-1001660014365-C-A10.dcc
    ## A2M                            71                          92
    ## NAT2                           11                          23
    ## ACADM                          35                          63
    ## ACADS                          27                          42
    ## ACAT1                          44                          66

### Limit of Quantification

``` r
# Define LOQ SD threshold and minimum value
cutoff <- 2
minLOQ <- 2

# Calculate LOQ per module tested
LOQ <- data.frame(row.names = colnames(target_demoData))
for(module in modules) {
  vars <- paste0(c("NegGeoMean_", "NegGeoSD_"),
                 module)
  if(all(vars[1:2] %in% colnames(pData(target_demoData)))) {
    LOQ[, module] <-
      pmax(minLOQ,
           pData(target_demoData)[, vars[1]] * 
             pData(target_demoData)[, vars[2]] ^ cutoff)
  }
}
pData(target_demoData)$LOQ <- LOQ

## Filtering 

LOQ_Mat <- c()
for(module in modules) {
  ind <- fData(target_demoData)$Module == module
  Mat_i <- t(esApply(target_demoData[ind, ], MARGIN = 1,
                     FUN = function(x) {
                       x > LOQ[, module]
                     }))
  LOQ_Mat <- rbind(LOQ_Mat, Mat_i)
}
# ensure ordering since this is stored outside of the geomxSet
LOQ_Mat <- LOQ_Mat[fData(target_demoData)$TargetName, ]
```

### Segment Gene Detection

``` r
# Save detection rate information to pheno data
pData(target_demoData)$GenesDetected <- 
  colSums(LOQ_Mat, na.rm = TRUE)
pData(target_demoData)$GeneDetectionRate <-
  pData(target_demoData)$GenesDetected / nrow(target_demoData)

# Determine detection thresholds: 1%, 5%, 10%, 15%, >15%
pData(target_demoData)$DetectionThreshold <- 
  cut(pData(target_demoData)$GeneDetectionRate,
      breaks = c(0, 0.01, 0.05, 0.1, 0.15, 1),
      labels = c("<1%", "1-5%", "5-10%", "10-15%", ">15%"))

# stacked bar plot of different cut points (1%, 5%, 10%, 15%)
ggplot(pData(target_demoData),
       aes(x = DetectionThreshold)) +
  geom_bar(aes(fill = Type)) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5) +
  theme_bw() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Gene Detection Rate",
       y = "Counts, #",fill = "Type")
```

    ## Warning: The dot-dot notation (`..count..`) was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `after_stat(count)` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](README_files/figure-gfm/unnamed-chunk-19-1.png)<!-- -->

``` r
kable(table(pData(target_demoData)$DetectionThreshold,
           pData(target_demoData)$Type))
```

|        | Normal | Rosettes | Undifferentiated |
|:-------|-------:|---------:|-----------------:|
| \<1%   |      0 |        2 |                0 |
| 1-5%   |      1 |        0 |                0 |
| 5-10%  |      0 |        1 |                5 |
| 10-15% |      0 |        2 |                3 |
| \>15%  |      6 |       32 |               16 |

In this example, we choose to remove segments with less than 1% of the
genes detected. Generally, 5-10% detection is a reasonable segment
filtering threshold. In this experiment, in order to keep all the Normal
samples, we selected 1% as threshold.

``` r
target_demoData <-
  target_demoData[, pData(target_demoData)$GeneDetectionRate >= .01]

dim(target_demoData)
```

    ## Features  Samples 
    ##    18677       66

``` r
target_demoData <- aggregateCounts(demoData)
norm_target_demoData <- normalize(target_demoData, norm_method="quant",
                                  desiredQuantile = .75, toElt = "q_norm")
demoSPE <- as.SpatialExperiment(norm_target_demoData,normData = "q_norm")
plotSampleInfo(demoSPE, column2plot = c("Slide Name","Type"))
```

![](README_files/figure-gfm/unnamed-chunk-21-1.png)<!-- -->

## Gene Detection Rate

``` r
# Calculate detection rate:
LOQ_Mat <- LOQ_Mat[, colnames(target_demoData)]
fData(target_demoData)$DetectedSegments <- rowSums(LOQ_Mat, na.rm = TRUE)
fData(target_demoData)$DetectionRate <-
  fData(target_demoData)$DetectedSegments / nrow(pData(target_demoData))


# Plot detection rate:
plot_detect <- data.frame(Freq = c(1, 5, 10, 20, 30, 50))
plot_detect$Number <-
  unlist(lapply(c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5),
                function(x) {sum(fData(target_demoData)$DetectionRate >= x)}))
plot_detect$Rate <- plot_detect$Number / nrow(fData(target_demoData))
rownames(plot_detect) <- plot_detect$Freq

ggplot(plot_detect, aes(x = as.factor(Freq), y = Rate, fill = Rate)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = formatC(Number, format = "d", big.mark = ",")),
            vjust = 1.6, color = "black", size = 4) +
  scale_fill_gradient2(low = "orange2", mid = "lightblue",
                       high = "dodgerblue3", midpoint = 0.65,
                       limits = c(0,1),
                       labels = scales::percent) +
  theme_bw() +
  scale_y_continuous(labels = scales::percent, limits = c(0,1),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "% of Segments",
       y = "Genes Detected, % of Panel > LOQ")
```

![](README_files/figure-gfm/unnamed-chunk-22-1.png)<!-- -->

``` r
# Subset to target genes detected in at least 10% of the samples.
#   Also manually include the negative control probe, for downstream use
negativeProbefData <- subset(fData(target_demoData), CodeClass == "Negative")
neg_probes <- unique(negativeProbefData$TargetName)
target_demoData <- 
  target_demoData[fData(target_demoData)$DetectionRate >= 0.1 |
                    fData(target_demoData)$TargetName %in% neg_probes, ]
dim(target_demoData)
```

    ## Features  Samples 
    ##    11372       69

## Normalization

``` r
# Graph Q3 value vs negGeoMean of Negatives
ann_of_interest <- "Type"
Stat_data <- 
  data.frame(row.names = colnames(exprs(target_demoData)),
             Segment = colnames(exprs(target_demoData)),
             Annotation = pData(target_demoData)[, ann_of_interest],
             Q3 = unlist(apply(exprs(target_demoData), 2,
                               quantile, 0.75, na.rm = TRUE)),
             NegProbe = exprs(target_demoData)[neg_probes, ])
Stat_data_m <- melt(Stat_data, measure.vars = c("Q3", "NegProbe"),
                    variable.name = "Statistic", value.name = "Value")

plt1 <- ggplot(Stat_data_m,
               aes(x = Value, fill = Statistic)) +
  geom_histogram(bins = 40) + theme_bw() +
  scale_x_continuous(trans = "log2") +
  facet_wrap(~Annotation, nrow = 1) + 
  scale_fill_brewer(palette = 3, type = "qual") +
  labs(x = "Counts", y = "Segments, #")

plt2 <- ggplot(Stat_data,
               aes(x = NegProbe, y = Q3, color = Annotation)) +
  geom_abline(intercept = 0, slope = 1, lty = "dashed", color = "darkgray") +
  geom_point() + guides(color = "none") + theme_bw() +
  scale_x_continuous(trans = "log2") + 
  scale_y_continuous(trans = "log2") +
  theme(aspect.ratio = 1) +
  labs(x = "Negative Probe GeoMean, Counts", y = "Q3 Value, Counts")

plt3 <- ggplot(Stat_data,
               aes(x = NegProbe, y = Q3 / NegProbe, color = Annotation)) +
  geom_hline(yintercept = 1, lty = "dashed", color = "darkgray") +
  geom_point() + theme_bw() +
  scale_x_continuous(trans = "log2") + 
  scale_y_continuous(trans = "log2") +
  theme(aspect.ratio = 1) +
  labs(x = "Negative Probe GeoMean, Counts", y = "Q3/NegProbe Value, Counts")

btm_row <- plot_grid(plt2, plt3, nrow = 1, labels = c("B", ""),
                     rel_widths = c(0.43,0.57))
plot_grid(plt1, btm_row, ncol = 1, labels = c("A", ""))
```

![](README_files/figure-gfm/unnamed-chunk-24-1.png)<!-- -->

``` r
# Q3 norm (75th percentile) for WTA/CTA  with or without custom spike-ins
target_demoData <- normalize(target_demoData ,
                             norm_method = "quant", 
                             desiredQuantile = .75,
                             toElt = "q_norm")

# Background normalization for WTA/CTA without custom spike-in
target_demoData <- normalize(target_demoData ,
                             norm_method = "neg", 
                             fromElt = "exprs",
                             toElt = "neg_norm")
# visualize the first 10 segments with each normalization method
boxplot(exprs(target_demoData)[,1:10],
        col = "#9EDAE5", main = "Raw Counts",
        log = "y", names = 1:10, xlab = "Segment",
        ylab = "Counts, Raw")
```

![](README_files/figure-gfm/unnamed-chunk-25-1.png)<!-- -->

``` r
boxplot(assayDataElement(target_demoData[,1:10], elt = "q_norm"),
        col = "#2CA02C", main = "Q3 Norm Counts",
        log = "y", names = 1:10, xlab = "Segment",
        ylab = "Counts, Q3 Normalized")
```

![](README_files/figure-gfm/unnamed-chunk-26-1.png)<!-- -->

# Unsupervised Analysis

``` r
# update defaults for umap to contain a stable random_state (seed)
custom_umap <- umap::umap.defaults
custom_umap$random_state <- 42
# run UMAP
umap_out <-
  umap(t(log2(assayDataElement(target_demoData , elt = "q_norm"))),  
       config = custom_umap)
pData(target_demoData)[, c("UMAP1", "UMAP2")] <- umap_out$layout[, c(1,2)]
ggplot(pData(target_demoData),
       aes(x = UMAP1, y = UMAP2, color = `Slide Name`, shape = Type)) +
  geom_point(size = 3) +
  theme_bw()
```

![](README_files/figure-gfm/unnamed-chunk-27-1.png)<!-- -->

``` r
# run tSNE
set.seed(42) # set the seed for tSNE as well
tsne_out <-
  Rtsne(t(log2(assayDataElement(target_demoData , elt = "q_norm"))),
        perplexity = ncol(target_demoData)*.15)
pData(target_demoData)[, c("tSNE1", "tSNE2")] <- tsne_out$Y[, c(1,2)]
ggplot(pData(target_demoData),
       aes(x = tSNE1, y = tSNE2, color = `Slide Name`, shape = Type)) +
  geom_point(size = 3) +
  theme_bw()
```

![](README_files/figure-gfm/unnamed-chunk-28-1.png)<!-- -->

``` r
# HeatMap
# create a log2 transform of the data for analysis
assayDataElement(object = target_demoData, elt = "log_q") <-
  assayDataApply(target_demoData, 2, FUN = log, base = 2, elt = "q_norm")

# create CV function
calc_CV <- function(x) {sd(x) / mean(x)}
CV_dat <- assayDataApply(target_demoData,
                         elt = "log_q", MARGIN = 1, calc_CV)
# show the highest CD genes and their CV values
sort(CV_dat, decreasing = TRUE)[1:5]
```

    ##       SAG   OPN1MW3       RHO     GNAT1    PLPPR1 
    ## 0.4751732 0.4207886 0.4169327 0.4016698 0.3947817

``` r
# SAG   OPN1MW3       RHO     GNAT1    PLPPR1 
# 0.4751732 0.4207886 0.4169327 0.4016698 0.3947817 

# Identify genes in the top 3rd of the CV values
GOI <- names(CV_dat)[CV_dat > quantile(CV_dat, 0.8)]
pheatmap(assayDataElement(target_demoData[GOI, ], elt = "log_q"),
         scale = "row", 
         show_rownames = FALSE, show_colnames = FALSE,
         border_color = NA,
         clustering_method = "average",
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         breaks = seq(-3, 3, 0.05),
         color = colorRampPalette(c("purple3", "black", "yellow2"))(120),
         annotation_col = 
           pData(target_demoData)[, c("Type", "Slide Name")])
```

![](README_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

``` r
#saveRDS(target_demoData,"~/Desktop/temp/Geomx_Dyer_new_1/data/target_demoData.rds")
```

## Differential Expression

### Between Slide Analysis

``` r
# convert test variables to factors
## Rosettes vs Undifferentiated

# pData(target_demoData)$testClass <-
#   factor(pData(target_demoData)$Type, c("Rosettes","Normal"))
# pData(target_demoData)[["slide"]] <- 
#   factor(pData(target_demoData)[["Slide Name"]])
# # run LMM:
# # formula follows conventions defined by the lme4 package
# results2 <- c()
# mixedOutmc <-
#   mixedModelDE(target_demoData,
#                elt = "log_q",
#                modelFormula = ~ testClass + (1 | slide),
#                groupVar = "testClass",
#                nCores = parallel::detectCores(),
#                multiCore = FALSE)

#saveRDS(mixedOutmc,"~/Desktop/temp/Geomx_Dyer_new_1/data/mixedoutmc_RosevsUndiff.rds")

mixedOutmc <- readRDS("~/Desktop/temp/Geomx_Dyer_new_1/data/mixedoutmc_RosevsUndiff.rds")
```

``` r
# format results as data.frame
r_test <- do.call(rbind, mixedOutmc["lsmeans", ])
tests <- rownames(r_test)
r_test <- as.data.frame(r_test)
r_test$Contrast <- tests

# use lapply in case you have multiple levels of your test factor to
# correctly associate gene name with it's row in the results table
r_test$Gene <- 
  unlist(lapply(colnames(mixedOutmc),
                rep, nrow(mixedOutmc["lsmeans", ][[1]])))
#r_test$Subset <- region
r_test$FDR <- p.adjust(r_test$`Pr(>|t|)`, method = "fdr")
head(r_test)
```

    ##                                  Estimate     Pr(>|t|)
    ## Rosettes...Undifferentiated    0.33307478 8.656887e-02
    ## Rosettes...Undifferentiated.1 -0.05470298 7.192615e-01
    ## Rosettes...Undifferentiated.2 -0.11399535 3.865389e-01
    ## Rosettes...Undifferentiated.3  0.52143051 6.741895e-05
    ## Rosettes...Undifferentiated.4 -0.17146442 2.012298e-01
    ## Rosettes...Undifferentiated.5 -0.45531810 1.487982e-02
    ##                                                  Contrast  Gene        FDR
    ## Rosettes...Undifferentiated   Rosettes - Undifferentiated   A2M 0.34075172
    ## Rosettes...Undifferentiated.1 Rosettes - Undifferentiated ACADM 0.88516159
    ## Rosettes...Undifferentiated.2 Rosettes - Undifferentiated ACADS 0.69093379
    ## Rosettes...Undifferentiated.3 Rosettes - Undifferentiated ACAT1 0.01036065
    ## Rosettes...Undifferentiated.4 Rosettes - Undifferentiated PSEN1 0.51091400
    ## Rosettes...Undifferentiated.5 Rosettes - Undifferentiated  SGCA 0.14054264

``` r
results <- r_test

# Categorize Results based on P-value & FDR for plotting
results$Color <- "NS or FC < 0.5"
results$Color[results$`Pr(>|t|)` < 0.05] <- "P < 0.05"
results$Color[results$FDR < 0.05] <- "FDR < 0.05"

results$Color[results$FDR < 0.001] <- "FDR < 0.001"
results$Color[abs(results$Estimate) < 0.5] <- "NS or FC < 0.5"
results$Color <- factor(results$Color,
                        levels = c("NS or FC < 0.5", "P < 0.05",
                                   "FDR < 0.05", "FDR < 0.001"))

# pick top genes for either side of volcano to label
# order genes for convenience:
results$invert_P <- (-log10(results$`Pr(>|t|)`)) * sign(results$Estimate)
top_g <- c()

# Get the top 15 genes with highest 'invert_P' values
top_high <- results$Gene[order(results$invert_P, decreasing = TRUE)[1:15]]

# Get the top 15 genes with lowest 'invert_P' values
top_low <- results$Gene[order(results$invert_P, decreasing = FALSE)[1:15]]

# Append to the 'top_g' vector
top_g <- c(top_g, top_high, top_low)

top_g <- unique(top_g)
```

# Graph results

``` r
ggplot(results,
       aes(x = Estimate, y = -log10(`Pr(>|t|)`),
           color = Color, label = Gene)) +
  geom_vline(xintercept = c(0.5, -0.5), lty = "dashed") +
  geom_hline(yintercept = -log10(0.05), lty = "dashed") +
  geom_point() +
  labs(x = "Enriched in  <- log2(FC) -> Enriched in ",
       y = "Significance, -log10(P)",
       color = "Significance") +
  scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                `FDR < 0.05` = "lightblue",
                                `P < 0.05` = "orange2",
                                `NS or FC < 0.5` = "gray"),
                     guide = guide_legend(override.aes = list(size = 4))) +
  scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
  geom_text_repel(data = subset(results, Gene %in% top_g & FDR < 0.05),
                  size = 4, point.padding = 0.15, color = "black",
                  min.segment.length = .1, box.padding = .2, lwd = 2,
                  max.overlaps = 50) +
  theme_bw(base_size = 16) +
  theme(legend.position = "bottom") 
```

    ## Warning in geom_text_repel(data = subset(results, Gene %in% top_g & FDR < :
    ## Ignoring unknown parameters: `linewidth`

![](README_files/figure-gfm/unnamed-chunk-34-1.png)<!-- -->

``` r
# saveRDS(r_test,"~/Desktop/temp/Geomx_Dyer_new_1/data/r_test_Rose_Undif.rds")
# write.csv(r_test,"~/Desktop/temp/Geomx_Dyer_new_1/data/r_test_Rose_Undif.csv")
```
