![alt text](https://github.com/xinyi15/RNA-seq-Data-Analysis-Work-Flows/blob/master/figures/rna_workflow.png)

The picture above is the RNA seq work flow. This wiki page is focus on DE analysis and generating plots.
## a. Connect to Longleaf 
1. Change your current directory to Your /pine directory and create the output folder.
```
cd /pine/scr/<o>/<n>/<onyen> (the “o/n/” are the first two letters of your ONYEN)
mkdir <Output>
```
## b. Start an interactive R studio
1.Type the following code in the command-line.
```bash
module add r/3.5.0
module add rstudio
srun --mem=200g -t 5:00:00 -p interact -N 1 -n 1 --x11=first rstudio
```
2. Create a R file and install the following packages 

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("Rsubread")
BiocManager::install("org.Mm.eg.db")
BiocManager::install("DESeq2")
BiocManager::install("NMF")

library(Rsubread)
library(org.Mm.eg.db)
library ( DESeq2 )
library ( NMF)
```
## c. Convert RNA-seq reads into counts

After letting our reads aligned to the genome, the next step is to count how many reads have mapped to each gene. 
1. Save the path of each bam file into a vector
```r
all_bam_file <-list.files(path = <Path of folder>) #eg: "C:/Users/Dropbox/"
all_bam_file= sapply(all_bam_file,function(x)  {paste0(<Path of folder>,x)})  #eg: "C:/Users/Dropbox/"
```
2. Check proporation of mapping
```r
## this step takes a lot of time
propmapped(all_bam_file)
```
3.  We use Featurecounts to report the "raw" counts of reads that map to a single location (uniquely mapping). Essentially, total read count associated with a gene (meta-feature) = the sum of reads associated with each of the exons (feature) that "belong" to that gene. Please click [here](https://github.com/hbctraining/Intro-to-rnaseq-hpc-O2/blob/master/lessons/05_counting_reads.md) to see more details. 

```r
## counts read from all .bam files, which are all using mm10 annotation (same as the reference genome when alignment)

fc_mm10 <- featureCounts(all_bam_file, annot.inbuilt="mm10", isPairedEnd=FALSE) #you can change it to other reference gemone

save(fc_mm10,file=<Path of file>)#eg:"C:/Users/Dropbox/read_count_mm10.RData"
```
4. Output
 The read count table(fc_mm10$counts) should look like this:
![alt text](https://github.com/xinyi15/RNA-seq-Data-Analysis-Work-Flows/blob/master/figures/read_count.png)

 Each row is a geneId and each column is a sample.
## d. Convert geneId into geneName

```r
data=fc_mm10$counts
a=mapIds(org.Mm.eg.db, rownames(data), keytype="ENTREZID", column="SYMBOL", multiVals = "first")
rownames(data)=a
```

## e. Use sample names as column names
```r
my_counts<-data
#### eg: examples of sample names

#RNA-seq of WT Tconv replicate 1
#RNA-seq of WT Tconv replicate 2

#RNA-seq of Cd4CreSatb1CKO peripheral Treg replicate 1
#RNA-seq of Cd4CreSatb1CKO peripheral Treg replicate 2

#RNA-seq of WT peripheral Treg replicate 1
#RNA-seq of WT peripheral Treg replicate 2

#RNA-seq of Cd4CreSatb1CKO tTreg precursor and tTreg replicate 1
#RNA-seq of Cd4CreSatb1CKO tTreg precursor and tTreg replicate 2

#RNA-seq of WT tTreg precursor and tTreg replicate 1
#RNA-seq of WT tTreg precursor and tTreg replicate 2

####

my_counts[is.na(my_counts)] <- 0

colnames(my_counts) <-  c( paste0("WT_Tconv", 1:2), paste0("Cd4CreSatb1CKO_peripheral_Treg", 1:2), 
paste0("WT_peripheral_Treg", 1:2),  paste0("  Cd4CreSatb1CKO_tTreg_precursor_and_tTreg", 1:2),
paste0(" WT_tTreg_precursor_and_tTreg", 1:2))

sample_names <- colnames(data)[1:10]  ## make a copy of colomn names before renaming them 


sample_info <- data.frame ( condition =sapply(colnames(my_counts),function(x) substr(x,1,(nchar(x)-1))),
                            row.names = colnames( my_counts) )
```

The sample_info table should look like this:
![alt text](https://github.com/xinyi15/RNA-seq-Data-Analysis-Work-Flows/blob/master/figures/sample_info.png)
Each row is the sample name and the column is condition.

## f. Using DESeq2 for DE analysis 

We are interested in for each gene, whether the differences in expression (counts) between groups is significant given the amount of variation observed within groups (replicates). 

1. Create a DESeqDataSet object
```r
rownames(my_counts)=NULL
 #3.1 generate the DESeqDataSet: with Batch effect added 
DESeq.ds <- DESeqDataSetFromMatrix ( countData = my_counts,
                                     colData = sample_info ,
                                     design = ~condition)
a=a[rowSums( counts(DESeq.ds) ) > 0]
DESeq.ds <- DESeq.ds[ rowSums( counts(DESeq.ds) ) > 0, ]
```
2. Calculate the size factor/Dispersions/tests and add it to the data set

* sizeFactors: Using median-ratio method to estimate scale factors for each sample using stably expressed genes (genes with no zeros). For each sample, the scale factor is equal to the median of each gene's ratio to it's geometric mean. The geometric mean for each gene is calculated over all samples. This can be used to effectively normalize bulk RNA-seq data.
* Dispersion is the the variability between replicates. If you estimate dispersion = 0.19, then sqrt(dispersion) = BCV = 0.44. This means that the expression values vary up and down by 44% between replicates.
* Wald Test For The GLM Coefficients: To test the significance of coefficients in a Negative Binomial GLM, first we need to calculated sizeFactors (or normalizationFactors) and dispersion estimates. 
* DESeq: Differential Expression Analysis Based On The Negative Binomial (A.K.A. Gamma-Poisson) Distribution. After the DESeq function returns a DESeqDataSet object, results tables (log2 fold changes and p-values) can be generated using the results function.
```r
DESeq.ds <- estimateSizeFactors(DESeq.ds)
DESeq.ds <- estimateDispersions(DESeq.ds)
DESeq.ds <- nbinomWaldTest(DESeq.ds)
# sizeFactors(DESeq.ds)
## 3.5 deseq DE analysis restuls: DESeq.ds   
DESeq.ds <- DESeq(DESeq.ds)
```
## g. Normalized data for down-stream plots 
To generate a heatmap of RNA-seq results, we need a table of normalized counts.
1. Generate Normalized/Not Normalized counts
```r
counts.sf_normalized <- counts(DESeq.ds , normalized = TRUE ) 
counts_not_normal <- counts(DESeq.ds)
names(a)=NULL
rownames(counts.sf_normalized )=a
rownames(counts_not_normal )=a
````
2. Obtain Log tansformed values
```r  
# transform size - factor normalized read counts to log2 scale using a pseudocount of 1
log.norm.counts <- log2( counts.sf_normalized + 1) 
log.not.norm.counts <- log2(counts_not_normal + 1)
```
3. Obtain regularized log - transformed values
```r
##  Note: blind = FALSE (use design information) / TRUE (do not use design information) ... 
DESeq.rlog <- rlog (DESeq.ds , blind = FALSE )  ## this step takes a while ... 
rlog.norm.counts <- assay (DESeq.rlog )
rownames(rlog.norm.counts )=a
```

## h. Heatmap
Heatmap is useful to for visualizing the expression of genes across the samples.
```
#plot2
 hm.mat_sig.gene <- subset(rlog.norm.counts, rownames(rlog.norm.counts) %in% <gene names>) 
#eg: c('Kdm6b','Kdm5b','Satb1','Tet1','Hdac2','Skp1a','Tdrkh','Cdk1','Aurka','Aurkb','Hmgb3','Ezh2','Uhrf1')
pdf("<Plot name>.pdf")
par(mar=c(1,1,1,1))
#Input the number of genes
aheatmap (hm.mat_sig.gene[,1:<numOfgenes>],
          Rowv = TRUE , Colv = T,
          distfun = "euclidean", hclustfun = "average",
          scale = "row") 
dev.off()
```
## d. Others
References: 
1. Longleaf: https://its.unc.edu/research-computing/longleaf-cluster/
2. read count: https://github.com/hbctraining/Intro-to-rnaseq-hpc-O2/blob/master/lessons/05_counting_reads.md
3. DE analysis: https://github.com/hbctraining/Intro-to-rnaseq-hpc-O2/blob/master/lessons/DE_analysis.md

Additional Code:
1. ReadCount + Heatmap R file: https://github.com/xinyi15/RNA-seq-Data-Analysis-Work-Flows/blob/master/scr/RNA_seq_pipeline_2(heatmap).Rmd