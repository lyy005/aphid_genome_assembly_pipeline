# aphid_genome_assembly_pipeline
A pipeline for aphid genome assembly. 

## Outline: 
- [1 - Mitochondrial genome assembly and species identification](#1---mitochondrial-genome-assembly-and-species-identification)
  - [1.1 - Quality control](#11---quality-control)
  - [1.2 - Assembly of mitochondrial genomes using Illumina data with MitoZ](#12---assembly-of-mitochondrial-genomes-using-illumina-data-with-mitoz)
  - [1.3 - Assembly of mitochondrial genomes using HiFi data with MitoHiFi](#13---assembly-of-mitochondrial-genomes-using-hifi-data-with-mitohifi)
- [2 - Genome assembly](#2---genome-assembly)
  - [2.1 - Genome size estimation](#21---genome-size-estimate)
  - [2.2 - Genome assembly using hifiasm](#22---genome-assembly-using-hifiasm)
  - [2.3 - HiC scaffolding](#23---hic-scaffolding)
  - [2.4 - Manual curation](#24---manual-curation)
- [3 - Genome annotation](#3---genome-annotation)
- [4 - Annotation of rDNA arrays, telomeres, and repeats](#4---annotation-of-rdna-arrays-telomeres-and-repeats)
  - [4.1 - Ribosomal DNA arrays](#41---ribosomal-dna-arrays)
  - [4.2 - Telomeres](#42---telomeres)
  - [4.3 - Transposable elements](#43---transposable-elements)
- [5 - BUSCO assessment](#5---busco-assessment)
- [6 - Phylogeny reconstruction](#6---phylogeny-reconstruction)
  - [6.1 - Ortholog inference](#61---ortholog-inference)
  - [6.2 - Phylogenetic tree construction](#62---phylogenetic-tree-construction)
- [7 - Genome synteny analysis](#7---genome-synteny-analysis)
 
## 1 - Mitochondrial genome assembly and species identification
### 1.1 - Quality control
We first removed low-quality bases and sequencing adapters using Trimmomatic. The combined_MGI.fa file combines Illumina and MGI sequencing adapters. We used the same parameters for quality control of other sequencing libraries. 

combined_MGI.fa is available: https://github.com/lyy005/Bs_in_aphids/blob/main/step1/combined_MGI.fa

```
java -jar ~/bin/Trimmomatic-0.39/trimmomatic-0.39.jar PE -phred33 combined.1.fq.gz combined.2.fq.gz \
          pe.1.fq.gz se.1.fq.gz pe.2.fq.gz se.2.fq.gz \
          ILLUMINACLIP:combined_MGI.fa:2:30:10:8:TRUE \
          LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 -threads 10
```

### 1.2 - Assembly of mitochondrial genomes using Illumina data with MitoZ
We assembled clean paired-end reads using MitoZ version 3.6 (https://github.com/linzhi2013/MitoZ). For the aphid mitochondrial genomes, we used the invertebrate mitochondrial genetic code (“--clade Arthropoda --requiring_taxa Arthropoda” and metaSPAdes (“--assembler spades”). 

```
singularity run ~/bin/MitoZ_v3.6.sif mitoz all --fq1 pe.1.fq.gz --fq2 pe.2.fq.gz \
            --outprefix mitoz --thread_number 96 --workdir ./ --clade Arthropoda \
            --requiring_taxa Arthropoda --assembler spades --memory 1400
```

### 1.3 - Assembly of mitochondrial genomes using HiFi data with MitoHiFi
We assembled the mitochondrial genome using MitoHiFi version 3.2.1 (https://github.com/marcelauliano/MitoHiFi). We used the NCBI RefSeq mitochondrial genome as the reference: 

The reference mitochondrial genome (ref.fa) and annotation (ref.gb) were downloaded from NCBI: 

- NC_053819.1 for *Aphis spiraecola* (y1)

```
singularity exec ~/bin/mitohifi_v3.2.1.sif mitohifi.py -r ccs.filt.fastq.gz -f ref.fa -g ref.gb -t 20 -o 5
```

The COX1 genes from both MitoZ and MitoHiFi were extracted based on their annotations and were used to identify the species using the Barcode of Life Data Systems (http://www.boldsystems.org/) or NCBI BLASTN (https://blast.ncbi.nlm.nih.gov/Blast.cgi). 

## 2 - Genome assembly
### 2.1 - Genome size estimate
We estimated the genome size using HiFi data. 

We first converted PacBio BAM files to FASTQ files using pbtk version 3.1.1 (https://github.com/pacificbiosciences/pbtk).
```
bam2fastq -o ccs hifi.bam
```

Then we removed low-quality reads and sequencing adapters using HiFiAdapterFilt 3rd release (https://github.com/sheinasim-USDA/HiFiAdapterFilt) and fastlong version 0.7.1 (https://github.com/OpenGene/fastpLong).

```
bash ~/bin/HiFiAdapterFilt/pbadapterfilt.sh -p ccs -t 10
fastplong -i ccs.fastq.gz -o ccs.fastp.fastq.gz --thread 20
```

We counted k-mer frequencies using Jellyfish version 2.3.0 (https://github.com/gmarcais/Jellyfish). 
```
jellyfish count -C -m 21 -s 100G -t 45 <(zcat ccs.filt.fastq.gz) -o reads_ccs.jf
jellyfish histo -t 45 reads_ccs.jf > reads_ccs.histo
```
We visualized the resulting frequency table using GenomeScope version2 (http://genomescope.org/genomescope2.0/). 

### 2.2 - Genome assembly using hifiasm
We first assembled the genomes with both HiFi and HiC data using hifiasm version 0.25.0 (https://github.com/chhylp123/hifiasm). 
```
hifiasm -o ccs --dual-scaf --primary -t 96 --h1 HiC_R1.fq.gz --h2 HiC_R2.fq.gz ccs.filt.fastq.gz

# to convert the .gfa file to the fasta file
awk '/^S/{print ">"$2;print $3}' ccs.hic.p_ctg.gfa > ccs.hic.p_ctg.fa
```

For *Aphis spiraecola* (y1) the primary assembly was used to remove potential heterozygous regions in the assembly with purge_dups version 1.2.6 (https://github.com/dfguan/purge_dups/issues). 
```
# Step 1 - estimate the sequencing depth of scaffolds. We only used hifi reads as they are from different individuals than the Illumina reads
~/bin/minimap2-2.28_x64-linux/minimap2 -x map-hifi -t 10 ccs.hic.p_ctg.fa ccs.filt.fastq.gz | gzip -c - > ccs.paf.gz
pbcstat ccs.paf.gz 
calcuts PB.stat > cutoffs 2>calcults.log

# plot the depth histogram
python3 ~/bin/purge_dups/purge_dups_v1.2.6/scripts/hist_plot.py -c cutoffs_m60 PB.stat PB_m60.png

# Step 2 - split and align the contigs to search to heterozygous regions
split_fa ccs.hic.p_ctg.fa > ccs.hic.p_ctg.fa.split
~/bin/minimap2-2.28_x64-linux/minimap2 -xasm5 -DP ccs.hic.p_ctg.fa.split ccs.hic.p_ctg.fa.split | gzip -c - > ccs.hic.p_ctg.fa.split.self.paf.gz

# Step 3 - purge haplotigs and overlaps
# manual setting l m u based on the depth plot in Step 1
calcuts -l 7 -m 70 -u 135 PB.stat > m70_cutoffs 2> m70_calcults.log
purge_dups -2 -T m70_cutoffs -c PB.base.cov ccs.hic.p_ctg.fa.split.self.paf.gz > m70_dups.bed 2> m70_purge_dups.log
get_seqs -e m70_dups.bed ccs.hic.p_ctg.fa -p m70_step3

```
The output m70_step3.purged.fa is used for HiC scaffolding

### 2.3 - HiC scaffolding
To further assemble scaffolds to chromosome-level, we aligned HiC reads to the draft genome assembly. We used the Arima Genomics mapping pipeline (https://github.com/ArimaGenomics/mapping_pipeline) and YaHS version 1.2.2 (https://github.com/c-zhou/yahs).

The output file from last step ("m70_step3.purged.fa") is renamed as draft.fa for the downstream analysis.

```
# Step 0: Index reference
~/bin/bwa/bwa_v0.7.17/bwa-0.7.17/bwa index -a bwtsw -p draft.fa draft.fa

# Step 1.A: FASTQ to BAM (forward HiC reads)
~/bin/bwa/bwa_v0.7.17/bwa-0.7.17/bwa mem -t 4 draft.fa hic_R1.fastq.gz | samtools view -@ 4 -Sb - > hic_R1.bam

# Step 1.B: FASTQ to BAM (reverse HiC reads)
~/bin/bwa/bwa_v0.7.17/bwa-0.7.17/bwa mem -t 4 draft.fa hic_R2.fastq.gz | samtools view -@ 40 -Sb - > hic_R2.bam

# Step 2.A: Filter 5' end (forward HiC reads)
samtools view -h hic_R1.bam | perl ~/Arima_mapping_pipeline/filter_five_end.pl | samtools view -Sb - > hic_R1.filter.bam

# Step 2.B: Filter 5' end (2nd)
samtools view -h hic_R2.bam | perl ~/Arima_mapping_pipeline/filter_five_end.pl | samtools view -Sb - > hic_R2.filter.bam

# Step 3A: Pair reads & mapping quality filter
perl ~/Arima_mapping_pipeline/two_read_bam_combiner.pl hic_R1.filter.bam hic_R2.filter.bam samtools 10 | samtools view -bS -t draft.fa.fai - |samtools sort -@ 40 -o hic.combined.bam -

# Step 3B: Add read group
java -Xmx4G -Djava.io.tmpdir=temp/ -jar ~/bin/picard/picard_v2.27.3/picard.jar AddOrReplaceReadGroups INPUT=hic.combined.bam OUTPUT=hic.combined.readgroup.bam ID="hic" LB="hic" SM=aphids PL=ILLUMINA PU=none

# Step 4: Mark duplicates
java -Xmx30G -XX:-UseGCOverheadLimit -Djava.io.tmpdir=temp/ -jar ~/bin/picard/picard_v2.27.3/picard.jar MarkDuplicates INPUT=hic.combined.readgroup.bam OUTPUT=hic.combined.readgroup.dereplicate.bam METRICS_FILE=metrics.hic.combined.readgroup.dereplicate.txt TMP_DIR=temp/ ASSUME_SORTED=TRUE VALIDATION_STRINGENCY=LENIENT REMOVE_DUPLICATES=TRUE

samtools index hic.combined.readgroup.dereplicate.bam

perl ~/Arima_mapping_pipeline/get_stats.pl hic.combined.readgroup.dereplicate.bam > hic.combined.readgroup.dereplicate.bam.stats

# scaffolding
samtools faidx draft.fa
~/bin/yahs/yahs_v1.2.2/yahs --no-contig-ec -e GATC draft.fa hic.combined.readgroup.dereplicate.bam
```

### 2.4 - Manual curation
To confirm the connections suggested by YaHS, we manually visualized and curated scaffolds using CurationPretext version 1.6.1 (https://github.com/sanger-tol/curationpretext) and PretextView version 1.0.3 (https://github.com/sanger-tol/PretextView).

We first converted HiC (.fastq.gz files) to (.cram files) using SAMtools and HiFi (.fastq.gz files) to (.fasta.gz files). Then we ran the CurationPretext pipeline on the same genome used as the input for YaHS (draft.fa).

```
samtools import -@10 -r ID:aphid -r CN:aphid -r PU:hic -r SM:sample6 hic_R1.fastq.gz hic_R2.fastq.gz -o hic.cram
samtools index hic.cram

conda activate seqkit_v2.2.0
seqkit fq2fa hifi.filt.fastq.gz -o hifi.fasta.gz --threads 10
```

Then we made a parameter file (params.yaml):

```
input: "~/PretextView_hifiasm/draft.fa"
outdir: "./output/"
teloseq: "TTAGG"
sample: "y1"
reads: ["~/PretextView_hifiasm/pacbio/hifi.fasta.gz"]
read_type: "hifi"
cram: ["~/PretextView_hifiasm/hic/hic.cram"]
```

We ran the CurationPretext pipeline:

```
nextflow run ~/bin/curationpretext/v1.6.1 -profile singularity -params-file params.yaml
```

## 3 - Genome annotation
To annotate the protein-coding genes, we followed the annotation pipeline of BRAKER version 3.0.8 (https://github.com/Gaius-Augustus/BRAKER). We first soft-masked the genome using tantan version 51 (https://gitlab.com/mcfrith/tantan). Then we aligned RNA-seq data to the genome using HISAT2 version 2.2.1 (https://daehwankimlab.github.io/hisat2/). The RNA-seq data were filtered the same way as in 1.1.1 (#11---quality-control). Then we used BRAKER to annotate the genome based on both RNA-seq evidence and protein evidence from related aphid species (proteins_NCBI_GCF_aphids_v20210211_noStopCodon.fasta file is available here: https://doi.org/10.5281/zenodo.24554681).

```
tantan genome.fa -f 0 > genome.masked.fa

hisat2-build genome.masked.fa genome.masked.fa
hisat2 -x genome.masked.fa -1 pe.1.fq.gz -2 pe.2.fq.gz -U se.1.fq.gz,se.2.fq.gz -S combined.sam --phred33 -t --threads 20

singularity exec ~/bin/braker/BRAKER-3/braker3.sif braker.pl --genome=genome.masked.fa \
	--bam=combined.sorted.bam \
	--prot_seq=proteins_NCBI_GCF_aphids_v20210211_noStopCodon.fasta \
	--softmasking \
	--threads 20 \
	--workingdir=braker3_output \
	--species example \
	--gff3 \
	--busco_lineage=hemiptera_odb10
```

## 4 - Annotation of rDNA arrays, telomeres, and repeats
### 4.1 - Ribosomal DNA arrays
Aphid ribosomal DNA arrays are located on the X chromosome (Blackman and Spence 1996). To locate the rDNA arrays in aphids with multiple Xs, we annotated the rDNAs using barrnap (https://github.com/tseemann/barrnap).

```
conda activate barrnap
barrnap --quiet genome.fa --kingdom euk
```

### 4.2 - Telomeres
To assess the completeness of assembled chromosomes, we annotated telomeric sequences using seqtk version 1.4 (https://github.com/lh3/seqtk).

seqtk searches for telomeres at the very end of each scaffold:
```
# search for telomeres at ends of each scaffold
conda activate seqtk_v1.4-r122
seqtk telo -m CCTAA genome.fa > genome.fa.telo

# calculate the length of the assembly
perl ./step4/length_distribution_V1.5.pl genome.fa

# summarize the location of telomeres to a table
perl ./step4/summarize_telomere.v0.92.pl genome.fa.telo genome.fa.length genome.fa.telo.summary
```

### 4.3 - Transposable elements
To understand the distribution of transposable elements, we annotated transposable elements using Earl Grey version 6.3.0 (https://github.com/TobyBaril/EarlGrey). 

```
earlGrey -g aSpira.fa -s aSpira -r arthropoda -o output -t 20 -c yes -e yes -d yes
```

## 5 - BUSCO assessment
To evaluate the completeness of the genomes, we searched for the Benchmarking Universal Single-Copy Orthologs (BUSCOs) of hemipterans (https://busco.ezlab.org/frames/art). 

```
conda activate busco_v5.4.2
busco -i genome.fa -o genome_hemiptera -m genome -l hemiptera_odb10 -c 10 -f
```

## 6 - Phylogeny reconstruction
### 6.1 - Ortholog inference
To understand the phylogenetic relationships of the sequenced species, we reconstructed the phylogeny using our species and other published aphid genomes.

We first selected the longest isoform of each gene, then used OrthoFinder version 3.1.0 to identify orthologous groups. 

```
orthofinder -f ./ -t 40 -a 5
```
### 6.2 - Phylogenetic tree construction
We used MAFFT version 7.526 with the L-INS-i algorithm to align amino acid sequences and Gblocks version 0.91b (https://molevol-ibe.csic.es/Gblocks.html) to remove poorly aligned regions. Lastly, we concatenated the resulting alignments and constructed phylogenetic trees using IQ-Tree version 3.0.1 (https://github.com/iqtree/iqtree3).

```
mafft-linsi gene.fa 1> gene.fa.align 2> gene.fa.align.log
Gblocks gene.fa.align -t=p -b4=10 -b5=n -e=-gb
perl gblock_convert.pl gene.fa.align-gb > gene.GBlocks.fas

# iqtree. Note that change "OUTGROUPS" to the actual species names
iqtree3 -s Orthogroups.GeneCount.tsv.0.80.concate.fasta -B 1000 -T 10 -o OUTGROUPS -redo
```

## 7 - Genome synteny analysis
To investigate the chromosomal rearrangements, we used MCScanX version 1.0.0 to calculate the synteny between two genomes. We used SynVisio (https://synvisio.github.io/) to visualize the synteny. 

```
# step 0 - McScanX
## extract the 1-to-1 orthologs
perl ./step7/step0.pick_single_copy_genes.v20250915.pl Orthogroups.tsv sp1 sp2 combined.homology
# make gff file
cat sp1.gff sp2.gff > combined.gff
# run MCScanX
~/bin/MCScanX/MCScanX_h combined
```
















