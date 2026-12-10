# aphid_genome_assembly_pipeline
A pipeline for aphid genome assemblies

## Outline: 
- [1 - Mitochondrial genome assembly and species identification](#1---mitochondrial-genome-assembly-and-species-identification)
  - [1.1 - Quality control](#11---quality-control)
 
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
We assembled clean pair-end reads using MitoZ version 3.6 (https://github.com/linzhi2013/MitoZ). For the aphid mitochondrial genomes, we used the invertebrate mitochondrial genetic code (“--clade Arthropoda --requiring_taxa Arthropoda” and metaSPAdes (“--assembler spades”). 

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








