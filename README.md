# RNA-with-UMIs
RNA with UMIs from preprocess to gene count and peak calling

## Before preprocessing
#### 1. Generate Genome Index (might already exist, check folder with name '_index')
*Package used: STAR*
**(Required) Download genome(.fa) and annotation(.gtf) from [ncbi genome dataset](https://www.ncbi.nlm.nih.gov/datasets/genome/)**

*Indexing allows the aligner to quickly locate potential matches.*

**Input**: genome annotatioin(.gtf), Reference genome(.fa)

**Output**: index files

- **--runThreadN** `<NumberOfThreads>`  
  Number of CPU threads to use (set to available cores).

- **--runMode** `genomeGenerate`  
  Tells STAR to build genome indices.

- **--genomeDir** `/path/to/genomeDir`  
  Directory (must exist) where indices will be stored. Needs ≥100 GB free for mammalian genomes.

- **--genomeFastaFiles** `/path/to/genome1.fa [/path/to/genome2.fa ...]`  
  One or more reference FASTA files (chromosomes can be split across files).

- **--sjdbGTFfile** `/path/to/annotations.gtf`  
  (Optional) GTF containing exon/junction annotations. Improves splice‐aware mapping.

- **--sjdbOverhang** `<ReadLength − 1>`  
  Length of genomic sequence around each splice junction. Ideally set to ReadLength−1 (e.g. 99 for 100 bp reads).

> **Notes:**  
> - Create (`mkdir`) and clear `genomeDir` before running.  
> - STAR stores indices in binary format—avoid manual editing.  

Example script

```bash
conda activate fastp
STAR --runThreadN 6 \
--runMode genomeGenerate \
--genomeDir INDEX_DIR \
--genomeFastaFiles GENOME_DIR/genome.fa \
--sjdbGTFfile GENOME_DIR/genome.gtf \
--sjdbOverhang 99
```

## Preprocessing:
### 1. rRNA removal
Package used: [RiboDetector](https://github.com/hzi-bifo/RiboDetector)

**Input**: RNA sample transctiptome(fastq.gz)

**Output**: no rRNA transcriptome(.fa)
For pair-ended data
```bash
DATADIR="$1"
OUTDIR="${2:-}"
conda activate ribodetector

for r1_file in "$DATADIR"/*_R1.nonrrna.fa; do
  # Skip if no R1 files found
  [ ! -f "$r1_file" ] && continue
  
  # Generate R2 filename by replacing R1 with R2
  r2_file="${r1_file/_R1./_R2.}"
  
  # Check if corresponding R2 file exists
  if [ ! -f "$r2_file" ]; then
    echo "Warning: No corresponding R2 file found for $r1_file" >&2
    continue
  fi

  echo "DEBUG: Looking for R1: $r1_file"
  echo "DEBUG: Expected R2: $r2_file" 
  echo "DEBUG: R2 exists: $([ -f "$r2_file" ] && echo "YES" || echo "NO")"
  
  # Extract base name for output
  base=$(basename "$r1_file" _R1.nonrrna.fa)
  
  # build output paths (adjust according to your next processing step)
  out_r1="$OUTDIR/${base}_R1.processed.fa"
  out_r2="$OUTDIR/${base}_R2.processed.fa"
  logf="$OUTDIR/logs/${base}.log.txt"

  echo "Processing: $base"
  echo " → R1 output: $out_r1"
  echo " → R2 output: $out_r2"
  echo " → LOG out:   $logf"
  echo "--------------------------------------"

  ribodetector_cpu -t 20 \ # Parallel run
               -l 100 \ # Sequencing read length (mean length)
               -i "$r1_file" "$r2_file" \ # input: read1 and read2
               -e rrna \ # only high confident rRNAs are classified as rRNA and the rest output as non-rRNAs
               -o "$out_r1" "$out_r2" \ # output r1 and r2
               --log "$logf" # Log file name
done
```

### 2. Adapter trimming (and UMI extraction)
Package used: [fastp](https://github.com/OpenGene/fastp)

**Input**: rRNA-removed transcriptome(.fa)

**Output**: cleaned RNA transcriptome(.fastq.gz)
For Pair-ended data
```bash
conda activate fastp
input_dir="xxx"
out_root="xxx"
qc_dir="$out_root/qcFiles"

for r1_file in "$input_dir"/*_R1.nonrrna.fa; do
  [[ ! -f "$r1_file" ]] && continue
  r2_file="${r1_file/_R1.nonrrna.fa/_R2.nonrrna.fa}"
  [[ ! -f "$r2_file" ]] && { echo "Warning: No R2 for $r1_file"; continue; }
  # Extract sample name
  base=$(basename "$r1_file" .nonrrna.fa)
  sample_name="${base%_R1}"
  echo "Processing: $sample_name"

fastp \
    -i "$r1_file" \ # input read1
    -I "$r2_file" \ # input read2
    -o "$out_root/${sample_name}_R1.trimmed.fastq.gz" \ # output read1
    -O "$out_root/${sample_name}_R2.trimmed.fastq.gz" \ # output read2
    --thread 16 \ # Parallel run
    -g \ # trim polyG tail
    -j "$qc_dir/${sample_name}.json" \ # the json format report file name (string [=fastp.json])
    -h "$qc_dir/${sample_name}.html" \ # the html format report file name (string [=fastp.json])
    --U \ # optional step: enable unique molecular identifier (UMI) preprocessing
    --umi_loc=read1 \ # specify the location of UMI, can be (index1/index2/read1/read2/per_index/per_read, default is none (string [=])
    --umi_len=8 \ # if the UMI is in read1/read2, its length should be provided (int [=0])
    --failed_out "$qc_dir/${sample_name}.failed.fastq.gz" # specify the file to store reads that cannot pass the filters. (string [=])
done
```
> **Notes:**
> Follow prompted instruction to type in the *absolute* directory




## Genome Align: 
### STAR Align
[STAR](https://github.com/alexdobin/STAR): Spliced Transcripts Alignment to a Reference

**Input**: cleaned RNA transcriptome(.fastq.gz)

**Output**: aligned bam file(.bam)

For Pair-ended data
```bash
DATADIR="$1"
OUTDIR="$(realpath -m "${2:-star_output}")"
INDEX_DIR="$3"

for r1_file in "$DATADIR"/*_R1.trimmed.fastq.gz; do
    # Skip if no R1 files found
    [ ! -f "$r1_file" ] && continue
    
    # Generate R2 filename by replacing R1 with R2
    r2_file="${r1_file/_R1.trimmed/_R2.trimmed}"
    
    # Check if corresponding R2 file exists
    if [ ! -f "$r2_file" ]; then
        echo "Warning: No corresponding R2 file found for $r1_file" >&2
        continue
    fi
    
    echo "DEBUG: Looking for R1: $r1_file"
    echo "DEBUG: Expected R2: $r2_file" 
    echo "DEBUG: R2 exists: $([ -f "$r2_file" ] && echo "YES" || echo "NO")"
    
    # Extract base name for output (remove path and R1 suffix)
    base=$(basename "$r1_file" _R1.trimmed.fastq.gz)
    
    echo "Processing paired files:"
    echo "  R1: $(basename "$r1_file")"
    echo "  R2: $(basename "$r2_file")"
    echo "  Output prefix: ${base}_"

STAR --runThreadN 10 \ # Parallel run
        --genomeDir "$INDEX_DIR" \ # Specify genome index directory
        --readFilesIn "$r1_file" "$r2_file" \ # input read1 and read2
        --outFileNamePrefix "$OUTDIR/${base}_" \ # output, with base name prefix
        --outSAMtype BAM SortedByCoordinate \ # output file type, usually bam
        --readFilesCommand zcat # if input format is compressed, use zcat
    echo "✓ Completed processing $base"
    echo ""
done
```

## Counting reads:
### htseq-count
[htseq-count](https://htseq.readthedocs.io/en/release_0.11.1/count.html)

**Input**: aligned bam file(.bam)

**Output**: count file(.txt)

```bash
htseq-count -f bam -r pos -s no -i gene_id "$bam_file" "$gtf_file" > "${output_dir}/${sample}_counts.txt"
```

# Trinity de novo assembly
[Trinity](https://github.com/trinityrnaseq/trinityrnaseq/wiki) assembles transcript sequences from Illumina RNA-Seq data.

> **Important: When running programs that takes longer, use [screen](https://www.geeksforgeeks.org/linux-unix/screen-command-in-linux-with-examples/) for better background workflow control, simply start a screeen session by ```screen -S program_name_date```**
> 
> **After you make sure that your program is running correctly, you can exist out a screen session by ctrl+a then d; to reconnect to your previous screen session, use ```screen -ls``` to list screen session ID, and ```screen -X ID``` to reconnect**

**Input**: transcript(.fastq/.fq)

**Output**: transcriptome(.bam)

> Before running Trinity, make sure everything is preprocessed and cleanred.
> 
> Trinity conda environment can be activated using ```conda activate trinity```
>
> To use mutltiple input files, easiest way is to write them altogether, seperate by commas, not spaces. See example below:
>
> You can use fastq file that is gunzipped

```bash
Trinity \
  --seqType fq \
  --max_memory 200G \
  --CPU 16 \
  --left /folder/A_read1.fastq,/folder/B_read1.fastq,/folder/C_read1.fastq \
  --right /folder/A_read2.fastq,/folder/B_read2.fastq,/folder/C_read2.fastq \
  --output [path/to/output/folder]
```



