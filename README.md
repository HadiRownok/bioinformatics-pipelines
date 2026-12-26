# Bioinformatics pipelines

Bash pipelines by **Md. Al Hadi Islam** — Department of Microbiology, Jashore University of
Science and Technology. MIT licensed.

## Whole-genome sequencing

| Script | What it does |
|---|---|
| `WGS_QC_Trimmomatic_v1.sh` | FASTQ inspection → FastQC → Trimmomatic → FastQC → SeqKit stats → MultiQC |
| `WGS_Bowtie2_Consensus_v1.sh` | Reference indexing → Bowtie2 → SAMtools → BCFtools → low-coverage masking → consensus FASTA |

```bash
conda activate wgs_qc
./WGS_QC_Trimmomatic_v1.sh *.fastq.gz

conda activate wgs_consensus
./WGS_Bowtie2_Consensus_v1.sh *.fastq.gz          # uses the trimmed reads automatically
./WGS_Bowtie2_Consensus_v1.sh -r my_ref.fasta *.fastq.gz
```

Both are built on a training protocol by Ali Ahsan Setu; the automation, FASTQ inspection and QC
reporting, masking and consensus logic, and the per-sample summary are my own.

## Functional metagenomics

| Script | What it does |
|---|---|
| `PGP_function.sh` | Plant-growth-promoting genes from HUMAnN KO tables, which genus carries them, plus NCBI SRA submission files |
| `Endophyte_traits.sh` | Colonization, survival and biosafety genes, and the genus carrying each |

```bash
conda activate functional
./PGP_function.sh ./RES/ 40 --reads ./Clean_Reads
./Endophyte_traits.sh ./RES/ 40
```

Both report **gene potential, not activity**. With one sample per tissue the results are descriptive.

---
hadirownok.github.io · hadirownok@gmail.com
