NOTE: This file was created later at 28.07.2026 and git-pushed. It was not present in the 09.06.26 version of the atac pipeline folder in our group folder.

According to the read_me.txt file in our group's annotaions folder:

cat /fast/AG_Bunina/annotations/hg38/readme.txt 

Output:

GRCh38 genome downloaded from bowtie2 webpage: https://bowtie-bio.sourceforge.net/bowtie2/index.shtml

Corresponding fasta annotations are in the .fna file, downloaded from NCBI: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.26_GRCh38/GRCh38_major_release_seqs_for_alignment_pipelines/ 


############################################

According to this info: 

Two separate downloads were made.

**1. Bowtie2 index** — downloaded as a pre-built package directly from the Bowtie2 website. This is the `GRCh38_noalt_as` index (the six `.bt2` files). Bowtie2 provides these pre-built for standard genomes so users don't have to build them.

**2. FASTA file** — downloaded separately from NCBI (`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna`). This is the same genome sequence that the pre-built index was built from — it's the GRCh38 no-alt analysis set, which is the NCBI/Ensembl standard reference for alignment pipelines.

The `readme.txt` confirms both sources explicitly. They correspond to the same genome — the FASTA is the source sequence, the `.bt2` files are the pre-built index of that same sequence. Having the FASTA alongside the index means one can also verify the index or rebuild it if needed in the future.
