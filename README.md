# nf-pca

Nextflow DSL2 pipeline with two mutually exclusive input routes:

- BAM/CRAM list -> CRAM-to-BAM conversion as needed -> ANGSD Beagle genotype likelihoods -> PCAngsd covariance -> PCA plot.
- VCF/VCF.gz -> filtered PLINK 2 PGEN/PVAR/PSAM -> optional LD pruning -> PLINK 2 PCA -> PCA plot.

PLINK 2 is used (the current supported release; there is no PLINK 3 release).
Each process has its own file under `modules/` and its own container selector
in `conf/containers.config`. Replace **all placeholder container URLs** there
with Seqera-built images; required packages are listed in that file. Requires
Nextflow >=25.10 and a container runtime. `-profile local` disables containers
and requires the same tools on PATH. The default runtime is Singularity;
`-profile docker` and `-profile apptainer` are also available.

The PCAngsd image must contain both `pcangsd` and the `gzip` executable:
PCAngsd uses `gzip` to read the compressed Beagle file. If it is missing,
build a Seqera image with both packages and update the `PCANGSD` container URI
in `conf/containers.config`, then rerun the same command with `-resume`.

## Input and execution

```bash
nextflow run main.nf --bamfiles bams.txt --popfile populations.tsv --outdir results
nextflow run main.nf --bamfiles mixed_bams_crams.txt --reference reference.fa --outdir results
nextflow run main.nf --bamfiles bams.txt --reference reference.fa --genome selected.genome.txt --chunk_size 10000000
nextflow run main.nf --vcf cohort.vcf.gz --outdir results -profile apptainer
```

`--bamfiles` is a **text file**, with one BAM or CRAM path per line, or explicit
`sample<TAB>bam` pairs (optional `sample<TAB>bam` header):

```text
sample_a	bams/a.bam
sample_b	bams/b.bam
sample_c	bams/c.cram
```

Relative BAM/CRAM paths are resolved relative to the list file, not the launch
directory. The read-group sample rules below apply to both BAMs and CRAMs.
Sample IDs always come from BAM read-group `@RG` `SM` tags. Every
read group in a BAM must contain an `SM` tag, and all read groups in that BAM
must have the same sample ID. IDs must be unique across BAMs and whitespace-free.
If the optional sample column is present, it must match the BAM's `SM` value.
BAMs must be coordinate sorted and mapped to the same reference.
Existing sibling `.bam.bai` or `.bai` indexes are reused. Missing indexes are
created with samtools inside ANGSD, the first process that needs them.
Indexing is task-local (per chunk when chunking is enabled), without modifying
the source BAM directory. All BAMs are staged for header inspection;
only selected BAMs and available indexes are staged for ANGSD. The `ANGSD`
container must include **samtools**. The `PREPARE_SAMPLES`
container must include **samtools**, in addition to Python and bcftools.

For CRAM input, provide the matching reference FASTA with `--reference`. Existing
samtools FASTA indexes (`<reference>.fai`, plus `.gzi` for BGZF-compressed FASTA)
are reused; missing indexes are created in the work directory, without modifying
the source reference. Only selected
CRAM samples are converted and indexed with samtools before ANGSD; existing
BAMs pass through unchanged. CRAM indexes are not required. Mixed BAM/CRAM
lists preserve the original sample order, regardless of conversion completion
order. Converted BAMs remain in the Nextflow work directory for reuse with
`-resume`.

For BAM/CRAM analysis, optional `--genome` supplies a two-column,
tab-delimited **scaffold name and length in bp** file (no header). Only these
scaffolds are analyzed. Blank lines and `#` comments are ignored; names must be
unique and cannot contain `:`. If a reference is also supplied, scaffold names
and lengths must match it. Without `--genome`, a supplied reference generates
the genome file automatically; it is published as `reference/genome.txt`.
Without either option, BAM analysis uses all scaffolds as before.

Set `--chunk_size` to a positive integer in bp to run ANGSD in parallel over
non-overlapping intervals. This requires `--genome` or `--reference`. Intervals
are 1-based and inclusive. Each chunk packs intervals in genome-file order
until it contains `--chunk_size` bases, continuing onto the next scaffold
and splitting it when needed to fill the remaining capacity. Only the last
chunk may be shorter. Individual intervals never cross scaffold boundaries;
a chunk's region file can contain intervals from multiple scaffolds.
For example, scaffold lengths 3, 4, and 1 with chunk size 5 produce chunks
containing the first scaffold plus the first 2 bases of the second, then the
remaining 2 bases of the second plus the third scaffold.
The default `0` runs a single ANGSD
task, still respecting any scaffold selection. Chunk Beagles and frequency
tables are concatenated in genome-file order (then interval order), with just
one header, before PCAngsd. Sample/likelihood column order is unchanged.
Chunks with no retained sites are allowed; an entirely empty analysis fails.
`--genome` and `--chunk_size` are not supported for VCF input.

Optional `--popfile` is tab-delimited `sample<TAB>pop`, with an optional
`sample<TAB>pop` header. Blank lines and `#` comments are ignored in both lists.
This file is an **allow-list**, not just plot annotations: all other samples
are excluded before allele-frequency/site filtering and PCA. Population
sample names must match BAM read-group SM values or VCF sample IDs exactly. Duplicate or
unknown IDs, malformed/empty population files, and fewer than three selected
samples fail explicitly. Sample order follows the original BAM list or VCF,
not the population file. Without this file, all samples are used and plotted
in one color.

VCFs must contain diploid hard-called GT fields. `--min_gq`/`--min_dp` require
corresponding FORMAT/GQ and FORMAT/DP fields. VCF sample IDs (including
underscores) are preserved as PLINK IIDs. No VCF index is required.

## Main filtering and PCA parameters

| Parameter | Default | Meaning |
|---|---:|---|
| `--reference` | unset | Reference FASTA; required for CRAM, indexed automatically if needed |
| `--genome` | unset | ANGSD scaffold/length allow-list; defaults to the reference's scaffolds if supplied |
| `--chunk_size` | 0 | Total bp per ANGSD task, packed across scaffolds; 0 disables chunking |
| `--min_maf` | 0.05 | ANGSD/PLINK minimum minor allele frequency |
| `--min_mapq` / `--min_baseq` | 30 / 20 | ANGSD read/base quality thresholds |
| `--min_ind` | 0 | ANGSD minimum individuals with data; 0 means all selected BAMs |
| `--snp_pval` | 1e-6 | ANGSD SNP significance threshold |
| `--angsd_gl` | 1 | ANGSD likelihood model: 1 SAMtools, 2 GATK |
| `--unique_only` / `--remove_bad_reads` | false / true | ANGSD read filters; unique-only requires legacy BWA X0 tags, so MAPQ is used by default |
| `--pcangsd_maf` | 0.05 | PCAngsd's additional MAF filter |
| `--pcangsd_eig` | 0 | PCAngsd latent structure rank; 0 selects automatically, not number of exported PCs |
| `--max_missing` | 0.1 | PLINK maximum variant missingness |
| `--max_sample_missing` | 1 | PLINK maximum sample missingness; 1 disables |
| `--min_gq` / `--min_dp` | 0 / 0 | PLINK VCF genotype quality/depth filters; 0 disables |
| `--snps_only` | true | Keep only biallelic A/C/G/T SNPs; biallelic filtering always applies |
| `--chr_set` | 22 | PLINK autosome count; change for non-human organisms |
| `--chromosomes` | unset | PLINK chromosome list; default is autosomes only |
| `--ld_prune` | true | Prune PLINK variants before PCA (not applied to ANGSD) |
| `--ld_window` / `--ld_step` / `--ld_r2` | 50 / 5 / 0.2 | PLINK `--indep-pairwise`: window in variants, step, r-squared |
| `--allow_small_cohort` | false | Explicitly allow PLINK LD/frequency estimates with fewer than 50 samples; these can be unreliable |
| `--pca_components` | 10 | Exported PCs, capped at selected/retained sample count minus one |
| `--label_samples` | false | Add sample names to the PC1/PC2 plot |

Use `--ld_prune false` or `--snps_only false` to disable these flags. PLINK
variant IDs are rewritten as chromosome:position:REF:ALT for LD pruning;
duplicate records should be removed upstream. Monomorphic sites cannot
contribute to PCA even if `--min_maf 0` is requested. Sample-missingness
filtering may remove additional selected VCF samples; final plots join by IID,
not row position, and fail if fewer than three remain. ANGSD does not perform
LD pruning; supply appropriately thinned/region-restricted BAM data if needed.
PLINK's native small-cohort guards remain enabled by default. For exploratory
analysis with 3-49 samples, explicitly set `--allow_small_cohort true` to pass
`--bad-ld` and `--bad-freqs`; interpret the resulting PCA cautiously.

Override resources/executor in a site config, e.g. `-c cluster.config`:

```groovy
process.executor = 'slurm'
process.queue = 'your_partition'
process {
    withName: ANGSD {
        cpus = 16
        memory = '64 GB'
    }
}
```

On Dardel, use the `dardel` profile and supply your Slurm account:

```bash
nextflow run main.nf -profile dardel,apptainer --slurm_account your_project --bamfiles bams.txt
```

The profile submits all processes with Slurm to the `shared` partition and
passes `--slurm_account` as `sbatch -A`.

## Outputs

All result publishing is defined by the entry workflow's `publish:` section
and top-level `output` block in `main.nf`, not by individual modules.
`--outdir` selects the output directory; files are copied by default
(`workflow.output.mode = 'copy'`).

- `samples/samples.tsv`: selected sample IDs/populations, in analysis input order.
- `reference/genome.txt`: scaffold lengths from the reference, when supplied.
- `angsd/angsd.beagle.gz`, `angsd/angsd.mafs.gz`: merged genome-wide tables.
- `pcangsd/`: covariance and PCAngsd logs.
- `plink/`: filtered PGEN/PVAR/PSAM, pruning lists/logs, eigenvectors/eigenvalues.
- `pca/`: `pca.png`, `pca.pdf`, `pca.scores.tsv`, `pca.eigenvalues.tsv`.
- `pipeline_info/`: Nextflow timeline, execution report, and trace.

Per-chunk Beagle and frequency tables remain in the Nextflow work directory
for concatenation and `-resume`; they are not published to the results directory.

The plot always shows PC1 vs PC2. PCAngsd variance fractions use the entire
covariance spectrum. PLINK variance fractions are left blank and not shown on
axes: its top eigenvalues alone do not provide total variance. Eigenvector
signs are arbitrary. All covariance PCs are calculated from PCAngsd's matrix
using NumPy, preserving the selected BAM order.

Run helper regression tests with `python3 -m unittest discover -s tests -v`
(requires NumPy and Matplotlib).
For real-tool integration tests of both branches (including CRAM-only and mixed
BAM/CRAM lists), with and without populations and LD pruning, set
`NF_PCA_INTEGRATION=1` and ensure Nextflow, ANGSD, PCAngsd,
PLINK 2, bcftools, samtools, Python, NumPy, and Matplotlib are on PATH.
