# gene_quant

Assembly-based gene quantification: assembly, ORF calling, protein clustering, read mapping and counting,
and eggNOG annotation.

1. fastp trimming (or reused reads — see below)
2. MEGAHIT assembly per sample
3. Prodigal ORF calling
4. Protein clustering, and collapsing of counts onto clusters
5. Read mapping and counting against the called genes (salmon)
6. eggNOG annotation of the clustered proteins

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

One environment serves every pipeline here; pass it with
`--conda_env=$(conda info --base)/envs/metagenomics`.

## Database

eggNOG v5 (~48 GB). The downloader ships with eggnog-mapper:

    conda activate metagenomics
    download_eggnog_data.py --data_dir /path/to/eggnog

That gives `eggnog.db`, `eggnog_proteins.dmnd` and the taxonomy files. Point `--eggnog_refs` at the
directory.

**Memory.** `eggnog.db` alone is ~39 GB, and the default `--eggnog_extra="--dbmem"` loads all of it into
RAM on top of the annotation step's own memory. Use `--eggnog_extra=""` to read from disk instead —
slower, but it fits on a smaller node. `--annotate_chunk <n>` splits the proteins into parallel annotation
jobs, which helps wall-clock time but multiplies the memory if `--dbmem` is on.

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](../preprocess/README.md#host-reads).

    nextflow run gene_quant/gene_quant.nf \\
        --data_dir=/path/to/study --host_index=$HOST \\
        --eggnog_refs=/path/to/eggnog \\
        --conda_env=$(conda info --base)/envs/metagenomics

Low-memory annotation, single-end reads:

    nextflow run gene_quant/gene_quant.nf --data_dir=/path/to/study --host_index=$HOST --single_end=true \\
        --eggnog_refs=/path/to/eggnog --eggnog_extra="" --conda_env=$ENV

`--megahit_scratch=true` runs the assembly on node-local disk, which is worth it when the shared
filesystem is the bottleneck — it needs free space in the node's `$TMPDIR`.

## Older CPUs: megahit, cluster_proteins and map_and_count exit 132

Three tools in the conda environment need a CPU with AVX2: MEGAHIT 1.2.10 (`megahit`, the first step),
MMseqs2 (`cluster_proteins`) and Salmon 1.12.1 (`map_and_count`). On a CPU without it they die with
`Illegal instruction`, exit status 132 (SIGILL). For `megahit` the log shows an `AssertionError` from `megahit_core dumpversion`, and all three
`megahit_core` builds fail the same way, so MEGAHIT's own `--no-hw-accel` fallback does not help. Neither
failure is a pipeline bug. MEGAHIT 1.2.9 and Salmon 1.10.3 ran on CPUs without AVX2.

On this cluster the glados nodes (Xeon E5645, no AVX) fail this way, and moneta and ranish1 (AVX2) do not.
Send those three steps to capable nodes with a `-c` config. If your Slurm marks AVX2 nodes with a feature,
a constraint picks up every such node:

    process {
        withName: 'megahit|cluster_proteins|map_and_count' { clusterOptions = '--constraint=avx2' }
    }

Otherwise name the nodes, e.g. `clusterOptions = '--nodelist=moneta'`. A constraint replaces any
`clusterOptions` set elsewhere (such as `--account`), so repeat those in the same string. Check that the
nodes have the memory these steps request (64 GB by default for `megahit` and `cluster_proteins`).

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

Every pipeline uses the same preprocessing parameters, so this normally just works. The repository
README lists them.

## Options

    nextflow run gene_quant/gene_quant.nf --help
