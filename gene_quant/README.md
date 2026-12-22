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

## Older CPUs: cluster_proteins exits 132

The MMseqs2 build in the conda environment needs AVX2. On a CPU without it, `cluster_proteins` dies with
`Illegal instruction`, exit status 132 (SIGILL), after assembly, gene calling and quantification have all
succeeded, which looks like a pipeline bug but is not one. On this cluster the glados nodes (Xeon E5645, no
AVX) fail this way and moneta (AVX2) does not. Send only that step to a capable node with a `-c` config:

    process {
        withName: cluster_proteins { clusterOptions = '--nodelist=moneta' }
    }

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

Every pipeline uses the same preprocessing parameters, so this normally just works. The repository
README lists them.

## Options

    nextflow run gene_quant/gene_quant.nf --help
