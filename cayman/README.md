# cayman

CAZyme profiling with [Cayman](https://github.com/zellerlab/cayman): reads are aligned to the GMGC10
human-gut gene catalogue and summarised as CAZy-domain counts and RPKM.

1. fastp trimming (or reused reads — see below)
2. Catalogue and CAZy annotation fetched from Zenodo, checksums verified
3. BWA index built once and reused
4. Per-sample alignment and CAZy-domain counting
5. Merged RPKM and raw tables, a per-sample QC table, and optional per-substrate units


## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

One environment serves every pipeline here; pass it with
`--conda_env=$(conda info --base)/envs/metagenomics`.

## Database

If you already have an indexed catalogue, point `--db_dir` at it and both the download and the index
build are skipped. The directory needs `<index_prefix>.{amb,ann,bwt,pac,sa}` and the annotation CSV, and
`--index_prefix` has to match the index files:

    --db_dir=/path/to/cayman/db --index_prefix=GMGC10_human_gut_0.5pct

Otherwise `CAYMAN_FETCH_DB` pulls the catalogue and its CAZy annotation from
[Zenodo record 10473258](https://zenodo.org/records/10473258) and verifies their checksums. The compute nodes need outbound network access for that step; if they do not have it, fetch
the files somewhere that does and point `--db_record` at a local copy.

`CAYMAN_INDEX` then builds a BWA index — roughly 18 GB and several hours. The finished database is
~21 GB: the index (`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`), the 2.8 GB catalogue and a 0.1 GB annotation
CSV. Build it once and reuse it with `--db_dir` from then on.

**Per-substrate units** need a CAZy-family-to-substrate map, which is not published as a file. Build it
from the Cayman paper's Supplementary Table 1:

    python scripts/build_cayman_substrate_map.py --help

and pass it as `--substrate_map`. Without it the RPKM and raw tables are still produced and only the last
step is skipped.

## Resources

Measured on 40 ex vivo libraries: the index is ~18 GB, a library peaks around **26.5 GB** and takes
**3.5–8 h on 12 cpus**. On a 500 GB node only about six libraries fit at once, so a full re-run of ~100
libraries takes roughly a day. Set `--max_jobs` accordingly rather than discovering this.

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](../preprocess/README.md#host-reads).

    nextflow run cayman/cayman.nf \\
        --data_dir=/path/to/study --host_index=$HOST --conda_env=$(conda info --base)/envs/metagenomics

On SLURM, with a smaller job limit because of the memory:

    ENV=$(conda info --base)/envs/metagenomics
    sbatch -p <queue> run_nextflow_slurm.sh -s cayman/cayman.nf -e $ENV -q <queue> \\
           -- --data_dir=/path/to/study --host_index=$HOST --max_jobs=6

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

Every pipeline uses the same preprocessing parameters, so this normally just works. The repository
README lists them.

## Options

    nextflow run cayman/cayman.nf --help
