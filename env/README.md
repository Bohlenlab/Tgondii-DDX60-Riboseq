# Environments

Two kinds of environment are used: conda environments on the compute hosts that run the pipeline,
and a local environment for the analysis and figure scripts.

| file | used for |
|---|---|
| `environment-riboseq-cluster.yml` | read processing and alignment on the SLURM cluster: cutadapt, bowtie2, BBMap, samtools |
| `environment-python-cluster.yml` | the Python steps of the pipeline (P-site tables, count matrices): pysam, pandas, matplotlib |
| `environment-riboseq-second-host.yml` | the same tools on the host without SLURM, where part of the 1 h run was processed |
| `requirements.txt` | the local Python environment for the analysis and figure scripts |

The read-processing tools carry the same versions in the cluster and the second-host environment,
which is what allows the libraries processed on either host to be treated as one dataset.

Recreate an environment with:

```bash
conda env create -f env/environment-riboseq-cluster.yml
```

The step scripts activate the environments by name. Set `TG_ENV` and `TG_PYENV` if the names differ
on the host in use (see `pipeline/*/common.sh`).

R is not part of these environments: the DESeq2 and xtail steps run in a separate R installation.
The versions of all tools are listed in the Software section of [`docs/methods.md`](../docs/methods.md).
