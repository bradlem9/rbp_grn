# Containers

Every pipeline process runs in a Singularity image pinned to an exact tag or digest.
Images are pulled on first use and kept in the project's Singularity cache
(`.singularity/images/` in the launch directory), so each image is downloaded once per
project directory. Running the pipeline needs no account with any container service.

## Images used by the pipeline

| Process | Image |
|-|-|
| FETCH_FASTQ | `rbp-grn-python` |
| SALMON_INDEX | Seqera community image for bioconda `salmon=2.11.0`, as pinned by the nf-core module (`modules/nf-core/salmon/index/main.nf`) |
| SALMON_QUANT | same as SALMON_INDEX |
| CHECK_LIBTYPE | `rbp-grn-python` |
| SUPPA_GENERATEEVENTS, SUPPA_PSIPEREVENT, SUPPA_DIFFSPLICE | `rbp-grn-python` (overrides the nf-core modules' image; see `modules/nf-core/README.md`) |
| ROUTE_A_PREPARE, COLLECT_EXPERIMENTS, DPSI_SIGN_CHECK, BUILD_EVENT_TABLES, ECLIP_FEATURES | `rbp-grn-python` |

## Images published for this pipeline

Images made for this pipeline are public ORAS artifacts on Docker Hub, one repository per
image, pulled as `oras://docker.io/bradlem9/<name>:<tag>`. Pulling them needs a Singularity
version that supports `oras://` URIs.

[`containers.tsv`](containers.tsv) is the authoritative list. The pipeline reads it when a
run starts (`params.containers_tsv`) and gives each process the image recorded under its
name; a run stops before any task if a needed name is missing.

| Name | Contents | Used by | Image |
|-|-|-|-|
| `rbp-grn-python` | Python 3.12.16, SUPPA2 2.4, curl and the edgeprior dependencies (`pixi.lock`, environment `default`) | every process except SALMON_INDEX and SALMON_QUANT | not published yet |

The recipe each image was built from is in `.singularity/recipes/<name>.def`.

## Pull limits

Docker Hub limits pulls per 6 hours (100 per IP address without an account, 200 with a
free account). Because images are cached per project directory, a pipeline run normally
pulls each image only once.
