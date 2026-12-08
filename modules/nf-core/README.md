# nf-core modules

Copied unchanged from [nf-core/modules](https://github.com/nf-core/modules) at commit
`80480e3b`. Arguments are set in `nextflow.config` (`ext.args`), not by editing the modules.

| Module | Tool | Container (pinned by nf-core) |
| - | - | - |
| `salmon/index` | Salmon 2.11.0 | Seqera community image for bioconda `salmon=2.11.0` |
| `salmon/quant` | Salmon 2.11.0 | same |

To update a module, copy its `main.nf`, `meta.yml` and `environment.yml` from a newer
nf-core/modules commit and record the commit here.
