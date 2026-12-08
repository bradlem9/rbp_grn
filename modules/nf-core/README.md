# nf-core modules

Copied unchanged from [nf-core/modules](https://github.com/nf-core/modules) at commit
`80480e3b`. Arguments are set in `nextflow.config` (`ext.args`), not by editing the modules.

| Module | Tool | Container (pinned by nf-core) |
| - | - | - |
| `salmon/index` | Salmon 2.11.0 | Seqera community image for bioconda `salmon=2.11.0` |
| `salmon/quant` | Salmon 2.11.0 | same |
| `suppa/generateevents` | SUPPA2 2.4 | overridden in `nextflow.config`: `rbp-grn-python` |
| `suppa/psiperevent` | SUPPA2 2.4 | overridden: `rbp-grn-python` |
| `suppa/diffsplice` | SUPPA2 2.4 | overridden: `rbp-grn-python` |

The SUPPA2 modules' own image (Seqera community `suppa:2.4`) is not used: it is a recent
build that probably carries statsmodels 0.15, which SUPPA2 2.4 cannot import (tested in
the cloud session: ImportError on 0.15.0). `rbp-grn-python` pins statsmodels below 0.15.

To update a module, copy its `main.nf`, `meta.yml` and `environment.yml` from a newer
nf-core/modules commit and record the commit here.
