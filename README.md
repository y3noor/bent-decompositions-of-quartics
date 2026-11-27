# Bent Decompositions of Quartics in Eight Variables

This repository contains generators and verifiers for the paper's bent decomposition certificates.

[Get the catalogue](#get-the-catalogue), then run the quick check from the
repository root with a POSIX shell and Python 3.10 or later.

```sh
sh reproduce/replay.sh quick
```

See the [verification guide](reproduce/README.md) for full replay,
the data files, and the worked example.

## Get the catalogue

Download the Langevin and Leander catalogue from the repository root
with `curl` and check its hash with `sha256sum`. The source page and
file give no explicit redistribution terms.

```sh
curl --fail --location \
  https://langevin.univ-tln.fr/project/quartics/class-rm48h-rep.txt \
  --output reproduce/six-summand/class-rm48h-rep.txt
printf '%s  %s\n' \
  62dc2d7a417ea222e4a30613d003d9a2717bf33b05a637e978c0d6f8159cc547 \
  reproduce/six-summand/class-rm48h-rep.txt | sha256sum -c -
```
